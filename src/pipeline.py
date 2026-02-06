#!/usr/bin/env python3
"""CLI entrypoint for the entropy-augmented variant caller."""

from __future__ import annotations

import argparse
import json
import os
import shutil
from typing import Dict, List, Sequence

import pysam
import yaml

from entropy_scan import ComplexityScanner, IntervalIndex
from local_assembly import DeBruijnGraph, VariantCandidate, derive_variants_from_contig
from scoring import (
    classify_variant,
    compute_read_support,
    indel_length_distribution,
    score_variant,
    ti_tv_ratio,
)


def load_config(path: str) -> Dict[str, float]:
    with open(path, "r", encoding="utf-8") as handle:
        return yaml.safe_load(handle)


class EntropyAugmentedPipeline:
    def __init__(self, args: argparse.Namespace) -> None:
        self.args = args
        self.config = load_config(args.config)
        self.reference = pysam.FastaFile(args.ref)
        scan_cfg = self.config["entropy_scan"]
        self.scanner = ComplexityScanner(
            bam_path=args.bam,
            reference_path=args.ref,
            window_size=scan_cfg["window_size"],
            step=scan_cfg["window_step"],
            min_reads=scan_cfg["min_window_reads"],
            min_mapq=scan_cfg["min_mapq"],
        )
        self.flagged_windows: List = []
        self.window_index = IntervalIndex()
        self.stats: Dict[str, float] = {}
        self.baseline_variants: Dict = {}
        self.assembly_variants: Dict = {}
        self.sample_ids: List[str] = []

    def run(self) -> None:
        os.makedirs(self.args.output, exist_ok=True)
        self._load_baseline_variants()
        self.flagged_windows, self.stats = self.scanner.detect_complex_windows(
            self.config["entropy_scan"]["entropy_z"],
            self.config["entropy_scan"]["error_z"],
        )
        for window in self.flagged_windows:
            self.window_index.add(window.chrom, window.start, window.end)
        self.window_index.finalize()
        self._discover_variants()
        self._score_variants()
        outputs = self._write_outputs()
        self._write_summary(outputs)

    # ------------------------------------------------------------------
    def _load_baseline_variants(self) -> None:
        baseline_vcf = self.args.baseline_vcf
        if not baseline_vcf:
            raise ValueError(
                "Baseline VCF is required (--baseline-vcf). Provide standard caller output."
            )
        vcf = pysam.VariantFile(baseline_vcf)
        self.sample_ids = list(vcf.header.samples)
        for record in vcf:
            for alt in record.alts or []:
                key = (record.chrom, record.pos, record.ref, alt)
                self.baseline_variants[key] = VariantCandidate(
                    chrom=record.chrom,
                    pos=record.pos,
                    ref=record.ref,
                    alt=alt,
                    source="baseline",
                    classification="standard",
                )
        vcf.close()

    def _discover_variants(self) -> None:
        for window in self.flagged_windows:
            reads = self._extract_read_sequences(window.chrom, window.start, window.end)
            if not reads:
                continue
            graph = DeBruijnGraph(k=self.config["assembly"]["kmer"])
            for seq in reads:
                graph.add_sequence(seq)
            contigs = graph.assemble(max_contigs=self.config["assembly"]["max_contigs"])
            ref_seq = self.reference.fetch(window.chrom, window.start, window.end)
            for idx, (contig, support) in enumerate(contigs):
                variants = derive_variants_from_contig(
                    chrom=window.chrom,
                    window_start=window.start,
                    ref_seq=ref_seq,
                    contig_seq=contig,
                )
                for variant in variants:
                    key = (variant.chrom, variant.pos, variant.ref, variant.alt)
                    if key in self.baseline_variants:
                        continue
                    variant.window = window
                    variant.assembly_support = support
                    variant.contig_id = (
                        f"{window.chrom}:{window.start}-{window.end}:contig{idx}"
                    )
                    existing = self.assembly_variants.get(key)
                    if existing:
                        existing.assembly_support = max(
                            existing.assembly_support, variant.assembly_support
                        )
                    else:
                        self.assembly_variants[key] = variant

    def _extract_read_sequences(self, chrom: str, start: int, end: int) -> List[str]:
        sequences: List[str] = []
        with pysam.AlignmentFile(
            self.args.bam, "rb", reference_filename=self.args.ref
        ) as bam:
            for read in bam.fetch(chrom, start, end):
                if (
                    read.is_unmapped
                    or read.is_secondary
                    or read.is_supplementary
                    or read.mapping_quality < self.config["entropy_scan"]["min_mapq"]
                ):
                    continue
                if read.query_sequence:
                    sequences.append(read.query_sequence.upper())
        return sequences

    def _score_variants(self) -> None:
        weights = self.config["scoring"]["weights"]
        novel_threshold = self.config["scoring"]["novel_score"]
        low_conf_threshold = self.config["scoring"]["low_conf_score"]
        all_variants = list(self.baseline_variants.values()) + list(
            self.assembly_variants.values()
        )
        with pysam.AlignmentFile(
            self.args.bam, "rb", reference_filename=self.args.ref
        ) as bam:
            for variant in all_variants:
                support = compute_read_support(
                    bam, variant, self.config["entropy_scan"]["min_mapq"]
                )
                variant.alt_depth = support["alt_depth"]
                variant.total_depth = support["total_depth"]
                variant.allele_balance = support["allele_balance"]
                variant.base_q = support["mean_baseq"]
                variant.map_q = support["mean_mapq"]
                variant.window = variant.window or self.scanner.get_window_for_position(
                    variant.chrom, variant.pos
                )
                entropy_component = (
                    variant.window.entropy_z if variant.window else 0.0
                )
                entropy_component = clamp_fraction(
                    entropy_component / max(self.config["entropy_scan"]["entropy_z"], 1e-3)
                )
                variant.score = score_variant(
                    variant,
                    weights,
                    entropy_component,
                )
                variant.classification = classify_variant(
                    variant, novel_threshold, low_conf_threshold
                )

    def _write_outputs(self) -> Dict[str, str]:
        prefix = os.path.join(self.args.output, "entropy")
        os.makedirs(prefix, exist_ok=True)
        baseline_out = os.path.join(prefix, "baseline.vcf.gz")
        shutil.copyfile(self.args.baseline_vcf, baseline_out)
        baseline_index = os.path.join(prefix, "baseline.vcf.gz.tbi")
        if self.args.baseline_index:
            shutil.copyfile(self.args.baseline_index, baseline_index)

        header = pysam.VariantFile(self.args.baseline_vcf).header.copy()
        info_fields = {
            "COMPLEX_SCORE": "##INFO=<ID=COMPLEX_SCORE,Number=1,Type=Float,Description=\"Composite entropy score\">",
            "LOCAL_ENTROPY_Z": "##INFO=<ID=LOCAL_ENTROPY_Z,Number=1,Type=Float,Description=\"Window entropy z-score\">",
            "ALT_DEPTH": "##INFO=<ID=ALT_DEPTH,Number=1,Type=Integer,Description=\"Alt-supporting reads\">",
            "TOTAL_DEPTH": "##INFO=<ID=TOTAL_DEPTH,Number=1,Type=Integer,Description=\"Total usable reads\">",
            "ASSEMBLY_SUPPORT": "##INFO=<ID=ASSEMBLY_SUPPORT,Number=1,Type=Float,Description=\"Assembly contig support weight\">",
            "CLASSIFICATION": "##INFO=<ID=CLASSIFICATION,Number=1,Type=String,Description=\"Variant classification\">",
        }
        for line in info_fields.values():
            header.add_line(line)
        for line in (
            '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">',
            '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">',
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        ):
            header.add_line(line)

        augmented_path = os.path.join(prefix, "augmented_variants.vcf.gz")
        novel_path = os.path.join(prefix, "novel_entropy_variants.vcf.gz")
        low_conf_path = os.path.join(prefix, "low_confidence_variants.vcf.gz")
        augmented_vcf = pysam.VariantFile(augmented_path, "wz", header=header)
        novel_vcf = pysam.VariantFile(novel_path, "wz", header=header)
        low_conf_vcf = pysam.VariantFile(low_conf_path, "wz", header=header)

        for record in pysam.VariantFile(self.args.baseline_vcf):
            for alt in record.alts or []:
                key = (record.chrom, record.pos, record.ref, alt)
                candidate = self.baseline_variants.get(key)
                if candidate:
                    annotate_record(record, candidate)
            augmented_vcf.write(record)

        for variant in self.assembly_variants.values():
            record = build_record(header, variant, self.sample_ids)
            if variant.classification == "entropy_supported":
                novel_vcf.write(record)
                augmented_vcf.write(record)
            else:
                low_conf_vcf.write(record)

        augmented_vcf.close()
        novel_vcf.close()
        low_conf_vcf.close()
        for path in (augmented_path, novel_path, low_conf_path):
            pysam.tabix_index(path, preset="vcf", force=True)

        return {
            "baseline": baseline_out,
            "augmented": augmented_path,
            "novel": novel_path,
            "low_conf": low_conf_path,
        }

    def _write_summary(self, outputs: Dict[str, str]) -> None:
        prefix = os.path.join(self.args.output, "entropy")
        summary_path = os.path.join(prefix, "entropy_summary.json")
        baseline = list(self.baseline_variants.values())
        novel = [
            v for v in self.assembly_variants.values() if v.classification == "entropy_supported"
        ]
        low_conf = [
            v for v in self.assembly_variants.values() if v.classification != "entropy_supported"
        ]
        augmented = baseline + novel
        flagged_bp = sum(w.end - w.start for w in self.flagged_windows)
        normal_bp = max(self.scanner.covered_bases - flagged_bp, 1)
        summary = {
            "counts": {
                "baseline": len(baseline),
                "entropy_supported": len(novel),
                "low_confidence": len(low_conf),
            },
            "ti_tv": {
                "baseline": ti_tv_ratio(baseline),
                "novel": ti_tv_ratio(novel),
                "augmented": ti_tv_ratio(augmented),
            },
            "indel_lengths": {
                "novel": indel_length_distribution(novel),
                "low_confidence": indel_length_distribution(low_conf),
            },
            "variant_density": {
                "flagged_regions_per_mb": len(novel)
                / max(flagged_bp / 1_000_000, 1e-6),
                "normal_regions_per_mb": len(baseline)
                / max(normal_bp / 1_000_000, 1e-6),
            },
            "entropy_thresholds": self.stats,
            "outputs": outputs,
        }
        with open(summary_path, "w", encoding="utf-8") as handle:
            json.dump(summary, handle, indent=2)


def clamp_fraction(value: float) -> float:
    return max(0.0, min(1.5, value))


def annotate_record(record: pysam.VariantRecord, variant: VariantCandidate) -> None:
    record.info["COMPLEX_SCORE"] = round(variant.score, 3)
    record.info["LOCAL_ENTROPY_Z"] = (
        round(variant.window.entropy_z, 3) if variant.window else 0.0
    )
    record.info["ALT_DEPTH"] = variant.alt_depth
    record.info["TOTAL_DEPTH"] = variant.total_depth
    record.info["ASSEMBLY_SUPPORT"] = round(variant.assembly_support, 3)
    record.info["CLASSIFICATION"] = variant.classification


def build_record(
    header: pysam.VariantHeader, variant: VariantCandidate, sample_ids: Sequence[str]
) -> pysam.VariantRecord:
    record = header.new_record(
        contig=variant.chrom,
        start=variant.pos - 1,
        stop=variant.pos - 1 + len(variant.ref),
        alleles=(variant.ref, variant.alt),
    )
    annotate_record(record, variant)
    genotype = (0, 0)
    if variant.allele_balance >= 0.8:
        genotype = (1, 1)
    elif variant.allele_balance >= 0.3:
        genotype = (0, 1)
    ref_depth = max(variant.total_depth - variant.alt_depth, 0)
    for sample in sample_ids:
        record.samples[sample]["GT"] = genotype
        record.samples[sample]["DP"] = variant.total_depth
        record.samples[sample]["AD"] = (ref_depth, variant.alt_depth)
    return record


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Entropy-augmented variant caller")
    parser.add_argument("--bam", required=True, help="Input BAM/CRAM file")
    parser.add_argument("--ref", required=True, help="Reference FASTA")
    parser.add_argument("--baseline-vcf", required=True, help="Baseline VCF from standard caller")
    parser.add_argument("--baseline-index", help="Tabix index for baseline VCF")
    parser.add_argument("--output", required=True, help="Output directory")
    parser.add_argument(
        "--config",
        default=os.path.join(
            os.path.dirname(os.path.dirname(__file__)), "configs", "default_config.yaml"
        ),
        help="Pipeline configuration file",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    pipeline = EntropyAugmentedPipeline(args)
    pipeline.run()


if __name__ == "__main__":
    main()
