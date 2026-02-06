"""Variant scoring and summary metrics."""

from __future__ import annotations

from statistics import mean
from typing import Dict, Iterable, List, Sequence

import pysam

from entropy_scan import clamp
from local_assembly import VariantCandidate


def compute_read_support(
    bam: pysam.AlignmentFile,
    variant: VariantCandidate,
    min_mapq: int,
) -> Dict[str, float]:
    start0 = variant.pos - 1
    span = max(len(variant.ref), len(variant.alt))
    region_start = max(0, start0 - 2)
    region_end = start0 + span + 2
    alt_reads = 0
    ref_reads = 0
    base_qualities: List[float] = []
    map_qualities: List[float] = []
    for read in bam.fetch(variant.chrom, region_start, region_end):
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        if read.mapping_quality < min_mapq:
            continue
        supports_alt, quals = _read_supports_variant(read, variant)
        if supports_alt:
            alt_reads += 1
            if read.mapping_quality > 0:
                map_qualities.append(read.mapping_quality)
            base_qualities.extend(quals)
        else:
            ref_reads += 1
    total_reads = alt_reads + ref_reads
    allele_balance = alt_reads / total_reads if total_reads else 0.0
    mean_baseq = mean(base_qualities) if base_qualities else 0.0
    mean_mapq = mean(map_qualities) if map_qualities else 0.0
    return {
        "alt_depth": alt_reads,
        "total_depth": total_reads,
        "allele_balance": allele_balance,
        "mean_baseq": mean_baseq,
        "mean_mapq": mean_mapq,
    }


def _read_supports_variant(
    read: pysam.AlignedSegment, variant: VariantCandidate
) -> (bool, List[float]):
    if len(variant.ref) == len(variant.alt):
        return _read_supports_substitution(read, variant)
    if len(variant.ref) < len(variant.alt):
        return _read_supports_insertion(read, variant)
    return _read_supports_deletion(read, variant)


def _read_supports_substitution(
    read: pysam.AlignedSegment, variant: VariantCandidate
) -> (bool, List[float]):
    if not read.query_sequence:
        return False, []
    seq = read.query_sequence
    quals = read.query_qualities
    pos0 = variant.pos - 1
    needed = len(variant.ref)
    bases = [""] * needed
    qvals = [0.0] * needed
    count = 0
    for query_pos, ref_pos in read.get_aligned_pairs(matches_only=True):
        if ref_pos is None or query_pos is None:
            continue
        if pos0 <= ref_pos < pos0 + needed:
            idx = ref_pos - pos0
            bases[idx] = seq[query_pos]
            if quals:
                qvals[idx] = quals[query_pos]
            count += 1
    if count != needed:
        return False, []
    if "".join(bases).upper() == variant.alt.upper():
        return True, qvals
    return False, []


def _read_supports_insertion(
    read: pysam.AlignedSegment, variant: VariantCandidate
) -> (bool, List[float]):
    if not read.query_sequence:
        return False, []
    quals = read.query_qualities
    anchor_pos = variant.pos - 1
    insertion = variant.alt[1:]
    found_anchor = False
    inserted: List[str] = []
    inserted_quals: List[float] = []
    for query_pos, ref_pos in read.get_aligned_pairs(with_seq=True):
        if ref_pos == anchor_pos and query_pos is not None:
            found_anchor = True
            continue
        if not found_anchor:
            continue
        if ref_pos is None and query_pos is not None:
            inserted.append(read.query_sequence[query_pos])
            if quals:
                inserted_quals.append(quals[query_pos])
        else:
            break
    if inserted and "".join(inserted).upper() == insertion.upper():
        return True, inserted_quals
    return False, []


def _read_supports_deletion(
    read: pysam.AlignedSegment, variant: VariantCandidate
) -> (bool, List[float]):
    if not read.query_sequence:
        return False, []
    quals = read.query_qualities
    anchor_pos = variant.pos - 1
    deleted_len = len(variant.ref) - 1
    found_anchor = False
    deleted = 0
    anchor_qual = 0.0
    for query_pos, ref_pos in read.get_aligned_pairs(with_seq=True):
        if ref_pos == anchor_pos and query_pos is not None:
            found_anchor = True
            if quals:
                anchor_qual = quals[query_pos]
            continue
        if not found_anchor:
            continue
        if ref_pos is not None and query_pos is None:
            deleted += 1
        else:
            break
    if deleted == deleted_len and deleted_len > 0:
        return True, [anchor_qual]
    return False, []


def score_variant(
    variant: VariantCandidate,
    weights: Dict[str, float],
    entropy_component: float,
) -> float:
    baseq_component = clamp(variant.base_q / 40.0, 0.0, 1.0)
    mapq_component = clamp(variant.map_q / 60.0, 0.0, 1.0)
    assembly_component = clamp(variant.assembly_support / 20.0, 0.0, 1.0)
    return (
        weights["allele_balance"] * variant.allele_balance
        + weights["baseq"] * baseq_component
        + weights["mapq"] * mapq_component
        + weights["entropy"] * entropy_component
        + weights["assembly"] * assembly_component
    )


def classify_variant(
    variant: VariantCandidate,
    novel_threshold: float,
    low_conf_threshold: float,
) -> str:
    if variant.source == "baseline":
        return "standard"
    if variant.score >= novel_threshold:
        return "entropy_supported"
    if variant.score >= low_conf_threshold:
        return "low_confidence"
    return "low_confidence"


def ti_tv_ratio(variants: Sequence[VariantCandidate]) -> float:
    transitions = {("A", "G"), ("G", "A"), ("C", "T"), ("T", "C")}
    ti = 0
    tv = 0
    for variant in variants:
        if len(variant.ref) == len(variant.alt) == 1:
            pair = (variant.ref.upper(), variant.alt.upper())
            if pair[0] == pair[1]:
                continue
            if pair in transitions:
                ti += 1
            else:
                tv += 1
    if tv == 0:
        return float("inf") if ti > 0 else 0.0
    return ti / tv


def indel_length_distribution(variants: Sequence[VariantCandidate]) -> Dict[int, int]:
    distribution: Dict[int, int] = {}
    for variant in variants:
        if len(variant.ref) != len(variant.alt):
            delta = abs(len(variant.ref) - len(variant.alt))
            distribution[delta] = distribution.get(delta, 0) + 1
    return dict(sorted(distribution.items()))
