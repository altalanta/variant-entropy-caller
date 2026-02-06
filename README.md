# Entropy-Augmented Variant Caller

## Overview
This research prototype layers entropy-aware region discovery and local read re-analysis on top of conventional germline variant calling. Sliding windows measure mismatch/indel burden, soft clipping, and alignment entropy to flag complex loci. Reads overlapping those loci are reassembled with a lightweight graph, and candidate variants are rescored with an entropy-weighted evidence model. The result surfaces variants frequently missed by standard GATK pipelines operating strictly on haplotype assemblies.

### Difference from Standard GATK Pipelines
- **Localized entropy scanning** highlights windows where haplotype assembly may fail due to misalignments or hidden haplotypes.
- **Independent local assembly** rebuilds short contigs irrespective of the baseline haplotyper state machine.
- **Composite scoring** blends allele balance, base and mapping qualities, local entropy, and assembly support into a configurable variant score.
- **Variant classification** differentiates baseline-supported calls, entropy-supported novel discoveries, and low-confidence leads for further inspection.

## Pipeline Stages
1. **Entropy scanning** – Sliding windows compute mismatch/indel density, soft-clip frequency, and entropy-driven complexity scores to flag “hot” loci.
2. **Local assembly** – Reads overlapping flagged loci feed a De Bruijn graph to uncover complex indels, MNVs, and micro-variants missed by baseline callers.
3. **Composite scoring** – Read-level allele balance, base quality, mapping quality, entropy z-scores, and assembly support are combined using configurable weights.
4. **Variant classification** – Each variant is labeled as standard-supported, entropy-supported novel, or low-confidence, enabling downstream prioritization.

## Installation
```bash
conda env create -f environment.yml
conda activate variant-entropy
```

## Usage
```bash
python src/pipeline.py \
  --bam input.bam \
  --ref reference.fasta \
  --baseline-vcf baseline.vcf.gz \
  --baseline-index baseline.vcf.gz.tbi \
  --output results/
```

## Output Files
- `baseline.vcf.gz` – copy of the baseline caller VCF for benchmarking.
- `augmented_variants.vcf.gz` – combined baseline + entropy-supported set annotated with entropy metrics.
- `novel_entropy_variants.vcf.gz` – variants unique to the entropy/assembly workflow that exceed the composite score threshold.
- `low_confidence_variants.vcf.gz` – variants discovered in complex loci but falling below the high-confidence threshold (retain for review).
- `entropy_summary.json` – Ti/Tv ratios, indel length distributions, complexity thresholds, and per-class counts for quick QA.

## Research Motivation
Complex or misassembled regions often harbor clinically relevant variants that escape conventional haplotype assembly heuristics. By explicitly searching for peaks in local haplotype entropy and layering a separate assembly + scoring signal, this prototype highlights sites where alignment ambiguity can be converted into actionable variant hypotheses.

## Disclaimer
This repository hosts research software only. It has not undergone clinical validation and must not be used for diagnostic decision making.
