"""Window-level entropy scanning utilities."""

from __future__ import annotations

import math
from collections import Counter, defaultdict
from dataclasses import dataclass
from typing import Dict, Iterable, Iterator, List, Tuple

import pysam


CIGAR_OPS = {
    0: "M",
    1: "I",
    2: "D",
    3: "N",
    4: "S",
    5: "H",
    6: "P",
    7: "=",
    8: "X",
}


def clamp(value: float, low: float, high: float) -> float:
    return max(low, min(high, value))


def shannon_entropy(counts: Iterable[int]) -> float:
    total = sum(counts)
    if total == 0:
        return 0.0
    entropy = 0.0
    for value in counts:
        if value == 0:
            continue
        p = value / total
        entropy -= p * math.log2(p)
    return entropy


@dataclass
class WindowMetrics:
    chrom: str
    start: int
    end: int
    total_reads: int
    evaluated_bases: int
    mismatch_density: float
    indel_density: float
    softclip_rate: float
    base_entropy: float
    cigar_entropy: float
    alignment_entropy: float
    local_entropy_score: float
    error_rate: float
    entropy_z: float = 0.0
    error_z: float = 0.0


class RunningStats:
    """Welford running statistics."""

    def __init__(self) -> None:
        self.n = 0
        self.mean = 0.0
        self.m2 = 0.0

    def update(self, value: float) -> None:
        self.n += 1
        delta = value - self.mean
        self.mean += delta / self.n
        delta2 = value - self.mean
        self.m2 += delta * delta2

    @property
    def variance(self) -> float:
        if self.n < 2:
            return 0.0
        return self.m2 / (self.n - 1)

    @property
    def std(self) -> float:
        return math.sqrt(self.variance)


class IntervalIndex:
    """Simple interval lookups without external dependencies."""

    def __init__(self) -> None:
        self._intervals: Dict[str, List[Tuple[int, int]]] = defaultdict(list)
        self._starts: Dict[str, List[int]] = {}

    def add(self, chrom: str, start: int, end: int) -> None:
        self._intervals[chrom].append((start, end))

    def finalize(self) -> None:
        for chrom, entries in self._intervals.items():
            entries.sort()
            self._starts[chrom] = [s for s, _ in entries]

    def contains(self, chrom: str, pos0: int) -> bool:
        """Return True if 0-based coordinate overlaps a stored interval."""
        entries = self._intervals.get(chrom)
        if not entries:
            return False
        starts = self._starts[chrom]
        import bisect

        idx = bisect.bisect_right(starts, pos0) - 1
        if idx < 0:
            return False
        start, end = entries[idx]
        return start <= pos0 < end


class ComplexityScanner:
    """Sliding-window entropy and error-rate profiler."""

    def __init__(
        self,
        bam_path: str,
        reference_path: str,
        window_size: int,
        step: int,
        min_reads: int,
        min_mapq: int,
    ) -> None:
        self.bam_path = bam_path
        self.reference_path = reference_path
        self.window_size = window_size
        self.step = step
        self.min_reads = min_reads
        self.min_mapq = min_mapq
        self._contig_lengths: Dict[str, int] = {}
        self._window_cache: Dict[Tuple[str, int], WindowMetrics] = {}
        self.covered_bases = 0

        with pysam.AlignmentFile(
            self.bam_path, "rb", reference_filename=self.reference_path
        ) as bam:
            for contig in bam.header.references:
                self._contig_lengths[contig] = bam.get_reference_length(contig)

    def _usable_read(self, read: pysam.AlignedSegment) -> bool:
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            return False
        if read.is_duplicate or read.mapping_quality < self.min_mapq:
            return False
        return True

    def _window_iter(self) -> Iterator[WindowMetrics]:
        with pysam.AlignmentFile(
            self.bam_path, "rb", reference_filename=self.reference_path
        ) as bam:
            for chrom, length in self._contig_lengths.items():
                for start in range(0, length, self.step):
                    end = min(start + self.window_size, length)
                    metrics = self._compute_metrics(bam, chrom, start, end)
                    if metrics.total_reads < self.min_reads:
                        continue
                    yield metrics

    def _compute_metrics(
        self, bam: pysam.AlignmentFile, chrom: str, start: int, end: int
    ) -> WindowMetrics:
        mismatch = 0.0
        indel = 0.0
        softclip = 0.0
        total_bases = 0
        read_count = 0
        base_counts: Counter[str] = Counter()
        cigar_counts: Counter[str] = Counter()

        for read in bam.fetch(contig=chrom, start=start, stop=end):
            if not self._usable_read(read):
                continue
            overlap = read.get_overlap(start, end)
            if overlap <= 0:
                continue
            read_count += 1
            total_bases += overlap
            aln_len = max(read.query_alignment_length or 1, 1)
            frac = overlap / aln_len
            nm = read.get_tag("NM") if read.has_tag("NM") else 0
            indel_bases = sum(
                length for op, length in (read.cigartuples or []) if op in (1, 2)
            )
            softclip_bases = sum(
                length for op, length in (read.cigartuples or []) if op == 4
            )
            mismatch += max(nm - indel_bases, 0) * frac
            indel += indel_bases * frac
            softclip += softclip_bases * frac
            for op, length in (read.cigartuples or []):
                cigar_counts[CIGAR_OPS.get(op, "?")] += length
            self._update_base_counts(read, base_counts, start, end)

        mismatch_density = mismatch / max(total_bases, 1)
        indel_density = indel / max(total_bases, 1)
        softclip_rate = softclip / max(total_bases, 1)
        base_entropy = shannon_entropy(base_counts.values())
        cigar_entropy = shannon_entropy(cigar_counts.values())
        match_prob = clamp(1.0 - mismatch_density - indel_density, 0.0, 1.0)
        alignment_entropy = shannon_entropy(
            [
                int(match_prob * 1000),
                int(mismatch_density * 1000),
                int(indel_density * 1000),
            ]
        )
        local_entropy_score = (
            0.5 * base_entropy + 0.3 * cigar_entropy + 0.2 * alignment_entropy
        )
        error_rate = mismatch_density + indel_density

        return WindowMetrics(
            chrom=chrom,
            start=start,
            end=end,
            total_reads=read_count,
            evaluated_bases=max(end - start, 1),
            mismatch_density=mismatch_density,
            indel_density=indel_density,
            softclip_rate=softclip_rate,
            base_entropy=base_entropy,
            cigar_entropy=cigar_entropy,
            alignment_entropy=alignment_entropy,
            local_entropy_score=local_entropy_score,
            error_rate=error_rate,
        )

    def _update_base_counts(
        self,
        read: pysam.AlignedSegment,
        base_counts: Counter[str],
        start: int,
        end: int,
    ) -> None:
        if not read.query_sequence:
            return
        for query_pos, ref_pos in read.get_aligned_pairs(matches_only=True):
            if ref_pos is None or query_pos is None:
                continue
            if start <= ref_pos < end:
                base = read.query_sequence[query_pos]
                if base != "N":
                    base_counts[base.upper()] += 1

    def detect_complex_windows(
        self,
        entropy_z: float,
        error_z: float,
    ) -> Tuple[List[WindowMetrics], Dict[str, float]]:
        entropy_stats = RunningStats()
        error_stats = RunningStats()
        windows: List[WindowMetrics] = []
        for metrics in self._window_iter():
            entropy_stats.update(metrics.local_entropy_score)
            error_stats.update(metrics.error_rate)
            self.covered_bases += metrics.evaluated_bases
            windows.append(metrics)

        entropy_threshold = (
            entropy_stats.mean + entropy_z * entropy_stats.std
            if entropy_stats.n
            else 0.0
        )
        error_threshold = (
            error_stats.mean + error_z * error_stats.std if error_stats.n else 0.0
        )

        flagged: List[WindowMetrics] = []
        for metrics in windows:
            metrics.entropy_z = (
                (metrics.local_entropy_score - entropy_stats.mean)
                / entropy_stats.std
                if entropy_stats.std > 0
                else 0.0
            )
            metrics.error_z = (
                (metrics.error_rate - error_stats.mean) / error_stats.std
                if error_stats.std > 0
                else 0.0
            )
            if (
                metrics.local_entropy_score >= entropy_threshold
                or metrics.error_rate >= error_threshold
            ):
                flagged.append(metrics)
            cache_key = (metrics.chrom, metrics.start)
            self._window_cache.setdefault(cache_key, metrics)

        stats = {
            "entropy_mean": entropy_stats.mean,
            "entropy_std": entropy_stats.std,
            "entropy_threshold": entropy_threshold,
            "error_mean": error_stats.mean,
            "error_std": error_stats.std,
            "error_threshold": error_threshold,
            "covered_bases": self.covered_bases,
        }
        return flagged, stats

    def get_window_for_position(self, chrom: str, pos1: int) -> WindowMetrics:
        start = max(((pos1 - 1) // self.step) * self.step, 0)
        cache_key = (chrom, start)
        if cache_key in self._window_cache:
            return self._window_cache[cache_key]
        with pysam.AlignmentFile(
            self.bam_path, "rb", reference_filename=self.reference_path
        ) as bam:
            end = min(start + self.window_size, self._contig_lengths[chrom])
            metrics = self._compute_metrics(bam, chrom, start, end)
            self._window_cache[cache_key] = metrics
            return metrics
