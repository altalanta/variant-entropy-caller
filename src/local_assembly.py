"""Lightweight local assembly utilities for entropy-augmented calling."""

from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import dataclass
from difflib import SequenceMatcher
from typing import Dict, List, Optional, Tuple

from entropy_scan import WindowMetrics


@dataclass
class VariantCandidate:
    chrom: str
    pos: int
    ref: str
    alt: str
    source: str
    assembly_support: float = 0.0
    contig_id: Optional[str] = None
    window: Optional[WindowMetrics] = None
    allele_balance: float = 0.0
    base_q: float = 0.0
    map_q: float = 0.0
    total_depth: int = 0
    alt_depth: int = 0
    score: float = 0.0
    classification: str = ""


class DeBruijnGraph:
    """Naive De Bruijn graph assembly tailored to short windows."""

    def __init__(self, k: int) -> None:
        self.k = k
        self.graph: Dict[str, Counter[str]] = defaultdict(Counter)
        self.indegree: Counter[str] = Counter()

    def add_sequence(self, seq: str) -> None:
        seq = seq.upper()
        if len(seq) < self.k:
            return
        for i in range(len(seq) - self.k + 1):
            kmer = seq[i : i + self.k]
            prefix = kmer[:-1]
            suffix = kmer[1:]
            self.graph[prefix][suffix] += 1
            self.indegree[suffix] += 1

    def assemble(self, max_contigs: int = 25) -> List[Tuple[str, float]]:
        contigs: List[Tuple[str, float]] = []
        visited_edges = set()
        nodes = set(self.graph.keys()) | set(self.indegree.keys())
        for node in nodes:
            out_neighbors = self.graph.get(node)
            indeg = self.indegree.get(node, 0)
            outdeg = sum(out_neighbors.values()) if out_neighbors else 0
            if outdeg == 0:
                continue
            if indeg != 1 or (out_neighbors and len(out_neighbors) != 1):
                contig = self._walk(node, visited_edges)
                if contig:
                    contigs.append(contig)
            if len(contigs) >= max_contigs:
                break
        if len(contigs) < max_contigs:
            for node in nodes:
                if all(((node, nxt) in visited_edges) for nxt in self.graph.get(node, [])):
                    continue
                contig = self._walk(node, visited_edges)
                if contig:
                    contigs.append(contig)
                if len(contigs) >= max_contigs:
                    break
        return contigs

    def _walk(
        self, start: str, visited_edges: set
    ) -> Optional[Tuple[str, float]]:
        current = start
        sequence = current
        support = float("inf")
        while True:
            neighbors = self.graph.get(current)
            if not neighbors:
                break
            next_node, weight = max(neighbors.items(), key=lambda item: item[1])
            edge = (current, next_node)
            if edge in visited_edges:
                break
            visited_edges.add(edge)
            support = min(support, float(weight))
            sequence += next_node[-1]
            indeg = self.indegree.get(next_node, 0)
            out_neighbors = self.graph.get(next_node)
            if not out_neighbors or indeg != 1 or len(out_neighbors) != 1:
                current = next_node
                continue
            current = next_node
        if len(sequence) <= self.k:
            return None
        return sequence, support if support != float("inf") else 0.0


def derive_variants_from_contig(
    chrom: str,
    window_start: int,
    ref_seq: str,
    contig_seq: str,
) -> List[VariantCandidate]:
    matcher = SequenceMatcher(None, ref_seq, contig_seq)
    variants: List[VariantCandidate] = []
    for tag, i1, i2, j1, j2 in matcher.get_opcodes():
        if tag == "equal":
            continue
        global_pos = window_start + i1
        if tag == "replace":
            ref = ref_seq[i1:i2]
            alt = contig_seq[j1:j2]
            if not ref or not alt:
                continue
            variants.append(
                VariantCandidate(
                    chrom=chrom,
                    pos=global_pos + 1,
                    ref=ref,
                    alt=alt,
                    source="assembly",
                )
            )
        elif tag == "delete":
            deleted = ref_seq[i1:i2]
            if i1 == 0:
                continue
            anchor_base = ref_seq[i1 - 1]
            variants.append(
                VariantCandidate(
                    chrom=chrom,
                    pos=window_start + i1,
                    ref=anchor_base + deleted,
                    alt=anchor_base,
                    source="assembly",
                )
            )
        elif tag == "insert":
            inserted = contig_seq[j1:j2]
            if i1 == 0:
                continue
            anchor_base = ref_seq[i1 - 1]
            variants.append(
                VariantCandidate(
                    chrom=chrom,
                    pos=window_start + i1,
                    ref=anchor_base,
                    alt=anchor_base + inserted,
                    source="assembly",
                )
            )
    return variants
