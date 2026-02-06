#!/usr/bin/env python3

"""Unit tests for entropy-aware helper utilities."""

import sys
from pathlib import Path

import types
import unittest

SRC_DIR = Path(__file__).resolve().parents[1] / "src"
sys.path.insert(0, str(SRC_DIR))

# Provide a minimal pysam stub so helper-only tests can run without HTSlib.
if "pysam" not in sys.modules:
    pysam_stub = types.SimpleNamespace(
        AlignmentFile=object,
        FastaFile=object,
        VariantFile=object,
        tabix_index=lambda *args, **kwargs: None,
    )
    sys.modules["pysam"] = pysam_stub

from entropy_scan import clamp, shannon_entropy  # noqa: E402
from local_assembly import DeBruijnGraph, VariantCandidate  # noqa: E402
from scoring import ti_tv_ratio  # noqa: E402


class TestEntropyHelpers(unittest.TestCase):
    def test_shannon_entropy(self):
        self.assertAlmostEqual(shannon_entropy([10, 10]), 1.0, places=3)
        self.assertEqual(shannon_entropy([]), 0.0)

    def test_debruijn_graph(self):
        graph = DeBruijnGraph(k=4)
        graph.add_sequence("AAGGTCC")
        graph.add_sequence("AAGGTGC")
        contigs = graph.assemble()
        self.assertTrue(any(seq.startswith("AAGGT") for seq, _ in contigs))

    def test_ti_tv_ratio(self):
        snv = VariantCandidate("chr1", 10, "A", "G", "baseline")
        snv2 = VariantCandidate("chr1", 11, "C", "A", "baseline")
        self.assertGreater(ti_tv_ratio([snv]), 0)
        self.assertGreaterEqual(ti_tv_ratio([snv, snv2]), 0)

    def test_clamp(self):
        self.assertEqual(clamp(1.5, 0, 1), 1)
        self.assertEqual(clamp(-1, 0, 1), 0)


if __name__ == "__main__":
    unittest.main()
