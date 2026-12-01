# -*- coding: utf-8 -*-
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from phageai.detectability import (
    eop_detectability,
    eop_sweep,
    floor_sweep,
    min_detectable_effect,
    min_detectable_eop,
    pod_ceiling,
    replicates_for_pod,
)


class TestDetectability(unittest.TestCase):
    def test_ceiling_monotone(self):
        a = pod_ceiling(1.0, 0.5, 1)
        b = pod_ceiling(1.0, 0.5, 3)
        self.assertGreater(b, a)
        self.assertLessEqual(b, 1.0)

    def test_replicates(self):
        n = replicates_for_pod(1.0, 0.5, 0.8)
        self.assertGreaterEqual(n, 1)
        self.assertGreaterEqual(pod_ceiling(1.0, 0.5, n), 0.8)

    def test_eop(self):
        out = eop_detectability(0.08, 1e-3, 0.5, 3)
        self.assertIn("pod_ceiling", out)
        self.assertGreaterEqual(out["pod_ceiling"], 0.0)
        self.assertLessEqual(out["pod_ceiling"], 1.0)

    def test_below_lod(self):
        out = eop_detectability(1e-4, 1e-3, 0.5, 3)
        self.assertLess(out["pod_ceiling"], 0.5)

    def test_sweep(self):
        rows = eop_sweep([0.001, 0.01, 0.08], sigma=0.5, n_looks=1)
        self.assertEqual(len(rows), 3)
        self.assertLess(rows[0]["pod_ceiling"], rows[1]["pod_ceiling"])
        self.assertLessEqual(rows[1]["pod_ceiling"], rows[2]["pod_ceiling"])

    def test_floor(self):
        e1 = min_detectable_effect(0.5, 1)
        e3 = min_detectable_effect(0.5, 3)
        self.assertGreater(e1, e3)
        eop = min_detectable_eop(1e-3, 0.5, 3)
        self.assertGreater(eop, 1e-3)
        rows = floor_sweep([1, 3, 10], sigma=0.5)
        self.assertGreater(rows[0]["min_eop"], rows[2]["min_eop"])


if __name__ == "__main__":
    unittest.main()
