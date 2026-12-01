# -*- coding: utf-8 -*-
import sys
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from phageai.cocktail import brute_force_cocktail, greedy_cocktail
from phageai.pkpd import simulate
from phageai.safety import (
    assess_host_safety,
    assess_phage_safety,
    assess_safety,
    assess_safety_from_outputs,
    parse_amrfinder,
    parse_phispy,
)
from phageai.uncertainty import (
    conformal_set,
    conformal_threshold,
    coverage,
    cross_fitted_isotonic,
    ece,
)


class TestSupplements(unittest.TestCase):
    def test_safety(self):
        self.assertEqual(assess_safety(["integrase", "holin"])["band"], "high")
        self.assertEqual(assess_safety(["holin", "endolysin"])["band"], "low")
        self.assertEqual(assess_safety(["beta-lactamase"])["band"], "high")

    def test_real_annotation_parsers(self):
        base = Path(__file__).parent / "fixtures"
        pp = parse_phispy(str(base / "phispy_output.txt"))
        self.assertEqual(pp["prophages"], 2)
        hits = parse_amrfinder(str(base / "amrfinder.tsv"))
        self.assertGreaterEqual(len(hits["amr"]), 2)
        self.assertGreaterEqual(len(hits["virulence"]), 1)
        report = assess_safety_from_outputs(
            str(base / "phispy_output.txt"), str(base / "amrfinder.tsv")
        )
        self.assertEqual(report["band"], "high")
        self.assertIn("prophage", " ".join(report["reasons"]))

    def test_real_annotation_outputs(self):
        base = Path(__file__).parent / "fixtures" / "real"
        report = assess_host_safety(
            str(base / "phispy_kp.tsv"), str(base / "amrfinder_kp.tsv")
        )
        self.assertEqual(report["band"], "high")
        self.assertGreaterEqual(len(report["hits"]["amr"]), 4)
        self.assertGreaterEqual(len(report["hits"]["virulence"]), 2)
        self.assertIn("prophage", " ".join(report["reasons"]))

    def test_phage_safety_domain(self):
        base = Path(__file__).parent / "fixtures" / "real"
        t7 = assess_phage_safety(
            ["tail fiber", "lysozyme", "DNA polymerase"],
            str(base / "amrfinder_t7.tsv"),
        )
        self.assertEqual(t7["band"], "low")
        t4 = assess_phage_safety(
            ["tail fiber", "lysozyme", "DNA polymerase"],
            str(base / "amrfinder_t4.tsv"),
        )
        self.assertEqual(t4["band"], "high")  # T4 carries a real dfr AMR gene
        host = assess_host_safety(
            str(base / "phispy_kp.tsv"), str(base / "amrfinder_kp.tsv")
        )
        self.assertEqual(host["band"], "high")

    def test_isotonic_reduces_ece(self):
        rng = np.random.default_rng(3)
        y = rng.binomial(1, 0.3, 3000)
        p = np.where(y == 1, 0.85, 0.35) + rng.normal(0, 0.02, 3000)
        p = np.clip(p, 0.01, 0.99)
        raw = ece(y, p)
        cal = ece(y, cross_fitted_isotonic(y, p))
        self.assertLess(cal, raw)

    def test_ece(self):
        y = np.array([0, 1, 0, 1])
        p = np.array([0.0, 1.0, 0.0, 1.0])
        self.assertAlmostEqual(ece(y, p), 0.0)

    def test_conformal(self):
        rng = np.random.default_rng(0)
        p_cal = rng.uniform(0.05, 0.95, 500)
        y_cal = (rng.uniform(size=500) < p_cal).astype(int)
        q = conformal_threshold(y_cal, p_cal, alpha=0.1)
        self.assertTrue(0 <= q <= 1)
        sets = [conformal_set(p, q) for p in p_cal[:100]]
        self.assertGreaterEqual(coverage(y_cal[:100], sets), 0.8)
        self.assertIn(1, conformal_set(0.99, 0.5))

    def test_pkpd(self):
        r = simulate(dose=1e9, k=1e-9, n_doses=3, duration=48)
        self.assertGreater(r["peak"], 0)
        self.assertGreater(r["final_kill_log10"], 0)
        self.assertGreater(r["time_above_threshold"], 0)

    def test_cocktail(self):
        Y = np.array([[1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 0]])
        g = greedy_cocktail(Y, k=3)
        b = brute_force_cocktail(Y, k=3)
        self.assertEqual(g["covered_hosts"], 4)
        self.assertEqual(b["covered_hosts"], 4)


if __name__ == "__main__":
    unittest.main()
