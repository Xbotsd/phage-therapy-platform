# -*- coding: utf-8 -*-
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from phageai.core import HostRangeModel, load_panel, predict_pair
from phageai.immunity import (
    clearance_second_order,
    effective_exposure,
    immune_interference_risk,
    neutralization_fraction,
)


class TestImmunity(unittest.TestCase):
    def test_neutralization(self):
        self.assertEqual(neutralization_fraction(0, 100), 0.0)
        self.assertAlmostEqual(neutralization_fraction(100, 100), 0.5)
        self.assertGreater(neutralization_fraction(300, 100), 0.7)

    def test_clearance(self):
        c0, k = 1e9, 1e-9
        self.assertEqual(clearance_second_order(c0, k, 0), c0)
        self.assertLess(clearance_second_order(c0, k, 3600), c0)
        self.assertGreater(clearance_second_order(c0, k, 60), clearance_second_order(c0, k, 3600))

    def test_exposure(self):
        a = effective_exposure(1e9, 1e-9, 60, 0, 100)
        b = effective_exposure(1e9, 1e-9, 60, 100, 100)
        self.assertAlmostEqual(a * 0.5, b, places=6)

    def test_route_risk(self):
        iv = immune_interference_risk("intravenous", 0.3, True, "myovirus")
        top = immune_interference_risk("topical", 0.3, True, "myovirus")
        self.assertGreater(iv["score"], top["score"])
        self.assertIn(iv["band"], {"low", "moderate", "high"})

    def test_predict_pair_titer(self):
        panel = load_panel("kleb")
        model = HostRangeModel(panel)
        a = predict_pair(model, panel.phages[0], panel.hosts[0])
        b = predict_pair(model, panel.phages[0], panel.hosts[0], anti_phage_titer=100, ic50=100)
        self.assertAlmostEqual(b["eop_effective"], a["eop_pred"] * 0.5, places=4)
        self.assertIn("immune_interference", a)

    def test_upper_bound_ic50(self):
        panel = load_panel("kleb")
        model = HostRangeModel(panel)
        conservative = predict_pair(model, panel.phages[0], panel.hosts[0], anti_phage_titer=50, ic50=200)
        upper = predict_pair(model, panel.phages[0], panel.hosts[0], anti_phage_titer=50, ic50=4)
        self.assertGreater(upper["neutralization"], conservative["neutralization"])
        self.assertLess(upper["eop_effective"], conservative["eop_effective"])


if __name__ == "__main__":
    unittest.main()
