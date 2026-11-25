# -*- coding: utf-8 -*-
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from phageai.core import HostRangeModel, load_panel, predict_pair


class TestSmoke(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.panel = load_panel("kleb")
        cls.model = HostRangeModel(cls.panel)

    def test_panel_shape(self):
        self.assertEqual(self.panel.n_host, 63)
        self.assertEqual(self.panel.n_phage, 52)
        self.assertEqual(self.panel.Y.shape, (63, 52))
        self.assertGreater(int(self.panel.Y.sum()), 0)

    def test_predict_range(self):
        out = predict_pair(self.model, self.panel.phages[0], self.panel.hosts[0])
        self.assertGreaterEqual(out["host_range_prob"], 0.0)
        self.assertLessEqual(out["host_range_prob"], 1.0)
        self.assertIn("feasibility", out)
        self.assertIn("provisional", out["feasibility"])

    def test_ranking(self):
        ranking = self.model.rank(0)
        self.assertEqual(len(ranking), 52)
        scores = [s for _, s in ranking]
        self.assertEqual(scores, sorted(scores, reverse=True))


if __name__ == "__main__":
    unittest.main()
