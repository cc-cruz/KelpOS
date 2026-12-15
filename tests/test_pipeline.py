"""Checks on the parts every result rests on: the low/back states, the time split, and the modelling table."""
import os, sys, unittest
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "scripts"))
import numpy as np
from kelp_table import load, SPLIT
from low_state import states, table, at_risk, expected

NAN = float("nan")


class States(unittest.TestCase):
    def run_one(self, *peaks, **kw):
        state, years_low, seen = states(np.array([peaks], float), **kw)
        return state[0].tolist(), years_low[0].tolist(), seen[0].tolist()

    def test_two_lines(self):
        """Low under 10%, and back only at 25%: a peak in between keeps the state it had."""
        state, years_low, _ = self.run_one(.8, .05, .15, .24, .25, .15, .09)
        self.assertEqual(state, [0, 1, 1, 1, 0, 0, 1])
        self.assertEqual(years_low, [0, 1, 2, 3, 0, 0, 1])

    def test_unknown_year_breaks_a_run(self):
        state, years_low, seen = self.run_one(.8, .05, NAN, .05)
        self.assertEqual(state, [0, 1, -1, 1])
        self.assertEqual(years_low, [0, 1, 0, 1])
        self.assertEqual(seen, [False, True, False, False])

    def test_sustain_ignores_a_one_year_return(self):
        self.assertEqual(self.run_one(.8, .05, .9, .05, sustain=True)[0], [0, 1, 1, 1])


class Table(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.t = load(os.path.join(ROOT, "data", "derived", "cells.nc"))
        cls.d = table(cls.t)[0]

    def test_scale_uses_training_years_only(self):
        """The 95th percentile of scaled canopy before the split is 1 by construction, if nothing later leaks in."""
        p = np.nanpercentile(self.t.z[:, self.t.year < SPLIT], 95, axis=1)
        np.testing.assert_allclose(p, 1, atol=1e-6)

    def test_rule_never_sees_later_years(self):
        """Scrambling every outcome after the split must leave the fitted rule's expectation unchanged."""
        g, cols = at_risk(self.d, "back"), ["temp_vs_normal", "years_low", "peak_before"]
        h = g.copy()
        late = h.year >= SPLIT
        h.loc[late, "y"] = 1 - h.loc[late, "y"]
        self.assertEqual(expected(g, cols)[0], expected(h, cols)[0])

    def test_ordered_south_to_north(self):
        self.assertTrue((np.diff(self.t.lat) >= 0).all())


if __name__ == "__main__":
    unittest.main()
