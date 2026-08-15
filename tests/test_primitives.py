import unittest
import numpy as np

from spatialmd.core.primitives import (
    niche_statistic, label_perm_null, spearman_slope,
    make_toroidal_shifts, apply_toroidal_shift)


class TestPrimitives(unittest.TestCase):
    def test_niche_statistic_basic(self):
        comp = np.array([1.0, 1.0, 0.0, 0.0])
        hi = np.array([True, True, False, False])
        # mean(hi)=1.0, mean(lo)=0.0 -> 1.0
        self.assertAlmostEqual(niche_statistic(comp, hi), 1.0, places=6)

    def test_niche_statistic_empty(self):
        comp = np.array([1.0, 2.0])
        self.assertTrue(np.isnan(niche_statistic(comp, np.array([True, True]))))
        self.assertTrue(np.isnan(niche_statistic(comp, np.array([False, False]))))

    def test_label_perm_null_preserves_mass(self):
        rng = np.random.default_rng(0)
        comp = rng.normal(size=200)
        lab = np.zeros(200, bool)
        lab[:20] = True
        res = label_perm_null(comp, lab, 500, seed=1)
        self.assertEqual(res["n_null"], 500)
        self.assertTrue(np.isfinite(res["z"]))
        self.assertTrue(0.0 <= res["p_value"] <= 1.0)

    def test_spearman_monotonic(self):
        x = np.arange(50)
        y = 3 * x + 1
        self.assertAlmostEqual(spearman_slope(x, y), 1.0, places=6)
        self.assertAlmostEqual(spearman_slope(x, -y), -1.0, places=6)

    def test_toroidal_shift_roundtrip(self):
        g = np.arange(25).reshape(5, 5).astype(float)
        shifts = make_toroidal_shifts(5, 5, 10, min_shift=2, seed=3)
        self.assertEqual(len(shifts), 10)
        s = shifts[0]
        rolled = apply_toroidal_shift(g, s)
        back = apply_toroidal_shift(rolled, (-s[0], -s[1]))
        np.testing.assert_array_equal(g, back)


if __name__ == "__main__":
    unittest.main()
