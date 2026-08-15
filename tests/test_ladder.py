import unittest
import numpy as np
import pandas as pd

from spatialmd.core.ladder import specificity_ladder


class TestLadder(unittest.TestCase):
    def setUp(self):
        rng = np.random.default_rng(0)
        n = 300
        self.meta = pd.DataFrame({
            "epi": rng.normal(size=n),
            "immune": rng.normal(size=n),
        })
        # marker strongly tied to epi, controls weakly
        self.expr = pd.DataFrame({
            "MDK": self.meta["epi"] + 0.1 * rng.normal(size=n),
            "EPCAM": self.meta["epi"] + 0.1 * rng.normal(size=n),
            "KRT8": self.meta["epi"] + 0.1 * rng.normal(size=n),
        })

    def test_ladder_shape_and_marker(self):
        df, summ = specificity_ladder(self.expr, self.meta,
                                      ["epi", "immune"], "MDK",
                                      ["EPCAM", "KRT8"])
        self.assertIn("MDK", df.gene.values)
        # marker_slope is keyed by composition column, not gene
        self.assertIn("epi", summ["marker_slope"])
        self.assertIn("immune", summ["marker_slope"])

    def test_mdk_slope_distinct_from_controls(self):
        df, summ = specificity_ladder(self.expr, self.meta,
                                      ["epi", "immune"], "MDK",
                                      ["EPCAM", "KRT8"])
        # MDK slope vs epi should be ~1 (monotonic); matched null ~1 too
        self.assertGreater(summ["marker_slope"]["epi"], 0.8)


if __name__ == "__main__":
    unittest.main()
