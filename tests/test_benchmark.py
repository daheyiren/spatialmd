import unittest

from spatialmd.sim.benchmark import run_benchmark


class TestBenchmark(unittest.TestCase):
    def test_head_to_head_metrics(self):
        res = run_benchmark(n=20, seed=5, n_perm_label=200)
        # both methods should catch the true axis (high sensitivity)
        self.assertGreaterEqual(res["ours_sensitivity"], 0.8)
        self.assertGreaterEqual(res["hashimoto_sensitivity"], 0.8)
        # ours must have strictly lower false-positive rate than hashimoto
        self.assertLess(res["ours_false_pos"], res["hashimoto_false_pos"])
        self.assertTrue(res["ours_fpr_lower_than_hashimoto"])


if __name__ == "__main__":
    unittest.main()
