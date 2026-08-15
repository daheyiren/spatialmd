import unittest

from spatialmd.sim.benchmark import generate_scenario, evaluate_one, DEFAULT_TARGETS
from spatialmd.methods.ours import run_ours
from spatialmd.methods.hashimoto import run_hashimoto


class TestMethods(unittest.TestCase):
    def test_s1_ours_flags_specific(self):
        d = generate_scenario("S1", seed=11)
        r = evaluate_one(d, n_perm_label=300)
        self.assertTrue(r["ours_specific"])
        self.assertTrue(r["hashimoto_detected"])

    def test_s2_ours_flags_confounded_not_specific(self):
        d = generate_scenario("S2", seed=11)
        r = evaluate_one(d, n_perm_label=300)
        # ours correctly does NOT call it specific
        self.assertFalse(r["ours_specific"])
        # hashimoto false-positives (detects the confounded axis)
        self.assertTrue(r["hashimoto_detected"])

    def test_run_ours_returns_frames(self):
        d = generate_scenario("S1", seed=3)
        out = run_ours(d["expr"], d["meta"], DEFAULT_TARGETS, marker="MDK",
                       control_genes=d["control_genes"], epi_col=d["epi_col"],
                       n_perm_label=200)
        self.assertIn("assoc", out)
        self.assertIn("ladder", out)
        self.assertEqual(len(out["assoc"]), len(DEFAULT_TARGETS))

    def test_run_hashimoto_returns_frames(self):
        d = generate_scenario("S1", seed=3)
        out = run_hashimoto(d["expr"], d["meta"], DEFAULT_TARGETS, marker="MDK",
                            epi_col=d["epi_col"], n_perm_label=200)
        self.assertIn("axis", out)
        self.assertTrue(out["axis"].shape[0] == len(DEFAULT_TARGETS))


if __name__ == "__main__":
    unittest.main()
