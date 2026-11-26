"""Small checks for the scientific scoring contract, without cosmology runs."""
import copy
import unittest
import numpy as np
from score import compare


class ScoreContract(unittest.TestCase):
    def setUp(self):
        mask = np.zeros(60, dtype=bool)
        mask[[0, 30, 55]] = True
        self.ref = dict(meta={"point": {"omegam": .3}}, mask=mask,
            icov=np.diag([2., 3., 4.]), dv=np.zeros(60),
            theta_edges_deg=np.array([.1, .2]), ell=np.array([20., 100.]))
        self.ref.update({k: np.ones((1, 2)) for k in ("ee", "bb", "gs", "gg")})
        self.trial = copy.deepcopy(self.ref)

    def test_quadratic_uses_fixed_mask(self):
        self.trial["dv"][[0, 30, 55]] = [.1, .2, .3]
        self.trial["dv"][1] = np.nan  # excluded before the quadratic
        report = compare(self.ref, self.trial, self.ref)
        self.assertAlmostEqual(report["real_space"]["delta_chi2"], .5)
        self.assertFalse(report["real_space"]["passes"])
        self.assertEqual(report["retained_points"], 3)

    def test_missing_retained_value_is_not_dropped(self):
        self.trial["dv"][0] = np.nan
        with self.assertRaisesRegex(ValueError, "nonfinite"):
            compare(self.ref, self.trial, self.ref)

    def test_different_point_is_not_numerical_error(self):
        self.trial["meta"]["point"]["omegam"] = .35
        with self.assertRaisesRegex(ValueError, "different parameter"):
            compare(self.ref, self.trial, self.ref)

    def test_full_masked_precision_agrees_with_reduced(self):
        self.trial["dv"][0] = .1
        covariance = copy.deepcopy(self.ref)
        full = np.zeros((60, 60))
        full[np.ix_(self.ref["mask"], self.ref["mask"])] = self.ref["icov"]
        covariance["icov"] = full
        self.assertEqual(compare(self.ref, self.trial, self.ref)["real_space"],
                         compare(self.ref, self.trial, covariance)["real_space"])


if __name__ == "__main__":
    unittest.main()
