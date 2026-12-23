import unittest

import numpy as np

from cclbench import survey
from cclbench import points
from cclbench.cosmolike_side import canonical_point


class BankTests(unittest.TestCase):
    def test_joint_tatt_fisher_at_nonzero_a2(self):
        center = points.fiducial(survey, model="TATT")
        self.assertEqual(len(points.names("NLA")), 29)
        self.assertEqual(len(points.names("TATT")), 32)
        self.assertNotEqual(center["A2"], 0.)
        def prediction(point):
            base = points.point_vector(point, "NLA")
            return np.r_[base, point["A2"], point["A2"]*point["eta2"],
                         point["BTA"]]
        metric = {"covariance": np.eye(32), "mask": np.ones(32, dtype=bool)}
        f = points.build_fisher(prediction, metric, survey=survey, model="TATT")
        self.assertEqual(f["derivatives"].shape, (32, 32))
        self.assertGreater(np.linalg.eigvalsh(f["fisher"])[0], 0.)
        self.assertAlmostEqual(f["derivatives"][30, 30], center["A2"])

    def test_banks_deterministic_and_screened(self):
        center = points.fiducial(survey, model="TATT")
        order = points.names("TATT")
        f = dict(names=np.array(order), center=points.point_vector(center, "TATT"),
                 covariance=np.eye(32)*1e-6)
        sigma = lambda p: .81
        a = points.generate_banks(f, survey=survey, model="TATT",
                                  sigma8_fn=sigma, seed=23)
        b = points.generate_banks(f, survey=survey, model="TATT",
                                  sigma8_fn=sigma, seed=23)
        self.assertEqual(a, b)
        self.assertEqual([len(a["banks"][k]) for k in ("focused", "broad", "held")],
                         [25, 25, 25])
        for bank in a["banks"].values():
            for row in bank:
                self.assertTrue(points.screen(row["point"],
                    fiducial_point=center, sigma8=row["sigma8"]))
                self.assertAlmostEqual(row["point"]["wa"],
                    row["point"]["w0pwa"]-row["point"]["w"])
        for row in a["banks"]["held"]:
            for name in ("omegam", "As_1e9", *(f"b1_{i}" for i in range(1, 6))):
                self.assertEqual(row["point"][name], center[name])
        cp = canonical_point(center, model="TATT")
        self.assertEqual(cp["LSST_A2_1"], center["A2"])
        self.assertEqual(cp["LSST_M5"], center["m_5"])


if __name__ == "__main__":
    unittest.main()
