import unittest

import numpy as np

from cclbench.compare import (THRESHOLD, calibrate_spectra, negative_controls,
                              score, score_bank, select_first, shared_transform)
from cclbench.project_covariance import project_covariance, project_mask


class SharedTransformTests(unittest.TestCase):
    def test_r_bb_ell1_and_calibration(self):
        # Native operator order is xi+, xi-, gamma_t, w; choose individual
        # columns so each convention is independently observable.
        ell = np.arange(1, 4, dtype=float)
        op = np.zeros((4, 1, 4))
        op[0, 0, 2] = op[1, 0, 2] = op[2, 0, 2] = 1.
        op[3, 0, 1] = 1.
        raw = dict(ee=np.array([[3., 4., 5.]]),
                   bb=np.array([[0., 2., 0.]]),
                   gs=np.array([[0., 6., 0.]]), gg=np.array([[7., 0., 0.]]))
        point = {"LSST_M1": .1}
        spec = calibrate_spectra(raw, point, ss_pairs=[(0, 0)], gs_pairs=[(0, 0)])
        r = np.sqrt(2/3)
        expected = np.array([6*1.1**2*r*r, 2*1.1**2*r*r, 6*1.1*r, 7.])
        np.testing.assert_allclose(shared_transform(ell, spec, op), expected)
        np.testing.assert_array_equal(raw["ee"], [[3., 4., 5.]])
        # Removing BB or the dipole gives detectably different answers.
        missing_bb = {**spec, "bb": np.zeros_like(spec["bb"])}
        self.assertGreater(abs(shared_transform(ell, missing_bb, op)[1]-expected[1]), 1.)
        missing_ell1 = {**spec, "gg": np.array([[0., 0., 0.]])}
        self.assertEqual(shared_transform(ell, missing_ell1, op)[3], 0.)

    def test_full_integer_range_required(self):
        s = dict(ee=np.zeros((1, 2)), bb=np.zeros((1, 2)),
                 gs=np.zeros((1, 2)), gg=np.zeros((1, 2)))
        with self.assertRaises(ValueError):
            shared_transform(np.array([2., 3.]), s, np.zeros((4, 1, 4)))


class ScoringTests(unittest.TestCase):
    def test_marginal_uses_covariance_subblock(self):
        # The inverse's diagonal block would yield 4/3 for xip. Correct
        # marginal C_xip^-1 yields exactly 1.
        c = np.eye(4)
        c[0, 1] = c[1, 0] = .5
        reference = {"dv": np.zeros(4)}
        candidate = {"dv": np.array([1., 0., 0., 0.])}
        cov = {"cov": c, "mask": np.ones(4, dtype=bool),
               "theta_edges_deg": np.array([1., 2.]),
               "nss": 1, "ngs": 1, "ngg": 1}
        result = score(reference, candidate, cov)
        self.assertAlmostEqual(result["marginal_delta_chi2"]["xip"], 1.)
        self.assertAlmostEqual(result["delta_chi2"], 4/3)

    def test_bank_gate_and_negative_controls(self):
        prov = {"pyccl_module": "release", "git_commit": None}
        rows = [dict(bank="focused", delta_chi2=.1, passes=True, provenance=prov)
                for _ in range(25)]
        rows.append(dict(bank="broad", delta_chi2=9., passes=False, provenance=prov))
        report = score_bank(rows, stage="test_a")
        self.assertTrue(report["focused_pass"])
        self.assertEqual(select_first([report]), report)
        with self.assertRaises(ValueError):
            score_bank(rows+[dict(bank="held", passes=True,
                                  provenance={"pyccl_module": "branch"})], stage="test_a")
        controls = negative_controls(dict(lens_bias_1pct=.3,
            limber_only_clustering=2., shear_or_ia_1pct=.4,
            tatt_a2_bta_or_bb=.5))
        self.assertTrue(all(row["fails_gate"] for row in controls.values()))
        with self.assertRaises(AssertionError):
            negative_controls(dict(lens_bias_1pct=.1, limber_only_clustering=2.,
                shear_or_ia_1pct=.4, tatt_a2_bta_or_bb=.5))

    def test_common_shear_gate_is_exact_and_bin1_is_diagnostic_only(self):
        required = dict(lens_bias_1pct=.2, limber_only_clustering=.2,
                        shear_or_ia_1pct=.2, tatt_a2_bta_or_bb=.2)
        accepted = negative_controls(required)
        self.assertEqual(THRESHOLD, .2)
        self.assertEqual(set(accepted), set(required))
        self.assertTrue(all(row["fails_gate"] for row in accepted.values()))
        with self.assertRaises(AssertionError):
            negative_controls({**required, "shear_or_ia_1pct": .2 - 1e-12})
        with self.assertRaises(ValueError):
            negative_controls({k: v for k, v in required.items()
                               if k != "shear_or_ia_1pct"} |
                              {"shear_bin1_1pct": 8.0})
        with self.assertRaises(ValueError):
            negative_controls({**required, "shear_bin1_1pct": 8.0})


def test_discarded_rows_are_marginalized_in_precision_input():
    raw = np.eye(4)
    raw[0, 1] = raw[1, 0] = .5
    cov = dict(icov=np.linalg.inv(raw), mask=[True, False, True, True],
               theta_edges_deg=[1., 2.], nss=1, ngs=1, ngg=1)
    ref, trial = dict(dv=np.zeros(4)), dict(dv=[1., 100., 0., 0.])
    result = score(ref, trial, cov)
    np.testing.assert_allclose(result["delta_chi2"], 1.)
    with np.testing.assert_raises(ValueError):
        score(ref, trial, {**cov, "mask": [False]*4})


def test_nonfinite_or_indefinite_controls_do_not_count_as_detection():
    with np.testing.assert_raises(ValueError):
        negative_controls(dict(lens_bias_1pct=np.inf, limber_only_clustering=1.,
            shear_or_ia_1pct=.4, tatt_a2_bta_or_bb=.5))
    cov = dict(cov=np.diag([1., -1., 1., 1.]), mask=[True]*4,
               theta_edges_deg=[1., 2.], nss=1, ngs=1, ngg=1)
    with np.testing.assert_raises(np.linalg.LinAlgError):
        score(dict(dv=np.zeros(4)), dict(dv=np.ones(4)), cov)


def test_project_m1_mask_requires_indexed_exact_1560_959_layout(tmp_path):
    expected = np.arange(1560) < 959
    path = tmp_path / "M1.mask"
    np.savetxt(path, np.column_stack((np.arange(1560), expected.astype(int))), fmt="%d")
    np.testing.assert_array_equal(project_mask(path, expected), expected)
    wrong = expected.copy()
    wrong[0] = False
    with np.testing.assert_raises_regex(ValueError, "differs"):
        project_mask(path, wrong)
    rows = path.read_text().splitlines()
    rows[1] = rows[0]
    path.write_text("\n".join(rows) + "\n")
    with np.testing.assert_raises_regex(ValueError, "complete indexed"):
        project_mask(path, expected)


def test_project_covariance_requires_complete_spd_triangle_and_matching_reverse(tmp_path):
    mask = np.ones(3, dtype=bool)
    rows = [f"{i} {j} 0 0 0 0 0 0 {2 if i == j else 0} 0"
            for i in range(3) for j in range(i, 3)]
    path = tmp_path / "cov.txt"
    path.write_text("\n".join(rows + ["1 0 0 0 0 0 0 0 0 0"]) + "\n")
    np.testing.assert_array_equal(project_covariance(path, mask), np.eye(3) * 2)
    path.write_text("\n".join(rows + ["1 0 0 0 0 0 0 0 1 0"]) + "\n")
    with np.testing.assert_raises_regex(ValueError, "Conflicting"):
        project_covariance(path, mask)
    path.write_text("\n".join(rows[:-1]) + "\n")
    with np.testing.assert_raises_regex(ValueError, "Incomplete"):
        project_covariance(path, mask)
    for index in ("-1", "1.5", "3", "nan"):
        path.write_text("\n".join([f"{index} 0 0 0 0 0 0 0 2 0", *rows[1:]]))
        with np.testing.assert_raises(ValueError):
            project_covariance(path, mask)
    rows[0] = "0 0 0 0 0 0 0 0 -2 0"
    path.write_text("\n".join(rows) + "\n")
    with np.testing.assert_raises(np.linalg.LinAlgError):
        project_covariance(path, mask)
