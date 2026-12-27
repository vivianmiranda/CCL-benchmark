"""Checks for the real-space sampling study, without an installed CCL."""
import copy
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from cclbench import project_interpolation as study
from cclbench import project_timing as timing
from scripts import render_performance_table as table


def sample():
    mask = np.array([False, True, True])
    fid = np.array([0., 1., -2.])
    data = {"dv_retained": fid[mask], "meta": {"likelihood": {"lmax_nonlimber": 8}}}
    layout = timing.Layout(True, np.array([1., 2.]), [], [], [], np.array([1, 1, 1]), mask)
    bank = [(data, layout)] * 12
    refs = [dict(index=i, phase="warmup" if i < 2 else "timed", cosmology=str(i))
            for i in range(12)]
    report = dict(case="lsst_y1", references=refs, ccl_settings=dict(ell_max=1000),
                  threads=8, blas_threads=1, provider="CAMB", stage="measure", warmups=2,
                  timed=10, threshold=.2, model="TATT", ccl_commit=table.CCL_COMMIT,
                  setting="c0", reference_identity={}, implementation={}, versions={},
                  controls_sha256="a"*64, selection_sha256="b"*64, binary_sha256="c"*64,
                  mask_sha256="d"*64, precision_sha256="e"*64, logical_cpus=list(range(8)),
                  machine={}, camb_calculation_timed=False)
    return fid, bank, report


def simulate(nodes, seconds, change=0., dense_change=0.):
    fid, bank, report = sample()
    dense = [(fid + [0, dense_change, 0], dense_change**2)] * 12
    ticks = [t for i in range(12) for t in [0., 1000. if i < 2 else seconds]]
    with patch.object(timing, "evaluate", return_value=fid + [0., change, 0.]) as evaluate, \
            patch.object(study, "perf_counter", side_effect=ticks):
        study.measure(bank, dense, np.eye(2), report, nodes)
        assert evaluate.call_args.args[2]["high_ell_nodes"] == nodes
    return report


class SamplingStudy(unittest.TestCase):
    def test_different_directions_can_pass_project_but_fail_interpolation(self):
        trial = simulate(128, 1., change=.3, dense_change=-.3)
        self.assertFalse(trial["passed"])
        self.assertEqual(len(trial["rows"]), 1)
        self.assertLess(trial["rows"][0]["delta_chi2"], .2)
        self.assertAlmostEqual(trial["rows"][0]["interpolation_delta_chi2"], .36)
        self.assertNotIn("mean_seconds", trial)
        self.assertIsNone(table.resolution_result(trial))

    def test_all_resolutions_required_rejected_time_cannot_win(self):
        trials = [simulate(64, .1, change=.5), simulate(128, 2.), simulate(256, 3.)]
        self.assertEqual(table.fastest_grid(trials)["mean_seconds"], 2.)
        with self.assertRaises(ValueError):
            table.fastest_grid(trials[1:])
        for key in ("references", "machine", "logical_cpus"):
            bad = copy.deepcopy(trials)
            bad[2][key] = None
            with self.assertRaises(ValueError):
                table.fastest_grid(bad)
        bad = copy.deepcopy(trials)
        bad[1]["rows"][11]["dense_prediction_sha256"] = "a"*64
        with self.assertRaises(ValueError):
            table.fastest_grid(bad)
        trials[1]["rows"][0]["interpolation_delta_chi2"] = .2
        with self.assertRaises(ValueError):
            table.fastest_grid(trials)

    def test_dense_clock_never_appears_as_a_result(self):
        trials = [simulate(64, 4.), simulate(128, 2.), simulate(256, 3.)]
        control = copy.deepcopy(trials[0])
        control.pop("interpolation")
        for row in control["rows"]:
            row["seconds"] = 1.
        control["mean_seconds"] = 1.  # deliberately faster than every spline
        controls = {"lsst_y1": control}
        self.assertEqual(table.official_measurements(controls, []), {})
        self.assertEqual(table.publishable(controls), {})
        self.assertEqual(table.render_pairs([], controls, controls), "")
        chosen = table.official_measurements(controls, [trials])
        self.assertEqual(chosen["lsst_y1"]["interpolation"]["nodes"], 128)
        self.assertEqual(chosen["lsst_y1"]["mean_seconds"], 2.)
        self.assertEqual(table.official_measurements({}, [trials]), chosen)
        failed = [simulate(n, .1, change=.6) for n in study.NODES]
        self.assertEqual(table.official_measurements(controls, [failed]), {})
        control["rows"][1]["prediction_sha256"] = "b" * 64
        with self.assertRaisesRegex(ValueError, "dense control"):
            table.official_measurements(controls, [trials])

    def test_dense_replay_verified_before_withholding_or_measuring(self):
        fid, bank, report = sample()
        expected = [dict(r, prediction_sha256=timing.array_sha(fid))
                    for r in report["references"]]
        with tempfile.TemporaryDirectory() as dest:
            folder = Path(dest)
            with patch.object(timing, "evaluate", return_value=fid) as evaluate:
                for i in range(3):
                    piece = study.get_dense(folder, bank, expected, np.eye(2), {},
                                            part=i, parts=3)
                    self.assertEqual(len(piece), 4)
                self.assertEqual(evaluate.call_count, 12)
                self.assertEqual(len(study.get_dense(folder, bank, expected, np.eye(2), {})), 12)
                self.assertEqual(evaluate.call_count, 12)
            np.save(folder / "dense-05.npy", -fid)
            with self.assertRaisesRegex(ValueError, "differs"):
                study.get_dense(folder, bank, expected, np.eye(2), {})

    def test_selection_can_supply_the_exact_dense_reference_bank(self):
        fid, bank, report = sample()
        with tempfile.TemporaryDirectory() as dest:
            directory = Path(dest)
            candidate = timing.settings.candidate("c0")
            for data, layout in bank:
                data["meta"]["likelihood"]["lmax"] = 80
            with patch.object(timing, "evaluate", return_value=fid):
                expected = timing.run_series(bank, report["references"], np.eye(2),
                                             candidate, measure=False, save_dense=directory)
            self.assertTrue(timing.passed_series(expected))
            self.assertTrue(all("seconds" not in row for row in expected))
            controls = study.get_dense(directory, bank, expected, np.eye(2), {})
            self.assertEqual([score for _, score in controls], [0.] * 12)

    def test_uses_retained_precision(self):
        fid, bank, _ = sample()
        mask = bank[0][1].mask
        ref = np.array([.5, -3.])
        upper = np.array([[2., 3.], [0., 4.]])
        self.assertEqual(study.score(fid, ref, mask, upper), 32.)
        with self.assertRaises(ValueError):
            study.score(np.ones(3), ref, mask, upper)

    def test_old_and_new_code_receipts_match_only_when_controls_agree(self):
        fid, _, report = sample()
        common = dict(references=report["references"], controls_sha256="a"*64,
                      implementation={"project_timing.py": "new", "ccl_side.py": "fixed"})
        rows = [dict(r, delta_chi2=.01, prediction_sha256=timing.array_sha(fid))
                for r in common["references"]]
        saved = dict(copy.deepcopy(common), stage="select", complete=True, passed=True,
                     attempts=[dict(setting="c0", rows=rows, passed=True)], setting="c0")
        self.assertEqual(study.selected(saved, common).name, "c0")
        saved["implementation"]["project_timing.py"] = study.PRIOR_DENSE
        self.assertEqual(study.selected(saved, common).name, "c0")
        saved["implementation"]["ccl_side.py"] = "changed"
        with self.assertRaises(ValueError):
            study.selected(saved, common)


if __name__ == "__main__":
    unittest.main()
