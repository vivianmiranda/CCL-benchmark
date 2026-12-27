"""Numerical and identity checks for comparing the same CAMB workloads."""
import copy
import unittest

import numpy as np

from cclbench import project_timing as timing
from cclbench.multipole_table import fourier_fkem_modes
from scripts import render_performance_table as table


def records():
    refs = [dict(index=i, phase="warmup" if i < 2 else "timed", cosmology=str(i),
                 point_sha256=f"{i+93:064x}", reference_sha256=f"{i+13:064x}")
            for i in range(12)]
    common = dict(case="roman_fourier", provider="CAMB", model="TATT", complete=True,
                  passed=True, warmups=2, timed=10, threads=8, blas_threads=1,
                  logical_cpus=list(range(8)), machine=dict(cpu_models=["test"]),
                  mask_sha256="a"*64, precision_sha256="b"*64, reference_identity={},
                  camb_calculation_timed=False, references=refs)
    inputs = [dict(r, seconds=800. if i < 2 else float(i),
                   prediction_sha256=r["reference_sha256"]) for i, r in enumerate(refs)]
    native = dict(common, stage="cocoa_measure", rows=inputs, mean_seconds=6.5)
    outputs = [dict(r, seconds=2*r["seconds"], delta_chi2=.1,
                    prediction_sha256=f"{i+42:064x}") for i, r in enumerate(inputs)]
    dense = dict(common, stage="measure", threshold=.2, ccl_commit=table.CCL_COMMIT,
                 binary_sha256="1"*64, selection_sha256="2"*64, controls_sha256="3"*64,
                 ccl_settings={}, setting="c0", versions={}, max_delta_chi2=.1,
                 mean_seconds=13., rows=outputs)
    trial = copy.deepcopy(dense)
    trial["mean_seconds"] = 6.5
    centers = [35.3, 48.9, 67.8, 93.9, 130.1, 180.4]
    trial["fourier_shear"] = dict(centers=centers, cap=225,
                                 integers=fourier_fkem_modes(centers).tolist())
    for r in trial["rows"]:
        r["seconds"] /= 2
    timing.verify_fourier(trial["rows"], dense["rows"])
    return native, dense, trial


class FourierEndpoints(unittest.TestCase):
    def test_bracketing_recovers_full_prefix_linear_interpolation(self):
        x = np.array([35.3, 48.9, 67.8, 93.9, 130.1, 180.4])
        ell = fourier_fkem_modes(x)
        np.testing.assert_array_equal(ell, [35, 36, 48, 49, 67, 68, 93, 94, 130, 131, 180, 181])
        full = np.arange(2., 182.)
        for centers in (x, np.array([2.]), np.array([100.]), np.array([2., 2.4, 2.8, 57., 60.2])):
            short = fourier_fkem_modes(centers)
            self.assertTrue(short[0] < short[-1])
            f = lambda grid: np.sin(grid) / (1. + grid)
            np.testing.assert_array_equal(np.interp(centers, full, f(full)),
                                          np.interp(centers, short, f(short)))
        for bad in ([], [1.], [np.nan], [np.inf], [[5.]]):
            with self.assertRaises(ValueError):
                fourier_fkem_modes(bad)

    def test_no_credit_for_changed_or_missing_outputs(self):
        _, dense, trial = records()
        self.assertIs(table.same_fourier(dense, trial), trial)
        control = {"roman_fourier": dense}
        self.assertEqual(table.official_measurements(control, []), {})
        self.assertIs(table.official_measurements(control, [], trial)["roman_fourier"], trial)
        for i in (0, 11):
            broken = copy.deepcopy(trial)
            row = broken["rows"][i]
            row["prediction_sha256"] = row["dense_prediction_sha256"] = "1"*64
            with self.assertRaises(ValueError):
                timing.verify_fourier(broken["rows"], dense["rows"])
            with self.assertRaises(ValueError):
                table.same_fourier(dense, broken)
        trial["fourier_shear"]["integers"].pop()
        with self.assertRaises(ValueError):
            table.same_fourier(dense, trial)

    def test_reject_any_input_clock_or_machine_mismatch(self):
        native, _, trial = records()
        self.assertEqual(table.paired_seconds(native, trial), 6.5)
        for key, value in (("threads", 1), ("machine", {}), ("logical_cpus", list(range(8,16))),
                           ("provider", "EMUL2"), ("camb_calculation_timed", True),
                           ("mean_seconds", 3.), ("reference_identity", {"other": True}),
                           ("precision_sha256", "f"*64), ("mask_sha256", "0"*64)):
            with self.subTest(key=key), self.assertRaises(ValueError):
                table.paired_seconds({**native, key: value}, trial)
        for i in (1, 8):
            bad = copy.deepcopy(native)
            bad["rows"][i]["prediction_sha256"] = "a"*64
            with self.assertRaises(ValueError):
                table.paired_seconds(bad, trial)
        text = table.render_pairs([dict(kind="2PCF", case="roman_fourier", survey="Roman Fourier")],
                                  {"roman_fourier": native}, {"roman_fourier": trial})
        self.assertIn("| 6.500 | 6.500 | 1.0× | 0.10000 |", text)


if __name__ == "__main__":
    unittest.main()
