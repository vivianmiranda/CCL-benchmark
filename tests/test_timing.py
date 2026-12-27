"""Protocol checks for the focused timing command. No native library required."""
import unittest
from unittest.mock import patch
from types import SimpleNamespace

from cclbench.timing import COUNT, prepare, summarize


def measurements():
    return [dict(index=i, cosmology=f"cosmology-{i}", delta_chi2=0.01,
                 seconds=100.0 if i < 2 else float(i)) for i in range(COUNT)]


class TimingProtocol(unittest.TestCase):
    def test_score_every_point_but_exclude_warmups_from_time(self):
        data = measurements()
        self.assertEqual(summarize(data)["mean_seconds"], 6.5)
        for index in (0, 11):
            data = measurements()
            data[index]["delta_chi2"] = 0.2
            result = summarize(data)
            self.assertFalse(result["passed"])
            self.assertNotIn("mean_seconds", result)

    def test_missing_or_duplicate_input_is_invalid(self):
        data = measurements()
        with self.assertRaises(ValueError):
            summarize(data[:-1])
        data[5]["cosmology"] = data[6]["cosmology"]
        with self.assertRaises(ValueError):
            summarize(data)

    def test_invalid_samples_cannot_vanish_from_the_mean(self):
        for key in ("seconds", "delta_chi2"):
            for value in (float("nan"), -1, float("inf")):
                data = measurements()
                data[7][key] = value
                with self.assertRaises(ValueError):
                    summarize(data)

    @patch("cclbench.timing.run.main")
    def test_prepare_uses_the_benchmark_and_focused_bank(self, driver):
        prepare(SimpleNamespace(model="TATT", runs="runs", covariance="cov.npz",
                                threads=8, resume=False))
        calls = [call.args[0] for call in driver.call_args_list]
        self.assertEqual([args[0] for args in calls], ["forecast", "bank"] + 12 * ["pip"])
        for index, args in enumerate(calls[2:]):
            self.assertEqual(args[-4:], ["--bank", "focused", "--index", str(index)])
