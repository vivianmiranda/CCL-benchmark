"""Small protocol tests for native CoCoA timing; no installation is loaded."""

import json
from pathlib import Path
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, patch

import numpy as np

from cclbench import project_cocoa as cocoa
from cclbench import project_export as export
from cclbench import project_timing as timing


class NativeTiming(unittest.TestCase):
    def test_checks_all_installed_inputs_without_requiring_exporter_source(self):
        paths = {"mcmc": Path("mcmc.yaml"), "interface": Path("interface.so")}
        identities = {"mcmc_sha256": "a", "interface_sha256": "b",
                      "exporter_sha256": "older-exporter"}
        with patch.object(export, "file_sha", side_effect=["a", "b"]):
            cocoa.check_files(paths, identities)
        with patch.object(export, "file_sha", side_effect=["a", "changed"]):
            with self.assertRaisesRegex(ValueError, "interface"):
                cocoa.check_files(paths, identities)

    def test_recreates_exact_twelve_exported_points(self):
        base = {"As_1e9": 2.1, "x": 4.}
        model = SimpleNamespace(
            info=lambda: {"params": {key: {"ref": value} for key, value in base.items()}},
            parameterization=SimpleNamespace(sampled_params=lambda: tuple(base)))
        items = []
        for index in range(timing.COUNT):
            amplitude = base["As_1e9"] * (1 + .001 * (index - 5.5))
            items.append(({"meta": {"physical_point": dict(base, As_1e9=amplitude),
                                    "as_1e9": amplitude}}, None))
        self.assertEqual(cocoa.check_points(items, model, {}),
                         [item["meta"]["physical_point"] for item, _ in items])
        items[3][0]["meta"]["physical_point"]["x"] = 5.
        with self.assertRaisesRegex(ValueError, "Point 3"):
            cocoa.check_points(items, model, {})

    def test_times_only_original_prediction_and_verifies_exact_hash(self):
        mask = np.array([True, False])
        prediction = np.array([1., 0.])
        digest = export.array_sha(prediction)
        like = SimpleNamespace(get_datavector=Mock(return_value=prediction))
        cache_flags = []

        def loglikes(point, *, cached, return_derived):
            cache_flags.append(cached)
            like.get_datavector(x=point["x"])
            return np.array([-1.])

        model = SimpleNamespace(loglikes=loglikes)
        interface = SimpleNamespace(get_mask=lambda: mask)
        data = {"meta": {"point": {"x": 1.}, "likelihood": {"IA_model": 1}}}
        items = [(data, SimpleNamespace(mask=mask)) for _ in range(2)]
        refs = [dict(index=i, phase="warmup", reference_sha256=digest) for i in range(2)]
        original = like.get_datavector
        with patch.object(export, "metadata_point", return_value=({"x": 1.}, {"IA_model": 1})):
            rows = cocoa.measure_series(model, like, interface, None, "LSST", items,
                                        refs, [{"x": 1.}, {"x": 2.}])
        self.assertIs(like.get_datavector, original)
        self.assertEqual(cache_flags, [False, False])
        self.assertEqual(original.call_count, 2)
        self.assertTrue(all(row["matches"] and row["prediction_sha256"] == digest
                            and row["seconds"] > 0 for row in rows))
        refs[1]["reference_sha256"] = "different"
        with patch.object(export, "metadata_point", return_value=({"x": 1.}, {"IA_model": 1})):
            rows = cocoa.measure_series(model, like, interface, None, "LSST", items,
                                        refs, [{"x": 1.}, {"x": 2.}])
        self.assertTrue(rows[0]["matches"])
        self.assertFalse(rows[1]["matches"])
        self.assertEqual(rows[1]["prediction_sha256"], digest)
        self.assertNotIn("mean_seconds", cocoa.summarize(rows))

    def test_summary_excludes_warmups_and_requires_all_twelve_hashes(self):
        rows = [dict(index=i, matches=True, seconds=100. if i < 2 else float(i))
                for i in range(timing.COUNT)]
        result = cocoa.summarize(rows)
        self.assertTrue(result["complete"] and result["passed"])
        self.assertEqual(result["mean_seconds"], 6.5)
        self.assertEqual(result["median_seconds"], 6.5)
        rows[0]["matches"] = False
        self.assertFalse(cocoa.summarize(rows)["complete"])

    def test_relative_bank_paths_are_resolved_before_changing_to_cocoa(self):
        with patch.object(cocoa.os, "chdir"), patch.object(cocoa, "measure", return_value=0) as measure:
            self.assertEqual(cocoa.main(["--cocoa", ".", "--output", "new.json",
                                         "bank/00.npz"]), 0)
        self.assertEqual(measure.call_args.args[2], [Path("bank/00.npz").resolve()])


if __name__ == "__main__":
    unittest.main()
