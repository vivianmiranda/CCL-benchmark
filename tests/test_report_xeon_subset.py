"""Standard-library checks of the published Xeon subset receipts and report."""

import hashlib
import json
from pathlib import Path
import subprocess
import sys
import unittest
from unittest.mock import patch

from scripts import report_xeon_subset as report


class XeonSubsetReportTest(unittest.TestCase):
    def setUp(self):
        self.files = {path.name: path.read_bytes() for path in report.DEFAULT_RECORDS.glob("*.json")}

    def change(self, filename, edit):
        data = json.loads(self.files[filename])
        edit(data)
        self.files[filename] = json.dumps(data).encode()
        manifest = json.loads(self.files["provenance.json"])
        manifest["records_sha256"][filename] = hashlib.sha256(self.files[filename]).hexdigest()
        self.files["provenance.json"] = json.dumps(manifest).encode()

    def build_from_files(self):
        with patch.object(Path, "read_bytes", autospec=True,
                          side_effect=lambda path: self.files[path.name]):
            return report.build_report(report.DEFAULT_RECORDS)

    def test_recalculates_the_published_table(self):
        result = report.build_report(report.DEFAULT_RECORDS)
        self.assertEqual((result["mask"]["retained"], result["warmups"], result["timed_points"]),
                         (959, 2, 10))
        expected = {
            "NLA": (0.018838964601763725, 0.10443462240145891, 59.29446128899872),
            "TATT": (0.021978213825846662, 0.19591918329970212, 90.21770593419933),
        }
        for model, (chi2, native, ccl) in expected.items():
            row = result["models"][model]
            self.assertEqual(row["scored_points"], 12)
            self.assertAlmostEqual(row["max_delta_chi2"], chi2)
            self.assertAlmostEqual(row["native_seconds"]["mean"], native)
            self.assertAlmostEqual(row["ccl_seconds"]["mean"], ccl)

        markdown = report.markdown(result)
        self.assertIn("synthetic LSST Y1 Fisher covariance on 959 retained", markdown)
        self.assertIn("survey speed ratios", markdown)
        self.assertIn("| TATT | c0 | 0.0220 | 0.196 | 0.104 | 0.092–0.942 | 90.2 |", markdown)

    def test_cli_regenerates_json_from_another_working_directory(self):
        result = subprocess.run([sys.executable, "-B", report.__file__, "--json"],
                                cwd=Path(report.__file__).parent, check=True, capture_output=True, text=True)
        payload = json.loads(result.stdout)
        self.assertEqual(payload, report.build_report(report.DEFAULT_RECORDS))

    def test_rejects_changed_record_bytes(self):
        self.files["native-tatt.json"] += b"\n"
        with self.assertRaisesRegex(ValueError, "native-tatt.json SHA-256 mismatch"):
            self.build_from_files()

    def test_rejects_truncated_rows_even_if_hashed(self):
        self.change("native-nla.json", lambda data: data["rows"].pop())
        with self.assertRaisesRegex(ValueError, "must have 12 rows"):
            self.build_from_files()

    def test_rejects_model_and_build_mismatches_even_if_hashed(self):
        original = self.files.copy()
        self.change("native-nla.json", lambda data: data.update(model="TATT"))
        with self.assertRaisesRegex(ValueError, "model or physical CPU mismatch"):
            self.build_from_files()
        self.files = original
        self.change("ccl-tatt-c0.json",
                    lambda data: data["ccl_provenance"].update(binary_sha256="0" * 64))
        with self.assertRaisesRegex(ValueError, "CCL build identities differ"):
            self.build_from_files()

    def test_rejects_changed_warmup_phase_even_if_hashed(self):
        self.change("ccl-nla-c0.json", lambda data: data["rows"][0].update(phase="timed"))
        with self.assertRaisesRegex(ValueError, "row 0 must be the original warmup row"):
            self.build_from_files()

    def test_warmups_enter_accuracy_gate_and_stay_out_of_clock(self):
        self.change("ccl-nla-c0.json", lambda data:
                    data["rows"][0].update(delta_chi2=0.1, prediction_seconds=1e6))
        self.change("summary.json", lambda data: data["models"]["NLA"].update(max_delta_chi2=0.1))
        result = self.build_from_files()["models"]["NLA"]
        self.assertEqual(result["max_delta_chi2"], 0.1)
        self.assertAlmostEqual(result["ccl_seconds"]["mean"], 59.29446128899872)

    def test_rejects_threshold_at_either_phase_even_if_hashed(self):
        original = self.files.copy()
        for index in (0, 11):
            with self.subTest(index=index):
                self.files = original.copy()
                self.change("ccl-tatt-c0.json",
                            lambda data: data["rows"][index].update(delta_chi2=0.2))
                with self.assertRaisesRegex(ValueError, f"row {index} CCL reported a failure"):
                    self.build_from_files()

    def test_rejects_changed_summary_even_if_hashed(self):
        self.change("summary.json", lambda data: data["models"]["TATT"].update(native_median_seconds=0.0))
        with self.assertRaisesRegex(ValueError, "summary native_median_seconds disagrees"):
            self.build_from_files()


if __name__ == "__main__":
    unittest.main()
