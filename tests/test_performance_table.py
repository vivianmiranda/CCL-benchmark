"""Regression tests of the public table. Synthetic values never enter a README."""
from contextlib import redirect_stdout
from copy import deepcopy
import csv
import io
from pathlib import Path
from shutil import copyfile
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from scripts import render_performance_table as table


def run_table(*args):
    output = io.StringIO()
    with patch.object(sys, "argv", ["render_performance_table.py", *args]):
        with redirect_stdout(output):
            table.main()
    return output.getvalue()


def ccl_result():
    return dict(case="lsst_y1", stage="measure", provider="CAMB", model="TATT",
                ccl_commit=table.CCL_COMMIT, complete=True, passed=True,
                threads=8, blas_threads=1, warmups=2, timed=10, threshold=.2,
                mask_sha256="1"*64, precision_sha256="2"*64,
                binary_sha256="3"*64, selection_sha256="4"*64,
                mean_seconds=6.5, max_delta_chi2=.013,
                rows=[dict(index=i, cosmology=str(i), delta_chi2=.013,
                           phase="warmup" if i < 2 else "timed",
                           seconds=900 if i < 2 else float(i)) for i in range(12)])


def tj_result():
    return dict(project="roman_fourier", spectra=99, bands=15, full_entries=1485,
                retained_entries=1359, full_blocks=4950, identity={"threads": 8},
                all_components_passed=True, total_estimate_seconds=327.,
                components={k: dict(estimate_seconds=109., holdout_passed=True, measured_blocks=34)
                            for k in table.TERMS})


class ProjectRows(unittest.TestCase):
    def test_rejects_an_unqualified_prediction_even_in_warmup(self):
        rec = ccl_result()
        self.assertEqual(table.ccl_seconds(rec, "lsst_y1"), 6.5)
        for index in (0, 11):
            bad = deepcopy(rec)
            bad["rows"][index]["delta_chi2"] = .2
            with self.assertRaises(ValueError):
                table.ccl_seconds(bad, "lsst_y1")

    def test_rejects_mixed_cases_and_partial_coverage(self):
        for key, value in (("case", "roman_real"), ("threads", 1),
                           ("provider", "EMUL2"), ("mean_seconds", 9.),
                           ("complete", False), ("threshold", 1.)):
            with self.assertRaises(ValueError):
                table.ccl_seconds({**ccl_result(), key: value}, "lsst_y1")
        with self.assertRaises(ValueError):
            table.tjpcov_seconds({**tj_result(), "full_blocks": 1035})
        for term in table.TERMS:
            record = tj_result()
            record["components"][term]["holdout_passed"] = False
            with self.assertRaises(ValueError):
                table.tjpcov_seconds(record)
            del record["components"][term]
            with self.assertRaises(ValueError):
                table.tjpcov_seconds(record)

    def test_no_substitution_between_rows(self):
        with (table.DATA / "cocoa.csv").open(encoding="utf-8") as src:
            baseline = list(csv.DictReader(src))
        text = table.render(baseline, {"lsst_y1": ccl_result()}, tj_result())
        cells = [[c.strip() for c in line.split("|")[1:-1]]
                 for line in text.splitlines() if line.startswith("|")][2:]
        self.assertEqual(len(cells), 15)
        self.assertTrue(all(len(row) == 8 for row in cells))
        # An accurate dense prediction is a control. It cannot fill a timing cell.
        self.assertEqual(cells[0][-1], "")
        self.assertNotIn("6.5 s", text)
        self.assertEqual(cells[10][:2], ["Covariance", "Roman Fourier"])
        self.assertEqual(cells[10][-1], "≈330 s")
        self.assertEqual(sum(bool(row[-1]) for row in cells), 1)
        self.assertNotIn("![", text)

    def test_saved_comparison_and_explicit_inputs_stay_separate(self):
        release, paired = run_table().split("## Matched 3×2pt data vectors with TATT")
        rows = [[s.strip() for s in line.split("|")[1:-1]]
                for line in release.splitlines() if line.startswith("| ")][1:]
        self.assertEqual(len(rows), 15)
        self.assertEqual([r[-1] for r in rows[:5]],
                         ["15.4 s", "27.8 s", "4.3 s", "6.4 s", "6.0 s"])
        self.assertEqual(rows[9][4:7], ["51.0", "6.7", "**7.6×**"])
        self.assertEqual(rows[10][6:], ["**4.8×**", "≈48 h"])
        self.assertEqual(sum(bool(r[-1]) for r in rows), 6)
        self.assertIn("| LSST Y1 | 64 high-ℓ nodes | 0.039 | 15.392 |", paired)
        self.assertEqual(sum(line.startswith("| ") for line in paired.splitlines()), 6)

        explicit = run_table("--ccl")
        self.assertNotIn("## Matched", explicit)
        self.assertNotIn("15.4 s", explicit)
        self.assertNotIn("≈48 h", explicit)
        self.assertNotIn("tjcovbenchmark#roman-fourier", explicit)
        cells = [line.split("|")[-2].strip()
                 for line in explicit.splitlines() if line.startswith("| ")][1:]
        self.assertEqual(cells, [""] * 15)

    def test_fourier_brackets_require_an_explicit_dense_control(self):
        saved = table.DATA / "xeon_6527p" / "roman_fourier"
        with TemporaryDirectory() as directory:
            data = Path(directory)
            copyfile(table.DATA / "cocoa.csv", data / "cocoa.csv")
            copyfile(saved / "measure.json", data / "ccl-roman_fourier.json")
            with patch.object(table, "DATA", data):
                with self.assertRaisesRegex(ValueError, "Supply the Roman Fourier control"):
                    run_table("--fourier-brackets", str(saved / "measure-brackets.json"))

    def test_roman_fourier_sample_estimate_uses_hours(self):
        with (table.DATA / "cocoa.csv").open(encoding="utf-8") as src:
            baseline = list(csv.DictReader(src))
        result = tj_result()
        estimates = (2297.1070936989126, 66491.53562698052, 104750.76152970179)
        for term, seconds in zip(table.TERMS, estimates):
            result["components"][term].update(estimate_seconds=seconds, measured_blocks=34)
        result["total_estimate_seconds"] = 173539.40425038122

        text = table.render(baseline, {}, result)
        rows = [[cell.strip() for cell in line.split("|")[1:-1]]
                for line in text.splitlines() if line.startswith("|")][2:]
        covariance = [row for row in rows if row[:2] == ["Covariance", "Roman Fourier"]]
        self.assertEqual(len(covariance), 1)
        self.assertEqual(covariance[0][-1], "≈48 h")
        self.assertEqual(sum(bool(row[-1]) for row in rows), 1)
        self.assertEqual(covariance[0][4:7], ["15.8", "3.3", "**4.8×**"])
        self.assertIn("one process with eight OpenMP threads", text)
        self.assertIn("tjcovbenchmark#roman-fourier", text)
        self.assertIn("| CCL / TJPCov |", text)
        self.assertNotIn("CCL / TJPCov (s)", text)
        self.assertIn("34", text)
        self.assertIn("4,950", text)
