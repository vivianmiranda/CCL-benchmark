import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from argparse import Namespace
from unittest.mock import patch

import numpy as np

from cclbench import survey
from cclbench.run import (_atomic_npz, _contract, _resume_npz, _worker_rank,
    _control_location, _expected_control_point, _validate_selection,
    _validate_report, bank_path,
    cmd_matrix, implementation_identity, main, sha)
from cclbench.settings import CANDIDATES, PASS_DELTA_CHI2, REFERENCE_PAIR


WORK = Path(__file__).resolve().parents[1]


class RunnerContracts(unittest.TestCase):
    def test_negative_controls_change_only_the_requested_point_entries(self):
        point = dict(LSST_B1_1=2., LSST_A2_1=.1, LSST_BTA_1=.2, sentinel=7,
                     LSST_M1=.01, LSST_M2=-.002, LSST_M3=0.,
                     LSST_M4=.004, LSST_M5=-.01)
        self.assertEqual(_expected_control_point("lens_bias_1pct", point),
                         {**point, "LSST_B1_1": 2.02})
        common = dict(point)
        for i in range(1, 6):
            common[f"LSST_M{i}"] += .01
        bin1 = {**point, "LSST_M1": point["LSST_M1"] + .01}
        self.assertEqual(_expected_control_point("shear_or_ia_1pct", point),
                         common)
        self.assertEqual(_expected_control_point("shear_bin1_1pct", point), bin1)
        self.assertEqual(_expected_control_point("tatt_a2_bta_or_bb", point),
                         {**point, "LSST_A2_1": 0., "LSST_BTA_1": 0.})
        self.assertEqual(_expected_control_point("limber_only_clustering", point), point)
        self.assertEqual(point["LSST_M5"], -.01)

    def test_serial_stage_rejects_multi_rank_before_reading_files(self):
        rank = {"SLURM_NTASKS": "2", "SLURM_PROCID": "0"}
        env = dict(os.environ, **rank)
        result = subprocess.run([sys.executable, "-B", "-m", "cclbench.run", "check",
                                 "--runs", ".", "--covariance", "unused"],
                                env=env, cwd=WORK, capture_output=True, text=True)
        self.assertEqual(result.returncode, 2)
        self.assertIn("Only matrix stages", result.stderr)

    def test_incomplete_launcher_pair_refuses_serial_fallback(self):
        with patch.dict(os.environ, {"PMI_RANK": "1"}, clear=True):
            with self.assertRaisesRegex(ValueError, "PMI_SIZE"):
                _worker_rank()
        with patch.dict(os.environ, {"OMPI_COMM_WORLD_SIZE": "4"}, clear=True):
            with self.assertRaisesRegex(ValueError, "OMPI_COMM_WORLD_RANK"):
                _worker_rank()

    def test_tatt_control_location_uses_bank_parameter_name(self):
        with tempfile.TemporaryDirectory(dir=WORK) as folder:
            runs = Path(folder)
            bank = bank_path(runs, "TATT")
            bank.parent.mkdir()
            bank.write_text(json.dumps(dict(banks=dict(broad=[
                dict(point=dict(A2=i-7)) for i in range(25)]))))
            self.assertEqual(_control_location(runs, "tatt_a2_bta_or_bb"),
                             ("broad", 24))
            self.assertEqual(_control_location(runs, "shear_bin1_1pct"),
                             ("focused", 0))

    def test_bin1_diagnostic_is_a_cli_choice_and_fifth_matrix_task(self):
        with patch("cclbench.run.cmd_ccl") as worker:
            main(["ccl", "--runs", "unused", "--covariance", "unused",
                  "--model", "TATT", "--bank", "focused", "--index", "0",
                  "--version", "release", "--mode", "shared", "--setting", "c2",
                  "--control", "shear_bin1_1pct"])
            self.assertEqual(worker.call_args.args[0].control, "shear_bin1_1pct")
        with tempfile.TemporaryDirectory(dir=WORK) as folder:
            runs = Path(folder)
            (runs / "selection").mkdir()
            for model in ("nla", "tatt"):
                (runs / "selection" / f"{model}.json").write_text("{}")
            bank = bank_path(runs, "TATT")
            bank.parent.mkdir()
            bank.write_text(json.dumps(dict(banks=dict(broad=[
                dict(point=dict(A2=i-7)) for i in range(25)]))))
            args = Namespace(runs=folder, phase="ccl_controls", covariance="unused")
            with patch("cclbench.run._validate_selection", return_value="c2"), patch(
                    "cclbench.run._worker_rank", return_value=(0, 1)), patch(
                    "cclbench.run.cmd_ccl") as worker:
                cmd_matrix(args)
            tasks = [call.args[0] for call in worker.call_args_list]
            self.assertEqual(len(tasks), 5)
            self.assertEqual({task.control for task in tasks}, {
                "lens_bias_1pct", "limber_only_clustering", "shear_or_ia_1pct",
                "tatt_a2_bta_or_bb", "shear_bin1_1pct"})
            diagnostic = next(task for task in tasks if task.control == "shear_bin1_1pct")
            self.assertEqual((diagnostic.bank, diagnostic.index), ("focused", 0))

    def test_selection_refuses_incomplete_manifest_and_wrong_choice(self):
        with tempfile.TemporaryDirectory(dir=WORK) as folder:
            runs = Path(folder)
            bank = bank_path(runs, "NLA")
            bank.parent.mkdir()
            bank.write_text("bank")
            covariance = runs/"cov.npz"
            covariance.write_text("cov")
            inputs = [bank, covariance]
            rows = [dict(stage="test_a", setting=c.name,
                         focused_pass=c.name == "c0",
                         focused=[dict(passes=c.name == "c0") for _ in range(25)])
                    for c in CANDIDATES]
            selection = dict(model="NLA", selected="c0", candidates=rows,
                checks={name: [dict(passes=True) for _ in range(25)] for name in
                        ("pip_mcmc_vs_post", "ccl_reference")},
                covariance_sha256=sha(covariance), bank_sha256=sha(bank),
                contract=dict(stage="select", model="NLA",
                    inputs={str(p): sha(p) for p in inputs},
                    implementation=implementation_identity(
                        "compare.py", "settings.py", "run.py")))
            with patch("cclbench.run._selection_inputs", return_value=inputs):
                self.assertEqual(_validate_selection(selection, runs, "NLA", covariance), "c0")
                selection["selected"] = "c1"
                with self.assertRaisesRegex(ValueError, "first passing"):
                    _validate_selection(selection, runs, "NLA", covariance)
                selection["selected"] = "c0"
                del selection["contract"]["inputs"][str(bank)]
                with self.assertRaisesRegex(ValueError, "incomplete input manifest"):
                    _validate_selection(selection, runs, "NLA", covariance)

    def test_report_requires_all_advisory_rows(self):
        with tempfile.TemporaryDirectory(dir=WORK) as folder:
            runs = Path(folder)
            source = runs/"input.npz"
            source.write_text("input")
            score = dict(delta_chi2=.01, passes=True,
                marginal_delta_chi2=dict(xip=0., xim=0., gs=0., gg=0.))
            def row(bank, index):
                return dict(score, bank=bank, index=index,
                    reference_accuracy="mcmc" if bank == "focused" else "post")
            tests = {stage: dict(stage=stage, focused_pass=True,
                focused=[row("focused", i) for i in range(25)],
                advisory=[row(bank, i) for bank in banks for i in range(25)])
                for stage, banks in (("test_a", ("broad", "held")),
                                     ("test_b", ("broad",)),
                                     ("released_flat", ("broad",)))}
            selection = dict(checks={"reference": "checked"})
            report = dict(model="NLA", selected_setting="c0",
                broad_and_held_advisory_only=True,
                focused_checks=selection["checks"],
                tests=tests, contract=dict(stage="report", model="NLA",
                    inputs={str(source): sha(source)},
                    implementation=implementation_identity(
                        "compare.py", "settings.py", "run.py")))
            with patch("cclbench.run._validate_selection", return_value="c0"), patch(
                    "cclbench.run._report_inputs", return_value=[source]):
                self.assertEqual(_validate_report(report, selection, runs, "NLA", source), "c0")
                tests["test_a"]["advisory"].pop()
                with self.assertRaisesRegex(ValueError, "advisory"):
                    _validate_report(report, selection, runs, "NLA", source)

    def test_report_keeps_bin1_diagnostic_outside_four_control_gates(self):
        self.assertEqual(PASS_DELTA_CHI2, .2)
        with tempfile.TemporaryDirectory(dir=WORK) as folder:
            runs = Path(folder)
            source = runs / "input.npz"
            source.write_text("input")
            bank = bank_path(runs, "TATT")
            bank.parent.mkdir()
            bank.write_text(json.dumps(dict(banks=dict(broad=[
                dict(point=dict(A2=i-7)) for i in range(25)]))))
            row = dict(delta_chi2=.01, passes=True,
                       marginal_delta_chi2=dict(xip=0., xim=0., gs=0., gg=0.))
            tests = {stage: dict(stage=stage, focused_pass=True,
                focused=[dict(row, bank="focused", index=i, reference_accuracy="mcmc")
                         for i in range(25)],
                advisory=[dict(row, bank=group, index=i, reference_accuracy="post")
                          for group in groups for i in range(25)])
                for stage, groups in (("test_a", ("broad", "held")),
                                      ("test_b", ("broad",)),
                                      ("released_flat", ("broad",)))}
            required = ("lens_bias_1pct", "limber_only_clustering",
                        "shear_or_ia_1pct", "tatt_a2_bta_or_bb")
            scores = {name: dict(delta_chi2=.2, fails_gate=True) for name in required}
            controls = dict(scores=scores, isolated={k: dict(v) for k, v in scores.items()},
                            locations={name: dict(zip(("bank", "index"),
                                _control_location(runs, name))) for name in required})
            diagnostic = dict(bank="focused", index=0, vs_pip=.03, vs_clean_ccl=.02)
            selection = dict(checks={"reference": "checked"})
            report = dict(model="TATT", selected_setting="c2",
                          broad_and_held_advisory_only=True,
                          focused_checks=selection["checks"], tests=tests,
                          negative_controls=controls,
                          diagnostics={"shear_bin1_1pct": diagnostic},
                          contract=dict(stage="report", model="TATT",
                              inputs={str(source): sha(source)},
                              implementation=implementation_identity(
                                  "compare.py", "settings.py", "run.py")))
            with patch("cclbench.run._validate_selection", return_value="c2"), patch(
                    "cclbench.run._report_inputs", return_value=[source]):
                self.assertEqual(_validate_report(report, selection, runs, "TATT", source), "c2")
                for bad in ({}, dict(diagnostic, index=13),
                            dict(diagnostic, vs_clean_ccl=float("nan"))):
                    report["diagnostics"]["shear_bin1_1pct"] = bad
                    with self.assertRaisesRegex(ValueError, "bin 1 shear diagnostic"):
                        _validate_report(report, selection, runs, "TATT", source)
                scores["shear_or_ia_1pct"] = dict(delta_chi2=.2-1e-12, fails_gate=False)
                report["diagnostics"]["shear_bin1_1pct"] = dict(
                    diagnostic, vs_pip=8., vs_clean_ccl=8.)
                with self.assertRaisesRegex(ValueError, "Negative controls"):
                    _validate_report(report, selection, runs, "TATT", source)

    def test_reference_phase_completes_fixed_candidate_grid(self):
        phases = {}
        with tempfile.TemporaryDirectory(dir=WORK) as folder:
            for phase in ("ccl_a_focused", "ccl_a_refined"):
                calls = []
                with patch("cclbench.run.cmd_ccl", side_effect=lambda args: calls.append(
                        (args.model, args.index, args.setting))), patch(
                        "cclbench.run._worker_rank", return_value=(0, 1)):
                    cmd_matrix(Namespace(runs=folder, phase=phase))
                phases[phase] = calls
        self.assertEqual(len(phases["ccl_a_focused"]), 150)
        self.assertEqual(len(phases["ccl_a_refined"]), 50)
        self.assertEqual({setting for _, _, setting in phases["ccl_a_focused"]},
                         {"c0", "c1", "c2"})
        self.assertEqual({setting for _, _, setting in phases["ccl_a_refined"]},
                         {"c3"})
        self.assertEqual(len(set(phases["ccl_a_focused"] +
                                 phases["ccl_a_refined"])), 200)

    def test_rank_precedence_and_serial_slurm_allocation(self):
        code = "from cclbench.run import _worker_rank; print(_worker_rank())"
        env = dict(os.environ, SLURM_NTASKS="18")
        for key in ("SLURM_PROCID", "PMI_RANK", "PMI_SIZE",
                    "OMPI_COMM_WORLD_RANK", "OMPI_COMM_WORLD_SIZE"):
            env.pop(key, None)
        serial = subprocess.run([sys.executable, "-c", code], env=env,
                                capture_output=True, text=True, check=True)
        self.assertEqual(serial.stdout.strip(), "(0, 1)")
        env.update(SLURM_PROCID="7", PMI_RANK="2", PMI_SIZE="4")
        mpi = subprocess.run([sys.executable, "-c", code], env=env,
                             capture_output=True, text=True, check=True)
        self.assertEqual(mpi.stdout.strip(), "(2, 4)")

    def test_atomic_resume_rejects_changed_inputs(self):
        with tempfile.TemporaryDirectory(dir=WORK) as folder:
            path = Path(folder)/"point.npz"
            before = dict(input_sha256="a", settings=dict(fkem_Nchi=1000),
                          package=dict(version="1"))
            _atomic_npz(path, dict(dv=np.array([1., 2.])), before)
            self.assertEqual(_contract(path), before)
            self.assertTrue(_resume_npz(path, before, True))
            with self.assertRaises(FileExistsError):
                _resume_npz(path, before, False)
            with self.assertRaises(ValueError):
                _resume_npz(path, {**before, "input_sha256": "b"}, True)
            with patch("cclbench.run.zipfile.ZipFile.testzip", return_value="dv.npy"):
                with self.assertRaisesRegex(ValueError, "damaged archive member"):
                    _resume_npz(path, before, True)
            with np.load(path, allow_pickle=False) as archive:
                np.testing.assert_array_equal(archive["dv"], [1., 2.])
            self.assertEqual(list(Path(folder).iterdir()), [path])

    def test_fixed_cost_order_and_shared_survey_identity(self):
        self.assertEqual([c.name for c in CANDIDATES], ["c0", "c1", "c2", "c3"])
        self.assertEqual(REFERENCE_PAIR, ("c2", "c3"))
        self.assertEqual(hashlib.sha256(Path(survey.__file__).read_bytes()).hexdigest(),
                         "f1f26b32e298a000b0e23d5e8437686d3de113fd56767eec626e09783ddc95ef")


if __name__ == "__main__":
    unittest.main()
