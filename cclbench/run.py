"""Deterministic local/Slurm worker for the two-stage CCL comparison.

Run each subcommand under its own interpreter: pip CosmoLike for forecast,
bank, operator and pip; released CCL for Test A/flat; PR CCL for Test B.
All per-point writes are atomic and resume checks inputs, settings and code.
"""
from __future__ import annotations

import argparse
from functools import lru_cache
import hashlib
import importlib
import importlib.metadata
import inspect
import json
import os
from pathlib import Path
import sys
import tempfile
import zipfile

import numpy as np

from . import settings, survey
from .compare import REQUIRED_CONTROLS, score, score_bank, select_first, shared_transform


PR_1296 = "647ad4a401f646dec13cebcf32dd0b4d2164eb6b"
HERE = Path(__file__).resolve().parent
SHEAR_DIAGNOSTIC = "shear_bin1_1pct"
CONTROL_RUNS = (*REQUIRED_CONTROLS, SHEAR_DIAGNOSTIC)


def sha(path):
    digest = hashlib.sha256()
    with open(path, "rb") as source:
        for block in iter(lambda: source.read(1024*1024), b""):
            digest.update(block)
    return digest.hexdigest()


@lru_cache(maxsize=8)
def _operator_sha(path, size, mtime_ns):
    return sha(path)


def operator_sha(path):
    stat = Path(path).stat()
    return _operator_sha(str(Path(path).resolve()), stat.st_size, stat.st_mtime_ns)


def fingerprint(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True,
        separators=(",", ":"), allow_nan=False).encode()).hexdigest()


def implementation_identity(*names):
    return {name: sha(HERE/name) for name in names}


def code_identity(kind):
    dependencies = {name: importlib.metadata.version(name) for name in
                    (("numpy", "scipy", "camb") if kind == "pip" else
                     ("numpy", "scipy", "fast-pt"))}
    if kind == "pip":
        import cosmolike_core as cl
        module = Path(cl.__file__).resolve()
        binary = Path(cl.raw.__file__).resolve()
        try:
            dependencies["cosmolike-core"] = importlib.metadata.version("cosmolike-core")
        except importlib.metadata.PackageNotFoundError:
            dependencies["cosmolike-core"] = None
        return dict(package="cosmolike_core", module=str(module),
                    python_sources={p.name: sha(p) for p in module.parent.glob("*.py")},
                    module_sha256=sha(module), binary=str(binary),
                    binary_sha256=sha(binary), dependencies=dependencies,
                    python=sys.executable)
    if kind == "ccl":
        from .ccl_side import provenance
        binary = Path(importlib.import_module("pyccl._ccllib").__file__).resolve()
        return dict(provenance(), binary=str(binary),
                    binary_sha256=sha(binary), dependencies=dependencies,
                    python=sys.executable)
    raise ValueError("Unknown process identity kind")


def _atomic_npz(path, arrays, contract):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, temp = tempfile.mkstemp(prefix=path.name+".", suffix=".tmp", dir=path.parent)
    try:
        with os.fdopen(fd, "wb") as target:
            np.savez_compressed(target, **arrays,
                                contract_json=np.array(json.dumps(contract, sort_keys=True)))
            target.flush()
            os.fsync(target.fileno())
        os.replace(temp, path)
    finally:
        Path(temp).unlink(missing_ok=True)


def _atomic_json(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, temp = tempfile.mkstemp(prefix=path.name+".", suffix=".tmp", dir=path.parent)
    try:
        with os.fdopen(fd, "w") as target:
            json.dump(value, target, indent=2, sort_keys=True)
            target.write("\n")
            target.flush()
            os.fsync(target.fileno())
        os.replace(temp, path)
    finally:
        Path(temp).unlink(missing_ok=True)


def _contract(path):
    with np.load(path, allow_pickle=False) as archive:
        if "contract_json" not in archive:
            raise ValueError(f"Output {path} lacks its resume contract")
        return json.loads(str(archive["contract_json"]))


def _resume_npz(path, contract, resume):
    path = Path(path)
    if not path.exists():
        return False
    if not resume:
        raise FileExistsError(f"{path} exists; pass --resume to verify and reuse")
    if _contract(path) != contract:
        raise ValueError(f"Resume refused changed inputs/settings/package at {path}")
    # Loading only contract_json does not read or CRC-check the other members.
    # A damaged vector must not be silently reused by --resume.
    with zipfile.ZipFile(path) as archive:
        damaged = archive.testzip()
    if damaged is not None:
        raise ValueError(f"Resume refused damaged archive member {damaged} at {path}")
    return True


def _resume_json(path, contract, resume):
    path = Path(path)
    if not path.exists():
        return False
    if not resume:
        raise FileExistsError(f"{path} exists; pass --resume to verify and reuse")
    payload = json.loads(path.read_text())
    if payload.get("contract") != contract:
        raise ValueError(f"Resume refused changed inputs/settings/package at {path}")
    return True


def _verify_input_digests(record, *, stage, model, expected_inputs=None):
    contract = record.get("contract", {})
    if contract.get("stage") != stage or contract.get("model") != model:
        raise ValueError(f"Stale {stage} artifact identity for {model}")
    inputs = contract.get("inputs")
    if not isinstance(inputs, dict) or not inputs:
        raise ValueError(f"{stage} artifact has no input digests")
    if expected_inputs is not None and set(inputs) != {str(p) for p in expected_inputs}:
        raise ValueError(f"{stage} artifact has an incomplete input manifest")
    for name, expected in inputs.items():
        source = Path(name)
        if not source.is_file() or sha(source) != expected:
            raise ValueError(f"Stale {stage} input: {source}")


def _selection_inputs(runs, model, covariance):
    inputs = [bank_path(runs, model), Path(covariance)]
    for index in range(25):
        inputs.extend((pip_path(runs, model, "focused", index, "mcmc"),
                       pip_path(runs, model, "focused", index, "post")))
        inputs.extend(ccl_path(runs, "release", model, "focused", index,
                               setting.name, "shared") for setting in settings.CANDIDATES)
    return inputs


def _report_inputs(runs, model, covariance, choice):
    inputs = [Path(covariance), bank_path(runs, model),
              runs/"selection"/f"{model.lower()}.json"]
    for version, mode, banks in (
        ("release", "shared", ("focused", "broad", "held")),
        ("branch", "own", ("focused", "broad")),
        ("release", "flat", ("focused", "broad")),
    ):
        for bank in banks:
            for index in range(25):
                accuracy = "mcmc" if bank == "focused" else "post"
                inputs.extend((pip_path(runs, model, bank, index, accuracy),
                    ccl_path(runs, version, model, bank, index, choice, mode)))
    if model == "TATT":
        for name in CONTROL_RUNS:
            bank, index = _control_location(runs, name)
            accuracy = "mcmc" if bank == "focused" else "post"
            inputs.extend((pip_path(runs, model, bank, index, accuracy),
                ccl_path(runs, "release", model, bank, index, choice,
                         "shared_"+name)))
    return inputs


def _validate_selection(selection, runs, model, covariance):
    _verify_input_digests(selection, stage="select", model=model,
                          expected_inputs=_selection_inputs(runs, model, covariance))
    if selection["contract"].get("implementation") != implementation_identity(
            "compare.py", "settings.py", "run.py"):
        raise ValueError("Selection was built with different scoring code")
    if (selection.get("covariance_sha256") != sha(covariance) or
            selection.get("bank_sha256") != sha(bank_path(runs, model)) or
            selection.get("model") != model):
        raise ValueError("Selection is stale relative to covariance or point bank")
    candidates = selection.get("candidates", [])
    if ([row.get("setting") for row in candidates] !=
            [setting.name for setting in settings.CANDIDATES] or
            any(row.get("stage") != "test_a" or
                len(row.get("focused", [])) != 25 or
                row.get("focused_pass") is not all(
                    score.get("passes") for score in row.get("focused", []))
                for row in candidates)):
        raise ValueError("Selection has an incomplete or reordered candidate grid")
    first = next((row["setting"] for row in candidates if row.get("focused_pass")), None)
    if first is None or selection.get("selected") != first:
        raise ValueError("Selection does not identify the first passing candidate")
    checks = selection.get("checks", {})
    if any(len(checks.get(name, [])) != 25 or
           not all(row.get("passes") for row in checks[name])
           for name in ("pip_mcmc_vs_post", "ccl_reference")):
        raise ValueError("Selection reference checks are incomplete or failed")
    return first


def _valid_score(row):
    value = row.get("delta_chi2")
    marginal = row.get("marginal_delta_chi2")
    return (isinstance(value, (int, float)) and np.isfinite(value) and value >= 0 and
            row.get("passes") is bool(value < settings.PASS_DELTA_CHI2) and
            isinstance(marginal, dict) and set(marginal) == {"xip", "xim", "gs", "gg"} and
            all(isinstance(v, (int, float)) and np.isfinite(v) and v >= 0
                for v in marginal.values()))


def _validate_report(report, selection, runs, model, covariance):
    choice = _validate_selection(selection, runs, model, covariance)
    _verify_input_digests(report, stage="report", model=model,
        expected_inputs=_report_inputs(runs, model, covariance, choice))
    if report["contract"].get("implementation") != implementation_identity(
            "compare.py", "settings.py", "run.py"):
        raise ValueError("Report was built with different scoring code")
    if (report.get("selected_setting") != choice or report.get("model") != model or
            report.get("focused_checks") != selection["checks"] or
            report.get("broad_and_held_advisory_only") is not True):
        raise ValueError("Report does not match the validated selection")
    tests = report.get("tests", {})
    for stage, advisory_banks in (("test_a", ("broad", "held")),
                                  ("test_b", ("broad",)),
                                  ("released_flat", ("broad",))):
        row = tests.get(stage, {})
        focused, advisory = row.get("focused", []), row.get("advisory", [])
        if (row.get("stage") != stage or len(focused) != 25 or
                len(advisory) != 25*len(advisory_banks) or
                {(r.get("bank"), r.get("index")) for r in focused} !=
                    {("focused", i) for i in range(25)} or
                {(r.get("bank"), r.get("index")) for r in advisory} !=
                    {(bank, i) for bank in advisory_banks for i in range(25)} or
                any(r.get("reference_accuracy") != "mcmc" for r in focused) or
                any(r.get("reference_accuracy") != "post" for r in advisory) or
                not all(_valid_score(r) for r in focused + advisory) or
                row.get("focused_pass") is not all(r["passes"] for r in focused)):
            raise ValueError(f"Incomplete {stage} focused/advisory rows")
        if stage != "released_flat" and (row.get("focused_pass") is not True or
                not all(r.get("passes") for r in focused)):
            raise ValueError(f"Failed {stage} focused gate")
    if model == "TATT":
        controls = report.get("negative_controls", {})
        required = set(REQUIRED_CONTROLS)
        diagnostic = report.get("diagnostics", {}).get(SHEAR_DIAGNOSTIC, {})
        if (diagnostic.get("bank") != "focused" or diagnostic.get("index") != 0 or
                not all(isinstance(value, (int, float)) and np.isfinite(value) and value >= 0
                        for value in (diagnostic.get("vs_pip"), diagnostic.get("vs_clean_ccl")))):
            raise ValueError("Missing or invalid bin 1 shear diagnostic")
        expected_locations = {name: dict(zip(("bank", "index"),
            _control_location(runs, name))) for name in required}
        if controls.get("locations") != expected_locations:
            raise ValueError("Negative controls used the wrong point")
        for label in ("scores", "isolated"):
            scores = controls.get(label, {})
            if set(scores) != required or not all(
                    row.get("fails_gate") and np.isfinite(row.get("delta_chi2", -1))
                    and row.get("delta_chi2", -1) >= settings.PASS_DELTA_CHI2
                    for row in scores.values()):
                raise ValueError("Negative controls are missing or did not falsify the gate")
    return choice


def _load_npz(path, *, fields=None):
    with np.load(path, allow_pickle=False) as archive:
        if fields is None:
            value = dict(archive)
        else:
            value = {name: archive[name] for name in (*fields, "contract_json")}
    value["contract"] = json.loads(str(value.pop("contract_json")))
    for key in ("meta", "provenance", "settings", "nz_integrals", "failures"):
        field = key+"_json"
        if field in value:
            value[key] = json.loads(str(value.pop(field)))
    return value


def _run_root(args):
    return Path(args.runs).resolve()


def forecast_path(runs, model):
    return runs/"forecast"/f"{model.lower()}.npz"


def bank_path(runs, model):
    return runs/"banks"/f"{model.lower()}.json"


def operator_path(runs, accuracy, nquad):
    return runs/"operators"/f"{accuracy}_nquad{nquad}.npy"


def pip_path(runs, model, bank, index, accuracy):
    return runs/"pip"/model.lower()/bank/f"{index:03d}_{accuracy}.npz"


def ccl_path(runs, version, model, bank, index, setting, mode):
    return runs/"ccl"/version/model.lower()/bank/f"{index:03d}_{setting}_{mode}.npz"


def _covariance(path):
    with np.load(path, allow_pickle=False) as archive:
        cov = dict(archive)
    lens, source = survey.catalogs()
    if (not np.array_equal(cov["lens_nz"], lens) or
            not np.array_equal(cov["source_nz"], source) or
            not np.array_equal(cov["theta_edges_arcmin"], np.geomspace(2.5, 900., 27)) or
            cov["covariance"].shape != (1560, 1560) or
            cov["mask"].shape != (1560,)):
        raise ValueError("Covariance does not match the canonical synthetic survey")
    if "probe" in cov:
        probes = np.repeat(["xi_plus"]*15+["xi_minus"]*15+
                           ["gamma_t"]*25+["w"]*5, 26)
        if not np.array_equal(cov["probe"], probes):
            raise ValueError("Covariance probe rows differ from the pip DV layout")
    if "bins" in cov:
        ss = [(i, j) for i in range(5) for j in range(i, 5)]
        gs = [(i, j) for i in range(5) for j in range(5)]
        expected = np.repeat(np.array(ss+ss+gs+[(i, i) for i in range(5)]), 26, axis=0)
        if not np.array_equal(cov["bins"], expected):
            raise ValueError("Covariance pair rows differ from the pip DV layout")
    return cov


def _point(runs, model, bank, index):
    content = json.loads(bank_path(runs, model).read_text())
    if content["model"] != model or not 0 <= index < 25:
        raise ValueError("Point bank/model/index mismatch")
    return content["banks"][bank][index]["point"]


def _control_location(runs, control):
    if control != "tatt_a2_bta_or_bb":
        return "focused", 0
    content = json.loads(bank_path(runs, "TATT").read_text())
    rows = content["banks"]["broad"]
    index = int(np.argmax([abs(row["point"]["A2"]) for row in rows]))
    return "broad", index


def _expected_control_point(control, point):
    expected = dict(point)
    if control == "lens_bias_1pct":
        expected["LSST_B1_1"] *= 1.01
    elif control == "shear_or_ia_1pct":
        for i in range(1, 6):
            expected[f"LSST_M{i}"] += .01
    elif control == SHEAR_DIAGNOSTIC:
        expected["LSST_M1"] += .01
    elif control == "tatt_a2_bta_or_bb":
        expected.update(LSST_A2_1=0., LSST_BTA_1=0.)
    elif control not in (None, "limber_only_clustering"):
        raise ValueError(f"Unknown negative control {control}")
    return expected


def _pip_contract(args, *, bank, index, accuracy, point):
    return dict(stage="pip", model=args.model, bank=bank, index=index,
        accuracy=accuracy, point=fingerprint(point),
        bank_sha256=sha(bank_path(_run_root(args), args.model)),
        covariance_sha256=sha(args.covariance),
        survey_sha256=sha(Path(survey.__file__)),
        implementation=implementation_identity("cosmolike_side.py", "run.py"),
        package=code_identity("pip"))


def cmd_forecast(args):
    from .points import build_fisher, pip_predictor
    runs = _run_root(args)
    cov = _covariance(args.covariance)
    contract = dict(stage="forecast", model=args.model, covariance_sha256=sha(args.covariance),
                    survey_sha256=sha(Path(survey.__file__)), package=code_identity("pip"),
                    implementation=implementation_identity("points.py", "cosmolike_side.py", "run.py"))
    path = forecast_path(runs, args.model)
    if _resume_npz(path, contract, args.resume):
        if args.verify_stencils:
            with np.load(path, allow_pickle=False) as archive:
                errors = archive["stencil_relative_l2"]
                if (errors.shape != archive["names"].shape or
                        not np.isfinite(errors).all() or np.any(errors > .03)):
                    raise ValueError("The saved forecast lacks a passing half-step check")
        return
    prediction = pip_predictor(survey=survey, model=args.model, n_threads=args.threads)
    forecast = build_fisher(prediction, cov, survey=survey, model=args.model,
                            verify_stencils=args.verify_stencils)
    _atomic_npz(path, forecast, contract)


def cmd_bank(args):
    from .points import generate_banks, load_matching_fisher, pip_sigma8_evaluator
    runs = _run_root(args)
    cov = _covariance(args.covariance)
    path = forecast_path(runs, args.model)
    forecast = load_matching_fisher(path, survey=survey, model=args.model, covariance=cov)
    contract = dict(stage="bank", model=args.model, seed=args.seed,
                    forecast_sha256=sha(path), covariance_sha256=sha(args.covariance),
                    package=code_identity("pip"),
                    implementation=implementation_identity("points.py", "run.py"))
    target = bank_path(runs, args.model)
    if _resume_json(target, contract, args.resume):
        return
    result = generate_banks(forecast, survey=survey, model=args.model,
                            sigma8_fn=pip_sigma8_evaluator(), seed=args.seed)
    result["contract"] = contract
    _atomic_json(target, result)


def cmd_operator(args):
    import cosmolike_core as cl
    runs = _run_root(args)
    accuracy = args.accuracy
    acc = cl.accuracy_settings(accuracy)
    path = operator_path(runs, accuracy, args.nquad)
    sidecar = path.with_suffix(".json")
    contract = dict(stage="operator", accuracy=accuracy, lmax=acc.lmax,
        nquad=args.nquad, survey_sha256=sha(Path(survey.__file__)),
        package=code_identity("pip"),
        implementation=implementation_identity("run.py"))
    if path.exists() or sidecar.exists():
        if not args.resume:
            raise FileExistsError("Existing operator; pass --resume to verify")
        if path.exists() and sidecar.exists():
            saved = json.loads(sidecar.read_text())
            if saved.get("contract") != contract or saved.get("sha256") != sha(path):
                raise ValueError("Resume refused changed operator inputs/package")
            return
        # A crash between the two atomic writes leaves an unsealed file.
        # Preserve it outside the operator cache before rebuilding.
        archive = runs/"incomplete"/"operators"
        archive.mkdir(parents=True, exist_ok=True)
        for partial in (path, sidecar):
            if partial.exists():
                target = archive/partial.name
                suffix = 1
                while target.exists():
                    target = archive/f"{partial.name}.{suffix}"
                    suffix += 1
                os.replace(partial, target)
    cl.initialize(n_threads=args.threads, settings=accuracy)
    edges = np.deg2rad(np.geomspace(2.5, 900., 27)/60)
    op = cl.raw.covariance_realspace_operator(edges, acc.lmax-1, args.nquad)
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, temp = tempfile.mkstemp(prefix=path.name+".", suffix=".tmp", dir=path.parent)
    try:
        with os.fdopen(fd, "wb") as target:
            np.save(target, op)
            target.flush()
            os.fsync(target.fileno())
        os.replace(temp, path)
    finally:
        Path(temp).unlink(missing_ok=True)
    _atomic_json(sidecar, dict(contract=contract, sha256=sha(path)))


def cmd_pip(args):
    import cosmolike_core as cl
    from .cosmolike_side import canonical_point, evaluate
    runs = _run_root(args)
    point = _point(runs, args.model, args.bank, args.index)
    cov = _covariance(args.covariance)
    accuracy = args.accuracy or ("mcmc" if args.bank == "focused" else "post")
    if (args.bank == "focused" and accuracy not in ("mcmc", "post")) or (
            args.bank != "focused" and accuracy != "post"):
        raise ValueError("Focused needs mcmc/post; broad and held use post only")
    contract = _pip_contract(args, bank=args.bank, index=args.index,
                             accuracy=accuracy, point=point)
    path = pip_path(runs, args.model, args.bank, args.index, accuracy)
    if _resume_npz(path, contract, args.resume):
        return
    acc = cl.accuracy_settings(accuracy)
    cosmology = {key: point[key] for key in
                 ("omegam", "omegab", "H0", "ns", "As_1e9", "w", "w0pwa", "mnu")}
    run = cl.run_camb(**cosmology, settings=accuracy, tau=.0697186,
                      kmax=acc.effective_kmax)
    result = evaluate(point, run, model=args.model, accuracy=accuracy,
        n_threads=args.threads, include_operators=False, include_spectra=False)
    if result["meta"]["point"] != canonical_point(point, model=args.model):
        raise ValueError("Pip export point differs from its bank input")
    if result["dv"].shape != cov["mask"].shape:
        raise ValueError("Pip DV and fixed survey covariance have different layouts")
    result["mask"] = np.asarray(cov["mask"], dtype=bool)
    arrays = {key: value for key, value in result.items() if isinstance(value, np.ndarray)}
    for key in ("meta", "provenance", "nz_integrals"):
        arrays[key+"_json"] = np.array(json.dumps(result[key],
            default=lambda x: x.tolist() if isinstance(x, np.ndarray) else x,
            sort_keys=True))
    arrays["ss_pairs"] = np.asarray(result["ss_pairs"], dtype=np.int32)
    arrays["gs_pairs"] = np.asarray(result["gs_pairs"], dtype=np.int32)
    _atomic_npz(path, arrays, contract)


def _ccl_expected(version, provenance, expected_commit):
    import pyccl as ccl
    theta_max = "theta_max" in inspect.signature(ccl.correlation).parameters
    if version == "release":
        if theta_max or provenance.get("git_commit") or provenance["pyccl_version"] != "3.3.3":
            raise RuntimeError("Released CCL stage imported a source/PR build")
    elif version == "branch":
        if not theta_max or provenance.get("git_commit") != expected_commit:
            raise RuntimeError("PR CCL stage imported the wrong commit or lacks theta_max")
    else:
        raise ValueError("CCL version must be release or branch")


def cmd_ccl(args):
    from .ccl_side import evaluate, negative_control_cases
    from .cosmolike_side import canonical_point
    runs = _run_root(args)
    if args.mode == "own" and args.version != "branch":
        raise ValueError("Test B own transform requires the PR CCL process")
    if args.mode in ("shared", "flat") and args.version != "release":
        raise ValueError("Test A and flat advisory require released CCL")
    accuracy = "mcmc" if args.bank == "focused" else "post"
    source = pip_path(runs, args.model, args.bank, args.index, accuracy)
    data = _load_npz(source)
    point = _point(runs, args.model, args.bank, args.index)
    input_contract = data["contract"]
    expected_fields = dict(stage="pip", model=args.model, bank=args.bank,
        index=args.index, accuracy=accuracy, point=fingerprint(point),
        bank_sha256=sha(bank_path(runs, args.model)),
        covariance_sha256=sha(args.covariance),
        survey_sha256=sha(Path(survey.__file__)),
        implementation=implementation_identity("cosmolike_side.py", "run.py"))
    if any(input_contract.get(key) != value for key, value in expected_fields.items()):
        raise ValueError("Pip input is stale or belongs to another point/bank")
    if (data["meta"]["model"] != args.model or
            data["meta"]["likelihood"]["accuracy"] != accuracy or
            data["meta"]["point"] != canonical_point(point, model=args.model)):
        raise ValueError("Pip export contents differ from the requested bank point")
    lmax = data["meta"]["likelihood"]["lmax"]
    method = "fftlog" if args.mode == "flat" else "legendre"
    setting = settings.candidate(args.setting).ccl_settings(lmax=lmax, method=method)
    if args.control:
        controls = negative_control_cases(data, setting, model=args.model)
        if args.control not in controls:
            raise ValueError("Control unavailable for this IA model")
        expected_point = _expected_control_point(args.control, data["meta"]["point"])
        if (args.control != "limber_only_clustering" and
                fingerprint(expected_point) == fingerprint(data["meta"]["point"])):
            raise ValueError("Negative control would leave its point unchanged")
        data, setting = controls[args.control]
        if data["meta"]["point"] != expected_point:
            raise ValueError("Negative control did not apply the requested perturbation")
        if args.control == "limber_only_clustering":
            if setting.get("clustering_limber_only") is not True:
                raise ValueError("Limber control did not change its setting")
    identity = code_identity("ccl")
    _ccl_expected(args.version, identity, args.expected_commit)
    operator = operator_path(runs, accuracy, args.nquad)
    contract = dict(stage="ccl", version=args.version, model=args.model,
        bank=args.bank, index=args.index, setting=args.setting, mode=args.mode,
        control=args.control, input_sha256=sha(source), settings=setting,
        effective_point=fingerprint(data["meta"]["point"]),
        package=identity, operator_sha256=operator_sha(operator) if args.mode == "shared" else None,
        implementation=implementation_identity("ccl_side.py", "compare.py", "settings.py", "run.py"))
    path = ccl_path(runs, args.version, args.model, args.bank, args.index,
                    args.setting, args.mode+("_"+args.control if args.control else ""))
    if _resume_npz(path, contract, args.resume):
        return
    result = evaluate(data, setting, model=args.model,
        transform="shared" if args.mode == "shared" else "own")
    if args.mode == "shared":
        op = np.load(operator, mmap_mode="r")
        dv = shared_transform(result["ell"], result, op, mask=data.get("mask"))
    else:
        dv = result["dv"]
    diagnostic = np.unique(np.clip(np.array([1, 2, 10, 50, 100, 224,
        1000, 10000, lmax-1]), 1, lmax-1)).astype(int)
    index = diagnostic-1
    arrays = dict(dv=dv, diag_ell=diagnostic,
        diag_ee=result["ee"][:, index], diag_bb=result["bb"][:, index],
        diag_gs=result["gs"][:, index], diag_gg=result["gg"][:, index],
        provenance_json=np.array(json.dumps(result["provenance"], sort_keys=True)),
        settings_json=np.array(json.dumps(result["settings"], sort_keys=True)),
        failures_json=np.array(json.dumps(result.get("failures", []), sort_keys=True)))
    _atomic_npz(path, arrays, contract)


def _score_files(cov, reference, trial):
    # The prediction uses only a few KiB. Leave the two CAMB tables on disk.
    left = _load_npz(reference, fields=("dv",))
    right = _load_npz(trial, fields=("dv",))
    lc, rc = left["contract"], right["contract"]
    for field in ("model", "bank", "index"):
        if lc.get(field) != rc.get(field):
            raise ValueError(f"Cannot score different {field} values")
    if lc["stage"] == "pip" and rc["stage"] == "pip" and lc["point"] != rc["point"]:
        raise ValueError("Pip accuracy references use different parameter points")
    if lc["stage"] == "pip" and rc["stage"] == "ccl" and rc["input_sha256"] != sha(reference):
        raise ValueError("CCL vector was built from a different pip input")
    if lc["stage"] == "ccl" and rc["stage"] == "ccl" and lc["input_sha256"] != rc["input_sha256"]:
        raise ValueError("CCL references use different CAMB inputs")
    return score(left, right, dict(cov=cov["covariance"], mask=cov["mask"],
        theta_edges_deg=cov["theta_edges_arcmin"]/60))


def cmd_select(args):
    runs = _run_root(args)
    cov = _covariance(args.covariance)
    model = args.model
    inputs = _selection_inputs(runs, model, args.covariance)
    contract = dict(stage="select", model=model,
                    inputs={str(path): sha(path) for path in inputs},
                    implementation=implementation_identity("compare.py", "settings.py", "run.py"))
    target = runs/"selection"/f"{model.lower()}.json"
    if _resume_json(target, contract, args.resume):
        _validate_selection(json.loads(target.read_text()), runs, model, args.covariance)
        return
    # Reference checks are gates on focused points only.
    checks = dict(pip_mcmc_vs_post=[], ccl_reference=[])
    for index in range(25):
        mcmc = pip_path(runs, model, "focused", index, "mcmc")
        post = pip_path(runs, model, "focused", index, "post")
        checks["pip_mcmc_vs_post"].append(_score_files(cov, post, mcmc))
        c2 = ccl_path(runs, "release", model, "focused", index, "c2", "shared")
        c3 = ccl_path(runs, "release", model, "focused", index, "c3", "shared")
        checks["ccl_reference"].append(_score_files(cov, c3, c2))
    if any(not item["passes"] for values in checks.values() for item in values):
        raise RuntimeError("Focused pip or CCL reference accuracy check exceeds Delta chi2 0.2")
    summaries = []
    for candidate in settings.CANDIDATES:
        rows = []
        for index in range(25):
            source = pip_path(runs, model, "focused", index, "mcmc")
            trial = ccl_path(runs, "release", model, "focused", index,
                             candidate.name, "shared")
            value = _score_files(cov, source, trial)
            value.update(bank="focused", index=index,
                provenance=_load_npz(trial, fields=("provenance_json",))["provenance"])
            rows.append(value)
        summary = score_bank(rows, stage="test_a")
        summary["setting"] = candidate.name
        summaries.append(summary)
    selected = select_first(summaries)
    result = dict(model=model, selected=selected["setting"],
        checks=checks, candidates=summaries,
        covariance_sha256=sha(args.covariance),
        bank_sha256=sha(bank_path(runs, model)), contract=contract)
    _atomic_json(target, result)
    print(json.dumps(dict(model=model, selected=selected["setting"])))


def cmd_report(args):
    runs = _run_root(args)
    cov = _covariance(args.covariance)
    model = args.model
    selection = json.loads((runs/"selection"/f"{model.lower()}.json").read_text())
    choice = _validate_selection(selection, runs, model, args.covariance)
    inputs = _report_inputs(runs, model, args.covariance, choice)
    contract = dict(stage="report", model=model,
                    inputs={str(path): sha(path) for path in inputs},
                    implementation=implementation_identity("compare.py", "settings.py", "run.py"))
    target = runs/"reports"/f"{model.lower()}.json"
    if _resume_json(target, contract, args.resume):
        _validate_report(json.loads(target.read_text()), selection, runs, model,
                         args.covariance)
        return
    rows = {}
    for stage, version, mode, banks in (
        ("test_a", "release", "shared", ("focused", "broad", "held")),
        ("test_b", "branch", "own", ("focused", "broad")),
        ("released_flat", "release", "flat", ("focused", "broad")),
    ):
        scored = []
        for bank in banks:
            for index in range(25):
                reference_accuracy = "mcmc" if bank == "focused" else "post"
                source = pip_path(runs, model, bank, index, reference_accuracy)
                trial = ccl_path(runs, version, model, bank, index, choice, mode)
                value = _score_files(cov, source, trial)
                value.update(bank=bank, index=index,
                    reference_accuracy=reference_accuracy,
                    provenance=_load_npz(trial, fields=("provenance_json",))["provenance"])
                scored.append(value)
        rows[stage] = score_bank(scored, stage=stage,
                                 require_focused=stage != "released_flat")
    if not rows["test_b"]["focused_pass"]:
        raise RuntimeError("Test B PR full real-space Delta chi2 exceeded 0.2 on focused points")
    controls = None
    diagnostics = {}
    if model == "TATT":
        from .compare import negative_controls
        control_scores, isolated = {}, {}
        locations = {}
        for name in CONTROL_RUNS:
            bank, index = _control_location(runs, name)
            accuracy = "mcmc" if bank == "focused" else "post"
            reference = pip_path(runs, model, bank, index, accuracy)
            trial = ccl_path(runs, "release", model, bank, index,
                             choice, "shared_"+name)
            vs_pip = _score_files(cov, reference, trial)["delta_chi2"]
            # A broad point can already miss the pip target. Confirm that the
            # perturbation itself is detectable against the unperturbed CCL run.
            clean = ccl_path(runs, "release", model, bank, index, choice, "shared")
            vs_clean = _score_files(cov, clean, trial)["delta_chi2"]
            if name == SHEAR_DIAGNOSTIC:
                diagnostics[name] = dict(bank=bank, index=index, vs_pip=vs_pip,
                                         vs_clean_ccl=vs_clean)
                continue
            control_scores[name] = vs_pip
            isolated[name] = vs_clean
            locations[name] = dict(bank=bank, index=index)
        controls = dict(scores=negative_controls(control_scores),
                        isolated=negative_controls(isolated), locations=locations)
    report = dict(model=model, selected_setting=choice,
        focused_checks=selection["checks"], tests=rows,
        negative_controls=controls, diagnostics=diagnostics,
        broad_and_held_advisory_only=True,
        synthetic_w_covariance_cushion="Flag passing rows with marginal w Delta chi2 > 0.10",
        contract=contract)
    _validate_report(report, selection, runs, model, args.covariance)
    _atomic_json(target, report)
    print(json.dumps(dict(model=model, selected_setting=choice,
                          test_a=rows["test_a"]["focused_pass"],
                          test_b=rows["test_b"]["focused_pass"])))


def cmd_check(args):
    from .cosmolike_side import canonical_point
    runs = _run_root(args)
    covariance = _covariance(args.covariance)
    missing = []
    pip_package = code_identity("pip")
    pip_implementation = implementation_identity("cosmolike_side.py", "run.py")
    ccl_implementation = implementation_identity("ccl_side.py", "compare.py",
                                                  "settings.py", "run.py")
    covariance_digest = sha(args.covariance)
    survey_digest = sha(Path(survey.__file__))
    def verify(path, *, source=None, **fields):
        if not path.exists():
            missing.append(str(path))
            return
        try:
            record = _load_npz(path) if fields.get("stage") == "ccl" else None
            contract = record["contract"] if record is not None else _contract(path)
            if any(contract.get(key) != value for key, value in fields.items()):
                missing.append(f"stale contract: {path}")
                return
            if fields.get("stage") == "pip":
                point = _point(runs, fields["model"], fields["bank"], fields["index"])
                expected = dict(point=fingerprint(point),
                    bank_sha256=sha(bank_path(runs, fields["model"])),
                    covariance_sha256=covariance_digest,
                    survey_sha256=survey_digest,
                    implementation=pip_implementation, package=pip_package)
                if any(contract.get(key) != value for key, value in expected.items()):
                    missing.append(f"stale pip input: {path}")
                with np.load(path, allow_pickle=False) as archive:
                    meta = json.loads(str(archive["meta_json"]))
                if (meta.get("model") != fields["model"] or
                        meta.get("likelihood", {}).get("accuracy") != fields["accuracy"] or
                        meta.get("point") != canonical_point(point, model=fields["model"])):
                    missing.append(f"mismatched pip export point: {path}")
            elif fields.get("stage") == "ccl":
                if (source is None or contract.get("input_sha256") != sha(source) or
                        contract.get("implementation") != ccl_implementation or
                        contract.get("operator_sha256") !=
                        (operator_sha(operator_path(runs,
                            "mcmc" if fields["bank"] == "focused" else "post", 64))
                         if fields["mode"] == "shared" else None) or
                        any(contract.get("package", {}).get(key) != value
                            for key, value in record["provenance"].items()) or
                        any(record["settings"].get(key) != value
                            for key, value in contract.get("settings", {}).items()) or
                        record.get("failures") or record["dv"].shape != (1560,) or
                        not np.isfinite(record["dv"][covariance["mask"]]).all()):
                    missing.append(f"stale or invalid CCL vector: {path}")
                    return
                with np.load(source, allow_pickle=False) as archive:
                    original_point = json.loads(str(archive["meta_json"]))["point"]
                expected_point = _expected_control_point(fields.get("control"), original_point)
                if (contract.get("effective_point") != fingerprint(expected_point) or
                        (fields.get("control") not in (None, "limber_only_clustering") and
                         expected_point == original_point) or
                        (fields.get("control") == "limber_only_clustering") !=
                        (contract["settings"].get("clustering_limber_only") is True)):
                    missing.append(f"inactive or mismatched negative control: {path}")
        except (ValueError, KeyError, OSError):
            missing.append(f"invalid archive: {path}")
    for accuracy in ("mcmc", "post"):
        operator = operator_path(runs, accuracy, 64)
        sidecar = operator.with_suffix(".json")
        if not operator.exists() or not sidecar.exists():
            missing.append(str(operator))
        else:
            record = json.loads(sidecar.read_text())
            contract = record.get("contract", {})
            if (record.get("sha256") != sha(operator) or
                    contract.get("stage") != "operator" or
                    contract.get("accuracy") != accuracy or
                    contract.get("nquad") != 64 or
                    contract.get("survey_sha256") != survey_digest or
                    contract.get("package") != pip_package or
                    contract.get("implementation") != implementation_identity("run.py")):
                missing.append(f"stale operator: {operator}")
    for model in ("NLA", "TATT"):
        forecast = forecast_path(runs, model)
        bank = bank_path(runs, model)
        try:
            fc = _contract(forecast)
            if fc != dict(stage="forecast", model=model,
                    covariance_sha256=covariance_digest,
                    survey_sha256=survey_digest, package=pip_package,
                    implementation=implementation_identity("points.py",
                        "cosmolike_side.py", "run.py")):
                missing.append(f"stale forecast: {forecast}")
            bank_record = json.loads(bank.read_text())
            bc = bank_record.get("contract", {})
            if (bc.get("stage") != "bank" or bc.get("model") != model or
                    bc.get("forecast_sha256") != sha(forecast) or
                    bc.get("covariance_sha256") != covariance_digest or
                    bc.get("package") != pip_package or
                    bc.get("implementation") != implementation_identity("points.py", "run.py") or
                    any(len(bank_record.get("banks", {}).get(name, [])) != 25
                        for name in ("focused", "broad", "held"))):
                missing.append(f"stale or incomplete point bank: {bank}")
        except (ValueError, KeyError, OSError):
            missing.append(f"invalid forecast or point bank: {model}")
        chosen_path = runs/"selection"/f"{model.lower()}.json"
        if not chosen_path.exists():
            missing.append(str(chosen_path))
            continue
        try:
            selection = json.loads(chosen_path.read_text())
            choice = _validate_selection(selection, runs, model, args.covariance)
        except (ValueError, KeyError, OSError) as exc:
            missing.append(f"invalid selection: {chosen_path}: {exc}")
            continue
        for bank in ("focused", "broad", "held"):
            for index in range(25):
                accuracy = "mcmc" if bank == "focused" else "post"
                verify(pip_path(runs, model, bank, index, accuracy),
                       stage="pip", model=model, bank=bank, index=index,
                       accuracy=accuracy)
                if bank == "focused":
                    verify(pip_path(runs, model, bank, index, "post"),
                           stage="pip", model=model, bank=bank, index=index,
                           accuracy="post")
                expected = [("release", "shared", choice)]
                if bank == "focused":
                    expected.extend(("release", "shared", s.name)
                                    for s in settings.CANDIDATES)
                if bank != "held":
                    expected.extend((("branch", "own", choice),
                                     ("release", "flat", choice)))
                for version, mode, setting in expected:
                    path = ccl_path(runs, version, model, bank, index, setting, mode)
                    verify(path, source=pip_path(runs, model, bank, index, accuracy),
                           stage="ccl", version=version, model=model,
                           bank=bank, index=index, setting=setting, mode=mode)
        if model == "TATT":
            for control in CONTROL_RUNS:
                bank, index = _control_location(runs, control)
                path = ccl_path(runs, "release", model, bank, index,
                                choice, "shared_"+control)
                verify(path, source=pip_path(runs, model, bank, index,
                           "mcmc" if bank == "focused" else "post"),
                       stage="ccl", version="release", model=model,
                       bank=bank, index=index, setting=choice,
                       mode="shared", control=control)
        path = runs/"reports"/f"{model.lower()}.json"
        if not path.exists():
            missing.append(str(path))
        else:
            try:
                _validate_report(json.loads(path.read_text()), selection, runs,
                                 model, args.covariance)
            except (ValueError, KeyError, OSError) as exc:
                missing.append(f"invalid report: {path}: {exc}")
    if missing:
        raise RuntimeError(f"Incomplete benchmark: {len(missing)} files missing; first {missing[:3]}")
    print("Complete NLA and TATT pip banks and Test A/B/advisory reports")


def _worker_rank():
    """Avoid SLURM_NTASKS bleed into mpirun and serial preparatory steps."""
    for rank_key, size_key in (("OMPI_COMM_WORLD_RANK", "OMPI_COMM_WORLD_SIZE"),
                               ("PMI_RANK", "PMI_SIZE"),
                               ("SLURM_PROCID", "SLURM_NTASKS")):
        if rank_key in os.environ:
            if size_key not in os.environ:
                raise ValueError(f"Launcher {rank_key} has no matching {size_key}")
            rank, size = int(os.environ[rank_key]), int(os.environ[size_key])
            if not 0 <= rank < size:
                raise ValueError("Invalid launcher rank/size")
            return rank, size
        if size_key in os.environ and size_key != "SLURM_NTASKS":
            raise ValueError(f"Launcher {size_key} has no matching {rank_key}")
    return 0, 1


def cmd_matrix(args):
    runs = _run_root(args)
    tasks = []
    if args.phase in ("pip_focused", "pip_post_focused", "pip_advisory"):
        bank_names = (("focused",) if args.phase != "pip_advisory" else ("broad", "held"))
        for model in ("NLA", "TATT"):
            for bank in bank_names:
                for index in range(25):
                    tasks.append(dict(model=model, bank=bank, index=index,
                        accuracy="post" if args.phase != "pip_focused" else "mcmc"))
        action = cmd_pip
    else:
        choice = None
        if args.phase not in ("ccl_a_focused", "ccl_a_refined"):
            choice = {}
            for model in ("NLA", "TATT"):
                selection = json.loads((runs/"selection"/f"{model.lower()}.json").read_text())
                choice[model] = _validate_selection(selection, runs, model, args.covariance)
        if args.phase in ("ccl_a_focused", "ccl_a_refined"):
            setting_list = (settings.CANDIDATES[-1:] if args.phase == "ccl_a_refined"
                            else settings.CANDIDATES[:-1])
            for model in ("NLA", "TATT"):
                for setting in setting_list:
                    for index in range(25):
                        tasks.append(dict(model=model, bank="focused", index=index,
                            setting=setting.name, version="release", mode="shared", control=None))
        elif args.phase == "ccl_a_advisory":
            for model in ("NLA", "TATT"):
                for bank in ("broad", "held"):
                    for index in range(25):
                        tasks.append(dict(model=model, bank=bank, index=index,
                            setting=choice[model], version="release", mode="shared", control=None))
        elif args.phase in ("ccl_b", "ccl_flat"):
            for model in ("NLA", "TATT"):
                for bank in ("focused", "broad"):
                    for index in range(25):
                        tasks.append(dict(model=model, bank=bank, index=index,
                            setting=choice[model],
                            version="branch" if args.phase == "ccl_b" else "release",
                            mode="own" if args.phase == "ccl_b" else "flat", control=None))
        elif args.phase == "ccl_controls":
            for control in CONTROL_RUNS:
                bank, index = _control_location(runs, control)
                tasks.append(dict(model="TATT", bank=bank, index=index,
                    setting=choice["TATT"], version="release", mode="shared", control=control))
        else:
            raise ValueError("Unknown matrix phase")
        action = cmd_ccl
    rank, size = _worker_rank()
    for ordinal, task in enumerate(tasks):
        if ordinal % size != rank:
            continue
        options = argparse.Namespace(**vars(args))
        for key, value in task.items():
            setattr(options, key, value)
        action(options)
    print(json.dumps(dict(phase=args.phase, rank=rank, ranks=size,
                          assigned=sum(i % size == rank for i in range(len(tasks))))), flush=True)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("forecast", "bank", "operator", "pip", "ccl",
                                         "select", "report", "check", "matrix"))
    parser.add_argument("--runs", required=True)
    parser.add_argument("--covariance", type=Path)
    parser.add_argument("--model", choices=("NLA", "TATT"))
    parser.add_argument("--bank", choices=("focused", "broad", "held"))
    parser.add_argument("--index", type=int)
    parser.add_argument("--accuracy", choices=("mcmc", "post", "fisher"))
    parser.add_argument("--setting", choices=tuple(settings.BY_NAME))
    parser.add_argument("--version", choices=("release", "branch"))
    parser.add_argument("--mode", choices=("shared", "own", "flat"))
    parser.add_argument("--control", choices=CONTROL_RUNS)
    parser.add_argument("--expected-commit", default=PR_1296)
    parser.add_argument("--nquad", type=int, default=64)
    parser.add_argument("--threads", type=int, default=2)
    parser.add_argument("--seed", type=int, default=1296)
    parser.add_argument("--verify-stencils", action="store_true")
    parser.add_argument("--phase", choices=("pip_focused", "pip_post_focused",
        "pip_advisory", "ccl_a_focused", "ccl_a_refined", "ccl_a_advisory", "ccl_b",
        "ccl_flat", "ccl_controls"))
    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args(argv)
    if args.stage != "matrix" and _worker_rank()[1] != 1:
        parser.error("Only matrix stages may run on multiple ranks")
    if args.threads < 1 or args.nquad < 1:
        parser.error("Threads and quadrature order must both be positive")
    if args.stage in ("forecast", "bank", "pip", "ccl", "select", "report", "check", "matrix") and args.covariance is None:
        parser.error(f"{args.stage} requires --covariance")
    if args.stage in ("forecast", "bank", "pip", "ccl", "select", "report") and args.model is None:
        parser.error(f"{args.stage} requires --model")
    if args.stage == "operator" and args.accuracy is None:
        parser.error("operator requires --accuracy")
    if args.stage == "matrix" and args.phase is None:
        parser.error("matrix requires --phase")
    if args.stage in ("pip", "ccl") and (args.bank is None or args.index is None):
        parser.error(f"{args.stage} requires --bank and --index")
    if args.stage == "ccl" and any(value is None for value in
            (args.version, args.mode, args.setting)):
        parser.error("ccl requires --version, --mode and --setting")
    if args.stage == "forecast": cmd_forecast(args)
    elif args.stage == "bank": cmd_bank(args)
    elif args.stage == "operator": cmd_operator(args)
    elif args.stage == "pip": cmd_pip(args)
    elif args.stage == "ccl": cmd_ccl(args)
    elif args.stage == "select": cmd_select(args)
    elif args.stage == "report": cmd_report(args)
    elif args.stage == "check": cmd_check(args)
    elif args.stage == "matrix": cmd_matrix(args)


if __name__ == "__main__":
    main()
