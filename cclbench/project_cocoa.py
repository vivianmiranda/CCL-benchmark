"""Measure installed CoCoA TATT predictions against a fixed project export bank.

Run with the activated CoCoA interpreter and eight pinned physical cores::

    python -m cclbench.project_cocoa --cocoa "$ROOTDIR" --output FRESH.json BANK/*-TATT-CAMB-??.npz

Only the production likelihood.get_datavector call inside each model.loglikes is
clocked. CAMB, scoring, validation, and file I/O remain outside that interval.
"""

from __future__ import annotations

import argparse
import ctypes
from functools import wraps
import importlib
import json
import os
from pathlib import Path
import re
import statistics
import sys
from time import perf_counter

# Record affinity before numerical libraries can bind the calling thread.
from . import project_timing as timing

import numpy as np

from . import project_export as export
from . import run


def timing_hardware(binary):
    if os.environ.get("OMP_NUM_THREADS") != str(timing.THREADS):
        raise ValueError("Set OMP_NUM_THREADS=8 before importing the survey")
    return timing.timing_hardware({"binary": str(binary)})


def check_files(paths, identities):
    """Match every exported YAML, source, binary, and survey input byte for byte."""
    for key, path in paths.items():
        expected = identities.get(f"{key}_sha256")
        if expected is None or export.file_sha(Path(path)) != expected:
            raise ValueError(f"The installed {key} differs from the exported bank")


def check_revisions(cocoa, source, camb_root, identities):
    for key, path in (("cocoa", cocoa.parent), ("project", source), ("camb", camb_root),
                      ("cosmolike_core", cocoa / "external_modules/code/cosmolike_core")):
        expected = identities.get(f"{key}_revision")
        if expected is not None and export.git_revision(path) != expected:
            raise ValueError(f"The installed {key} revision differs from the exported bank")


def check_points(items, model, override):
    """Recreate the export's twelve sampled cosmologies from installed YAMLs."""
    sample = export.sampled_point(model.info()["params"],
                                  model.parameterization.sampled_params(), override)
    for index, (data, _) in enumerate(items):
        amplitude = sample["As_1e9"] * (1 + .001 * (index - (export.POINTS - 1) / 2))
        expected = dict(sample, As_1e9=amplitude)
        meta = data["meta"]
        if meta.get("physical_point") != expected or meta.get("as_1e9") != amplitude:
            raise ValueError(f"Point {index} differs from the installed evaluation YAML")
    return [data["meta"]["physical_point"] for data, _ in items]


def public_reason(error):
    return re.sub(r"(?<![\w.])/(?:[^\s'\";,]+)", "<path>", str(error))


def measure_series(model, likelihood, interface, library, prefix, items, references, points):
    """Clock the unmodified production method and verify each returned vector."""
    original = likelihood.get_datavector
    calls = []

    @wraps(original)
    def clocked(**parameters):
        start = perf_counter()
        vector = original(**parameters)
        seconds = perf_counter() - start
        calls.append((seconds, vector, parameters))
        return vector

    rows = []
    likelihood.get_datavector = clocked
    try:
        for (data, layout), reference, point in zip(items, references, points):
            calls.clear()
            row = dict(index=reference["index"], phase=reference["phase"],
                       reference_sha256=reference["reference_sha256"])
            try:
                # cached=False forces a fresh CAMB/theory and likelihood evaluation.
                loglikes = model.loglikes(point, cached=False, return_derived=False)
                if not np.isfinite(loglikes).all() or len(calls) != 1:
                    raise ValueError("Expected exactly one finite fresh native prediction")
                seconds, vector, parameters = calls[0]
                vector = np.asarray(vector, dtype=np.float64).ravel()
                if (not np.isfinite(seconds) or seconds <= 0 or vector.shape != layout.mask.shape
                        or not np.isfinite(vector).all() or np.any(vector[~layout.mask])
                        or not np.array_equal(np.asarray(interface.get_mask(), dtype=bool).ravel(), layout.mask)):
                    raise ValueError("The native prediction, clock, or mask changed")
                nuisance, flags = export.metadata_point(parameters, prefix, likelihood, library)
                if (nuisance != data["meta"]["point"]
                        or json.loads(json.dumps(flags)) != data["meta"]["likelihood"]):
                    raise ValueError("The native nuisance values or likelihood settings changed")
                digest = export.array_sha(vector)
                row.update(seconds=seconds, prediction_sha256=digest,
                           matches=digest == reference["reference_sha256"])
                if not row["matches"]:
                    raise ValueError("The native prediction differs from the exported bank")
            except Exception as error:
                row["matches"] = False
                row["failure"] = dict(kind=type(error).__name__, reason=public_reason(error))
                rows.append(row)
                break
            rows.append(row)
    finally:
        likelihood.get_datavector = original
    return rows


def summarize(rows):
    passed = (len(rows) == timing.COUNT
              and [row["index"] for row in rows] == list(range(timing.COUNT))
              and all(row.get("matches") is True for row in rows))
    result = dict(complete=passed, passed=passed, rows=rows)
    if passed:
        seconds = [row["seconds"] for row in rows[timing.WARMUPS:]]
        result.update(mean_seconds=statistics.mean(seconds),
                      median_seconds=statistics.median(seconds))
    return result


def measure(cocoa, output, paths):
    if output.exists() or not output.parent.is_dir():
        raise ValueError("Choose a new output file with an existing parent")
    if run._worker_rank()[1] != 1:
        raise ValueError("Use a single independent process")
    if (not os.environ.get("ROOTDIR") or Path(os.environ["ROOTDIR"]).resolve() != cocoa
            or not (cocoa / "projects").is_dir()):
        raise ValueError("Activate the CoCoA installation named by --cocoa")
    items, references, _ = timing.load_bank(paths)
    first, layout = items[0]
    meta = first["meta"]
    identities = meta["identities"]
    os.environ["COBAYA_NOMPI"] = "1"
    from cobaya.model import get_model
    from cobaya.yaml import yaml_load_file
    import cobaya

    source, prefix, name, info, override, installed_paths = export.prepare_configuration(
        cocoa, meta["project"], yaml_load_file)
    if not Path(cobaya.__file__).resolve().is_relative_to((cocoa / "cobaya").resolve()):
        raise ValueError("Use the activated CoCoA Cobaya interpreter")
    sys.path.insert(0, str(source / "interface"))
    interface = importlib.import_module(f"cosmolike_{source.name}_interface")
    binary = Path(interface.__file__).resolve()
    if binary.suffix != ".so" or not binary.is_relative_to((source / "interface").resolve()):
        raise ValueError("The compiled interface differs from the selected project")
    camb_root = (cocoa / "external_modules/code/CAMB").resolve()
    hardware = timing_hardware(binary)
    report = dict(schema_version=1, case=meta["project"], stage="cocoa_measure",
                  model="TATT", provider="CAMB", complete=False, passed=False,
                  warmups=timing.WARMUPS, timed=timing.TIMED,
                  camb_calculation_timed=False, mask_sha256=meta["mask_sha256"],
                  precision_sha256=meta["precision_sha256"],
                  reference_identity=identities, references=references, rows=[], **hardware)
    with get_model(info) as model:
        likelihood = model.likelihood[name]
        camb = model.theory["camb"].camb
        camb_binary = Path(camb.baseconfig.CAMBL).resolve()
        if (not Path(camb.__file__).resolve().is_relative_to(camb_root)
                or not camb_binary.is_relative_to(camb_root)):
            raise ValueError("CoCoA loaded CAMB from outside the selected installation")
        if camb.__version__ != identities["camb_version"] or cobaya.__version__ != identities[
                "cobaya_version"]:
            raise ValueError("The installed CAMB or Cobaya version changed")
        model.add_requirements({"Hubble": {"z": likelihood.z_interp_1D}})
        points = check_points(items, model, override)
        installed_paths.update(interface=binary, camb_binary=camb_binary,
                               dataset=Path(likelihood.path) / likelihood.data_file,
                               mask=Path(likelihood.mask_file), covariance=Path(likelihood.cov_file),
                               lens_nz=Path(likelihood.lens_file), source_nz=Path(likelihood.source_file),
                               observed_vector=Path(likelihood.data_vector_file))
        check_files(installed_paths, identities)
        check_revisions(cocoa, source, camb_root, identities)
        current = export.layout(interface, likelihood, meta["project"])
        if (not np.array_equal(current["mask"], layout.mask)
                or export.array_sha(current["mask"]) != meta["mask_sha256"]
                or export.array_sha(current["icov"]) != meta["precision_sha256"]):
            raise ValueError("The active native mask or precision differs from the bank")
        rows = measure_series(model, likelihood, interface, ctypes.CDLL(str(binary)), prefix,
                              items, references, points)
        report.update(summarize(rows))
        report.update(timing_hardware(binary))
        report["implementation"] = run.implementation_identity(
            "project_cocoa.py", "project_export.py", "project_timing.py")
        check_files(installed_paths, identities)
        check_revisions(cocoa, source, camb_root, identities)
    run._atomic_json(output, report)
    return 0 if report["passed"] else 1


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cocoa", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("points", type=Path, nargs="+", metavar="POINT")
    args = parser.parse_intermixed_args(argv)
    cocoa, output = args.cocoa.resolve(), args.output.resolve()
    points = [path.resolve() for path in args.points]
    os.chdir(cocoa)
    return measure(cocoa, output, points)


if __name__ == "__main__":
    raise SystemExit(main())
