"""Run two archived Limber stress inputs in the current CCL and CoCoA builds."""

import argparse
import ctypes as ct
import json
import math
import os
from pathlib import Path
import platform
import subprocess
import sys
import warnings

import numpy as np


HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
CCL = REPO.parent / "CCL"
COCOA = REPO.parent / "cocoa" / "Cocoa"
CORE = COCOA / "external_modules/code/cosmolike_core"
ARCHIVE = REPO / "diagnostics/limber_failure_survey"
SAVED = REPO / "archive/diagnostics/limber_failure_survey/results/20261007"
CASES = {
    "original": (SAVED, "known__pr_original"),
    "narrow": (SAVED / "targeted/narrow_width_0p003", "peak_0p003_0"),
}
ELL = 355.655882
PAIR = (3, 4)
PAIRS = [(i, j) for i in range(5) for j in range(i, 5)]
REFERENCE_TOL = 1e-5
REFERENCE_EPSREL = 1e-7
PANEL_Z = [3.5, 2.0, 1.5, 1.0, 0.7, 0.4, 0.2, 1e-5]
MATCHED = REPO / "cocoa_comparison/accuracy/matched.json"

sys.path.insert(0, str(ARCHIVE / "scripts"))
from common import digest, selected_case, write_json


def revision(path):
    return subprocess.check_output(["git", "-C", str(path), "rev-parse", "HEAD"], text=True).strip()


def archived_case(name):
    folder, case_id = CASES[name]
    manifest_path = folder / "manifest.json"
    manifest = json.loads(manifest_path.read_text())
    case = selected_case(manifest, case_id)
    family = case["family"]
    record = manifest["families"][family]
    names = {"npz": f"{family}.npz", "text": f"{family}.txt"}
    if "refined_npz_sha256" in record:
        names["refined_npz"] = f"{family}_refined.npz"
    paths = {kind: folder / "inputs" / filename for kind, filename in names.items()}
    provenance = {"manifest": {"path": str(manifest_path.relative_to(REPO)), "sha256": digest(manifest_path)}}
    for kind, path in paths.items():
        expected = record[f"{kind}_sha256"]
        if digest(path) != expected:
            raise ValueError(f"Archived input hash mismatch: {path}")
        provenance[kind] = {"path": str(path.relative_to(REPO)), "sha256": expected}
    return case, record["definition"], paths, provenance


def openmp_threads(binary):
    native = ct.CDLL(str(binary))
    native.omp_get_max_threads.argtypes = []
    native.omp_get_max_threads.restype = ct.c_int
    count = native.omp_get_max_threads()
    if count != 1:
        raise RuntimeError(f"Expected one OpenMP thread, found {count}")
    return count


def provenance(binary):
    return {
        "binary": str(binary.relative_to(REPO.parent)),
        "binary_sha256": digest(binary),
        "script_sha256": digest(__file__),
        "python": platform.python_version(),
        "numpy": np.__version__,
        "platform": platform.platform(),
        "openmp_threads": openmp_threads(binary),
        "thread_environment": {name: os.environ[name] for name in (
            "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"
        )},
    }


def native_qag_replay(rules, context, epsrel, rule, limit):
    """Replay the selected GSL rule on the independently accessed CCL kernels."""
    context["calls"].clear()
    context["errors"].clear()
    value, error = ct.c_double(), ct.c_double()
    workspace = rules.lib.gsl_integration_workspace_alloc(limit)
    if not workspace:
        raise MemoryError("GSL QAG workspace allocation failed")
    try:
        status = rules.lib.gsl_integration_qag(
            ct.byref(context["function"]), context["lo"], context["hi"],
            0.0, epsrel, limit, rule, workspace, ct.byref(value), ct.byref(error),
        )
    finally:
        rules.lib.gsl_integration_workspace_free(workspace)
    return {"value": value.value, "estimated_error": error.value, "status": status,
            "evaluations": len(context["calls"]), "callback_errors": list(context["errors"])}


def cquad_partition(rules, context, edges):
    segments = [rules.integrate(dict(context, lo=float(lo), hi=float(hi)), "cquad", REFERENCE_EPSREL)
                for lo, hi in zip(edges[:-1], edges[1:])]
    successful = all(row["value"] is not None and not any(row["status"]) and not row["callback_errors"]
                     for row in segments)
    value = math.fsum(row["value"] for row in segments) if successful else None
    return {"value": value, "successful": successful, "edges_logk": list(edges), "segments": segments}


def ccl_reference(rules, context, cosmo, make_tracers, paths, definition):
    from validate_narrow_support import partition

    lo, hi = context["lo"], context["hi"]
    if "refined_npz" not in paths:
        controls = {
            "whole_interval": cquad_partition(rules, context, [lo, hi]),
            "subdivided": cquad_partition(rules, context, np.linspace(lo, hi, 5)),
        }
    else:
        mean, sigma = definition["shared_mean_z"], definition["shared_sigma_z"]
        offsets = [-6, -3, -1, 0, 1, 3, 6]
        coarse, _ = partition(context, cosmo, ELL, mean, sigma, [-6, 0, 6])
        dense, _ = partition(context, cosmo, ELL, mean, sigma, offsets)
        with np.load(paths["refined_npz"]) as fine:
            tracers, _ = make_tracers(cosmo, fine["z"], fine["nz"], fine["centers"])
        fine_context = rules.context(cosmo, tracers, PAIR, ELL)
        fine_edges, _ = partition(fine_context, cosmo, ELL, mean, sigma, offsets)
        controls = {
            "coarse_peak_partition": cquad_partition(rules, context, coarse),
            "subdivided": cquad_partition(rules, context, dense),
            "doubled_input_grid": cquad_partition(rules, fine_context, fine_edges),
        }
    value = controls["subdivided"]["value"]
    changes = {name: (row["value"] / value - 1 if row["successful"] and value else None)
               for name, row in controls.items() if name != "subdivided"}
    valid = bool(value and value > 0 and all(x is not None and abs(x) <= REFERENCE_TOL for x in changes.values()))
    return {"value": value, "accepted": valid, "cquad_epsrel": REFERENCE_EPSREL,
            "relative_acceptance": REFERENCE_TOL, "relative_changes": changes, "controls": controls}


def run_ccl(case, definition, paths, shared):
    import camb
    import pyccl as ccl
    import scipy
    from ccl_helpers import GSLRules, make_cosmology, make_tracers, warning_records
    from run_ccl import export_power

    binary = Path(ccl.lib._ccllib.__file__).resolve()
    if not binary.is_relative_to(CCL):
        raise RuntimeError(f"Activate the benchmark's adjacent CCL build. Imported {binary}")
    record = provenance(binary)
    rules = GSLRules()
    native = ct.CDLL(str(binary))
    if ct.cast(native.gsl_integration_qag, ct.c_void_p).value != ct.cast(rules.lib.gsl_integration_qag, ct.c_void_p).value:
        raise RuntimeError("The GSL diagnostic and CCL resolve different QAG implementations")
    helpers = [ARCHIVE / "scripts" / name for name in (
        "common.py", "ccl_helpers.py", "run_ccl.py", "validate_narrow_support.py"
    )] + [ARCHIVE.parent / "limber_false_success/vendor/validate_limber_bad_point.py"]
    record.update(ccl_commit=revision(CCL), ccl_version=ccl.__version__, camb_version=camb.__version__,
                  scipy_version=scipy.__version__, gsl_version=rules.version, gsl_library=rules.path,
                  helper_sha256={str(p.relative_to(REPO)): digest(p) for p in helpers})
    cosmo = make_cosmology(case)
    with np.load(paths["npz"]) as data:
        tracers, bias = make_tracers(cosmo, data["z"], data["nz"], data["centers"])
        record["redshift_samples"] = data["z"].size
    record["bias"] = bias.tolist()
    ccl.update_warning_verbosity("high")
    context = rules.context(cosmo, tracers, PAIR, ELL)
    ref = ccl_reference(rules, context, cosmo, make_tracers, paths, definition)
    record["independent_reference"] = ref
    options = json.loads(MATCHED.read_text())
    params = cosmo.cosmo.gsl_params
    default_rule = params.INTEGRATION_LIMBER_GAUSS_KRONROD_POINTS
    default_epsrel = params.INTEGRATION_LIMBER_EPSREL
    profiles = {
        "archive_qag": (default_rule, default_epsrel, "qag_quad"),
        "readme_limber_qag": (options["limber_rule"], options["limber_epsrel"], "qag_quad"),
        "native_spline": (default_rule, default_epsrel, "spline"),
    }
    record["gsl_iteration_limit"] = params.N_ITERATION
    record["readme_limber_settings_sha256"] = digest(MATCHED)
    record["spectra"] = {}
    for name, (rule, epsrel, method) in profiles.items():
        params.INTEGRATION_LIMBER_GAUSS_KRONROD_POINTS = rule
        params.INTEGRATION_LIMBER_EPSREL = epsrel
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            spectra = [float(ccl.angular_cl(cosmo, tracers[i], tracers[j], ELL, l_limber=-1,
                                            limber_integration_method=method)) for i, j in PAIRS]
        value = spectra[PAIRS.index(PAIR)]
        row = {"method": method, "values": spectra, "warnings": warning_records(caught),
               "primary_relative_error": value / ref["value"] - 1 if ref["accepted"] else None}
        if method == "qag_quad":
            replay = native_qag_replay(rules, context, epsrel, rule, params.N_ITERATION)
            row.update(rule=rule, epsrel=epsrel, replay=replay,
                       native_matches_replay=math.isclose(value, replay["value"], rel_tol=1e-11))
        record["spectra"][name] = row
    shared.mkdir(parents=True, exist_ok=True)
    record["shared_power"] = export_power(cosmo, case, shared)
    return record


def run_cocoa(case, paths, ccl_record, shared):
    if Path(os.environ.get("ROOTDIR", "")).resolve() != COCOA:
        raise RuntimeError(f"Activate the adjacent CoCoA environment at {COCOA}")
    import cosmolike_lsst_y1_interface as ci
    import scipy

    binary = Path(ci.__file__).resolve()
    if not binary.is_relative_to(COCOA) or binary.suffix != ".so":
        raise RuntimeError(f"Expected the adjacent compiled CoCoA interface, got {binary}")
    record = provenance(binary)
    sys.path.insert(0, str(CORE))
    from cosmolike_notebook_utils.covariance.accuracy import covariance_accuracy
    from cosmolike_notebook_utils.covariance.power import refine_power_tables

    shared_record = ccl_record["shared_power"]
    table_path = shared / shared_record["path"]
    if digest(table_path) != shared_record["sha256"]:
        raise ValueError(f"Shared CCL tables changed: {table_path}")
    with np.load(table_path) as arrays:
        tables = {name: arrays[name] for name in arrays.files}
    tables["omegan2"] = float(tables["omegan2"])
    tables = refine_power_tables(tables, refinement=shared_record["cocoa_refinement"])
    ci.initial_setup()
    ci.init_accuracy_boost(accuracy_boost=1., integration_accuracy=0)
    ci.init_probes(possible_probes="3x2pt")
    ci.init_IA(ia_model=0, ia_redshift_evolution=2, ia_code=0)
    ci.init_bias(bias_model=[0] * 5)
    ci.init_photoz_conventions(interpolation_type=1, zmid_convention=1)
    ci.init_cosmo_runmode(is_linear=False)
    nz_path = str(paths["text"])
    ci.init_redshift_distributions_from_files(lens_multihisto_file=nz_path, lens_ntomo=5,
                                             source_multihisto_file=nz_path, source_ntomo=5)
    p = case["parameters"]
    ci.set_cosmology(omegam=p["Omega_m"], omegab=p["Omega_b"], H0=100*p["h"], **tables)
    zeros = [0.] * 5
    ci.set_nuisance_bias(B1=ccl_record["bias"], B2=zeros, B_MAG=zeros, B3nl=zeros, BK=zeros)
    ci.set_nuisance_ia(A1=zeros, A2=zeros, B_TA=zeros)
    ci.set_nuisance_shear_photoz(bias=zeros)
    ci.set_nuisance_clustering_photoz(bias=zeros)
    ci.set_nuisance_shear_calib(M=zeros)

    ell = np.array([ELL])
    edges = 1. / (1. + np.array(PANEL_Z))
    covariance = []
    for level in range(7):
        profile = covariance_accuracy(accuracy_boost=1, integration_accuracy=level)
        nquad, nwindow = profile["radial_nquad"], profile["nwindow"]
        out = ci.covariance.covariance_spectra(
            ell=ell, a_edges=edges, nquad=nquad, nwindow=nwindow, include_ia=False,
            include_rsd=False, linear=False, nonlimber_lmax=0, include_oneloop=False,
        )
        if out["geometry"].shape[-1] != nquad * (len(edges) - 1):
            raise ValueError("Native CoCoA returned an unexpected radial node count")
        covariance.append({"integration_accuracy": level, "nodes_per_panel": nquad,
                           "window_samples": nwindow, "values": [float(out["spectra"][0, i, j]) for i, j in PAIRS]})

    autos = []
    for level, multiplier, base in [(0, 1., 128), (0, 2., 128), (0, 4., 128),
                                    (3, 1., 1024), (10, 1., 8192), (10, 2., 8192)]:
        ci.init_accuracy_boost(accuracy_boost=1., integration_accuracy=level,
                               integration_accuracy_gg=multiplier)
        matrix = ci.C_gg_tomo_limber(l=ell)
        autos.append({"integration_accuracy": level, "integration_accuracy_gg": multiplier,
                      "nodes_per_panel_from_source": math.ceil(multiplier*base),
                      "values": np.diag(matrix[0]).tolist()})
    primary_ref = ccl_record["independent_reference"]
    record.update(core_commit=revision(CORE), lsst_y1_commit=revision(COCOA / "projects/lsst_y1"),
                  scipy_version=scipy.__version__, shared_power=shared_record, accuracy_boost=1,
                  power_k_nodes=len(tables["log10k_2D"]), a_panel_redshifts=PANEL_Z,
                  covariance_scope="Density-only Limber gg from the covariance-owned all-pairs spectrum API",
                  auto_scope="Ordinary Limber gg batch, auto-spectra with RSD",
                  covariance_ladder=covariance, ordinary_gg_auto_ladder=autos,
                  covariance_primary_cross_code_offset_to_ccl_reference=(
                      covariance[-1]["values"][PAIRS.index(PAIR)] / primary_ref["value"] - 1
                      if primary_ref["accepted"] else None))
    for ladder in (covariance, autos):
        values = np.array([row["values"] for row in ladder])
        if not np.all(np.isfinite(values)) or np.any(values[-1] <= 0):
            raise ValueError("CoCoA spectra require positive, finite reference denominators")
        for row, relative in zip(ladder, values / values[-1] - 1):
            row["relative_changes_from_finest"] = relative.tolist()
            row["maximum_absolute_relative_change"] = float(np.max(np.abs(relative)))
    return record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("engine", choices=["ccl", "cocoa"])
    parser.add_argument("--case", choices=CASES, required=True)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--shared-directory", required=True, type=Path)
    args = parser.parse_args()
    thread_vars = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")
    if any(os.environ.get(name) != "1" for name in thread_vars):
        parser.error("Set OMP_NUM_THREADS, OPENBLAS_NUM_THREADS, MKL_NUM_THREADS and VECLIB_MAXIMUM_THREADS to 1")
    output, shared = args.output.resolve(), args.shared_directory.resolve()
    destination = output / f"{args.case}_{args.engine}.json"
    if destination.exists():
        raise FileExistsError(destination)
    case, definition, paths, inputs = archived_case(args.case)
    metadata = {"case": case, "input_definition": definition, "inputs": inputs,
                "ell": ELL, "primary_pair_zero_based": PAIR, "pairs_zero_based": PAIRS}
    if args.engine == "ccl":
        result = run_ccl(case, definition, paths, shared)
    else:
        ccl_path = output / f"{args.case}_ccl.json"
        ccl_record = json.loads(ccl_path.read_text())
        if ccl_record["case"] != case or ccl_record["inputs"] != inputs:
            raise ValueError("The selected CCL and CoCoA inputs differ")
        result = run_cocoa(case, paths, ccl_record, shared)
        result["ccl_record_sha256"] = digest(ccl_path)
    write_json(destination, dict(metadata, **result))
    print(destination, flush=True)
    if args.engine == "ccl" and not result["independent_reference"]["accepted"]:
        raise RuntimeError("Independent CCL CQUAD controls did not converge")


if __name__ == "__main__":
    main()
