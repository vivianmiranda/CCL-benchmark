"""Select and time independent PR #1296 predictions for an actual CAMB project bank.

Use the documented env_ccl_branch. Run "select --output selection.json POINTS..."
first, then "measure --selection selection.json --output timing.json POINTS...".
Supply the same twelve ordered exports in both stages. Selection uses accuracy in
fixed candidate order. Measurement uses one fresh series on eight physical cores.
"""

from __future__ import annotations

import argparse
import ctypes
from dataclasses import dataclass
import hashlib
import json
import os
from pathlib import Path
import platform
import re
import statistics
import subprocess
from time import perf_counter
import warnings

# OpenMP may bind the main thread while NumPy or CCL imports.
AFFINITY = sorted(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else None

import numpy as np
from scipy.linalg import cholesky

from . import run, settings
from .compare import calibrate_spectra

WARMUPS = 2
TIMED = 10
COUNT = WARMUPS + TIMED
THREADS = 8
THRESHOLD = settings.PASS_DELTA_CHI2
CASES = ("lsst_y1", "roman_real", "roman_fourier", "des_y3", "desy1xplanck_optical")


@dataclass
class Layout:
    real: bool
    grid: np.ndarray
    ss: list
    gs: list
    gg: list
    blocks: np.ndarray
    mask: np.ndarray

    @property
    def optical_size(self):
        return int(self.blocks[:3].sum())


def array_sha(value):
    return hashlib.sha256(np.ascontiguousarray(value).tobytes()).hexdigest()


def pairs(data, key, nfirst, nsecond):
    prior = data[key]
    if (prior.ndim != 2 or prior.shape[1:] != (2,) or prior.dtype.kind not in "iu"
            or not len(prior) or (prior < 0).any() or (prior[:, 0] >= nfirst).any()
            or (prior[:, 1] >= nsecond).any()):
        raise ValueError(f"Invalid project {key}")
    result = [tuple(pair) for pair in prior.tolist()]
    if len(set(result)) != len(result):
        raise ValueError(f"Duplicate project {key}")
    return result


def survey_layout(data):
    """Validate the native pair order, angular units and every retained row."""
    meta = data["meta"]
    real = meta["project"] != "roman_fourier"
    if real:
        if meta["theta_unit"] != "degrees" or "ell_centers" in data:
            raise ValueError("Real-space input requires angular edges in degrees")
        grid = data["theta_edges_deg"]
        if "theta_edges_arcmin" in data and not np.allclose(
                grid * 60., data["theta_edges_arcmin"], rtol=1e-13, atol=0):
            raise ValueError("Project angular edges disagree across units")
        if grid.size and grid[-1] > 180.:
            raise ValueError("Angular edges must be within 180 degrees")
    else:
        if "theta_edges_deg" in data:
            raise ValueError("Fourier input requires the project band centers")
        grid = data["ell_centers"]
        if grid.size and grid[0] < 2.:
            raise ValueError("This Fourier comparison requires spin-2 band centers at ell >= 2")
    if (grid.ndim != 1 or len(grid) < 2 or not np.isfinite(grid).all()
            or grid[0] <= 0 or not np.all(np.diff(grid) > 0)):
        raise ValueError("Invalid project angular or multipole grid")

    ns, nl = len(data["nz_source"]), len(data["nz_lens"])
    ss = pairs(data, "ss_pairs", ns, ns)
    gs = pairs(data, "gs_pairs", nl, ns)
    gg = pairs(data, "gg_pairs", nl, nl)
    if set(ss) != {(i, j) for i in range(ns) for j in range(i, ns)}:
        raise ValueError("Project shear pairs must cover the upper triangle")
    if gg != [(i, i) for i in range(nl)]:
        raise ValueError("Project galaxy clustering must contain one ordered (i, i) auto per lens bin")

    blocks = data["block_sizes"]
    bins = len(grid) - int(real)
    expected = bins * np.array([(2 if real else 1) * len(ss), len(gs), len(gg)])
    mask = data["mask"]
    if (blocks.ndim != 1 or blocks.dtype.kind not in "iu" or (blocks < 0).any()
            or not np.array_equal(blocks[:3], expected) or blocks.sum() != mask.size
            or mask.ndim != 1 or mask.dtype != np.bool_):
        raise ValueError("Project mask does not match its native pair-major block layout")
    if not mask.any() or mask[int(expected.sum()):].any():
        raise ValueError("Empty optical mask or retained non-optical probes")
    if not real:
        shear = mask[:expected[0]].reshape(len(ss), bins)
        if shear[:, grid >= meta["likelihood"]["l_max_shear"]].any():
            raise ValueError("A retained Fourier shear band lies beyond the native shear cap")
    return Layout(real, grid, ss, gs, gg, blocks, mask)


def check_controls(data, layout):
    meta = data["meta"]
    flags, point = meta["likelihood"], meta["point"]
    if (flags["IA_model"] != 1 or flags["IA_code"] != 0 or flags["IA_redshift_evolution"] != 3
            or flags["use_emulator"] != 0):
        raise ValueError("The reference must use CAMB and the native redshift-dependent TATT model")
    if not (meta["ia_one_plus_z_pivot"] == 1.62 and meta["ia_c1_rhocrit"] == 0.01389):
        raise ValueError("The project's IA pivot or normalization differs from the benchmark model")
    unsupported = ("include_HOD_GX", "include_halo_IA", "use_lowrank_DD_GG",
                   "use_nonlinear_kaiser_GG", "has_b2_galaxies")
    if any(flags[name] not in (0, False) for name in unsupported):
        raise ValueError("An active project term has no equivalent in the benchmark CCL prediction")
    if flags.get("k_window_active", False):
        raise ValueError("The benchmark does not support a Fourier k projection window")
    for key in ("adopt_limber_ss", "adopt_limber_gs", "adopt_limber_gg",
                "include_RSD_GG", "include_RSD_GS"):
        if type(flags[key]) not in (bool, int) or flags[key] not in (0, 1):
            raise ValueError(f"Invalid project switch {key}")
    cap = flags["lmax_nonlimber"]
    if type(cap) is not int or cap < 5:
        raise ValueError("Invalid project non-Limber multipole cap")
    if layout.real and (type(flags["lmax"]) is not int or flags["lmax"] < cap):
        raise ValueError("The project full-sky grid must contain the non-Limber multipoles")
    if abs(meta["pars"].get("omk", 0.)) > 1e-12:
        raise ValueError("The benchmark CCL implementation supports flat geometry")
    if any(point.get(f"LSST_PM{i+1}", 0.) != 0 for i, _ in layout.gg):
        raise ValueError("The benchmark CCL prediction does not support a nonzero point mass")
    if any(point.get(f"LSST_{name}_{i+1}", 0.) != 0 for i, _ in layout.gg
           for name in ("B2", "BS2", "B3NL", "BK", "ASEL", "ALPHA2")):
        raise ValueError("An active higher-order galaxy bias has no supported CCL mapping")

    z = data["nz_z"]
    if (z.ndim != 1 or len(z) < 3 or z[0] < 0 or not np.isfinite(z).all()
            or not np.all(np.diff(z) > 0)):
        raise ValueError("Invalid shared n(z) grid")
    for kind in ("source", "lens"):
        nz, norm, zmean = (data[key] for key in
                           (f"nz_{kind}", f"nz_{kind}_norm", f"{kind}_zmean"))
        if (nz.ndim != 2 or nz.shape[1:] != z.shape or not np.isfinite(nz).all()
                or norm.shape != (len(nz),) or not np.isfinite(norm).all() or (norm <= 0).any()
                or zmean.shape != norm.shape or not np.isfinite(zmean).all() or (zmean < 0).any()):
            raise ValueError(f"Invalid survey {kind} n(z), normalizations or means")
        area = np.sum((nz[:, 1:] + nz[:, :-1]) * np.diff(z) / 2., axis=1)
        if not np.allclose(norm, area, rtol=1e-12, atol=0):
            raise ValueError(f"Survey {kind} normalization differs from the shared n(z)")
    for field, family in (("lens_bias_z", "B1"), ("lens_bmag", "BMAG")):
        expected = np.array([point[f"LSST_{family}_{i+1}"] for i, _ in layout.gg], dtype=float)
        if not np.isfinite(expected).all():
            raise ValueError(f"Invalid project {family} values")
        if field in data:
            actual = data[field]
            if actual.shape != (len(expected), len(z)) or not np.allclose(
                    actual, expected[:, None], rtol=1e-12, atol=1e-12):
                raise ValueError(f"Only constant per-bin {family} is supported")



def check_export_identity(identity):
    required = {"interface_sha256", "camb_binary_sha256", "dataset_sha256",
                "mask_sha256", "covariance_sha256", "lens_nz_sha256", "source_nz_sha256",
                "camb_version", "cobaya_version"}
    if not isinstance(identity, dict) or required - identity.keys():
        raise ValueError("Project identity is missing a reference input digest or dependency version")
    for key, value in identity.items():
        if key.endswith("_sha256"):
            pattern = r"[0-9a-f]{64}"
        elif key.endswith("_revision"):
            pattern = r"[0-9a-f]{40}"
        elif key.endswith("_version"):
            pattern = r"[A-Za-z0-9][A-Za-z0-9_.+-]*"
        else:
            raise ValueError(f"Unexpected project identity field {key}")
        if not isinstance(value, str) or not re.fullmatch(pattern, value):
            raise ValueError(f"Invalid public project identity field {key}")

def load_bank(paths):
    if len(paths) != COUNT:
        raise ValueError(f"Expected {COUNT} ordered project exports")
    items, references = [], []
    for index, path in enumerate(paths):
        with np.load(path, allow_pickle=False) as archive:
            data = dict(archive)
        data["meta"] = meta = json.loads(data["meta"].item())
        if (meta["project"] not in CASES or meta["model"] != "TATT" or meta["provider"] != "CAMB"
                or meta["reference_source"] != "project"):
            raise ValueError("Expected an actual project TATT CAMB reference")
        phase = "warmup" if index < WARMUPS else "timed"
        if type(meta["point_index"]) is not int or meta["point_index"] != index or (
                meta["warmup"] is not (phase == "warmup")):
            raise ValueError(f"Point {index} must be the original {phase} export")
        layout = survey_layout(data)
        check_controls(data, layout)
        check_export_identity(meta["identities"])
        dv = data["dv"]
        if (dv.shape != layout.mask.shape or not np.isfinite(dv).all()
                or np.any(dv[~layout.mask]) or not np.array_equal(dv[layout.mask], data["dv_retained"])
                or array_sha(dv) != meta["dv_sha256"]):
            raise ValueError(f"Invalid native vector at index {index}")
        if (array_sha(layout.mask) != meta["mask_sha256"]
                or array_sha(data["icov"]) != meta["precision_sha256"]):
            raise ValueError(f"Mask or precision digest mismatch at index {index}")
        reference = dict(index=index, phase=phase, point_sha256=run.sha(path),
                         reference_sha256=meta["dv_sha256"], cosmology=run.fingerprint(meta["pars"]),
                         linear_sha256=array_sha(data["pk_linear"]))
        items.append((data, layout))
        references.append(reference)
    first, layout = items[0]
    static_meta = ("project", "model", "provider", "likelihood", "point", "identities",
                   "mask_sha256", "precision_sha256")
    static_arrays = ("block_sizes", "ss_pairs", "gs_pairs", "gg_pairs")
    static_arrays += ("theta_edges_deg",) if layout.real else ("ell_centers",)
    if any(any(item["meta"][key] != first["meta"][key] for key in static_meta)
           or any(not np.array_equal(item[key], first[key]) for key in static_arrays)
           for item, _ in items[1:]):
        raise ValueError("Project controls, nuisance point, pair layout, mask or weights differ across points")
    if any(len({row[key] for row in references}) != COUNT for key in ("cosmology", "linear_sha256")):
        raise ValueError("Each warmup and timed point must use a distinct cosmology and linear CAMB table")
    precision = first["icov"]
    retained = int(layout.mask.sum())
    if (precision.shape != (retained, retained) or not np.isfinite(precision).all()
            or not np.allclose(precision, precision.T, rtol=1e-9, atol=1e-14)):
        raise ValueError("Need the full project precision on exactly the retained rows")
    # scipy gives an upper factor U with U.T @ U = the retained precision.
    return items, references, cholesky(precision, lower=False)


def lens_reference(api, cosmo, data):
    """The documented c0–c3 lens pivot, using only the shared CAMB power."""
    a = data["a_pk"][data["a_pk"] >= data["a_growth"][0]]
    k = data["k_pk"]
    growth = api.growth_factor(cosmo, a)
    linear = cosmo.get_linear_power()
    results = []
    for mean in data["lens_zmean"]:
        pivot = 1. / (1. + mean)
        amplitude = linear(k, pivot, cosmo) / api.growth_factor(cosmo, pivot)**2
        results.append(api.Pk2D(a_arr=a, lk_arr=np.log(k), is_logp=True,
                               pk_arr=np.log(growth[:, None]**2 * amplitude[None, :])))
    return results


def project_angular(api, cosmo, options):
    """Check that the native CCL call used the requested Limber/FKEM split."""
    def project(first, second, modes, power, *, switch=-1, linear=None):
        kwargs = {}
        if linear is not None:
            kwargs.update(non_limber_integration_method="FKEM", p_of_k_a_lin=linear,
                          fkem_Nchi=options["fkem_Nchi"], fkem_chi_min=options["fkem_chi_min"])
        value, info = api.angular_cl(cosmo, first, second, modes, p_of_k_a=power,
            l_limber=switch, limber_integration_method=options["limber_method"],
            return_meta=True, **kwargs)
        if info["l_limber"] != switch or value.shape != modes.shape or not np.isfinite(value).all():
            raise ValueError("CCL did not return the full requested multipole projection")
        return value
    return project


def project_lens(project, first, second, modes, power, linear, cap, real):
    if linear is None:
        return project(first, second, modes, power)
    if real:
        return project(first, second, modes, power, switch=cap - 2, linear=linear)

    # Native Fourier rows are values at fractional band centers. Project the
    # Limber part there and interpolate the FKEM correction between integers.
    result = project(first, second, modes, power)
    low = modes < cap - 1
    if low.any():
        centers = modes[low]
        integers = np.unique(np.r_[np.floor(centers), np.ceil(centers)])
        # The PR requires the first mode to be strictly below its switch.
        requested = integers if len(integers) > 1 else np.r_[integers, integers[0] + 1.]
        combined = project(first, second, requested, power,
                           switch=int(requested[-1]), linear=linear)[:len(integers)]
        limber = project(first, second, integers, power)
        result[low] += np.interp(centers, integers, combined - limber)
    return result


def correlation_vector(api, cosmo, layout, ell, spectra):
    """Call the PR's full-sky binned transform with the survey's exact edges."""
    ee, bb, gs, gg = (spectra[key] for key in ("ee", "bb", "gs", "gg"))
    result = np.zeros(len(layout.mask))
    if layout.real:
        grid = layout.grid
        bins = len(grid) - 1
        rows = ((kind, spectrum) for kind, values in
                (("GG+", ee + bb), ("GG-", ee - bb), ("NG", gs), ("NN", gg))
                for spectrum in values)
        for index, (kind, spectrum) in enumerate(rows):
            block = slice(index * bins, (index + 1) * bins)
            retain = layout.mask[block]
            if retain.any():
                try:
                    values = api.correlation(cosmo, ell=ell, C_ell=spectrum, type=kind,
                        theta=grid[:-1], theta_max=grid[1:], method="legendre")
                except (ValueError, RuntimeError, api.CCLError) as exc:
                    raise RuntimeError(f"CCL {kind} projection failed for pair row {index}: {exc}") from exc
                if np.shape(values) != (bins,) or not np.isfinite(values).all():
                    raise ValueError(f"CCL {kind} projection was incomplete for pair row {index}")
                result[block] = values
    else:
        result[:layout.optical_size] = np.concatenate((ee.ravel(), gs.ravel(), gg.ravel()))
    result[~layout.mask] = 0.
    return result


def evaluate(data, layout, options):
    """Build fresh native CCL tracers and TATT for one complete project vector."""
    import pyccl as api

    try:
        return evaluate_project(api, data, layout, options)
    except (api.CCLError, api.CCLWarning) as exc:
        raise RuntimeError(str(exc)) from exc


def evaluate_project(api, data, layout, options):
    from .ccl_side import _a1, _shear_delta, _tatt, calculator, ccl_accuracy

    meta = data["meta"]
    point, flags = meta["point"], meta["likelihood"]
    z = data["nz_z"]
    cap = flags["lmax_nonlimber"]
    ell = np.arange(1., options["ell_max"]) if layout.real else layout.grid
    nodes = options.get("high_ell_nodes")
    if nodes is not None:
        if not layout.real:
            raise ValueError("Fourier spectra use the exact project band centers")
        from . import multipole_table

        full_ell = ell
        ell = multipole_table.grid(options["ell_max"], cap, nodes)
    spin = ell >= 2.
    ell2 = ell[spin]
    kernel = {"n_samples": options["kernel_samples"]}

    def extend(value):
        full = np.zeros_like(ell)
        full[spin] = value
        return full

    with ccl_accuracy(options, a_pk_min=data["a_pk"][0]), warnings.catch_warnings():
        warnings.filterwarnings("error", message=".*Defaulting to Limber.*", category=api.CCLWarning)
        cosmo = calculator(data)
        source_nz, lens_nz = data["nz_source"], data["nz_lens"]
        source = [api.WeakLensingTracer(cosmo, dndz=(z, n), ia_bias=(z, _a1(point, z)),
                                      use_A_ia=True, **kernel) for n in source_nz]
        wl = [api.WeakLensingTracer(cosmo, dndz=(z, n), **kernel) for n in source_nz]
        ia = [api.WeakLensingTracer(cosmo, dndz=(z, n), has_shear=False,
                                  ia_bias=(z, np.ones_like(z)), use_A_ia=False, **kernel)
              for n in source_nz]

        def lenses(rsd):
            result = []
            for i, n in enumerate(lens_nz, start=1):
                b1, bmag = point[f"LSST_B1_{i}"], point[f"LSST_BMAG_{i}"]
                # CCL takes the count slope s, with coefficient (5s - 2).
                mag = (z, np.full_like(z, (bmag + 2.) / 5.)) if bmag else None
                result.append(api.NumberCountsTracer(cosmo, dndz=(z, n), has_rsd=bool(rsd),
                    bias=(z, np.full_like(z, b1)), mag_bias=mag, **kernel))
            return result

        lens_gg = lenses(flags["include_RSD_GG"])
        lens_gs = (lens_gg if flags["include_RSD_GS"] == flags["include_RSD_GG"]
                   else lenses(flags["include_RSD_GS"]))
        pk_mi, pk_ii, pk_bb, pk_extra = _tatt(cosmo, data, point, options, z)
        nonlin = cosmo.get_nonlin_power()
        refs = lens_reference(api, cosmo, data)
        angular = project_angular(api, cosmo, options)
        ee = np.array([extend(
            angular(wl[i], wl[j], ell2, nonlin) + angular(wl[i], ia[j], ell2, pk_mi)
            + angular(ia[i], wl[j], ell2, pk_mi) + angular(ia[i], ia[j], ell2, pk_ii))
            for i, j in layout.ss])
        bb = np.array([extend(angular(ia[i], ia[j], ell2, pk_bb)) for i, j in layout.ss])
        shear_grid = ell if layout.real else ell[ell < cap - 1]
        low, delta = _shear_delta(cosmo, source, layout.ss, shear_grid, data, options)
        if delta is not None:
            ee[:, np.flatnonzero(low)] += delta
        gs = np.array([extend(
            project_lens(angular, lens_gs[i], source[j], ell2, nonlin,
                         None if flags["adopt_limber_gs"] else refs[i], cap, layout.real)
            + angular(lens_gs[i], ia[j], ell2, pk_extra)) for i, j in layout.gs])
        gg = np.array([project_lens(angular, lens_gg[i], lens_gg[j], ell, nonlin,
                      None if flags["adopt_limber_gg"] else refs[i], cap, layout.real)
                      for i, j in layout.gg])

        # CCL tracers normalize dN/dz. Restore the geometric amplitude of
        # the supplied survey distribution, once per normalized tracer leg.
        for values, pairs_, a, b in (
                (ee, layout.ss, "source", "source"), (bb, layout.ss, "source", "source"),
                (gs, layout.gs, "lens", "source"), (gg, layout.gg, "lens", "lens")):
            first, second = data[f"nz_{a}_norm"], data[f"nz_{b}_norm"]
            values *= np.array([first[i] * second[j] for i, j in pairs_])[:, None]
        spectra = calibrate_spectra(dict(ee=ee, bb=bb, gs=gs, gg=gg), point,
                                    ss_pairs=layout.ss, gs_pairs=layout.gs)
        if any(not np.isfinite(values).all() for values in spectra.values()):
            raise ValueError("CCL returned nonfinite TATT spectra")
        if nodes is not None:
            # Reconstruct the calibrated spectra before calling the same
            # full-sky bin average as the all-integer calculation.
            spectra = multipole_table.restore(ell, spectra, cap)
            ell = full_ell
        return correlation_vector(api, cosmo, layout, ell, spectra)


def ccl_identity():
    identity = run.code_identity("ccl")
    run._ccl_expected("branch", identity, run.PR_1296)
    if (identity["dependencies"]["numpy"] != "1.26.4"
            or identity["dependencies"]["fast-pt"] != "4.0.0"):
        raise ValueError("Use the env_ccl_branch NumPy 1.26.4 and FAST-PT 4.0.0")
    source = Path(identity["pyccl_module"]).parent.parent
    revision = subprocess.run(
        ["git", "-C", str(source), "diff", "--quiet", "HEAD", "--",
         "pyccl", "src", "include", "CMakeLists.txt", "cmake"], check=False)
    if revision.returncode:
        raise ValueError("CCL source files do not match the pinned PR checkout")
    return identity


def timing_hardware(identity):
    if AFFINITY is None or len(AFFINITY) != THREADS:
        raise ValueError("Pin the timing process to eight distinct physical cores on Linux")
    topology = Path("/sys/devices/system/cpu")
    physical = {(topology / f"cpu{i}/topology/thread_siblings_list").read_text().strip()
                for i in AFFINITY}
    if len(physical) != THREADS:
        raise ValueError("The timing affinity includes multiple threads of a physical core")

    try:
        from threadpoolctl import threadpool_info
    except ImportError as exc:
        raise RuntimeError("The timing environment needs threadpoolctl to verify loaded BLAS threads") from exc

    library = ctypes.CDLL(identity["binary"])
    omp = library.omp_get_max_threads
    omp.restype = ctypes.c_int
    dynamic = library.omp_get_dynamic
    dynamic.restype = ctypes.c_int
    blas = [entry for entry in threadpool_info() if entry["user_api"] == "blas"]
    if omp() != THREADS or dynamic() or not blas or any(entry["num_threads"] != 1 for entry in blas):
        raise ValueError("Use eight fixed CCL OpenMP threads and one thread per BLAS library")
    models = sorted({line.split(":", 1)[1].strip()
                     for line in Path("/proc/cpuinfo").read_text().splitlines()
                     if line.startswith("model name")})
    return dict(threads=THREADS, blas_threads=1, logical_cpus=AFFINITY,
        machine=dict(cpu_models=models, architecture=platform.machine(),
                     os=platform.freedesktop_os_release()["PRETTY_NAME"], kernel=platform.release()),
        blas_libraries=[dict(name=entry["internal_api"], version=entry["version"]) for entry in blas])


def common_receipt(first, layout, references, identity):
    meta = first["meta"]
    return dict(schema_version=1, case=meta["project"], model=meta["model"], provider=meta["provider"],
        reference_source=meta["reference_source"], reference_identity=meta["identities"],
        projection="native CCL full-sky Legendre" if layout.real else "CCL Fourier band centers",
        ccl_commit=identity["git_commit"], binary_sha256=identity["binary_sha256"],
        ccl_module_sha256=identity["pyccl_module_sha256"],
        versions=dict(python=platform.python_version(), **identity["dependencies"]),
        implementation={**run.implementation_identity("project_timing.py", "ccl_side.py",
                                                       "settings.py", "compare.py", "run.py"),
                        "calculator": run.sha(run.HERE.parent / "cocoa_comparison/accuracy/ccl_model.py")},
        camb_calculation_timed=False, threshold=THRESHOLD, warmups=WARMUPS, timed=TIMED,
        full_rows=len(layout.mask), retained_rows=int(layout.mask.sum()),
        mask_sha256=meta["mask_sha256"], precision_sha256=meta["precision_sha256"],
        controls_sha256=run.fingerprint(meta["likelihood"]), references=references)


def candidate_options(candidate, data, layout):
    upper = data["meta"]["likelihood"]["lmax"] if layout.real else int(np.ceil(layout.grid[-1]))
    return candidate.ccl_settings(lmax=upper)


def run_series(items, references, factor, candidate, *, measure, save_dense=None,
               fourier_brackets=False):
    """Stop at the first failed point and retain its evidence."""
    rows = []
    for (data, layout), reference in zip(items, references):
        row = dict(reference)
        options = candidate_options(candidate, data, layout)
        if fourier_brackets:
            if layout.real:
                raise ValueError("Band centers apply only to Roman Fourier")
            options["fourier_brackets"] = True
        try:
            if measure:
                start = perf_counter()
            try:
                vector = evaluate(data, layout, options)
            finally:
                if measure:
                    row["seconds"] = perf_counter() - start
            if vector.shape != layout.mask.shape or not np.isfinite(vector).all() or np.any(
                    vector[~layout.mask]):
                raise ValueError("CCL prediction does not match the finite, zero-masked survey layout")
            residual = vector[layout.mask] - data["dv_retained"]
            whitened = factor @ residual
            delta = float(whitened @ whitened)
            if not np.isfinite(delta):
                raise ValueError("Nonfinite project precision quadratic")
            row.update(delta_chi2=delta, prediction_sha256=array_sha(vector))
            if save_dense is not None:
                # Downstream grid trials need the vector, not just its norm.
                # File output is confined to the untimed selection stage.
                with (save_dense / f"dense-{row['index']:02d}.npy").open("xb") as stream:
                    np.save(stream, vector, allow_pickle=False)
        except (ValueError, RuntimeError) as exc:
            reason = re.sub(r"(?<![\w.])/[^\s'\";,]+", "<path>", str(exc))
            row["failure"] = dict(kind=type(exc).__name__, reason=reason)
        if measure and (not np.isfinite(row["seconds"]) or row["seconds"] <= 0):
            row.pop("seconds")
            row["failure"] = dict(kind="InvalidClock", reason="The prediction clock must be finite and positive")
        rows.append(row)
        if not row_passed(row):
            break
    return rows


def row_passed(row):
    delta = row.get("delta_chi2")
    return ("failure" not in row and type(delta) in (int, float) and 0. <= delta < THRESHOLD)


def passed_series(rows):
    return (len(rows) == COUNT and [row["index"] for row in rows] == list(range(COUNT))
            and all(row_passed(row) for row in rows))


def selected_candidate(saved, common):
    """Check the untimed receipt against this exact bank and CCL build."""
    if (saved.get("stage") != "select" or saved.get("complete") is not True
            or saved.get("passed") is not True
            or any(saved.get(key) != value for key, value in common.items())):
        raise ValueError("Selection was not completed for these inputs, controls and CCL build")
    attempts = saved["attempts"]
    order = [candidate.name for candidate in settings.CANDIDATES]
    if not attempts or [item["setting"] for item in attempts] != order[:len(attempts)]:
        raise ValueError("Selection did not follow the fixed candidate order")
    for index, attempt in enumerate(attempts):
        rows = attempt["rows"]
        if (not rows or len(rows) > COUNT or any(
                any(row.get(key) != value for key, value in reference.items())
                for row, reference in zip(rows, common["references"])) or
                any(not row_passed(row) for row in rows[:-1])):
            raise ValueError("Selection results used different points or continued after a failure")
        passed = passed_series(rows)
        is_final = index == len(attempts) - 1
        if attempt["passed"] is not passed or passed != is_final or (not passed and row_passed(rows[-1])):
            raise ValueError("Selection must stop at the first passing candidate")
    choice = attempts[-1]["setting"]
    if saved["setting"] != choice:
        raise ValueError("Selected candidate disagrees with the recorded attempts")
    return settings.candidate(choice)


def verify_fourier(rows, dense):
    """Removing unused multipoles must reproduce the full masked vector."""
    if not (passed_series(rows) and passed_series(dense)):
        raise ValueError("Incomplete Fourier comparison")
    for row, ref in zip(rows, dense):
        if (row["point_sha256"] != ref["point_sha256"]
                or row["prediction_sha256"] != ref["prediction_sha256"]
                or not row["prediction_sha256"]):
            raise ValueError(f"Fourier result changed at point {row['index']}")
        row["dense_prediction_sha256"] = ref["prediction_sha256"]


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("select", "measure"))
    parser.add_argument("points", type=Path, nargs="+", metavar="POINT")
    parser.add_argument("--selection", type=Path, help="Verified untimed selection receipt for measurement")
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--fourier-brackets", action="store_true",
                        help="Time only the FKEM endpoints used by Roman Fourier shear and require exact replay")
    parser.add_argument("--save-dense", type=Path,
                        help="Save the untimed selection vectors for a later interpolation comparison")
    args = parser.parse_intermixed_args(argv)
    measure = args.stage == "measure"
    if measure != (args.selection is not None):
        parser.error("Provide --selection only for measure")
    if args.output.exists():
        parser.error("Choose a new output path")
    if args.save_dense is not None:
        if measure or args.save_dense.exists() or args.save_dense.resolve() == args.output.resolve():
            parser.error("--save-dense requires select and a new directory")
        args.save_dense.mkdir(parents=True)
    if run._worker_rank()[1] != 1:
        parser.error("Use a single independent process")
    items, references, factor = load_bank(args.points)
    first, layout = items[0]
    if args.fourier_brackets and (not measure or layout.real):
        parser.error("--fourier-brackets requires a Roman Fourier measurement")
    identity = ccl_identity()
    common = common_receipt(first, layout, references, identity)
    report = dict(common, stage=args.stage, complete=True)
    if not measure:
        attempts = []
        for candidate in settings.CANDIDATES:
            folder = args.save_dense / candidate.name if args.save_dense is not None else None
            if folder is not None:
                folder.mkdir()
            rows = run_series(items, references, factor, candidate, measure=False, save_dense=folder)
            passed = passed_series(rows)
            attempts.append(dict(setting=candidate.name, passed=passed, rows=rows))
            if passed:
                report["setting"] = candidate.name
                break
        report.update(attempts=attempts, passed=attempts[-1]["passed"])
    else:
        selected_bytes = args.selection.read_bytes()
        candidate = selected_candidate(json.loads(selected_bytes), common)
        report.update(timing_hardware(identity), setting=candidate.name,
                      ccl_settings=candidate_options(candidate, first, layout),
                      selection_sha256=hashlib.sha256(selected_bytes).hexdigest())
        rows = run_series(items, references, factor, candidate, measure=True,
                          fourier_brackets=args.fourier_brackets)
        report.update(rows=rows, passed=passed_series(rows), complete=len(rows) == COUNT)
        if args.fourier_brackets:
            from .multipole_table import fourier_fkem_modes

            cap = first["meta"]["likelihood"]["lmax_nonlimber"]
            centers = layout.grid[layout.grid < cap - 1]
            report["fourier_shear"] = dict(centers=centers.tolist(),
                integers=fourier_fkem_modes(centers).tolist(), cap=cap)
            report["implementation"].update(run.implementation_identity("multipole_table.py"))
            if report["passed"]:
                try:
                    verify_fourier(rows, json.loads(selected_bytes)["attempts"][-1]["rows"])
                except ValueError as exc:
                    report.update(passed=False, reason=str(exc))
        if report["passed"]:
            times = [row["seconds"] for row in rows[WARMUPS:]]
            report.update(mean_seconds=statistics.mean(times), median_seconds=statistics.median(times),
                          max_delta_chi2=max(row["delta_chi2"] for row in rows))
    run._atomic_json(args.output, report)
    return 0 if report["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
