"""Matched LSST Y1 TATT spectra and PR #1296 real-space data vectors.

Every evaluate() creates a new cosmology, tracers and EulerianPTCalculator.
The model timer includes FAST-PT construction, convolution and PT spectra.
Input loading, imports, saving and the optional likelihood quadratic are outside
that timer. CAMB is a shared external input, excluded on both sides.
"""
from __future__ import annotations

import argparse
import ctypes
import hashlib
import inspect
import json
import os
from pathlib import Path
import platform
import subprocess
import time
import warnings

import numpy as np
import pyccl as ccl
from pyccl import nl_pt
from scipy.integrate import trapezoid

HERE = Path(__file__).resolve().parent
PR_COMMIT = "647ad4a401f646dec13cebcf32dd0b4d2164eb6b"
EXTRA_SETTINGS = dict(linear_reference="native", limber_method="qag_quad",
                      limber_rule=4, dchi_integration=5., dlogk_integration=.025)


def provenance():
    source = Path(ccl.__file__).resolve().parents[1]
    commit = subprocess.check_output(
        ["git", "-C", str(source), "rev-parse", "HEAD"], text=True).strip()
    if commit != PR_COMMIT:
        raise RuntimeError(f"Expected CCL PR #1296 {PR_COMMIT}, got {commit}")
    if "theta_max" not in inspect.signature(ccl.correlation).parameters:
        raise RuntimeError("This CCL does not expose PR #1296 bin averaging")
    lib = ctypes.CDLL(str(Path(ccl.__file__).parent/"_ccllib.so"))
    lib.omp_get_max_threads.restype = ctypes.c_int
    return {"ccl_commit": commit, "pyccl": ccl.__file__,
            "openmp_max_threads": lib.omp_get_max_threads(),
            "python": platform.python_version(), "platform": platform.platform(),
            "threads": {k: os.environ.get(k) for k in
                        ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS")}}


def ell_grid(settings):
    return np.unique(np.r_[np.arange(2, 400),
        np.geomspace(400, settings["ell_max"], settings["ell_log_samples"]).astype(int)]).astype(float)


def calculator(data):
    p = data["meta"]["pars"]
    return ccl.CosmologyCalculator(
        Omega_c=p["omegam"] - p["omegab"] - p["omnuh2"]/(p["H0"]/100)**2,
        Omega_b=p["omegab"], h=p["H0"]/100, A_s=p["As"], n_s=p["ns"],
        m_nu=[p["mnu"], 0., 0.], Neff=3.046, w0=p["w"], wa=p["wa"],
        T_CMB=2.7255,
        background={"a": data["a_bg"], "chi": data["chi_bg"],
                    "h_over_h0": data["h_over_h0"]},
        growth={"a": data["a_growth"], "growth_factor": data["growth"],
                "growth_rate": data["growth_rate"]},
        pk_linear={"a": data["a_pk"], "k": data["k_pk"],
                   "delta_matter:delta_matter": data["pk_linear"]},
        pk_nonlin={"a": data["a_pk"], "k": data["k_pk"],
                   "delta_matter:delta_matter": data["pk_nonlin"]})


def evaluate(data, settings, space="both", ell=None, progress=False):
    """Compute all 15 shear, 25 ggl and 5 gg spectra on a common ell grid.

    No failed retained pair is dropped. Fully masked real-space pairs need no
    transform, but all Fourier spectra (including those pairs) are computed.
    Non-Limber ggl includes linear IA in FKEM, with TATT loop extras in Limber,
    matching CoCoA's linear/nonlinear split. RSD is in gg, not ggl.
    """
    settings = {**EXTRA_SETTINGS, **settings}
    warnings.filterwarnings("error", message=".*Defaulting to Limber.*", category=ccl.CCLWarning)
    ccl.gsl_params.INTEGRATION_EPSREL = settings["integration_epsrel"]
    ccl.gsl_params.INTEGRATION_LIMBER_EPSREL = settings["limber_epsrel"]
    ccl.gsl_params.INTEGRATION_LIMBER_GAUSS_KRONROD_POINTS = settings["limber_rule"]
    ccl.spline_params.DCHI_INTEGRATION = settings["dchi_integration"]
    ccl.spline_params.DLOGK_INTEGRATION = settings["dlogk_integration"]
    ccl.spline_params.ELL_MAX_CORR = float(settings["ell_max"])
    ccl.spline_params.N_ELL_CORR = settings["correlation_samples"]
    ell = ell_grid(settings) if ell is None else np.asarray(ell, dtype=float)
    if ell.ndim != 1 or len(ell) == 0 or not np.all(np.diff(ell) > 0):
        raise ValueError("ell must be a nonempty strictly increasing vector")
    p = data["meta"]["point"]
    source_pairs = [(i, j) for i in range(5) for j in range(i, 5)]
    lens_pairs = [tuple(pair) for pair in data.get("gs_pairs", [(i, j) for i in range(5) for j in range(5)])]
    t0 = time.perf_counter()
    cosmo = calculator(data)
    cosmology_s = time.perf_counter() - t0
    t = time.perf_counter()
    z = data["nz_z"]
    nz_s, nz_l = data["nz_source"], data["nz_lens"]
    ratio = 0.01389/(5e-14*ccl.physical_constants.RHO_CRITICAL)
    a1 = ratio*p["LSST_A1_1"]*((1+z)/1.62)**p["LSST_A1_2"]
    kernel = {"n_samples": settings["kernel_samples"]}
    src = [ccl.WeakLensingTracer(cosmo, dndz=(z, n), ia_bias=(z, a1),
                                use_A_ia=True, **kernel) for n in nz_s]
    wl = [ccl.WeakLensingTracer(cosmo, dndz=(z, n), **kernel) for n in nz_s]
    ia = [ccl.WeakLensingTracer(cosmo, dndz=(z, n), has_shear=False,
          ia_bias=(z, np.ones_like(z)), use_A_ia=False, **kernel) for n in nz_s]
    lenses = [ccl.NumberCountsTracer(cosmo, dndz=(z, n), has_rsd=True,
              bias=(z, np.full_like(z, p[f"LSST_B1_{i+1}"])),
              mag_bias=(z,np.full_like(z,(p[f"LSST_BMAG_{i+1}"]+2)/5)) if p.get(f"LSST_BMAG_{i+1}",0) else None, **kernel)
              for i, n in enumerate(nz_l)]
    lenses_gs = [ccl.NumberCountsTracer(cosmo, dndz=(z, n), has_rsd=False,
                 bias=(z, np.full_like(z, p[f"LSST_B1_{i+1}"])),
                 mag_bias=(z,np.full_like(z,(p[f"LSST_BMAG_{i+1}"]+2)/5)) if p.get(f"LSST_BMAG_{i+1}",0) else None, **kernel)
                 for i, n in enumerate(nz_l)]
    tracers_s = time.perf_counter() - t

    # This whole block is INSIDE the model timer, on every evaluation.
    t = time.perf_counter()
    zt = np.linspace(0, max(6., float(z[-1])), settings["pt_z_samples"])
    a1t = ratio*p["LSST_A1_1"]*((1+zt)/1.62)**p["LSST_A1_2"]
    a2t = ratio*p["LSST_A2_1"]*((1+zt)/1.62)**p["LSST_A2_2"]
    c1, cd, c2 = nl_pt.translate_IA_norm(cosmo, z=zt, a1=a1t,
                    a1delta=p["LSST_BTA_1"]*a1t, a2=a2t, Om_m2_for_c2=False)
    tia = nl_pt.PTIntrinsicAlignmentTracer(c1=(zt, c1), cdelta=(zt, cd), c2=(zt, c2))
    tm = nl_pt.PTMatterTracer()
    ptc = nl_pt.EulerianPTCalculator(with_NC=False, with_IA=True,
        with_matter_1loop=False, cosmo=cosmo, log10k_min=-5, log10k_max=2.3,
        nk_per_decade=settings["pt_nk_per_decade"], a_arr=1/(1+zt[::-1]),
        low_extrap=-6, high_extrap=3, pad_factor=1.,
        P_window=np.array([.2, .2]), C_window=.65, b1_pk_kind="nonlinear")
    pk_mi = ptc.get_biased_pk2d(tm, tracer2=tia)
    pk_ii = ptc.get_biased_pk2d(tia, tracer2=tia)
    pk_bb = ptc.get_biased_pk2d(tia, tracer2=tia, return_ia_bb=True)
    at, lk, pcd = ptc.get_pk2d_template("m:cdelta").get_spline_arrays()
    _, _, pc2 = ptc.get_pk2d_template("m:c2").get_spline_arrays()
    pk_extra = ccl.Pk2D(a_arr=at, lk_arr=lk, is_logp=False,
        pk_arr=np.interp(1/at-1, zt, cd)[:, None]*pcd +
               np.interp(1/at-1, zt, c2)[:, None]*pc2)
    fastpt_and_spectra_s = time.perf_counter() - t
    if progress:
        print("Cosmology, tracers and FAST-PT ready", flush=True)

    t = time.perf_counter()
    # CoCoA anchors each separable linear reference at the lens-bin mean.
    # Supplying that reference through CCL's public API changes BOTH its
    # exact term and its Limber subtraction consistently. The nonlinear
    # table and the z=0 FAST-PT input above remain the shared CAMB spectra.
    pivot_z = np.asarray(data.get("lens_zmean", [trapezoid(n*z, z)/trapezoid(n, z) for n in nz_l]))
    if settings["linear_reference"] in ("lens_pivot", "z0_separable"):
        k = data["k_pk"]
        # The native growth table ends just below the last CAMB redshift.
        # Drop unsupported early-time nodes (far beyond the tracer support).
        ap = data["a_pk"][data["a_pk"] >= data["a_growth"][0]]
        d = ccl.growth_factor(cosmo, ap)
        plin = cosmo.get_linear_power()
        linear_references = []
        anchors = pivot_z if settings["linear_reference"] == "lens_pivot" else np.zeros(5)
        for zm in anchors:
            am = 1/(1+zm)
            p0 = plin(k, am, cosmo)/ccl.growth_factor(cosmo, am)**2
            linear_references.append(ccl.Pk2D(a_arr=ap, lk_arr=np.log(k),
                pk_arr=np.log(d[:, None]**2*p0[None, :]), is_logp=True))
    elif settings["linear_reference"] == "native":
        linear_references = ["delta_matter:delta_matter"]*5
    else:
        raise ValueError("Unknown linear_reference setting")
    def lim(t1, t2, pk="delta_matter:delta_matter"):
        return ccl.angular_cl(cosmo, t1, t2, ell, p_of_k_a=pk, l_limber=-1,
                              limber_integration_method=settings["limber_method"])

    # CoCoA's Fourier entry applies corrections for ell < cap-1.
    switch = int(data["meta"]["likelihood"]["lmax_nonlimber"]) - 2
    def nonlim(t1, t2, lens_bin):
        # FKEM requires the nonlinear and linear inputs to have the same
        # Python type; a mixed str/Pk2D pair silently falls back to Limber.
        nonlinear = (cosmo.get_nonlin_power() if settings["linear_reference"] != "native"
                     else "delta_matter:delta_matter")
        return ccl.angular_cl(cosmo, t1, t2, ell, l_limber=switch,
            p_of_k_a=nonlinear,
            non_limber_integration_method="FKEM", fkem_Nchi=settings["fkem_Nchi"],
            fkem_chi_min=settings["fkem_chi_min"],
            p_of_k_a_lin=linear_references[lens_bin],
            limber_integration_method=settings["limber_method"])

    ee, bb = [], []
    for i, j in source_pairs:
        ee.append(lim(wl[i], wl[j]) + lim(wl[i], ia[j], pk_mi) +
                  lim(ia[i], wl[j], pk_mi) + lim(ia[i], ia[j], pk_ii))
        bb.append(lim(ia[i], ia[j], pk_bb))
    if progress:
        print("Shear EE and BB spectra ready", flush=True)
    gs = [nonlim(lenses_gs[i], src[j], i) + lim(lenses_gs[i], ia[j], pk_extra)
          for i, j in lens_pairs]
    gg = [nonlim(l, l, i) for i, l in enumerate(lenses)]
    if progress:
        print("Non-Limber gg and ggl spectra ready", flush=True)
    spectra = {"ee": np.array(ee), "bb": np.array(bb),
               "gs": np.array(gs), "gg": np.array(gg)}
    for key, value in spectra.items():
        if not np.isfinite(value).all():
            raise ValueError(f"Nonfinite {key}; refusing an incomplete model")
    angular_s = time.perf_counter() - t
    fourier_total_s = time.perf_counter() - t0
    result = {"ell": ell, **spectra}
    transform_s = 0.
    if space in ("real", "both"):
        t = time.perf_counter()
        result["dv"] = transform(cosmo, data, ell, spectra)
        transform_s = time.perf_counter() - t
    result["timing"] = dict(cosmology_s=cosmology_s, tracers_s=tracers_s,
        fastpt_and_spectra_s=fastpt_and_spectra_s, angular_s=angular_s,
        fourier_total_s=fourier_total_s, transform_s=transform_s,
        model_total_s=time.perf_counter()-t0)
    result["settings"] = dict(settings, l_limber=switch, nonlimber_gg=True,
        nonlimber_gs=True, rsd_gg=True, rsd_gs=False, ia_model="TATT",
        pt_log10k_min=-5, pt_log10k_max=2.3, pt_low_extrap=-6,
        pt_high_extrap=3, pt_pad_factor=1., pt_P_window=[.2, .2], pt_C_window=.65)
    result["settings"]["lens_pivot_z"] = pivot_z.tolist()
    result["settings"]["linear_reference_anchor_z"] = (pivot_z.tolist()
        if settings["linear_reference"] == "lens_pivot" else [0.]*5)
    result["settings"]["lens_pivot_source"] = ("native zmean" if "lens_zmean" in data
                                               else "mean of saved sampled native n(z)")
    return result


def transform(cosmo, data, ell, spectra):
    edges = data["theta_edges_deg"]
    ntheta = len(edges)-1
    mask = data["mask"].reshape(-1, ntheta)
    rows = [("GG+", c) for c in spectra["ee"]+spectra["bb"]]
    rows += [("GG-", c) for c in spectra["ee"]-spectra["bb"]]
    rows += [("NG", c) for c in spectra["gs"]]
    rows += [("NN", c) for c in spectra["gg"]]
    if len(rows) != len(mask):
        raise ValueError("Spectrum order does not match the LSST Y1 mask")
    dv = np.zeros(mask.shape)
    for i, (kind, cl) in enumerate(rows):
        if not mask[i].any():
            continue
        values = ccl.correlation(cosmo, ell=ell, C_ell=cl,
            theta=edges[:-1], theta_max=edges[1:], type=kind, method="legendre")
        if not np.isfinite(values[mask[i].astype(bool)]).all():
            raise ValueError(f"Nonfinite retained correlation in row {i} ({kind})")
        dv[i] = values
    return dv.ravel()


def load_data(path):
    with np.load(path, allow_pickle=False) as archive:
        data = dict(archive)
    data["meta"] = json.loads(str(data["meta"]))
    return data


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", nargs="+", type=Path)
    parser.add_argument("--profile", choices=["baseline", "candidate", "refined"], default="candidate")
    parser.add_argument("--space", choices=["fourier", "real", "both"], default="both")
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--settings", type=Path, help="JSON overrides for one-knob convergence scans")
    parser.add_argument("--ell-file", type=Path, help="Text multipoles for Fourier-only point spectra")
    parser.add_argument("--timing-rounds", type=int, default=0)
    parser.add_argument("--allow-busy-timing", action="store_true")
    parser.add_argument("--quiet-machine-confirmed", action="store_true",
                        help="Machine reserved for this serial timing matrix; load may include earlier rows")
    args = parser.parse_args()
    settings = {**EXTRA_SETTINGS, **json.loads((HERE/"profiles.json").read_text())[args.profile]}
    if args.settings:
        changes = json.loads(args.settings.read_text())
        if changes.keys()-settings.keys():
            parser.error("Unknown profile settings: " + str(changes.keys()-settings.keys()))
        settings.update(changes)
    prov = provenance()
    ell = None
    if args.ell_file:
        if args.space != "fourier":
            parser.error("--ell-file is for Fourier-only evaluation; real space needs the full transform grid")
        ell = np.loadtxt(args.ell_file)
    data = [load_data(p) for p in args.inputs]  # disk I/O excluded
    args.output.parent.mkdir(parents=True, exist_ok=True)
    if args.timing_rounds:
        if args.timing_rounds < 1:
            parser.error("--timing-rounds must be positive")
        points = [json.dumps(d["meta"]["pars"], sort_keys=True) for d in data]
        if len(set(points)) < 2:
            parser.error("Timing requires at least two different cosmologies; no repeated cached point")
        if not (args.allow_busy_timing or args.quiet_machine_confirmed) and os.getloadavg()[0] > 1.5:
            parser.error("Machine is busy; defer timing or explicitly label it with --allow-busy-timing")
        for d in data[:2]:
            evaluate(d, settings, args.space, ell=ell)
        records, vectors = [], {}
        for r in range(args.timing_rounds):
            for i, (path, d) in enumerate(zip(args.inputs, data)):
                result = evaluate(d, settings, args.space, ell=ell)
                records.append({"round": r, "input": str(path), **result["timing"]})
                for key in ("ee", "bb", "gs", "gg", "dv"):
                    if key in result:
                        vectors[f"round{r}_point{i}_{key}"] = result[key]
                # Preserve completed samples if a reserved timing window ends.
                # Checkpoint I/O is outside every model/component timer.
                partial = args.output.with_suffix(".partial.json")
                partial_vectors = args.output.with_suffix(".partial.vectors.npz")
                np.savez_compressed(partial_vectors, ell=result["ell"], **vectors)
                partial.write_text(json.dumps(dict(complete=False, provenance=prov,
                    settings=result["settings"], evaluations=records,
                    expected_evaluations=args.timing_rounds*len(data),
                    vectors=str(partial_vectors)), indent=2)+"\n")
        after_prov = provenance()
        if after_prov["openmp_max_threads"] != prov["openmp_max_threads"]:
            raise RuntimeError("OpenMP thread count changed during the timing run")
        report = {"provenance": prov, "profile": args.profile, "settings": result["settings"],
                  "space": args.space, "includes_fastpt": True, "camb_included": False,
                  "warmups": 2, "busy_machine_override": args.allow_busy_timing,
                  "quiet_machine_confirmed": args.quiet_machine_confirmed,
                  "load_average": os.getloadavg(), "evaluations": records}
        report["ell_file"] = str(args.ell_file) if args.ell_file else None
        report["inputs"] = [{"path": str(p.resolve()), "sha256": hashlib.sha256(p.read_bytes()).hexdigest(),
                              "meta": d["meta"]} for p, d in zip(args.inputs, data)]
        times = [r["model_total_s"] for r in records]
        report.update(mean_s=float(np.mean(times)), median_s=float(np.median(times)),
                      min_s=float(np.min(times)), max_s=float(np.max(times)))
        vector_file = args.output.with_suffix(".vectors.npz")
        np.savez_compressed(vector_file, ell=result["ell"], **vectors)
        report["vectors"] = str(vector_file)
        args.output.write_text(json.dumps(report, indent=2)+"\n")
        args.output.with_suffix(".partial.json").unlink(missing_ok=True)
        args.output.with_suffix(".partial.vectors.npz").unlink(missing_ok=True)
        print(json.dumps({"output": str(args.output), "mean_s": report["mean_s"]}))
    else:
        if len(data) != 1:
            parser.error("Accuracy evaluation takes exactly one input")
        result = evaluate(data[0], settings, args.space, ell=ell, progress=True)
        meta = {"provenance": prov, "input": str(args.inputs[0].resolve()),
                "input_sha256": hashlib.sha256(args.inputs[0].read_bytes()).hexdigest(),
                "input_meta": data[0]["meta"], "profile": args.profile,
                "space": args.space, "settings": result.pop("settings"),
                "ell_file": str(args.ell_file) if args.ell_file else None,
                "diagnostic_wall_time_not_benchmark": result.pop("timing")}
        np.savez_compressed(args.output, **result, meta=json.dumps(meta))
        print(json.dumps({"output": str(args.output), "profile": args.profile,
                         "timing": meta["diagnostic_wall_time_not_benchmark"]}), flush=True)


if __name__ == "__main__":
    main()
