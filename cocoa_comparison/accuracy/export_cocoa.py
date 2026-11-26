"""Export this checkout's LSST Y1 TATT model and the actual input tables.

Run with code_comparison/cocoa/Cocoa active. The frozen test configuration
supplies every numerical/physics option; optional high accuracy uses its
HIGH_ACCURACY_* dictionaries. Nuisance shifts and shear calibration are zero
in this controlled comparison, so CCL can use the same unshifted tracers.
The frozen inputs/references themselves are never modified.
"""
from __future__ import annotations

import argparse
import ctypes
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import time

import numpy as np

HERE = Path(__file__).resolve().parent
COCOA = HERE.parents[2]/"cocoa"/"Cocoa"


def native_batch(lib, name, ell, count):
    """Call the production batch C API; pointers remain owned by NumPy.

    C_gs_tomo_ells has no Python binding in the pinned project. This calls the
    same exported C routine its Fourier likelihood calls, with no new formula.
    """
    ell = np.ascontiguousarray(ell, dtype=np.float64)
    result = np.zeros((count, len(ell)), dtype=np.float64)
    ptr = ctypes.POINTER(ctypes.c_double)
    rows = (ptr*count)(*[row.ctypes.data_as(ptr) for row in result])
    func = getattr(lib, name)
    func.argtypes = [ptr, ctypes.c_int, ctypes.c_int, ctypes.POINTER(ptr)]
    func.restype = None
    func(ell.ctypes.data_as(ptr), len(ell), count, rows)
    return result


def revision(path):
    return subprocess.check_output(["git", "-C", str(path), "rev-parse", "HEAD"], text=True).strip()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--accuracy", choices=["frozen", "high"], default="frozen")
    parser.add_argument("--pt", choices=["cfastpt", "fastpt", "fastpt-high"], default="cfastpt")
    parser.add_argument("--point", choices=["fid", "omm_lo", "omm_hi", "ns_lo", "ns_hi", "tatt_stress"], default="fid")
    parser.add_argument("--ell-profile", choices=["baseline", "candidate", "refined"], default="candidate")
    parser.add_argument("--nz-samples", type=int, default=12001)
    args = parser.parse_args()
    output = args.output.resolve()
    if Path(os.environ.get("ROOTDIR", "")).resolve() != COCOA.resolve():
        parser.error(f"Activate exactly {COCOA}; another CoCoA tree is not permitted")
    os.chdir(COCOA)
    sys.path.insert(0, str(COCOA/"projects/lsst_y1/tests"))
    import cocoa_test_utils as u
    import cosmolike_lsst_y1_interface as ci
    if not Path(ci.__file__).resolve().is_relative_to(COCOA.resolve()):
        raise RuntimeError("Compiled interface is from another checkout: " + ci.__file__)
    u.verify_frozen()
    info = u.load_frozen_info("example2", tatt=True,
        high_accuracy=args.accuracy == "high", fastpt=args.pt != "cfastpt",
        fastpt_extra_args=u.FASTPT_HIGH_SETTINGS if args.pt == "fastpt-high" else u.FASTPT_LOW_SETTINGS)
    info["timing"] = True
    name = "lsst_y1.combo_3x2pt"
    settings = info["likelihood"][name]
    # Explicit model contract: full non-Limber gg + ggl, no early exit.
    settings.update(adopt_limber_gg=0, adopt_limber_gs=0,
                    nonlimber_tolerance_gg=0., nonlimber_tolerance_gs=0.)
    captured = {}
    original = ci.set_cosmology
    def capture(**kwargs):
        captured.update({k: np.array(v, copy=True) for k, v in kwargs.items()})
        return original(**kwargs)
    ci.set_cosmology = capture
    print(f"Building {args.accuracy} {args.pt} {args.point} from {COCOA}", flush=True)
    model = u.make_model(info)
    model.add_requirements({"Hubble": {"z": model.likelihood[name].z_interp_1D}})
    point = u.build_point(model, "example2", tatt=True)
    for key in point:
        if re.search(r"_DZ_|_M[0-9]+$|_PM[0-9]+$|_BMAG_", key):
            point[key] = 0.
    point.update({"fid": {}, "omm_lo": {"omegam": .25}, "omm_hi": {"omegam": .35},
                  "ns_lo": {"ns": .92}, "ns_hi": {"ns": 1.01},
                  "tatt_stress": {"LSST_A1_1": .7, "LSST_A1_2": -1.7,
                                  "LSST_A2_1": -1.36, "LSST_A2_2": -2.5,
                                  "LSST_BTA_1": 1.}}[args.point])
    t0 = time.perf_counter()
    post = model.logposterior(point, cached=False)
    if not np.isfinite(post.loglikes).all():
        raise RuntimeError("CoCoA did not produce a finite likelihood")
    print(f"Real-space model complete in {time.perf_counter()-t0:.2f}s (diagnostic only)", flush=True)
    lik = model.likelihood[name]
    dv = np.asarray(ci.compute_data_vector_masked()).ravel()
    mask = np.asarray(ci.get_mask()).ravel().astype(bool)
    icov = np.asarray(ci.get_inv_cov_masked())
    profile = json.loads((HERE/"profiles.json").read_text())[args.ell_profile]
    ell = np.unique(np.r_[np.arange(2, 400),
        np.geomspace(400, profile["ell_max"], profile["ell_log_samples"]).astype(int)]).astype(float)
    lib = ctypes.CDLL(ci.__file__)
    lib.zmean.argtypes = [ctypes.c_int]
    lib.zmean.restype = ctypes.c_double
    lens_zmean = np.array([lib.zmean(i) for i in range(5)])
    pairs_gs = np.asarray(ci.get_gs_redshift_bins()).astype(int)
    expected_gs = np.array([(l, s) for l in range(5) for s in range(5)])
    if not np.array_equal(pairs_gs, expected_gs):
        raise ValueError(f"Unexpected ggl pair layout {pairs_gs}")
    ee_cube, bb_cube = ci.C_ss_tomo_limber(l=ell)
    pairs_ss = [(i, j) for i in range(5) for j in range(i, 5)]
    ee = np.array([ee_cube[:, i, j] for i, j in pairs_ss])
    bb = np.array([bb_cube[:, i, j] for i, j in pairs_ss])
    gs = native_batch(lib, "C_gs_tomo_ells", ell, 25)
    gg_cube = ci.C_gg_tomo(l=ell)
    gg = np.array([gg_cube[:, i, i] for i in range(5)])
    # Also export Limber controls to isolate the gg and ggl FKEM corrections.
    gs_limber = native_batch(lib, "C_gs_tomo_limber_nointerp_ells", ell, 25)
    gg_limber = native_batch(lib, "C_gg_tomo_limber_nointerp_ells", ell, 5)
    print("Fourier spectra complete, including non-Limber gg and ggl", flush=True)
    nz_z = np.linspace(0., float(settings["nonlimber_zmax"]), args.nz_samples)
    nz = {}
    for kind in ("source", "lens"):
        f = getattr(lib, "nz_"+kind+"_photoz")
        f.argtypes = [ctypes.c_double, ctypes.c_int]
        f.restype = ctypes.c_double
        nz["nz_"+kind] = np.array([[f(z, i) for z in nz_z] for i in range(5)])
    h = float(captured["H0"])/100
    z_pk = captured["z_2D"].ravel()
    k_pk = 10**captured["log10k_2D"].ravel()*h
    a_pk = 1/(1+z_pk[::-1])
    pk = {key: np.exp(captured[original_key].reshape(len(z_pk), len(k_pk), order="F")[::-1])/h**3
          for key, original_key in (("pk_linear", "lnP_linear"), ("pk_nonlin", "lnP_nonlinear"))}
    z_bg = captured["z_1D"].ravel()
    a_bg = 1/(1+z_bg[::-1])
    chi_bg = captured["chi"].ravel()[::-1]/h
    h_over_h0 = np.asarray(model.provider.get_Hubble(z_bg))[::-1]/(100*h)
    zg = captured["z_G"].ravel()
    g = captured["G"].ravel()
    growth = g/(1+zg)/g[0]
    a_growth = 1/(1+zg[::-1])
    growth = growth[::-1]
    growth_rate = np.gradient(np.log(growth), np.log(a_growth), edge_order=2)
    pars = {k: float(model.provider.get_param(k)) for k in
            ("H0", "omegam", "omegab", "ns", "As", "mnu", "w", "wa", "omnuh2")}
    numerical_files = [COCOA/"projects/lsst_y1/interface/cosmolike_lsst_y1_interface.so",
                       COCOA/"projects/lsst_y1/tests/cocoa_test_utils.py",
                       COCOA/"projects/lsst_y1/tests/manifest_sha256.json"]
    meta = dict(project="lsst_y1", accuracy=args.accuracy, pt=args.pt, model=args.point,
        point=point, pars=pars, likelihood=settings, cocoa_root=str(COCOA.resolve()),
        interface=ci.__file__, commits={"cocoa": revision(COCOA),
            "lsst_y1": revision(COCOA/"projects/lsst_y1"),
            "cosmolike_core": revision(COCOA/"external_modules/code/cosmolike_core")},
        sha256={str(p.relative_to(COCOA)): hashlib.sha256(p.read_bytes()).hexdigest() for p in numerical_files},
        ell_profile=args.ell_profile, nz_samples=args.nz_samples,
        nuisance_convention="zero photo-z shifts, shear calibration, magnification and point masses",
        input_tables="captured from actual ci.set_cosmology call; converted to Mpc units",
        timings_are_diagnostics=True, threads=os.environ.get("OMP_NUM_THREADS"))
    payload = dict(dv=dv, mask=mask, icov=icov, ell=ell, ee=ee, bb=bb, gs=gs, gg=gg,
        gs_limber=gs_limber, gg_limber=gg_limber, nz_z=nz_z, lens_zmean=lens_zmean, **nz,
        a_pk=a_pk, k_pk=k_pk, **pk, a_bg=a_bg, chi_bg=chi_bg, h_over_h0=h_over_h0,
        a_growth=a_growth, growth=growth, growth_rate=growth_rate,
        theta_edges_deg=np.geomspace(lik.theta_min_arcmin, lik.theta_max_arcmin, int(lik.ntheta)+1)/60.)
    for key, value in payload.items():
        if not np.isfinite(value).all():
            raise ValueError("Nonfinite export field: " + key)
    output.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(output, **payload, meta=json.dumps(meta))
    print(f"Saved {output}; {int(mask.sum())} retained real-space entries", flush=True)


if __name__ == "__main__":
    main()
