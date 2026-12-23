"""Export the October LSST Y1 parameter points with the adjacent CoCoA.

Each invocation captures one native CAMB/likelihood evaluation, then exports
both the production hybrid projection and its all-Limber control.
"""
from __future__ import annotations

import argparse
import ctypes
import hashlib
import json
import os
from pathlib import Path
import re
import sys

import numpy as np

ACCURACY = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ACCURACY))
from export_cocoa import COCOA, native_batch, revision

TATT_POINT = dict(LSST_A1_1=.7, LSST_A1_2=-1.7,
                  LSST_A2_1=-1.36, LSST_A2_2=-2.5, LSST_BTA_1=1.)
NEUTRAL_NUISANCE = re.compile(r"^LSST_(DZ_|M\d+$|PM\d+$|B(?:MAG|2|3NL|K)_|BARYON_Q)")


def export_spectra(ci, lib, ell):
    gs_pairs = np.asarray(ci.get_gs_redshift_bins(), dtype=int)
    expected_gs = np.array([(lens, source) for lens in range(5) for source in range(5)])
    if not np.array_equal(gs_pairs, expected_gs):
        raise ValueError(f"Unexpected ggl pairs {gs_pairs}")
    ee_cube, bb_cube = ci.C_ss_tomo_limber(l=ell)
    ss_pairs = np.array([(i, j) for i in range(5) for j in range(i, 5)])
    gg_cube = ci.C_gg_tomo(l=ell)
    return dict(ell=ell, gs_pairs=gs_pairs, ss_pairs=ss_pairs,
                ee=np.array([ee_cube[:, i, j] for i, j in ss_pairs]),
                bb=np.array([bb_cube[:, i, j] for i, j in ss_pairs]),
                gs=native_batch(lib, "C_gs_tomo_ells", ell, len(gs_pairs)),
                gg=np.array([gg_cube[:, i, i] for i in range(5)]),
                gs_limber=native_batch(lib, "C_gs_tomo_limber_nointerp_ells", ell, len(gs_pairs)),
                gg_limber=native_batch(lib, "C_gg_tomo_limber_nointerp_ells", ell, 5))


def export_tables(captured, provider):
    h = float(captured["H0"])/100
    z_pk = captured["z_2D"].ravel()
    k_pk = 10**captured["log10k_2D"].ravel()*h
    a_pk = 1/(1+z_pk[::-1])
    pk = {key: np.exp(captured[original].reshape(len(z_pk), len(k_pk), order="F")[::-1])/h**3
          for key, original in (("pk_linear", "lnP_linear"), ("pk_nonlin", "lnP_nonlinear"))}
    z_bg = captured["z_1D"].ravel()
    a_bg = 1/(1+z_bg[::-1])
    chi_bg = captured["chi"].ravel()[::-1]/h
    h_over_h0 = np.asarray(provider.get_Hubble(z_bg))[::-1]/(100*h)
    z_growth = captured["z_G"].ravel()
    g = captured["G"].ravel()
    a_growth = 1/(1+z_growth[::-1])
    growth = (g/(1+z_growth)/g[0])[::-1]
    growth_rate = np.gradient(np.log(growth), np.log(a_growth), edge_order=2)
    return dict(a_pk=a_pk, k_pk=k_pk, **pk, a_bg=a_bg, chi_bg=chi_bg,
                h_over_h0=h_over_h0, a_growth=a_growth, growth=growth, growth_rate=growth_rate)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--w", required=True, type=float, choices=[-.9, -1.])
    parser.add_argument("--ia", required=True, choices=["nla", "tatt"])
    parser.add_argument("--accuracy", choices=["frozen", "high"], default="frozen")
    parser.add_argument("--real-only", action="store_true", help="Skip Fourier and sampled n(z) for a CoCoA-only convergence reference")
    args = parser.parse_args()
    output = args.output.resolve()
    script = Path(__file__).resolve()
    if Path(os.environ.get("ROOTDIR", "")).resolve() != COCOA.resolve():
        parser.error(f"Activate exactly {COCOA}")
    os.chdir(COCOA)
    tests = COCOA/"projects"/"lsst_y1"/"tests"
    sys.path.insert(0, str(tests))
    import cocoa_test_utils as u
    import cosmolike_lsst_y1_interface as ci

    interface = Path(ci.__file__).resolve()
    if not interface.is_relative_to(COCOA.resolve()):
        raise RuntimeError(f"Compiled LSST Y1 interface is from another checkout: {interface}")
    u.verify_frozen()
    tatt = args.ia == "tatt"
    info = u.load_frozen_info("example2", tatt=tatt, high_accuracy=args.accuracy == "high")
    name = "lsst_y1.combo_3x2pt"
    settings = info["likelihood"][name]
    settings.update(adopt_limber_gg=0, adopt_limber_gs=0,
                    nonlimber_tolerance_gg=0., nonlimber_tolerance_gs=0., stop_at_error=True)
    info["theory"]["camb"]["stop_at_error"] = True
    captured = {}
    set_cosmology = ci.set_cosmology

    def capture(**kwargs):
        captured.update({key: np.array(value, copy=True) for key, value in kwargs.items()})
        return set_cosmology(**kwargs)

    ci.set_cosmology = capture
    print(f"Building {args.accuracy} {args.ia.upper()} w={args.w:g}", flush=True)
    model = u.make_model(info)
    camb = model.theory["camb"].camb
    camb_path = Path(camb.__file__).resolve()
    camb_tree = COCOA/"external_modules"/"code"/"CAMB"
    if not camb_path.is_relative_to(camb_tree.resolve()):
        raise RuntimeError(f"CAMB is from another checkout: {camb_path}")
    lik = model.likelihood[name]
    model.add_requirements({"Hubble": {"z": lik.z_interp_1D}})
    point = u.build_point(model, "example2", tatt=tatt)
    point.update({key: 0. for key in point if NEUTRAL_NUISANCE.match(key)})
    point.update(w=args.w, w0pwa=args.w)
    if tatt:
        point.update(TATT_POINT)
    loglikes = model.loglikes(point, cached=False, return_derived=False)
    if len(loglikes) != 1 or not np.isfinite(loglikes[0]) or not captured:
        raise RuntimeError(f"CoCoA did not produce a finite likelihood: {loglikes}")
    inputs = dict(model.parameterization.to_input(model.parameterization.check_sampled(point)))
    if any(value != 0. for key, value in inputs.items() if NEUTRAL_NUISANCE.match(key)):
        raise ValueError("The input contains a nonzero nuisance parameter outside the comparison model")
    dv = np.asarray(ci.compute_data_vector_masked()).ravel()
    mask = np.asarray(ci.get_mask()).ravel().astype(bool)
    icov = np.asarray(ci.get_inv_cov_masked())
    mask_file = tests/"frozen"/"data"/"lsst_y1_M1_GGLOLAP0.05.mask"
    frozen_mask = np.loadtxt(mask_file, usecols=1).astype(bool)
    if mask.size != 1560 or mask.sum() != 959 or not np.array_equal(mask, frozen_mask):
        raise ValueError("CoCoA did not use the fixed 959-entry LSST Y1 M1 mask")
    theta_edges_deg = np.geomspace(lik.theta_min_arcmin, lik.theta_max_arcmin, int(lik.ntheta)+1)/60.
    pars = {key: float(model.provider.get_param(key)) for key in
            ("H0", "omegam", "omegab", "ns", "As", "mnu", "w", "wa", "omnuh2")}
    expected_pars = {key: point[key] for key in ("H0", "omegam", "omegab", "ns", "mnu", "w")}
    expected_pars.update(As=point["As_1e9"]*1e-9, wa=point["w0pwa"]-point["w"])
    growth_k = float(getattr(lik, "growth_k", .05))
    if any(pars[key] != value for key, value in expected_pars.items()) or growth_k != .05:
        raise ValueError(f"Unexpected active cosmology or growth scale: {pars}, expected {expected_pars}, k={growth_k}")
    payload = dict(dv=dv, mask=mask, icov=icov, theta_edges_deg=theta_edges_deg)
    payload.update(export_tables(captured, model.provider))
    print("Native hybrid real-space vector and shared inputs ready", flush=True)
    if not args.real_only:
        profile = json.loads((ACCURACY/"profiles.json").read_text())["baseline"]
        ell = np.unique(np.r_[np.arange(2, 400),
            np.geomspace(400, profile["ell_max"], profile["ell_log_samples"]).astype(int)]).astype(float)
        lib = ctypes.CDLL(ci.__file__)
        lib.zmean.argtypes = [ctypes.c_int]
        lib.zmean.restype = ctypes.c_double
        payload.update(export_spectra(ci, lib, ell))
        nz_z = np.linspace(0., float(settings["nonlimber_zmax"]), 12001)
        payload.update(nz_z=nz_z, lens_zmean=np.array([lib.zmean(i) for i in range(5)]))
        for kind in ("source", "lens"):
            f = getattr(lib, "nz_"+kind+"_photoz")
            f.argtypes = [ctypes.c_double, ctypes.c_int]
            f.restype = ctypes.c_double
            payload["nz_"+kind] = np.array([[f(z, i) for z in nz_z] for i in range(5)])
        if not tatt and np.any(payload["bb"]):
            raise ValueError("Native NLA B modes must vanish")
        print("Native hybrid and Limber Fourier spectra ready", flush=True)

    # Both real-space caches include their projection flag in the cache key.
    ci.init_adopt_limber_gg(adopt_limber_gg=1)
    ci.init_adopt_limber_gs(adopt_limber_gs=1)
    payload["dv_limber"] = np.asarray(ci.compute_data_vector_masked()).ravel()
    n_shear = 30*(len(theta_edges_deg)-1)
    if not np.array_equal(dv[:n_shear], payload["dv_limber"][:n_shear]):
        raise ValueError("The Limber control changed the shear vector")
    n_ggl = 25*(len(theta_edges_deg)-1)
    for start, stop in ((n_shear, n_shear+n_ggl), (n_shear+n_ggl, len(dv))):
        if np.array_equal(dv[start:stop], payload["dv_limber"][start:stop]):
            raise ValueError("The Limber control did not change a galaxy probe")
    for key, value in payload.items():
        if not np.isfinite(value).all():
            raise ValueError("Nonfinite export field: "+key)

    numerical_files = [interface, Path(camb.baseconfig.camblib._name).resolve(),
                       tests/"cocoa_test_utils.py", tests/"manifest_sha256.json", mask_file]
    meta = dict(project="lsst_y1", accuracy=args.accuracy, ia=args.ia,
        pt="cfastpt" if tatt else None, point=point, input_parameters=inputs, pars=pars,
        likelihood=settings, camb_extra_args=info["theory"]["camb"]["extra_args"],
        growth_k_mpc_inverse=growth_k, real_only=args.real_only,
        limber_control={"adopt_limber_gg": 1, "adopt_limber_gs": 1},
        data_vector_layout="xi+, xi-, gamma_t, w; 26 bins per pair",
        covariance="Native fixed LSST Y1 M1 mask and precision",
        input_tables="Captured from set_cosmology; converted to Mpc units",
        evaluation_scope="Fixed-point theory via Cobaya loglikes, without a sampling prior",
        cocoa_root=str(COCOA.resolve()), camb_path=str(camb_path), camb_version=camb.__version__,
        commits={"cocoa": revision(COCOA), "lsst_y1": revision(COCOA/"projects/lsst_y1"),
                 "cosmolike_core": revision(COCOA/"external_modules/code/cosmolike_core"),
                 "camb": revision(camb_tree)},
        sha256={str(path.relative_to(COCOA)): hashlib.sha256(path.read_bytes()).hexdigest()
                for path in numerical_files},
        command=[sys.executable, str(script), *sys.argv[1:]],
        threads={key: os.environ.get(key) for key in
                 ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")})
    output.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(output, **payload, meta=json.dumps(meta))
    print(f"Saved {output} with {mask.sum()} retained entries", flush=True)


if __name__ == "__main__":
    main()
