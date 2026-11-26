"""Export the current Roman-Real 3x2pt vector and actual CoCoA inputs."""

import argparse
import ctypes
import json
import os
from pathlib import Path
import re
import sys

import numpy as np
from scipy.interpolate import CubicSpline

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from export_cocoa import COCOA, revision

PROJECT = COCOA/"projects/roman_real"
CAMB_ROOT = COCOA/"external_modules/code/CAMB"
GROWTH_K = 0.05
OCTOBER_GROWTH_K = 5e-4
TATT = dict(roman_A1_1=0.7, roman_A1_2=-1.7, roman_A2_1=-1.36,
            roman_A2_2=-2.5, roman_BTA_1=1.0)


def sample_nz(library, kind, redshifts, count):
    fn = getattr(library, f"nz_{kind}_photoz")
    fn.argtypes = [ctypes.c_double, ctypes.c_int]
    fn.restype = ctypes.c_double
    return np.array([[fn(z, i) for z in redshifts] for i in range(count)])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--ia", choices=["nla", "tatt"], required=True)
    parser.add_argument("--w", type=float, choices=[-1.0, -0.9], required=True)
    parser.add_argument("--accuracy", choices=["frozen", "high"], default="frozen")
    parser.add_argument("--nz-samples", type=int, default=12001)
    args = parser.parse_args()
    output = args.output.resolve()
    if Path(os.environ.get("ROOTDIR", "")).resolve() != COCOA.resolve():
        parser.error(f"Activate exactly {COCOA}")
    os.chdir(COCOA)
    sys.path.insert(0, str(PROJECT/"tests"))
    import cocoa_test_utils as tests
    import cosmolike_roman_real_interface as interface
    binary = Path(interface.__file__).resolve()
    if not binary.is_relative_to(PROJECT/"interface"):
        raise RuntimeError(f"Unexpected Roman interface {binary}")

    tests.verify_frozen()
    tatt = args.ia == "tatt"
    info = tests.load_frozen_info("example2", tatt=tatt, high_accuracy=args.accuracy == "high")
    name = "roman_real.combo_3x2pt"
    settings = info["likelihood"][name]
    # Use a single data/mask/covariance definition for both IA models.
    settings.update(data_file="example1.dataset", adopt_limber_gg=0, adopt_limber_gs=0,
                    nonlimber_tolerance_gg=0.0, nonlimber_tolerance_gs=0.0)
    captured = {}
    set_cosmology = interface.set_cosmology

    def capture(**kwargs):
        captured.update({k: np.array(v, copy=True) for k, v in kwargs.items()})
        return set_cosmology(**kwargs)

    interface.set_cosmology = capture
    print(f"Building Roman-Real {args.ia} w={args.w} ({args.accuracy})", flush=True)
    model = tests.make_model(info)
    camb = model.theory["camb"].camb
    camb_module = Path(camb.__file__).resolve()
    camb_binary = Path(camb.baseconfig.CAMBL).resolve()
    if not (camb_module.is_relative_to(CAMB_ROOT) and camb_binary.is_relative_to(CAMB_ROOT)):
        raise RuntimeError(f"Unexpected CAMB module or binary: {camb_module}, {camb_binary}")
    likelihood = model.likelihood[name]
    model.add_requirements({"Hubble": {"z": likelihood.z_interp_1D}})
    point = tests.build_point(model, "example2", tatt=tatt)
    for key in point:
        if re.search(r"_DZ_|_M[0-9]+$|_PM[0-9]+$|_BMAG_", key):
            point[key] = 0.0
    if tatt:
        point.update(TATT)
    point.update(w=args.w, w0pwa=args.w)
    posterior = model.logposterior(point, cached=False)
    if not np.isfinite(posterior.loglikes).all():
        raise RuntimeError("CoCoA did not produce a finite likelihood")
    print("Roman-Real production likelihood evaluated", flush=True)

    dv = np.asarray(interface.compute_data_vector_masked()).ravel()
    mask = np.asarray(interface.get_mask()).ravel().astype(bool)
    precision = np.asarray(interface.get_inv_cov_masked())
    source_count, lens_count = int(likelihood.source_ntomo), int(likelihood.lens_ntomo)
    ss_pairs = np.array([(i, j) for i in range(source_count) for j in range(i, source_count)])
    gs_pairs = np.asarray(interface.get_gs_redshift_bins(), dtype=int)
    excludes = {tuple(p) for p in settings["ggl_exclude"]}
    expected_gs = np.array([(i, j) for i in range(lens_count) for j in range(source_count)
                            if (i, j) not in excludes])
    if not np.array_equal(gs_pairs, expected_gs):
        raise ValueError(f"Unexpected CoCoA pair order {gs_pairs.tolist()}")
    ntheta = int(likelihood.ntheta)
    sizes = np.asarray(interface.compute_data_vector_3x2pt_real_sizes())
    expected_sizes = ntheta*np.array([2*len(ss_pairs), len(gs_pairs), lens_count])
    if not np.array_equal(sizes, expected_sizes) or mask.shape != (sizes.sum(),) or dv.shape != mask.shape:
        raise ValueError(f"Incompatible Roman vector layout: sizes={sizes}, mask={mask.shape}, dv={dv.shape}")

    library = ctypes.CDLL(str(binary))
    library.zmean.argtypes = [ctypes.c_int]
    library.zmean.restype = ctypes.c_double
    pivot_z = np.array([library.zmean(i) for i in range(lens_count)])
    nz_z = np.linspace(0., float(settings["nonlimber_zmax"]), args.nz_samples)
    nz_source = sample_nz(library, "source", nz_z, source_count)
    nz_lens = sample_nz(library, "lens", nz_z, lens_count)
    if np.any(nz_source[:, -1] != 0) or np.any(nz_lens[:, -1] != 0):
        raise ValueError("Native n(z) has support above the export grid")
    interface.init_adopt_limber_gg(adopt_limber_gg=1)
    interface.init_adopt_limber_gs(adopt_limber_gs=1)
    limber_dv = np.asarray(interface.compute_data_vector_masked()).ravel()
    if limber_dv.shape != dv.shape or not np.array_equal(limber_dv[:sizes[0]], dv[:sizes[0]]):
        raise ValueError("Switching to Limber unexpectedly changed the vector layout or cosmic shear")
    starts = np.r_[0, np.cumsum(sizes)]
    if any(np.array_equal(limber_dv[a:b], dv[a:b]) for a, b in zip(starts[1:-1], starts[2:])):
        raise ValueError("Missing CoCoA non-Limber correction")

    h = float(captured["H0"].item())/100
    z_pk = captured["z_2D"].ravel()
    k_pk = 10**captured["log10k_2D"].ravel()*h
    pk = {name: np.exp(captured[key].reshape(len(z_pk), len(k_pk), order="F")[::-1])/h**3
          for name, key in (("pk_linear", "lnP_linear"), ("pk_nonlin", "lnP_nonlinear"))}
    z_bg = captured["z_1D"].ravel()
    z_growth = captured["z_G"].ravel()
    g = captured["G"].ravel()
    a_growth = 1/(1+z_growth[::-1])
    growth = (g/(1+z_growth)/g[0])[::-1]
    growth_rate = np.gradient(np.log(growth), np.log(a_growth), edge_order=2)
    provider = model.provider
    interpolator = provider.get_Pk_interpolator(
        ("delta_tot", "delta_tot"), nonlinear=False)
    growth_now = np.sqrt(interpolator.P(z_growth, GROWTH_K)/interpolator.P(0, GROWTH_K))
    if not np.allclose(growth_now[::-1], growth, rtol=1e-12, atol=0.):
        raise ValueError("Captured CoCoA growth does not match the current growth scale")
    october_growth = np.sqrt(interpolator.P(z_growth, OCTOBER_GROWTH_K)/
                              interpolator.P(0, OCTOBER_GROWTH_K))[::-1]
    growth_comparison_z = np.array([0.5, 1.0, 2.0])
    relative_growth = CubicSpline(a_growth, october_growth/growth)(1/(1+growth_comparison_z))
    pars = {key: float(provider.get_param(key)) for key in
            ("H0", "omegam", "omegab", "ns", "As", "mnu", "w", "wa", "omnuh2")}
    meta = dict(project="roman_real", accuracy=args.accuracy, ia=args.ia, point=point,
                pars=pars, likelihood=settings, camb=info["theory"]["camb"]["extra_args"],
                camb_version=camb.__version__, camb_binary=str(camb_binary),
                camb_binary_sha256=tests.sha256_of(camb_binary),
                commits=dict(cocoa=revision(COCOA), roman_real=revision(PROJECT),
                             camb=revision(CAMB_ROOT),
                             cosmolike_core=revision(COCOA/"external_modules/code/cosmolike_core")),
                interface=str(binary), interface_sha256=tests.sha256_of(binary),
                frozen_manifest_sha256=tests.sha256_of(tests.MANIFEST_FILE),
                growth_k_mpc=GROWTH_K, october_growth_k_mpc=OCTOBER_GROWTH_K,
                october_growth_relative_offset_percent=dict(
                    zip(map(str, growth_comparison_z), 100*(relative_growth-1))),
                nz_samples=args.nz_samples, threads=os.environ.get("OMP_NUM_THREADS"),
                input_tables="captured from ci.set_cosmology; converted to Mpc units")
    payload = dict(dv=dv, limber_dv=limber_dv, mask=mask, icov=precision, ss_pairs=ss_pairs, gs_pairs=gs_pairs,
                   ntheta=ntheta, sizes=sizes, nz_z=nz_z, nz_source=nz_source, nz_lens=nz_lens,
                   lens_zmean=pivot_z, theta_edges_deg=np.geomspace(
                       likelihood.theta_min_arcmin, likelihood.theta_max_arcmin, ntheta+1)/60.,
                   a_pk=1/(1+z_pk[::-1]), k_pk=k_pk, **pk,
                   a_bg=1/(1+z_bg[::-1]), chi_bg=captured["chi"].ravel()[::-1]/h,
                   h_over_h0=np.asarray(provider.get_Hubble(z_bg))[::-1]/(100*h),
                   a_growth=a_growth, growth=growth, growth_rate=growth_rate,
                   october_growth=october_growth)
    for key, value in payload.items():
        if not np.isfinite(value).all():
            raise ValueError(f"Nonfinite export field {key}")
    output.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(output, **payload, meta=json.dumps(meta))
    print(f"Saved {output} with {mask.sum()}/{len(mask)} retained entries", flush=True)


if __name__ == "__main__":
    main()
