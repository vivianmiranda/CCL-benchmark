"""Standalone pip CosmoLike LSST-Y1 real-space and harmonic export.

The caller supplies one CambRun from ``cosmolike_core.run_camb`` at the
requested *named* accuracy. The same run installs the native model and is
converted to the public CosmologyCalculator tables for CCL. No extra CAMB
calculation or separate model formula is used here.
"""
from __future__ import annotations

import hashlib
from importlib import metadata
from pathlib import Path

import numpy as np

from .compare import calibrate_spectra, shared_transform


def canonical_point(point, *, model):
    """Translate the shared survey point names to the CCL export schema."""
    model = model.upper()
    if model not in ("NLA", "TATT"):
        raise ValueError("model must be NLA or TATT")
    result = dict(LSST_A1_1=float(point["A1"]),
                  LSST_A1_2=float(point["eta1"]))
    for i in range(1, 6):
        result[f"LSST_B1_{i}"] = float(point[f"b1_{i}"])
        result[f"LSST_DZ_L{i}"] = float(point[f"dz_l_{i}"])
        result[f"LSST_DZ_S{i}"] = float(point[f"dz_s_{i}"])
        result[f"LSST_M{i}"] = float(point[f"m_{i}"])
    if model == "TATT":
        result.update(LSST_A2_1=float(point["A2"]),
                      LSST_A2_2=float(point["eta2"]),
                      LSST_BTA_1=float(point["BTA"]))
    return result


def calculator_tables(run, point):
    """Convert exactly the installed native CAMB tables to CCL Mpc units."""
    table = run.tables
    h = float(run.H0)/100
    zp = np.asarray(table["z_2D"], dtype=float).ravel()
    kh = 10**np.asarray(table["log10k_2D"], dtype=float).ravel()
    nz, nk = len(zp), len(kh)
    zb = np.asarray(table["z_1D"], dtype=float).ravel()
    zg = np.asarray(table["z_G"], dtype=float).ravel()
    g = np.asarray(table["G"], dtype=float).ravel()
    # G stores D/a. Normalize D(z=0) to one, matching growfac in CosmoLike.
    d = g/(1+zg)/g[0]
    a_growth = 1/(1+zg[::-1])
    growth = d[::-1]
    a_pk = 1/(1+zp[::-1])
    if a_growth[0] > a_pk[0]:
        # camb_cosmology.py normalizes G at the final 2D node. That node
        # lies just beyond the final sampled 1D growth redshift; G=1 there.
        a_growth = np.r_[a_pk[0], a_growth]
        growth = np.r_[a_pk[0]/g[0], growth]
    if a_growth[0] > a_pk[0] or a_growth[-1] != 1.:
        raise ValueError("Growth table does not cover the full CCL power grid")
    return dict(
        a_pk=a_pk, k_pk=kh*h,
        pk_linear=np.exp(np.asarray(table["lnP_linear"]).reshape(nz, nk, order="F")[::-1])/h**3,
        pk_nonlin=np.exp(np.asarray(table["lnP_nonlinear"]).reshape(nz, nk, order="F")[::-1])/h**3,
        a_bg=1/(1+zb[::-1]), chi_bg=np.asarray(table["chi"])[::-1]/h,
        h_over_h0=np.asarray(run.dz_dchi)[::-1]*299792.458/100,
        a_growth=a_growth, growth=growth,
        growth_rate=np.gradient(np.log(growth), np.log(a_growth), edge_order=2),
    )


def _left_edges(sample):
    """The LSST example's cubic, left-cell-edge n(z) convention."""
    result = np.array(sample, dtype=float, copy=True)
    dz = np.diff(result[:, 0])
    if result.ndim != 2 or result.shape[1] != 6 or len(dz) < 1:
        raise ValueError("LSST catalog must have z plus five bins")
    if not np.allclose(dz, dz[0], rtol=1e-11, atol=0):
        raise ValueError("LSST catalog needs uniform z cells")
    expected = np.arange(len(result))*dz[0] + dz[0]/2
    if not np.allclose(result[:, 0], expected, rtol=1e-11, atol=1e-14):
        raise ValueError("LSST catalog redshifts must be cell centers")
    result[:, 0] -= dz[0]/2
    return result


def _shear_choice(acc, shear_mode):
    if shear_mode == "resolved":
        return int(acc.adopt_limber_ss)
    if shear_mode == "historical_limber":
        return 1
    raise ValueError("shear_mode must be 'resolved' or 'historical_limber'")


def _initialize(point, *, model, accuracy, theta_edges_arcmin,
                lens_catalog, source_catalog, n_threads, shear_mode="resolved"):
    import cosmolike_core as cl
    acc = cl.accuracy_settings(accuracy)
    shear_choice = _shear_choice(acc, shear_mode)
    cl.initialize(n_threads=n_threads, settings=accuracy)
    raw = cl.raw
    if shear_mode == "historical_limber":
        raw.init_adopt_limber_ss(adopt_limber_ss=1)
    actual_shear = int(raw.get_adopt_limber_ss())
    if actual_shear != shear_choice:
        raise AssertionError("Native shear convention differs from the resolved setting")
    raw.init_probes(possible_probes="3x2pt")
    raw.init_survey_parameters(surveyname="Synthetic LSST Y1", area=12300., sigma_e=.26)
    raw.init_cosmo_runmode(is_linear=False)
    edges = np.asarray(theta_edges_arcmin, dtype=float)
    if len(edges) < 2 or np.any(np.diff(edges) <= 0):
        raise ValueError("theta_edges_arcmin must increase")
    if not np.allclose(np.diff(np.log(edges)), np.diff(np.log(edges))[0],
                       rtol=1e-10, atol=1e-12):
        raise ValueError("Native LSST binning requires geometric theta edges")
    raw.init_binning(ntheta_bins=len(edges)-1,
                     theta_min_arcmin=float(edges[0]),
                     theta_max_arcmin=float(edges[-1]))
    raw.init_adopt_limber_gg(adopt_limber_gg=0)
    raw.init_adopt_limber_gs(adopt_limber_gs=0)
    raw.init_photoz_conventions(interpolation_type=0, zmid_convention=0)
    raw.init_lens_sample_size(Ntomo=5)
    raw.init_source_sample_size(Ntomo=5)
    raw.set_lens_sample(nofz=_left_edges(lens_catalog))
    raw.set_source_sample(nofz=_left_edges(source_catalog))
    raw.init_ntomo_powerspectra()
    raw.init_IA(ia_model=0 if model == "NLA" else 1,
                ia_redshift_evolution=3, ia_code=0)
    raw.init_bias(bias_model=np.array([0, 0, 0, 1, 0, 0], dtype=np.int32))
    return raw, acc, actual_shear


def _nuisance(raw, point, model):
    cp = canonical_point(point, model=model)
    zero = np.zeros(5)
    raw.set_nuisance_bias(B1=np.array([cp[f"LSST_B1_{i}"] for i in range(1, 6)]),
        B2=zero, B_MAG=zero, B3nl=zero, BK=zero)
    raw.set_nuisance_ia(A1=np.array([cp["LSST_A1_1"], cp["LSST_A1_2"]]),
        A2=np.array([cp.get("LSST_A2_1", 0.), cp.get("LSST_A2_2", 0.)]),
        B_TA=np.array([cp.get("LSST_BTA_1", 0.)]))
    raw.set_nuisance_clustering_photoz(
        bias=np.array([cp[f"LSST_DZ_L{i}"] for i in range(1, 6)]))
    raw.set_nuisance_shear_photoz(
        bias=np.array([cp[f"LSST_DZ_S{i}"] for i in range(1, 6)]))
    raw.set_nuisance_shear_calib(M=np.array([cp[f"LSST_M{i}"] for i in range(1, 6)]))
    return cp


def _pairs(raw):
    ss = [(i, j) for i in range(5) for j in range(i, 5)]
    gs = [tuple(map(int, pair)) for pair in np.asarray(raw.gs_bins())]
    if gs != [(i, j) for i in range(5) for j in range(5)]:
        raise ValueError("Unexpected LSST galaxy-shear pair ordering")
    return ss, gs


def _spectra(raw, lmax, *, lmax_nonlimber, adopt_limber_ss, chunk=256):
    """Read harmonic spectra with the same shear convention as the data vector."""
    if not 1 <= chunk <= 256:
        raise ValueError("Native harmonic chunks must contain at most 256 ell")
    if adopt_limber_ss not in (0, 1):
        raise ValueError("adopt_limber_ss must be 0 or 1")
    ell = np.arange(1, lmax, dtype=float)
    ee = np.zeros((15, len(ell)))
    bb = np.zeros_like(ee)
    gs = np.zeros((25, len(ell)))
    gg = np.zeros((5, len(ell)))
    ss_pairs, gs_pairs = _pairs(raw)
    if adopt_limber_ss == 0:
        low_end = min(lmax, lmax_nonlimber - 1)
        if low_end > 2:
            low_ell = np.arange(2, low_end, dtype=float)
            low_ee, low_bb = raw.C_ss_tomo(low_ell)
            ee[:, 1:low_end-1] = np.array([low_ee[:, i, j] for i, j in ss_pairs])
            bb[:, 1:low_end-1] = np.array([low_bb[:, i, j] for i, j in ss_pairs])
    for lo in range(1, len(ell), chunk):
        hi = min(lo+chunk, len(ell))
        modes = ell[lo:hi]
        high = np.ones(len(modes), dtype=bool) if adopt_limber_ss == 1 else modes >= lmax_nonlimber - 1
        if np.any(high):
            e, b = raw.C_ss_tomo_limber(modes[high])
            high_index = lo + np.flatnonzero(high)
            ee[:, high_index] = np.array([e[:, i, j] for i, j in ss_pairs])
            bb[:, high_index] = np.array([b[:, i, j] for i, j in ss_pairs])
        g = raw.C_gs_tomo(modes)
        w = raw.C_gg_tomo(modes)
        gs[:, lo:hi] = np.array([g[:, i, j] for i, j in gs_pairs])
        gg[:, lo:hi] = np.array([w[:, i, i] for i in range(5)])
    dipole = raw.C_gg_tomo(np.array([1.]))
    gg[:, 0] = np.array([dipole[0, i, i] for i in range(5)])
    values = dict(ee=ee, bb=bb, gs=gs, gg=gg)
    if any(not np.isfinite(value).all() for value in values.values()):
        raise ValueError("Nonfinite native harmonic spectrum")
    return ell, values


def _native_dv(raw, cp):
    ss_pairs, gs_pairs = _pairs(raw)
    plus, minus = raw.xi_pm_tomo()
    gt = raw.w_gammat_tomo()
    w = raw.w_gg_tomo()
    m = np.array([cp[f"LSST_M{i}"] for i in range(1, 6)])
    sf = np.array([(1+m[i])*(1+m[j]) for i, j in ss_pairs])[:, None]
    gf = np.array([1+m[j] for _, j in gs_pairs])[:, None]
    xip = np.array([plus[:, i, j] for i, j in ss_pairs])*sf
    xim = np.array([minus[:, i, j] for i, j in ss_pairs])*sf
    gs = np.array([gt[:, i, j] for i, j in gs_pairs])*gf
    gg = np.array([w[:, i, i] for i in range(5)])
    return np.concatenate([x.ravel() for x in (xip, xim, gs, gg)])


def _redshift(raw, cp, *, zmax, samples):
    z = np.linspace(0., zmax, samples)
    source = np.array([raw.zdistr_photoz(z, i) for i in range(5)])
    lens = np.array([raw.pf_photoz(z, i) for i in range(5)])
    integrals = dict(source=np.trapz(source, z, axis=1),
                     lens=np.trapz(lens, z, axis=1))
    for kind, n in (("source", source), ("lens", lens)):
        if not np.isfinite(n).all() or np.any(n < -1e-12):
            raise ValueError(f"Invalid shifted {kind} n(z)")
        if np.any(integrals[kind] <= 0):
            raise ValueError(f"Shifted {kind} n(z) lost all support")
        shifts = [cp[f"LSST_DZ_{'S' if kind == 'source' else 'L'}{i}"]
                  for i in range(1, 6)]
        for i, shift in enumerate(shifts):
            if shift < 0 and integrals[kind][i] > 1.005:
                raise ValueError(f"Negative dz produced unexpected {kind} n(z) integral")
    return z, source, lens, integrals


def evaluate(point, run, *, model="NLA", accuracy="mcmc",
             theta_edges_arcmin=None, nquad=64, n_threads=1,
             lens_catalog=None, source_catalog=None,
             nz_samples=9001, include_operators=True, include_spectra=True,
             include_calculator_tables=True, shear_mode="resolved"):
    """Return one coherent pip dv, raw C_l, shifted n(z), and CCL input.

    Pass ``accuracy='fisher'`` for the tol=0 operator round trip. The named
    mcmc/post keys are never modified. Full lmax-1 spectra are needed for a
    quantitative round trip; ``include_spectra=False`` can export the pip dv
    alone for Test B's direct CCL real-space comparison.
    """
    import cosmolike_core as cl
    model = model.upper()
    if theta_edges_arcmin is None:
        theta_edges_arcmin = np.geomspace(2.5, 900., 27)
    if lens_catalog is None or source_catalog is None:
        from .survey import catalogs
        lens_catalog, source_catalog = catalogs()
    raw, acc, actual_shear = _initialize(point, model=model, accuracy=accuracy,
        theta_edges_arcmin=theta_edges_arcmin, lens_catalog=lens_catalog,
        source_catalog=source_catalog, n_threads=n_threads, shear_mode=shear_mode)
    cl.set_cosmology(run)
    cp = _nuisance(raw, point, model)
    ss_pairs, gs_pairs = _pairs(raw)
    dv = _native_dv(raw, cp)
    z, nz_s, nz_l, nz_integrals = _redshift(raw, cp,
        zmax=float(acc.nonlimber_zmax), samples=nz_samples)
    pars = dict(H0=float(point["H0"]), omegam=float(point["omegam"]),
        omegab=float(point["omegab"]), ns=float(point["ns"]),
        As=float(point["As_1e9"])*1e-9, mnu=float(point.get("mnu", 0.)),
        w=float(point["w"]), wa=float(point["w0pwa"]-point["w"]),
        omnuh2=float(run.tables["omegan2"]))
    if (abs(pars["H0"]-run.H0) > 1e-12 or
            abs(pars["omegam"]-run.omegam) > 1e-12 or
            abs(pars["omegab"]-run.omegab) > 1e-12):
        raise ValueError("CambRun and point cosmologies differ")
    try:
        version = metadata.version("cosmolike-core")
    except metadata.PackageNotFoundError:
        # A direct CMake install is useful for local operator checks.
        # Leave it distinguishable from every installed wheel.
        version = None
    result = dict(meta=dict(model=model, point=cp, pars=pars,
        likelihood=dict(lmax=acc.lmax, lmax_nonlimber=acc.lmax_nonlimber,
                        accuracy=accuracy, adopt_limber_ss=actual_shear,
                        nonlimber_tolerance_ss=acc.nonlimber_tolerance_ss,
                        shear_mode=shear_mode)),
        dv=dv, theta_edges_deg=np.asarray(theta_edges_arcmin)/60,
        nz_z=z, nz_source=nz_s, nz_lens=nz_l,
        nz_integrals=nz_integrals, lens_zmean=np.asarray(raw.zmean_lens()),
        source_zmean=np.asarray(raw.zmean_source()),
        ss_pairs=ss_pairs, gs_pairs=gs_pairs,
        provenance=dict(cosmolike_core_version=version,
            module=str(cl.__file__), module_sha256=hashlib.sha256(
                Path(cl.__file__).read_bytes()).hexdigest(),
            shear_adapter=str(Path(__file__).resolve()),
            shear_adapter_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()),
        **(calculator_tables(run, point) if include_calculator_tables else {}))
    if include_spectra:
        ell, spectra = _spectra(raw, acc.lmax, lmax_nonlimber=acc.lmax_nonlimber,
                                adopt_limber_ss=actual_shear)
        result.update(ell=ell, **spectra)
        result["calibrated_spectra"] = calibrate_spectra(spectra, cp,
            ss_pairs=ss_pairs, gs_pairs=gs_pairs)
    if include_operators:
        op = raw.covariance_realspace_operator(
            np.deg2rad(result["theta_edges_deg"]), acc.lmax-1, nquad)
        result["operators"] = op
        if include_spectra:
            result["round_trip_dv"] = shared_transform(
                result["ell"], result["calibrated_spectra"], op)
    return result
