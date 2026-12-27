"""CCL Fourier spectra and, with PR #1296, CCL's own real-space vector.

The input tables use the established ``accuracy.ccl_model`` export contract.
Photo-z shifts are already present in nz_source/nz_lens. No likelihood or
CosmoLike setting is changed here. The shared transform lives in compare.py.
"""
from __future__ import annotations

from contextlib import contextmanager
import hashlib
import importlib.metadata
import inspect
from pathlib import Path
import subprocess

import numpy as np
import pyccl as ccl
from pyccl import nl_pt

from cocoa_comparison.accuracy.ccl_model import calculator
from .compare import calibrate_spectra


DEFAULTS = dict(
    linear_reference="native", limber_method="qag_quad", limber_rule=4,
    integration_epsrel=1e-5, limber_epsrel=1e-5,
    dchi_integration=5., dlogk_integration=.025,
    kernel_samples=1024, fkem_Nchi=4000, fkem_chi_min=None,
    pt_nk_per_decade=160, pt_z_samples=601,
    correlation_samples=30000,
)

_PARAMS = (
    ("gsl_params", "INTEGRATION_EPSREL", "integration_epsrel"),
    ("gsl_params", "INTEGRATION_LIMBER_EPSREL", "limber_epsrel"),
    ("gsl_params", "INTEGRATION_LIMBER_GAUSS_KRONROD_POINTS", "limber_rule"),
    ("spline_params", "DCHI_INTEGRATION", "dchi_integration"),
    ("spline_params", "DLOGK_INTEGRATION", "dlogk_integration"),
    ("spline_params", "ELL_MAX_CORR", "ell_max"),
    ("spline_params", "N_ELL_CORR", "correlation_samples"),
)


@contextmanager
def ccl_accuracy(settings, *, a_pk_min=None):
    """Restore CCL's process-wide numerical controls even after an exception."""
    saved = []
    try:
        for owner, attribute, key in _PARAMS:
            obj = getattr(ccl, owner)
            saved.append((obj, attribute, getattr(obj, attribute)))
            setattr(obj, attribute, settings[key])
        if a_pk_min is not None:
            obj = ccl.spline_params
            attribute = "A_SPLINE_MINLOG_PK"
            saved.append((obj, attribute, getattr(obj, attribute)))
            setattr(obj, attribute, float(a_pk_min))
        yield
    finally:
        for obj, attribute, value in reversed(saved):
            setattr(obj, attribute, value)


def provenance():
    from pyccl import _ccllib

    module = Path(ccl.__file__).resolve()
    binary = Path(_ccllib.__file__).resolve()
    if binary.parent != module.parent:
        raise ValueError("CCL Python and native modules come from different builds")
    result = dict(pyccl_module=str(module), binary=str(binary),
                  pyccl_module_sha256=hashlib.sha256(module.read_bytes()).hexdigest(),
                  binary_sha256=hashlib.sha256(binary.read_bytes()).hexdigest())
    # A release wheel can live in a venv inside the benchmark checkout.
    # Only a CCL source tree owns a Git revision for the native calculation.
    source = module.parent.parent
    if (source / ".git").exists():
        result["git_commit"] = subprocess.check_output(
            ["git", "-C", str(source), "rev-parse", "HEAD"], text=True).strip()
        result["pyccl_version"] = "source"
    else:
        result["package_version"] = importlib.metadata.version("pyccl")
        result["pyccl_version"] = ccl.__version__
    return result


def _settings(settings, data):
    values = {**DEFAULTS, **settings}
    lmax = int(data["meta"]["likelihood"].get("lmax", values.get("ell_max", 100000)))
    values["ell_max"] = int(values.get("ell_max", lmax))
    if values["ell_max"] != lmax:
        raise ValueError("ell_max must equal the CosmoLike Ntable.LMAX")
    if values["ell_max"] < 3:
        raise ValueError("ell_max must be at least 3")
    return values


def _ell_grid(ell, lmax):
    modes = np.arange(1, lmax, dtype=float) if ell is None else np.asarray(ell, dtype=float)
    if (modes.ndim != 1 or len(modes) == 0 or modes[0] < 1 or
            not np.all(np.isfinite(modes)) or not np.all(np.diff(modes) > 0)):
        raise ValueError("ell must be strictly increasing, finite, and start at 1 or above")
    if modes[-1] >= lmax:
        raise ValueError("ell exceeds CosmoLike Ntable.LMAX - 1")
    return modes


def _a1(point, z):
    ratio = 0.01389/(5e-14*ccl.physical_constants.RHO_CRITICAL)
    return ratio*point["LSST_A1_1"]*((1+z)/1.62)**point["LSST_A1_2"]


def _tatt(cosmo, data, point, settings, z):
    """Existing ccl_model TATT normalization and C1-only FKEM split."""
    if not hasattr(np, "trapz"):
        raise RuntimeError("This FAST-PT build needs NumPy 1.26; its np.trapz call is unavailable")
    zt = np.linspace(0, max(6., float(z[-1])), settings["pt_z_samples"])
    ratio = 0.01389/(5e-14*ccl.physical_constants.RHO_CRITICAL)
    a1t = _a1(point, zt)
    a2t = ratio*point["LSST_A2_1"]*((1+zt)/1.62)**point["LSST_A2_2"]
    c1, cd, c2 = nl_pt.translate_IA_norm(
        cosmo, z=zt, a1=a1t, a1delta=point["LSST_BTA_1"]*a1t,
        a2=a2t, Om_m2_for_c2=False)
    tia = nl_pt.PTIntrinsicAlignmentTracer(c1=(zt, c1), cdelta=(zt, cd), c2=(zt, c2))
    ptc = nl_pt.EulerianPTCalculator(
        with_NC=False, with_IA=True, with_matter_1loop=False, cosmo=cosmo,
        log10k_min=-5, log10k_max=2.3,
        nk_per_decade=settings["pt_nk_per_decade"],
        a_arr=1/(1+zt[::-1]), low_extrap=-6, high_extrap=3,
        pad_factor=1., P_window=np.array([.2, .2]), C_window=.65,
        b1_pk_kind="nonlinear")
    matter = nl_pt.PTMatterTracer()
    pk_mi = ptc.get_biased_pk2d(matter, tracer2=tia)
    pk_ii = ptc.get_biased_pk2d(tia, tracer2=tia)
    pk_bb = ptc.get_biased_pk2d(tia, tracer2=tia, return_ia_bb=True)
    at, lk, pcd = ptc.get_pk2d_template("m:cdelta").get_spline_arrays()
    _, _, pc2 = ptc.get_pk2d_template("m:c2").get_spline_arrays()
    pk_extra = ccl.Pk2D(a_arr=at, lk_arr=lk, is_logp=False,
        pk_arr=np.interp(1/at-1, zt, cd)[:, None]*pcd +
               np.interp(1/at-1, zt, c2)[:, None]*pc2)
    return pk_mi, pk_ii, pk_bb, pk_extra


def _shear_delta(cosmo, source, pairs, modes, data, settings):
    """Replace only the linear lensing and A1 part of low-multipole EE."""
    likelihood = data["meta"]["likelihood"]
    flag = likelihood.get("adopt_limber_ss", 1)
    if type(flag) is not int or flag not in (0, 1):
        raise ValueError("Expected integer adopt_limber_ss equal to 0 or 1")
    cap = int(likelihood["lmax_nonlimber"])
    low = (modes >= 2) & (modes < cap)
    if flag or not low.any():
        return low, None
    means = np.asarray(data["source_zmean"], dtype=float)
    if (means.shape != (len(source),) or not np.isfinite(means).all()
            or np.any(means < 0)):
        raise ValueError("Expected one finite nonnegative source mean per bin")
    k = np.asarray(data["k_pk"])
    a = np.asarray(data["a_pk"])
    a = a[a >= np.asarray(data["a_growth"])[0]]
    growth = ccl.growth_factor(cosmo, a)
    plin = cosmo.get_linear_power()
    references = []
    for zmean in means:
        pivot = 1 / (1 + .5*zmean)
        p0 = plin(k, pivot, cosmo) / ccl.growth_factor(cosmo, pivot)**2
        references.append(ccl.Pk2D(
            a_arr=a, lk_arr=np.log(k), is_logp=True,
            pk_arr=np.log(growth[:, None]**2 * p0[None, :])))
    if settings.get("fourier_brackets", False):
        from .multipole_table import fourier_fkem_modes

        # Evaluate the same FKEM - Limber difference at both ends of
        # every interval used below. No sum over the intervening ell
        # enters an observable sampled at Fourier band centers.
        ell = fourier_fkem_modes(modes[low])
        limit = int(ell[-1])
    else:
        # The full-sky transform needs the complete low-ell prefix.
        limit = max(3, int(np.ceil(modes[low].max())))
        ell = np.arange(2, limit+1, dtype=float)
    delta = np.empty((len(pairs), np.count_nonzero(low)))
    for row, (i, j) in enumerate(pairs):
        pk = references[i if means[i] <= means[j] else j]
        common = dict(p_of_k_a=pk, limber_integration_method=settings["limber_method"])
        exact, info = ccl.angular_cl(
            cosmo, source[i], source[j], ell, l_limber=limit,
            non_limber_integration_method="FKEM", p_of_k_a_lin=pk,
            fkem_Nchi=settings["fkem_Nchi"], fkem_chi_min=settings["fkem_chi_min"],
            return_meta=True, **common)
        if info["l_limber"] != limit or np.shape(exact) != ell.shape:
            raise ValueError("CCL did not compute the requested FKEM shear multipoles")
        limber = ccl.angular_cl(cosmo, source[i], source[j], ell, l_limber=-1, **common)
        delta[row] = np.interp(modes[low], ell, exact - limber)
    return low, delta


def evaluate(data, settings, *, model=None, transform="shared", ell=None):
    """Return calibrated, pair-major ``ee,bb,gs,gg`` on the requested modes.

    ``shared`` exports spectra for the native operator; ``own`` calls CCL's
    released FFTLog at area-weighted centers or PR #1296 Legendre bin average.
    The latter is selected by settings['correlation_method']='legendre'.
    """
    meta = data["meta"]
    model = (model or meta["model"]).upper()
    if model not in ("NLA", "TATT") or transform not in ("shared", "own"):
        raise ValueError("model must be NLA/TATT and transform shared/own")
    settings = _settings(settings, data)
    modes = _ell_grid(ell, settings["ell_max"])
    if transform == "own" and not np.array_equal(modes, np.arange(1, settings["ell_max"])):
        raise ValueError("CCL own transform requires the full integer ell grid")
    point = meta["point"]
    z = np.asarray(data["nz_z"], dtype=float)
    nz_s = np.asarray(data["nz_source"], dtype=float)
    nz_l = np.asarray(data["nz_lens"], dtype=float)
    ns, nl = len(nz_s), len(nz_l)
    if nz_s.shape[1:] != z.shape or nz_l.shape[1:] != z.shape:
        raise ValueError("n(z) arrays must be [bin,z] on nz_z")
    ss_pairs = [(i, j) for i in range(ns) for j in range(i, ns)]
    gs_pairs = [tuple(map(int, pair)) for pair in data.get(
        "gs_pairs", [(i, j) for i in range(nl) for j in range(ns)])]
    if len(gs_pairs) != nl*ns:
        raise ValueError("Expected all lens/source pairs")
    spin = modes >= 2
    ell2 = modes[spin]
    def extend(value):
        out = np.zeros(len(modes))
        out[spin] = value
        return out

    with ccl_accuracy(settings, a_pk_min=np.asarray(data["a_pk"])[0]):
        cosmo = calculator(data)
        kernel = {"n_samples": settings["kernel_samples"]}
        source = [ccl.WeakLensingTracer(cosmo, dndz=(z, n),
            ia_bias=(z, _a1(point, z)), use_A_ia=True, **kernel) for n in nz_s]
        lens_gg = [ccl.NumberCountsTracer(cosmo, dndz=(z, n), has_rsd=True,
            bias=(z, np.full_like(z, point[f"LSST_B1_{i+1}"])), **kernel)
            for i, n in enumerate(nz_l)]
        lens_gs = [ccl.NumberCountsTracer(cosmo, dndz=(z, n), has_rsd=False,
            bias=(z, np.full_like(z, point[f"LSST_B1_{i+1}"])), **kernel)
            for i, n in enumerate(nz_l)]
        if model == "TATT":
            wl = [ccl.WeakLensingTracer(cosmo, dndz=(z, n), **kernel) for n in nz_s]
            ia = [ccl.WeakLensingTracer(cosmo, dndz=(z, n), has_shear=False,
                ia_bias=(z, np.ones_like(z)), use_A_ia=False, **kernel) for n in nz_s]
            pk_mi, pk_ii, pk_bb, pk_extra = _tatt(cosmo, data, point, settings, z)

        reference = settings["linear_reference"]
        if reference == "native":
            linear_refs = ["delta_matter:delta_matter"]*nl
            nonlin = "delta_matter:delta_matter"
        elif reference in ("lens_pivot", "z0_separable"):
            k = np.asarray(data["k_pk"])
            ap = np.asarray(data["a_pk"])
            ap = ap[ap >= np.asarray(data["a_growth"])[0]]
            d = ccl.growth_factor(cosmo, ap)
            plin = cosmo.get_linear_power()
            pivots = np.asarray(data["lens_zmean"]) if reference == "lens_pivot" else np.zeros(nl)
            linear_refs = []
            for zm in pivots:
                am = 1/(1+zm)
                p0 = plin(k, am, cosmo)/ccl.growth_factor(cosmo, am)**2
                linear_refs.append(ccl.Pk2D(a_arr=ap, lk_arr=np.log(k),
                    pk_arr=np.log(d[:, None]**2*p0[None, :]), is_logp=True))
            nonlin = cosmo.get_nonlin_power()
        else:
            raise ValueError("Unknown linear_reference")
        switch = int(meta["likelihood"]["lmax_nonlimber"]) - 2
        def angular(t1, t2, grid, *, pk="delta_matter:delta_matter", nonlimber=None):
            kw = dict(p_of_k_a=pk, limber_integration_method=settings["limber_method"])
            if nonlimber is not None:
                kw.update(l_limber=switch, non_limber_integration_method="FKEM",
                    fkem_Nchi=settings["fkem_Nchi"], fkem_chi_min=settings["fkem_chi_min"],
                    p_of_k_a_lin=linear_refs[nonlimber])
            else:
                kw["l_limber"] = -1
            return ccl.angular_cl(cosmo, t1, t2, grid, **kw)

        if model == "NLA":
            ee = np.array([extend(angular(source[i], source[j], ell2)) for i, j in ss_pairs])
            bb = np.zeros_like(ee)
            gs = np.array([extend(angular(lens_gs[i], source[j], ell2,
                pk=nonlin, nonlimber=i)) for i, j in gs_pairs])
        else:
            ee = np.array([extend(
                angular(wl[i], wl[j], ell2) + angular(wl[i], ia[j], ell2, pk=pk_mi) +
                angular(ia[i], wl[j], ell2, pk=pk_mi) + angular(ia[i], ia[j], ell2, pk=pk_ii))
                for i, j in ss_pairs])
            bb = np.array([extend(angular(ia[i], ia[j], ell2, pk=pk_bb))
                for i, j in ss_pairs])
            gs = np.array([extend(angular(lens_gs[i], source[j], ell2,
                pk=nonlin, nonlimber=i) + angular(lens_gs[i], ia[j], ell2, pk=pk_extra))
                for i, j in gs_pairs])
        low, delta = _shear_delta(cosmo, source, ss_pairs, modes, data, settings)
        if delta is not None:
            ee[:, low] += delta
        gg = np.array([angular(t, t, modes, pk=nonlin,
            nonlimber=None if settings.get("clustering_limber_only", False) else i)
            for i, t in enumerate(lens_gg)])
        spectra = calibrate_spectra(dict(ee=ee, bb=bb, gs=gs, gg=gg), point,
            ss_pairs=ss_pairs, gs_pairs=gs_pairs)
        for name, value in spectra.items():
            if not np.isfinite(value).all():
                raise ValueError(f"Nonfinite CCL {name} spectrum")
        result = dict(ell=modes, **spectra, provenance=provenance(),
            model=model, transform=transform, settings=settings,
            ss_pairs=ss_pairs, gs_pairs=gs_pairs)
        result["settings"]["a_spline_minlog_pk"] = float(np.asarray(data["a_pk"])[0])
        if transform == "own":
            result["dv"], result["failures"] = own_transform(
                cosmo, data, modes, spectra, settings)
        return result


def own_transform(cosmo, data, ell, spectra, settings):
    """CCL native binned Legendre (PR) or released flat-sky FFTLog control."""
    method = settings.get("correlation_method", "legendre")
    edges = np.asarray(data["theta_edges_deg"], dtype=float)
    if method == "legendre":
        if "theta_max" not in inspect.signature(ccl.correlation).parameters:
            raise RuntimeError("CCL own Legendre bin average requires PR #1296 theta_max")
        if "git_commit" not in provenance():
            raise RuntimeError("CCL own Legendre run needs an exact source git commit")
        angle = edges[:-1]
        kw = dict(theta_max=edges[1:])
    elif method == "fftlog":
        angle = np.rad2deg(np.arccos((np.cos(np.deg2rad(edges[:-1])) +
                                     np.cos(np.deg2rad(edges[1:])))/2))
        kw = {}
    else:
        raise ValueError("CCL correlation_method must be legendre or fftlog")
    ntheta = len(angle)
    rows = [("GG+", row) for row in spectra["ee"]+spectra["bb"]]
    rows += [("GG-", row) for row in spectra["ee"]-spectra["bb"]]
    rows += [("NG", row) for row in spectra["gs"]]
    rows += [("NN", row) for row in spectra["gg"]]
    mask = np.asarray(data["mask"], dtype=bool).reshape(-1, ntheta)
    if len(rows) != len(mask):
        raise ValueError("Data-vector mask does not match spectrum pair rows")
    dv = np.zeros_like(mask, dtype=float)
    failures = []
    for i, (kind, spectrum) in enumerate(rows):
        if not mask[i].any():
            continue
        try:
            dv[i] = ccl.correlation(cosmo, ell=ell, C_ell=spectrum,
                theta=angle, type=kind, method=method, **kw)
            if not np.isfinite(dv[i, mask[i]]).all():
                raise ValueError("nonfinite retained CCL correlation")
        except (ValueError, RuntimeError, ccl.CCLError) as exc:
            failures.append(dict(row=i, kind=kind, error=str(exc)))
            dv[i, mask[i]] = np.nan
    return dv.ravel(), failures


def negative_control_cases(data, settings, *, model):
    """Perturb nuisance parameters or the clustering projection alone.

    The caller evaluates and scores each case at the same base cosmology,
    including the untouched CAMB tables. Shear calibration and lens bias are
    nuisance-only changes. The two shear cases:
      - shear_or_ia_1pct adds 0.01 to the calibration of every source bin
        (LSST_M1 to LSST_M5), one common offset on each shear leg. It is
        one of the four required controls.
      - shear_bin1_1pct adds 0.01 to LSST_M1 alone. It is a diagnostic:
        the report saves its scores apart and never counts them toward a
        pass.
    For TATT, tatt_a2_bta_or_bb also zeros A2 and bTA; for NLA, that
    control belongs to the separate TATT campaign.
    """
    import copy
    model = model.upper()
    if model not in ("NLA", "TATT"):
        raise ValueError("Unknown IA model")
    def changed(**point_updates):
        payload = dict(data)
        payload["meta"] = copy.deepcopy(data["meta"])
        payload["meta"]["point"].update(point_updates)
        return payload
    point = data["meta"]["point"]
    shear = {f"LSST_M{i}": point[f"LSST_M{i}"] + 0.01 for i in range(1, 6)}
    cases = {
        "lens_bias_1pct": (changed(LSST_B1_1=point["LSST_B1_1"]*1.01), dict(settings)),
        "limber_only_clustering": (data, {**settings, "clustering_limber_only": True}),
        "shear_or_ia_1pct": (changed(**shear), dict(settings)),
        "shear_bin1_1pct": (changed(LSST_M1=point["LSST_M1"] + 0.01), dict(settings)),
    }
    if model == "TATT":
        cases["tatt_a2_bta_or_bb"] = (changed(LSST_A2_1=0., LSST_BTA_1=0.),
                                         dict(settings))
    return cases
