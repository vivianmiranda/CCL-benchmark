"""Run the matched, native-FKEM and Limber CCL Roman-Real controls."""

import argparse
import hashlib
from importlib.metadata import version
import json
from pathlib import Path
import sys
import warnings

import numpy as np
import pyccl as ccl
from pyccl import nl_pt
from scipy.special import roots_legendre

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from ccl_model import calculator, ell_grid, load_data, provenance

DEFAULT_PK = "delta_matter:delta_matter"
PROFILES = {
    "baseline": dict(fkem_Nchi=2000, kernel_samples=1024, limber_epsrel=1e-5,
                     limber_rule=6, pt_nk_per_decade=160, pt_z_samples=301,
                     ell_log_samples=1500, correlation_samples=15000),
    "refined": dict(fkem_Nchi=4000, kernel_samples=2048, limber_epsrel=1e-6,
                    limber_rule=6, pt_nk_per_decade=320, pt_z_samples=601,
                    ell_log_samples=3000, correlation_samples=30000),
}


def pt_spectra(cosmo, point, settings, ratio, zmax):
    """TATT matter-I, E, B and the galaxy-I loop correction."""
    z = np.linspace(0, max(6., zmax), settings["pt_z_samples"])
    a1 = ratio*point["roman_A1_1"]*((1+z)/1.62)**point["roman_A1_2"]
    a2 = ratio*point["roman_A2_1"]*((1+z)/1.62)**point["roman_A2_2"]
    c1, cd, c2 = nl_pt.translate_IA_norm(
        cosmo, z=z, a1=a1, a1delta=point["roman_BTA_1"]*a1, a2=a2, Om_m2_for_c2=False)
    ia = nl_pt.PTIntrinsicAlignmentTracer(c1=(z, c1), cdelta=(z, cd), c2=(z, c2))
    matter = nl_pt.PTMatterTracer()
    pt = nl_pt.EulerianPTCalculator(with_NC=False, with_IA=True, with_matter_1loop=False,
        cosmo=cosmo, log10k_min=-5, log10k_max=2.3,
        nk_per_decade=settings["pt_nk_per_decade"], a_arr=1/(1+z[::-1]),
        low_extrap=-6, high_extrap=3, pad_factor=1.,
        P_window=np.array([.2, .2]), C_window=.65, b1_pk_kind="nonlinear")
    at, lk, pcd = pt.get_pk2d_template("m:cdelta").get_spline_arrays()
    _, _, pc2 = pt.get_pk2d_template("m:c2").get_spline_arrays()
    pk_extra = ccl.Pk2D(a_arr=at, lk_arr=lk, is_logp=False,
        pk_arr=np.interp(1/at-1, z, cd)[:, None]*pcd +
               np.interp(1/at-1, z, c2)[:, None]*pc2)
    return (pt.get_biased_pk2d(matter, tracer2=ia),
            pt.get_biased_pk2d(ia, tracer2=ia),
            pt.get_biased_pk2d(ia, tracer2=ia, return_ia_bb=True), pk_extra)


def finite_ng(spectrum, edges):
    """Full-sky NG sum for integer multipoles starting at ell=2.

    Average P_l^2(cos theta) over each bin by Gauss-Legendre quadrature.
    The associated Legendre function with m=2 is a degree-l polynomial
    in x=cos(theta), so the chosen rule integrates it exactly in exact
    arithmetic. The angular weight is the same as in PR #1296's NG sum.
    """
    if len(spectrum) == 0:
        return np.zeros(len(edges)-1)
    max_ell = len(spectrum)+1
    nodes, weights = roots_legendre(max_ell//2+1)
    x_edges = np.cos(np.deg2rad(edges))
    mid = (x_edges[:-1]+x_edges[1:])/2
    radius = (x_edges[:-1]-x_edges[1:])/2
    x = mid[:, None]+radius[:, None]*nodes
    p_prev = np.zeros_like(x)  # P_1^2
    p_cur = 3*(1-x)*(1+x)     # P_2^2
    summed = np.zeros_like(x)
    for ell, cl in enumerate(spectrum, start=2):
        summed += (2*ell+1)/(ell*(ell+1))*cl*p_cur
        p_prev, p_cur = p_cur, ((2*ell+1)*x*p_cur-(ell+2)*p_prev)/(ell-1)
    return (summed @ weights)/(8*np.pi)


def validate_finite_ng(data, ell, regular_cl):
    edges = data["theta_edges_deg"]
    cut = 400
    use = ell <= cut
    if not np.array_equal(ell[use], np.arange(2, cut+1)) or regular_cl[use][-2:].prod() <= 0:
        raise ValueError("Validation needs contiguous ell and a regular NG spectrum")
    old_lmax = ccl.spline_params.ELL_MAX_CORR
    ccl.spline_params.ELL_MAX_CORR = float(cut)
    try:
        pr = ccl.correlation(calculator(data), ell=ell[use], C_ell=regular_cl[use],
            theta=edges[:-1], theta_max=edges[1:], type="NG", method="legendre")
    finally:
        ccl.spline_params.ELL_MAX_CORR = old_lmax
    # PR #1296 sums through ELL_MAX_CORR-1; NG's ell=1 term vanishes.
    direct = finite_ng(regular_cl[ell < cut], edges)
    relative_l2 = float(np.linalg.norm(pr-direct)/np.linalg.norm(pr))

    # P_2^2=3(1-x^2), averaged analytically using a stable difference.
    s = 2*np.sin(np.deg2rad(edges)/2)**2
    s_lo, s_hi = s[:-1], s[1:]
    average_p2 = 3*(s_lo+s_hi)-(s_lo**2+s_lo*s_hi+s_hi**2)
    analytic = 5/(6*4*np.pi)*average_p2
    analytic_max_relative = float(np.max(np.abs(finite_ng([1.], edges)/analytic-1)))
    if relative_l2 > 1e-6 or analytic_max_relative > 1e-8:
        raise ValueError(f"Finite NG transform validation failed: {relative_l2}, {analytic_max_relative}")
    return dict(regular_pair=[1, 1], ell_max_corr=cut, regular_pr_relative_l2=relative_l2,
                pure_quadrupole_max_relative_error=analytic_max_relative)


def transform(cosmo, data, ell, spectra, label, shared_shear=None):
    edges = data["theta_edges_deg"]
    mask = data["mask"].reshape(-1, len(edges)-1)
    ee, bb = spectra["ee"], spectra["bb"]
    rows = [("GG+", c) for c in ee+bb]+[("GG-", c) for c in ee-bb]
    rows += [("NG", c) for c in spectra["gs"]]+[("NN", c) for c in spectra["gg"]]
    if len(rows) != len(mask):
        raise ValueError("Spectra do not match the Roman-Real data-vector layout")
    dv = np.zeros(mask.shape)
    start_row = 0
    if shared_shear is not None:
        start_row = 2*len(ee)
        dv[:start_row] = shared_shear.reshape(start_row, -1)
    fallbacks = []
    for row, (kind, cl) in enumerate(rows[start_row:], start=start_row):
        if not mask[row].any():
            continue
        if kind == "NG" and np.all(cl[-2:] == 0):
            support = np.flatnonzero(cl)
            stop = int(support[-1]+1) if len(support) else 0
            if not np.array_equal(ell[:stop], np.arange(2, stop+2)):
                raise ValueError("Nonzero NG spectrum lacks contiguous integer sampling")
            dv[row] = finite_ng(cl[:stop], edges)
            pair = data["gs_pairs"][row-2*len(ee)]+1
            fallbacks.append(dict(pair=pair.tolist(), last_nonzero_ell=stop+1 if stop else None,
                                  retained_bins=int(mask[row].sum())))
        else:
            dv[row] = ccl.correlation(cosmo, ell=ell, C_ell=cl, theta=edges[:-1],
                theta_max=edges[1:], type=kind, method="legendre")
    if not np.isfinite(dv[mask]).all():
        raise ValueError(f"Nonfinite retained correlation in {label}")
    return dv.ravel(), fallbacks


def evaluate(data, settings, matched_only=False):
    ccl.gsl_params.INTEGRATION_EPSREL = settings["limber_epsrel"]
    ccl.gsl_params.INTEGRATION_LIMBER_EPSREL = settings["limber_epsrel"]
    ccl.gsl_params.INTEGRATION_LIMBER_GAUSS_KRONROD_POINTS = settings["limber_rule"]
    ccl.spline_params.ELL_MAX_CORR = float(settings["ell_max"])
    ccl.spline_params.N_ELL_CORR = settings["correlation_samples"]
    ell = ell_grid(settings)
    cosmo = calculator(data)
    z = data["nz_z"]
    point = data["meta"]["point"]
    ratio = 0.01389/(5e-14*ccl.physical_constants.RHO_CRITICAL)
    a1 = ratio*point["roman_A1_1"]*((1+z)/1.62)**point["roman_A1_2"]
    kernel = {"n_samples": settings["kernel_samples"]}
    src = [ccl.WeakLensingTracer(cosmo, dndz=(z, n), ia_bias=(z, a1),
                               use_A_ia=True, **kernel) for n in data["nz_source"]]
    bias = [np.full_like(z, point[f"roman_B1_{i+1}"]) for i in range(len(data["nz_lens"]))]
    lens = {rsd: [ccl.NumberCountsTracer(cosmo, dndz=(z, n), has_rsd=rsd,
                  bias=(z, b), **kernel) for n, b in zip(data["nz_lens"], bias)]
            for rsd in (False, True)}

    def limber(t1, t2, pk=DEFAULT_PK):
        return ccl.angular_cl(cosmo, t1, t2, ell, p_of_k_a=pk, l_limber=-1,
                              limber_integration_method=settings["limber_method"])

    if data["meta"]["ia"] == "tatt":
        wl = [ccl.WeakLensingTracer(cosmo, dndz=(z, n), **kernel) for n in data["nz_source"]]
        ia = [ccl.WeakLensingTracer(cosmo, dndz=(z, n), has_shear=False,
              ia_bias=(z, np.ones_like(z)), use_A_ia=False, **kernel) for n in data["nz_source"]]
        mi, ii, ia_bb, pk_extra = pt_spectra(cosmo, point, settings, ratio, z[-1])
        ee = np.array([limber(wl[i], wl[j])+limber(wl[i], ia[j], mi)+
                       limber(ia[i], wl[j], mi)+limber(ia[i], ia[j], ii)
                       for i, j in data["ss_pairs"]])
        bb = np.array([limber(ia[i], ia[j], ia_bb) for i, j in data["ss_pairs"]])
    else:
        ia = pk_extra = None
        ee = np.array([limber(src[i], src[j]) for i, j in data["ss_pairs"]])
        bb = np.zeros_like(ee)
    print("Roman shear spectra ready", flush=True)

    # The production real-space vector includes every integer ell below
    # CoCoA's cap. Its separate Fourier interpolation stops one earlier.
    cutoff = int(data["meta"]["likelihood"]["lmax_nonlimber"])-1
    low = ell <= cutoff
    k = data["k_pk"]
    a = data["a_pk"][data["a_pk"] >= data["a_growth"][0]]
    d = ccl.growth_factor(cosmo, a)
    plin = cosmo.get_linear_power()
    pivots = []
    for ap in 1/(1+data["lens_zmean"]):
        p0 = plin(k, ap, cosmo)/ccl.growth_factor(cosmo, ap)**2
        pivots.append(ccl.Pk2D(a_arr=a, lk_arr=np.log(k), is_logp=True,
                             pk_arr=np.log(d[:, None]**2*p0[None, :])))
    nonlinear = cosmo.get_nonlin_power()
    labels = ["matched"] if matched_only else ["matched", "native", "limber"]
    spectra = {key: dict(ee=ee, bb=bb, gs=[], gg=[]) for key in labels}

    def models(t1, t2, i, extra=0.):
        base = limber(t1, t2)+extra
        results = {"limber": base}
        if not np.isfinite(base).all():
            raise ValueError("Nonfinite CCL Limber spectrum")
        extra = np.broadcast_to(extra, base.shape)
        for name, linear, nonlin in (("matched", pivots[i], nonlinear),
                                    ("native", DEFAULT_PK, DEFAULT_PK)):
            if name not in labels:
                continue
            values, metadata = ccl.angular_cl(cosmo, t1, t2, ell[low], l_limber=cutoff,
                p_of_k_a=nonlin, p_of_k_a_lin=linear, fkem_Nchi=settings["fkem_Nchi"],
                fkem_chi_min=settings["fkem_chi_min"],
                limber_integration_method=settings["limber_method"], return_meta=True)
            if metadata["l_limber"] != cutoff or values.shape != ell[low].shape:
                raise ValueError(f"Unexpected {name} FKEM switch: {metadata}")
            result = base.copy()
            result[low] = values+extra[low]
            if not np.isfinite(result).all():
                raise ValueError(f"Nonfinite {name} FKEM spectrum")
            results[name] = result
        return results

    for row, (i, j) in enumerate(data["gs_pairs"], start=1):
        extra = 0. if pk_extra is None else limber(lens[False][i], ia[j], pk_extra)
        results = models(lens[False][i], src[j], i, extra)
        for label in labels:
            spectra[label]["gs"].append(results[label])
        if row % 10 == 0 or row == len(data["gs_pairs"]):
            print(f"Roman galaxy-shear spectra {row}/{len(data['gs_pairs'])}", flush=True)
    for i, tracer in enumerate(lens[True]):
        results = models(tracer, tracer, i)
        for label in labels:
            spectra[label]["gg"].append(results[label])
    print("Roman clustering spectra ready", flush=True)

    payload = dict(ell=ell, ee=ee, bb=bb)
    fallbacks = {}
    shared_shear = None
    for label, s in spectra.items():
        s["gs"], s["gg"] = np.array(s["gs"]), np.array(s["gg"])
        dv, fallbacks[label] = transform(cosmo, data, ell, s, label, shared_shear)
        shared_shear = dv[:data["sizes"][0]]
        payload[f"{label}_dv"] = dv
        payload[f"{label}_gs"], payload[f"{label}_gg"] = s["gs"], s["gg"]
    validation = None
    if any(fallbacks.values()):
        validation = validate_finite_ng(data, ell, spectra["matched"]["gs"][0])
    return payload, dict(l_limber=cutoff, zero_tail_transforms=fallbacks,
                         finite_ng_validation=validation,
                         lens_pivot_redshifts=data["lens_zmean"].tolist(),
                         fk_reference={"matched": "separable P_lin(k,z) anchored at each native lens zmean",
                                       "native": "shared CAMB P_lin(k,z)"},
                         rsd={"clustering": True, "gammat": False})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--profile", choices=list(PROFILES), default="baseline")
    parser.add_argument("--matched-only", action="store_true")
    args = parser.parse_args()
    warnings.filterwarnings("error", message=".*Defaulting to Limber.*", category=ccl.CCLWarning)
    prov = provenance()
    if prov["openmp_max_threads"] != 1:
        parser.error("Run the October refresh with OMP_NUM_THREADS=1")
    data = load_data(args.inputs)
    if data["meta"]["ia"] == "tatt":
        prov["fast_pt_version"] = version("fast-pt")
    settings = dict(PROFILES[args.profile], ell_max=int(data["meta"]["likelihood"]["lmax"]),
                    fkem_chi_min=1e-6, limber_method="qag_quad")
    output, diagnostics = evaluate(data, settings, matched_only=args.matched_only)
    input_sha256 = hashlib.sha256(args.inputs.read_bytes()).hexdigest()
    meta = dict(provenance=prov, settings=settings, diagnostics=diagnostics,
                input=args.inputs.name, input_sha256=input_sha256, input_meta=data["meta"],
                profile=args.profile)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(args.output, **output, meta=json.dumps(meta))
    print(f"Saved {args.output}. Transform diagnostics: {json.dumps(diagnostics)}", flush=True)


if __name__ == "__main__":
    main()
