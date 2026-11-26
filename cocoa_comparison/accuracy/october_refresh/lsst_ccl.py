"""Run held-fixed FKEM and all-Limber comparisons on a fresh LSST Y1 export.

The CCL runs share n(z), background, growth, power, quadrature, projection
sampling, transform, mask, and parameter point. Only the galaxy projection
changes between matched, native, and all-Limber variants.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import sys
import warnings

import numpy as np

ACCURACY = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ACCURACY))
from ccl_model import EXTRA_SETTINGS, calculator, ccl, ell_grid, evaluate, load_data, provenance, transform
from score import compare, quadratic

PROBES = ("xip", "xim", "gs", "gg")
SPECTRA = ("ee", "bb", "gs", "gg")


def galaxy_projections(cosmo, data, settings, ell, matched, cached=None):
    """Build the three galaxy projections, sharing all multipoles above the switch."""
    point = data["meta"]["point"]
    z = data["nz_z"]
    kernel = {"n_samples": settings["kernel_samples"]}
    c1_ratio = .01389/(5e-14*ccl.physical_constants.RHO_CRITICAL)
    a1 = c1_ratio*point["LSST_A1_1"]*((1+z)/1.62)**point["LSST_A1_2"]
    source = [ccl.WeakLensingTracer(cosmo, dndz=(z, n), ia_bias=(z, a1),
                                  use_A_ia=True, **kernel) for n in data["nz_source"]]
    lenses = {}
    for rsd in (True, False):
        lenses[rsd] = [ccl.NumberCountsTracer(cosmo, dndz=(z, n), has_rsd=rsd,
                      bias=(z, np.full_like(z, point[f"LSST_B1_{i+1}"])), **kernel)
                      for i, n in enumerate(data["nz_lens"])]
    real_switch = int(data["meta"]["likelihood"]["lmax_nonlimber"]) - 1
    fourier_switch = real_switch-1
    edge = np.flatnonzero(ell == real_switch).item()
    low_mask = ell <= real_switch
    if cached is not None:
        low_mask &= ell >= fourier_switch
    low = ell[low_mask]
    linear = cosmo.get_linear_power()
    nonlinear = cosmo.get_nonlin_power()
    k = data["k_pk"]
    a = data["a_pk"][data["a_pk"] >= data["a_growth"][0]]
    growth = ccl.growth_factor(cosmo, a)
    anchored = []
    for z_mean in data["lens_zmean"]:
        pivot = 1/(1+z_mean)
        power = linear(k, pivot, cosmo)/ccl.growth_factor(cosmo, pivot)**2
        anchored.append(ccl.Pk2D(a_arr=a, lk_arr=np.log(k),
                        pk_arr=np.log(growth[:, None]**2*power[None, :]), is_logp=True))

    def project(t1, t2, multipoles, pk_linear=None):
        l_limber = -1 if pk_linear is None else real_switch
        values, projection = ccl.angular_cl(cosmo, t1, t2, multipoles, p_of_k_a=nonlinear,
            limber_integration_method=settings["limber_method"],
            l_limber=l_limber, p_of_k_a_lin=pk_linear, return_meta=True,
            fkem_Nchi=settings["fkem_Nchi"], fkem_chi_min=settings["fkem_chi_min"])
        if projection["l_limber"] != l_limber or values.shape != multipoles.shape:
            raise ValueError(f"Unexpected CCL projection: {projection}, {values.shape}")
        return values

    pairs = {"gg": [(i, t, t) for i, t in enumerate(lenses[True])],
             "gs": [(i, lenses[False][i], source[j]) for i, j in data["gs_pairs"]]}
    projections = {"matched": {}, "native": {}, "limber": {}} if cached is None else cached
    if cached is None and matched is None:
        ee = np.array([project(source[i], source[j], ell) for i, j in data["ss_pairs"]])
        for result in projections.values():
            result.update(ee=ee, bb=np.zeros_like(ee))
    elif matched is not None:
        for result in projections.values():
            result.update(ee=matched["ee"], bb=matched["bb"])

    boundary = {kind: {} for kind in projections}
    low_fourier = ell <= fourier_switch
    for probe, rows in pairs.items():
        base = np.array([project(t1, t2, low, anchored[i]) for i, t1, t2 in rows])
        native = np.array([project(t1, t2, low, linear) for _, t1, t2 in rows])
        limber = np.array([project(t1, t2, low) for _, t1, t2 in rows])
        controls = {"matched": base, "native": native, "limber": limber}
        if cached is None:
            if matched is None:
                grid = np.empty((len(rows), len(ell)))
                grid[:, low_fourier] = base[:, :-1]
                grid[:, edge] = limber[:, -1]
                high = ell > real_switch
                grid[:, high] = np.array([project(t1, t2, ell[high]) for _, t1, t2 in rows])
            else:
                grid = matched[probe]
                if probe == "gg" and not np.allclose(grid[:, low_fourier], base[:, :-1], rtol=1e-10, atol=0):
                    raise ValueError("The matched control did not reproduce the production CCL gg projection")
            for kind, control in controls.items():
                values = grid.copy()
                values[:, low_fourier] += (control-base)[:, :-1]
                projections[kind][probe] = values
        # TATT's Limber-only ggl extras are common to all three projections
        # and cancel in these differences. The native real-space projection
        # keeps one additional non-Limber multipole relative to the point API.
        for kind, control in controls.items():
            boundary[kind][probe] = projections[kind][probe][:, edge] + (control[:, -1]-limber[:, -1])
    return projections, fourier_switch, real_switch, boundary


def real_score(delta, covariance):
    mask = covariance["mask"].astype(bool)
    precision = covariance["icov"]
    if precision.shape == (len(mask), len(mask)):
        precision = precision[np.ix_(mask, mask)]
    if (mask.shape != delta.shape or mask.sum() != 959 or precision.shape != (959, 959)
            or not np.isfinite(precision).all() or not np.allclose(precision, precision.T)):
        raise ValueError("Invalid fixed M1 mask, vector layout, or precision")
    groups = np.repeat(["xip"]*15+["xim"]*15+["gs"]*25+["gg"]*5,
                       len(covariance["theta_edges_deg"])-1)[mask]
    delta = delta[mask]
    score = quadratic(delta, precision)
    return {"delta_chi2": score, "passes": score < .2,
            "per_probe_zero_other_residuals": {key: quadratic(np.where(groups == key, delta, 0.), precision)
                                               for key in PROBES},
            "combined_shear_zero_other_residuals": quadratic(
                np.where(np.isin(groups, ["xip", "xim"]), delta, 0.), precision)}


def all_limber(data):
    return {**data, **{key: data[key+"_limber"] for key in ("dv", "gs", "gg")}}


def file_record(path):
    return {"path": str(path.resolve()), "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="Fresh CoCoA hybrid and Limber export")
    parser.add_argument("output", type=Path, help="NPZ file for the CCL variants and paired residual vectors")
    parser.add_argument("--high-reference", type=Path, help="Optional CoCoA-only convergence reference")
    parser.add_argument("--reuse-fourier", action="store_true",
                        help="Reuse previously computed point spectra in output and recalculate real-space results")
    args = parser.parse_args()
    data = load_data(args.input)
    if data["meta"]["project"] != "lsst_y1" or data["meta"]["real_only"]:
        parser.error("Input must be a complete LSST Y1 October refresh export")
    point = data["meta"]["point"]
    expected_pars = {key: point[key] for key in ("H0", "omegam", "omegab", "ns", "mnu", "w")}
    expected_pars.update(As=point["As_1e9"]*1e-9, wa=point["w0pwa"]-point["w"])
    if any(data["meta"]["pars"][key] != value for key, value in expected_pars.items()):
        raise ValueError("Exported CoCoA cosmology differs from the intended physical point")
    settings = {**EXTRA_SETTINGS, **json.loads((ACCURACY/"profiles.json").read_text())["baseline"],
                **json.loads((ACCURACY/"matched.json").read_text())}
    ell = ell_grid(settings)
    if not np.array_equal(ell, data["ell"]):
        raise ValueError("CoCoA and CCL must use the same Fourier grid")
    prov = provenance()
    warnings.filterwarnings("error", message=".*Defaulting to Limber.*", category=ccl.CCLWarning)
    matched = None
    cached = None
    input_file = file_record(args.input)
    if args.reuse_fourier:
        cached_file = file_record(args.output)
        old = load_data(args.output)
        if old["meta"]["input"]["sha256"] != input_file["sha256"] or not np.array_equal(old["ell"], ell):
            raise ValueError("The cached point spectra have different inputs")
        if any(old["meta"]["shared_settings"][key] != value for key, value in settings.items()):
            raise ValueError("The cached point spectra have different numerical settings")
        cached = {kind: {key: old[f"{kind}_{key}"] for key in SPECTRA} for kind in ("matched", "native", "limber")}
        effective_settings = old["meta"]["shared_settings"]
    elif data["meta"]["ia"] == "tatt":
        matched = evaluate(data, settings, "fourier", ell=ell, progress=True)
        effective_settings = matched["settings"]
    else:
        effective_settings = {**settings, "ia_model": "NLA", "rsd_gg": True, "rsd_gs": False}
    if matched is None:
        ccl.gsl_params.INTEGRATION_EPSREL = settings["integration_epsrel"]
        ccl.gsl_params.INTEGRATION_LIMBER_EPSREL = settings["limber_epsrel"]
        ccl.gsl_params.INTEGRATION_LIMBER_GAUSS_KRONROD_POINTS = settings["limber_rule"]
        ccl.spline_params.DCHI_INTEGRATION = settings["dchi_integration"]
        ccl.spline_params.DLOGK_INTEGRATION = settings["dlogk_integration"]
        ccl.spline_params.ELL_MAX_CORR = float(settings["ell_max"])
        ccl.spline_params.N_ELL_CORR = settings["correlation_samples"]
    cosmo = calculator(data)
    projections, fourier_switch, real_switch, boundary = galaxy_projections(cosmo, data, settings, ell, matched, cached)
    meta = dict(input_meta=data["meta"], provenance=prov, shared_settings=effective_settings,
                cocoa_evaluation_scope="Fixed-point theory via Cobaya loglikes, without a sampling prior",
                verified_cosmology=expected_pars,
                projections={"matched": {"linear_reference": "lens_pivot", "l_limber": fourier_switch,
                                         "real_space_l_limber": real_switch},
                             "native": {"linear_reference": "native", "l_limber": fourier_switch,
                                        "real_space_l_limber": real_switch},
                             "limber": {"linear_reference": None, "l_limber": -1, "real_space_l_limber": -1}},
                command=[sys.executable, str(Path(__file__).resolve()), *sys.argv[1:]],
                input=input_file)
    if cached is not None:
        meta["cached_point_spectra"] = {"previous_archive_sha256": cached_file["sha256"],
                                        "original_command": old["meta"]["command"]}
    edge = np.flatnonzero(ell == real_switch).item()
    for key, spectra in projections.items():
        for probe in SPECTRA:
            if not np.isfinite(spectra[probe]).all():
                raise ValueError(f"Nonfinite {key} {probe} prediction")
        real_spectra = {**spectra, "gs": spectra["gs"].copy(), "gg": spectra["gg"].copy()}
        for probe in ("gs", "gg"):
            real_spectra[probe][:, edge] = boundary[key][probe]
        spectra.update(dv=transform(cosmo, data, ell, real_spectra), ell=ell, meta=meta)
        print(f"CCL {key} projection and real-space vector ready", flush=True)

    cocoa_limber = all_limber(data)
    report = dict(meta=meta, retained_points=959, threshold=.2,
                  metric="delta.T @ precision @ delta on the fixed M1 mask")
    for key, reference in (("matched", data), ("native", data), ("limber", cocoa_limber)):
        candidate = projections[key]
        projection_score = compare(reference, candidate, data)
        projection_score["real_space"] = real_score(candidate["dv"]-reference["dv"], data)
        report[key+"_vs_cocoa"] = projection_score
    coa_correction = data["dv"]-cocoa_limber["dv"]
    payload = dict(ell=ell, cocoa_nonlimber_correction=coa_correction, real_switch_ell=real_switch)
    report["cocoa_nonlimber_correction"] = real_score(coa_correction, data)
    report["nonlimber_correction_mismatch"] = {}
    for key in ("matched", "native"):
        correction = projections[key]["dv"]-projections["limber"]["dv"]
        mismatch = correction-coa_correction
        payload[key+"_nonlimber_correction"] = correction
        payload[key+"_nonlimber_correction_mismatch"] = mismatch
        report["nonlimber_correction_mismatch"][key] = real_score(mismatch, data)
    report["native_vs_matched_ccl"] = real_score(projections["native"]["dv"]-projections["matched"]["dv"], data)

    if args.high_reference:
        high = load_data(args.high_reference)
        if high["meta"]["accuracy"] != "high":
            raise ValueError("The CoCoA convergence reference must use high accuracy")
        for key in ("point", "pars", "ia"):
            if data["meta"][key] != high["meta"][key]:
                raise ValueError(f"The CoCoA convergence reference has different {key}")
        for key in ("mask", "icov", "theta_edges_deg"):
            if not np.array_equal(data[key], high[key]):
                raise ValueError(f"The CoCoA convergence reference has different {key}")
        report["cocoa_frozen_vs_high"] = dict(file=file_record(args.high_reference),
            hybrid=real_score(data["dv"]-high["dv"], data),
            limber=real_score(data["dv_limber"]-high["dv_limber"], data))
        for key, ref in (("matched", "dv"), ("native", "dv"), ("limber", "dv_limber")):
            report[key+"_vs_high_cocoa"] = real_score(projections[key]["dv"]-high[ref], data)
    payload.update({f"{kind}_{field}": result[field] for kind, result in projections.items()
                    for field in (*SPECTRA, "dv")})
    payload.update({f"{kind}_{probe}_cl_at_real_switch": value for kind, probes in boundary.items()
                    for probe, value in probes.items()})
    args.output.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(args.output, **payload, meta=json.dumps(meta))
    args.output.with_suffix(".json").write_text(json.dumps(report, indent=2)+"\n")
    print(f"Saved {args.output} and {args.output.with_suffix('.json')}", flush=True)


if __name__ == "__main__":
    main()
