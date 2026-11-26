"""Demonstrate the inconsistent CCL FKEM linear subtraction at fixed z=0.

No CoCoA projection is involved in this identity check. Both FKEM calls
have identical P(k,a=1), growth, tracers, FFTLog grids and nonlinear power.
Only their linear Limber subtraction differs. A consistent decomposition
subtracts the same separable approximation used by the exact projection.
"""
import argparse
import json
from pathlib import Path
import numpy as np
from ccl_model import calculator, ccl, load_data, provenance


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("input", type=Path)
    p.add_argument("--output", type=Path, required=True)
    a = p.parse_args()
    data = load_data(a.input)
    prov = provenance()
    ccl.gsl_params.INTEGRATION_LIMBER_EPSREL = 1e-7
    ccl.gsl_params.INTEGRATION_LIMBER_GAUSS_KRONROD_POINTS = 6
    cosmo = calculator(data)
    plin, pnl = cosmo.get_linear_power(), cosmo.get_nonlin_power()
    k = data["k_pk"]
    aa = data["a_pk"][data["a_pk"] >= data["a_growth"][0]]
    sep = ccl.Pk2D(a_arr=aa, lk_arr=np.log(k), is_logp=True,
        pk_arr=np.log(ccl.growth_factor(cosmo, aa)[:, None]**2*plin(k, 1., cosmo)[None, :]))
    z, point = data["nz_z"], data["meta"]["point"]
    bias = (z, np.full_like(z, point["LSST_B1_1"]))
    lens = ccl.NumberCountsTracer(cosmo, dndz=(z, data["nz_lens"][0]), bias=bias, has_rsd=True)
    lens_gs = ccl.NumberCountsTracer(cosmo, dndz=(z, data["nz_lens"][0]), bias=bias, has_rsd=False)
    src = ccl.WeakLensingTracer(cosmo, dndz=(z, data["nz_source"][4]), n_samples=1024)
    ell = np.array([2, 5, 10, 20, 50, 100, 150, 198.])
    report = dict(provenance=prov, input=str(a.input.resolve()), ell=ell.tolist(), pairs={})
    arrays = {}
    for label, t1, t2 in (("gg_lens1_rsd", lens, lens), ("gs_lens1_source5_no_ia", lens_gs, src)):
        native = ccl.angular_cl(cosmo, t1, t2, ell, p_of_k_a=pnl,
            p_of_k_a_lin=plin, l_limber=198, fkem_Nchi=2000)
        consistent = ccl.angular_cl(cosmo, t1, t2, ell, p_of_k_a=pnl,
            p_of_k_a_lin=sep, l_limber=198, fkem_Nchi=2000)
        lim_full = ccl.angular_cl(cosmo, t1, t2, ell, p_of_k_a=plin, l_limber=-1)
        lim_sep = ccl.angular_cl(cosmo, t1, t2, ell, p_of_k_a=sep, l_limber=-1)
        observed = native-consistent
        predicted = lim_sep-lim_full
        error = np.linalg.norm(observed-predicted)/np.linalg.norm(predicted)
        report["pairs"][label] = dict(
            observed_difference=observed.tolist(), predicted_limber_difference=predicted.tolist(),
            closure_relative_l2=float(error),
            spurious_contribution_percent_of_consistent=(100*predicted/consistent).tolist())
        arrays.update({label+"_native": native, label+"_consistent": consistent,
                       label+"_limber_full": lim_full, label+"_limber_separable": lim_sep})
        if error > 1e-6:
            raise AssertionError(f"FKEM subtraction identity did not close: {label} {error}")
    report["passed"] = True
    a.output.parent.mkdir(parents=True, exist_ok=True)
    a.output.write_text(json.dumps(report, indent=2)+"\n")
    np.savez_compressed(a.output.with_suffix(".npz"), ell=ell, **arrays)
    print(json.dumps({k: v["closure_relative_l2"] for k, v in report["pairs"].items()}))


if __name__ == "__main__":
    main()
