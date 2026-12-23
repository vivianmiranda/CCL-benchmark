"""Opt-in scientific integration check; run serially in the pip environment."""
import json
from pathlib import Path
import argparse

import numpy as np
import cosmolike_core as cl
from cclbench import survey
from cclbench.run import _atomic_npz, code_identity, implementation_identity

from cclbench.cosmolike_side import evaluate
from cclbench.compare import shared_transform


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runs", type=Path, required=True)
    parser.add_argument("--tatt-stress", action="store_true")
    args = parser.parse_args()
    point = dict(survey.COSMOLOGY, w0pwa=survey.COSMOLOGY["w"],
                 A1=survey.NLA[0], eta1=survey.NLA[1])
    for i, b in enumerate(survey.BIAS, 1):
        point[f"b1_{i}"] = float(b)
        point[f"dz_l_{i}"] = 0.
        point[f"dz_s_{i}"] = 0.
        point[f"m_{i}"] = 0.
    acc = cl.accuracy_settings("fisher")
    cosmology = dict(survey.COSMOLOGY)
    cosmology["w0pwa"] = cosmology["w"] + cosmology.pop("wa")
    run = cl.run_camb(**cosmology, tau=.0697186, settings="fisher",
                      kmax=acc.effective_kmax)
    print("CAMB", run.sigma8, "table nodes",
          len(run.tables["z_2D"]), len(run.tables["log10k_2D"]), flush=True)
    lens, source = survey.catalogs()
    records = {}
    stress = args.tatt_stress
    for model in (("TATT",) if stress else ("NLA", "TATT")):
        if model == "TATT":
            point.update(A2=-1.36 if stress else .05,
                         eta2=-2.5 if stress else -1.51541,
                         BTA=1. if stress else .05)
        print("starting", model, flush=True)
        result = evaluate(point, run, model=model, accuracy="fisher",
            theta_edges_arcmin=np.geomspace(2.5, 900., 27), nquad=64,
            n_threads=1, lens_catalog=lens, source_catalog=source)
        assert len(result["ell"]) == acc.lmax-1
        assert result["ell"][0] == 1 and result["ell"][-1] == acc.lmax-1
        delta = result["round_trip_dv"] - result["dv"]
        raw = result["calibrated_spectra"]
        no_bb = {**raw, "bb": np.zeros_like(raw["bb"])}
        no_ell1 = {**raw, "gg": raw["gg"].copy()}
        no_ell1["gg"][:, 0] = 0.
        no_r = {key: value.copy() for key, value in raw.items()}
        ell = result["ell"]
        spin = np.sqrt((ell[1:]-1)*(ell[1:]+2)/(ell[1:]*(ell[1:]+1)))
        no_r["ee"][:, 1:] /= spin**2
        no_r["bb"][:, 1:] /= spin**2
        no_r["gs"][:, 1:] /= spin
        refined = cl.raw.covariance_realspace_operator(
            np.deg2rad(result["theta_edges_deg"]), acc.lmax-1, 128)
        controls = dict(
            refined_dv=shared_transform(result["ell"], raw, refined),
            dropped_bb_dv=shared_transform(result["ell"], no_bb, result["operators"]),
            dropped_ell1_dv=shared_transform(result["ell"], no_ell1, result["operators"]),
            dropped_R_dv=shared_transform(result["ell"], no_r, result["operators"]),
        )
        control = {name.removesuffix("_dv")+"_l2": float(np.linalg.norm(value-result["dv"]))
                   for name, value in controls.items()}
        record = dict(model=model, lmax=acc.lmax, nquad=64,
            max_absolute=float(np.max(np.abs(delta))),
            relative_l2=float(np.linalg.norm(delta)/np.linalg.norm(result["dv"])),
            l2=float(np.linalg.norm(delta)), controls=control,
            bb_l2=float(np.linalg.norm(raw["bb"])),
            ell1_gg=result["gg"][:, 0].tolist())
        records[model] = record
        print(json.dumps(record), flush=True)
        suffix = "_stress" if stress else ""
        target = args.runs / f"full_round_trip_{model.lower()}{suffix}.npz"
        contract = dict(model=model, stress=stress, lmax=acc.lmax, nquad=[64, 128],
                        accuracy="fisher", package=code_identity("pip"),
                        implementation=implementation_identity("survey.py", "cosmolike_side.py", "compare.py"))
        _atomic_npz(target, dict(dv=result["dv"], round_trip_dv=result["round_trip_dv"],
                                 **controls), contract)
        del result, refined, raw, no_r, no_bb, no_ell1
    print(json.dumps(records), flush=True)


if __name__ == "__main__":
    main()
