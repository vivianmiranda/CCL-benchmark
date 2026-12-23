"""Score saved full operator checks against the exact shared survey covariance."""
import argparse
import json
from pathlib import Path

import numpy as np
from cclbench.run import (_atomic_json, _covariance, _load_npz, code_identity,
                          implementation_identity, sha)

from cclbench.compare import score


def verify_scores(records):
    for model in ("nla", "tatt", "tatt_stress"):
        scores = records[model]
        for name in ("round_trip_dv", "refined_dv", "quadrature_change"):
            if not scores[name]["delta_chi2"] < .005:
                raise ValueError(f"{model} failed the {name} self-check")
    for name in ("dropped_bb_dv", "dropped_ell1_dv", "dropped_R_dv"):
        if not records["tatt_stress"][name]["delta_chi2"] >= .2:
            raise ValueError(f"TATT stress point failed to detect {name}")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("covariance", type=Path)
    parser.add_argument("--runs", type=Path, required=True)
    args = parser.parse_args(argv)
    cov = _covariance(args.covariance)
    if (str(cov["mean_settings_key"]) != "fisher" or int(cov["mean_lmax"]) != 100000
            or np.sum(cov["mask"]) != 959 or "probe" not in cov):
        raise ValueError("Expected the LSST Y1 fisher covariance and 959-entry mask")
    c = dict(cov=cov["covariance"], mask=cov["mask"],
             theta_edges_deg=cov["theta_edges_arcmin"]/60)
    records = {}
    for model in ("nla", "tatt", "tatt_stress"):
        vectors = _load_npz(args.runs / f"full_round_trip_{model}.npz")
        contract = vectors.pop("contract")
        if contract != dict(model=model.split("_")[0].upper(), stress=model=="tatt_stress",
                            lmax=int(cov["mean_lmax"]), nquad=[64, 128], accuracy="fisher",
                            package=code_identity("pip"),
                            implementation=implementation_identity("survey.py", "cosmolike_side.py", "compare.py")):
            raise ValueError(f"Unexpected run settings or code for {model}")
        records[model] = {}
        for kind in vectors.keys() - {"dv"}:
            records[model][kind] = score(dict(dv=vectors["dv"]),
                                          dict(dv=vectors[kind]), c)
        records[model]["quadrature_change"] = score(
            dict(dv=vectors["round_trip_dv"]), dict(dv=vectors["refined_dv"]), c)
    _atomic_json(args.runs / "round_trip_scores.json",
                 dict(covariance_sha256=sha(args.covariance), scores=records))
    verify_scores(records)
    print(json.dumps({name: {kind: row["delta_chi2"] for kind, row in cases.items()}
                      for name, cases in records.items()}, indent=2))


if __name__ == "__main__":
    main()
