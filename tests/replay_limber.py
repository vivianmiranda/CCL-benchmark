"""Compare one archived Limber point with a fresh opt-in Limber evaluation."""

import argparse
import json
from pathlib import Path

import numpy as np

from cclbench.compare import score
from cclbench.cosmolike_side import evaluate
from cclbench.run import _covariance, _load_npz, _point, bank_path, fingerprint, pip_path, sha


def main():
    import cosmolike_core as cl

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runs", required=True, type=Path)
    parser.add_argument("--covariance", required=True, type=Path)
    parser.add_argument("--model", choices=("NLA", "TATT"), default="NLA")
    parser.add_argument("--index", type=int, default=0)
    parser.add_argument("--accuracy", choices=("mcmc", "post"), default="mcmc")
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()
    model, index = args.model, args.index
    point = _point(args.runs, model, "focused", index)
    path = pip_path(args.runs, model, "focused", index, args.accuracy)
    old = _load_npz(path)
    expected = dict(stage="pip", model=model, bank="focused", index=index,
                    accuracy=args.accuracy, point=fingerprint(point),
                    bank_sha256=sha(bank_path(args.runs, model)),
                    covariance_sha256=sha(args.covariance))
    if any(old["contract"].get(k) != v for k, v in expected.items()):
        raise ValueError("Archive does not match this point, bank or covariance")
    if old["meta"]["likelihood"].get("adopt_limber_ss", 1) != 1:
        raise ValueError("Expected a historical Limber prediction")
    cov = _covariance(args.covariance)
    if not np.array_equal(old["mask"], cov["mask"]):
        raise ValueError("Historical mask differs from the supplied covariance")
    fields = ("omegam", "omegab", "H0", "ns", "As_1e9", "w", "w0pwa", "mnu")
    run = cl.run_camb(**{name: point[name] for name in fields}, settings=args.accuracy,
                      tau=.0697186, kmax=cl.accuracy_settings(args.accuracy).effective_kmax)
    fresh = evaluate(point, run, model=model, accuracy=args.accuracy,
                     n_threads=args.threads, shear_mode="historical_limber",
                     include_operators=False, include_spectra=False)
    if fresh["meta"]["point"] != old["meta"]["point"]:
        raise ValueError("Effective nuisance parameters changed")
    result = score(old, fresh, dict(cov=cov["covariance"], mask=cov["mask"],
                                   theta_edges_deg=cov["theta_edges_arcmin"]/60))
    identical = (old["dv"].dtype == fresh["dv"].dtype
                 and old["dv"].shape == fresh["dv"].shape
                 and old["dv"].tobytes() == fresh["dv"].tobytes())
    print(json.dumps(dict(archive_sha256=sha(path), bitwise_equal=identical, **result)))
    if not identical:
        raise ValueError("Historical Limber prediction changed")


if __name__ == "__main__":
    main()
