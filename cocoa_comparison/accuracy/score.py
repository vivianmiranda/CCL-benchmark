"""Score saved vectors with the unchanged LSST Y1 mask and precision matrix.

The pass statistic is delta.T @ C_masked^-1 @ delta, not a difference of
likelihood chi-squared values. All retained entries must be finite. Fourier
residuals are diagnostics; a real-space covariance is never applied to C_ell.
"""
from __future__ import annotations
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np


def load(path):
    with np.load(path, allow_pickle=False) as z:
        result = dict(z)
    result["meta"] = json.loads(str(result["meta"]))
    return result


def metadata(data):
    m = data["meta"]
    return m.get("input_meta", m)


def quadratic(delta, precision):
    if not np.isfinite(delta).all():
        raise ValueError("A retained data-vector entry is nonfinite")
    value = float(delta @ precision @ delta)
    if not np.isfinite(value) or value < -1e-10:
        raise ValueError("Invalid covariance quadratic")
    return max(value, 0.)


def compare(reference, candidate, covariance):
    if metadata(reference)["point"] != metadata(candidate)["point"]:
        raise ValueError("The vectors have different parameter points")
    mask = covariance["mask"].astype(bool)
    precision = covariance["icov"]
    if precision.shape == (len(mask), len(mask)):
        precision = precision[np.ix_(mask, mask)]
    if precision.shape != (mask.sum(), mask.sum()):
        raise ValueError("Precision matrix does not match the fixed mask")
    if not np.isfinite(precision).all() or not np.allclose(precision, precision.T):
        raise ValueError("Invalid precision matrix")
    report = {"threshold": .2, "retained_points": int(mask.sum()),
              "metric": "(candidate-reference)^T C_masked^-1 (candidate-reference)",
              "real_space": None, "fourier": {}}
    if "dv" in candidate and "dv" in reference:
        if reference["dv"].shape != mask.shape or candidate["dv"].shape != mask.shape:
            raise ValueError("Data-vector layout differs from the full LSST Y1 layout")
        delta = (candidate["dv"]-reference["dv"])[mask]
        value = quadratic(delta, precision)
        ntheta = len(covariance["theta_edges_deg"])-1
        blocks = np.repeat(["xip"]*15+["xim"]*15+["gs"]*25+["gg"]*5, ntheta)[mask]
        report["real_space"] = {"delta_chi2": value, "passes": value < .2,
            "per_probe_zero_other_residuals": {
                key: quadratic(np.where(blocks == key, delta, 0.), precision)
                for key in ("xip", "xim", "gs", "gg")}}
    # Compare only the common ell domain. This diagnostic is not an acceptance
    # test: relative error near zero crossings is an unstable statistic.
    ell = reference["ell"]
    inside = (ell >= candidate["ell"][0]) & (ell <= candidate["ell"][-1])
    ell = ell[inside]
    for key in ("ee", "bb", "gs", "gg"):
        ref = reference[key][:, inside]
        trial = np.array([np.interp(np.log(ell), np.log(candidate["ell"]), row)
                          for row in candidate[key]])
        difference = trial-ref
        report["fourier"][key] = {"ell_min": float(ell[0]), "ell_max": float(ell[-1]),
            "samples": len(ell), "max_absolute_difference": float(np.max(np.abs(difference))),
            "per_pair_relative_l2": (np.linalg.norm(difference, axis=1)/
                np.maximum(np.linalg.norm(ref, axis=1), np.finfo(float).tiny)).tolist()}
    return report


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("reference", type=Path)
    p.add_argument("candidate", type=Path)
    p.add_argument("--covariance", type=Path, help="CoCoA input archive, defaults to reference")
    p.add_argument("--output", required=True, type=Path)
    p.add_argument("--require-pass", action="store_true")
    a = p.parse_args()
    covariance = a.covariance or a.reference
    report = compare(load(a.reference), load(a.candidate), load(covariance))
    report["files"] = {key: {"path": str(path.resolve()),
        "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}
        for key, path in (("reference", a.reference), ("candidate", a.candidate), ("covariance", covariance))}
    a.output.parent.mkdir(parents=True, exist_ok=True)
    a.output.write_text(json.dumps(report, indent=2)+"\n")
    print(json.dumps({"output": str(a.output), "real_space": report["real_space"]}), flush=True)
    if a.require_pass and (report["real_space"] is None or not report["real_space"]["passes"]):
        raise SystemExit("Required real-space delta chi2 < 0.2 was not met")


if __name__ == "__main__":
    main()
