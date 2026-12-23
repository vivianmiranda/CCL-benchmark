"""Score Roman-Real vectors and correction differences on the frozen mask."""

import argparse
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from score import load, quadratic


def file_record(path):
    return {"file": path.name, "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}


def score(reference, candidate, mask, precision, probes):
    if reference.shape != mask.shape or candidate.shape != mask.shape:
        raise ValueError("Data vector does not match the full Roman-Real mask")
    delta = (candidate-reference)[mask]
    return {"3x2pt": quadratic(delta, precision), **{
        key: quadratic(np.where(probes == key, delta, 0.), precision)
        for key in ("shear", "gammat", "wtheta")}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cocoa", type=Path)
    parser.add_argument("ccl", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--high-cocoa", type=Path)
    parser.add_argument("--refined-ccl", type=Path)
    args = parser.parse_args()
    co, ccl = load(args.cocoa), load(args.ccl)
    files = {key: file_record(path) for key, path in (("cocoa", args.cocoa), ("ccl", args.ccl))}
    if ccl["meta"]["input_sha256"] != files["cocoa"]["sha256"]:
        raise ValueError("CCL input hash does not match the CoCoA archive")
    mask, precision = co["mask"].astype(bool), co["icov"]
    if precision.shape == (len(mask), len(mask)):
        precision = precision[np.ix_(mask, mask)]
    if precision.shape != (mask.sum(), mask.sum()):
        raise ValueError("Precision does not match the Roman-Real mask")
    if not np.isfinite(precision).all() or not np.allclose(precision, precision.T):
        raise ValueError("Precision matrix is nonfinite or asymmetric")
    probes = np.repeat(["shear", "gammat", "wtheta"], co["sizes"])[mask]

    def compare(a, b):
        return score(a, b, mask, precision, probes)

    co_nonlimber = co["dv"]-co["limber_dv"]
    matched_nonlimber = ccl["matched_dv"]-ccl["limber_dv"]
    native_nonlimber = ccl["native_dv"]-ccl["limber_dv"]
    comparisons = dict(matched=compare(co["dv"], ccl["matched_dv"]),
        native=compare(co["dv"], ccl["native_dv"]),
        limber=compare(co["limber_dv"], ccl["limber_dv"]),
        matched_vs_native=compare(ccl["matched_dv"], ccl["native_dv"]),
        matched_nonlimber_correction_residual=compare(co_nonlimber, matched_nonlimber),
        native_nonlimber_correction_residual=compare(co_nonlimber, native_nonlimber))
    if args.high_cocoa is not None:
        high_co = load(args.high_cocoa)
        files["high_cocoa"] = file_record(args.high_cocoa)
        inputs = ("point", "pars", "ia")
        layout = ("mask", "icov", "theta_edges_deg", "ss_pairs", "gs_pairs", "sizes")
        if (any(high_co["meta"][field] != co["meta"][field] for field in inputs) or
            any(not np.array_equal(high_co[field], co[field]) for field in layout)):
            raise ValueError("CoCoA convergence control differs in parameter point, layout or covariance")
        comparisons["cocoa_refinement"] = compare(co["dv"], high_co["dv"])
        comparisons["matched_vs_high_cocoa"] = compare(high_co["dv"], ccl["matched_dv"])
    if args.refined_ccl is not None:
        high_ccl = load(args.refined_ccl)
        files["refined_ccl"] = file_record(args.refined_ccl)
        if high_ccl["meta"]["input_sha256"] != files["cocoa"]["sha256"]:
            raise ValueError("CCL refinement needs the same CoCoA input hash")
        comparisons["ccl_refinement"] = compare(ccl["matched_dv"], high_ccl["matched_dv"])
        comparisons["refined_ccl_vs_cocoa"] = compare(co["dv"], high_ccl["matched_dv"])

    gs_row, = np.flatnonzero(np.all(co["gs_pairs"] == (7, 2), axis=1))
    start = co["sizes"][0]+gs_row*int(co["ntheta"])
    pair_mask = np.zeros_like(mask)
    pair_mask[start:start+int(co["ntheta"])] = mask[start:start+int(co["ntheta"])]
    pair_delta = np.where(pair_mask, ccl["matched_dv"]-co["dv"], 0.)
    old_pair = dict(pair=[8, 3], retained_bins=int(pair_mask.sum()),
        max_abs_co=float(np.max(np.abs(co["dv"][pair_mask]))),
        max_abs_ccl_matched=float(np.max(np.abs(ccl["matched_dv"][pair_mask]))),
        max_abs_ccl_native=float(np.max(np.abs(ccl["native_dv"][pair_mask]))),
        matched_pair_only_delta_chi2=quadratic(pair_delta[mask], precision))
    report = dict(project="roman_real", retained_points=int(mask.sum()), full_points=len(mask),
        per_probe_retained_points={key: int((probes == key).sum()) for key in np.unique(probes)},
        metric="delta.T @ C_masked^-1 @ delta; per-probe values zero other residuals",
        files=files, co_metadata=co["meta"], ccl_metadata={
            key: val for key, val in ccl["meta"].items() if key != "input_meta"},
        october_failed_pair=old_pair, comparisons=comparisons)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2)+"\n")
    print(json.dumps(comparisons, indent=2))


if __name__ == "__main__":
    main()
