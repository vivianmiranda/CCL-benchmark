"""Advisory score of one saved LSST Y1 pair with the project M1 covariance.

The command scores a saved CosmoLike vector and the CCL vector built from it with
the covariance of the Cocoa lsst_y1 project, on the 959 entries that the M1 mask
keeps. It prints one JSON line: the total Delta chi2, the marginal Delta chi2 of
each probe and the SHA-256 of the five input files. It gives no pass or fail,
selects no setting and writes no file. The campaign does not run it, and the
synthetic covariance stays the covariance of every gate.

Arguments: synthetic is the synthetic covariance archive that the campaign read,
made at the fisher key; its covariance matrix is not used. cosmolike is a saved
pip vector made with that archive. ccl is the CCL vector built from that pip file,
not a negative control. --covariance is the ten-column CosmoCov text file, whose
covariance is the sum of columns 8 and 9 (counted from 0). --mask is the complete
indexed M1 mask; it must keep the same entries as the synthetic mask.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
from scipy import linalg

from . import survey
from .run import _covariance, _load_npz, _score_files, fingerprint, sha


def project_mask(path: Path, synthetic_mask: np.ndarray) -> np.ndarray:
    """Return the project M1 mask as booleans.

    The file must have 1560 rows of (index, 0 or 1), with the indices 0 to 1559 in
    order. It must keep 959 entries, the same entries as synthetic_mask. Otherwise
    the function raises ValueError.
    """
    rows = np.loadtxt(path, ndmin=2)
    n = len(synthetic_mask)
    if (rows.shape != (n, 2) or n != 1560 or
            not np.isfinite(rows).all() or
            not np.array_equal(rows[:, 0], np.arange(n)) or
            not np.isin(rows[:, 1], [0., 1.]).all()):
        raise ValueError("Expected the complete indexed LSST Y1 M1 0/1 mask")
    mask = rows[:, 1].astype(bool)
    if int(mask.sum()) != 959 or not np.array_equal(mask, synthetic_mask):
        raise ValueError("Project M1 mask differs from the canonical synthetic mask")
    return mask


def project_covariance(path: Path, mask: np.ndarray) -> np.ndarray:
    """Require full triangular coverage and identical reverse duplicates."""
    rows = np.loadtxt(path, ndmin=2)
    n = len(mask)
    if rows.shape[1] != 10 or len(rows) == 0 or not np.isfinite(rows).all():
        raise ValueError("Expected finite ten-column legacy covariance rows")
    ij = rows[:, :2]
    if (ij < 0).any() or (ij >= n).any() or not np.array_equal(ij, np.trunc(ij)):
        raise ValueError("Covariance indices must be integers within the full vector layout")
    i, j = ij.astype(np.int64).T
    a, b = np.minimum(i, j), np.maximum(i, j)
    slot = a * n - a * (a - 1) // 2 + b - a
    order = np.argsort(slot, kind="stable")
    sorted_slot = slot[order]
    first = np.r_[True, sorted_slot[1:] != sorted_slot[:-1]]
    starts = np.flatnonzero(first)
    count = n * (n + 1) // 2
    if not np.array_equal(sorted_slot[starts], np.arange(count)):
        raise ValueError("Incomplete covariance triangle")
    if (np.diff(np.r_[starts, len(order)]) > 2).any():
        raise ValueError("More than one symmetric duplicate for a covariance pair")
    repeat = np.flatnonzero(~first)
    left, right = order[repeat - 1], order[repeat]
    if (np.any(i[left] == j[left]) or
            not np.array_equal(i[left], j[right]) or
            not np.array_equal(j[left], i[right]) or
            not np.array_equal(rows[left, 8:10], rows[right, 8:10])):
        raise ValueError("Conflicting or non-symmetric duplicate covariance pair")
    values = rows[order[starts], 8] + rows[order[starts], 9]
    if not np.isfinite(values).all():
        raise ValueError("Nonfinite summed project covariance")
    selected = np.flatnonzero(mask)
    upper_row, upper_col = np.triu_indices(len(selected))
    x, y = selected[upper_row], selected[upper_col]
    selected_slot = x * n - x * (x - 1) // 2 + y - x
    retained = np.empty((len(selected), len(selected)), dtype=float)
    retained[upper_row, upper_col] = values[selected_slot]
    retained[upper_col, upper_row] = values[selected_slot]
    if not np.isfinite(retained).all():
        raise ValueError("Nonfinite retained project covariance")
    linalg.cholesky(retained, lower=True, check_finite=True)
    return retained


def matching_saved_point(synthetic: dict, pip_path: Path, ccl_path: Path) -> None:
    """Check the saved pip layout, point, and CCL input link before scoring."""
    pip = _load_npz(pip_path, fields=("dv", "mask", "theta_edges_deg",
                                      "ss_pairs", "gs_pairs", "meta_json"))
    ccl = _load_npz(ccl_path, fields=("dv",))
    pc, cc = pip["contract"], ccl["contract"]
    meta = pip["meta"]
    expected_ss = np.array([(i, j) for i in range(5) for j in range(i, 5)])
    expected_gs = np.array([(i, j) for i in range(5) for j in range(5)])
    if (pc.get("stage") != "pip" or cc.get("stage") != "ccl" or
            meta.get("model") != pc.get("model") or
            meta.get("likelihood", {}).get("accuracy") != pc.get("accuracy") or
            cc.get("control") is not None or
            cc.get("effective_point") != fingerprint(meta["point"]) or
            pc.get("covariance_sha256") != sha(synthetic["path"]) or
            pc.get("survey_sha256") != sha(Path(survey.__file__)) or
            cc.get("input_sha256") != sha(pip_path) or
            pip["dv"].shape != (1560,) or ccl["dv"].shape != (1560,) or
            not np.array_equal(pip["mask"], synthetic["mask"]) or
            pip["theta_edges_deg"].shape != (27,) or
            not np.isfinite(pip["theta_edges_deg"]).all() or
            not np.allclose(pip["theta_edges_deg"] * 60,
                            synthetic["theta_edges_arcmin"], rtol=1e-13, atol=1e-13) or
            not np.array_equal(pip["ss_pairs"], expected_ss) or
            not np.array_equal(pip["gs_pairs"], expected_gs)):
        raise ValueError("Saved vectors do not match the LSST Y1 point or layout")
    # _score_files also rejects differing model/bank/index and changed pip input.


def main(argv: list[str] | None = None) -> None:
    """Check the five inputs, score the saved pair and print the JSON line.

    argv is the list of command-line arguments; None reads sys.argv. The function
    raises ValueError when an input differs from the canonical LSST Y1 layout or the
    two vectors do not match, and numpy.linalg.LinAlgError when the retained project
    covariance is not positive definite.
    """
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("synthetic", type=Path)
    parser.add_argument("cosmolike", type=Path)
    parser.add_argument("ccl", type=Path)
    parser.add_argument("--covariance", type=Path, required=True)
    parser.add_argument("--mask", type=Path, required=True)
    args = parser.parse_args(argv)
    synthetic = _covariance(args.synthetic)
    if (str(synthetic.get("mean_settings_key")) != "fisher" or
            int(synthetic.get("mean_lmax")) != 100000 or
            "probe" not in synthetic or "bins" not in synthetic or
            synthetic["mask"].shape != (1560,) or
            int(synthetic["mask"].sum()) != 959):
        raise ValueError("Expected the canonical LSST Y1 Fisher survey layout")
    synthetic["path"] = args.synthetic
    mask = project_mask(args.mask, synthetic["mask"])
    matrix = project_covariance(args.covariance, mask)
    matching_saved_point(synthetic, args.cosmolike, args.ccl)
    result = _score_files(dict(covariance=matrix, mask=mask,
                               theta_edges_arcmin=synthetic["theta_edges_arcmin"]),
                          args.cosmolike, args.ccl)
    print(json.dumps(dict(advisory_only=True, delta_chi2=result["delta_chi2"],
                          marginal_delta_chi2=result["marginal_delta_chi2"],
                          sha256=dict(synthetic=sha(args.synthetic),
                                      cosmolike=sha(args.cosmolike), ccl=sha(args.ccl),
                                      covariance=sha(args.covariance), mask=sha(args.mask))),
                     sort_keys=True))


if __name__ == "__main__":
    main()
