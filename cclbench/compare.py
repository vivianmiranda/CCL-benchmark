"""Shared native-operator projection and fixed-covariance benchmark scoring."""
from __future__ import annotations

import numpy as np
from scipy import linalg

THRESHOLD = 0.2
# The four negative controls that must reach THRESHOLD. The bin 1 shear
# diagnostic (run.SHEAR_DIAGNOSTIC) is reported apart and never enters here.
REQUIRED_CONTROLS = ("lens_bias_1pct", "limber_only_clustering",
                     "shear_or_ia_1pct", "tatt_a2_bta_or_bb")
PROBES = ("xip", "xim", "gs", "gg")


def calibrate_spectra(spectra, point, *, ss_pairs, gs_pairs):
    """Apply the same (1+m) factors as CosmoLike's final data-vector path.

    CosmoLike's C_ss/C_gs Fourier exports are raw; its final pip dv already
    has these factors. Call this on either raw Fourier export, never a pip dv.
    """
    result = {key: np.array(spectra[key], dtype=float, copy=True)
              for key in ("ee", "bb", "gs", "gg")}
    ns = 1+max(max(i, j) for i, j in ss_pairs)
    m = np.array([point[f"LSST_M{i+1}"] for i in range(ns)])
    if len(result["ee"]) != len(ss_pairs) or len(result["bb"]) != len(ss_pairs):
        raise ValueError("Shear spectrum and pair count disagree")
    if len(result["gs"]) != len(gs_pairs):
        raise ValueError("Galaxy-shear spectrum and pair count disagree")
    ss_factor = np.array([(1+m[i])*(1+m[j]) for i, j in ss_pairs])[:, None]
    gs_factor = np.array([1+m[j] for _, j in gs_pairs])[:, None]
    result["ee"] *= ss_factor
    result["bb"] *= ss_factor
    result["gs"] *= gs_factor
    return result


def shared_transform(ell, spectra, operators, *, mask=None):
    """Project pair-major C_ell through the native bin-averaged Wigner kernels.

    ``operators`` is the *existing* realspace_operator_cov output with shape
    [4, ntheta, ell_max+1], ordered xi+, xi-, gE, gg. The spectra already
    contain CCL/CosmoLike's spin-2 Limber factor s(l). We apply the core
    legacy R(l) once per shear leg. Input spectra must be calibrated first.
    """
    ell = np.asarray(ell, dtype=float)
    if (ell.ndim != 1 or not len(ell) or not np.array_equal(ell, np.arange(1, len(ell)+1))):
        raise ValueError("Shared projection needs every integer ell from 1")
    op = np.asarray(operators, dtype=float)
    if op.ndim != 3 or op.shape[0] != 4 or op.shape[2] != len(ell) + 1:
        raise ValueError("Native operator shape or multipole extent is wrong")
    if not np.isfinite(op).all():
        raise ValueError("Native operator contains a nonfinite value")
    ee, bb, gs, gg = (np.asarray(spectra[k], dtype=float) for k in
                      ("ee", "bb", "gs", "gg"))
    if any(x.ndim != 2 or x.shape[1] != len(ell) or not np.isfinite(x).all()
           for x in (ee, bb, gs, gg)) or ee.shape != bb.shape:
        raise ValueError("Spectra need finite, pair-major [pair,ell] arrays")
    r = np.zeros_like(ell)
    above = ell >= 2
    r[above] = np.sqrt((ell[above]-1)*(ell[above]+2)/
                       (ell[above]*(ell[above]+1)))
    # R^2 on EE and BB, R on gE, none on gg. Ell=1 gg is retained.
    rows = [np.einsum("tl,pl->pt", op[0, :, 1:len(ell)+1],
                     (ee+bb)*r*r, optimize=True),
            np.einsum("tl,pl->pt", op[1, :, 1:len(ell)+1],
                     (ee-bb)*r*r, optimize=True),
            np.einsum("tl,pl->pt", op[2, :, 1:len(ell)+1],
                     gs*r, optimize=True),
            np.einsum("tl,pl->pt", op[3, :, 1:len(ell)+1],
                     gg, optimize=True)]
    vector = np.concatenate([x.ravel() for x in rows])
    if mask is not None:
        mask = np.asarray(mask, dtype=bool)
        if mask.shape != vector.shape:
            raise ValueError("Mask does not match full data vector")
        vector = np.where(mask, vector, 0.)
    return vector


def _covariance(covariance, mask):
    """Return the retained covariance; precision-only input is inverted."""
    if "cov" in covariance:
        matrix = np.asarray(covariance["cov"], dtype=float)
    elif "covariance" in covariance:
        matrix = np.asarray(covariance["covariance"], dtype=float)
    elif "icov" in covariance:
        precision = np.asarray(covariance["icov"], dtype=float)
        if precision.shape not in ((len(mask), len(mask)), (mask.sum(), mask.sum())):
            raise ValueError("Precision matrix shape does not match mask")
        # Recover the covariance before removing rows. Cutting the precision
        # first would condition on the discarded observations.
        matrix = linalg.solve(precision, np.eye(len(precision)), assume_a="pos")
    else:
        raise ValueError("Covariance or precision matrix is required")
    if matrix.shape == (len(mask), len(mask)):
        matrix = matrix[np.ix_(mask, mask)]
    if (matrix.shape != (mask.sum(), mask.sum()) or not np.isfinite(matrix).all()
            or not np.allclose(matrix, matrix.T, rtol=1e-9, atol=1e-14)):
        raise ValueError("Invalid retained covariance")
    return matrix


def score(reference, candidate, covariance, *, point=None, version=None):
    """Total Delta chi2 and *marginal* per-probe Delta chi2 using C_kk.

    Both vectors use one point and one covariance. A row's ``version`` must
    identify a single CCL installation; the bank functions enforce this.
    """
    mask = np.asarray(covariance["mask"], dtype=bool).ravel()
    a, b = np.asarray(reference["dv"]).ravel(), np.asarray(candidate["dv"]).ravel()
    if not mask.any():
        raise ValueError("Cannot score an empty mask")
    if a.shape != mask.shape or b.shape != mask.shape:
        raise ValueError("Data vectors and mask differ in length")
    if not np.isfinite(a[mask]).all() or not np.isfinite(b[mask]).all():
        raise ValueError("Retained data vector contains nonfinite entries")
    if point is not None:
        for entry in (reference, candidate):
            if "point" in entry and entry["point"] != point:
                raise ValueError("Compared vectors belong to different points")
    if version is not None and candidate.get("provenance", {}).get("pyccl_module") != version:
        raise ValueError("CCL version does not match row provenance")
    c = _covariance(covariance, mask)
    delta = (b-a)[mask]
    total = float(delta @ linalg.solve(c, delta, assume_a="pos"))
    ntheta = len(covariance["theta_edges_deg"])-1
    nss = len(candidate["ee"]) if "ee" in candidate else covariance.get("nss", 15)
    ngs = len(candidate["gs"]) if "gs" in candidate else covariance.get("ngs", 25)
    ngg = len(candidate["gg"]) if "gg" in candidate else covariance.get("ngg", 5)
    labels = np.repeat(["xip"]*nss + ["xim"]*nss +
                       ["gs"]*ngs + ["gg"]*ngg, ntheta)
    if len(labels) != len(mask):
        raise ValueError("Probe layout does not match data vector")
    labels = labels[mask]
    marginal = {}
    for name in PROBES:
        loc = labels == name
        block = c[np.ix_(loc, loc)]
        d = delta[loc]
        marginal[name] = float(d @ linalg.solve(block, d, assume_a="pos")) if len(d) else 0.
    if not np.isfinite([total, *marginal.values()]).all():
        raise ValueError("Nonfinite chi-squared")
    result = dict(delta_chi2=total, passes=total < THRESHOLD,
                  marginal_delta_chi2=marginal, threshold=THRESHOLD,
                  retained_points=int(mask.sum()))
    if total < THRESHOLD and marginal["gg"] > 0.10:
        result["synthetic_w_covariance_cushion_flag"] = True
    return result


def score_bank(rows, *, stage, require_focused=True):
    """Summarize a bank without letting broad/held advisory rows set a gate.

    Rows are score() reports with ``bank`` and ``provenance``. ``stage`` is
    Test A, Test B, or released-flat; each call represents one CCL version.
    """
    rows = list(rows)
    versions = {(r["provenance"].get("pyccl_module"),
                 r["provenance"].get("git_commit"),
                 r["provenance"].get("pyccl_module_sha256"),
                 r["provenance"].get("binary_sha256")) for r in rows}
    if len(versions) != 1:
        raise ValueError("A report row cannot mix CCL installations or commits")
    focused = [r for r in rows if r["bank"] == "focused"]
    advisory = [r for r in rows if r["bank"] in ("broad", "held")]
    if require_focused and len(focused) != 25:
        raise ValueError("The focused bank must contain 25 points")
    return dict(stage=stage, provenance=rows[0]["provenance"],
                focused_pass=all(r["passes"] for r in focused),
                focused=focused, advisory=advisory)


def select_first(candidates):
    """Pick first fixed-order Test A setting passing every focused point."""
    for candidate in candidates:
        if candidate["stage"] != "test_a":
            raise ValueError("Only Test A candidates may select a setting")
        if candidate["focused_pass"]:
            return candidate
    raise RuntimeError("No CCL candidate satisfies Delta chi2 < 0.2 on all focused points")


def negative_controls(control_scores):
    """Require each of the four REQUIRED_CONTROLS to reach the 0.2 gate.

    A control reaches the gate when its Delta chi2 >= THRESHOLD, which
    shows that the gate detects the change.
    """
    if set(control_scores) != set(REQUIRED_CONTROLS):
        raise ValueError("Four named negative controls are required")
    if not np.isfinite(list(control_scores.values())).all():
        raise ValueError("Nonfinite negative control")
    result = {name: dict(delta_chi2=float(value), fails_gate=float(value) >= THRESHOLD)
              for name, value in control_scores.items()}
    if not all(row["fails_gate"] for row in result.values()):
        raise AssertionError("A negative control failed to falsify the acceptance gate")
    return result
