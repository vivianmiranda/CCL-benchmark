"""Joint 29/32-parameter Fisher forecasts and deterministic point banks.

No Fisher from a different LSST realization may be silently reused. The
forecast matrix must be built at this benchmark's synthetic survey center,
with the matching real-space covariance and all 29 NLA or 32 TATT columns.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np
from scipy import linalg, stats


BASE_NAMES = (
    "As_1e9", "ns", "H0", "omegab", "omegam", "w", "w0pwa",
    *(f"b1_{i}" for i in range(1, 6)), "A1", "eta1",
    *(f"{prefix}_{i}" for prefix in ("dz_l", "dz_s", "m") for i in range(1, 6)),
)
TATT_NAMES = BASE_NAMES + ("A2", "eta2", "BTA")
GAUSSIAN_WIDTH = {**{f"dz_l_{i}": .005 for i in range(1, 6)},
                  **{f"dz_s_{i}": .002 for i in range(1, 6)},
                  **{f"m_{i}": .005 for i in range(1, 6)}}
BOXES = dict(As_1e9=(1., 3.5), ns=(.89, 1.04), H0=(55., 85.),
             omegab=(.03, .07), omegam=(.2, .475), w=(-2., -.01),
             w0pwa=(-3., -.4), A1=(-5., 5.), eta1=(-5., 5.),
             A2=(-5., 5.), eta2=(-5., 5.), BTA=(0., 2.),
             **{f"b1_{i}": (.8, 3.) for i in range(1, 6)})


def names(model):
    if model.upper() == "NLA":
        return BASE_NAMES
    if model.upper() == "TATT":
        return TATT_NAMES
    raise ValueError("model must be NLA or TATT")


def fiducial(survey, *, model):
    """The shared synthetic LSST Y1 survey center, with zero dz and m."""
    p = dict(survey.COSMOLOGY)
    p["w0pwa"] = p["w"] + p["wa"]
    p["A1"], p["eta1"] = map(float, survey.NLA)
    for i, bias in enumerate(survey.BIAS, 1):
        p[f"b1_{i}"] = float(bias)
        p[f"dz_l_{i}"] = p[f"dz_s_{i}"] = p[f"m_{i}"] = 0.
    if model.upper() == "TATT":
        # A2=0 would make the eta2 derivative exactly zero and Fisher
        # singular. These are interior, nonzero calibration values.
        p.update(A2=.05, eta2=-1.51541, BTA=.05)
    return p


def point_vector(point, model):
    return np.array([point[name] for name in names(model)], dtype=float)


def _step(name, center):
    if name in GAUSSIAN_WIDTH:
        return .2*GAUSSIAN_WIDTH[name]
    low, high = BOXES[name]
    distance = min(center-low, high-center)
    if distance <= 0:
        raise ValueError(f"Fisher center {name} is outside its prior box")
    return min(.005*(high-low), .20*distance)


def build_fisher(predict, covariance, *, survey, model, verify_stencils=False):
    """Build a *real* joint Fisher from pip DV derivatives at the fixed center.

    ``predict(point)`` evaluates the full real-space pip model at ``fisher``
    settings and returns its full data vector. Stencil calls are serial because
    CosmoLike has process-global state. The optional half-step check demands
    a relative L2 derivative difference below 3% for each column.
    """
    order = names(model)
    center = fiducial(survey, model=model)
    mask = np.asarray(covariance["mask"], dtype=bool).ravel()
    matrix = np.asarray(covariance["covariance"], dtype=float)
    if matrix.shape != (len(mask), len(mask)):
        raise ValueError("Covariance and mask dimensions differ")
    if "theta_edges_arcmin" in covariance and not np.array_equal(
            np.asarray(covariance["theta_edges_arcmin"]),
            np.geomspace(2.5, 900., 27)):
        raise ValueError("Fisher covariance has different angular bins")
    c = matrix[np.ix_(mask, mask)]
    chol = linalg.cho_factor(c, check_finite=True)
    def read(point):
        dv = np.asarray(predict(point), dtype=float).ravel()
        if dv.shape != mask.shape or not np.isfinite(dv[mask]).all():
            raise ValueError("Fisher stencil returned an invalid pip dv")
        return dv[mask]
    baseline = read(center)
    derivatives = np.empty((mask.sum(), len(order)))
    stencil_error = np.empty(len(order))
    step = np.empty(len(order))
    for col, name in enumerate(order):
        h = _step(name, float(center[name]))
        step[col] = h
        def derivative(step_size):
            values = []
            for multiple in (-2., -1., 1., 2.):
                trial = dict(center, **{name: float(center[name]+multiple*step_size)})
                trial["wa"] = trial["w0pwa"]-trial["w"]
                values.append(read(trial))
            return (values[0]-8*values[1]+8*values[2]-values[3])/(12*step_size)
        derivatives[:, col] = derivative(h)
        if verify_stencils:
            half = derivative(h/2)
            stencil_error[col] = np.linalg.norm(half-derivatives[:, col]) / max(
                np.linalg.norm(half), np.finfo(float).tiny)
            if stencil_error[col] > .03:
                raise ValueError(f"Unconverged Fisher derivative {name}: {stencil_error[col]}")
        else:
            stencil_error[col] = np.nan
    fisher = derivatives.T @ linalg.cho_solve(chol, derivatives)
    for i, name in enumerate(order):
        if name in GAUSSIAN_WIDTH:
            fisher[i, i] += 1/GAUSSIAN_WIDTH[name]**2
    fisher = (fisher+fisher.T)/2
    try:
        linalg.cholesky(fisher, lower=True)
    except linalg.LinAlgError as exc:
        raise ValueError(f"Singular {model} joint Fisher at nonzero TATT center") from exc
    return dict(model=model.upper(), names=np.array(order),
        center=point_vector(center, model), covariance=linalg.inv(fisher),
        fisher=fisher, derivatives=derivatives, baseline=baseline,
        steps=step, stencil_relative_l2=stencil_error,
        mask=mask, accuracy="fisher", survey="Synthetic LSST Y1",
        covariance_sha256=hashlib.sha256(matrix.tobytes()).hexdigest())


def load_matching_fisher(path, *, survey, model, covariance):
    """Accept an existing forecast only if center, layout, and C agree."""
    with np.load(path, allow_pickle=False) as data:
        forecast = dict(data)
    required = {"names", "center", "mask", "accuracy", "covariance_sha256", "fisher"}
    if not required <= forecast.keys():
        raise ValueError("Existing Fisher lacks this benchmark's identity fields")
    expected = point_vector(fiducial(survey, model=model), model)
    if (not np.array_equal(forecast["names"], np.array(names(model))) or
            not np.array_equal(forecast["center"], expected) or
            not np.array_equal(forecast["mask"], covariance["mask"]) or
            str(forecast["accuracy"]) != "fisher" or
            str(forecast["covariance_sha256"]) != hashlib.sha256(
                np.asarray(covariance["covariance"]).tobytes()).hexdigest()):
        raise ValueError("Existing Fisher is not this benchmark's 29/32-parameter forecast")
    linalg.cholesky(forecast["fisher"], lower=True)
    return forecast


def pre_screen(point, *, fiducial_point):
    """Cheap Cocoa cuts evaluated before the actual CAMB sigma8 call."""
    if not all(np.isfinite(v) for v in point.values()):
        return False
    if any(not low <= point[name] <= high for name, (low, high) in BOXES.items()
           if name in point):
        return False
    if point["omegab"]*(point["H0"]/100.)**2 >= .035:
        return False
    amplification = (point["As_1e9"]/2.1)*max(
        (point[f"b1_{i}"]/fiducial_point[f"b1_{i}"])**2 for i in range(1, 6))
    return amplification <= 8.


def screen(point, *, fiducial_point, sigma8):
    """All Cocoa Golden Rules for every focused, broad, and held draw."""
    return pre_screen(point, fiducial_point=fiducial_point) and .6 <= sigma8 <= 1.


def generate_banks(forecast, *, survey, model, sigma8_fn, seed=1296,
                   max_attempts=100000):
    """Seeded 13+12 focused, 25 broad, 25 held draws with sequential redraw."""
    order = names(model)
    center = fiducial(survey, model=model)
    expected = point_vector(center, model)
    if (not np.array_equal(forecast["names"], np.array(order)) or
            not np.array_equal(forecast["center"], expected)):
        raise ValueError("Point bank Fisher center/names do not match survey")
    covariance = np.asarray(forecast["covariance"], dtype=float)
    if covariance.shape != (len(order), len(order)):
        raise ValueError("Fisher covariance has the wrong shape")
    transform = linalg.cholesky(covariance, lower=True)
    rng = np.random.default_rng(seed)
    fixed = {"omegam", "As_1e9", *(f"b1_{i}" for i in range(1, 6))}
    def fisher_draw(q0, q1):
        direction = rng.normal(size=len(order))
        direction /= np.linalg.norm(direction)
        radius = np.sqrt(stats.chi2.ppf(rng.uniform(q0, q1), len(order)))
        return expected + radius*(transform @ direction)
    def prior_draw(held):
        values = dict(center)
        for name in order:
            if held and name in fixed:
                continue
            if name in GAUSSIAN_WIDTH:
                values[name] = rng.normal(center[name], GAUSSIAN_WIDTH[name])
            else:
                lo, hi = BOXES[name]
                values[name] = rng.uniform(lo, hi)
        return np.array([values[name] for name in order])
    banks = {}
    counts = {}
    rejected = {}
    for bank, segments in (
        ("focused", ((13, lambda: fisher_draw(0., .68)),
                     (12, lambda: fisher_draw(.68, .95)))),
        ("broad", ((25, lambda: prior_draw(False)),)),
        ("held", ((25, lambda: prior_draw(True)),)),
    ):
        accepted, attempts, errors = [], 0, 0
        for count, draw in segments:
            for _ in range(count):
                while True:
                    attempts += 1
                    if attempts > max_attempts:
                        raise RuntimeError(f"Could not fill {bank} within {max_attempts} sequential draws")
                    row = draw()
                    candidate = dict(center, **dict(zip(order, map(float, row))))
                    candidate["wa"] = candidate["w0pwa"]-candidate["w"]
                    if not pre_screen(candidate, fiducial_point=center):
                        continue
                    try:
                        sigma8 = float(sigma8_fn(candidate))
                    except (ValueError, RuntimeError):
                        # CAMB refuses some broad dark-energy corners. The
                        # deterministic RNG advances and replaces that draw.
                        errors += 1
                        continue
                    if screen(candidate, fiducial_point=center, sigma8=sigma8):
                        accepted.append(dict(point=candidate, sigma8=sigma8))
                        break
        banks[bank] = accepted
        counts[bank] = attempts
        rejected[bank] = errors
    if len(banks["focused"]) != 25 or len(banks["broad"]) != 25 or len(banks["held"]) != 25:
        raise AssertionError("Incomplete point bank")
    return dict(model=model.upper(), seed=seed, banks=banks, attempts=counts,
                camb_rejections=rejected, focused_strata=(13, 12),
                fisher_accuracy="fisher")


def save_bank(path, bank):
    """Save deterministic JSON with no NumPy objects or pickle."""
    Path(path).write_text(json.dumps(bank, indent=2, sort_keys=True)+"\n")


def pip_predictor(*, survey, model, n_threads=2):
    """Build a serial fisher DV callback using the actual pip physics model.

    CAMB runs are cached only across adjacent nuisance stencils at one
    cosmology. The named ``fisher`` key fixes native and CAMB settings.
    """
    from functools import lru_cache
    import cosmolike_core as cl
    from .cosmolike_side import evaluate

    lens, source = survey.catalogs()
    accuracy = cl.accuracy_settings("fisher")
    cosmology_names = ("omegam", "omegab", "H0", "ns", "As_1e9", "w", "w0pwa", "mnu")
    @lru_cache(maxsize=2)
    def run_at(values):
        p = dict(zip(cosmology_names, values))
        return cl.run_camb(**p, settings="fisher", tau=.0697186,
                           kmax=accuracy.effective_kmax)
    def predict(point):
        values = tuple(float(point[name]) for name in cosmology_names)
        run = run_at(values)
        output = evaluate(point, run, model=model, accuracy="fisher",
            theta_edges_arcmin=np.geomspace(2.5, 900., 27),
            n_threads=n_threads, lens_catalog=lens, source_catalog=source,
            include_spectra=False, include_operators=False,
            include_calculator_tables=False)
        return output["dv"]
    return predict


def pip_sigma8_evaluator():
    """Return an actual CAMB sigma8 screen for the deterministic banks."""
    import cosmolike_core as cl
    accuracy = cl.accuracy_settings("fisher")
    def sigma8(point):
        run = cl.run_camb(omegam=point["omegam"], omegab=point["omegab"],
            H0=point["H0"], ns=point["ns"], As_1e9=point["As_1e9"],
            w=point["w"], w0pwa=point["w0pwa"], mnu=point.get("mnu", 0.),
            tau=.0697186, settings="fisher", kmax=accuracy.effective_kmax)
        return float(run.sigma8)
    return sigma8
