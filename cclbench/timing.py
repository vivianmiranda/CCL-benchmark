"""Time the first twelve focused LSST Y1 predictions with the CCL PR.

Prepare the shared inputs with the CosmoLike interpreter. Run the timed
calculation with the independent CCL interpreter. Both commands use the
same run layout and point identities as cclbench.run. Only CCL's own
full-sky, bin-averaged transform is eligible for this measurement.
"""
import argparse
import json
import math
import os
from pathlib import Path
from statistics import mean, median
from time import perf_counter

# Read affinity before importing a numerical library that binds this thread.
CPUS = sorted(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else None

import numpy as np

from . import run, settings, survey
from .compare import score
from .cosmolike_side import canonical_point


WARMUPS = 2
REPEATS = 10
COUNT = WARMUPS + REPEATS


def prepare(args):
    """Build the bank and the first twelve native predictions, reusing verified stages."""
    common = ["--model", args.model, "--runs", str(args.runs),
              "--covariance", str(args.covariance), "--threads", str(args.threads)]
    if args.resume:
        common.append("--resume")
    for stage in ("forecast", "bank"):
        run.main([stage, *common])
    for index in range(COUNT):
        run.main(["pip", *common, "--bank", "focused", "--index", str(index)])


def inputs(args, index, mask):
    """Refuse mismatched Fisher points or a stale native prediction."""
    model = args.model
    path = run.pip_path(args.runs, model, "focused", index, "mcmc")
    data = run._load_npz(path)
    point = run._point(args.runs, model, "focused", index)
    expected = dict(stage="pip", model=model, bank="focused", index=index,
                    accuracy="mcmc", point=run.fingerprint(point),
                    bank_sha256=run.sha(run.bank_path(args.runs, model)),
                    covariance_sha256=run.sha(args.covariance),
                    survey_sha256=run.sha(Path(survey.__file__)),
                    implementation=run.implementation_identity("cosmolike_side.py", "run.py"))
    if any(data["contract"].get(key) != value for key, value in expected.items()):
        raise ValueError(f"Incorrect native input contract for {path}")
    meta = data["meta"]
    if (meta["model"] != model or meta["likelihood"]["accuracy"] != "mcmc"
            or meta["likelihood"]["adopt_limber_ss"] != 0
            or meta["point"] != canonical_point(point, model=model)
            or not np.array_equal(data["mask"], mask)):
        raise ValueError(f"Different point, mask or shear projection for {path}")
    return data, run.sha(path)


def summarize(rows):
    """Gate all points, then time only the final ten. Never drop an outlier."""
    if len(rows) != COUNT or [r["index"] for r in rows] != list(range(COUNT)):
        raise ValueError("Expected the first twelve focused points in order")
    if len({r["cosmology"] for r in rows}) != COUNT:
        raise ValueError("Timing requires distinct cosmologies")
    if any(not math.isfinite(r["seconds"]) or r["seconds"] <= 0 for r in rows):
        raise ValueError("A timing is missing or invalid")
    values = [r["delta_chi2"] for r in rows]
    if any(not math.isfinite(v) or v < 0 for v in values):
        raise ValueError("A prediction distance is invalid")
    passed = max(values) < settings.PASS_DELTA_CHI2
    result = {"max_delta_chi2": max(values), "passed": passed}
    if passed:
        times = [r["seconds"] for r in rows[WARMUPS:]]
        result.update(mean_seconds=mean(times), median_seconds=median(times))
    return result


def measure(args):
    """Use the public PR transform with fixed CAMB inputs and no supplied operator."""
    from .ccl_side import evaluate

    if args.output.exists():
        raise FileExistsError(f"Choose a new measurement path: {args.output}")
    identity = run.code_identity("ccl")
    run._ccl_expected("branch", identity, run.PR_1296)
    if run._worker_rank()[1] != 1:
        raise ValueError("Run one timing process without an MPI launcher")
    if CPUS is not None and len(CPUS) != args.threads:
        raise ValueError("Pin this process to one logical CPU per requested physical core")
    if CPUS is not None:
        topology = Path("/sys/devices/system/cpu")
        physical = {(topology / f"cpu{i}/topology/thread_siblings_list").read_text()
                    for i in CPUS}
        if len(physical) != args.threads:
            raise ValueError("Use distinct physical cores for OpenMP")
    with np.load(args.covariance, allow_pickle=False) as saved:
        mask = np.asarray(saved["mask"], dtype=bool)
        cov = dict(mask=mask, covariance=saved["covariance"],
                   theta_edges_deg=saved["theta_edges_arcmin"] / 60.)
    if (mask.shape != (1560,) or mask.sum() != 959
            or not np.allclose(cov["theta_edges_deg"], np.geomspace(2.5, 900., 27) / 60.)):
        raise ValueError("This measurement requires the LSST Y1 M1 mask")
    rows = []
    report = dict(survey="synthetic LSST Y1", model=args.model, setting=args.setting,
                  benchmark="CCL own transform, focused subset", complete=False,
                  threshold=settings.PASS_DELTA_CHI2, warmups=WARMUPS,
                  timed=REPEATS, threads=args.threads, logical_cpus=CPUS,
                  ccl_commit=identity["git_commit"], binary_sha256=identity["binary_sha256"],
                  covariance_sha256=run.sha(args.covariance), rows=rows)
    for index in range(COUNT):
        data, digest = inputs(args, index, mask)
        config = settings.candidate(args.setting).ccl_settings(
            lmax=data["meta"]["likelihood"]["lmax"], method="legendre")
        start = perf_counter()
        prediction = evaluate(data, config, model=args.model, transform="own")
        seconds = perf_counter() - start
        # A failed correlation must not disappear through a changed mask.
        if prediction.get("failures"):
            report.update(failed_index=index, failures=prediction["failures"])
            run._atomic_json(args.output, report)
            raise RuntimeError(f"CCL failed at point {index}. See {args.output}")
        distance = score(data, prediction, cov)["delta_chi2"]
        rows.append(dict(index=index, phase="warmup" if index < WARMUPS else "timed",
                         cosmology=run.fingerprint(data["meta"]["pars"]),
                         point_sha256=digest, seconds=seconds, delta_chi2=distance))
        run._atomic_json(args.output, report)
    report.update(summarize(rows), complete=True)
    run._atomic_json(args.output, report)
    print(json.dumps({k: v for k, v in report.items() if k != "rows"}, indent=2))
    return 0 if report["passed"] else 1


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("prepare", "measure"))
    parser.add_argument("--runs", type=Path, required=True)
    parser.add_argument("--covariance", type=Path, required=True)
    parser.add_argument("--model", choices=("NLA", "TATT"), default="TATT")
    parser.add_argument("--threads", type=int, choices=range(1, 9), default=8)
    parser.add_argument("--setting", choices=tuple(settings.BY_NAME), default="c0")
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if args.stage == "measure" and (args.output is None or args.resume):
        parser.error("measure requires --output and always starts from scratch")
    if args.stage == "prepare" and args.output is not None:
        parser.error("prepare writes under --runs")
    if os.getenv("OMP_NUM_THREADS") != str(args.threads):
        parser.error("Set OMP_NUM_THREADS to match --threads")
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        if os.getenv(key) != "1":
            parser.error(f"Set {key}=1 before starting Python")
    if os.getenv("OMP_DYNAMIC", "").upper() != "FALSE":
        parser.error("Set OMP_DYNAMIC=FALSE to keep the same team size")
    return prepare(args) if args.stage == "prepare" else measure(args)


if __name__ == "__main__":
    raise SystemExit(main())
