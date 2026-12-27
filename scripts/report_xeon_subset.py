#!/usr/bin/env python3
"""Regenerate the archived LSST Y1 Xeon subset table from its JSON receipts."""

import argparse
import hashlib
import json
import math
import re
import statistics
from pathlib import Path

MODELS = ("NLA", "TATT")
WARMUPS = 2
TIMED = 10
THRESHOLD = 0.2
CCL_COMMIT = "647ad4a401f646dec13cebcf32dd0b4d2164eb6b"
MASK = {"full": 1560, "retained": 959}
DEFAULT_RECORDS = Path(__file__).resolve().parents[1] / "records/lsst_y1_xeon_6527p_dec26"
SCOPE = (
    "This subset uses the first 12 focused points per IA model and a synthetic LSST Y1 "
    "Fisher covariance on 959 retained data-vector rows. The covariance gives galaxy "
    "clustering less weight than the LSST Y1 project covariance. Keep these figures "
    "separate from CoCoA survey timings and survey speed ratios."
)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def load_records(directory):
    manifest_bytes = (directory / "provenance.json").read_bytes()
    provenance = json.loads(manifest_bytes)
    digests = provenance["records_sha256"]
    expected = {"summary.json"}
    for model in MODELS:
        expected.update((f"native-{model.lower()}.json", f"ccl-{model.lower()}-c0.json"))
    require(digests.keys() == expected, "Unexpected file list in the provenance manifest")
    records = {}
    for name in sorted(expected):
        raw = (directory / name).read_bytes()
        require(hashlib.sha256(raw).hexdigest() == digests[name], f"{name} SHA-256 mismatch")
        records[name] = json.loads(raw)
    return provenance, hashlib.sha256(manifest_bytes).hexdigest(), records


def digest(value, length):
    return isinstance(value, str) and re.fullmatch(f"[0-9a-f]{{{length}}}", value) is not None


def validate_metadata(provenance, summary):
    require(provenance["survey"] == "LSST Y1" and provenance["mask"] == MASK,
            "Unexpected survey or retained mask")
    covariance = provenance["covariance"]
    require((covariance["full_entries"], covariance["retained_entries"]) == (1560, 959)
            and covariance["source"] == "Synthetic LSST Y1 Fisher covariance and mask from records/local_validation.json",
            "Unexpected covariance identity or size")
    require(provenance["ccl_commit"] == CCL_COMMIT
            and provenance["transform"] == "FKEM, independent CCL full-sky Legendre projection, bin averaged",
            "Unexpected CCL revision or transform")
    for field in ("benchmark_commit", "core_matching_source_commit"):
        require(digest(provenance[field], 40), f"Invalid archived {field}")
    for field in ("wheel_sha256", "driver_sha256", "source_manifest_sha256"):
        require(digest(provenance[field], 64), f"Invalid archived {field}")
    array_hashes = covariance["array_sha256_c_order"]
    require(array_hashes.keys() == {"covariance", "mask"} and
            all(digest(value, 64) for value in (*array_hashes.values(), covariance["archive_sha256"],
                                                covariance["score_input_sha256"])),
            "Invalid archived covariance, mask or score-input digest")

    hardware = provenance["hardware"]
    require(hardware["model"] == "Intel Xeon 6527P" and hardware["omp_threads"] == 8
            and hardware["blas_threads"] == 1, "Unexpected Xeon or thread policy")
    require(summary["physical_cpus"] == list(range(8)), "Unexpected physical CPU IDs")
    require(summary["camb_timed"] is False and summary["independent_ccl_transform"] is True,
            "Unexpected CAMB or transform policy")
    require(summary["warmups"] == WARMUPS and summary["timed_new_cosmologies"] == TIMED
            and summary["threshold"] == THRESHOLD and summary["models"].keys() == set(MODELS),
            "Unexpected model list, counts or Δχ² threshold")


def validate_rows(record, model, engine, cpus):
    label = f"{model} {engine}"
    require(record["model"] == model and record["physical_cpus"] == cpus,
            f"{label} model or physical CPU mismatch")
    rows = record["rows"]
    require(isinstance(rows, list) and len(rows) == WARMUPS + TIMED,
            f"{label} must have {WARMUPS + TIMED} rows")
    for index, row in enumerate(rows):
        phase = "warmup" if index < WARMUPS else "timed"
        require(type(row["index"]) is int and row["index"] == index and row["phase"] == phase,
                f"{label} row {index} must be the original {phase} row")
    return rows


def number(value, label, *, positive=False):
    require(type(value) in (int, float) and math.isfinite(value)
            and (value > 0 if positive else value >= 0),
            f"{label} must be a finite {'positive' if positive else 'nonnegative'} number")
    return value


def time_stats(times):
    # The two warmups are scored but neither contributes to these clocks.
    values = times[WARMUPS:]
    return dict(mean=statistics.mean(values), median=statistics.median(values),
                min=min(values), max=max(values))


def summarize_model(model, native, ccl, saved, cpus):
    native_rows = validate_rows(native, model, "CosmoLike", cpus)
    ccl_rows = validate_rows(ccl, model, "CCL", cpus)
    require(native["count_timed"] == TIMED, f"{model} CosmoLike timed count mismatch")
    require(ccl["setting"] == saved["selected"] == "c0"
            and ccl["passed"] is True and saved["passed"] is True,
            f"{model} CCL candidate or gate mismatch")

    native_times = []
    ccl_times = []
    scores = []
    for index, (nrow, crow) in enumerate(zip(native_rows, ccl_rows)):
        label = f"{model} row {index}"
        setup = number(nrow["setup_seconds"], f"{label} CosmoLike setup time", positive=True)
        vector = number(nrow["vector_seconds"], f"{label} CosmoLike vector time", positive=True)
        total = number(nrow["total_seconds"], f"{label} CosmoLike total time", positive=True)
        require(math.isclose(total, setup + vector, rel_tol=1e-12, abs_tol=1e-12)
                and number(nrow["replay_max_abs"], f"{label} replay difference") == 0,
                f"{label} CosmoLike clock components or replay mismatch")
        native_times.append(total)
        ccl_times.append(number(crow["prediction_seconds"], f"{label} CCL time", positive=True))
        score = number(crow["delta_chi2"], f"{label} Δχ²")
        require(crow["failures"] == [] and score < THRESHOLD,
                f"{label} CCL reported a failure or Δχ² did not pass the strict threshold")
        scores.append(score)

    clocks = {"native": time_stats(native_times), "ccl": time_stats(ccl_times)}
    highest = max(scores)
    recomputed = {"max_delta_chi2": highest}
    for engine, stats in clocks.items():
        for measure in ("mean", "median"):
            recomputed[f"{engine}_{measure}_seconds"] = stats[measure]
    for field, value in recomputed.items():
        archived = number(saved[field], f"{model} summary {field}")
        require(math.isclose(value, archived, rel_tol=1e-12, abs_tol=1e-12),
                f"{model} summary {field} disagrees with the rows")
    return dict(selected=ccl["setting"], scored_points=len(scores), max_delta_chi2=highest,
                native_seconds=clocks["native"], ccl_seconds=clocks["ccl"])


def build_report(directory):
    provenance, manifest_hash, records = load_records(directory)
    summary = records["summary.json"]
    validate_metadata(provenance, summary)
    models = {}
    ccl_build = None
    for model in MODELS:
        native = records[f"native-{model.lower()}.json"]
        ccl = records[f"ccl-{model.lower()}-c0.json"]
        build = ccl["ccl_provenance"]
        require(build["git_commit"] == CCL_COMMIT and build["pyccl_version"] == "source"
                and build["pyccl_module"] == "pyccl/__init__.py" and build["binary"] == "pyccl/_ccllib.so"
                and digest(build["binary_sha256"], 64) and digest(build["pyccl_module_sha256"], 64),
                f"{model} CCL build differs from the archived PR source configuration")
        require(ccl_build is None or build == ccl_build, "NLA and TATT CCL build identities differ")
        ccl_build = build
        models[model] = summarize_model(model, native, ccl, summary["models"][model],
                                        summary["physical_cpus"])

    return dict(survey=provenance["survey"], scope=SCOPE, mask=provenance["mask"],
                hardware=provenance["hardware"], physical_cpus=summary["physical_cpus"],
                ccl_provenance=ccl_build, transform=provenance["transform"],
                core_matching_source_commit=provenance["core_matching_source_commit"],
                native_wheel_sha256=provenance["wheel_sha256"],
                covariance=provenance["covariance"], camb_timed=summary["camb_timed"],
                threshold=THRESHOLD, warmups=WARMUPS, timed_points=TIMED, models=models,
                provenance_sha256=manifest_hash, records_sha256=provenance["records_sha256"])


def markdown(report):
    parts = [
        "### LSST Y1 focused subset on Intel Xeon 6527P",
        "",
        report["scope"],
        "",
        "Both codes used eight fixed cores, eight OpenMP threads and one BLAS thread. "
        "CCL PR #1296 used its own bin-averaged full-sky Legendre transform. "
        "The largest Δχ² includes all 12 points for each model and must be below 0.2. "
        "Times use the next ten cosmologies after two warmups and exclude CAMB, "
        "survey setup, file I/O and scoring. CosmoLike includes cosmology and nuisance updates.",
        "",
        "| IA model | CCL setting | Max Δχ² | CosmoLike mean (s) | CosmoLike median (s) | "
        "CosmoLike range (s) | CCL mean (s) | CCL median (s) | CCL range (s) |",
        "| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for model, row in report["models"].items():
        native, ccl = row["native_seconds"], row["ccl_seconds"]
        parts.append(
            f"| {model} | {row['selected']} | {row['max_delta_chi2']:.4f} | "
            f"{native['mean']:.3f} | {native['median']:.3f} | {native['min']:.3f}–{native['max']:.3f} | "
            f"{ccl['mean']:.1f} | {ccl['median']:.1f} | {ccl['min']:.1f}–{ccl['max']:.1f} |"
        )
    return "\n".join(parts)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--records-dir", type=Path, default=DEFAULT_RECORDS)
    parser.add_argument("--json", action="store_true", help="Print verified statistics and identities as JSON")
    args = parser.parse_args()
    try:
        report = build_report(args.records_dir)
    except (OSError, KeyError, TypeError, ValueError) as exc:
        parser.exit(1, f"Invalid Xeon subset records: {exc}\n")
    print(json.dumps(report, indent=2, allow_nan=False) if args.json else markdown(report))


if __name__ == "__main__":
    main()
