#!/usr/bin/env python3
"""Print the native Markdown comparison table shared by both READMEs.

The two CoCoA columns are recorded Xeon measurements. Their displayed
values are rounded, so the original speedup is stored alongside them.
External entries require a qualified project timing or a validated
block-cost estimate. Missing evidence leaves an empty Markdown cell.
"""
import argparse
import csv
import json
import math
from pathlib import Path
import re
from statistics import mean


REPO = Path(__file__).resolve().parents[1]
DATA = REPO / "records" / "cocoa_v6_candidate"
CCL_COMMIT = "647ad4a401f646dec13cebcf32dd0b4d2164eb6b"
CASES = ("lsst_y1", "roman_real", "roman_fourier", "des_y3", "desy1xplanck_optical")
TERMS = ("gaussian", "ssc", "cng")


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def positive(value):
    return type(value) in (float, int) and math.isfinite(value) and value > 0


def ccl_seconds(record, case):
    """Every prediction, including each warmup, must pass on its own."""
    require(case in CASES and record["case"] == case, "Unexpected CCL survey")
    require(record["stage"] == "measure" and record["complete"] is True
            and record["passed"] is True and record["model"] == "TATT"
            and record["provider"] == "CAMB" and record["ccl_commit"] == CCL_COMMIT,
            "Need a complete TATT project measurement with CCL PR #1296")
    require(record["warmups"] == 2 and record["timed"] == 10
            and record["threshold"] == 0.2, "Unexpected CCL measurement protocol")
    require(record["threads"] == 8 and record["blas_threads"] == 1,
            "The table uses eight OpenMP threads and one BLAS thread")
    for key in ("mask_sha256", "precision_sha256", "binary_sha256", "selection_sha256"):
        require(re.fullmatch("[0-9a-f]{64}", record[key]), f"Invalid {key}")
    if "interpolation" in record:
        require(resolution_result(record) is not None, "Unqualified interpolation")
    rows = record["rows"]
    require(len(rows) == 12 and len({r["cosmology"] for r in rows}) == 12,
            "Need twelve distinct input cosmologies")
    for i, row in enumerate(rows):
        require(row["index"] == i and row["phase"] == ("warmup" if i < 2 else "timed"),
                "Incorrect point order")
        require(0 <= row["delta_chi2"] < 0.2 and positive(row["seconds"]),
                f"Point {i} failed the accuracy or timing check")
    seconds = mean(r["seconds"] for r in rows[2:])
    require(math.isclose(seconds, record["mean_seconds"], rel_tol=1e-10)
            and max(r["delta_chi2"] for r in rows) == record["max_delta_chi2"],
            "CCL summary disagrees with its point records")
    return seconds


def resolution_result(record):
    """Check the two numerical comparisons at every ordered prediction."""
    table = record["interpolation"]
    count = table["nodes"]
    rows = record["rows"]
    require(record["case"] in CASES and record["case"] != "roman_fourier"
            and record["stage"] == "measure" and record["provider"] == "CAMB"
            and record["model"] == "TATT" and record["ccl_commit"] == CCL_COMMIT
            and record["threshold"] == .2 and record["warmups"] == 2 and record["timed"] == 10
            and record["threads"] == 8 and record["blas_threads"] == 1
            and record["camb_calculation_timed"] is False
            and count in (64, 128, 256) and record["ccl_settings"]["high_ell_nodes"] == count
            and table["method"] == "signed cubic in ln(ell)"
            and 0 < len(rows) <= 12 and len(record["references"]) == 12,
            "Invalid interpolation conditions")
    for index, row in enumerate(rows):
        require(all(row[k] == v for k, v in record["references"][index].items())
                and row["index"] == index and row["phase"] == ("warmup" if index < 2 else "timed")
                and positive(row["seconds"]) and 0 <= row["dense_delta_chi2"] < .2
                and re.fullmatch("[0-9a-f]{64}", row["dense_prediction_sha256"]),
                "Invalid dense CCL control or point")
        scores = (row["delta_chi2"], row["interpolation_delta_chi2"])
        require(all(math.isfinite(x) and x >= 0 for x in scores), "Invalid delta chi2")
        if max(scores) >= .2:
            require(index == len(rows) - 1 and record["passed"] is False
                    and record["complete"] is False and "mean_seconds" not in record,
                    "A failed resolution must stop at the first failing score")
            return None
    require(len(rows) == 12 and record["complete"] is True and record["passed"] is True
            and max(row["interpolation_delta_chi2"] for row in rows)
            == record["max_interpolation_delta_chi2"], "Incomplete interpolation evidence")
    return count


def fastest_grid(records):
    """Rank only a complete three-grid scan with identical inputs and controls."""
    require(sorted(r["interpolation"]["nodes"] for r in records) == [64, 128, 256],
            "Supply the complete 64, 128 and 256 node scan")
    first = records[0]
    controls = ("case", "selection_sha256", "references", "reference_identity", "mask_sha256",
                "precision_sha256", "setting", "implementation", "controls_sha256",
                "machine", "logical_cpus", "binary_sha256", "versions")
    def numerical(record):
        return {k: v for k, v in record["ccl_settings"].items() if k != "high_ell_nodes"}
    passing = []
    baselines = {}
    for record in records:
        require(all(record[k] == first[k] for k in controls)
                and numerical(record) == numerical(first)
                and record["interpolation"]["cap"] == first["interpolation"]["cap"],
                "The resolution scan mixed different benchmark conditions")
        for row in record["rows"]:
            signature = row["dense_prediction_sha256"], row["dense_delta_chi2"]
            require(baselines.setdefault(row["index"], signature) == signature,
                    "The dense references differ across grids")
        if resolution_result(record) is not None:
            ccl_seconds(record, record["case"])
            passing.append(record)
    return min(passing, key=lambda r: r["mean_seconds"], default=None)


def tjpcov_seconds(record):
    """The only matching Fourier geometry here is Roman 3x2pt."""
    require(record["project"] == "roman_fourier" and record["spectra"] == 99
            and record["bands"] == 15 and record["full_entries"] == 1485
            and record["retained_entries"] == 1359 and record["full_blocks"] == 4950,
            "Expected the complete Roman Fourier layout before scale cuts")
    require(record["identity"]["threads"] == 8 and record["all_components_passed"] is True,
            "The eight-thread held-out block checks must pass")
    terms = record["components"]
    require(set(terms) == set(TERMS), "Need Gaussian, SSC and cNG estimates")
    for term in TERMS:
        item = terms[term]
        require(item["holdout_passed"] is True and positive(item["estimate_seconds"]),
                f"Unqualified {term} estimate")
    seconds = sum(terms[k]["estimate_seconds"] for k in TERMS)
    require(math.isclose(seconds, record["total_estimate_seconds"], rel_tol=1e-10),
            "Total TJPCov estimate disagrees with the component estimates")
    return seconds


def render(baseline, ccl, tjpcov):
    """Return a plain Markdown table. Keep unsupported cells empty."""
    text = [
        "# CoCoA performance · v5.11 and the v6.0 candidate", "",
        "**Intel Xeon 6527P** · 1 socket · 24 physical cores · 48 hardware threads · Ubuntu 24.04.5 LTS", "",
        "Each CoCoA time is the mean of ten evaluations after two warmups, with",
        "eight OpenMP threads on eight physical cores and one BLAS thread.",
        "Speedup is the v5.11 time divided by the v6.0 candidate time.", "",
        "| Workload | Survey | Observable | IA or matrix size | v5.11 (s) | v6.0 (s) | Speedup | CCL / TJPCov (s) |",
        "|---|---|---|---|---:|---:|---:|---:|",
    ]
    require(len(baseline) == 15 and len({(r["kind"], r["case"]) for r in baseline}) == 15,
            "Expected 15 distinct CoCoA measurements")
    require(set(ccl).issubset(CASES), "Unrecognized CCL comparison")
    for r in baseline:
        kind, key = r["kind"], r["case"]
        entry = ""
        if kind == "2PCF" and key in ccl:
            entry = f"{ccl_seconds(ccl[key], key):.3f}"
        if kind == "Covariance" and key == "roman_fourier" and tjpcov is not None:
            # Express a projected wall time to two significant digits.
            value = tjpcov_seconds(tjpcov)
            rounded = round(value, 1 - int(math.floor(math.log10(value))))
            entry = f"≈{rounded:,.0f}" if value >= 10 else f"≈{rounded:g}"
        ratio = f"**{r['speedup']}×**" if r["speedup"] else "—"
        cells = [kind, r["survey"], r["observable"], r["model_or_size"],
                 r["v511_s"] or "—", r["v60_s"], ratio, entry]
        text.append("| " + " | ".join(cells) + " |")
    text += ["", "Both CoCoA 2PCF columns use TATT with EMUL2 inputs. Times exclude CAMB",
             "and EMUL2 calculations. DES 3PCF includes BiHalofit. The speedups compare",
             "release workflows with different numerical settings.", "",
             "Covariance times exclude initialization. The DES × Planck covariance",
             "covers optical probes only. DES Cluster 4×2pt + N selects rows from",
             "the full 6×2pt + N covariance.", ""]
    if ccl:
        text += ["[CCL](https://github.com/vivianmiranda/CCL-benchmark) uses shared CAMB",
                 "tables in a separate paired test. Every point must agree with the",
                 "matching CoCoA prediction to Δχ² < 0.2, including both warmups.", ""]
    grids = [(k, v["interpolation"]["nodes"]) for k, v in ccl.items() if "interpolation" in v]
    if grids:
        labels = {row["case"]: row["survey"] for row in baseline if row["kind"] == "2PCF"}
        text += ["For real-space rows marked here, the fastest of 64, 128 and 256 high-ℓ",
                 "nodes also passed Δχ² < 0.2 against dense CCL at every point.",
                 "Interpolation and full-sky bin averaging are timed.",
                 "Selected grids include " + ", ".join(f"{labels[k]} ({n})" for k, n in grids) + ".", ""]
    if tjpcov is not None:
        text += ["[TJPCov](https://github.com/vivianmiranda/tjcovbenchmark) times marked",
                 "≈ estimate the full block calculation from a sample. The Roman Fourier",
                 "estimate uses TJPCov’s native Gaussian, SSC and cNG models. The two",
                 "codes differ in their projection, band weighting and halo prescriptions.", ""]
    text += ["An empty comparison cell means no qualifying result is available."]
    return "\n".join(text) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ccl", type=Path, nargs="*", default=None,
                        help="Passing project measurement JSON files")
    parser.add_argument("--scan", type=Path, nargs=3, action="append", default=[],
                        help="Three high-ell measurement JSONs for one survey. Repeat per survey.")
    parser.add_argument("--tjpcov", type=Path, help="Validated Roman Fourier summary JSON")
    args = parser.parse_args()
    with (DATA / "cocoa.csv").open(encoding="utf-8", newline="") as f:
        baseline = list(csv.DictReader(f))
    files = sorted(DATA.glob("ccl-*.json")) if args.ccl is None else args.ccl
    ccl = {}
    for path in files:
        result = json.loads(path.read_text(encoding="utf-8"))
        require("interpolation" not in result, "Use --scan for interpolation measurements")
        require(result["case"] not in ccl, "Repeated CCL comparison")
        ccl[result["case"]] = result
    scanned = set()
    for scan in args.scan:
        records = [json.loads(path.read_bytes()) for path in scan]
        key = records[0]["case"]
        require(key not in scanned, "Repeated interpolation scan")
        scanned.add(key)
        winner = fastest_grid(records)
        if winner is not None:
            if key in ccl:
                dense = ccl[key]
                require(dense["selection_sha256"] == winner["selection_sha256"]
                        and "interpolation" not in dense, "Mismatched dense timing")
                ccl_seconds(dense, key)
            if key not in ccl or ccl[key]["mean_seconds"] > winner["mean_seconds"]:
                ccl[key] = winner
    tj = args.tjpcov or DATA / "tjpcov-roman_fourier.json"
    estimate = None
    if args.tjpcov or tj.is_file():
        estimate = json.loads(tj.read_text(encoding="utf-8"))
    print(render(baseline, ccl, estimate), end="")


if __name__ == "__main__":
    main()
