#!/usr/bin/env python3
"""Print the native Markdown comparison table shared by both READMEs.

The two CoCoA columns are recorded Xeon measurements. Their displayed
values are rounded, so the original speedup is stored alongside them.
Real-space CCL timings require the full high-ell spline scan. Dense
calculations supply accuracy controls only. Roman Fourier uses exact
band-center samples. Missing evidence leaves an empty Markdown cell.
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
    if "fourier_shear" in record:
        details = record["fourier_shear"]
        centers = details["centers"]
        endpoints = {v for x in centers for v in (math.floor(x), math.ceil(x))}
        require(case == "roman_fourier" and len(centers) > 0
                and all(2 <= x < details["cap"] - 1 for x in centers)
                and sorted(endpoints) == details["integers"]
                and all(row["prediction_sha256"] == row["dense_prediction_sha256"]
                        for row in record["rows"]), "Invalid Fourier endpoints or altered result")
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


def same_fourier(dense, trial):
    """An endpoint-only timing is eligible only for the identical predictions."""
    case = "roman_fourier"
    for record in (dense, trial):
        ccl_seconds(record, case)
    require("fourier_shear" not in dense and "fourier_shear" in trial,
            "Supply a dense control and one band-center replay")
    for key in ("case", "reference_identity", "references", "mask_sha256", "precision_sha256",
                "controls_sha256", "setting", "ccl_settings", "binary_sha256",
                "machine", "logical_cpus", "versions"):
        require(dense[key] == trial[key], f"Fourier control differs in {key}")
    for first, second in zip(dense["rows"], trial["rows"]):
        require(first["point_sha256"] == second["point_sha256"]
                and first["prediction_sha256"] == second["prediction_sha256"]
                == second["dense_prediction_sha256"], "Fourier control prediction changed")
    return trial


def publishable(records):
    """Dense controls remain available for validation only, even if faster."""
    require(set(records) <= set(CASES), "Unrecognized CCL comparison")
    return {case: record for case, record in records.items()
            if ("fourier_shear" if case == "roman_fourier" else "interpolation") in record}


def official_measurements(controls, scans, fourier=None):
    """A missing or rejected scan leaves the corresponding survey unranked."""
    output = {}
    if fourier is not None:
        require("roman_fourier" in controls, "Supply the Roman Fourier control")
        output["roman_fourier"] = same_fourier(controls["roman_fourier"], fourier)
    seen = set()
    for scan in scans:
        key = scan[0]["case"]
        require(key not in seen, "Repeated interpolation scan")
        seen.add(key)
        winner = fastest_grid(scan)
        if winner is None:
            continue
        if key in controls:
            dense = controls[key]
            ccl_seconds(dense, key)
            require(dense["selection_sha256"] == winner["selection_sha256"]
                    and all(ref["prediction_sha256"] == row["dense_prediction_sha256"]
                            for ref, row in zip(dense["rows"], winner["rows"])),
                    "Inconsistent dense control for interpolation")
        output[key] = winner
    return output


def paired_seconds(native, ccl):
    """Use CoCoA timings only when every timed vector matches CCL's reference."""
    case = ccl["case"]
    ccl_seconds(ccl, case)
    require(native["stage"] == "cocoa_measure" and native["passed"] is True
            and native["complete"] is True and native["camb_calculation_timed"] is False
            and ccl["camb_calculation_timed"] is False, "Expected two CAMB-excluded clocks")
    for key in ("case", "model", "provider", "warmups", "timed", "threads", "blas_threads",
                "machine", "logical_cpus", "reference_identity", "references",
                "mask_sha256", "precision_sha256"):
        require(native[key] == ccl[key], f"Cannot pair different {key}")
    rows = native["rows"]
    require(len(rows) == len(ccl["references"]) == 12, "Missing CoCoA predictions")
    for i, (row, reference, peer) in enumerate(zip(rows, ccl["references"], ccl["rows"])):
        require(row["index"] == reference["index"] == i and row["phase"] == reference["phase"]
                == peer["phase"] and positive(row["seconds"])
                and all(peer.get(k) == value for k, value in reference.items())
                and row["prediction_sha256"] == reference["reference_sha256"],
                f"Control vector or input mismatch at point {i}")
    seconds = mean(row["seconds"] for row in rows[2:])
    require(math.isclose(seconds, native["mean_seconds"], rel_tol=1e-10),
            "CoCoA mean disagrees with its individual timings")
    return seconds


def render_pairs(baseline, native, ccl):
    labels = {r["case"]: r["survey"] for r in baseline if r["kind"] == "2PCF"}
    require(set(native) <= set(CASES), "Unknown CoCoA survey")
    ccl = publishable(ccl)
    if not set(native).intersection(ccl):
        return ""
    text = ["## Matched 3×2pt data vectors with TATT", "",
            "Intel Xeon 6527P, Ubuntu 24.04.5 LTS, eight physical cores, one BLAS thread.",
            "Both calculations use the same twelve CAMB inputs. Each mean excludes the",
            "first two predictions, CAMB, file I/O and scoring. The accuracy check includes",
            "all twelve predictions. CoCoA times the production data-vector call. CCL",
            "includes calculator setup, TATT, projection and any interpolation.", "",
            "| Survey | CCL sampling | CoCoA (s) | CCL (s) | CCL / CoCoA | Max Δχ² |",
            "|---|---|---:|---:|---:|---:|"]
    for case in CASES:
        if case not in native or case not in ccl:
            continue
        peer = ccl[case]
        cocoa = paired_seconds(native[case], peer)
        other = ccl_seconds(peer, case)
        if "interpolation" in peer:
            sampling = f'{peer["interpolation"]["nodes"]} high-ℓ nodes'
        else:
            sampling = "Band centers, FKEM endpoints"
        label = labels[case] + (" (optical)" if case == "desy1xplanck_optical" else "")
        text.append(f'| {label} | {sampling} | {cocoa:.3f} | {other:.3f} | '
                    f'{other / cocoa:.1f}× | {peer["max_delta_chi2"]:.5f} |')
    return "\n".join(text) + "\n"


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
    ccl = publishable(ccl)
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
    if "fourier_shear" in ccl.get("roman_fourier", {}):
        text += ["Roman Fourier evaluates the FKEM shear correction at the integer",
                 "neighbors of each low band center. Every masked prediction matches",
                 "the dense calculation bit for bit.", ""]
    grids = [(k, v["interpolation"]["nodes"]) for k, v in ccl.items() if "interpolation" in v]
    if grids:
        labels = {row["case"]: row["survey"] for row in baseline if row["kind"] == "2PCF"}
        text += ["Real-space CCL timings include cubic interpolation of signed spectra",
                 "in ln ℓ and full-sky bin averaging. FKEM keeps every low multipole.",
                 "Each row uses the fastest of 64, 128 and 256 high-ℓ nodes passing",
                 "Δχ² < 0.2 against both CoCoA and dense CCL at all 12 points.",
                 "Dense times serve only as controls.",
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
                        help="Optional dense controls. Supply --scan for each real-space result.")
    parser.add_argument("--scan", type=Path, nargs=3, action="append", default=[],
                        help="Three high-ell measurement JSONs for one survey. Repeat per survey.")
    parser.add_argument("--fourier-brackets", type=Path,
                        help="Roman Fourier endpoint measurement, paired with its dense --ccl control")
    parser.add_argument("--cocoa", type=Path, nargs="+",
                        help="Also show CoCoA versus CCL for identical CAMB project inputs")
    parser.add_argument("--tjpcov", type=Path, help="Validated Roman Fourier summary JSON")
    args = parser.parse_args()
    with (DATA / "cocoa.csv").open(encoding="utf-8", newline="") as f:
        baseline = list(csv.DictReader(f))
    files = sorted(DATA.glob("ccl-*.json")) if args.ccl is None else args.ccl
    controls = {}
    for path in files:
        result = json.loads(path.read_bytes())
        require("fourier_shear" not in result, "Use --fourier-brackets with a dense control")
        require("interpolation" not in result, "Use --scan for interpolation measurements")
        require(result["case"] in CASES and result["case"] not in controls,
                "Unknown or repeated CCL control")
        controls[result["case"]] = result
    scans = [[json.loads(path.read_bytes()) for path in scan] for scan in args.scan]
    trial = json.loads(args.fourier_brackets.read_bytes()) if args.fourier_brackets else None
    ccl = official_measurements(controls, scans, trial)
    tj = args.tjpcov or DATA / "tjpcov-roman_fourier.json"
    estimate = None
    if args.tjpcov or tj.is_file():
        estimate = json.loads(tj.read_text(encoding="utf-8"))
    text = render(baseline, ccl, estimate)
    if args.cocoa:
        native = {}
        for path in args.cocoa:
            record = json.loads(path.read_bytes())
            require(record["case"] not in native, "Repeated CoCoA timing")
            native[record["case"]] = record
        text += "\n" + render_pairs(baseline, native, ccl)
    print(text, end="")


if __name__ == "__main__":
    main()
