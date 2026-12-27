"""Compare three high-ell CCL grids against dense CCL and a CoCoA project.

Use the same ordered 12 exports and passing project_timing selection for
both stages. The reference stage replays the dense vectors outside the
clock. Each measure invocation times one resolution in a fresh process.
"""

import argparse
import json
from pathlib import Path
from statistics import mean, median
from time import perf_counter

# Capture the original affinity before any OpenMP library can bind this thread.
from . import project_timing as timing

import numpy as np

from . import multipole_table, run
from .project_screen import bounds

NODES = (64, 128, 256)
# A selection made just before the optional grid was added can also be used.
# The dense replay must still match every prediction hash from that selection.
PRIOR_DENSE = "2b868aab6d77885e58c8aa8c7d5589551fbbc5827be4eea72df1fa7f819db96e"


def selected(saved, common):
    expected = common
    if saved.get("implementation", {}).get("project_timing.py") == PRIOR_DENSE:
        code = {**common["implementation"], "project_timing.py": PRIOR_DENSE}
        expected = dict(common, implementation=code)
    return timing.selected_candidate(saved, expected)


def score(vector, reference, mask, factor):
    """Use the same retained ordering and precision for both comparisons."""
    if (vector.shape != mask.shape or not np.isfinite(vector).all()
            or np.any(vector[~mask]) or reference.shape != vector[mask].shape):
        raise ValueError("Unexpected prediction, retained rows or nonzero masked values")
    delta = factor @ (vector[mask] - reference)
    value = float(delta @ delta)
    if not np.isfinite(value):
        raise ValueError("Nonfinite precision quadratic")
    return value


def check_dense(vector, data, layout, factor, row):
    if timing.array_sha(vector) != row["prediction_sha256"]:
        raise ValueError("Dense prediction differs from the selected CCL calculation")
    delta = score(vector, data["dv_retained"], layout.mask, factor)
    if not delta < timing.THRESHOLD:
        raise ValueError("Dense reference failed against the project")
    return delta


def get_dense(folder, items, expected, factor, options, *, part=None, parts=1):
    """Save disjoint parts, or read and recheck the entire bank before measuring."""
    write = part is not None
    start, end = bounds(part, parts) if write else (0, timing.COUNT)
    bank = []
    for i in range(start, end):
        data, layout = items[i]
        path = folder / f"dense-{i:02d}.npy"
        if not write or path.exists():
            vector = np.load(path, allow_pickle=False)
        else:
            vector = timing.evaluate(data, layout, options)
        delta = check_dense(vector, data, layout, factor, expected[i])
        if write and not path.exists():
            with path.open("xb") as out:
                np.save(out, vector, allow_pickle=False)
        bank.append((vector, delta))
        if write:
            print(f"Dense {i:02d} verified, project delta chi2 {delta:.9g}", flush=True)
    return bank


def measure(items, dense, factor, report, nodes):
    """Time a complete prediction, including grid creation and interpolation."""
    cap = items[0][0]["meta"]["likelihood"]["lmax_nonlimber"]
    options = dict(report["ccl_settings"], high_ell_nodes=nodes)
    knots = multipole_table.grid(options["ell_max"], cap, nodes)
    rows = []
    report.update(rows=rows, complete=False, passed=False, ccl_settings=options,
                  interpolation=dict(nodes=nodes, cap=cap, grid_size=len(knots),
                                     grid_sha256=timing.array_sha(knots),
                                     method="signed cubic in ln(ell)"))
    for i, (data, layout) in enumerate(items):
        baseline, baseline_score = dense[i]
        start = perf_counter()
        vector = timing.evaluate(data, layout, options)
        seconds = perf_counter() - start
        if not np.isfinite(seconds) or seconds <= 0:
            raise ValueError("Invalid prediction time")
        project = score(vector, data["dv_retained"], layout.mask, factor)
        interpolation = score(vector, baseline[layout.mask], layout.mask, factor)
        rows.append(dict(report["references"][i], seconds=seconds,
                         prediction_sha256=timing.array_sha(vector),
                         dense_prediction_sha256=timing.array_sha(baseline),
                         delta_chi2=project, dense_delta_chi2=baseline_score,
                         interpolation_delta_chi2=interpolation))
        print(f"{nodes} nodes, point {i:02d}, {seconds:.6f} s, "
              f"project {project:.9g}, interpolation {interpolation:.9g}", flush=True)
        if max(project, interpolation) >= timing.THRESHOLD:
            return
    if not timing.passed_series(rows):
        raise ValueError("Missing or misordered measurements")
    times = [r["seconds"] for r in rows[timing.WARMUPS:]]
    report.update(complete=True, passed=True, mean_seconds=mean(times),
                  median_seconds=median(times), max_delta_chi2=max(r["delta_chi2"] for r in rows),
                  max_interpolation_delta_chi2=max(r["interpolation_delta_chi2"] for r in rows))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["reference", "measure"])
    parser.add_argument("points", type=Path, nargs="+")
    parser.add_argument("--selection", type=Path, required=True)
    parser.add_argument("--directory", type=Path, required=True)
    parser.add_argument("--part", type=int, default=0)
    parser.add_argument("--parts", type=int, default=1)
    parser.add_argument("--nodes", type=int, choices=NODES)
    args = parser.parse_intermixed_args(argv)
    writing = args.stage == "reference"
    if writing != (args.nodes is None) or (not writing and (args.parts != 1 or args.part != 0)):
        parser.error("--nodes is for measure, --part and --parts are for reference")
    if run._worker_rank()[1] != 1:
        parser.error("Use independent processes, never MPI for timing")
    items, references, factor = timing.load_bank(args.points)
    data, layout = items[0]
    if not layout.real:
        parser.error("Roman Fourier already uses the project band centers")
    identity = timing.ccl_identity()
    common = timing.common_receipt(data, layout, references, identity)
    saved = json.loads(args.selection.read_bytes())
    candidate = selected(saved, common)
    options = timing.candidate_options(candidate, data, layout)
    folder = args.directory
    folder.mkdir(parents=True, exist_ok=True)
    output = folder / f"measure-{args.nodes}.json"
    if not writing and output.exists():
        parser.error("Preserve prior timings by using a fresh directory")
    hardware = timing.timing_hardware(identity)
    dense = get_dense(folder, items, saved["attempts"][-1]["rows"], factor, options,
                      part=args.part if writing else None, parts=args.parts)
    if writing:
        return 0
    report = dict(common, **hardware, stage="measure", setting=candidate.name,
                  ccl_settings=options, selection_sha256=run.sha(args.selection))
    report["implementation"].update(run.implementation_identity(
        "multipole_table.py", "project_interpolation.py"))
    measure(items, dense, factor, report, args.nodes)
    run._atomic_json(output, report)
    # A rejected resolution is expected evidence. An exception must instead
    # stop the campaign, so callers can distinguish it from a failed score.
    return 0 if report["passed"] else 3


if __name__ == "__main__":
    raise SystemExit(main())
