#!/usr/bin/env python3
"""Reproduce a real survey comparison from a CoCoA export in an isolated CCL environment.

Prepare the inputs from the benchmark root in the activated CoCoA environment:

    mkdir -p runs
    python -m cclbench.project_export --cocoa "$ROOTDIR" --project lsst_y1 --output runs/lsst-bank

Time the production getter in that same CoCoA shell:

    OMP_NUM_THREADS=8 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 taskset -c 0-7 python -m cclbench.project_cocoa --cocoa "$ROOTDIR" --output runs/lsst-native.json runs/lsst-bank/*-TATT-CAMB-??.npz

Then use the benchmark's CCL PR #1296 interpreter on the same physical cores:

    python scripts/compare_survey.py runs/lsst-bank runs/lsst-result --cpus 0-7 --cocoa-record runs/lsst-native.json

Each grid receives a new process, two warmups and ten timed cosmologies.
The scripts check affinity, OpenMP, BLAS and the 0.2 accuracy threshold.
Real-space dense predictions serve only as accuracy controls. The reported
clock includes spline construction, reconstruction and the full transform.
"""

import argparse
import json
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("bank", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--cocoa-record", type=Path,
                        help="Verified project_cocoa JSON for the paired CAMB comparison")
    parser.add_argument("--cpus", required=True, help="taskset list of eight physical cores")
    args = parser.parse_args()
    output = args.output.resolve()
    bank = args.bank.resolve()
    points = sorted(bank.glob("*-TATT-CAMB-??.npz"))
    if len(points) != 12 or not (bank / "manifest.json").is_file():
        parser.error("Supply the directory created by project_export")
    if output.exists():
        parser.error("Choose a new output directory")
    output.mkdir(parents=True)
    env = dict(os.environ, OMP_NUM_THREADS="8", OMP_THREAD_LIMIT="8",
               OMP_PROC_BIND="close", OMP_PLACES="cores", OMP_DYNAMIC="FALSE",
               MKL_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", BLIS_NUM_THREADS="1",
               NUMEXPR_NUM_THREADS="1", OPENBLAS_DEFAULT_NUM_THREADS="1")

    def invoke(*argv, allow_reject=False):
        child = subprocess.run(["taskset", "-c", args.cpus, sys.executable, "-B", *argv],
                               env=env, cwd=ROOT)
        if not (allow_reject and child.returncode == 3):
            child.check_returncode()

    selected, dense = output / "select.json", output / "measure.json"
    invoke("-m", "cclbench.project_timing", "select", "--output", selected,
           "--save-dense", output / "vectors", *points)
    render = ["scripts/render_performance_table.py", "--ccl"]
    if json.loads(selected.read_bytes())["case"] == "roman_fourier":
        invoke("-m", "cclbench.project_timing", "measure", "--output", dense,
               "--selection", selected, *points)
        render.append(dense)
        brackets = output / "measure-brackets.json"
        invoke("-m", "cclbench.project_timing", "measure", "--fourier-brackets",
               "--output", brackets, "--selection", selected, *points)
        render.extend(["--fourier-brackets", brackets])
    else:
        study = ["-m", "cclbench.project_interpolation"]
        vectors = output / "vectors" / json.loads(selected.read_bytes())["setting"]
        inputs = ["--selection", selected, "--directory", vectors, *points]
        render.append("--scan")
        for nodes in (64, 128, 256):
            invoke(*study, "measure", "--nodes", str(nodes), *inputs, allow_reject=True)
            render.append(vectors / f"measure-{nodes}.json")
    if args.cocoa_record:
        render.extend(["--cocoa", args.cocoa_record.resolve()])
    invoke(*render)


if __name__ == "__main__":
    main()
