"""Summarize saved quadrature controls, including nearly zero BB tails."""
import argparse
import json
from pathlib import Path
import numpy as np


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory", type=Path)
    a = p.parse_args()
    report = {}
    with np.load(a.directory/"matched.npz") as archive:
        base = dict(archive)
    for name in ("strict", "spline", "spline_fine"):
        with np.load(a.directory/(name+".npz")) as trial:
            if not np.array_equal(base["ell"], trial["ell"]):
                raise ValueError("Different quadrature-control ell grids")
            report[name] = {}
            for key in ("ee", "bb", "gs", "gg"):
                difference = base[key]-trial[key]
                report[name][key] = {
                    "max_pair_relative_l2": float(np.max(np.linalg.norm(difference, axis=1)/
                                                        np.linalg.norm(base[key], axis=1))),
                    "max_absolute_difference_over_largest_signal": float(np.max(abs(difference))/
                                                                        np.max(abs(base[key])))}
    (a.directory/"convergence_summary.json").write_text(json.dumps(report, indent=2)+"\n")


if __name__ == "__main__":
    main()
