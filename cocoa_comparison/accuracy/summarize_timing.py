"""Summarize the complete 1/4/8 matrix and check thread-invariant vectors."""
import argparse
import json
from pathlib import Path
import numpy as np


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory", type=Path)
    a = p.parse_args()
    rows = []
    for engine in ("ccl", "cocoa_cfastpt", "cocoa_fastpt"):
        for space in ("fourier", "real"):
            base = None
            for threads in (1, 4, 8):
                path = a.directory/f"{engine}_{space}_{threads}.json"
                report = json.loads(path.read_text())
                if report["busy_machine_override"] or report.get("validation_only"):
                    raise ValueError(f"Not a quiet-machine performance measurement: {path}")
                actual = report.get("provenance", report)["openmp_max_threads"]
                if actual != threads:
                    raise ValueError(f"OpenMP runtime reports {actual} threads, expected {threads}: {path}")
                with np.load(report["vectors"]) as z:
                    vectors = dict(z)
                if base is None:
                    base, base_time = vectors, report["median_s"]
                if vectors.keys() != base.keys():
                    raise ValueError("Different saved-vector layouts across threads")
                maximum = 0.
                for key in vectors:
                    maximum = max(maximum, float(np.linalg.norm(vectors[key]-base[key])/
                        max(np.linalg.norm(base[key]), np.finfo(float).tiny)))
                if maximum > 1e-8:
                    raise ValueError(f"Prediction changes with OpenMP count: {path}, {maximum}")
                rows.append(dict(engine=engine, space=space, threads=threads,
                    mean_s=report["mean_s"], median_s=report["median_s"],
                    min_s=report["min_s"], max_s=report["max_s"],
                    speedup=base_time/report["median_s"],
                    parallel_efficiency=base_time/report["median_s"]/threads,
                    max_relative_l2_change_from_one_thread=maximum))
    (a.directory/"summary.json").write_text(json.dumps(rows, indent=2)+"\n")
    lines = ["| engine | space | threads | median seconds/model | speedup | efficiency |",
             "|---|---|---:|---:|---:|---:|"]
    for row in rows:
        lines.append("| {engine} | {space} | {threads} | {median_s:.4f} | {speedup:.3f} | {parallel_efficiency:.3f} |".format(**row))
    (a.directory/"summary.md").write_text("\n".join(lines)+"\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
