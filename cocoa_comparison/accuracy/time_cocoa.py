"""Time CoCoA model generation, including CFASTPT or Python FAST-PT.

Uses the same frozen LSST Y1 configuration and point metadata as the exports.
CAMB runs on every new cosmology and is reported separately. The temporary
logp callback returns zero to let Cobaya drive its theory components: this
script benchmarks predictions, never samples or reports a likelihood.
"""
from __future__ import annotations
import argparse
import ctypes
import hashlib
import json
import os
from pathlib import Path
import sys
import types
import numpy as np

from export_cocoa import COCOA, native_batch


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("inputs", nargs="+", type=Path)
    p.add_argument("--pt", choices=["cfastpt", "fastpt", "fastpt-high"], default="cfastpt")
    p.add_argument("--space", choices=["fourier", "real"], default="real")
    p.add_argument("--ell-file", type=Path)
    p.add_argument("--rounds", type=int, default=2)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--allow-busy-timing", action="store_true")
    p.add_argument("--quiet-machine-confirmed", action="store_true")
    p.add_argument("--validate-only", action="store_true",
                   help="Check predictions against saved exports; do not publish timing statistics")
    a = p.parse_args()
    if Path(os.environ.get("ROOTDIR", "")).resolve() != COCOA.resolve():
        p.error(f"Activate exactly {COCOA}")
    if not (a.validate_only or a.allow_busy_timing or a.quiet_machine_confirmed) and os.getloadavg()[0] > 1.5:
        p.error("Machine is busy; defer timing or label it with --allow-busy-timing")
    output = a.output.resolve()
    inputs = [path.resolve() for path in a.inputs]
    data, references = [], []
    for path in inputs:
        with np.load(path) as z:
            data.append((json.loads(str(z["meta"])), np.array(z["ell"])))
            references.append({k: z[k] for k in ("dv", "ee", "bb", "gs", "gg", "mask")})
    if not a.validate_only and len({json.dumps(m["pars"], sort_keys=True) for m, _ in data}) < 2:
        p.error("Supply at least two different cosmologies")
    if len({m["accuracy"] for m, _ in data}) != 1:
        p.error("Every input must have the same CoCoA accuracy setting")
    if a.rounds < 1:
        p.error("--rounds must be positive")
    ell = np.loadtxt(a.ell_file) if a.ell_file else data[0][1]
    if not np.all(np.diff(ell) > 0):
        p.error("Multipoles must be increasing")
    os.chdir(COCOA)
    sys.path.insert(0, str(COCOA/"projects/lsst_y1/tests"))
    import cocoa_test_utils as u
    import cosmolike_lsst_y1_interface as ci
    if not Path(ci.__file__).resolve().is_relative_to(COCOA.resolve()):
        raise RuntimeError("CoCoA binary imported from another checkout")
    u.verify_frozen()
    info = u.load_frozen_info("example2", tatt=True,
        high_accuracy=data[0][0]["accuracy"] == "high", fastpt=a.pt != "cfastpt",
        fastpt_extra_args=u.FASTPT_HIGH_SETTINGS if a.pt == "fastpt-high" else u.FASTPT_LOW_SETTINGS)
    name = "lsst_y1.combo_3x2pt"
    # Replay the exported likelihood options, including the non-Limber settings.
    info["likelihood"][name].update(data[0][0]["likelihood"])
    info["likelihood"][name]["IA_code"] = 0 if a.pt == "cfastpt" else 1
    info["timing"] = True
    model = u.make_model(info)
    likelihood = model.likelihood[name]
    lib = ctypes.CDLL(ci.__file__)
    lib.omp_get_max_threads.restype = ctypes.c_int
    latest = {}
    def prediction(self, **params):
        if a.space == "real":
            latest["dv"] = self.get_datavector(**params)
        else:
            ci.set_omp_threads(int(os.environ.get("OMP_NUM_THREADS", "1")))
            self.set_cosmo_related()
            self.set_lens_related(**params)
            self.set_source_related(**params)
            ee, bb = ci.C_ss_tomo_limber(l=ell)
            latest["ee"] = np.array([ee[:, i, j] for i in range(5) for j in range(i, 5)])
            latest["bb"] = np.array([bb[:, i, j] for i in range(5) for j in range(i, 5)])
            latest["gs"] = native_batch(lib, "C_gs_tomo_ells", ell, 25)
            gg = ci.C_gg_tomo(l=ell)
            latest["gg"] = np.array([gg[:, i, i] for i in range(5)])
        return 0.  # model-generation benchmark, not a statistical evaluation
    likelihood.logp = types.MethodType(prediction, likelihood)
    tl = likelihood.timer
    tc = model.theory["camb"].timer
    tf = model.theory["fastpt"].timer if a.pt != "cfastpt" else None
    if not a.validate_only:
        for m, _ in data[:2]:
            model.logposterior(m["point"], cached=False)
    records, vectors, validation = [], {}, []
    for r in range(1 if a.validate_only else a.rounds):
        for i, (m, _) in enumerate(data):
            if a.validate_only and a.space == "fourier":
                ell = data[i][1]
                vectors[f"round{r}_point{i}_ell"] = ell.copy()
            l0, c0, f0 = tl.time_sum, tc.time_sum, tf.time_sum if tf else 0.
            model.logposterior(m["point"], cached=False)
            ls, cs = tl.time_sum-l0, tc.time_sum-c0
            fs = tf.time_sum-f0 if tf else 0.
            for key, value in latest.items():
                if not np.isfinite(value).all():
                    raise ValueError("Nonfinite generated vector: " + key)
                vectors[f"round{r}_point{i}_{key}"] = value.copy()
                if a.validate_only:
                    ref = references[i][key]
                    if key == "dv":
                        keep = references[i]["mask"].astype(bool)
                        ref, value = ref[keep], value[keep]
                    else:
                        if not np.array_equal(ell, data[i][1]):
                            raise ValueError("Validation requires the exported ell grid")
                    rel = float(np.linalg.norm(value-ref)/max(np.linalg.norm(ref), np.finfo(float).tiny))
                    validation.append(dict(point=i, field=key, relative_l2=rel))
                    if rel > 1e-8:
                        raise ValueError(f"Prediction differs from saved export: {key}, {rel}")
            records.append(dict(round=r, input=str(inputs[i]), prediction_s=ls,
                python_fastpt_s=fs, model_total_s=ls+fs, camb_s=cs))
    report = dict(space=a.space, pt=a.pt, cocoa_root=str(COCOA), interface=ci.__file__,
        accuracy=data[0][0]["accuracy"], warmups=2, evaluations=records,
        cfastpt_included_in_prediction=a.pt == "cfastpt",
        python_fastpt_added_to_total=a.pt != "cfastpt", camb_included=False,
        chi2_included=False, busy_machine_override=a.allow_busy_timing,
        quiet_machine_confirmed=a.quiet_machine_confirmed,
        load_average=os.getloadavg(), threads=os.environ.get("OMP_NUM_THREADS"),
        ell_file=str(a.ell_file) if a.ell_file else None,
        mean_s=float(np.mean([x["model_total_s"] for x in records])))
    report["openmp_max_threads"] = lib.omp_get_max_threads()
    report["inputs"] = [{"path": str(path), "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
                          "meta": m} for path, (m, _) in zip(inputs, data)]
    report["interface_sha256"] = hashlib.sha256(Path(ci.__file__).read_bytes()).hexdigest()
    report["validation_only"] = a.validate_only
    if a.validate_only:
        report.pop("mean_s")
        report.pop("evaluations")
        report["warmups"] = 0
        report["validation"] = validation
    else:
        times = [x["model_total_s"] for x in records]
        report.update(median_s=float(np.median(times)), min_s=float(np.min(times)), max_s=float(np.max(times)))
    output.parent.mkdir(parents=True, exist_ok=True)
    vector_file = output.with_suffix(".vectors.npz")
    np.savez_compressed(vector_file, ell=ell, **vectors)
    report["vectors"] = str(vector_file)
    output.write_text(json.dumps(report, indent=2)+"\n")
    print(json.dumps({"output": str(output), "validation_only": a.validate_only,
                      "mean_s": report.get("mean_s")}), flush=True)


if __name__ == "__main__":
    main()
