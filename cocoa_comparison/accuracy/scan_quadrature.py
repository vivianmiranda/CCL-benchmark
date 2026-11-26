"""Independent quadrature and separable-reference controls on saved inputs.

The z0_separable control separates consistency of the FKEM subtraction from
the choice of anchor. Spline integration supplies a separate Limber method;
CCL's internal FKEM Limber terms still use qag_quad in this pinned revision.
"""
import argparse
import json
from pathlib import Path
import numpy as np
from ccl_model import HERE, evaluate, load_data, provenance


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("input", type=Path)
    p.add_argument("--output", required=True, type=Path)
    a = p.parse_args()
    data = load_data(a.input)
    prov = provenance()
    base = json.loads((HERE/"profiles.json").read_text())["baseline"]
    matched = {**base, **json.loads((HERE/"matched.json").read_text())}
    ell = np.array([2, 5, 10, 20, 50, 100, 150, 198, 199, 200, 250, 500, 1000, 2000, 5000.])
    cases = {
        "matched": matched,
        "native_same_quadrature": dict(matched, linear_reference="native"),
        "z0_separable": dict(matched, linear_reference="z0_separable"),
        "strict": dict(matched, limber_epsrel=1e-7, integration_epsrel=1e-7),
        "spline": {**matched, **json.loads((HERE/"quadrature_spline.json").read_text())},
        "spline_fine": {**matched, **json.loads((HERE/"quadrature_spline_fine.json").read_text())},
    }
    a.output.mkdir(parents=True, exist_ok=True)
    np.savetxt(a.output/"ell.txt", ell, fmt="%.17g")
    report = dict(input=str(a.input.resolve()), provenance=prov,
                  ell=ell.tolist(), residual_unit="percent", cases={})
    first = None
    for name, settings in cases.items():
        result = evaluate(data, settings, "fourier", ell=ell)
        if first is None:
            first = result
        row = dict(settings=result["settings"], fractional_percent={},
                   relative_l2_change_from_matched={})
        for key in ("ee", "bb", "gs", "gg"):
            reference = np.array([np.interp(ell, data["ell"], r) for r in data[key]])
            row["fractional_percent"][key] = (100*(result[key]/reference-1)).tolist()
            row["relative_l2_change_from_matched"][key] = (
                np.linalg.norm(result[key]-first[key], axis=1)/np.linalg.norm(first[key], axis=1)).tolist()
        np.savez_compressed(a.output/(name+".npz"), ell=ell,
            **{k: result[k] for k in ("ee", "bb", "gs", "gg")},
            meta=json.dumps({"settings": result["settings"], "input_meta": data["meta"]}))
        report["cases"][name] = row
        (a.output/"scan.json").write_text(json.dumps(report, indent=2)+"\n")
        i = np.flatnonzero(ell == 20).item()
        print(name, {k: row["fractional_percent"][k][pair][i]
                     for k, pair in (("gs", 4), ("gg", 0))}, flush=True)


if __name__ == "__main__":
    main()
