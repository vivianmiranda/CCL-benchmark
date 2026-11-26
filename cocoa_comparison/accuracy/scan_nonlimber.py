"""Isolate the lens-bin anchor and FKEM sampling on saved CoCoA spectra."""
import argparse
import json
from pathlib import Path
import numpy as np
from ccl_model import HERE, calculator, ccl, evaluate, load_data, provenance


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("input", type=Path)
    p.add_argument("--output", type=Path, required=True)
    a = p.parse_args()
    data = load_data(a.input)
    provenance()
    profiles = json.loads((HERE/"profiles.json").read_text())
    cosmo = calculator(data)
    chi_min = float(ccl.comoving_radial_distance(cosmo, 1/1.002))
    cases = {
        "native_2000": profiles["baseline"],
        "pivot_2000": dict(profiles["baseline"], linear_reference="lens_pivot"),
        "pivot_4000_kernel1024": dict(profiles["candidate"], linear_reference="lens_pivot"),
        "pivot_2000_chimin_kernel1024": dict(profiles["candidate"], linear_reference="lens_pivot",
                                          fkem_Nchi=2000, fkem_chi_min=chi_min),
        "pivot_8000_chimin_kernel2048": dict(profiles["candidate"], linear_reference="lens_pivot",
                                          fkem_Nchi=8000, fkem_chi_min=chi_min, kernel_samples=2048),
    }
    ell = np.array([2., 5., 10., 20., 30., 50., 70., 100., 150., 190., 198., 199., 200., 250.])
    a.output.mkdir(parents=True, exist_ok=True)
    report = dict(input=str(a.input.resolve()), chi_min_at_z0002_mpc=chi_min,
                  ell=ell.tolist(), residual_unit="percent", cases={})
    for name, settings in cases.items():
        result = evaluate(data, settings, "fourier", ell=ell)
        row = {"settings": result["settings"], "fractional_percent": {}}
        for key in ("gs", "gg"):
            reference = np.array([np.interp(ell, data["ell"], r) for r in data[key]])
            residual = 100*(result[key]/reference-1)
            row["fractional_percent"][key] = residual.tolist()
        np.savez_compressed(a.output/(name+".npz"), ell=ell,
            **{k: result[k] for k in ("ee", "bb", "gs", "gg")},
            meta=json.dumps({"settings": result["settings"], "input_meta": data["meta"]}))
        report["cases"][name] = row
        (a.output/"scan.json").write_text(json.dumps(report, indent=2)+"\n")
        index = np.flatnonzero(ell == 20).item()
        print(name, "ell20 gs(l1,s5), gg(l1), percent:",
              row["fractional_percent"]["gs"][4][index],
              row["fractional_percent"]["gg"][0][index], flush=True)


if __name__ == "__main__":
    main()
