"""Check TATT assembly against CCL's composite NLA tracer when A2=bTA=0.

This is a model-assembly test, not a cross-code accuracy certification.
"""
import argparse
import json
import numpy as np
from ccl_model import HERE, ccl, calculator, evaluate, load_data, provenance


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("input")
    p.add_argument("--output", required=True)
    a = p.parse_args()
    provenance()
    data = load_data(a.input)
    data["meta"]["point"].update(LSST_A2_1=0., LSST_BTA_1=0.)
    settings = json.loads((HERE/"profiles.json").read_text())["baseline"]
    ell = np.array([20., 60., 120., 198., 250., 500., 1000.])
    result = evaluate(data, settings, "fourier", ell=ell)
    if np.any(result["bb"] != 0):
        raise AssertionError("TATT B modes do not vanish in the NLA limit")
    cosmo = calculator(data)
    z, point = data["nz_z"], data["meta"]["point"]
    ia = .01389/(5e-14*ccl.physical_constants.RHO_CRITICAL)*point["LSST_A1_1"]*((1+z)/1.62)**point["LSST_A1_2"]
    tracers = [ccl.WeakLensingTracer(cosmo, dndz=(z, n), ia_bias=(z, ia),
               use_A_ia=True, n_samples=settings["kernel_samples"]) for n in data["nz_source"]]
    direct = np.array([ccl.angular_cl(cosmo, tracers[i], tracers[j], ell)
                       for i in range(5) for j in range(i, 5)])
    relative_l2 = np.linalg.norm(result["ee"]-direct, axis=1)/np.linalg.norm(direct, axis=1)
    report = dict(test="TATT assembly reduces to composite NLA", ell=ell.tolist(),
        relative_l2_per_pair=relative_l2.tolist(), bb_exactly_zero=True,
        tolerance=1e-3, passed=bool(np.all(relative_l2 < 1e-3)))
    with open(a.output, "w") as f:
        json.dump(report, f, indent=2)
        f.write("\n")
    print(json.dumps(report))
    if not report["passed"]:
        raise AssertionError("TATT->NLA assembly consistency check failed")


if __name__ == "__main__":
    main()
