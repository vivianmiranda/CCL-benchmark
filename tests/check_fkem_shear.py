"""Check both CCL tracer routes on a saved pip input with nonzero quadratic IA."""
from argparse import ArgumentParser

import numpy as np

from cclbench import ccl_side
from cclbench.run import _load_npz
from cclbench.settings import candidate


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("prediction")
    args = parser.parse_args()
    data = _load_npz(args.prediction)
    likelihood = data["meta"]["likelihood"]
    assert likelihood["adopt_limber_ss"] == 0
    cap = likelihood["lmax_nonlimber"]
    assert cap > 54 and likelihood["lmax"] > cap + 1
    grid = np.array([1, 2, 3, 20, 52, cap-2, cap-1, cap, cap+1], float)
    settings = candidate("c2").ccl_settings(lmax=likelihood["lmax"])
    for model in ("NLA", "TATT"):
        data["meta"]["model"] = model
        if model == "TATT":
            data["meta"]["point"].update(LSST_A2_1=-1.36, LSST_A2_2=-2.5,
                                         LSST_BTA_1=1.)
        likelihood["adopt_limber_ss"] = 0
        full = ccl_side.evaluate(data, settings, ell=grid)
        likelihood["adopt_limber_ss"] = 1
        limber = ccl_side.evaluate(data, settings, ell=grid)
        for field in ("gg", "gs", "bb"):
            np.testing.assert_array_equal(full[field], limber[field])
        delta = full["ee"] - limber["ee"]
        outside = (grid >= cap) | (grid < 2)
        assert not delta[:, outside].any()
        assert np.any(delta[:, grid == cap-1]) and np.any(delta[:, grid == 2])
        if model == "TATT":
            assert np.any(full["bb"])
            np.testing.assert_allclose(delta, nla, atol=1.e-19, rtol=1.e-12)
        else:
            nla = delta
        print(model, "matched linear shear correction through", cap-1)


if __name__ == "__main__":
    main()
