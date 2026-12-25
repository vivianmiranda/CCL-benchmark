"""Run under released and PR CCL interpreters after adapter edits."""
import pyccl as ccl

from cclbench.ccl_side import DEFAULTS, ccl_accuracy, negative_control_cases
from cclbench.run import _expected_control_point


def check_negative_control_points():
    point = dict(LSST_B1_1=2., LSST_A2_1=.1, LSST_BTA_1=.2,
                 **{f"LSST_M{i}": i/1000 for i in range(1, 6)})
    data = {"meta": {"point": dict(point)}, "marker": "unchanged"}
    settings = {"fkem_Nchi": 4000}
    for model in ("NLA", "TATT"):
        cases = negative_control_cases(data, settings, model=model)
        for name in ("shear_or_ia_1pct", "shear_bin1_1pct"):
            changed, controls = cases[name]
            assert changed["meta"]["point"] == _expected_control_point(name, point)
            assert changed["meta"] is not data["meta"]
            assert controls == settings
        assert cases["shear_or_ia_1pct"][0]["meta"]["point"]["LSST_M5"] == point["LSST_M5"] + .01
        assert cases["shear_bin1_1pct"][0]["meta"]["point"]["LSST_M5"] == point["LSST_M5"]
    assert data["meta"]["point"] == point


def main():
    check_negative_control_points()
    settings = {**DEFAULTS, "ell_max": 100000}
    before = float(ccl.spline_params.A_SPLINE_MINLOG_PK)
    try:
        with ccl_accuracy(settings, a_pk_min=1/50.99):
            assert ccl.spline_params.A_SPLINE_MINLOG_PK == 1/50.99
            raise ValueError("forced failure")
    except ValueError:
        pass
    assert ccl.spline_params.A_SPLINE_MINLOG_PK == before
    print("CCL growth/P(k) lower-bound setting restored on exception")


if __name__ == "__main__":
    main()
