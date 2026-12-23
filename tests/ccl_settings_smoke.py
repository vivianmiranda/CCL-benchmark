"""Run under released and PR CCL interpreters after adapter edits."""
import pyccl as ccl

from cclbench.ccl_side import DEFAULTS, ccl_accuracy


def main():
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
