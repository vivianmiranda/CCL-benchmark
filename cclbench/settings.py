"""Frozen, cost-ordered CCL settings; CosmoLike named keys are immutable."""
from __future__ import annotations

from dataclasses import dataclass


PASS_DELTA_CHI2 = 0.2
REFERENCE_DELTA_CHI2 = 0.2
ROUND_TRIP_DELTA_CHI2 = 0.005


@dataclass(frozen=True)
class Candidate:
    name: str
    fkem_Nchi: int
    kernel_samples: int
    integration_epsrel: float
    limber_epsrel: float
    limber_rule: int
    pt_nk_per_decade: int
    pt_z_samples: int
    correlation_samples: int

    def ccl_settings(self, *, lmax, method="legendre"):
        return dict(fkem_Nchi=self.fkem_Nchi, fkem_chi_min=None,
            kernel_samples=self.kernel_samples,
            integration_epsrel=self.integration_epsrel,
            limber_epsrel=self.limber_epsrel,
            limber_rule=self.limber_rule,
            pt_nk_per_decade=self.pt_nk_per_decade,
            pt_z_samples=self.pt_z_samples,
            correlation_samples=self.correlation_samples,
            ell_max=int(lmax),
            linear_reference="lens_pivot",
            limber_method="qag_quad", dchi_integration=5.,
            dlogk_integration=.025,
            correlation_method=method)


# Fixed cost order. Timing never chooses a candidate. The last two are the
# independent reference pair. The 0.2 rule decides whether the first passing
# candidate is accepted or the run exits with an error.
CANDIDATES = (
    Candidate("c0", 1000, 256, 1e-4, 1e-4, 4, 160, 301, 15000),
    Candidate("c1", 2000, 512, 5e-5, 5e-5, 4, 160, 451, 20000),
    Candidate("c2", 4000, 1024, 1e-5, 1e-5, 6, 160, 601, 30000),
    Candidate("c3", 8000, 2048, 1e-6, 1e-6, 6, 320, 1201, 60000),
)
BY_NAME = {setting.name: setting for setting in CANDIDATES}
REFERENCE_PAIR = ("c2", "c3")
if tuple(BY_NAME) != tuple(c.name for c in CANDIDATES):
    raise AssertionError("Duplicate CCL candidate name")


def candidate(name):
    try:
        return BY_NAME[name]
    except KeyError as exc:
        raise ValueError(f"Unknown fixed-order CCL candidate {name!r}") from exc
