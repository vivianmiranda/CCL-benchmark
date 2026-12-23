"""Shared LSST Y1 sample and Fourier measurement order.

The survey follows the standalone lsst_y1_3x2pt example. Each row is a
spectrum, with the 20 consecutive bands varying fastest. Keep the galaxy
density and shape samples in separate columns, including the five galaxy
auto-spectra only. This module needs CosmoLike only to generate the two
catalogs. The TJPCov process receives the resulting arrays unchanged.
"""

import numpy as np

AREA_DEG2 = 12300.
LENS_DENSITY = 18.    # total number per square arcminute
SOURCE_DENSITY = 10.
SIGMA_E = 0.26        # dispersion per ellipticity component
COSMOLOGY = dict(
    omegam=0.30, omegab=0.048, H0=68., ns=0.965,
    As_1e9=2.1, mnu=0., w=-1., wa=0.,
)
BIAS = np.array([1.72716, 1.65168, 1.61423, 1.92886, 2.11633])
# The covariance has no intrinsic alignment. Derivatives need nonzero A1
# because its redshift slope cannot change the signal at zero amplitude.
NLA = (0.606102, -1.51541)
NAMES = (
    "As_1e9", "ns", "H0", "omegab", "omegam", "w", "w0pwa",
    *(f"b1_{i}" for i in range(1, 6)), "A1", "eta1",
    *(f"{prefix}_{i}" for prefix in ("dz_l", "dz_s", "m") for i in range(1, 6)),
)

# The last edge is exclusive. Band 19 has 665 integer modes up to ell=3000.
EDGES = np.array([
    20, 26, 33, 42, 54, 70, 90, 116, 148, 191, 245,
    315, 404, 519, 667, 857, 1102, 1415, 1818, 2336, 3001,
], dtype=np.int32)
FIRST, LAST = EDGES[:-1], EDGES[1:] - 1
ELL = np.arange(2, EDGES[-1], dtype=float)
IN_BAND = (FIRST[:, None] <= ELL) & (ELL <= LAST[:, None])


def _operator(weights):
    modes = IN_BAND * weights
    return modes / modes.sum(axis=1, keepdims=True)


OPERATORS = _operator(ELL)                 # TJPCov's bin_cov
NATIVE_OPERATORS = _operator(2 * ELL + 1)  # CosmoLike's mode counts
EFFECTIVE = OPERATORS @ ELL

# CosmoLike's row convention is (observable, first field, second field).
# Lenses are fields 0..4, sources 5..9. The shear B-mode is absent.
ROWS = np.array(
    [(0, i, j) for i in range(5, 10) for j in range(i, 10)]
    + [(2, i, j) for i in range(5) for j in range(5, 10)]
    + [(3, i, i) for i in range(5)],
    dtype=np.int32,
)
MASK = ((ROWS[:, :1] == 0) | (LAST <= 300)).ravel()


def catalogs():
    """Return lens and source tables with z in column 0 and five n(z) columns."""
    from cosmolike_core.analytic_nz import smail_tomographic_nz

    z = np.arange(0.0025, 3.5, 0.005)
    lens = smail_tomographic_nz(
        z_grid=z, z0=0.26, alpha=0.94, sigma_z0=0.03,
        bin_edges=np.linspace(0.2, 1.2, 6),
    )
    source = smail_tomographic_nz(
        z_grid=z, z0=0.13, alpha=0.78, sigma_z0=0.05, n_equal_bins=5,
    )
    return lens, source
