"""Multipole sampling for the real-space CCL project benchmark."""

from numbers import Integral

import numpy as np
from scipy.interpolate import CubicSpline


def fourier_fkem_modes(centers):
    """Only the integer endpoints of each linear interpolation have weight."""
    centers = np.asarray(centers, dtype=float)
    if (centers.ndim != 1 or centers.size == 0 or not np.isfinite(centers).all()
            or centers.min() < 2.):
        raise ValueError("Expected finite Fourier shear multipoles >= 2")
    ell = np.unique(np.r_[np.floor(centers), np.ceil(centers)])
    # CCL enters FKEM only if its first requested ell is below the switch.
    # For a single integer center, include an adjacent mode for that check.
    if len(ell) == 1:
        return np.array([2., 3.]) if ell[0] == 2 else np.array([ell[0] - 1, ell[0]])
    return ell


def grid(lmax, cap, nodes):
    """Keep every low multipole and both endpoints of the high-ell interval."""
    if (not all(isinstance(x, Integral) for x in (lmax, cap, nodes))
            or cap < 3 or lmax <= cap + 3 or nodes < 4):
        raise ValueError("Expected integer cap >= 3, lmax > cap + 3 and nodes >= 4")
    # The first spline knot is already in the Limber regime. In particular,
    # no non-Limber correction is carried across the switch by the spline.
    high = np.unique(np.rint(np.geomspace(cap, lmax - 1, nodes)))
    if high.size < 4:
        raise ValueError("Too few distinct high multipoles")
    return np.concatenate((np.arange(1., cap), high))


def restore(ell, spectra, cap):
    """Reconstruct each signed spectrum on the full integer Legendre grid."""
    ell = np.asarray(ell)
    if (not isinstance(cap, Integral) or cap < 3 or ell.ndim != 1 or ell.size < cap + 3
            or not np.isfinite(ell).all() or np.any(ell != np.rint(ell))
            or not np.all(np.diff(ell) > 0)
            or not np.array_equal(ell[:cap], np.arange(1, cap + 1))):
        raise ValueError("Expected all low multipoles and distinct integer spline knots")

    indices = ell.astype(np.intp) - 1
    x = np.log(ell[cap - 1:])
    target = np.log(np.arange(float(cap + 1), ell[-1] + 1))
    full = {}
    for key, values in spectra.items():
        values = np.asarray(values)
        if (values.ndim != 2 or values.shape[1] != ell.size
                or not np.isrealobj(values) or not np.isfinite(values).all()):
            raise ValueError(f"Invalid multipole rows for {key}")
        # TATT cross-spectra can change sign. Take the log of ell only.
        spline = CubicSpline(x, values[:, cap - 1:], axis=1, extrapolate=False)
        result = np.empty((len(values), int(ell[-1])))
        result[:, cap:] = spline(target)
        # Copy the direct values exactly, including the entire FKEM range.
        result[:, indices] = values
        if not np.isfinite(result).all():
            raise ValueError(f"Nonfinite interpolation for {key}")
        full[key] = result
    return full
