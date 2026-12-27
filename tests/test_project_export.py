"""Check the installed-project adapter on small independent survey layouts."""
from types import SimpleNamespace
from unittest import TestCase

import numpy as np

from cclbench.project_export import layout


class Layout(TestCase):
    def setUp(self):
        self.like = SimpleNamespace(
            source_ntomo=2, lens_ntomo=2, ggl_exclude=[(1, 0)],
            ntheta=2, theta_min_arcmin=1., theta_max_arcmin=4.,
            ncl=2, l_max_shear=90.,
        )
        # Three shear pairs, three lens-source pairs and two lens autos.
        self.gs = [(0, 0), (0, 1), (1, 1)]
        self.mask = np.array([True] * 22 + [False, False])
        self.reader = SimpleNamespace(
            get_mask=lambda: self.mask,
            get_inv_cov_masked=lambda: np.diag(self.mask.astype(float)),
            get_gs_redshift_bins=lambda: self.gs,
            compute_data_vector_3x2pt_real_sizes=lambda: [12, 6, 4, 2],
            compute_data_vector_3x2pt_fourier_sizes=lambda: [6, 6, 4],
            get_binning_real_space=lambda: np.array([14/9, 28/9]),
            get_binning_fourier_space=lambda: [55., 110.],
        )

    def test_optical_real_space_uses_lens_autos_and_keeps_the_mask(self):
        result = layout(self.reader, self.like, "desy1xplanck_optical")
        np.testing.assert_array_equal(result["ss_pairs"], [(0, 0), (0, 1), (1, 1)])
        np.testing.assert_array_equal(result["gg_pairs"], [(0, 0), (1, 1)])
        np.testing.assert_array_equal(result["gs_pairs"], self.gs)
        np.testing.assert_allclose(result["theta_edges_deg"], np.array([1, 2, 4])/60)
        np.testing.assert_array_equal(result["icov"], np.eye(22))
        self.mask[-1] = True
        with self.assertRaisesRegex(ValueError, "non-optical"):
            layout(self.reader, self.like, "desy1xplanck_optical")

    def test_the_mask_does_not_hide_a_misordered_power_spectrum(self):
        self.gs.reverse()
        with self.assertRaisesRegex(ValueError, "galaxy-shear order"):
            layout(self.reader, self.like, "lsst_y1")

    def test_lensing_cap_applies_only_to_shear_in_fourier_space(self):
        self.mask = np.ones(16, dtype=bool)
        with self.assertRaisesRegex(ValueError, "shear cap"):
            layout(self.reader, self.like, "roman_fourier")
        self.mask[1:6:2] = False
        result = layout(self.reader, self.like, "roman_fourier")
        np.testing.assert_array_equal(result["ell_centers"], [55, 110])
        np.testing.assert_array_equal(result["icov"], np.eye(13))

    def test_rejects_a_full_precision_that_conditions_on_excluded_rows(self):
        self.reader.get_inv_cov_masked = lambda: np.eye(24)
        with self.assertRaisesRegex(ValueError, "outside the mask"):
            layout(self.reader, self.like, "roman_real")
