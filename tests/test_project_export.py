"""Check the installed-project adapter on small independent survey layouts."""
from types import SimpleNamespace
from unittest import TestCase

import numpy as np

from cclbench.project_export import extend_rsd_growth, layout


class GrowthSupport(TestCase):
    def setUp(self):
        # At ell=1 the second RSD lookup extends from chi=6 to chi=10.
        # The growth table spans chi<=8. The first background point past
        # chi=10 has a=0.05 here.
        self.data = dict(a_bg=np.array([.01, .05, .1, .2, 1.]),
                         chi_bg=np.array([16., 12., 8., 6., 0.]),
                         a_growth=np.array([.1, .2, 1.]),
                         growth=np.array([.11, .23, 1.]),
                         growth_rate=np.array([1., .95, .5]),
                         pk_linear=np.arange(3.))

    def test_growth_guard_uses_native_functions_without_replacing_the_table(self):
        original = {k: v.copy() for k, v in self.data.items()}
        guarded = extend_rsd_growth(self.data, [0., 4.], lambda a: 2*a, lambda z: 1+z)
        for key, sample in (("a_growth", .05), ("growth", .1), ("growth_rate", 20.)):
            self.assertEqual(guarded[key][0], sample)
            np.testing.assert_array_equal(guarded[key][1:], original[key])
        self.assertIs(guarded["pk_linear"], self.data["pk_linear"])
        for key, arr in original.items():
            np.testing.assert_array_equal(self.data[key], arr)

    def test_no_extension_when_the_lookup_is_in_range(self):
        def unused(_):
            raise AssertionError("No extra sample expected")
        self.assertIs(extend_rsd_growth(self.data, [0., 1.], unused, unused), self.data)

    def test_growth_guard_never_repairs_a_missing_physical_range(self):
        with self.assertRaisesRegex(ValueError, "entire tracer"):
            extend_rsd_growth(self.data, [0., 10.], float, float)
        with self.assertRaisesRegex(ValueError, "invalid"):
            extend_rsd_growth(self.data, [0., 4.], lambda a: np.nan, float)
        self.data["chi_bg"][:2] = [9., 8.5]
        with self.assertRaisesRegex(ValueError, "supplied background"):
            extend_rsd_growth(self.data, [0., 4.], float, float)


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
