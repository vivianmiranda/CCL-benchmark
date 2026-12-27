"""Small, deterministic checks for the sparse multipole table."""

import unittest

import numpy as np

from cclbench.multipole_table import grid, restore


class MultipoleGridTests(unittest.TestCase):
    def test_dense_low_modes_and_geometric_high_support(self):
        cap, lmax, nodes = 6, 256, 9
        ell = grid(lmax, cap, nodes)

        self.assertEqual(ell.ndim, 1)
        self.assertEqual(ell.dtype, np.dtype("float64"))
        np.testing.assert_array_equal(ell[:cap], np.arange(1, cap + 1))
        self.assertEqual(ell[-1], lmax - 1)
        self.assertEqual(len(ell), cap + nodes - 1)
        self.assertTrue(np.all(np.diff(ell) > 0))
        self.assertTrue(np.all(ell == np.floor(ell)))
        np.testing.assert_allclose(
            np.log(ell[cap - 1:]),
            np.linspace(np.log(cap), np.log(lmax - 1), nodes),
            rtol=0,
            atol=0.1,
        )

    def test_rounding_collisions_are_removed(self):
        ell = grid(10, 5, 50)
        np.testing.assert_array_equal(ell, np.arange(1, 10, dtype=np.float64))

    def test_invalid_grid_arguments(self):
        for lmax, cap, nodes in (
            (20, 2, 5),
            (20, 4.5, 5),
            (9, 6, 5),
            (20, 5, 3),
        ):
            with self.subTest(lmax=lmax, cap=cap, nodes=nodes):
                with self.assertRaises(ValueError):
                    grid(lmax, cap, nodes)


class MultipoleRestoreTests(unittest.TestCase):
    def test_signed_cubic_in_log_multipole_and_independent_spectra(self):
        cap = 5
        ell = grid(97, cap, 10)

        def polynomial(multipoles):
            t = np.log(np.asarray(multipoles) / cap)
            return 0.2 * t**3 - 0.7 * t + 0.1

        values = polynomial(ell)
        spectra = {
            "first": np.stack((values, -2.5 * values + 3.2)),
            "second": np.stack((0.003 * values - 2.0,)),
        }
        restored = restore(ell, spectra, cap)
        full_ell = np.arange(1, int(ell[-1]) + 1)
        full_values = polynomial(full_ell)

        self.assertEqual(set(restored), set(spectra))
        expected = {
            "first": np.stack((full_values, -2.5 * full_values + 3.2)),
            "second": np.stack((0.003 * full_values - 2.0,)),
        }
        for name in spectra:
            with self.subTest(name=name):
                self.assertEqual(restored[name].shape, expected[name].shape)
                self.assertTrue(np.all(np.isfinite(restored[name])))
                np.testing.assert_allclose(restored[name], expected[name], rtol=0, atol=1e-10)
                np.testing.assert_array_equal(restored[name][:, :cap], spectra[name][:, :cap])
                np.testing.assert_array_equal(restored[name][:, ell.astype(int) - 1], spectra[name])

        self.assertLess(np.min(restored["first"][0, cap:]), 0)
        self.assertGreater(np.max(restored["first"][0, cap:]), 0)

    def test_missing_low_mode_is_rejected(self):
        cap = 5
        ell = np.delete(grid(80, cap, 9), 2)
        with self.assertRaises(ValueError):
            restore(ell, {"spectrum": np.ones((1, len(ell)))}, cap)

    def test_nonfinite_spectrum_is_rejected(self):
        cap = 5
        ell = grid(80, cap, 9)
        for bad_value in (np.nan, np.inf, -np.inf):
            with self.subTest(bad_value=bad_value):
                values = np.ones((2, len(ell)))
                values[1, -2] = bad_value
                with self.assertRaises(ValueError):
                    restore(ell, {"spectrum": values}, cap)

    def test_wrong_spectrum_width_is_rejected(self):
        cap = 5
        ell = grid(80, cap, 9)
        with self.assertRaises(ValueError):
            restore(ell, {"spectrum": np.ones((2, len(ell) - 1))}, cap)


if __name__ == "__main__":
    unittest.main()
