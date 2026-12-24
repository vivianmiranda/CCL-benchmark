import inspect
from types import SimpleNamespace
import unittest

import numpy as np

from cclbench import cosmolike_side as adapter


class FakeRaw:
    def __init__(self):
        self.fkem_calls = []
        self.limber_calls = []

    def gs_bins(self):
        return np.array([(i, j) for i in range(5) for j in range(5)])

    @staticmethod
    def _cube(ells, offset):
        ells = np.asarray(ells)
        pairs = 10 * np.arange(5)[None, :, None] + np.arange(5)[None, None, :]
        return offset + ells[:, None, None] + pairs

    def C_ss_tomo(self, ells):
        self.fkem_calls.append(tuple(ells))
        return self._cube(ells, 1000), self._cube(ells, 2000)

    def C_ss_tomo_limber(self, ells):
        self.limber_calls.append(tuple(ells))
        return self._cube(ells, 100), self._cube(ells, 200)

    def C_gs_tomo(self, ells):
        return self._cube(ells, 300)

    def C_gg_tomo(self, ells):
        return self._cube(ells, 400)


class AdapterShearTests(unittest.TestCase):
    def test_resolved_fkemspectra_split_once_at_cap_minus_one(self):
        raw = FakeRaw()
        ell, spectra = adapter._spectra(raw, 9, lmax_nonlimber=6,
                                        adopt_limber_ss=0, chunk=4)
        np.testing.assert_array_equal(ell, np.arange(1., 9.))
        self.assertEqual(raw.fkem_calls, [(2., 3., 4.)])
        self.assertEqual(raw.limber_calls, [(5.,), (6., 7., 8.)])
        self.assertEqual(spectra["ee"].shape, (15, 8))
        self.assertEqual(spectra["bb"].shape, (15, 8))
        self.assertEqual(spectra["gs"].shape, (25, 8))
        self.assertEqual(spectra["gg"].shape, (5, 8))
        np.testing.assert_array_equal(spectra["ee"][0],
                                      [0., 1002., 1003., 1004., 105., 106., 107., 108.])
        np.testing.assert_array_equal(spectra["bb"][14],
                                      [0., 2046., 2047., 2048., 249., 250., 251., 252.])
        self.assertEqual(spectra["gg"][0, 0], 401.)

    def test_historical_mode_routes_every_shear_chunk_to_limber(self):
        raw = FakeRaw()
        _, spectra = adapter._spectra(raw, 9, lmax_nonlimber=6,
                                      adopt_limber_ss=1, chunk=3)
        self.assertEqual(raw.fkem_calls, [])
        self.assertEqual(raw.limber_calls, [(2., 3., 4.), (5., 6., 7.), (8.,)])
        np.testing.assert_array_equal(spectra["ee"][0],
                                      [0., 102., 103., 104., 105., 106., 107., 108.])

    def test_historical_choice_is_opt_in(self):
        preset = SimpleNamespace(adopt_limber_ss=0)
        self.assertEqual(adapter._shear_choice(preset, "resolved"), 0)
        self.assertEqual(adapter._shear_choice(preset, "historical_limber"), 1)
        self.assertEqual(adapter._shear_choice(
            SimpleNamespace(adopt_limber_ss=1), "resolved"), 1)
        self.assertEqual(inspect.signature(adapter.evaluate).parameters["shear_mode"].default,
                         "resolved")
        with self.assertRaisesRegex(ValueError, "shear_mode"):
            adapter._shear_choice(preset, "unknown")


if __name__ == "__main__":
    unittest.main()
