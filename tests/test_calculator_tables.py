import unittest
from types import SimpleNamespace

import numpy as np

from cclbench.cosmolike_side import calculator_tables


class CalculatorTableTests(unittest.TestCase):
    def test_missing_growth_endpoint_is_exact_norm_node(self):
        zp = np.array([0., 1., 3.])
        zg = np.array([0., 1., 2.8])
        g = np.array([4., 2., 1.02])
        run = SimpleNamespace(H0=70., dz_dchi=np.array([.01, .02, .03]),
            tables=dict(z_2D=zp, z_G=zg, G=g, log10k_2D=np.array([-2., -1.]),
                z_1D=np.array([0., 1., 3.]), chi=np.array([0., 100., 200.]),
                lnP_linear=np.ones(6), lnP_nonlinear=np.ones(6)))
        data = calculator_tables(run, {})
        self.assertEqual(data["a_growth"][0], data["a_pk"][0])
        self.assertAlmostEqual(data["growth"][0], (1/4)/g[0])
        self.assertEqual(data["a_growth"][-1], 1.)
        self.assertEqual(data["pk_linear"].shape, (3, 2))


if __name__ == "__main__":
    unittest.main()
