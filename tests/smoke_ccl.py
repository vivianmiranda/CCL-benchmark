"""Small real-CCL adapter smoke; run with either isolated CCL installation."""
import numpy as np
import pyccl as ccl

from cclbench.ccl_side import evaluate


def main():
    base = ccl.Cosmology(Omega_c=.25, Omega_b=.05, h=.7, sigma8=.8,
                         n_s=.96, m_nu=0., transfer_function="eisenstein_hu")
    a_bg = np.geomspace(1/51, 1, 50)
    a_pk = np.geomspace(1/8, 1, 35)
    k = np.geomspace(1e-4, 10, 40)
    background = dict(a_bg=a_bg,
        chi_bg=ccl.comoving_radial_distance(base, a_bg),
        h_over_h0=ccl.h_over_h0(base, a_bg))
    growth = dict(a_growth=a_bg,
        growth=ccl.growth_factor(base, a_bg),
        growth_rate=ccl.growth_rate(base, a_bg))
    pk = dict(a_pk=a_pk, k_pk=k,
        pk_linear=np.array([ccl.linear_matter_power(base, k, a) for a in a_pk]),
        pk_nonlin=np.array([ccl.nonlin_matter_power(base, k, a) for a in a_pk]))
    z = np.linspace(0, 1.5, 60)
    n = np.exp(-((z-.6)/.2)**2)
    point = dict(LSST_A1_1=.5, LSST_A1_2=0., LSST_B1_1=1.5,
                 LSST_M1=.01, LSST_DZ_S1=0., LSST_DZ_L1=0.)
    data = dict(meta=dict(model="NLA", point=point,
        pars=dict(H0=70., omegam=.3, omegab=.05, omnuh2=0., As=2.1e-9,
                  ns=.96, mnu=0., w=-1., wa=0.),
        likelihood=dict(lmax=4, lmax_nonlimber=5)),
        nz_z=z, nz_source=n[None, :], nz_lens=n[None, :],
        theta_edges_deg=np.array([.1, .2]), mask=np.ones(4, dtype=bool),
        **background, **growth, **pk)
    result = evaluate(data, dict(ell_max=4, kernel_samples=32,
        fkem_Nchi=32, fkem_chi_min=1e-4, integration_epsrel=1e-3,
        limber_epsrel=1e-3), model="NLA")
    assert result["ee"].shape == (1, 3)
    assert result["gg"].shape == (1, 3)
    assert result["gg"][0, 0] != 0  # direct ell=1 calculation
    assert np.array_equal(result["bb"], np.zeros((1, 3)))
    print(result["provenance"])
    print("NLA ell=1..3 smoke passed")


if __name__ == "__main__":
    main()
