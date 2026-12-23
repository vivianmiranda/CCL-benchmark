# CosmoLike settings behind the November benchmarks

The LSST Y1 comparison and the original-forecast replay use the adjacent
`../cocoa/Cocoa` checkout. The saved LSST Y1 exports match its CoCoA,
CosmoLike core, and LSST Y1 revisions, compiled interface, test helper,
and frozen manifest. The five forecast reports also match the core
revision and binary. These checks found no configuration change requiring
new timings or accuracy measurements for the November results.
[Saved source and configuration audit](../archive/cocoa_comparison/accuracy/results/20261126/source_configuration_audit.json)

## Frozen and high references

The frozen preset supplies the timed CoCoA model. The high preset supplies
the fiducial convergence reference and adds the LSST Y1 test harness's
high-accuracy overrides to the same frozen input configuration.
[Frozen likelihood](https://github.com/SBU-COSMOLIKE/cocoa_lsst_y1/blob/bbdd2117aa131d3dfc308b17eadb9ef248028ad2/tests/frozen/frozen_config_example2.py#L579-L604) ·
[High likelihood overrides](https://github.com/SBU-COSMOLIKE/cocoa_lsst_y1/blob/bbdd2117aa131d3dfc308b17eadb9ef248028ad2/tests/cocoa_test_utils.py#L201-L214) ·
[Frozen CAMB options](https://github.com/SBU-COSMOLIKE/cocoa_lsst_y1/blob/bbdd2117aa131d3dfc308b17eadb9ef248028ad2/tests/frozen/frozen_config_example2.py#L710-L720) ·
[High CAMB overrides](https://github.com/SBU-COSMOLIKE/cocoa-cosmolike-core/blob/75238a28f964c2e892f037c874e895dc6bd2cfcf/cocoa_testing.py#L435-L449)

| Setting | Frozen | High |
|---|---:|---:|
| `accuracyboost` / `internal_accuracyboost` | 1 / 1 | 3 / 2 |
| `integration_accuracy` | 3 | 10 |
| `lmax` | 65,000 | 200,000 |
| `kmax_boltzmann` (Mpc⁻¹) | 5 | 40 |
| CAMB `AccuracyBoost` / `k_per_logint` / `kmax` | 1.05 / 15 / 7.5 | 2 / 50 / 50 |

Both presets use `lmax_nonlimber=200`, with `adopt_limber_gg`,
`adopt_limber_gs`, and both non-Limber early-exit tolerances set to zero.
The saved likelihood JSON leaves `growth_k` and the three per-probe
integration multipliers implicit. The pinned likelihood supplies
`growth_k=0.05` Mpc⁻¹ and `integration_accuracy_ss`,
`integration_accuracy_gs`, and `integration_accuracy_gg` each equal to
`1.0`. [Defaults and forwarding to the native interface](https://github.com/SBU-COSMOLIKE/cocoa_lsst_y1/blob/bbdd2117aa131d3dfc308b17eadb9ef248028ad2/likelihood/_cosmolike_prototype_base.py#L404-L416) ·
[Growth calculation](https://github.com/SBU-COSMOLIKE/cocoa_lsst_y1/blob/bbdd2117aa131d3dfc308b17eadb9ef248028ad2/likelihood/_cosmolike_prototype_base.py#L763-L788)

## Growth, redshift inputs, and the FKEM reference

- LSST Y1 CoCoA derives the shape of the shared growth table from CAMB's
  linear matter power using $D(z)/D(0) = \sqrt{P_\mathrm{lin}(0.05,z)/P_\mathrm{lin}(0.05,0)}$.
  As a check on the saved inputs, reconstructing this ratio from the
  exported linear power tables agrees with the captured growth to a
  maximum relative error of $4.5\times10^{-11}$ for frozen and
  $7.2\times10^{-11}$ for high. [Growth calculation](https://github.com/SBU-COSMOLIKE/cocoa_lsst_y1/blob/bbdd2117aa131d3dfc308b17eadb9ef248028ad2/likelihood/_cosmolike_prototype_base.py#L763-L788)
- The LSST Y1 run uses `photoz_histogram_akima=0` and
  `photoz_interpolation_type=0` for the midpoint reconstruction with a cubic
  spline. Its `photoz_zmid_convention=0` reads the file's redshift column as
  left bin edges and places densities at the cell centers. The forecast
  feeds its SACC sample centers with `photoz_zmid_convention=1` and linear
  interpolation via `photoz_interpolation_type=1`. [LSST Y1 reader options](https://github.com/SBU-COSMOLIKE/cocoa_lsst_y1/blob/bbdd2117aa131d3dfc308b17eadb9ef248028ad2/likelihood/combo_3x2pt.yaml#L39-L48) ·
  [Native midpoint reader](https://github.com/SBU-COSMOLIKE/cocoa-cosmolike-core/blob/75238a28f964c2e892f037c874e895dc6bd2cfcf/cosmolike/redshift_spline.c#L1315-L1335) ·
  [Forecast input mapping](../cocoa_comparison/accuracy/FORECAST.md#forecast-and-reference-models)
- CoCoA anchors the gg auto and ggl separable linear spectrum at
  $a_{p,i}=1/(1+\bar z_i)$, where `zmean(i)` is the mean of the reconstructed
  lens distribution before applying any photo-z shift or stretch. Both the
  FFTLog projection and its Limber subtraction use this same separable
  spectrum, $P_\mathrm{lin}(k,a_{p,i})D^2(a)/D^2(a_{p,i})$.
  The seven archived matched LSST Y1 CCL outputs reconstruct the pivot
  from densely sampled native $n_i(z)$. The forecast archives carry the
  native `zmean` values directly, as does the current LSST Y1 exporter.
  [Fiducial lens mean](https://github.com/SBU-COSMOLIKE/cocoa-cosmolike-core/blob/75238a28f964c2e892f037c874e895dc6bd2cfcf/cosmolike/redshift_spline.c#L2239-L2273) ·
  [gg pivot](https://github.com/SBU-COSMOLIKE/cocoa-cosmolike-core/blob/75238a28f964c2e892f037c874e895dc6bd2cfcf/cosmolike/cosmo2D.c#L10354-L10368) ·
  [ggl split](https://github.com/SBU-COSMOLIKE/cocoa-cosmolike-core/blob/75238a28f964c2e892f037c874e895dc6bd2cfcf/cosmolike/cosmo2D.c#L10704-L10720) ·
  [CCL reproduction](../cocoa_comparison/accuracy/README.md#the-fkem-anchor-and-the-non-limber-residual)

## gg auto Limber quadrature

The native gg auto batch selects its base fixed Gauss–Legendre order using
`abs(integration_accuracy)`. The shared quadrature helper rounds the
scaled order up with `ceil(base_nodes * multiplier)`, with at least one node
per panel. Consequently the saved runs use 1,024 nodes per panel for frozen
and 8,192 for high. The lens mean uses its own unscaled moment rule, with
2,048 and 8,192 nodes respectively.
[gg auto rule](https://github.com/SBU-COSMOLIKE/cocoa-cosmolike-core/blob/75238a28f964c2e892f037c874e895dc6bd2cfcf/cosmolike/cosmo2D.c#L6695-L6719) ·
[Order scaling helper](https://github.com/SBU-COSMOLIKE/cocoa-cosmolike-core/blob/75238a28f964c2e892f037c874e895dc6bd2cfcf/cosmolike/basics.c#L311-L328) ·
[Lens mean moment rule](https://github.com/SBU-COSMOLIKE/cocoa-cosmolike-core/blob/75238a28f964c2e892f037c874e895dc6bd2cfcf/cosmolike/redshift_spline.c#L2179-L2234)

| Absolute integration level | 0 | 1 | 2 | 3 or 4 | 5 | 6 | 7 and above |
|---|---:|---:|---:|---:|---:|---:|---:|
| gg auto Limber base nodes per panel | 128 | 256 | 512 | 1,024 | 2,048 | 4,096 | 8,192 |

## Verify the saved configuration

Run from the benchmark repository root with the existing CCL Python
environment. The script checks the recorded revisions and hashes, compares
the relevant working source files to their Git blobs, verifies the 59
manifest-listed frozen inputs, and checks settings, input hashes, and saved
tables. It reads source and artifacts without initializing a likelihood.

```bash
.local/bin/python cocoa_comparison/accuracy/audit_cosmolike_configuration.py
```
