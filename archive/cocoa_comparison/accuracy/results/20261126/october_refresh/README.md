# October comparison reruns

These are fresh accuracy calculations with the adjacent compiled CoCoA,
CosmoLike core `75238a2`, and CCL PR #1296 at `647ad4a`. The selected tests
revisit NLA/TATT predictions at w = −1 and −0.9 for LSST Y1 and Roman-Real,
and two difficult October Limber integrals. They do not reproduce the
entire October survey or measure performance. All runs use one OpenMP
thread and one BLAS thread.

[Summary tables](summary.md) · [Machine-readable summary](summary.json) ·
[Reproduction commands](../../../october_refresh/README.md) ·
[Limber inputs and convergence ladders](limber/README.md).

## Predictions and fixed masks

Both codes use the actual power, distance, growth and effective n(z) tables
captured from each CoCoA evaluation. Growth is evaluated at
`k = 0.05 Mpc⁻¹`. Each w value has one NLA and one TATT prediction, with
wa = 0. The LSST Y1 NLA parameters are A1 = 0.606102 and η1 = −1.51541;
Roman-Real uses A1 = 0.6 and η1 = −1.5. The TATT stress parameters for
both surveys are A1 = 0.7, η1 = −1.7, A2 = −1.36, η2 = −2.5, and bTA = 1.
This TATT point differs from the small-TATT fiducial in the main timing
matrix. Full cosmologies, bias values, numerical settings, revisions and
binary hashes are recorded in each export.

For the representative TATT point at w = −0.9:

| Convergence comparison | LSST Y1 Δχ² | Roman-Real Δχ² |
|---|---:|---:|
| Frozen CoCoA vs high-accuracy CoCoA | 0.00364757 | 0.0179677 |
| Matched CCL vs high-accuracy CoCoA | 0.00295143 | 0.0293352 |

The high CoCoA exports apply their native test-harness overrides, including
integration level 10, boosts 3/2, tighter CAMB settings and ℓmax = 200,000.
A separate Roman CCL refinement retains the frozen input tables and
ℓmax = 100,000 while increasing FKEM samples from 2,000 to 4,000, kernels
from 1,024 to 2,048, logarithmic multipole samples from 1,500 to 3,000,
PT k samples per decade from 160 to 320, PT redshift samples from 301 to
601, correlation samples from 15,000 to 30,000, and tightening relative
quadrature tolerances from 1e−5 to 1e−6. Its change from the baseline CCL
vector is **Δχ² = 0.0000202022**; it scores **0.0208352** against frozen
CoCoA. The refreshed LSST run has a strict CoCoA check; the separate
LSST timing-preset refinement remains documented in the main README.

LSST Y1 keeps its fixed M1 mask: **959 of 1,560** entries. Roman-Real keeps
the same mask for NLA and TATT: **1,950 of 2,115** entries, comprising
1,080 shear, 769 ggl and 101 gg values. Its 61 modeled ggl pairs are the
64 possible pairs minus the native configuration's three exclusions.
The lens-bin 8/source-bin 3 pair omitted in the October CCL comparison
retains all **13** angular bins here. No accuracy-dependent cuts are made.

`native` uses CCL's unmodified FKEM linear reference with the same tight
quadrature, sampling and input tables as `matched`. `matched` supplies the
consistent separable linear spectrum at each native lens-bin mean. Both
include non-Limber gg and ggl. `limber` compares the two codes with both
galaxy probes set to Limber. Shear and TATT loop spectra are shared across
the three CCL variants. CCL uses Python FAST-PT for TATT; native CoCoA
uses CFASTPT.

The reported Δχ² uses the full retained residual and the fixed masked
precision matrix. Per-probe scores zero the other residuals, so their sum
need not equal the full score: cross-probe covariance contributes to the
latter. The all-Limber controls retain distinct finite-ℓ RSD approximations,
described below, and should not be interpreted as isolated integration errors.

LSST archives contain real-space vectors and native/CCL point spectra.
Roman archives contain native real-space vectors, shared input tables,
CCL spectra and all three CCL real-space variants. Each score records
the input archive hashes. The summary records the score-report hashes.

## Roman transform and growth diagnostics

The Roman CCL runner uses PR #1296's full-sky bin-averaged Legendre
transform. It also implements a finite-support NG sum for the special
case of an exactly zero terminal spectrum, which the PR's logarithmic
extrapolation cannot handle. That path requires complete integer sampling
of the nonzero support and records every use; it does not drop a pair or
replace its prediction with zero. A regular-spectrum comparison to the PR
and an analytic quadrupole check are required whenever it is used.
All four saved baseline cases used the regular PR transform for every
retained pair in all three projection variants; the refined matched case
also used the regular transform. Their exported n(z)
produces a tiny positive high-ℓ tail for pair 8 × 3, instead of the exact
terminal zeros in the October input. This is an input-dependent outcome,
not evidence that the PR's zero-tail behavior changed.

The Roman exports also save the old growth convention at
`k = 0.0005 Mpc⁻¹`, evaluated from the same CAMB tables. This diagnostic
does not alter the inputs of the main comparison or switch off dark-energy
perturbations. The old/new growth ratio minus one at z = 0.5, 1, 2 is about
−0.065%, −0.131%, −0.255% for w = −1 and −0.556%, −0.851%, −1.146% for
w = −0.9. The model and scale convention therefore matter even with the
same underlying power table.

## Multipole conventions in the real-space comparisons

The refresh uses `l_limber=199` for the LSST Y1 and Roman-Real real-space
vectors. The native CoCoA real-space gg and ggl also apply the non-Limber
correction through ℓ = 199 for a cap of 200. The LSST Y1 point spectra use
`l_limber=198` to match the native CoCoA Fourier entry point, which applies
the correction at integer multipoles below 199. For the gg dipole, CoCoA
evaluates ℓ = 1 directly, while PR #1296's real-space correlation uses
constant extrapolation from the input grid's lowest sample at ℓ = 2. Both
CCL FKEM variants share this extrapolation and the real-space switch.
[CoCoA real-space ggl](https://github.com/SBU-COSMOLIKE/cocoa-cosmolike-core/blob/75238a28f964c2e892f037c874e895dc6bd2cfcf/cosmolike/cosmo2D.c#L1787-L1803) ·
[CoCoA real-space gg](https://github.com/SBU-COSMOLIKE/cocoa-cosmolike-core/blob/75238a28f964c2e892f037c874e895dc6bd2cfcf/cosmolike/cosmo2D.c#L2106-L2123) ·
[CoCoA Fourier gg](https://github.com/SBU-COSMOLIKE/cocoa-cosmolike-core/blob/75238a28f964c2e892f037c874e895dc6bd2cfcf/cosmolike/cosmo2D.c#L10644-L10653) ·
[CCL bin-averaged transform](https://github.com/DhayaaAnbajagane/CCL/blob/647ad4a401f646dec13cebcf32dd0b4d2164eb6b/src/ccl_correlation.c#L624-L670).

## All-Limber clustering baseline

Both codes include linear redshift-space distortions (RSD) in gg for the
hybrid and all-Limber configurations. The exact linear term uses the
second derivative of the spherical Bessel function, with transfer
proportional to $-f j_\ell''$. The all-Limber control uses each code's
finite-ℓ approximation to that transfer. Both sample two radii. Write
$\nu=\ell+1/2$, $\chi_0=\nu/k$, $\chi_1=(\nu+1)/k$, and
$F_i=f(a_i)n_\chi(\chi_i)$, where $a_i=a(\chi_i)$,
$f=d\ln D/d\ln a$, and $n_\chi$ is the density per unit comoving distance.
Expressed in the same distance units, the RSD parts of the two kernels are

$$
\begin{aligned}
W_{\rm CoCoA}
 &= \frac{1+8\nu}{(2\nu+1)^2}F_0
   - \frac{4}{2\nu+3}\sqrt{\frac{2\nu+1}{2\nu+3}}F_1,\\
W_{\rm CCL}
 &= \frac{2\ell+1/4}{\nu^2}F_0
   - \frac{2}{\nu+1}\sqrt{\frac{\nu}{\nu+1}}
     \sqrt{\left|\frac{P(k,a_1)}{P(k,a_0)}\right|}F_1.
\end{aligned}
$$

The coefficients differ at finite ℓ, and CCL includes a shifted-time
power ratio for whichever power table it is integrating. Below the switch
both codes combine the exact linear term with their nonlinear Limber term
and subtract their own linear Limber term. The correction mismatch
therefore includes the different Limber baselines as well as differences
in the exact projection.
[CoCoA RSD kernel](https://github.com/SBU-COSMOLIKE/cocoa-cosmolike-core/blob/75238a28f964c2e892f037c874e895dc6bd2cfcf/cosmolike/radial_weights.c#L189-L242) ·
[CoCoA Limber caller](https://github.com/SBU-COSMOLIKE/cocoa-cosmolike-core/blob/75238a28f964c2e892f037c874e895dc6bd2cfcf/cosmolike/cosmo2D.c#L6339-L6367) ·
[CoCoA hybrid split](https://github.com/SBU-COSMOLIKE/cocoa-cosmolike-core/blob/75238a28f964c2e892f037c874e895dc6bd2cfcf/cosmolike/cosmo2D.c#L10493-L10497) ·
[CCL RSD tracer](https://github.com/DhayaaAnbajagane/CCL/blob/647ad4a401f646dec13cebcf32dd0b4d2164eb6b/pyccl/tracers.py#L888-L897) ·
[CCL Limber kernel](https://github.com/DhayaaAnbajagane/CCL/blob/647ad4a401f646dec13cebcf32dd0b4d2164eb6b/src/ccl_cls.c#L121-L145) ·
[CCL hybrid split](https://github.com/DhayaaAnbajagane/CCL/blob/647ad4a401f646dec13cebcf32dd0b4d2164eb6b/pyccl/nonlimber/_nonlimber_FKEM.py#L485-L491).

Let $r_{\rm L}$ be the cross-code all-Limber real-space residual and
$r_{\Delta}$ the cross-code difference of the hybrid-minus-Limber
corrections. The hybrid residual is $r_{\rm L}+r_{\Delta}$. Its
covariance quadratic includes both squared residuals and the cross term
$2r_{\rm L}^{\mathsf T}\,\mathsf{C}^{-1}r_{\Delta}$. A negative cross
term allows a larger correction mismatch to coexist with closer hybrid
vectors. The hybrid comparison measures the total difference on the fixed
mask, while the all-Limber control shows the offset in the two baselines.
