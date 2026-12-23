# CoCoA and DESC-CCL 3×2pt benchmark

This benchmark compares the adjacent CoCoA/CosmoLike build with DESC-CCL
PR #1296 for cosmic shear, galaxy–galaxy lensing (ggl), and galaxy clustering
(gg). It includes a replay on the Firecrown tester’s forecast bandpowers and
a shared-input comparison on the LSST Y1 full Fourier grid and real-space
data vector. Fresh LSST Y1 and Roman-Real accuracy tests also revisit the
October NLA/TATT comparisons and difficult Limber integrals with the current
CosmoLike build.

## Firecrown tester versus benchmark TATT preset

This compares the specific factory in
[`LSSTDESC/firecrown_3x2pt_forecast`](https://github.com/LSSTDESC/firecrown_3x2pt_forecast/blob/5df4c7ba27ea524e55c494f2010dd269b1ba5ca0/forecast_3x2pt.py)
with this benchmark's validated TATT preset. **Both calculations use CCL.**
The tester's choices are not presented as CCL's recommended defaults, and
this comparison does not assess those recommendations.

Both calculations use the tester's **540 Fourier bandpowers**
from 15 shear EE, 7 ggl, and 5 gg spectra with 20 windows each. The Δχ²
column uses the forecast SACC covariance at the fiducial cosmology and the
strict CoCoA reference from the LSST Y1 test harness.

| Calculation | Δχ² vs strict CoCoA | 1 thread (s) | 4 threads (s) | 8 threads (s) |
|---|---:|---:|---:|---:|
| Firecrown tester (as configured) | 535.787902 | 1.35880 | 0.46681 | 0.32062 |
| Benchmark TATT preset (CCL + FAST-PT) | 0.0324528 | 36.12686 | 15.31081 | 11.89604 |

The direct tester-versus-benchmark difference is **Δχ² = 529.095853**.
The **0.2** numerical agreement target applies to the matched benchmark
CCL–CoCoA calculation. The Firecrown tester uses linear
alignment (NLA), all-Limber projection, and Eisenstein–Hu plus halofit.
The benchmark TATT preset uses exported CAMB tables, tidal alignment and tidal
torquing (TATT), and non-Limber gg and ggl. The reported difference combines
the physics and numerical settings of the complete models.
[Forecast setup and parameter mapping](cocoa_comparison/accuracy/FORECAST.md).

The timings were measured on an Apple M2 Pro on 2026-11-26. Each value
is the mean seconds per model across five distinct cosmologies after two
untimed warm-ups. The columns are OpenMP thread counts, with BLAS fixed at
one thread. Imports, disk reads, and saving predictions are outside the timers.

| Timer | Work included |
|---|---|
| Firecrown tester | Evaluation of the original factory's likelihood, including Eisenstein–Hu/halofit preparation, parameter updates, spectra, bandpower windows, and the likelihood quadratic. Factory construction and reset are outside the timer. |
| Benchmark TATT preset | Calculator construction from in-memory CAMB tables, tracers, Python FAST-PT, spectra, and bandpower windows. CAMB generation and the likelihood quadratic are outside the timer. |
| Native CoCoA forecast | Native projection, CFASTPT, bandpower windows, and the likelihood quadratic. The CAMB-inclusive posterior evaluation is recorded separately. |

Native CoCoA at the frozen timing preset takes **2.99310 / 0.92383 /
0.60500 s** at 1/4/8 threads. Its CAMB-inclusive evaluation takes **4.76588 /
1.62961 / 1.13063 s**. The strict CoCoA export supplies the fiducial
accuracy reference. CoCoA computes all 25 ggl pairs internally before
selecting the 7 forecast pairs.

The tester replay retains Firecrown's sparse logarithmic multipole
interpolation. The benchmark TATT calculation evaluates every integer
multipole with a nonzero window weight from 20 to 2000 before applying the
windows. Its runtime gives the cost of that validated preset. The benchmark
leaves open how much the grid can be thinned while satisfying the 0.2 target.
[Individual timings, saved vectors and numerical checks](archive/cocoa_comparison/accuracy/results/20261126/forecast/summary.json).

![Firecrown tester and benchmark TATT configurations on 540 bandpowers](archive/cocoa_comparison/accuracy/results/20261126/forecast/comparison.png)

## LSST Y1 full-grid Fourier and real space

The shared-input LSST Y1 comparison measures complete TATT predictions with
non-Limber gg and ggl, using the same CoCoA CAMB tables on both sides.
Times are seconds per model on the same M2 Pro, averaged over five distinct
cosmologies after two warm-ups, with BLAS fixed to one thread.

| Implementation | Workload | 1 OpenMP thread (s) | 4 threads (s) | 8 threads (s) |
|---|---|---:|---:|---:|
| CCL + Python FAST-PT | Fourier stage | 69.65566 | 27.70097 | 20.80261 |
| CCL + Python FAST-PT | Real-space total | 71.01461 | 28.12558 | 21.08586 |
| CoCoA + CFASTPT | Fourier | 1.51581 | 0.48953 | 0.33989 |
| CoCoA + CFASTPT | Real space | 0.56670 | 0.19174 | 0.13806 |
| CoCoA + Python FAST-PT | Fourier | 1.90137 | 0.88675 | 0.73413 |
| CoCoA + Python FAST-PT | Real space | 0.92668 | 0.56798 | 0.52806 |

The Fourier workload computes all 45 LSST Y1 pairs (15 shear, 25 ggl and
5 gg), plus 15 shear BB spectra, on a common point grid. The CCL Fourier
and real-space times come from the same evaluation. The first stops after
the spectra and the second includes the full-sky, theta-bin-averaged transform.
CoCoA uses its native batch functions for Fourier and its production
prediction for real space. [Shared Fourier grid](archive/cocoa_comparison/accuracy/results/20261126/timing_quiet_five/fourier_ell.txt).

All six rows include the relevant FAST-PT or CFASTPT computation. CCL
rebuilds its cosmology calculator, tracers, and FAST-PT calculation for each
model. Each CoCoA Python FAST-PT row adds its theory component time to the
native prediction time. CAMB, imports, disk I/O, and the likelihood
quadratic are outside all timers in this matrix.

The saved real-space CCL and CoCoA+CFASTPT predictions pass Δχ² < 0.2
at every timed cosmology and thread count, with a maximum of **0.00622544**.
The timing report also checks the OpenMP runtime's thread count and vector
consistency across 1/4/8 threads.
[Individual timings and thread checks](archive/cocoa_comparison/accuracy/results/20261126/timing_quiet_five/summary.json) ·
[Timed-vector accuracy](archive/cocoa_comparison/accuracy/results/20261126/timing_quiet_five/accuracy_timed_vectors.json).

![LSST Y1 full-grid Fourier and real-space timings by OpenMP thread count](archive/cocoa_comparison/accuracy/results/20261126/timing_quiet_five/timing.png)

## Numerical settings

Both comparisons use the matched CCL preset with their respective multipole
grids and model inputs. The preset starts with `baseline` and applies the
matched overrides. [Profiles](cocoa_comparison/accuracy/profiles.json) ·
[Matched overrides](cocoa_comparison/accuracy/matched.json).

| Component | Matched CCL setting |
|---|---|
| Non-Limber gg and ggl | FKEM, `fkem_Nchi=2000`, `fkem_chi_min=None`, `l_limber=198` for the CoCoA cap of 200 |
| FKEM linear reference | Per-lens-bin separable spectrum used in the exact term and Limber subtraction |
| Tracer lensing kernels | `n_samples=1024` |
| Limber and general quadrature | `qag_quad`, Limber Gauss–Kronrod rule 6 (61 points per adaptive interval), relative tolerances `1e-5` |
| Full Fourier grid for real-space transforms | Every integer ℓ from 2 to 399, then 1500 logarithmic samples from 400 to 65000, cast to integers and deduplicated |
| Real-space transform | PR #1296, `method="legendre"`, lower and upper theta edges, `N_ELL_CORR=15000`, `ELL_MAX_CORR=65000` |
| TATT/FAST-PT | 160 k samples per decade over `log10k=[-5,2.3]`, 301 redshifts over 0–6, extrapolation `[-6,3]`, padding 1, `P_window=[0.2,0.2]`, `C_window=0.65` |
| Shared inputs | Native CoCoA CAMB power and background tables, growth at `k=0.05 Mpc⁻¹`, and sampled effective n(z) |

The October-test refresh below uses `l_limber=199` for real-space vectors,
matching the native real-space correction through ℓ = 199. The native
point-spectrum wrapper instead stops at ℓ = 198. The saved timing matrix
and its accuracy checks retain their original setting of 198; they have
not been relabeled as measurements of the refreshed configuration.
[Multipole conventions](archive/cocoa_comparison/accuracy/results/20261126/october_refresh/README.md#multipole-conventions-in-the-real-space-comparisons).

The LSST Y1 matched model uses TATT EE and BB, linear galaxy bias,
redshift-space distortions in gg, and a ggl split with linear IA in the
non-Limber term and the additional TATT terms in Limber. Photo-z shifts,
shear-calibration shifts, magnification, point masses, and baryonic feedback
are zero in this comparison. The forecast uses its own n(z), magnification,
parameters, and selected spectra.
[LSST Y1 model conventions](cocoa_comparison/accuracy/README.md) ·
[Forecast nuisance and IA mapping](cocoa_comparison/accuracy/FORECAST.md).

The frozen CoCoA LSST Y1 configuration uses integration level 3, boosts 1/1,
a real-space cutoff of 65000, a non-Limber cap of 200, and zero non-Limber
early-exit tolerances. Its high-accuracy convergence reference uses the
native test-harness overrides, including level 10, boosts 3/2, a cutoff of
200000, and tighter CAMB settings. The gg Fourier batch quadrature has 1024
base fixed nodes at level 3 and 8192 at level 10, before its per-probe
multiplier. The LSST Y1 interface sets a default multiplier of one for each probe.
[CosmoLike configuration and source audit](docs/COSMOLIKE_CONFIGURATION.md).

## Numerical validation

The statistic is the covariance-weighted quadratic of the difference
between two theory vectors,

$$
\Delta\chi^2 = (d_1-d_2)^T C^{-1}(d_1-d_2).
$$

The forecast uses its 540-bandpower SACC covariance. LSST Y1 real-space scores
use the fixed M1 mask and precision matrix for **959 retained entries**.
Full-grid Fourier residuals are checked per spectrum and multipole, outside
the real-space covariance calculation.

### LSST Y1 and Roman-Real: refreshed October cases

The current-build rerun covers NLA and the October TATT stress point at
w = −1 and −0.9, with wa = 0, shared CoCoA CAMB tables, and growth at
`k = 0.05 Mpc⁻¹`. The real-space scores use **959 LSST Y1** and
**1,950 Roman-Real** retained entries on fixed masks. Each entry below is
Δχ² against the corresponding frozen CoCoA prediction.

| Survey | IA | w | Native FKEM | Matched reference | Both codes Limber |
|---|---|---:|---:|---:|---:|
| LSST Y1 | NLA | -1 | 0.0120778 | 0.0049821 | 0.153489 |
| LSST Y1 | NLA | -0.9 | 0.0199293 | 0.00391293 | 0.153972 |
| LSST Y1 | TATT | -1 | 0.0121278 | 0.00503369 | 0.153474 |
| LSST Y1 | TATT | -0.9 | 0.0199935 | 0.00394816 | 0.153988 |
| Roman-Real | NLA | -1 | 0.0353356 | 0.0230631 | 0.0289376 |
| Roman-Real | NLA | -0.9 | 0.0334616 | 0.020735 | 0.0264292 |
| Roman-Real | TATT | -1 | 0.0354728 | 0.02322 | 0.0291186 |
| Roman-Real | TATT | -0.9 | 0.0335962 | 0.0208774 | 0.026599 |

All eight cases pass Δχ² < 0.2 for matched FKEM, native FKEM, and all-Limber.
The native-FKEM control shares the
matched calculation's tight quadrature and sampling and changes only the
linear reference. The all-Limber comparison retains different finite-ℓ
RSD approximations in the two codes, so its residual is not a pure
quadrature error.

For TATT at w = −0.9, frozen versus high-accuracy CoCoA gives
**0.003648** for LSST Y1 and **0.017968** for Roman-Real. Matched CCL versus
those high-accuracy references gives **0.002951** and **0.029335**,
respectively. These are fixed-point accuracy runs; the timing tables above
remain the separate five-evaluation measurements.
For Roman TATT at w = −0.9, jointly refining CCL's FKEM, kernel, multipole
and PT sampling and tightening quadrature changes the result by only
**Δχ² = 0.0000202** on the same frozen inputs.

Roman keeps all 13 angular bins for lens-bin 8/source-bin 3, which the
October CCL comparison omitted. With the current exported n(z), its tiny
positive high-ℓ tail allows the PR transform to evaluate the pair without
a workaround. This is an input-dependent result, not a fix to CCL. The
Roman run uses its native ℓ cutoff of 100,000; the LSST run uses 65,000.
[Saved vectors, exact settings, convergence controls and conventions](archive/cocoa_comparison/accuracy/results/20261126/october_refresh/README.md).

![Fresh LSST Y1 and Roman-Real NLA/TATT accuracy against CoCoA](archive/cocoa_comparison/accuracy/results/20261126/october_refresh/projection_comparison.png)

### LSST Y1 timing-preset convergence

| LSST Y1 real-space check | Reference | Δχ² |
|---|---|---:|
| Fiducial CCL, native FKEM with baseline sampling | High-accuracy CoCoA | 0.0221191 |
| Fiducial CCL, matched timing preset | High-accuracy CoCoA | 0.00208736 |
| Fiducial CCL, jointly refined matched preset | High-accuracy CoCoA | 0.00160115 |
| Fiducial matched CCL, timing preset | Jointly refined matched CCL | 0.000457124 |
| Fiducial frozen CoCoA | High-accuracy CoCoA | 0.00340909 |
| Ωm = 0.25 | Frozen CoCoA | 0.00346590 |
| Ωm = 0.35 | Frozen CoCoA | 0.00622544 |
| nₛ = 0.92 | Frozen CoCoA | 0.00400455 |
| nₛ = 1.01 | Frozen CoCoA | 0.00379413 |
| TATT stress point | Frozen CoCoA | 0.00393542 |

The native-FKEM control uses the same high-accuracy CAMB inputs, TATT,
non-Limber gg and ggl, and real-space covariance as the matched fiducial.
The joint refinement increases FKEM sampling to 8000, kernel sampling to 2048,
and the real-space cutoff to 200000, doubles PT k sampling, raises redshift
and multipole sampling, and tightens quadrature. A separate quadrature scan
varies adaptive tolerances and tests an independent spline integration.
These checks quantify numerical sensitivity at the saved points.
[Convergence reports, settings and saved vectors](archive/cocoa_comparison/accuracy/results/20261126/README.md).

Python FAST-PT and CFASTPT in the same CoCoA model agree at Δχ² =
**8.18×10⁻⁹** at the fiducial and **2.49×10⁻⁶** at the TATT stress point.
The TATT assembly passes its NLA-limit check, and both CoCoA timing
callbacks reproduce the saved real-space and Fourier exports.
[Implementation checks](archive/cocoa_comparison/accuracy/results/20261126/README.md#files-and-provenance).

The real-space plot normalizes residuals by marginal standard deviations
from the masked precision matrix. The Fourier plot illustrates EE, BB,
ggl, and gg residuals for representative pairs. The saved reports cover
every pair.

![LSST Y1 matched real-space residuals normalized by marginal standard deviation](archive/cocoa_comparison/accuracy/results/20261126/figures/fid_matched_high.real.png)

![LSST Y1 matched Fourier spectra and relative residuals with the non-Limber region shaded](archive/cocoa_comparison/accuracy/results/20261126/figures/fid_matched_high.fourier.png)

### Limber quadrature on the difficult October inputs

The rerun uses two selected failure cases from October, with current CCL
and CosmoLike: the frozen PR #1313 distributions and a stress input with a
15% shared narrow population (σ_z = 0.003). At ℓ = 355.655882, the density-only
cross-spectrum of lens bins 4 × 5 gives:

| Input | 41-point QAG, `1e-4` | Matched 61-point QAG, `1e-5` | Spline at tested sampling |
|---|---:|---:|---:|
| Frozen PR #1313 | −4.02246% | +0.00093664% | −0.00128723% |
| Narrow stress input | −78.75055% | +0.00001316% | −80.78402% |

These are signed errors against an independent CQUAD integration of the
same CCL integrand, checked with interval subdivision. Replaying the
41-point native integrals through the linked GSL library returns status 0
despite the errors. The matched rule resolves both
cases. This tests selected difficult inputs, not their frequency in a
forecast or CCL's recommended configuration.

CoCoA needs a convergence check too. For its ordinary gg auto-spectra with
RSD, increasing the quadrature to 256 nodes per panel still leaves a
**37.57%** maximum change from the 16,384-node reference on the narrow
stress input; 1,024 nodes give **0.7303%**, and 8,192 give **0.002374%**.
The covariance module's density-only gg cross-spectra use a separate
quadrature: all 15 stress spectra agree within **0.00237%** at 256 nodes
against their 4,096-node reference. These are different integrands and
entry points. A node count alone does not establish accuracy.
[Methods, complete ladders, saved tables and reproduction](archive/cocoa_comparison/accuracy/results/20261126/october_refresh/limber/README.md).

![CCL adaptive integration errors and CoCoA gg quadrature convergence](archive/cocoa_comparison/accuracy/results/20261126/october_refresh/quadrature_comparison.png)

## The non-Limber reference

CosmoLike anchors the separable linear spectrum at the **mean redshift
of each lens bin** and uses that spectrum in the exact linear projection
and the Limber subtraction. The bin mean is computed before any photo-z
shift or stretch; those parameters are neutral in these comparisons. When linear growth depends on scale, the anchor makes
the approximation exact at that redshift and limits the range over which
it is extrapolated through the bin.

The pinned CCL FKEM implementation uses a z=0 anchor for the exact linear
term and the full linear power table for the default Limber subtraction.
For scale-dependent growth the two terms describe different linear
spectra, leaving a residual independent of FFTLog convergence. The
CCL-only reproducer recovers the predicted spurious contribution to about
**3×10⁻¹²** relative precision.
[Reproducer](cocoa_comparison/accuracy/reproduce_fkem_split.py).

The matched calculation supplies a per-bin separable spectrum through
CCL's public `p_of_k_a_lin` argument, so both terms use the same reference.
The separate `z0_separable` control keeps the z=0 anchor while making
the subtraction consistent. At ℓ=20, the clustering example changes from
**+0.03323%** with native FKEM to **−0.000916%** with consistent z=0 and
**−0.000842%** with the consistent lens-bin anchor, at fixed quadrature
and kernel sampling. The figure shows the combined change to the matched
preset. [Formula and controlled comparisons](cocoa_comparison/accuracy/README.md#the-fkem-anchor-and-the-non-limber-residual).

![Non-Limber clustering and lensing residuals before and after matching the reference](archive/cocoa_comparison/accuracy/results/20261126/figures/nonlimber_before_after.png)

## Reproduce

1. Build the pinned CCL PR in the benchmark's private Python environment.
   For new native exports or timings, use the compiled LSST Y1 interface
   from the adjacent CoCoA installation. [Install and activate the builds](docs/INSTALLATION.md).
2. For the 540-bandpower replay, use the forecast's isolated Firecrown
   environment and run its original factory, CoCoA, and matched CCL in that
   order. [Forecast reproduction guide](cocoa_comparison/accuracy/FORECAST.md#reproduce-the-forecast-comparison).
3. For the LSST Y1 accuracy comparison, use the saved NumPy exports or
   capture new CoCoA inputs, then compute and score matched CCL with the fixed
   mask. [LSST Y1 reproduction guide](cocoa_comparison/accuracy/README.md#reproduce-and-score-an-accuracy-run).
4. For the full timing matrix, run the bounded timing driver on a quiet
   machine with all five frozen CoCoA inputs, then summarize the results and
   score the timed vectors. [Five-evaluation timing commands](cocoa_comparison/accuracy/README.md#reproduce-the-five-evaluation-timing-matrix).
5. For the refreshed October tests, export the four NLA/TATT and w combinations
   for each survey, run CCL, then score on the unchanged survey masks.
   The guide also covers strict-reference checks and the quadrature cases.
   [October-test refresh commands](cocoa_comparison/accuracy/october_refresh/README.md).

The results catalog indexes the saved inputs, vectors, logs, control experiments,
and figures. The Firecrown source audit records the tester’s pair list, its all-Limber
projection through the pinned API, and versioned sources.
[Results catalog](archive/cocoa_comparison/accuracy/results/20261126/README.md) ·
[Firecrown source audit](archive/cocoa_comparison/accuracy/results/20261126/audit_firecrown.json).

## Version provenance

The tables and figures use the following revisions, recorded in the saved
exports and timing reports.

| Component | Revision or build |
|---|---|
| CoCoA | `8503fe7a9d132e11c05b7e0713eaa37503a4700c` |
| CosmoLike core | `75238a28f964c2e892f037c874e895dc6bd2cfcf` |
| LSST Y1 interface source | `bbdd2117aa131d3dfc308b17eadb9ef248028ad2` |
| Roman-Real interface source | `f23a108b6ad3e8980cc36946eeff20d788ac0076` |
| LSST Y1 interface binary SHA-256 | `acec0eaf6cb7639b5adb89871e8c5e45f2a1d05054143311e91c388b4ec6e9ec` |
| DESC-CCL PR #1296 | `647ad4a401f646dec13cebcf32dd0b4d2164eb6b` |
| Firecrown forecast source | `5df4c7ba27ea524e55c494f2010dd269b1ba5ca0` |
| Firecrown forecast replay | Firecrown 1.16.2 |

The adjacent CoCoA checkout, its CosmoLike core and LSST Y1 source, and the
compiled interface match the recorded revisions and binary hash.
[Native LSST Y1 run metadata](archive/cocoa_comparison/accuracy/results/20261126/timing_quiet_five/cocoa_cfastpt_real_1.json) ·
[Native forecast run metadata](archive/cocoa_comparison/accuracy/results/20261126/forecast/cocoa_good_1/report.json).

## Archive

The [current reruns](archive/cocoa_comparison/accuracy/results/20261126/october_refresh/README.md)
revisit selected accuracy tests with the current build and growth convention.
The October 2026 study covers LSST Y1 and Roman-Real NLA/TATT comparisons,
the earlier runtime and growth conventions, and the Limber integration
diagnostics. Its figures, methods, reproduction commands, and versions
remain with the study. [October comparison](docs/archive/2026-10.md).
