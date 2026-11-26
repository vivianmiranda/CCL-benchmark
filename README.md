# CoCoA vs DESC-CCL: Fourier and real-space 3x2pt comparison

## Original forecast versus good accuracy: timings and Δχ²

**Same M2 Pro, same 540 forecast bandpowers and covariance.** Times below
are seconds per model, averaged over **five distinct cosmologies after two
warm-ups**, with BLAS fixed to one thread. Accuracy values are at the fiducial.

| calculation | Δχ² vs strict CoCoA | 1 thread (s) | 4 threads (s) | 8 threads (s) |
|---|---:|---:|---:|---:|
| Original forecast | 535.788 | 1.35880 | 0.46681 | 0.32062 |
| Good-accuracy CCL + FAST-PT | 0.0324528 | 36.12686 | 15.31081 | 11.89604 |

The direct **original-versus-good CCL difference is Δχ² = 529.095853**.
The accuracy target is 0.2. This is the full model comparison, including
TATT and non-Limber gg/ggl in the accurate calculation; it is not an isolated
integration-error measurement.

**FAST-PT is included** in the accurate CCL time; external CAMB generation
is excluded. The original factory includes its EH/halofit preparation and
likelihood quadratic. The accurate preset evaluates every active integer
multipole 20–2000; the original keeps its interpolation scheme. These are
validated-preset timings, not a minimum achievable CCL runtime.

![Original forecast versus validated CCL: timing and accuracy](cocoa_comparison/accuracy/results/20261126/forecast/comparison.png)

[Reproduce the original and accurate calculations, including settings and timing boundaries](cocoa_comparison/accuracy/FORECAST.md).
[Five individual timings, all-vector checks and provenance](cocoa_comparison/accuracy/results/20261126/forecast/summary.json).
All original and accurate vectors, their covariance, windows and scripts
are saved in this repository. The native CoCoA reference's 1/4/8-thread
means are **2.99310 / 0.92383 / 0.60500 s**, including CFASTPT and excluding
CAMB; its full timings are documented in the reproduction guide.

## LSST Y1 real-space and full-grid Fourier timings

**Measured 2026-11-26 on this M2 Pro: means of five distinct cosmologies,
after two warm-ups; seconds per model.** FAST-PT/CFASTPT is included.
CAMB is excluded from this shared-input comparison. The actual timed vectors
pass Δχ² < 0.2 at every point and thread count (largest: **0.00622544**).

| implementation | space | 1 OpenMP thread | 4 threads | 8 threads |
|---|---|---:|---:|---:|
| CCL + Python FAST-PT | Fourier stage | 69.65566 | 27.70097 | 20.80261 |
| CCL + Python FAST-PT | real-space total | 71.01461 | 28.12558 | 21.08586 |
| CoCoA + CFASTPT | Fourier | 1.51581 | 0.48953 | 0.33989 |
| CoCoA + CFASTPT | real | 0.56670 | 0.19174 | 0.13806 |
| CoCoA + Python FAST-PT | Fourier | 1.90137 | 0.88675 | 0.73413 |
| CoCoA + Python FAST-PT | real | 0.92668 | 0.56798 | 0.52806 |

CCL's Fourier stage and real-space total are measured in the **same model
evaluation** on the validated transform grid. CoCoA's Fourier row uses its
native batch wrappers on that identical grid; its real row uses the production
real-space prediction. The full point grid is much larger than the original
forecast's bandpower workload; these are not timings of that factory.
[Five individual measurements, ranges, vectors and thread checks](cocoa_comparison/accuracy/results/20261126/timing_quiet_five/summary.json).

![Five-evaluation timings and OpenMP scaling](cocoa_comparison/accuracy/results/20261126/timing_quiet_five/timing.png)

The current comparison uses **TATT**, **non-Limber gg and ggl**, the
adjacent `code_comparison/cocoa/Cocoa`, and **CCL PR #1296**. Each complete
model time includes **Python FAST-PT for CCL**, and **CFASTPT for CoCoA**.
A separate CoCoA/Python FAST-PT row measures that implementation too.
CAMB, imports and file I/O are excluded on both sides; the new prediction
timers also exclude the likelihood quadratic. BLAS stays at one thread.

Run the complete matrix from an activated CoCoA shell, after reserving the
machine and exporting at least two distinct cosmologies:

```bash
# Working directory: code_comparison/cocoa/Cocoa; start_cocoa.sh already sourced
BENCH=../../CCL-benchmark/cocoa_comparison/accuracy
OUT="$BENCH/results/20261126"
python "$BENCH/run_reserved_window.py" "$OUT/timing_reproduction" \
  "$OUT/cocoa_fid_frozen_cfastpt.npz" "$OUT/cocoa_omm_lo_frozen_cfastpt.npz" \
  "$OUT/cocoa_omm_hi_frozen_cfastpt.npz" "$OUT/cocoa_ns_lo_frozen_cfastpt.npz" \
  "$OUT/cocoa_ns_hi_frozen_cfastpt.npz" --seconds 1800
```

Each row starts a fresh process, discards two warm-ups, cycles cosmologies,
and saves timings **and vectors**. The recorded run measures exactly five evaluations after the warm-ups. The
summary checks the actual OpenMP thread count and that predictions agree
across 1/4/8 threads, then reports medians, means, ranges, speedups and
parallel efficiencies. [Full timing instructions](cocoa_comparison/accuracy/README.md#6-time-a-complete-model-including-fast-pt).

The **Fourier** workload is all 45 LSST Y1 pairs plus 15 TATT BB spectra on
one common point grid saved as `fourier_ell.txt`. The **real-space** workload
uses the PR's full-sky bin averages and the fixed 959-entry LSST Y1 mask.
These Fourier rows are not the forecast's 20 window-averaged bandpowers.
Use the [validated numerical settings](#validated-settings-for-the-current-timing-runs)
below; FAST-PT is rebuilt inside each CCL model timer.

The forecast's [0.95 s/thread report](https://github.com/LSSTDESC/firecrown_3x2pt_forecast/blob/main/RESULTS.md)
describes 27 Fourier spectra with linear alignment and Eisenstein–Hu/halofit.
The [versioned source audit](cocoa_comparison/accuracy/results/20261126/audit_firecrown.json)
finds that the posted factory leaves gg and ggl at CCL's **all-Limber** default.
The older table below describes a different workload and accuracy
configuration. Compare matched physics, pair lists, multipoles and timing
boundaries before interpreting their ratio.

## Validated settings for the current timing runs

Start with [`cocoa_comparison/accuracy/README.md`](cocoa_comparison/accuracy/README.md).
It contains the complete commands, numerical presets, model conventions and
saved vectors for a fresh **TATT** comparison using the CoCoA checkout beside
this repository and **CCL PR #1296**, commit `647ad4a401f646dec13cebcf32dd0b4d2164eb6b`.
Both galaxy clustering and galaxy–galaxy lensing include non-Limber terms.
The acceptance statistic is the difference of theory vectors under the
unchanged LSST Y1 mask and covariance: **Δχ² < 0.2**.

The current settings are `baseline` in
[`profiles.json`](cocoa_comparison/accuracy/profiles.json), overridden by
[`matched.json`](cocoa_comparison/accuracy/matched.json):

| component | matched setting |
|---|---|
| non-Limber gg and ggl | FKEM, `fkem_Nchi=2000`, `fkem_chi_min=None`; `l_limber=198` for the CoCoA cap of 200 |
| FKEM linear reference | per-lens-bin separable reference, used consistently in exact and Limber terms |
| tracer lensing kernels | `n_samples=1024` |
| Limber/general quadrature | `qag_quad`, Gauss–Kronrod rule 6 (61 points per adaptive interval), both relative tolerances `1e-5`; independent refinement controls saved |
| Fourier grid for the real-space transform | every integer 2–399, then 1500 logarithmic samples to 65000, integer duplicates removed |
| real-space transform | PR #1296, `method="legendre"`, lower and upper theta edges; `N_ELL_CORR=15000`, `ELL_MAX_CORR=65000` |
| TATT/FAST-PT | 160 k samples per decade, `log10k=[-5,2.3]`, 301 redshifts from 0 to 6; extrapolation `[-6,3]`, padding 1, `P_window=[0.2,0.2]`, `C_window=0.65` |
| shared inputs | actual CoCoA CAMB tables, growth at its current 0.05/Mpc convention, sampled effective n(z); no photo-z or shear-calibration shifts |

For a single CCL timing row, from `code_comparison/CCL-benchmark`:

```bash
OUT=cocoa_comparison/accuracy/results/20261126
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
.local/bin/python cocoa_comparison/accuracy/ccl_model.py \
  "$OUT/cocoa_fid_frozen_cfastpt.npz" "$OUT/cocoa_omm_lo_frozen_cfastpt.npz" \
  --profile baseline --settings cocoa_comparison/accuracy/matched.json \
  --space real --timing-rounds 3 --output "$OUT/timing_ccl_real_1.json"
```

Repeat with 4 and 8 OpenMP threads, or use the complete matrix above. A
standalone command refuses high system load unless the machine has been
explicitly reserved. This guard is not a substitute for an idle machine.

## Accuracy results and plots (2026-11-26)

**Current measured result:** `baseline` plus
[`matched.json`](cocoa_comparison/accuracy/matched.json) gives
**Δχ² = 0.00208736** against **high-accuracy CoCoA**, over all **959**
retained LSST Y1 points. The original CCL calculation with the same shared
high-accuracy inputs gave 0.0221191. These are fiducial measurements;
the convergence and parameter checks are recorded separately in the
[results directory](cocoa_comparison/accuracy/results/20261126/).
Do not read a preset name as certification across the prior.

The chosen settings also pass the four cosmology variations and the TATT
stress point. The full refinement raises FKEM sampling to 8000, kernel
sampling to 2048, doubles PT k sampling, increases the redshift and ell
grids, tightens quadrature, and extends the real-space cutoff to 200000.

| check | real-space Δχ² | reference |
|---|---:|---|
| fiducial, matched CCL | 0.00208736 | high-accuracy CoCoA |
| fiducial, refined matched CCL | 0.00160115 | high-accuracy CoCoA |
| matched CCL versus refined CCL | 0.000457124 | fixed LSST covariance |
| frozen CoCoA versus high CoCoA | 0.00340909 | fixed LSST covariance |
| Omega_m = 0.25 | 0.00346590 | frozen CoCoA |
| Omega_m = 0.35 | 0.00622544 | frozen CoCoA |
| n_s = 0.92 | 0.00400455 | frozen CoCoA |
| n_s = 1.01 | 0.00379413 | frozen CoCoA |
| TATT stress point | 0.00393542 | frozen CoCoA |

These are checks at the saved points, not a guarantee over the full prior.
All comparisons use the original 959 retained entries. The statistic is the
quadratic of the **difference of the theory vectors**, not the difference
of two likelihood chi-squared values. [Saved reports and vectors](cocoa_comparison/accuracy/results/20261126/).

The real-space residuals below use the matched timing preset. Marginal
standard deviations come from inverting the masked precision matrix.

![Matched real-space residuals](cocoa_comparison/accuracy/results/20261126/figures/fid_matched_high.real.png)

The Fourier plot shows EE, TATT BB, ggl and gg, with the non-Limber region
shaded. Its percentage residuals are diagnostics; no real-space covariance
is applied to Fourier spectra. Representative pairs do not replace the
all-pair reports.

![Matched Fourier spectra and residuals](cocoa_comparison/accuracy/results/20261126/figures/fid_matched_high.fourier.png)

Python FAST-PT versus CFASTPT in the same CoCoA model gives Δχ² =
**8.18e-9** at the fiducial and **2.49e-6** at the TATT stress point. The
TATT assembly also passes its NLA-limit check. CoCoA's CFASTPT and Python
FAST-PT timing callbacks reproduce the saved real/Fourier exports exactly.

## Why the original non-Limber residual was larger

**Diagnosed FKEM subtraction bug and anchor choice.** Stock CCL's exact
linear term uses `D²(a) P_lin(k,a=1)`, but its default Limber subtraction uses
the full `P_lin(k,a)`. Those differ with scale-dependent growth, leaving a
spurious residual even after numerical convergence. A
[CCL-only reproducer](cocoa_comparison/accuracy/reproduce_fkem_split.py)
isolates the defect; its measured difference matches the predicted spurious
term to about **3e-12 relative precision**. The public-API workaround and
all diagnostic arrays are saved here.

Current CoCoA anchors the separable linear
spectrum at the **mean redshift of each lens bin**, whereas stock CCL FKEM
evaluates its exact linear term using **z=0**. With scale-dependent growth,
such as massive-neutrino cosmologies, increasing FFTLog sampling does not
remove this approximation difference. The benchmark supplies a per-bin
`p_of_k_a_lin` to CCL so its exact term **and its Limber subtraction** use
the same bin-centered separable reference as CoCoA. This is an explicit
benchmark configuration through CCL's public API, not CCL's default.
See the [formula, controls and residuals](cocoa_comparison/accuracy/README.md#the-fkem-anchor-and-the-non-limber-residual).

At ell=20, the isolated matched-reference test reduces the displayed
clustering-bin residual from **+0.03323% to −0.000842%**, and the displayed
ggl pair from **+0.03118% to −0.00322%**. The full preset also strengthens
kernel sampling and quadrature; its Δχ² improvement above includes those
changes. Neither a passing total Δχ² nor a smooth residual alone establishes
convergence.

![Non-Limber residual before and after matching the reference](cocoa_comparison/accuracy/results/20261126/figures/nonlimber_before_after.png)

### Archived October timing results (macOS, 8 cores) <a name="ccl_time"></a>

Measured on **2026-10-02**, using an **Apple M2 Pro**, macOS 13.7.5 and
**8 OpenMP threads**. Each entry is a mean time per data-vector evaluation
at the study's reference settings:

| case | CoCoA, time per evaluation (s) | DESC-CCL, time per evaluation (s) | time ratio DESC-CCL / CoCoA |
|---|---|---|---|
| LSST-Y1, NLA | 0.0459 | 10.450 | 228 |
| LSST-Y1, TATT | 0.0528 | 15.414 | 292 |
| Roman-Real, NLA | 0.0703 | 17.962 | 256 |
| Roman-Real, TATT | 0.0764 | 22.747 | 298 |

What is timed:

1. CoCoA: Cobaya's timer of the likelihood (interpolation of the CAMB
   tables, cosmolike's data vector and $`\chi^2`$).
2. DESC-CCL: from the CAMB tables to the data vector at the reference
   sampling (`CosmologyCalculator`, tracers, the TATT PT step, every
   $`C_\ell`$, the PR #1296 transforms), with table-read time subtracted.
3. CAMB is excluded on both sides: both codes receive the same CAMB tables.

How it is timed:

1. Two warm-up evaluations are not timed.
2. Each timed evaluation is a new cosmology (the five models in turn).
3. CoCoA's time is the mean of 20 evaluations, DESC-CCL's the mean of 10.
4. Every evaluation is within 9% (CoCoA) and 7% (DESC-CCL) of the mean
   ([saved timing log](cocoa_comparison/timing_macos.txt)).

Both timed configurations include full-sky, bin-averaged transforms and
non-Limber galaxy clustering and galaxy–shear spectra below
$`\ell = 150`$. The older Intel benchmark used different sampling and
modeling, including Limber galaxy–shear spectra in DESC-CCL; its timings
are not mixed into this table. These measurements apply to the recorded
configurations, not to every CCL release or survey likelihood.

## Archived October comparison

This study compares the real-space 3x2pt data vectors from CoCoA `v5.02`
and the DESC-CCL PR #1296 build for
LSST-Y1 and Roman-Real at five cosmologies, from the same CAMB tables: cosmic
shear $`\xi_\pm`$, galaxy-galaxy lensing $`\gamma_t`$ and galaxy clustering
$`w(\theta)`$. Scripts, tables and figures:
[`cocoa_comparison/`](cocoa_comparison).

The separate [Limber integration diagnostic](#ccl_qag), recorded on
2026-10-07 with CCL 3.3.3, reproduces a **4.02% error despite a successful
GSL return code**. Its inputs, results and plots are archived below.

> [!NOTE]
> **Recorded 3x2pt comparison: 2026-10-01–02.** Its tables, figures and timings
> describe the [recorded versions](#ccl_appendix_versions), not a
> fresh comparison of the current CoCoA checkout. The M2 Pro timing table
> uses accuracy-tested sampling in each code; see
> [Execution time](#ccl_time).
>
> Current CoCoA samples the growth factor at
> $`k = 0.05\ {\rm Mpc}^{-1}`$. The saved study and its export script use
> $`k = 5\times10^{-4}\ {\rm Mpc}^{-1}`$. CoCoA changed this choice because
> horizon-scale dark-energy perturbations make the old reference
> unrepresentative of the sub-horizon growth used by these observables.
> [Why the reference changed](#ccl_growth_choice) connects that decision
> to the tests below and explains the remaining neutrino dependence.

> [!WARNING]
> **CLI for production; notebook wrappers for exploration.**
> CoCoA's timings here use its production likelihood interface through
> Cobaya. Notebook wrappers expose intermediate quantities and copy or
> rearrange arrays; their runtimes are not the production timings quoted
> below. This study compares data vectors. Covariance-generation results
> belong to the [OneCovariance comparison](https://github.com/vivianmiranda/OneCov-benchmark-).

Contents:

1. [Summary](#ccl_summary)
2. [Setup](#ccl_method)
3. [Results](#ccl_results) and [Limber false-convergence diagnostic](#ccl_qag)
4. [Why galaxy-galaxy lensing and clustering differ](#ccl_fkem)
5. [Figures](#ccl_figures)
6. [TATT intrinsic alignments](#ccl_tatt)
7. [Execution time (macOS, 8 cores)](#ccl_time)
8. [What it took to run DESC-CCL](#ccl_run)
9. [Installation and compilation](#ccl_installation)
10. [Reproduce](#ccl_reproduce)
11. [Appendix](#ccl_appendix)

## Summary <a name="ccl_summary"></a>

The codes are compared with

```math
\Delta\chi^2 = (d_{\rm CCL} - d_{\rm CoCoA})^{T}\, C^{-1}\, (d_{\rm CCL} - d_{\rm CoCoA}),
```

where $`d`$ is the data vector and $`C`$ the project's covariance, both
restricted to the project's mask. For scale, CoCoA's own tests pass when two
runs of one code differ by $`\Delta\chi^2 < 0.2`$. The study quotes that
number as a scale, not as a cross-code acceptance criterion.

The fiducial cosmologies of the two projects differ only in the dark-energy
equation of state: $`w = -0.9`$ in LSST-Y1, $`w = -1`$ in Roman-Real. The rows
that set $`w`$ run both projects at both values.

| data vector and cosmology (NLA) | $`\Delta\chi^2`$ DESC-CCL vs CoCoA, LSST-Y1 | $`\Delta\chi^2`$ DESC-CCL vs CoCoA, Roman-Real |
|---|---|---|
| 3x2pt, fiducial cosmology | 8.76 | 0.228 |
| 3x2pt, smallest of the five cosmologies | 6.56 | 0.166 |
| 3x2pt, largest of the five cosmologies | 10.50 | 0.291 |
| $`\xi_\pm`$ only, fiducial cosmology | 0.0013 | 0.058 |
| $`\gamma_t`$ only, fiducial cosmology | 7.29 | 0.269 |
| $`w(\theta)`$ only, fiducial cosmology | 6.26 | 0.096 |
| 3x2pt, $`w = -0.9`$, other parameters fiducial | 8.76 | 7.57 |
| 3x2pt, $`w = -1`$, other parameters fiducial | 0.34 | 0.228 |
| 3x2pt, $`w = -0.9`$, DESC-CCL given the growth factor at $`k = 0.05\ {\rm Mpc}^{-1}`$ (diagnostic) | 0.168 | 0.064 |

1. Cosmic shear agrees in both projects: $`\Delta\chi^2 = 0.0013`$
   (LSST-Y1) and $`\Delta\chi^2 = 0.058`$ (Roman-Real) in $`\xi_\pm`$.
2. Galaxy-galaxy lensing and clustering differ at $`w = -0.9`$, in both
   projects. DESC-CCL's non-Limber method (FKEM) multiplies
   $`P_{\rm lin}(k, 0)`$ by the growth factor it receives, CoCoA's $`D(z)`$,
   which the recorded CoCoA version measures at
   $`k = 5\times10^{-4}\ {\rm Mpc}^{-1}`$. For
   $`w \neq -1`$, CAMB's dark-energy perturbations make the growth at that
   horizon scale about 1% different from the growth at
   $`k = 0.01`$ to $`0.2\ {\rm Mpc}^{-1}`$ ([Section 4](#ccl_fkem)).
3. Given the growth factor at $`k = 0.05\ {\rm Mpc}^{-1}`$, DESC-CCL agrees
   with CoCoA at $`w = -0.9`$: $`\Delta\chi^2 = 0.168`$ (LSST-Y1) and
   $`\Delta\chi^2 = 0.064`$ (Roman-Real) (last row; $`w = -1`$ in
   [Section 4](#ccl_fkem)).
4. With TATT intrinsic alignments the TATT terms agree: $`\xi_\pm`$ differ
   by $`\Delta\chi^2 = 0.0018`$ (LSST-Y1) and $`\Delta\chi^2 = 0.058`$
   (Roman-Real) ([Section 6](#ccl_tatt)).
5. This repository's DESC-CCL benchmark scripts model the data vector
   differently from CoCoA: $`\Delta\chi^2 = 154`$ (LSST-Y1) and
   $`\Delta\chi^2 = 56`$ (Roman-Real) ([Appendix](#ccl_appendix_modeling)).

## Setup <a name="ccl_method"></a>

In the saved comparison, both codes receive the same tables at each
cosmology; DESC-CCL reads them through `pyccl.CosmologyCalculator`. No Boltzmann or background difference
enters.

| table (CAMB, computed in Cocoa) | range |
|---|---|
| linear and nonlinear $`P(k,z)`$ | $`z \le 6`$, $`10^{-5} \le k \le 200\ {\rm Mpc}^{-1}`$ |
| comoving distance $`\chi(z)`$, and $`H(z)`$ from $`d\chi/dz`$ | $`z \le 50`$ |
| growth factor $`D(z) = \sqrt{P_{\rm lin}(k_0, z)/P_{\rm lin}(k_0, 0)}`$ with $`k_0 = 5\times 10^{-4}\ {\rm Mpc}^{-1}`$, and $`f = d\ln D/d\ln a`$ (CoCoA's `G_growth`) | $`z \le 49`$ |

| setting | LSST-Y1 | Roman-Real |
|---|---|---|
| angular bins | 26 log bins, 2.5' to 900' | 15 log bins, 2.5' to 250' |
| mask | `lsst_y1_M1_GGLOLAP0.05.mask` (959 of 1560 points) | `example1.mask` (1950 of 2115 points) |
| $`\gamma_t`$ pairs CoCoA excludes (lens, source) | none | (7, 1), (8, 1), (8, 2) |
| $`\ell_{\max}`$ (CoCoA's `lmax`) | $`6.5\times10^4`$ | $`10^5`$ |
| likelihood settings | `EXAMPLE_EVALUATE2.yaml` | `EXAMPLE_EVALUATE2.yaml` |

The model is NLA intrinsic alignments and a linear galaxy bias $`b_1`$ per
lens bin. Photo-z shifts, shear calibration, magnification and point masses
are set to zero, and baryons are off. Bins count from 1 in the text and the
figures.

Cosmologies:

    fiducial:  As = 2.1e-9, ns = 0.96605, H0 = 67.32, omegam = 0.3, omegab = 0.04, mnu = 0.06 eV
               w = -0.9 (LSST-Y1), w = -1 (Roman-Real)
    omm_lo:    omegam = 0.25 (As fixed)
    omm_hi:    omegam = 0.35 (As fixed)
    ns_lo:     ns = 0.92
    ns_hi:     ns = 1.01
    w_m1:      LSST-Y1 with w = -1 (Roman-Real's fiducial value)
    w_m09:     Roman-Real with w = -0.9 (LSST-Y1's fiducial value)

DESC-CCL reference settings:

    pyccl:        build of LSSTDESC/CCL PR #1296, commit 647ad4a (full-sky xi+-, bin averaging)
    angular_cl:   l_limber=150, non_limber_integration_method="FKEM", fkem_Nchi=2000 (C_gg and C_gs)
    ell:          every integer from 2 to 400, then 1500 log-spaced values to lmax (also ELL_MAX_CORR)
    correlation:  theta=lower bin edges, theta_max=upper bin edges, method="legendre"

| convention | CoCoA | DESC-CCL setting |
|---|---|---|
| $`n(z)`$ files | first column is the bin's lower edge | `dndz` at $`z + \Delta z/2`$ |
| NLA | $`A_1[(1+z)/1.62]^{\eta}\,C_1\rho_{\rm crit}\,\Omega_m/D`$, $`C_1\rho_{\rm crit} = 0.01389`$ | `ia_bias` $`\times\ 0.01389/(5\times10^{-14}\rho_{\rm crit})`$, `use_A_ia=True` |
| galaxy bias | $`b_1`$ per lens bin | `bias=(z, b1)` |
| non-Limber | $`\ell < 150`$ in $`C_{gg}`$ and $`C_{gs}`$ | `l_limber=150`, FKEM |
| RSD | in $`C_{gg}`$ only (`include_RSD_GS: 0`) | `has_rsd=True` in the $`w(\theta)`$ tracer, `False` in the $`\gamma_t`$ tracer |
| real space | full-sky Legendre sums, bin-averaged | PR #1296, `method="legendre"` with `theta_max` |

DESC-CCL's `has_rsd` adds RSD to every correlation of a tracer, so the
$`\gamma_t`$ lens tracer is a second tracer without RSD. With RSD also in
$`\gamma_t`$, DESC-CCL's $`\gamma_t`$ moves by $`\Delta\chi^2 = 0.36`$
(LSST-Y1) and $`\Delta\chi^2 = 0.076`$ (Roman-Real).

## Results <a name="ccl_results"></a>

$`\Delta\chi^2`$ between DESC-CCL (reference settings) and CoCoA, NLA:

LSST-Y1:

| cosmology | $`\Delta\chi^2`$ 3x2pt | $`\Delta\chi^2`$ $`\xi_\pm`$ only | $`\Delta\chi^2`$ $`\gamma_t`$ only | $`\Delta\chi^2`$ $`w(\theta)`$ only |
|---|---|---|---|---|
| fiducial | 8.76 | 0.0013 | 7.29 | 6.26 |
| $`\Omega_m = 0.25`$ | 6.56 | 0.0005 | 4.87 | 5.48 |
| $`\Omega_m = 0.35`$ | 10.50 | 0.0032 | 9.44 | 6.46 |
| $`n_s = 0.92`$ | 9.07 | 0.0013 | 7.56 | 6.55 |
| $`n_s = 1.01`$ | 8.45 | 0.0014 | 7.06 | 5.97 |

Roman-Real:

| cosmology | $`\Delta\chi^2`$ 3x2pt | $`\Delta\chi^2`$ $`\xi_\pm`$ only | $`\Delta\chi^2`$ $`\gamma_t`$ only | $`\Delta\chi^2`$ $`w(\theta)`$ only |
|---|---|---|---|---|
| fiducial | 0.228 | 0.058 | 0.269 | 0.096 |
| $`\Omega_m = 0.25`$ | 0.166 | 0.023 | 0.193 | 0.087 |
| $`\Omega_m = 0.35`$ | 0.291 | 0.123 | 0.360 | 0.098 |
| $`n_s = 0.92`$ | 0.236 | 0.055 | 0.280 | 0.099 |
| $`n_s = 1.01`$ | 0.215 | 0.055 | 0.259 | 0.091 |

A per-probe column keeps only that probe's entries of
$`d_{\rm CCL} - d_{\rm CoCoA}`$. The covariance correlates the probes, so
the per-probe columns do not add up to the 3x2pt column. Roman-Real leaves
out the pair (lens 8, source 3), which DESC-CCL cannot transform
([Appendix](#ccl_appendix_fail)).

One change at a time, fiducial cosmology, 3x2pt $`\Delta\chi^2`$:

| row | comparison | 3x2pt $`\Delta\chi^2`$, LSST-Y1 | 3x2pt $`\Delta\chi^2`$, Roman-Real |
|---|---|---|---|
| 1 | CoCoA default vs CoCoA high accuracy (`accuracyboost: 2`, `integration_accuracy: 1`) | 0.004 | 0.007 |
| 2 | DESC-CCL reference vs DESC-CCL finer sampling (`fkem_Nchi=4000`, 3000 log $`\ell`$) | 0.0014 | 0.0002 |
| 3 | DESC-CCL default sampling (`fkem_Nchi` default, 500 log $`\ell`$) vs DESC-CCL reference | 0.34 | 0.0005 |
| 4 | CoCoA's Limber $`C_\ell`$ through DESC-CCL's transform vs CoCoA, both in Limber | 0.009 | 0.0006 |
| 5 | DESC-CCL vs CoCoA, both in Limber | 0.16 | 0.031 |
| 6 | DESC-CCL given a separable linear $`P(k,z)`$ (diagnostic, [Section 4](#ccl_fkem)) vs CoCoA | 0.21 | 0.062 |
| 7 | DESC-CCL given the growth factor at $`k = 0.05\ {\rm Mpc}^{-1}`$ (diagnostic, [Section 4](#ccl_fkem)) vs CoCoA | 0.168 | 0.071 |
| 8 | DESC-CCL vs CoCoA | 8.76 | 0.228 |

1. Rows 1 and 2: the specified refinements change each fiducial data vector
   by less than $`\Delta\chi^2 = 0.2`$.
2. Row 3: DESC-CCL's default sampling is not converged in LSST-Y1 (in
   $`w(\theta)`$); every DESC-CCL run here uses the reference sampling.
3. Row 4: the real-space transforms agree.
4. Row 5: the Limber $`C_\ell`$ agree ([Appendix](#ccl_appendix_cl)).
5. Rows 6 to 8: the non-Limber term carries the difference, through the
   growth factor DESC-CCL receives.

## Limber integration: false convergence <a name="ccl_qag"></a>

Using the frozen galaxy distributions from
[CCL PR #1313](https://github.com/LSSTDESC/CCL/pull/1313), CCL 3.3.3 with
GSL 2.7 returns `GSL_SUCCESS` for an integral that is **4.0225% too low**.
The reproduced case is lens bins **4 × 5** (one-based),
$`\ell = 355.655882`$ and $`w_0 = -1.0389272676`$, with density-only
Limber spectra. The reported rounded value, $`w_0=-1.0389`$, did not
trigger the failure in this installation; the crossing depends on the
numerical implementation as well as the cosmology.

| Evaluation of the same CCL integrand | Angular spectrum |
|---|---:|
| Native CCL QAG, success after 41 evaluations | 3.22994696e-7 |
| QAG with two independent initial intervals | 3.36533216e-7 |
| GSL CQUAD diagnostic | 3.36531547e-7 |
| Native CCL spline method | 3.36527215e-7 |

**The failure is in the error estimate, not a physical singularity.**
The product of the two galaxy distributions creates a narrow peak.
Changing $`w_0`$ changes the distance mapping and moves the peak relative
to the quadrature nodes. At the problematic point, the embedded
41-point Kronrod and 20-point Gauss rules both underestimate the integral
by almost the same amount. Their small disagreement allows QAG to stop
before subdivision. A fallback that only handles a reported integration
error cannot catch this successful but inaccurate return.

![Narrow galaxy-bin overlap and the initial quadrature samples](diagnostics/limber_false_success/figures/narrow_overlap_money.png)

Splitting the interval into two removes the 4% failure in this test.
Moving an integration endpoint by only 0.001 in log wavenumber also
removes it, while CQUAD changes by less than one part in a billion.
The [cosmology scan](diagnostics/limber_false_success/figures/qag_trigger.png)
shows the abrupt QAG decision against a smooth spline result.
Known kernel support and structure can guide a minimum subdivision;
agreement between embedded rules alone is not a guarantee of accuracy.

**Which CoCoA calculation was checked?**

- **Covariance-module all-pairs spectra:** these are angular spectra used
  to construct covariances, not a covariance matrix. With fixed shared
  inputs, the default 96-point rule on each of seven scale-factor panels
  differs from 1024 points per panel by **0.0016%** at the affected pair
  and multipole. Across three neighboring cosmologies, 15 galaxy pairs
  and 26 multipoles, the largest change is **0.00695%**.
- **Ordinary data-vector spectra:** the separate check covers galaxy
  auto-spectra, with RSD included. Their largest default-to-refined change
  is **0.0197%**. This path does not provide the same density-only
  cross-bin spectrum and is not the blue sampling shown above.

The CoCoA nodes are fixed before evaluating the integrand. Gauss–Legendre
nodes cluster at both ends of each panel; here the predefined boundary
at $`z=1`$ lies close to the peak at $`z\simeq0.994`$. This is not adaptive
peak detection. The [annotated 96-point-rule figure](diagnostics/limber_false_success/figures/narrow_overlap_sampling.png)
shows every node in the adjoining panels. These checks establish
convergence for the tested inputs, not immunity for arbitrary redshift
distributions or cosmologies.

[Saved results and reproduction steps](diagnostics/limber_false_success/README.md)
include input hashes, software versions and the separate CoCoA scopes.
This diagnostic does not modify either production code or measure a
Fisher-parameter bias.

### Failure searches across cosmology

**4.02% is the error in one spectrum, not the frequency of failures.**
The follow-up draws 30 cosmologies uniformly in
$`w_0\in[-1.15,-0.90]`$, $`w_a\in[-0.2,0.2]`$ and
$`\Omega_m\in[0.27,0.33]`$, using seed 20261007. Both input families use
the same draws. The primary check remains bins 4 × 5 at
$`\ell=355.655882`$; new cosmologies use CAMB PPF, while the original
reported control retains its fluid treatment.

| Uniform input family | CCL QAG errors above 0.01% | CoCoA quadrature changes above 0.01% | Largest CCL error | Largest CoCoA change |
|---|---:|---:|---:|---:|
| Original PR distributions | 0/30 | 0/30 | 0.00148% | 0.00165% |
| 15% shared population at z = 1, width 0.01 | 0/30 | 0/30 | 0.000926% | 0.00527% |

The 0.1% and 1% thresholds also have zero primary failures. Each 0/30
result has a **Wilson 95% interval of 0–11.35%** under this specified
sampling measure. The families share cosmologies and are not 60 independent
draws. Selected secondary pairs reach a 0.0215% QAG error; that screened
subset is excluded from the primary frequency calculation.

- **CCL error:** native QAG versus checked CQUAD, requiring QAG to return
  success without a failure warning.
- **CoCoA quadrature change:** its default 96-node spectrum versus 1024
  nodes per panel, with the reference checked at 512 nodes.
- **Cross-code offset:** comparing CoCoA directly with CCL CQUAD also
  includes kernel and interpolation differences. It is not solely
  quadrature error.

A separate search deliberately aligns the embedded-rule estimates across
nine fixed $`(\Omega_m,w_a)`$ planes. It finds **seven further false-success
cosmologies**, with QAG errors from **−3.966% to −4.108%**; CoCoA's own
quadrature changes remain below **0.00162%** there. Two bounded searches
find no accepted crossing. These deliberately selected cases do not
estimate prevalence in an MCMC or survey analysis.

![Cosmology coordinates with measured CCL and CoCoA errors](diagnostics/limber_failure_survey/figures/20261007/pr_original_triangle.png)

The triangle shows diagnostic coordinates, not a posterior. Each split
marker includes both codes; diamonds are targeted/control cases. Red
outlines identify quadrature errors above 0.1%. The
[paired overlap figures](diagnostics/limber_failure_survey/README.md#redshift-overlap-atlas)
show every distinct failing input/bin-pair product and both codes' results.

### Narrow populations can also underresolve CoCoA

At the fixed reported cosmology, another search moves a synthetic 15%
shared Gaussian population through the initial quadrature nodes. The
broad original distributions remain. All three examples below return
`GSL_SUCCESS` after only 41 QAG evaluations.

| Gaussian width in redshift (σ_z) | Selected mean redshift | CCL QAG error | CoCoA default quadrature change |
|---|---:|---:|---:|
| 0.030 | 0.861431 | −30.703% | −0.000817% |
| 0.010 | 0.893444 | −58.518% | −0.000482% |
| 0.003 | 0.940867 | **−78.751%** | **−0.520360%** |

These are controlled stress inputs, not measured galaxy populations.
Their CQUAD references pass additional subdivisions at the known peak
and its wings, retain the full integration domain, and agree after
doubling the input redshift sampling. Failed tight split-QAG controls
remain recorded as failures; they are not counted as successful references.

![Narrow-overlap sampling and the measured errors](diagnostics/limber_failure_survey/figures/20261007/narrow_width_0p003__narrow_overlap_sampling.png)

**CoCoA is not immune to arbitrarily narrow inputs.** Its default also
underresolves the width-0.003 case, but the explicit integration ladder
detects and resolves this quadrature error. `accuracy_boost` refines
tables; **`integration_accuracy` selects the quadrature rule**. They are
independent controls.

| integration_accuracy | Nodes per panel | Bins 4 × 5: change from level 4 | Largest absolute change among all 15 pairs |
|---:|---:|---:|---:|
| 0 | 96 | −0.520360% | 0.705191% |
| 1 | 128 | −0.015490% | 0.018437% |
| 2 | 256 | −0.001516% | 0.002361% |
| 3 | 512 | −0.000241% | 0.000326% |
| 4 | 1024 | Reference | Reference |

![Increasing integration_accuracy resolves the narrow-input quadrature error](diagnostics/limber_failure_survey/figures/20261007/narrow_width_0p003__integration_accuracy_convergence.png)

A **0.01% default-versus-refined check rejects level 0 and passes level 2
for every pair**. Level 3 agrees with level 4 within 0.001% for every pair.
The three [regression checks](diagnostics/limber_failure_survey/scripts/check_integration_ladder.py)
verify the expected default rejection, the level-2 pass and reference
agreement. Inputs, interpolation and the seven integration panels stay
fixed. These are covariance-module angular spectra, not ordinary
data-vector integration. The remaining refined CoCoA–CCL offset for bins
4 × 5 is −0.01762%; quadrature refinement alone does not remove different
kernel/interpolation conventions.

### Native CQUAD versus QAG timings

On the Apple M2 Pro, the **15-pair × 26-multipole** workload costs
**5–9% more with CQUAD** in these two cosmologies. This samples 26
logarithmically spaced multipoles from 30 to 3000, not the exact failing
multipole. Times below are mean ± sample scatter across nine interleaved
batches, with BLAS fixed to one thread.

| Cosmology | OpenMP threads | Native QAG (ms) | Native CQUAD (ms) | CQUAD / QAG |
|---|---:|---:|---:|---:|
| First uniform draw | 1 | 24.650 ± 0.159 | 26.887 ± 0.255 | 1.091× |
| Reported failure cosmology | 1 | 26.437 ± 0.140 | 28.089 ± 0.167 | 1.063× |
| First uniform draw | 6 | 5.927 ± 0.034 | 6.326 ± 0.022 | 1.067× |
| Reported failure cosmology | 6 | 6.332 ± 0.063 | 6.633 ± 0.033 | 1.048× |

The isolated failing multipole gives a different cost comparison because
QAG stops prematurely. These one-thread timings include the public
`angular_cl` call and use the same requested relative tolerance, 1e-4:

| Single bins-4 × 5 spectrum | QAG (ms) | CQUAD (ms) | CQUAD / QAG | Absolute QAG error | Absolute CQUAD error |
|---|---:|---:|---:|---:|---:|
| First uniform draw | 0.08592 | 0.08598 | 1.001× | 0.000638% | 0.000087% |
| Original reported failure | 0.02837 | 0.08321 | 2.933× | 4.02246% | 0.000221% |
| Narrow width-0.003 target | 0.03060 | 0.16275 | 5.319× | 78.75055% | 0.000939% |

**This measures native integration cost, not a full covariance or MCMC.**
CCL 3.3.3 has no public CQUAD option; an isolated process-local diagnostic
substitutes native GSL CQUAD while retaining CCL's actual C integrand.
No Python callbacks run inside the timed integrals. CQUAD reuses a
workspace per thread; the outer CCL QAG workspace allocation remains in
both public-call timings. CAMB/setup, first calls, plotting and file I/O
are excluded. This is not a timing of PR #1313's split-QAG safeguard.

Instrumented QAG is bitwise equal to unmodified CCL; one- and six-thread
spectra also agree bitwise. The point references match the accepted
accuracy archives. Grid errors use a tighter internal CQUAD control and
are not independently certified at every extra multipole. Separate
unmodified-QAG controls differ in timing by up to 4.8%, including
process variation. The [timing record](diagnostics/limber_failure_survey/timing_results/20261007/summary.json)
retains every sample, scope and fingerprint. A fast incorrect QAG answer
is not a performance win at matched achieved accuracy.

[Complete follow-up results and reproduction steps](diagnostics/limber_failure_survey/README.md)
include the sampling limits, all targeted cosmologies and saved input products.

## Why galaxy-galaxy lensing and clustering differ <a name="ccl_fkem"></a>

Below $`\ell = 150`$, both codes compute $`C_{gs}`$ and $`C_{gg}`$ beyond
the Limber approximation as the Limber result plus a linear-theory
correction:

```math
C_\ell = C_\ell^{\rm Limber}[P_{\rm nl}] + C_\ell^{\rm exact}[P_{\rm lin}] - C_\ell^{\rm Limber}[P_{\rm lin}].
```

The last two terms cancel where Limber is accurate, but only if both use the
same linear spectrum. The FFTLog construction used here assumes a
spectrum separable in $`k`$ and $`z`$: a growth factor squared times one fixed
$`P_{\rm lin}(k)`$.

| code | $`P_{\rm lin}`$ in $`C_\ell^{\rm exact}`$ | $`P_{\rm lin}`$ in $`C_\ell^{\rm Limber}[P_{\rm lin}]`$ |
|---|---|---|
| DESC-CCL (`pyccl/nonlimber/_nonlimber_FKEM.py`) | $`D^2(z)\,P_{\rm lin}(k, 0)`$ | CAMB's $`P_{\rm lin}(k, z)`$ |
| CoCoA `v5.02` (`cosmo2D.c`) | $`[D(z)/D(z_{\rm piv})]^2\,P_{\rm lin}(k, z_{\rm piv})`$ | the same |

Here $`z_{\rm piv}`$ is the lens bin's mean redshift, and $`D(z)`$ is
CoCoA's growth factor, which DESC-CCL receives:

```math
D(z) = \sqrt{P_{\rm lin}(k_0, z)/P_{\rm lin}(k_0, 0)}, \qquad k_0 = 5\times10^{-4}\ {\rm Mpc}^{-1}
```

(`G_growth` in each project's `likelihood/_cosmolike_prototype_base.py`).
The formulas that use $`D(z)`$, the separable form above and the NLA
amplitude, assume a growth independent of $`k`$; for such a growth the
ratio gives the same $`D(z)`$ at every $`k`$, and $`k_0`$ is as good as any
other wavenumber.
DESC-CCL's two terms cancel only if $`D(z)`$ is also the growth of
$`P_{\rm lin}(k, z)`$ at the wavenumbers that matter, $`k \approx 0.01`$ to
$`0.2\ {\rm Mpc}^{-1}`$. CoCoA uses one spectrum in both terms, so they
cancel for any $`D(z)`$.

At $`w = -0.9`$ the growth at $`k_0`$ is not the growth at those
wavenumbers. For $`w \neq -1`$, CAMB evolves dark-energy perturbations,
which change the growth on horizon scales, and $`k_0`$ is a horizon scale
(`scripts/diag_growth.py`):

| $`D(k, z)/D(k_0, z) - 1`$ at $`z = 1`$ | $`k = 10^{-3}\ {\rm Mpc}^{-1}`$ | $`k = 3\times10^{-3}\ {\rm Mpc}^{-1}`$ | $`k = 0.01\ {\rm Mpc}^{-1}`$ | $`k = 0.05\ {\rm Mpc}^{-1}`$ | $`k = 0.2\ {\rm Mpc}^{-1}`$ |
|---|---|---|---|---|---|
| $`w = -0.9`$ | +0.43% | +0.72% | +0.79% | +0.86% | +0.88% |
| $`w = -1`$ | +0.02% | +0.03% | +0.06% | +0.13% | +0.16% |

The step at $`w = -0.9`$ is the dark-energy perturbations: with them
switched off, the growth at $`w = -0.9`$ is as flat in $`k`$ as at
$`w = -1`$ (`scripts/diag_de_perturbations.py`, standalone CAMB at its
default accuracy, so the values differ slightly from the table above):

| $`D(k, z)/D(k_0, z) - 1`$ at $`z = 1`$, standalone CAMB | $`k = 10^{-3}\ {\rm Mpc}^{-1}`$ | $`k = 3\times10^{-3}\ {\rm Mpc}^{-1}`$ | $`k = 0.01\ {\rm Mpc}^{-1}`$ | $`k = 0.05\ {\rm Mpc}^{-1}`$ | $`k = 0.2\ {\rm Mpc}^{-1}`$ |
|---|---|---|---|---|---|
| $`w = -0.9`$, $`m_\nu = 0`$, dark-energy perturbations on | +0.48% | +0.77% | +0.81% | +0.81% | +0.81% |
| $`w = -0.9`$, $`m_\nu = 0`$, dark-energy perturbations off | +0.02% | +0.02% | +0.02% | +0.02% | +0.02% |
| $`w = -1`$, $`m_\nu = 0`$ | +0.02% | +0.02% | +0.02% | +0.02% | +0.02% |

1. At $`w = -0.9`$ the growth steps up by 0.7% between $`k_0`$ and
   $`k = 3\times10^{-3}\ {\rm Mpc}^{-1}`$: the dark-energy perturbations.
2. Above that, both values of $`w`$ rise by the same 0.1%: the massive
   neutrinos ($`m_\nu = 0.06`$ eV).
3. DESC-CCL's FKEM term therefore has a linear power spectrum about 1.7%
   low at $`z = 1`$ for $`w = -0.9`$, and the subtracted Limber term does
   not.

Giving DESC-CCL a growth factor measured at $`k = 0.05\ {\rm Mpc}^{-1}`$
instead (variant `growth_sub` of `ccl_compute.py`, diagnostic; the NLA
amplitude stays CoCoA's) removes the difference at both values of $`w`$:

| 3x2pt $`\Delta\chi^2`$, DESC-CCL vs CoCoA (other parameters fiducial) | LSST-Y1 | Roman-Real |
|---|---|---|
| $`w = -0.9`$, DESC-CCL given CoCoA's $`D(z)`$ at $`k_0`$ | 8.76 | 7.57 |
| $`w = -0.9`$, DESC-CCL given the growth at $`k = 0.05\ {\rm Mpc}^{-1}`$ | 0.168 | 0.064 |
| $`w = -1`$, DESC-CCL given CoCoA's $`D(z)`$ at $`k_0`$ | 0.343 | 0.228 |
| $`w = -1`$, DESC-CCL given the growth at $`k = 0.05\ {\rm Mpc}^{-1}`$ | 0.136 | 0.071 |
| fiducial $`w`$, DESC-CCL given the separable table $`D^2(z)\,P_{\rm lin}(k,0)`$ | 0.21 | 0.062 |
| both codes in Limber, fiducial $`w`$ (for scale) | 0.16 | 0.031 |

With the growth at $`k = 0.05\ {\rm Mpc}^{-1}`$, the codes differ by about
as much as when both are in Limber. At $`w = -1`$ the remaining change
(0.343 to 0.136 in LSST-Y1) is the neutrino rise between $`k_0`$ and
$`k = 0.05\ {\rm Mpc}^{-1}`$.

At the fiducial cosmology the offset is visible in the spectra:

| fiducial cosmology | LSST-Y1 ($`w = -0.9`$) | Roman-Real ($`w = -1`$) |
|---|---|---|
| DESC-CCL $`C_{gs}`$ below $`\ell = 150`$: $`C_\ell`$ with CAMB's table / $`C_\ell`$ with the separable table − 1 | −0.7% to −1.5% | −0.03% to −0.4% |
| DESC-CCL $`C_{gg}`$ / CoCoA $`C_{gg}`$ − 1, every lens bin, $`\ell`$ from 2 to 140 | −1.74% to −0.80% | −0.58% to +0.30% |
| $`\Delta\chi^2`$ between non-Limber and Limber $`\gamma_t`$, CoCoA | 1.98 | 0.488 |
| $`\Delta\chi^2`$ between non-Limber and Limber $`\gamma_t`$, DESC-CCL | 11.2 | 0.791 |
| $`\Delta\chi^2`$ between non-Limber and Limber $`\gamma_t`$, DESC-CCL given the separable table | 2.06 | 0.469 |

The LSST-Y1 $`C_{gg}`$ offset is flat in $`\ell`$: two terms that fail to
cancel leave a constant fraction, while a non-Limber effect changes with
$`\ell`$. In LSST-Y1 the leftover is larger than the non-Limber effect it
corrects.

Neither code evaluates the exact integral when the growth depends on
$`k`$. CoCoA's anchor at the lens bin's mean redshift limits the error to
the bin's redshift width; DESC-CCL's anchor at $`z = 0`$ carries it from
$`z = 0`$. Largest $`\lvert P_{\rm sep}/P_{\rm lin} - 1\rvert`$ for $`k`$
from 0.01 to $`0.2\ {\rm Mpc}^{-1}`$ over the central 90% of each lens bin's
$`n(z)`$, with CoCoA's $`D(z)`$ (`scripts/diag_anchor.py`):

| project (lowest to highest lens bin) | $`\max\lvert P_{\rm sep}/P_{\rm lin} - 1\rvert`$, anchor at $`z = 0`$ (DESC-CCL) | $`\max\lvert P_{\rm sep}/P_{\rm lin} - 1\rvert`$, anchor at the lens bin's mean redshift (CoCoA) |
|---|---|---|
| LSST-Y1 | 1.0% to 1.9% | 0.15% to 0.28% |
| Roman-Real | 0.16% to 0.96% | 0.05% to 0.21% |

The study measures the difference between the codes, not either code's
distance from the exact $`C_\ell`$.

### Why CoCoA changed its growth reference <a name="ccl_growth_choice"></a>

The single growth factor used in NLA/TATT amplitudes and the separable
non-Limber correction is meant to represent the evolution of structure
well inside the horizon. The tests above explain the choice:

- **Recorded CoCoA default:** $`k_0 = 5\times10^{-4}\ {\rm Mpc}^{-1}`$,
  only about $`2.2H_0/c`$ for this cosmology. This is close to the present
  Hubble wavenumber, not a reference safely inside the horizon throughout
  the growth table.
- **Current CoCoA default:** `growth_k: 0.05`, in inverse Mpc. This samples
  CAMB's **linear** power on a sub-horizon scale, where the measured
  dark-energy step has flattened. It is a fixed reference wavenumber,
  not the redshift-dependent scale where density fluctuations become
  nonlinear.

At $`w = -0.9`$, the massless-neutrino diagnostic above shows that turning
CAMB's dark-energy perturbations off removes the step between the old
reference and sub-horizon modes. That is the evidence motivating the
change: a horizon-scale growth history should not set a common amplitude
for those smaller-scale modes. The change retains CAMB's dark-energy
perturbations; it samples their result at a different wavenumber.

CAMB's matter-density transfer functions are in synchronous gauge, as
specified in its [transfer-variable documentation](https://camb.readthedocs.io/en/latest/transfer_variables.html).
Density growth near the horizon needs that gauge convention to be stated.
The saved on/off test identifies a dark-energy-perturbation effect within
CAMB's convention; it does not show a gauge-transformation error in CAMB.

**Massive neutrinos are a separate limitation.** Their free streaming makes
linear growth depend on wavenumber even inside the horizon; see
[Lesgourgues & Pastor, Section 0.6.3](https://arxiv.org/html/1212.6154v1).
Choosing $`0.05\ {\rm Mpc}^{-1}`$ avoids the measured horizon-scale step
but does not make $`P_{\rm lin}(k,z)`$ exactly separable. The residual
wavenumber dependence in the tables above, and the per-bin pivot test
above, remain relevant. No single fixed reference removes that dependence
for every neutrino mass and redshift.

The saved `growth_sub` row changes only the growth supplied to DESC-CCL
and keeps the old IA amplitude. Changing CoCoA's default also changes the
growth used by its IA amplitudes. Consequently that diagnostic establishes
the motivation, not the numerical result of a comparison with current
CoCoA. Such a comparison must supply matching growth inputs to both codes.

## Figures <a name="ccl_figures"></a>

Each panel shows $`(d_{\rm CCL} - d_{\rm CoCoA})/\sigma`$ with
$`\sigma = \sqrt{C_{ii}}`$ from the project's covariance, one curve per
cosmology.

> [!NOTE]
> $`\sigma = \sqrt{C_{ii}}`$ uses only the diagonal of the covariance. A
> point at 1 is a one-sigma difference for that point alone, ignoring its
> correlations with every other point. The $`\Delta\chi^2`$ of the tables
> uses the full covariance, so the figures do not add up to it.

1. Each row of panels has its own y-range.
2. A panel marked $`1/\alpha = f`$ shows the difference divided by $`f`$;
   multiply what its axis reads by $`f`$.
3. Panel labels are $`\gamma_t`$ (lens, source), $`w(\theta)`$ (lens) and
   $`\xi_\pm`$ (source $`i`$, source $`j`$).
4. LSST-Y1 shows every $`\theta`$; its $`\Delta\chi^2`$ uses the mask.
   Roman-Real leaves the masked points blank.
5. The maxima below are over the five cosmologies and every plotted point.

**LSST-Y1, $`\gamma_t`$.** At most $`\lvert\Delta\gamma_t\rvert/\sigma = 0.53`$,
near 100'. This is the FKEM offset of [Section 4](#ccl_fkem), with the same
shape at every cosmology.

![LSST-Y1 gamma_t](cocoa_comparison/figures/lsst_y1_cosmologies_gammat.png)

**LSST-Y1, $`w(\theta)`$.** The same offset: $`\Delta w/\sigma`$ from −0.3
to −1.39 below 100', and at most $`\lvert\Delta w\rvert/\sigma = 0.89`$ on
the points the mask keeps.

![LSST-Y1 w](cocoa_comparison/figures/lsst_y1_cosmologies_w.png)

**LSST-Y1, $`\xi_+`$ and $`\xi_{-}`$.** At most
$`\lvert\Delta\xi_+\rvert/\sigma = 0.014`$ and
$`\lvert\Delta\xi_{-}\rvert/\sigma = 0.010`$.

![LSST-Y1 xi+](cocoa_comparison/figures/lsst_y1_cosmologies_xip.png)
![LSST-Y1 xi-](cocoa_comparison/figures/lsst_y1_cosmologies_xim.png)

**Roman-Real, $`\gamma_t`$.** At most
$`\lvert\Delta\gamma_t\rvert/\sigma = 0.045`$. Panels marked "excluded" are
CoCoA's $`\gamma_t`$ exclusions. Panels marked "lens behind source" are
left blank: there the lens bin lies behind the source bin, and CoCoA's
$`\gamma_t/\sigma < 1`$ at every $`\theta`$ the mask keeps. The
$`\Delta\chi^2`$ of the tables includes them. The difference is a fraction
of the signal, so these panels carry almost none of it:
- in panel (6, 4), lens bin 6 lies behind source bin 4: CoCoA's
  $`\gamma_t/\sigma`$ is at most 0.087, and
  $`\lvert\Delta\gamma_t\rvert/\sigma < 10^{-4}`$;
- in panel (2, 6), source bin 6 lies behind lens bin 2: CoCoA's
  $`\gamma_t/\sigma`$ reaches 93, and the same fractional offset gives
  $`\lvert\Delta\gamma_t\rvert/\sigma = 0.024`$.

Panel (8, 3), which DESC-CCL cannot transform
([Appendix](#ccl_appendix_fail)), is one of the blank panels.

![Roman-Real gamma_t](cocoa_comparison/figures/roman_real_cosmologies_gammat.png)

**Roman-Real, $`w(\theta)`$.** At most
$`\lvert\Delta w\rvert/\sigma = 0.088`$.

![Roman-Real w](cocoa_comparison/figures/roman_real_cosmologies_w.png)

**Roman-Real, $`\xi_+`$ and $`\xi_{-}`$.** At most
$`\lvert\Delta\xi_+\rvert/\sigma = 0.050`$ and
$`\lvert\Delta\xi_{-}\rvert/\sigma = 0.059`$.

![Roman-Real xi+](cocoa_comparison/figures/roman_real_cosmologies_xip.png)
![Roman-Real xi-](cocoa_comparison/figures/roman_real_cosmologies_xim.png)

## TATT intrinsic alignments <a name="ccl_tatt"></a>

The comparison repeated with TATT intrinsic alignments at the five
cosmologies:
- CoCoA: `IA_model: 1`, TATT terms from CFASTPT (`IA_code: 0`, the C port
  of FAST-PT in cosmolike);
- DESC-CCL: `EulerianPTCalculator` (FAST-PT), variant `tatt:` of
  `ccl_compute.py`.

TATT parameters (those of this repository's benchmark scripts):

    A1: 0.7
    eta1: -1.7
    A2: -1.36
    eta2: -2.5
    bTA: 1
    pivot redshift: 0.62

The mapping of the TATT conventions between the codes is in the
[Appendix](#ccl_appendix_tatt). With $`A_2 = b_{\rm TA} = 0`$, the `tatt:`
variant reproduces the NLA reference to $`\Delta\chi^2 = 8\times10^{-5}`$.

$`\Delta\chi^2`$ between DESC-CCL (reference settings) and CoCoA, TATT:

LSST-Y1:

| cosmology | $`\Delta\chi^2`$ 3x2pt | $`\Delta\chi^2`$ $`\xi_\pm`$ only | $`\Delta\chi^2`$ $`\gamma_t`$ only | $`\Delta\chi^2`$ $`w(\theta)`$ only |
|---|---|---|---|---|
| fiducial | 8.89 | 0.0018 | 7.46 | 6.26 |
| $`\Omega_m = 0.25`$ | 6.62 | 0.0006 | 4.96 | 5.48 |
| $`\Omega_m = 0.35`$ | 10.76 | 0.0059 | 9.74 | 6.46 |
| $`n_s = 0.92`$ | 9.21 | 0.0018 | 7.74 | 6.55 |
| $`n_s = 1.01`$ | 8.59 | 0.0020 | 7.22 | 5.97 |

Roman-Real:

| cosmology | $`\Delta\chi^2`$ 3x2pt | $`\Delta\chi^2`$ $`\xi_\pm`$ only | $`\Delta\chi^2`$ $`\gamma_t`$ only | $`\Delta\chi^2`$ $`w(\theta)`$ only |
|---|---|---|---|---|
| fiducial | 0.237 | 0.058 | 0.280 | 0.096 |
| $`\Omega_m = 0.25`$ | 0.168 | 0.022 | 0.196 | 0.087 |
| $`\Omega_m = 0.35`$ | 0.306 | 0.123 | 0.378 | 0.098 |
| $`n_s = 0.92`$ | 0.244 | 0.055 | 0.291 | 0.099 |
| $`n_s = 1.01`$ | 0.222 | 0.056 | 0.269 | 0.091 |

| comparison (fiducial cosmology, TATT) | $`\Delta\chi^2`$, LSST-Y1 | $`\Delta\chi^2`$, Roman-Real |
|---|---|---|
| CoCoA TATT vs CoCoA NLA, 3x2pt (size of the TATT terms) | 1742 | 1307 |
| CoCoA TATT vs CoCoA NLA, $`\xi_\pm`$ only | 1677 | 1293 |
| CoCoA default vs CoCoA high accuracy, 3x2pt | 0.005 | 0.008 |
| DESC-CCL PT tables at 320 vs 160 $`k`$ per decade, 3x2pt | $`8\times10^{-9}`$ | $`4\times10^{-7}`$ |
| DESC-CCL vs CoCoA, both in Limber, 3x2pt | 0.159 | 0.031 |
| DESC-CCL given the separable table vs CoCoA, 3x2pt | 0.22 | 0.066 |

1. The TATT terms agree. Their size is $`\Delta\chi^2 = 1677`$ (LSST-Y1) and
   $`\Delta\chi^2 = 1293`$ (Roman-Real) in $`\xi_\pm`$, while the codes
   differ in $`\xi_\pm`$ by $`\Delta\chi^2 = 0.0018`$ and
   $`\Delta\chi^2 = 0.058`$ (NLA: 0.0013 and 0.058).
2. The 3x2pt difference is the FKEM offset of [Section 4](#ccl_fkem):
   $`\Delta\chi^2 = 8.89`$ and $`0.237`$ with TATT, $`8.76`$ and $`0.228`$
   with NLA. The separable table lowers it to $`\Delta\chi^2 = 0.22`$ and
   $`0.066`$.
3. Above $`\ell \approx 5\times10^4`$ the TATT $`C_\ell`$ differ where TATT
   dominates; this does not reach $`\xi_\pm`$ above 2.5'
   ([Appendix](#ccl_appendix_tatt)).

Figures, as in [Figures](#ccl_figures). LSST-Y1: at most
$`\lvert\Delta\xi_+\rvert/\sigma = 0.020`$,
$`\lvert\Delta\xi_{-}\rvert/\sigma = 0.010`$ and
$`\lvert\Delta\gamma_t\rvert/\sigma = 0.534`$ (the FKEM offset); its
$`w(\theta)`$ is the NLA figure.

![LSST-Y1 xi+ TATT](cocoa_comparison/figures/lsst_y1_tatt_cosmologies_xip.png)
![LSST-Y1 gamma_t TATT](cocoa_comparison/figures/lsst_y1_tatt_cosmologies_gammat.png)

Roman-Real: at most $`\lvert\Delta\xi_+\rvert/\sigma = 0.049`$,
$`\lvert\Delta\xi_{-}\rvert/\sigma = 0.059`$ and
$`\lvert\Delta\gamma_t\rvert/\sigma = 0.045`$. The blank $`\gamma_t`$
panels follow the NLA rule on CoCoA's TATT data vector, so panel (4, 3) is
blank with TATT ($`\gamma_t/\sigma < 1`$) but not with NLA.

![Roman-Real xi+ TATT](cocoa_comparison/figures/roman_real_tatt_cosmologies_xip.png)
![Roman-Real gamma_t TATT](cocoa_comparison/figures/roman_real_tatt_cosmologies_gammat.png)

## What it took to run DESC-CCL <a name="ccl_run"></a>

| symptom | cause | resolution |
|---|---|---|
| `CCLError` 1040 for full-sky $`\xi_\pm`$ | CCL 3.3 has no full-sky $`\xi_\pm`$ | pyccl built from PR #1296 ([compilation recipe](#ccl_installation)) |
| `AttributeError` for `np.trapz` in FAST-PT 4.0.0 | NumPy 2.4 removed `np.trapz` | FAST-PT 4.1.0 (`ccldev.yml`), whose TATT data vectors match 4.0.0 bit for bit |
| `ccl_angular_cls_limber(): integration error`, Roman-Real lens bins 7 and 8 with RSD | the growth table of `cocoa_export.py` ended at $`z = 6`$ | growth from CAMB to $`z = 49`$ |
| same error, lens bin 8, $`\ell = 2`$ only | the Limber RSD kernel evaluates the background at $`\chi_{\ell+1} = \chi\,(\ell + 3/2)/(\ell + 1/2)`$, which is $`1.4\chi`$ at $`\ell = 2`$ ($`z \approx 14`$ for $`z = 4`$); `ccl_compute.py` cut CoCoA's $`\chi(z)`$ table at $`z = 10`$ | CoCoA's $`\chi(z)`$ to $`z = 50`$ |
| $`H(z)`$ off by $`3\times10^{-4}`$ above $`z = 3`$ | `np.gradient` of $`\chi(z)`$ where the $`z`$ grid coarsens | cubic-spline derivative (agrees with CCL's own $`H(z)`$ to $`10^{-5}`$) |
| Eisenstein-Hu cosmology needs $`\sigma_8`$ | the benchmark modeling uses DESC-CCL's own $`P(k)`$ | `ccl.sigma8` of the CAMB-table cosmology |
| `correlation` fails for two $`\gamma_t`$ pairs | [Appendix](#ccl_appendix_fail) | not worked around: pairs left out |

CoCoA side:
1. cosmolike reads the data files once per process, so the full data vector
   (a scratch dataset with `ones.mask`) and the masked covariance come from
   separate runs.
2. The Roman-Real covariance is not positive definite with every point, so
   Roman-Real uses its mask.
3. Cobaya returns $`\chi(z)`$ only at requested redshifts, so the export
   reads it on the likelihood's $`z`$ grid.

## Installation and compilation <a name="ccl_installation"></a>

We assume Conda is installed. Open a fresh Bash terminal in
`CCL-benchmark/`, separate from Cocoa's runtime environment.

This follows the OneCovariance benchmark's setup/compile/start/stop
sequence. The pinned [ccldev.yml](ccldev.yml) supplies a Python 3.12 Conda
base; `.local` is private to this repository. Cocoa keeps its own
Python 3.11 environment.

**Step :one:**: create the Conda base once.

```bash
conda env create --file=ccldev.yml
```

**Step :two:**: activate the base.

```bash
conda activate ccldev
```

**Step :three:**: inspect
[set_installation_options.sh](set_installation_options.sh).
It selects the CCL PR revision and checkout path. To reuse an existing
PR checkout, edit `CCL_PATH` in that file to its absolute path. Setup checks
its revision and leaves an existing checkout unchanged.

**Step :four:**: create `.local` and prepare the pinned CCL checkout.

```bash
source setup_ccl.sh
```

**Step :five:**: compile CCL with the Conda libraries and check its import.

```bash
source compile_ccl.sh
```

**Step :six:**: activate the private environment.

```bash
source start_ccl.sh
```

| File | Purpose |
| --- | --- |
| [ccldev.yml](ccldev.yml) | Create the pinned Conda base. |
| [set_installation_options.sh](set_installation_options.sh) | Select CCL PR #1296 at commit `647ad4a` and its checkout path. |
| [setup_ccl.sh](setup_ccl.sh) | Create `.local`; clone the pinned source if it is absent. |
| [compile_ccl.sh](compile_ccl.sh) | Build the prepared source and connect it to `.local`. |
| [start_ccl.sh](start_ccl.sh) | Activate the private Python environment. |
| [stop_ccl.sh](stop_ccl.sh) | Restore the shell's previous Python environment. |

The study still uses [CCL PR #1296](https://github.com/LSSTDESC/CCL/pull/1296).
Installing a released `pyccl` package instead does not reproduce its
full-sky, bin-averaged transforms. The environment scripts preserve
that revision and the CMake build recipe.

> [!NOTE]
> Shell syntax and environment activation have been checked. A fresh
> dependency installation and native build through this recipe have not
> yet been tested.

### Starting and stopping later sessions

After installation, open a fresh Bash terminal in `CCL-benchmark/`.
Setup and compilation are not needed for each calculation.

**Step :one:**: activate the Conda base.

```bash
conda activate ccldev
```

**Step :two:**: activate the private environment.

```bash
source start_ccl.sh
```

**Step :three:**: after the calculation, leave the private environment.

```bash
source stop_ccl.sh
```

## Reproduce <a name="ccl_reproduce"></a>

> [!WARNING]
> Use the [recorded CoCoA versions](#ccl_appendix_versions) to reproduce the
> saved comparison. `cocoa_export.py` fixes the exported growth reference
> at $`5\times10^{-4}\ {\rm Mpc}^{-1}`$, while current CoCoA uses
> `growth_k: 0.05` for the [physical reason above](#ccl_growth_choice).
> Running the script unchanged against current CoCoA would give the two
> codes different growth inputs. The saved
> `growth_sub` diagnostic changes DESC-CCL's growth only; it is not a
> rerun of the current CoCoA model.

### Export CoCoA inputs

We assume Cocoa is installed with the LSST Y1 and Roman real projects
and their data. Follow the
[Cocoa Conda recipe](https://github.com/CosmoLike/cocoa#required_packages_conda)
for its Python 3.11 base. Open a separate Bash terminal in `Cocoa/`.
Replace `cocoa` if the installed Conda base has another name.
Use the same absolute `<run folder>` path throughout this section.

**Step :one:**: activate Cocoa's Conda base.

```bash
conda activate cocoa
```

**Step :two:**: load Cocoa's runtime environment.

```bash
source start_cocoa.sh
```

**Step :three:**: enter this benchmark repository.

```bash
cd "<CCL-benchmark folder>"
```

**Step :four:**: export the data vectors, tables and covariances.

```bash
bash cocoa_comparison/run_cocoa.sh "<run folder>"
```

### Compute DESC-CCL data vectors

We assume installation is complete. Open a fresh Bash terminal in
`CCL-benchmark/`. `<PR build folder>` is the absolute checkout path selected
in `set_installation_options.sh`; `<Cocoa folder>` ends in `Cocoa/`.

**Step :one:**: activate the Conda base.

```bash
conda activate ccldev
```

**Step :two:**: activate the private CCL environment.

```bash
source start_ccl.sh
```

**Step :three:**: run CCL on the exported inputs.

```bash
CCL_PYTHON="$PWD/.local/bin/python" CCL_PR="<PR build folder>" COCOA_ROOTDIR="<Cocoa folder>" bash cocoa_comparison/run_ccl.sh "<run folder>"
```

### Write tables and figures

We assume Cocoa is installed. Open a fresh Bash terminal in `Cocoa/`.
The figures use cosmolike_core's `plot_datavectors.py`, with LaTeX text
rendering: a LaTeX installation must be on `PATH`.

**Step :one:**: activate Cocoa's Conda base.

```bash
conda activate cocoa
```

**Step :two:**: load Cocoa's runtime environment.

```bash
source start_cocoa.sh
```

**Step :three:**: enter the benchmark repository.

```bash
cd "<CCL-benchmark folder>"
```

**Step :four:**: write the data-vector comparison tables.

```bash
CMP_WORK="<run folder>" python cocoa_comparison/scripts/results.py
```

**Step :five:**: write the angular-spectrum comparison tables.

```bash
CMP_WORK="<run folder>" python cocoa_comparison/scripts/harmonic.py
```

**Step :six:**: draw the figures.

```bash
CMP_WORK="<run folder>" python cocoa_comparison/scripts/plots.py cocoa_comparison/figures
```

### Measure execution time

We assume both codes are installed and the five-cosmology exports exist.
Open a fresh Bash terminal in `Cocoa/`. Run one timing campaign at a time
on a quiet machine. The script uses eight OpenMP threads; see
[Execution time](#ccl_time) for the measured work.

**Step :one:**: activate Cocoa's Conda base.

```bash
conda activate cocoa
```

**Step :two:**: load Cocoa's runtime environment.

```bash
source start_cocoa.sh
```

**Step :three:**: enter the benchmark repository.

```bash
cd "<CCL-benchmark folder>"
```

**Step :four:**: time both codes sequentially.

```bash
CCL_PYTHON="$PWD/.local/bin/python" CCL_PR="<PR build folder>" bash cocoa_comparison/run_timing.sh "<run folder>"
```

The diagnostics behind [Section 4](#ccl_fkem) and the transform failures are
`cocoa_comparison/scripts/diag_fkem_offset.py`, `diag_growth.py`,
`diag_anchor.py` and `diag_l7s2.py` (usage in each file).

## Appendix <a name="ccl_appendix"></a>

### FAQ: How do the Limber angular power spectra compare? <a name="ccl_appendix_cl"></a>

Limber $`C_\ell`$ at 32 $`\ell`$ from 20 to $`\ell_{\max}`$, NLA, fiducial
cosmology. Each cell is
$`\lvert C_\ell^{\rm CCL}/C_\ell^{\rm CoCoA} - 1\rvert`$: the median over
bin pairs / the maximum over pairs with $`\lvert C_\ell\rvert`$ above 1% of
the largest.

| project | spectrum | $`\lvert C_\ell^{\rm CCL}/C_\ell^{\rm CoCoA} - 1\rvert`$ median / max, $`20 \le \ell < 66`$ | same, $`66 \le \ell < 1000`$ | same, $`1000 \le \ell \le 5000`$ | same, $`5000 < \ell \le \ell_{\max}`$ |
|---|---|---|---|---|---|
| LSST-Y1 | $`C_{ss}`$ | 2.7e-4 / 1.7e-3 | 8.4e-5 / 1.1e-3 | 7.4e-5 / 2.2e-3 | 1.8e-4 / 4.0e-3 |
| LSST-Y1 | $`C_{gs}`$ | 2.9e-4 / 2.2e-3 | 3.4e-4 / 3.8e-3 | 3.2e-4 / 5.7e-3 | 3.9e-4 / 3.7e-3 |
| LSST-Y1 | $`C_{gg}`$ | 5.4e-4 / 2.2e-3 | 3.0e-5 / 2.0e-4 | 2.5e-5 / 5.1e-5 | 3.3e-5 / 1.0e-4 |
| Roman-Real | $`C_{ss}`$ | 5.5e-5 / 6.5e-4 | 7.3e-5 / 5.8e-4 | 1.2e-4 / 1.0e-3 | 2.1e-4 / 9.3e-4 |
| Roman-Real | $`C_{gs}`$ | 3.0e-4 / 1.9e-3 | 3.6e-4 / 1.9e-3 | 3.3e-4 / 1.8e-3 | 5.8e-4 / 1.8e-3 |
| Roman-Real | $`C_{gg}`$ | 9.3e-4 / 4.3e-3 | 4.2e-5 / 1.0e-3 | 2.7e-5 / 3.0e-3 | 3.7e-5 / 3.5e-3 |

Most of the both-Limber $`\Delta\chi^2`$ (Results, row 5) is $`C_{gg}`$
below $`\ell = 66`$, in $`w(\theta)`$.

Non-Limber $`C_{gg}`$ (CoCoA's `C_gg_tomo`, DESC-CCL's FKEM at the reference
settings), $`C_\ell^{\rm CCL}/C_\ell^{\rm CoCoA} - 1`$, lowest to highest
over the lens bins:

| project (lowest to highest lens bin) | $`C_{gg}^{\rm CCL}/C_{gg}^{\rm CoCoA} - 1`$, $`\ell = 2`$ | same, $`\ell = 10`$ | same, $`\ell = 50`$ | same, $`\ell = 140`$ |
|---|---|---|---|---|
| LSST-Y1 | −1.60% to −0.93% | −1.67% to −0.89% | −1.74% to −0.80% | −1.67% to −0.93% |
| Roman-Real | −0.58% to −0.01% | −0.45% to −0.05% | −0.42% to +0.30% | −0.41% to −0.08% |

### FAQ: How much do modeling choices change DESC-CCL? <a name="ccl_appendix_modeling"></a>

One change to DESC-CCL's reference settings at a time, fiducial cosmology:

| change | compared with | $`\Delta\chi^2`$, LSST-Y1 | $`\Delta\chi^2`$, Roman-Real |
|---|---|---|---|
| none (reference) | CoCoA | 8.76 | 0.228 |
| RSD also in $`\gamma_t`$ | CoCoA | 8.70 | 0.258 |
| $`C_{gs}`$ in Limber | CoCoA | 9.23 | 0.71 |
| no RSD | CoCoA | 115.4 | 6.98 |
| full-sky at the bin centers (no bin averaging) | CoCoA | 10.3 | 22.8 |
| full-sky at the bin centers, $`\xi_\pm`$ only | CoCoA | 2.0 | 28.3 |
| flat-sky FFTLog at the bin centers | CoCoA | 12.7 | 22.6 |
| flat-sky FFTLog at the bin centers, $`\xi_\pm`$ only | CoCoA | 1.8 | 19.4 |
| DESC-CCL's Eisenstein-Hu and halofit $`P(k)`$ | DESC-CCL reference | 21.3 | 58.8 |
| this repository's benchmark modeling (list below) | CoCoA | 153.6 | 55.9 |

Bin centers move Roman-Real more because its bins are wider:
$`\Delta\ln\theta = 0.31`$ against 0.23 in LSST-Y1.

The benchmark-modeling row applies the choices of `ccl_test_lsst.py` and
`ccl_test_roman.py` to CoCoA's layout:
1. DESC-CCL's Eisenstein-Hu linear and halofit nonlinear $`P(k)`$, with
   $`\sigma_8`$ from CoCoA's linear table;
2. $`C_{gs}`$ in Limber;
3. no RSD;
4. `l_limber=100` and `fkem_Nchi=500`;
5. flat-sky FFTLog at the bin centers;
6. NLA intrinsic alignments, as every other row (the scripts use TATT).

The row describes the legacy benchmark scripts, not the reference
configuration used for the [M2 Pro timings](#ccl_time).

### FAQ: Which galaxy-galaxy lensing pairs can DESC-CCL not transform? <a name="ccl_appendix_fail"></a>

Two pairs: LSST-Y1 (lens 5, source 1) and Roman-Real (lens 8, source 3). In
both, the lens bin lies behind the source bin, so the Limber $`C_{gs}`$ is
zero at every $`\ell`$, while FKEM gives a nonzero $`C_{gs}`$ below
$`\ell = 150`$.
1. DESC-CCL's `correlation` fails on these $`C_\ell`$: Legendre reports
   `ran out of memory`, FFTLog reports `failed to create spline`.
2. The failing call extrapolates the $`C_\ell`$ spline in log-log beyond
   $`\ell_{\max}`$ (`ccl_f1d_extrap_logx_logy` in `ccl_correlation.c`),
   which needs the last two values nonzero and of one sign.
3. Here the last two values are exactly zero.

The comparison leaves both pairs out. CoCoA's mask removes the LSST-Y1 pair;
in Roman-Real, 13 points the mask keeps are left out. CoCoA's $`\gamma_t`$
on those 13 points is below $`3\times10^{-12}`$ and gives
$`\Delta\chi^2 = 2\times10^{-11}`$ on its own.

### FAQ: How are the TATT conventions mapped? <a name="ccl_appendix_tatt"></a>

| convention | CoCoA | DESC-CCL setting |
|---|---|---|
| $`C_1`$ | $`A_1(z)\,C_1\rho_{\rm crit}\,\Omega_m/D`$, $`C_1\rho_{\rm crit} = 0.01389`$ (sign in the integrand) | `translate_IA_norm(a1=A1(z) 0.01389/(5e-14 RHO_CRITICAL))`, so $`c_1 = -C_1`$ |
| $`C_{1\delta}`$ | $`b_{\rm TA} C_1`$ | `a1delta = b_TA a1` |
| $`C_2`$ | $`A_2(z)\,C_1\rho_{\rm crit}\,\Omega_m/D^2`$, times 5 in the kernels | `a2` with the same factor, `Om_m2_for_c2=False`, so $`c_2 = 5 C_2`$ |
| one-loop terms | FAST-PT kernels (CFASTPT) of $`P_{\rm lin}(k,0)`$ times $`D^4`$ | FAST-PT kernels of $`P_{\rm lin}(k,0)`$ times $`D^4`$ |
| tree-level term | $`C_1 P_{\rm nl}`$ | `b1_pk_kind="nonlinear"` |
| $`\xi_\pm`$ | $`C_{EE}`$ (GG + GI + IG + II) $`\pm`$ $`C_{BB}`$ (II) | `correlation` of $`C_{EE} \pm C_{BB}`$ (`return_ia_bb=True`) |
| $`\gamma_t`$ | non-Limber term with the $`C_1`$ part only (as NLA); the $`b_{\rm TA}`$ and $`A_2`$ terms in Limber | the reference FKEM call, plus Limber $`C_{gI}`$ from the `m:cdelta` and `m:c2` templates |
| PT tables | 1100 $`k`$, $`1.7\times10^{-5}`$ to $`334\ h\,{\rm Mpc}^{-1}`$ | 160 per decade, $`10^{-5}`$ to $`200\ {\rm Mpc}^{-1}`$, FAST-PT windows as CoCoA |

The [comparison script](cocoa_comparison/scripts/ccl_compute.py) applies
these conversions before calling DESC-CCL's TATT calculation.

Limber $`C_\ell`$ with TATT,
$`\lvert C_\ell^{\rm CCL}/C_\ell^{\rm CoCoA} - 1\rvert`$ (median / maximum,
as in the NLA table):

| project | spectrum | $`\lvert C_\ell^{\rm CCL}/C_\ell^{\rm CoCoA} - 1\rvert`$ median / max, $`20 \le \ell < 66`$ | same, $`66 \le \ell < 1000`$ | same, $`1000 \le \ell \le 5000`$ | same, $`5000 < \ell \le \ell_{\max}`$ |
|---|---|---|---|---|---|
| LSST-Y1 | $`C_{ss}^{EE}`$ | 2.7e-4 / 1.2e-3 | 6.1e-5 / 7.5e-4 | 6.4e-5 / 5.7e-3 | 2.2e-4 / 2.5e-2 |
| LSST-Y1 | $`C_{ss}^{BB}`$ | 7.1e-4 / 5.5e-3 | 7.0e-4 / 5.4e-3 | 1.4e-3 / 5.2e-3 | 1.4e-3 / 5.1e-3 |
| LSST-Y1 | $`C_{gs}`$ | 3.6e-5 / 2.5e-3 | 4.5e-5 / 3.3e-3 | 5.4e-5 / 5.1e-3 | 9.8e-5 / 2.6e-2 |
| Roman-Real | $`C_{ss}^{EE}`$ | 5.3e-5 / 6.2e-4 | 7.3e-5 / 1.2e-3 | 8.4e-5 / 1.8e-3 | 1.7e-4 / 4.9e-1 |
| Roman-Real | $`C_{ss}^{BB}`$ | 3.3e-5 / 1.2e-4 | 2.2e-5 / 1.1e-4 | 3.8e-5 / 1.2e-4 | 1.2e-4 / 4.3e-3 |
| Roman-Real | $`C_{gs}`$ | 3.1e-5 / 1.7e-3 | 5.4e-5 / 1.9e-3 | 6.8e-5 / 4.9e-3 | 1.2e-4 / 1.2e-1 |

The large maxima above $`\ell = 5000`$ come from the $`k`$ support of the
TATT terms. CoCoA's TATT kernels end at $`k = 334\ h\,{\rm Mpc}^{-1}`$;
DESC-CCL extrapolates the PT spectra. Where TATT dominates $`C_{EE}`$ the
two differ:

| spectrum | $`\ell`$ | $`C_{EE}^{\rm CCL}/C_{EE}^{\rm CoCoA} - 1`$ in magnitude |
|---|---|---|
| Roman-Real, sources 1-4 ($`C_{EE}`$ with TATT is −2 times its NLA value) | $`6.9\times10^4`$ | 8% |
| Roman-Real, sources 1-4 | $`10^5`$ | 49% |
| Roman-Real, source 1 auto spectrum | $`6.9\times10^4`$ | 10% |
| LSST-Y1, source 1 auto spectrum | $`6.5\times10^4`$ | 2.5% |

The real-space $`\xi_\pm`$ difference matches the NLA one, so these
multipoles do not reach the data vector above 2.5'.

This repository's DESC-CCL benchmark scripts use these conventions from
commit `b8bfec7` on:
1. an IA-only tracer with `use_A_ia=False` (with `use_A_ia=True` the IA
   normalization is applied a second time and its sign flips);
2. $`b_{\rm TA}`$ as a parameter;
3. $`C_{BB}`$ in $`\xi_\pm`$.

The legacy Intel timings were measured before that commit. The
[M2 Pro timings](#ccl_time) use the TATT mapping documented here.

### Versions of this study's runs <a name="ccl_appendix_versions"></a>

These are the versions behind the saved 2026-10-01–02 results. Version
numbers here identify measurements; they are not installation targets for
current CoCoA. Changing the growth convention, power-spectrum tables or
likelihood defaults requires fresh data vectors and timings.

| component | version |
|---|---|
| Cocoa | `v5.02`, cosmolike_core `v5.03` + 5 commits (`26191ec`): nested $`N_a`$ above `accuracyboost: 1` (enters only the high-accuracy row), a testing fix, plotting (per-row `ylim`, bin labels from 1) |
| CAMB (Cocoa environment) | 1.6.7, Python 3.11.12, NumPy 1.26.3 |
| pyccl | PR #1296 build, commit `647ad4a` (2026-09-18), first on `PYTHONPATH` |
| DESC-CCL environment of the runs | Python 3.12.13, NumPy 2.4.3, SciPy 1.17.1, FAST-PT 4.0.0, GSL 2.7, FFTW 3.3.11, SWIG 4.5.1 |
| `ccldev.yml` | the same versions, except FAST-PT 4.1.0 (TATT data vectors identical to 4.0.0 bit for bit) |
| OpenMP threads | 4 for every run, 8 for the timings |
