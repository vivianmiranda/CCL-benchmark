# CCL and CoCoA on five surveys and the LSST Y1 accuracy benchmark

This repository tests which numerical settings of DESC-CCL (the LSST DESC
Core Cosmology Library) reproduce the LSST Y1 real-space 3x2pt prediction
of CosmoLike at its fixed `mcmc` settings. Only CCL settings change.
CosmoLike's named settings `mcmc`, `post` and `fisher` are never modified.
It also holds a [five-survey comparison](#five-surveys): the time CCL and
CoCoA take for the same 3x2pt data vector of five CoCoA projects, at an
accuracy that passes the same $`\Delta\chi^2 < 0.2`$ rule.

**Status:** the five-survey comparison is complete. The full Test A,
Test B and released flat-sky results of the LSST Y1 benchmark are pending
the three-environment campaign, and none of its CCL settings is selected.
The [local checks](#local-checks) test the code, the point samples and
the projection; they are not a Test A or Test B result. A comparison on
[twelve focused points on one Xeon](#xeon-subset) is not one either.

The main text first gives the five-survey comparison. It then states the
question, the sample, the settings and the results of the LSST Y1
benchmark. [Run the benchmark](#run) lists the commands of a normal run. The
appendices hold the methods, the reference tables and a reproduction FAQ.

## Contents

1. [CCL and CoCoA on five surveys](#five-surveys)
2. [The question](#question)
3. [The LSST Y1 sample](#sample)
4. [Fixed CosmoLike settings and varied CCL settings](#fixed-and-varied)
5. [Results](#results)
6. [Three Python environments](#environments)
7. [Run the benchmark](#run)

### Details in the appendices

8. [Appendices about the five-survey comparison](#appendix_surveys)
    1. [FAQ: How are the twelve inputs of a survey made?](#survey-inputs)
    2. [FAQ: How does CCL sample the high multipoles?](#high-ell)
    3. [FAQ: How does Roman Fourier apply the shear correction?](#fourier-endpoints)
    4. [FAQ: What does the table generator check?](#table-checks)
    5. [FAQ: How can users reproduce the five survey rows?](#five-surveys-run)
    6. [FAQ: How do the outputs build Table 1?](#five-surveys-table)
9. [Appendices about the sample](#appendix_sample)
    1. [FAQ: What is the sample center?](#fiducial)
    2. [FAQ: Which parameters do the forecasts vary?](#free-parameters)
    3. [FAQ: How do the nuisance parameters enter?](#nuisance)
10. [Appendices about the methods](#appendix_methods)
    1. [FAQ: How do the three rows project the spectra to real space?](#shared-transform)
    2. [FAQ: What is the FKEM shear correction?](#shear)
    3. [FAQ: How does CosmoLike apply the shear correction?](#shear-cosmolike)
    4. [FAQ: Where does the harmonic export switch to Limber?](#harmonic-boundary)
    5. [FAQ: How does CCL apply the matched correction?](#shear-ccl)
    6. [FAQ: Do the two codes use the same numerical grid?](#numerical-grid)
11. [Appendices with reference tables](#appendix_reference)
    1. [FAQ: Which stages does the campaign run?](#stages)
    2. [FAQ: How are the forecasts and point samples made?](#sampling)
    3. [FAQ: What do the reference checks require?](#reference)
    4. [FAQ: Which CCL candidates does Test A compare?](#selection)
    5. [FAQ: What do the negative controls change?](#negative-controls)
    6. [FAQ: What does the completeness check compare?](#completeness)
12. [Appendices about reproduction and troubleshooting](#appendix_reproduction)
    1. [FAQ: How do the scripts check the environments?](#environment-checks)
    2. [FAQ: How can users change the Slurm layout?](#slurm-layout)
    3. [FAQ: How does `--resume` choose the files it reuses?](#resume)
    4. [FAQ: What does the Limber replay check?](#replay-details)
    5. [FAQ: What does the shear correction check test?](#fkem-check-details)
    6. [FAQ: What does the projection self-check test?](#self-check-details)
    7. [FAQ: How can users score a saved pair with the project covariance?](#project-covariance)
13. [Appendices about the repository](#appendix_repository)
    1. [FAQ: Where is each part of the benchmark?](#layout)
    2. [FAQ: Where are the earlier studies?](#earlier)

## CCL and CoCoA on five surveys <a name="five-surveys"></a>

How long does CCL take to compute the same 3x2pt data vector as CoCoA, at
an accuracy that passes the $`\Delta\chi^2 < 0.2`$ rule of
[The question](#question)? This section answers that question for five
CoCoA projects: LSST Y1, Roman Real, Roman Fourier, DES Y3 and DES ×
Planck. Both codes start from the same CAMB tables and use TATT intrinsic
alignments. Each project's own mask and covariance score the difference.

**Table 1.** The mean time of one TATT data vector in each code, and the
largest $`\Delta\chi^2`$ between the two codes. Intel Xeon 6527P under
Ubuntu 24.04.5 LTS, eight OpenMP threads on eight physical cores, one
BLAS thread.

| Survey | CCL sampling | CoCoA (s) | CCL (s) | CCL / CoCoA | Max Δχ² |
|---|---|---:|---:|---:|---:|
| LSST Y1 | 64 high-ℓ nodes | 0.039 | 15.392 | 392.3× | 0.10368 |
| Roman Real | 64 high-ℓ nodes | 0.050 | 27.769 | 554.5× | 0.01956 |
| Roman Fourier | Band centers, FKEM endpoints | 0.080 | 4.264 | 53.6× | 0.02735 |
| DES Y3 | 64 high-ℓ nodes | 0.035 | 6.376 | 182.5× | 0.03057 |
| DES × Planck (optical) | 64 high-ℓ nodes | 0.034 | 6.029 | 175.9× | 0.02483 |

**What the table shows.**

- For the same data vector, CCL takes 53.6 to 554.5 times as long as
  CoCoA.
- All 60 CCL predictions, 12 per survey including the two warmups, agree
  with CoCoA to $`\Delta\chi^2 < 0.2`$. The largest value, 0.10368, is
  that of LSST Y1.
- Roman Fourier is the shortest CCL calculation. It needs spectra only at
  the band centers of the project, and no transform to angular bins.
- The DES × Planck comparison covers the optical probes only.

### What the times include <a name="five-surveys-scope"></a>

Each code computes the twelve predictions of
a survey in one process. The first two are warmups. Each time is the mean
of the other ten, and the accuracy check includes all twelve.

- CoCoA: the production data-vector call of the project likelihood, at the
  settings of the project's CAMB MCMC example with TATT.
- CCL: the calculator setup, TATT, the projection and any interpolation,
  with CCL PR #1296 at `647ad4a4`. For every survey the first candidate of
  the fixed order, `c0`, passed
  ([FAQ: Which CCL candidates does Test A compare?](#selection)).
- Neither time includes CAMB, reading the input files or the scoring.

Each real-space CCL time uses 64 high-ℓ nodes, the fastest of three
grids that passed
([FAQ: How does CCL sample the high multipoles?](#high-ell)). Roman
Fourier computes the shear correction only at the integer neighbors of
its low band centers
([FAQ: How does Roman Fourier apply the shear correction?](#fourier-endpoints)).

**What the table does not show.**

- The twelve inputs of a survey share one point of its parameter space,
  except $`A_s`$, which steps by 0.1% from one input to the next
  ([FAQ: How are the twelve inputs of a survey made?](#survey-inputs)).
  The table measures time at that point. It is not an accuracy test
  across the prior: the LSST Y1 benchmark of the next sections is.
- The ratios compare the two codes at these settings only. CCL settings
  coarser than `c0` were not tried.
- The [CoCoA README](https://github.com/SBU-COSMOLIKE/cocoa) rounds the
  CCL times to tenths of a second and lists them beside CoCoA release
  times measured with EMUL2 inputs. Use the paired CAMB measurements in
  Table 1 for CCL / CoCoA ratios.

**The covariance column of that table.** It lists about 48 h for a TJPCov
Roman Fourier covariance. That time is extrapolated from 102 timed blocks,
34 for each of the Gaussian, SSC and cNG terms, and TJPCov's models differ
from CoCoA's
([the TJPCov estimate](https://github.com/vivianmiranda/tjcovbenchmark#roman-fourier)).
No real-space TJPCov time is reported.

To rebuild both tables from the [saved measurements](records/cocoa_v6_candidate/),
run this command in the repository root. It uses only the Python standard
library and checks the recorded predictions before printing the tables.

```bash
python3 scripts/render_performance_table.py
```

See [what the generator checks](#table-checks) and
[how to repeat the measurements](#five-surveys-run).

## The question <a name="question"></a>

CosmoLike computes the LSST Y1 3x2pt data vector: cosmic shear
$`\xi_\pm(\theta)`$, galaxy-galaxy lensing $`\gamma_t(\theta)`$ and galaxy
clustering $`w(\theta)`$. The benchmark asks which CCL settings give the
same vector, measured by

```math
\Delta\chi^2 = \left(d_\mathrm{CCL} - d_\mathrm{CL}\right)^T C^{-1}
               \left(d_\mathrm{CCL} - d_\mathrm{CL}\right) < 0.2 ,
```

where $`d_\mathrm{CCL}`$ and $`d_\mathrm{CL}`$ are the CCL and CosmoLike
vectors and $`C`$ is the covariance of the retained entries. Both codes
use one CAMB run per point: CosmoLike installs its tables, and CCL receives
the same power spectra, distances, expansion rate and growth through
`pyccl.CosmologyCalculator`.

Each score also gives the marginal $`\Delta\chi^2`$ of each probe $`k`$
($`\xi_+`$, $`\xi_-`$, $`\gamma_t`$ or $`w`$):

```math
\Delta\chi^2_k = \delta_k^T \left(C_{kk}\right)^{-1} \delta_k .
```

Here $`\delta_k`$ is the part of the difference that belongs to probe $`k`$,
and $`C_{kk}`$ is that probe's block of the covariance. This is the
$`\Delta\chi^2`$ the probe would have if it were analysed alone.

**Table 2.** The three rows of the benchmark: the CCL build, the
real-space transform and the pass rule of each row.

| Row | CCL build | Real-space transform | Pass rule |
|---|---|---|---|
| Test A | released CCL 3.3.3 | CosmoLike's bin-averaged operator applied to CCL's C<sub>ℓ</sub> (the shared transform) | Δχ² < 0.2 against CosmoLike `mcmc` at all 25 focused points |
| Test B | CCL PR #1296 at `647ad4a4` | CCL's own full-sky, bin-averaged Legendre transform | Δχ² < 0.2 against CosmoLike `mcmc` at all 25 focused points |
| Released flat-sky | released CCL 3.3.3 | CCL's flat-sky FFTLog transform at area-weighted bin centers | none |

- **Test A** selects the CCL settings of the harmonic spectra $`C_\ell`$.
  Released CCL 3.3.3 has no bin-averaged transform (its `pyccl.correlation`
  has no `theta_max` argument), so CosmoLike's operator projects its
  spectra.
- **Test B** runs at the setting that Test A selects. It checks CCL's own
  transform, independently of the shared transform.
- **Released flat-sky** shows users of released CCL the size of the
  real-space difference with its built-in transform.

A bin-averaged transform averages the real-space prediction over each
angular bin. The flat-sky row evaluates the prediction at one angle per
bin, the area-weighted bin center. The three transforms are written out in
[FAQ: How do the three rows project the spectra to real space?](#shared-transform).

## The LSST Y1 sample <a name="sample"></a>

[`cclbench/survey.py`](cclbench/survey.py) defines the synthetic LSST Y1
sample. It follows the standalone LSST Y1 3x2pt example, and the TJPCov
benchmark receives the same arrays. The forecast, operator and CosmoLike
stages record the SHA-256 of `survey.py`, and the unit tests pin it.

**Table 3.** The synthetic LSST Y1 sample of `survey.py`.

| Quantity | Value |
|---|---|
| Area | 12300 deg² |
| Lens density | 18 galaxies per arcmin² |
| Source density | 10 galaxies per arcmin² |
| Shape noise | σ<sub>e</sub> = 0.26 per ellipticity component |
| Lens bins | 5, photo-z edges 0.2, 0.4, 0.6, 0.8, 1.0, 1.2 |
| Lens parent n(z) | z₀ = 0.26, α = 0.94, σ<sub>z0</sub> = 0.03 |
| Source bins | 5, equal numbers of galaxies |
| Source parent n(z) | z₀ = 0.13, α = 0.78, σ<sub>z0</sub> = 0.05 |
| Angular bins | 26 logarithmic bins from 2.5 to 900 arcmin |
| Data vector | 15 ξ₊ pairs, 15 ξ₋ pairs, 25 γ<sub>t</sub> pairs and 5 w autocorrelations: 1560 entries |
| Retained entries | 959 after the scale mask ([`records/local_validation.json`](records/local_validation.json)) |

The parent density is proportional to $`z^2 \exp[-(z/z_0)^\alpha]`$. At
true redshift $`z`$ the photo-z is Gaussian with standard deviation
$`\sigma_{z0}(1+z)`$.

Two models describe the intrinsic alignment (IA) of source-galaxy shapes
with the surrounding matter. NLA, the nonlinear alignment model, has an
amplitude $`A_1`$ with redshift slope $`\eta_1`$. TATT, the tidal alignment
and tidal torquing model, adds a torquing amplitude $`A_2`$ with slope
$`\eta_2`$ and a density-weighting coefficient $`b_\mathrm{TA}`$.

A shear field has E modes, which are gradient-like, and B modes, which are
curl-like. Their power spectra are $`C^{EE}_\ell`$ and $`C^{BB}_\ell`$.
Lensing and NLA produce E modes only; TATT also produces B modes.

The sample center, the parameters that the forecasts vary and the
conventions of the nuisance parameters are in the
[Appendices about the sample](#appendix_sample).

The covariance is an input file, read from `BENCH_COVARIANCE`. The
repository does not ship it. The LSST Y1 example of the standalone
CosmoLike core computes it
([Make the synthetic covariance](#make-covariance)). The run refuses a file
whose n(z) tables, angular bins or 1560-entry layout differ from this
sample. The recorded local checks used the covariance whose SHA-256 is in
[`records/local_validation.json`](records/local_validation.json).

## Fixed CosmoLike settings and varied CCL settings <a name="fixed-and-varied"></a>

The benchmark keeps CosmoLike fixed and varies CCL. Both codes project
the power spectra onto the sky with the same two methods:

- The Limber approximation projects a three-dimensional power spectrum
  onto the sky with one wavenumber, $`k = (\ell + 1/2)/\chi`$, at each
  comoving distance $`\chi`$. Its error grows toward low $`\ell`$.
- FKEM is the non-Limber method of
  [Fang, Krause, Eifler and MacCrann](https://arxiv.org/abs/1911.11947).
  Up to a switch multipole, it projects the linear part of $`C_\ell`$
  without the Limber approximation.

Cosmic shear receives the FKEM correction below the cap
$`\ell_\mathrm{cap}`$, CosmoLike's `lmax_nonlimber`
([FAQ: What is the FKEM shear correction?](#shear)). The switches of
$`w`$ and $`\gamma_t`$ are in
[FAQ: Which CCL candidates does Test A compare?](#selection).

CosmoLike runs at the three named settings of its pip package (Table 4).

**Table 4.** The named CosmoLike settings: where the benchmark uses each
one, its maximum multipole $`\ell_\mathrm{max}`$ and its cosmic-shear
non-Limber tolerance.

| Setting | Use in the benchmark | ℓ<sub>max</sub> | Shear non-Limber tolerance |
|---|---|---:|---|
| `mcmc` | the reference of the Test A and Test B gates on the focused points | 100000 | above zero |
| `post` | the reference check of `mcmc`, and the reference of the advisory scores on the broad and held points | 200000 | zero |
| `fisher` | the Fisher forecasts, the mean of the synthetic covariance and the projection self-check | 100000 | zero |

With a shear tolerance above zero, CosmoLike can stop the FKEM correction
of a shear pair before the cap. At zero, it corrects every pair up to
$`\ell_\mathrm{cap} - 1`$
([FAQ: How does CosmoLike apply the shear correction?](#shear-cosmolike)).

Test A compares four CCL candidates, `c0` to `c3`, in a fixed order of
cost. Each candidate sets the eight CCL settings of Table 5. A larger value
is finer and costs more, except for the two tolerances, where a smaller
value is finer.

**Table 5.** The eight CCL settings that the candidates vary.

| Setting | What it controls |
|---|---|
| `fkem_Nchi` | the number of comoving distances in CCL's logarithmic FKEM grid |
| `kernel_samples` | the number of samples of each tracer's radial kernel |
| `integration_epsrel` | the relative tolerance of CCL's general numerical integrals |
| `limber_epsrel` | the relative tolerance of the Limber integral |
| `limber_rule` | the Gauss–Kronrod rule of the Limber integral, as a GSL key |
| `pt_nk_per_decade` | the wavenumbers per decade of the FAST-PT tables of the TATT terms |
| `pt_z_samples` | the number of redshifts of the FAST-PT tables of the TATT terms |
| `correlation_samples` | the number of multipoles that `pyccl.correlation` samples in Test B and the flat-sky row |

The values of `c0` to `c3`, the settings that every candidate shares and
the selection rule are in
[FAQ: Which CCL candidates does Test A compare?](#selection). CCL adds the
same FKEM shear correction as CosmoLike, with the same kernel, pivot,
separable spectrum and multipole range, on its own numerical grid
([FAQ: Do the two codes use the same numerical grid?](#numerical-grid)).

## Results <a name="results"></a>

**Table 6.** The selected CCL setting of each row of Table 2, for each IA
model.

| Row | IA model | Selected CCL setting | Status |
|---|---|---|---|
| Test A | NLA | none | pending the three-environment campaign |
| Test A | TATT | none | pending the three-environment campaign |
| Test B | NLA | none | pending the three-environment campaign |
| Test B | TATT | none | pending the three-environment campaign |
| Released flat-sky | NLA | none | pending the three-environment campaign |
| Released flat-sky | TATT | none | pending the three-environment campaign |

The full Test A, Test B and released flat-sky results are pending the
three-environment campaign. There is no selected setting. No value enters
this table before the campaign writes its report files,
`runs/reports/nla.json` and `runs/reports/tatt.json`.

### How to read the scores <a name="reading"></a>

Each score compares a CCL vector with a CosmoLike vector at one point, on
the 959 retained entries. Each row lists the total and the marginal
per-probe $`\Delta\chi^2`$ of [The question](#question).

The campaign scores three samples of 25 points for each IA model:

- **Focused:** 13 points inside the joint 68% Fisher region and 12 between
  the joint 68% and 95% regions.
- **Broad:** prior draws, Gaussian for $`\Delta z`$ and $`m`$ and uniform in
  the boxes of the other parameters.
- **Held:** broad draws with $`\Omega_m`$, $`A_s`$ and the five lens biases
  held at the sample center.

A joint region of the Fisher forecast holds the stated probability for all
free parameters together. The draws and their screens are in
[FAQ: How are the forecasts and point samples made?](#sampling).

**Table 7.** The points that enter each row, and the CosmoLike setting
that each score uses as its reference.

| Row | Focused points | Broad points | Held points |
|---|---|---|---|
| Test A | gate, against `mcmc` | advisory, against `post` | advisory, against `post` |
| Test B | gate, against `mcmc` | advisory, against `post` | not computed |
| Released flat-sky | no pass rule, against `mcmc` | advisory, against `post` | not computed |

- A gate requires $`\Delta\chi^2 < 0.2`$ at all 25 focused points. When a
  Test A or Test B focused point fails, `report` stops and writes nothing.
- Advisory rows never stop the run. CosmoLike `mcmc` is not required to
  meet the 0.2 rule far from the sample center, so CCL is scored there
  against `post`.
- `select` requires the two [reference checks](#reference) at every
  focused point before it selects a setting.
- `report` requires each of the four required TATT
  [negative controls](#negative-controls) to give
  $`\Delta\chi^2 \ge 0.2`$. It also saves a fifth score, the bin 1
  shear diagnostic, which never counts toward a pass.
- A Test A score includes the numerical differences between the two FKEM
  implementations
  ([FAQ: Do the two codes use the same numerical grid?](#numerical-grid)).
- Every gate uses the synthetic covariance, whose $`w(\theta)`$ errors are
  larger than those of the project covariance
  ([The w(θ) covariance cushion](#cushion)).

### The w(θ) covariance cushion <a name="cushion"></a>

The synthetic covariance gives $`w(\theta)`$ larger errors than the
covariance of the LSST Y1 project. A given $`w(\theta)`$ difference
therefore costs less $`\Delta\chi^2`$ here than it would with the project
covariance. A pass leaves less margin in $`w(\theta)`$ than its value
suggests.

The scoring flags every passing comparison whose marginal $`w(\theta)`$
$`\Delta\chi^2`$ exceeds 0.10 (`synthetic_w_covariance_cushion_flag` in
the report files). Read a flagged row as a warning about $`w(\theta)`$,
not as a clean pass.

The optional [project-covariance cross-check](#project-covariance) scores
a saved pair with the covariance of the LSST Y1 project itself, in total
and per probe. It is advisory and changes no row of the report.

### Twelve focused points on one Xeon <a name="xeon-subset"></a>

This comparison scored CCL against CosmoLike at 12 focused points of
each IA model, on one Intel Xeon machine. It is a partial check, not the
Test B row of Table 6: Test B needs all 25 focused points of the
campaign. The records are in
[`records/lsst_y1_xeon_6527p_dec26/`](records/lsst_y1_xeon_6527p_dec26/).

What the comparison contains:

- CosmoLike runs at its `mcmc` settings, CCL is PR #1296 at `647ad4a4`.
  Both codes compute w(θ), γ<sub>t</sub> and cosmic shear with FKEM.
- CCL projects its spectra with its own full-sky, bin-averaged Legendre
  transform, as in Test B.
- CCL runs at its coarsest candidate, `c0`
  ([FAQ: Which CCL candidates does Test A compare?](#selection)). The run
  stops at the first candidate that passes, so `c1` and `c2` did not run.
  The comparison therefore ranks no candidate.
- The points are the first 12 of the 25 points of a focused sample of
  each IA model.
- Each score is the Δχ² of [The question](#question) on the 959 retained
  entries, with the synthetic covariance of the local checks
  ([`records/local_validation.json`](records/local_validation.json)).
  [The w(θ) covariance cushion](#cushion) applies to it.

**Table 8.** The largest Δχ² of the 12 points, and the time of one
prediction in seconds, for each IA model.

| | NLA | TATT |
|---|---:|---:|
| Largest Δχ² | 0.0188 | 0.0220 |
| CosmoLike time, mean | 0.104 | 0.196 |
| CosmoLike time, median | 0.087 | 0.104 |
| CosmoLike time, range | 0.084 to 0.184 | 0.092 to 0.942 |
| CCL time, mean | 59.3 | 90.2 |
| CCL time, median | 59.2 | 90.3 |
| CCL time, range | 56.4 to 61.2 | 84.2 to 95.1 |

- All 24 scores are below 0.2.
- Each code computed two points first, to warm up. The times are those
  of the next ten points, each with a new cosmology.
- One TATT point took 0.942 s in CosmoLike, so the TATT mean lies well
  above its median.
- A CosmoLike time includes setting the new cosmology and the nuisance
  parameters. No time includes CAMB, the survey setup, file input and
  output, or the scoring.
- The machine is an Intel Xeon 6527P with 24 cores on one socket, under
  Ubuntu 24.04.5 LTS. Both codes ran on eight fixed cores, with eight
  OpenMP threads and one BLAS thread.

The times describe this benchmark, with its wide angular range and CCL's
own transform. They are not the times of a CoCoA chain, whose settings
and data vector differ.

[`provenance.json`](records/lsst_y1_xeon_6527p_dec26/provenance.json)
identifies the inputs. CosmoLike came from a wheel built from a copy of
Cosmolike Core without Git history. The file gives the SHA-256 of the
wheel, and the source files of that copy match Cosmolike Core commit
`fce86ecc`. The script that ran the comparison is not in this
repository; the file gives its SHA-256.

### Local checks <a name="local-checks"></a>

The checks below ran locally on Apple arm64. They used two CosmoLike
installations, recorded in
[`records/local_validation.json`](records/local_validation.json).

**Table 9.** The CosmoLike installation and the CAMB and NumPy versions of
each local check.

| Local check | CosmoLike installation | CAMB | NumPy |
|---|---|---|---|
| Fisher forecasts and point samples | local CMake build | 1.6.7 | 1.26.3 |
| Projection self-check | local CMake build | 1.6.7 | 1.26.3 |
| Single-point pilot | installed `cosmolike-core` 0.1.0 wheel | 1.6.5 | 1.26.4 |

The campaign computes the forecasts and samples again in
`env_cosmolike`. Its `check` stage requires one CosmoLike installation in
every stage.

#### Fisher forecasts and point samples

The record is [`records/local_validation.json`](records/local_validation.json).

**Table 10.** The local Fisher forecasts and point samples of NLA and TATT.

| Quantity | NLA | TATT |
|---|---:|---:|
| Fisher parameters | 29 | 32 |
| Fisher rank | 29 | 32 |
| Focused points inside the joint 68% region | 13 | 13 |
| Focused points between the joint 68% and 95% regions | 12 | 12 |
| Broad points | 25 | 25 |
| Held points | 25 | 25 |
| Unique CAMB-screened points | 75 | 75 |

The forecasts use the `fisher` key, and the samples use the random seed
1296. Every recorded point has $`0.6 \le \sigma_8 \le 1.0`$ from CAMB.
The half-step derivative check was not run for these forecasts.

#### Projection self-check

The record is [`records/lsst_operator_check.json`](records/lsst_operator_check.json).
CosmoLike's own $`C_\ell`$ for $`\ell = 1`$ to 99999 pass through the shared
transform and are compared with CosmoLike's own real-space vector. It uses
the `fisher` key, whose non-Limber tolerance is zero, and the 959 retained
entries. The TATT stress point has $`A_2 = -1.36`$, $`\eta_2 = -2.5`$ and
$`b_\mathrm{TA} = 1`$ ([`tests/full_round_trip.py`](tests/full_round_trip.py)).

**Table 11.** The Δχ² of the projection self-check at the NLA center, the
TATT center and the TATT stress point. Each row is one comparison.

| Comparison | Δχ², NLA center | Δχ², TATT center | Δχ², TATT stress point |
|---|---:|---:|---:|
| Shared transform against CosmoLike's vector | 1.34 × 10⁻⁵ | 1.34 × 10⁻⁵ | 1.34 × 10⁻⁵ |
| 64 against 128 quadrature nodes per angular bin | 4.9 × 10⁻¹⁹ | 4.9 × 10⁻¹⁹ | 5.3 × 10⁻¹⁹ |
| Factor R(ℓ) left out | 0.170 | 0.170 | 0.357 |
| ℓ = 1 of w(θ) left out | 0.225 | 0.225 | 0.225 |
| C<sub>ℓ</sub><sup>BB</sup> left out | 1.34 × 10⁻⁵ | 1.21 × 10⁻⁴ | 1532 |

The shared transform reproduces CosmoLike below the self-check limit of
$`\Delta\chi^2 = 0.005`$. The factor $`R(\ell)`$ is defined in
[FAQ: How do the three rows project the spectra to real space?](#shared-transform).
NLA has no B-modes, so leaving out $`C^{BB}_\ell`$ there gives the
round-trip value.

This record holds Limber cosmic-shear values: the `cosmolike_side.py`
identified by its SHA-256 exported every shear multipole from
`C_ss_tomo_limber`. A self-check with the current adapter includes the
FKEM shear correction ([FAQ: What is the FKEM shear correction?](#shear))
and is a separate calculation.

#### Single-point pilot <a name="pilot"></a>

The record is [`records/local_validation.json`](records/local_validation.json).
The pilot uses focused NLA point 0, released CCL 3.3.3 with the shared
transform, and the installed wheel for CosmoLike. Both codes computed
cosmic shear with the Limber approximation at every multipole. The pilot
stays as the record of that Limber calculation.

**Table 12.** The Δχ² of the single-point pilot at focused NLA point 0.

| Comparison | Δχ² |
|---|---:|
| CosmoLike `mcmc` against CosmoLike `post` | 0.0104325 |
| CCL `c2` against CCL `c3` | 8.43 × 10⁻⁶ |
| CCL `c2` against CosmoLike `mcmc` | 0.00937 |
| CCL `c3` against CosmoLike `mcmc` | 0.00918 |

- The pilot is one of 25 focused points, one IA model of two and two
  candidates of four. It is not a Test A or Test B verdict and selects
  no setting.
- The labels `mcmc` and `post` name CosmoLike's accuracy settings. They do
  not mean that the pilot's installed wheel generated the earlier forecasts
  and point samples; those came from the local CMake build.
- In both CCL runs, CCL warned that it reset `chi_min` to its default of
  $`10^{-6}`$ Mpc.
- [Replay the Limber pilot](#replay) checks that the current code, with
  Limber shear forced, reproduces the pilot's CosmoLike vector.

#### Smoke checks

[`tests/smoke_ccl.py`](tests/smoke_ccl.py) passed with
released CCL 3.3.3 and with PR #1296 at `647ad4a4`. It is an NLA
calculation on $`\ell = 1`$ to 3 that checks the array shapes, a nonzero
direct $`\ell = 1`$ clustering value and the zero NLA B-mode.

#### Still to compute

The campaign computes:

1. The two reference checks on all 25 focused points.
2. The full Test A comparison of the four candidates.
3. Test B on the focused and broad points.
4. The released flat-sky row.
5. The broad and held advisory scores.
6. The four negative controls and the bin 1 shear diagnostic.

The half-step derivative check of the forecasts (the `--verify-stencils`
option of the `forecast` stage) is also open. `scripts/run_end_to_end.sh`
does not request it.

## Three Python environments <a name="environments"></a>

Released CCL and the PR build both import as `pyccl`, so they cannot share
one Python process. The CosmoLike wheel runs in a third environment.
[`scripts/setup.sh`](scripts/setup.sh) builds all three from a local wheel
folder and never downloads.

**Table 13.** The three Python environments: the Python version, the
packages and the stages of each one.

| Environment | Python | Packages | Stages |
|---|---|---|---|
| `env_cosmolike` | 3.11 | `cosmolike-core` with its `camb` extra, NumPy 1.26.4, SciPy, pytest | `forecast`, `bank`, `operator`, `pip`, `select`, `report`, `check` |
| `env_ccl_release` | 3.12 | pyccl 3.3.3, FAST-PT 4.0.0, NumPy 1.26.4, SciPy | Test A, released flat-sky row, negative controls |
| `env_ccl_branch` | 3.12 | CCL PR #1296 at `647ad4a4` built by `compile_ccl.sh`, FAST-PT 4.0.0, NumPy 1.26.4, SciPy | Test B |

The scripts and the stages check each environment before they use it
([FAQ: How do the scripts check the environments?](#environment-checks)).

## Run the benchmark <a name="run"></a>

We assume Bash, Conda, a local Git checkout of CCL PR #1296 at `647ad4a4`,
a local folder of wheels and a checkout of the standalone CosmoLike core
with its pip environment. Run every command from the `CCL-benchmark`
folder, except the two steps of
[Make the synthetic covariance](#make-covariance).

A normal run has six parts, in this order:

1. [Build the environments](#build).
2. [Check the environments](#check-environments).
3. [Make the synthetic covariance](#make-covariance).
4. [Name the covariance and the output folder](#name-inputs).
5. [Run the checks before the campaign](#regression).
6. [Run the campaign](#campaign) and check its outputs.

Part 5 includes one historical check, the Limber replay. It needs the
archived files of the single-point pilot, which a fresh checkout does not
have ([Which inputs a fresh checkout lacks](#regression)).

### Build the environments <a name="build"></a>

**Step :one:**: create the `ccldev` Conda base once. It supplies Python 3.12,
GSL, FFTW, CMake and SWIG for the PR build.

```bash
conda env create --file=ccldev.yml
```

**Step :two:**: activate it. `setup.sh` takes GSL and FFTW from the active
Conda environment and uses its `python3.12`.

```bash
conda activate ccldev
```

**Step :three:**: name the local inputs.

```bash
export BENCH_WHEELHOUSE="/absolute/path/to/wheelhouse"
```

```bash
export BENCH_PR_SOURCE="/absolute/path/to/CCL"
```

```bash
export BENCH_PY311="/absolute/path/to/python3.11"
```

- `BENCH_WHEELHOUSE`: folder of wheels for the packages below and their
  dependencies.
- `BENCH_PR_SOURCE`: Git checkout of CCL PR #1296 at `647ad4a4`.
- `BENCH_PY311`: a Python 3.11 interpreter; needed only when `python3.11`
  is not on the `PATH`.

The wheel folder must hold these packages (from `scripts/setup.sh`):

    env_cosmolike:   numpy==1.26.4, cosmolike-core[camb], scipy, pytest
    env_ccl_release: numpy==1.26.4, pyccl==3.3.3, fast-pt==4.0.0, scipy
    env_ccl_branch:  numpy==1.26.4, fast-pt==4.0.0, scipy, packaging,
                     pyyaml, setuptools, wheel, swig, threadpoolctl>=3.5,<4

**Step :four:**: build the three environments.

```bash
bash scripts/setup.sh
```

`setup.sh` builds the environments in `BENCH_ENV_ROOT` (default `.local`).
It compiles a private copy of the PR checkout.

> [!TIP]
> If `setup.sh` stops before it builds anything, see the appendix
> [FAQ: How do the scripts check the environments?](#environment-checks).

**Step :five:**: paste into the shell the four `export` lines that
`setup.sh` prints last. They set `BENCH_PIP_PY`, `BENCH_RELEASE_PY`,
`BENCH_BRANCH_PY` and `BENCH_BRANCH_SOURCE`.

### Check the environments <a name="check-environments"></a>

**Step :one:**: run the unit tests with the CosmoLike interpreter.

```bash
PYTHONPATH="$PWD" "$BENCH_PIP_PY" -m pytest tests
```

The unit tests check the shared transform, the scoring, the point samples,
the run's file records, the readers of the project covariance and mask, and
the input checks of `setup.sh`. They also check where the CosmoLike shear
export switches from `C_ss_tomo` to `C_ss_tomo_limber`, and that Limber
shear is used only on request
([`tests/test_fkemspectra.py`](tests/test_fkemspectra.py)).

**Step :two:**: run the smoke check with released CCL.

```bash
PYTHONPATH="$PWD" "$BENCH_RELEASE_PY" tests/smoke_ccl.py
```

**Step :three:**: run the smoke check with the PR build.

```bash
PYTHONPATH="$BENCH_BRANCH_SOURCE:$PWD" "$BENCH_BRANCH_PY" tests/smoke_ccl.py
```

Each smoke check prints the CCL provenance and `NLA ell=1..3 smoke passed`.

### Make the synthetic covariance <a name="make-covariance"></a>

The standalone CosmoLike core computes the covariance archive with its
LSST Y1 example. Its guide `python/examples/README.md` (in the core
checkout) creates the pip environment `.venv` and installs `cosmolike-core`
with CAMB.

**Step :one:**: open a shell at the root of the core checkout and activate
its pip environment.

```bash
source .venv/bin/activate
```

**Step :two:**: compute the archive, with the mean at the `fisher` key.

```bash
python python/examples/lsst_y1_3x2pt.py --settings fisher --threads 2 --output /absolute/path/to/lsst-fisher.npz
```

- `--settings fisher` names CosmoLike's `fisher` setting for the mean. The
  projection self-check and the project-covariance cross-check accept only
  an archive made at this key.
- `--threads 2` sets two OpenMP workers.
- `--output` must name a new `.npz` file. The script refuses a file that
  exists.
- The archive holds the 1560 × 1560 covariance, the n(z) tables, the 26
  angular bins and the LSST Y1 M1 scale mask, which keeps 959 entries.

### Name the covariance and the output folder <a name="name-inputs"></a>

Return to the shell of [Build the environments](#build), in the
`CCL-benchmark` folder. The checks and the campaign below read these two
variables.

**Step :one:**: name the covariance archive of
[Make the synthetic covariance](#make-covariance) and the output folder.

```bash
export BENCH_COVARIANCE="/absolute/path/to/lsst-fisher.npz"
```

```bash
export BENCH_RUNS="/absolute/path/to/runs"
```

### Run the checks before the campaign <a name="regression"></a>

Run these three checks after the unit tests and before submitting the
campaign. The campaign scripts do not run them.

1. [Repeat the projection self-check](#self-check): CosmoLike's own spectra
   through the shared transform.
2. [Check the CCL shear correction](#fkem-check): the FKEM shear correction
   of CCL, against itself.
3. [Replay the Limber pilot](#replay): the pilot's CosmoLike vector with
   Limber shear forced.

The shear correction check and the Limber replay are the two regression
checks of `tests/`. Their scripts, `tests/check_fkem_shear.py` and
`tests/replay_limber.py`, write no file.

Which inputs a fresh checkout lacks:

- **Projection self-check:** none. It needs no pilot bank, only
  `BENCH_RUNS` and the campaign covariance `BENCH_COVARIANCE`.
- **Shear correction check:** an NLA bank, `banks/nla.json`, in its own
  output folder, for example a copy of the pilot's bank. The check then
  reads a new FKEM prediction that its Step :one: writes there.
- **Limber replay:** the archived files of the
  [single-point pilot](#pilot): its saved bank, its saved prediction
  `pip/nla/focused/000_mcmc.npz`, and the covariance archive the pilot
  used. The replay compares the SHA-256 of that archive with the one the
  prediction records, so a new covariance with the same size and settings
  is refused. A new prediction does not replace the archived Limber
  result either.

The repository ships none of the pilot files.

#### Repeat the projection self-check <a name="self-check"></a>

The self-check runs at the `fisher` key and writes its vectors and scores
in `BENCH_RUNS`
([FAQ: What does the projection self-check test?](#self-check-details)).

**Step :one:**: compute the NLA and TATT centers with the CosmoLike
interpreter.

```bash
PYTHONPATH="$PWD" "$BENCH_PIP_PY" tests/full_round_trip.py --runs "$BENCH_RUNS"
```

**Step :two:**: compute the TATT stress point.

```bash
PYTHONPATH="$PWD" "$BENCH_PIP_PY" tests/full_round_trip.py --runs "$BENCH_RUNS" --tatt-stress
```

**Step :three:**: score the three points.

```bash
PYTHONPATH="$PWD" "$BENCH_PIP_PY" tests/score_round_trips.py "$BENCH_COVARIANCE" --runs "$BENCH_RUNS"
```

#### Check the CCL shear correction <a name="fkem-check"></a>

[`tests/check_fkem_shear.py`](tests/check_fkem_shear.py) tests the CCL
shear correction on one CosmoLike file of the `pip` stage
([FAQ: What does the shear correction check test?](#fkem-check-details)).

**Step :one:**: write the CosmoLike file of focused NLA point 0 at `mcmc`
into a separate output folder. The folder must already hold the NLA bank
`banks/nla.json`, for example a copy of the pilot's bank.

```bash
PYTHONPATH="$PWD" "$BENCH_PIP_PY" -m cclbench.run pip --runs /absolute/path/to/check/runs --covariance "$BENCH_COVARIANCE" --model NLA --bank focused --index 0
```

**Step :two:**: run the check with released CCL.

```bash
PYTHONPATH="$PWD" "$BENCH_RELEASE_PY" tests/check_fkem_shear.py /absolute/path/to/check/runs/pip/nla/focused/000_mcmc.npz
```

**Step :three:**: run the check with the PR build.

```bash
PYTHONPATH="$BENCH_BRANCH_SOURCE:$PWD" "$BENCH_BRANCH_PY" tests/check_fkem_shear.py /absolute/path/to/check/runs/pip/nla/focused/000_mcmc.npz
```

Each run prints `NLA matched linear shear correction through` and
`TATT matched linear shear correction through`, each followed by
$`\ell_\mathrm{cap} - 1`$.

#### Replay the Limber pilot <a name="replay"></a>

[`tests/replay_limber.py`](tests/replay_limber.py) computes one saved
CosmoLike vector again with Limber cosmic shear forced
(`adopt_limber_ss: 1`). By default it replays the pilot: focused NLA
point 0 at `mcmc`
([FAQ: What does the Limber replay check?](#replay-details)).

**Step :one:**: name the pilot's original covariance archive. It is not
the campaign archive `BENCH_COVARIANCE`, which stays as it is.

```bash
export BENCH_PILOT_COVARIANCE="/absolute/path/to/pilot/lsst-fisher.npz"
```

**Step :two:**: replay the pilot with the CosmoLike interpreter.

```bash
PYTHONPATH="$PWD" "$BENCH_PIP_PY" tests/replay_limber.py --runs /absolute/path/to/pilot/runs --covariance "$BENCH_PILOT_COVARIANCE"
```

- `--runs`: name the pilot's output folder, which holds `banks/nla.json`
  and `pip/nla/focused/000_mcmc.npz`.
- `--covariance`: name the covariance archive the pilot used; its bytes
  must match the `covariance_sha256` the saved prediction records.
- `--model`, `--index` and `--accuracy`: choose another saved vector
  (defaults `NLA`, `0` and `mcmc`).
- `--threads`: set the number of CosmoLike threads (default 4).

### Run the campaign <a name="campaign"></a>

The full campaign runs on one cluster node.
[`scripts/run_uofa.sbatch`](scripts/run_uofa.sbatch) asks for 18 tasks of
5 CPUs for 18 hours and runs `scripts/run_end_to_end.sh`. Edit its
partition, QOS and account lines for another cluster
([FAQ: How can users change the Slurm layout?](#slurm-layout)).

**Step :one:**: submit the campaign from the shell of
[Name the covariance and the output folder](#name-inputs), so the job
receives the `BENCH_` variables.

```bash
sbatch scripts/run_uofa.sbatch
```

**Step :two:**: after an interruption, submit it again with `--resume`.

```bash
sbatch scripts/run_uofa.sbatch --resume
```

> [!TIP]
> If the run stops at an existing or mismatched output file, see the
> appendix [FAQ: How does `--resume` choose the files it reuses?](#resume).

**Step :three:**: check that every output exists and matches its record.

```bash
bash scripts/check_end_to_end.sh
```

On success it prints this line:

    Complete NLA and TATT pip banks and Test A/B/advisory reports

Otherwise it stops with the number of missing or mismatched files. The
files it reads are listed in
[FAQ: What does the completeness check compare?](#completeness).

> [!NOTE]
> `bash scripts/run_end_to_end.sh` runs the same stages in the current
> shell without Slurm, one task after another.

The optional cross-check of a saved pair with the LSST Y1 project
covariance is in
[FAQ: How can users score a saved pair with the project covariance?](#project-covariance).

## Appendices about the five-survey comparison <a name="appendix_surveys"></a>

### :interrobang: FAQ: How are the twelve inputs of a survey made? <a name="survey-inputs"></a>

[`cclbench/project_export.py`](cclbench/project_export.py) runs in the
activated CoCoA environment and reads the installed project:

- the likelihood options of `mcmc/EXAMPLE_MCMC4.yaml`, or of
  `mcmc/EXAMPLE_MCMC3.yaml` for Roman Fourier, with TATT switched on.
  DES × Planck takes the options of its 6x2pt likelihood and keeps only
  the optical rows;
- the parameter values of `EXAMPLE_EVALUATE2.yaml`, the reference value
  of the MCMC example for every other sampled parameter, and the
  project's fixed TATT amplitudes in `tests/cocoa_test_utils.py`.

The twelve inputs share that point, except the primordial amplitude
$`A_s`$. Input $`i = 0, \dots, 11`$ uses

```math
A_{s,i} = A_s \left[1 + 0.001\,(i - 5.5)\right] ,
```

so neighboring inputs differ by 0.1% in $`A_s`$. Each input is a new
cosmology for both codes, and the inputs stay close to one point.

The export stops unless the project runs CAMB without emulators, the C
FAST-PT TATT code with power-law redshift evolution, and the CAMB
nonlinear power. It also requires the
background that CCL's calculator receives: a flat universe,
$`T_\mathrm{CMB} = 2.7255`$ K, $`N_\mathrm{eff} = 3.046`$ and one massive
neutrino.

For each input it saves:

- CoCoA's data vector from the production likelihood;
- the project mask and the inverse of the project covariance on the
  retained entries;
- the redshift distributions and biases from CoCoA's own readers;
- the CAMB tables that CoCoA received. CCL builds its calculator from
  these tables, so both codes use the same power spectra and background.

Each $`\Delta\chi^2`$ of Table 1 uses that inverse covariance, not the
synthetic covariance of the LSST Y1 benchmark.

### :interrobang: FAQ: How does CCL sample the high multipoles? <a name="high-ell"></a>

A real-space prediction needs $`C_\ell`$ at every integer $`\ell`$ up to
$`\ell_\mathrm{max}`$, for CCL's full-sky bin-averaged Legendre transform.
Here $`\ell_\mathrm{max}`$ is 50,000 to 100,000. The benchmark computes
fewer multipoles and interpolates the rest
([`cclbench/multipole_table.py`](cclbench/multipole_table.py)):

1. It computes every $`\ell`$ below the non-Limber cap directly. These
   multipoles carry the FKEM shear correction, so none of them is
   interpolated.
2. It computes $`N`$ nodes, spaced evenly in $`\ln\ell`$ from the cap to
   $`\ell_\mathrm{max} - 1`$ and rounded to integers. Steps 1 and 2 are
   `grid`.
3. `restore` fills every integer between the nodes with a cubic spline
   in $`\ln\ell`$. TATT cross-spectra can change sign, so the spline
   interpolates the signed values.
4. `correlation_vector` in [`cclbench/project_timing.py`](cclbench/project_timing.py)
   applies the same full-sky bin-averaged Legendre transform as the dense
   calculation to produce the real-space vector.

Each grid, $`N`$ = 64, 128 and 256, runs in a new process on the same
twelve inputs. As in `run_series` of
[`cclbench/project_timing.py`](cclbench/project_timing.py), the inputs
run in order and a failure stops the series. A grid passes when every
prediction has
$`\Delta\chi^2 < 0.2`$ against CoCoA and against dense CCL. Dense CCL
computes every integer $`\ell`$, outside the clock, and serves only as a
control. `fastest_grid` takes the passing grid with the smallest mean
time.

**Table 14.** The interpolation scan of the four real-space surveys: the
time of one CCL prediction and the largest $`\Delta\chi^2`$ of the twelve
inputs against CoCoA and against dense CCL.

| Survey | Cap | ℓ<sub>max</sub> | Nodes | CCL (s) | Max Δχ², CoCoA | Max Δχ², dense CCL |
|---|---:|---:|---:|---:|---:|---:|
| LSST Y1 | 225 | 65,000 | 64 | 15.392 | 0.10368 | 0.03384 |
| LSST Y1 | 225 | 65,000 | 128 | 15.514 | 0.07006 | 0.00566 |
| LSST Y1 | 225 | 65,000 | 256 | 15.904 | 0.06146 | 0.00025 |
| Roman Real | 225 | 100,000 | 64 | 27.769 | 0.01956 | 0.00009 |
| Roman Real | 225 | 100,000 | 128 | 27.851 | 0.01944 | 0.00001 |
| Roman Real | 225 | 100,000 | 256 | 28.095 | 0.01948 | 0.00002 |
| DES Y3 | 225 | 50,000 | 64 | 6.376 | 0.03057 | 0.00048 |
| DES Y3 | 225 | 50,000 | 128 | 6.648 | 0.03055 | 0.00045 |
| DES Y3 | 225 | 50,000 | 256 | 7.230 | 0.03053 | 0.00044 |
| DES × Planck (optical) | 150 | 75,000 | 64 | 6.029 | 0.02483 | 0.00395 |
| DES × Planck (optical) | 150 | 75,000 | 128 | 6.426 | 0.02489 | 0.00397 |
| DES × Planck (optical) | 150 | 75,000 | 256 | 7.177 | 0.02446 | 0.00391 |

Every grid passed for every survey, so 64 nodes, the fastest, enters
Table 1. LSST Y1 depends most on the grid. Its largest
$`\Delta\chi^2`$ against CoCoA is 0.06146 with 256 nodes and 0.10368
with 64.

### :interrobang: FAQ: How does Roman Fourier apply the shear correction? <a name="fourier-endpoints"></a>

Roman Fourier needs spectra only at the band centers of the project, so it
needs no interpolation scan. Below the non-Limber cap, CCL adds the FKEM
shear correction. That correction interpolates linearly in $`\ell`$
between integer multipoles, so only the two integer neighbors of a band
center have weight (`fourier_fkem_modes`).

The timed run therefore computes the correction only at those integers
(`project_timing measure --fourier-brackets`). A dense control computes
it at every integer multipole. `verify_fourier`, and again
`same_fourier` in the table generator, accept the timed run only if all
twelve masked vectors are bit for bit equal to those of the control.
They are, so the shortcut changes no prediction. The control time is not
used.

### :interrobang: FAQ: What does the table generator check? <a name="table-checks"></a>

[`scripts/render_performance_table.py`](scripts/render_performance_table.py)
writes a cell of Table 1 only when its records pass these checks:

- **CCL:** a complete TATT measurement with CAMB inputs and CCL PR #1296
  at `647ad4a4`; two warmups and ten timed predictions of twelve distinct
  cosmologies, in order; eight OpenMP threads and one BLAS thread; every
  prediction below $`\Delta\chi^2 = 0.2`$; and a recorded mean equal to
  the mean of its ten times.
- **Real-space grids:** the complete 64, 128 and 256 node scan, with the
  same inputs, settings, controls and machine for each grid, and the same
  dense control vectors (`fastest_grid`, `official_measurements`).
- **Roman Fourier:** a dense control and an endpoint run with identical
  inputs and predictions (`same_fourier`).
- **CoCoA:** the same model, inputs, warmups, threads, machine, CPUs, mask
  and covariance as the CCL record. At each input, CoCoA's vector must
  equal the reference vector that CCL was scored against (`paired_seconds`,
  called by `render_pairs`).

**An omitted survey leaves a gap.**

- The CCL cell of a survey in the CoCoA performance table stays empty
  when the survey has no qualifying CCL result: its files are not
  passed, or no grid of its scan passes (`official_measurements`).
- Table 1 omits the whole row of a survey unless both its CoCoA record
  and its CCL result are present (`render_pairs`).
- Roman Fourier enters only with its endpoint run. Its dense control
  alone leaves it out.
- With no input flags, the script reads all five saved surveys and the
  Roman Fourier TJPCov estimate. With any input flag, it uses only the
  CCL controls, scans, CoCoA pairs and TJPCov estimate you supply.
  The CoCoA release times always come from [`cocoa.csv`](records/cocoa_v6_candidate/cocoa.csv).

**A bad input stops the command.**

- Every path passed must exist. A missing file stops the command.
- Each `--scan` needs exactly three paths.
- `--fourier-brackets` needs the Roman Fourier dense control in `--ccl`.
- A record that fails any other check of this FAQ stops the command. A
  grid that fails the 0.2 rule inside a complete scan is a normal
  result, not a bad input.

### :interrobang: FAQ: How can users reproduce the five survey rows? <a name="five-surveys-run"></a>

Each survey needs one bank of twelve inputs. Both codes read the same
bank: CoCoA through `cclbench/project_cocoa.py`, CCL through
`scripts/compare_survey.py`. Run one survey at a time on a quiet Linux
machine.

The steps use LSST Y1. For another survey, replace `lsst_y1` with
`roman_real`, `roman_fourier`, `des_y3` or `desy1xplanck_optical`, and
give the `lsst-` outputs new names. Every output must be a new path,
because no stage overwrites a file or a folder. You need an installed
CoCoA with the project compiled, and the PR environment of
[Build the environments](#build).

**In the CoCoA terminal**

**Step :one:**: open a terminal in CoCoA's `Cocoa/` folder and activate
its Conda base. Replace `cocoa` if the installed base has another name.

```bash
conda activate cocoa
```

**Step :two:**: load CoCoA's runtime environment. It sets `ROOTDIR`.

```bash
source start_cocoa.sh
```

**Step :three:**: move to the `CCL-benchmark` folder, here a sibling of
the `cocoa` checkout.

```bash
cd ../../CCL-benchmark
```

**Step :four:**: list the physical core of each CPU.

```bash
lscpu -e=CPU,CORE
```

The commands pin each process to CPUs 0 to 7. If two of them show the
same core, replace `0-7` with eight CPUs on different cores, in both
terminals.

**Step :five:** Create the parent directory for the survey outputs.

```bash
mkdir -p runs
```

**Step :six:** Export the bank. `export` in
[`cclbench/project_export.py`](cclbench/project_export.py) writes
`runs/lsst-bank/`: the twelve inputs `lsst_y1-TATT-CAMB-00.npz` to
`-11.npz` and `manifest.json`. It times nothing.

```bash
python -m cclbench.project_export --cocoa "$ROOTDIR" --project lsst_y1 --output runs/lsst-bank
```

**Step :seven:** Time CoCoA on the bank. `measure_series` in
[`cclbench/project_cocoa.py`](cclbench/project_cocoa.py) clocks only the
production `get_datavector` call inside each `model.loglikes`. CAMB runs
again at every input, outside the clock. The step writes
`runs/lsst-native.json`, with the hash of each CoCoA vector.

```bash
OMP_NUM_THREADS=8 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 taskset -c 0-7 python -m cclbench.project_cocoa --cocoa "$ROOTDIR" --output runs/lsst-native.json runs/lsst-bank/*-TATT-CAMB-??.npz
```

**In the CCL terminal**

**Step :one:**: open a terminal in `CCL-benchmark` and paste the four
`export` lines of [Build the environments](#build), Step 5.

**Step :two:**: run CCL on the same bank.

```bash
PYTHONPATH="$BENCH_BRANCH_SOURCE:$PWD" "$BENCH_BRANCH_PY" scripts/compare_survey.py runs/lsst-bank runs/lsst-result --cpus 0-7 --cocoa-record runs/lsst-native.json
```

`main` in `compare_survey.py` sets the thread variables and starts each
stage in a new process on the CPUs of `--cpus`:

1. `project_timing select` tries the candidates in their fixed order,
   untimed, until one passes. It writes `runs/lsst-result/select.json`
   and the dense vectors of each candidate it tries, in
   `runs/lsst-result/vectors/`.
2. For a real-space survey, `project_interpolation measure` times the
   64, 128 and 256 node grids. It writes `measure-64.json`,
   `measure-128.json` and `measure-256.json` in the folder of the
   selected setting, for example `runs/lsst-result/vectors/c0/`.
3. For Roman Fourier, `project_timing measure` times the dense control
   (`measure.json`) and then the endpoint run (`measure-brackets.json`).
4. `render_performance_table.py` prints the CoCoA performance table.
   With `--cocoa-record`, the driver also prints the matched row in
   Table 1 if the survey passes the checks.

### :interrobang: FAQ: How do the outputs build Table 1? <a name="five-surveys-table"></a>

After all five surveys, one call of
[`scripts/render_performance_table.py`](scripts/render_performance_table.py)
builds both tables from their outputs. The CoCoA performance table comes
first and Table 1 second. The example paths are those of
[FAQ: How can users reproduce the five survey rows?](#five-surveys-run),
with `lsst-` replaced by `roman-real-`, `roman-fourier-`, `des-y3-` and
`des-planck-` for the other surveys.

```bash
python3 scripts/render_performance_table.py --ccl runs/roman-fourier-result/measure.json --fourier-brackets runs/roman-fourier-result/measure-brackets.json --scan runs/lsst-result/vectors/c0/measure-64.json runs/lsst-result/vectors/c0/measure-128.json runs/lsst-result/vectors/c0/measure-256.json --scan runs/roman-real-result/vectors/c0/measure-64.json runs/roman-real-result/vectors/c0/measure-128.json runs/roman-real-result/vectors/c0/measure-256.json --scan runs/des-y3-result/vectors/c0/measure-64.json runs/des-y3-result/vectors/c0/measure-128.json runs/des-y3-result/vectors/c0/measure-256.json --scan runs/des-planck-result/vectors/c0/measure-64.json runs/des-planck-result/vectors/c0/measure-128.json runs/des-planck-result/vectors/c0/measure-256.json --cocoa runs/lsst-native.json runs/roman-real-native.json runs/des-y3-native.json runs/des-planck-native.json runs/roman-fourier-native.json --tjpcov records/cocoa_v6_candidate/tjpcov-roman_fourier.json
```

- Each `--scan` takes the three grid files of one real-space survey.
  Replace `c0` if a `select.json` names another setting.
- `--ccl` takes the Roman Fourier dense control and `--fourier-brackets`
  its endpoint run.
- `--cocoa` takes the five CoCoA records, and `--tjpcov` the TJPCov
  record of the covariance column.
- `--export PREFIX` also writes `PREFIX.md`, `PREFIX.csv`, `PREFIX.png`
  and `PREFIX.pdf`. Only the Markdown file holds both tables. The CSV,
  PNG and PDF files hold only the CoCoA performance table, so take
  Table 1 and its ratios from the printed output or the Markdown file.
- Leaving out the files of a survey leaves its cells empty or its row
  out of Table 1. A wrong path stops the command
  ([FAQ: What does the table generator check?](#table-checks)).

## Appendices about the sample <a name="appendix_sample"></a>

### :interrobang: FAQ: What is the sample center? <a name="fiducial"></a>

The Fisher forecasts are computed at the sample center
([FAQ: How are the forecasts and point samples made?](#sampling)).

**Table 15.** The sample center, from `survey.py` and
[`cclbench/points.py`](cclbench/points.py).

| Parameter | Value |
|---|---|
| Ω<sub>m</sub> | 0.30 |
| Ω<sub>b</sub> | 0.048 |
| H₀ | 68 km/s/Mpc |
| n<sub>s</sub> | 0.965 |
| 10⁹ A<sub>s</sub> | 2.1 |
| m<sub>ν</sub> | 0 |
| w₀ | −1 |
| w<sub>a</sub> | 0 |
| τ (CAMB) | 0.0697186 |
| b₁, lens bin 1 | 1.72716 |
| b₁, lens bin 2 | 1.65168 |
| b₁, lens bin 3 | 1.61423 |
| b₁, lens bin 4 | 1.92886 |
| b₁, lens bin 5 | 2.11633 |
| A₁ (NLA and TATT) | 0.606102 |
| η₁ (NLA and TATT) | −1.51541 |
| A₂ (TATT) | 0.05 |
| η₂ (TATT) | −1.51541 |
| b<sub>TA</sub> (TATT) | 0.05 |
| Photo-z shifts Δz and shear calibration m | 0 |

### :interrobang: FAQ: Which parameters do the forecasts vary? <a name="free-parameters"></a>

The NLA model has 29 free parameters: seven cosmological parameters
($`10^9 A_s`$, $`n_s`$, $`H_0`$, $`\Omega_b`$, $`\Omega_m`$, $`w_0`$ and
$`w_0 + w_a`$), five lens biases, $`A_1`$ and $`\eta_1`$, and 15
calibration parameters (five lens shifts, five source shifts and five
$`m`$). The TATT model adds $`A_2`$, $`\eta_2`$ and $`b_\mathrm{TA}`$, for
32 parameters.

The TATT center has nonzero $`A_2`$ because at $`A_2 = 0`$ the derivative
with respect to $`\eta_2`$ is zero, and the Fisher matrix is singular. The
prior boxes and Gaussian prior widths are in `points.py`.

### :interrobang: FAQ: How do the nuisance parameters enter? <a name="nuisance"></a>

The nuisance parameters are the alignment parameters of
[The LSST Y1 sample](#sample), the five lens biases and the 15 calibration
parameters of
[FAQ: Which parameters do the forecasts vary?](#free-parameters). The lens
biases and the calibration parameters enter as follows:

- **Photo-z shifts $`\Delta z`$.** CosmoLike applies the shift of each lens
  and source bin. The CosmoLike file stores the shifted n(z) tables that
  CosmoLike returns, and CCL reads them, so CCL applies no shift of its
  own.
- **Shifted source means.** Each CosmoLike file of the `pip` stage stores
  the shifted mean redshift of each source bin as `source_zmean`. The
  pivot of the FKEM shear correction uses it
  ([FAQ: What is the FKEM shear correction?](#shear)).
- **Shear calibration $`m`$.** The spectra carry the shear calibration
  factors $`(1+m_i)(1+m_j)`$ for shear and $`(1+m_j)`$ for $`\gamma_t`$
  before the projection. Here $`i`$ and $`j`$ are the two source bins of a
  shear pair, and $`j`$ is the source bin of a $`\gamma_t`$ pair.
- **Lens bias $`b_1`$.** CCL gives each lens bin one linear bias, constant
  in redshift.

## Appendices about the methods <a name="appendix_methods"></a>

### :interrobang: FAQ: How do the three rows project the spectra to real space? <a name="shared-transform"></a>

Test A uses the shared transform. It evaluates every integer multipole
from $`\ell = 1`$ to $`\ell_\mathrm{max} - 1`$, with $`\ell_\mathrm{max}`$
CosmoLike's value at the point's settings:

```math
\begin{aligned}
\xi_+(\theta_b) &= \sum_\ell K_+(b,\ell)\, R(\ell)^2 \left[C^{EE}_\ell + C^{BB}_\ell\right], \\
\xi_-(\theta_b) &= \sum_\ell K_-(b,\ell)\, R(\ell)^2 \left[C^{EE}_\ell - C^{BB}_\ell\right], \\
\gamma_t(\theta_b) &= \sum_\ell K_{gE}(b,\ell)\, R(\ell)\, C^{gE}_\ell, \\
w(\theta_b) &= \sum_\ell K_{gg}(b,\ell)\, C^{gg}_\ell,
\qquad R(\ell) = \sqrt{\frac{(\ell-1)(\ell+2)}{\ell(\ell+1)}} .
\end{aligned}
```

- $`K(b,\ell)`$: CosmoLike's bin-averaged kernel for angular bin $`b`$,
  with 64 Gauss-Legendre nodes per bin.
- $`R(\ell)`$: applied once per shear field, so twice for $`\xi_\pm`$, once
  for $`\gamma_t`$ and never for $`w`$. Both codes already include the
  Limber spin-2 factor in their $`C_\ell`$; $`R(\ell)`$ converts them to
  CosmoLike's real-space convention.
- The shear rows start at $`\ell = 2`$. The $`w`$ row keeps $`\ell = 1`$.
- The spectra carry the shear calibration factors of
  [FAQ: How do the nuisance parameters enter?](#nuisance) before the
  projection.

Test B and the released flat-sky row use CCL's own transforms:

- Test B calls `pyccl.correlation` with `method="legendre"` and the upper
  bin edges as `theta_max`.
- The flat-sky row calls `pyccl.correlation` with `method="fftlog"` at
  $`\theta_c = \arccos\left[(\cos\theta_\mathrm{low} + \cos\theta_\mathrm{high})/2\right]`$,
  the area-weighted center of each bin.
- Both own transforms build $`\xi_+`$ from $`C^{EE}_\ell + C^{BB}_\ell`$ and
  $`\xi_-`$ from $`C^{EE}_\ell - C^{BB}_\ell`$.

### :interrobang: FAQ: What is the FKEM shear correction? <a name="shear"></a>

The Limber approximation projects a three-dimensional power spectrum onto
the sky with one wavenumber, $`k = (\ell + 1/2)/\chi`$, at each comoving
distance $`\chi`$. Its error grows toward low $`\ell`$. Below the cap
$`\ell_\mathrm{cap}`$, CosmoLike's `lmax_nonlimber`, both codes correct the
E-mode shear spectrum with FKEM, the non-Limber method of
[Fang, Krause, Eifler and MacCrann](https://arxiv.org/abs/1911.11947):

```math
C^{EE}_\ell = C^{EE,\mathrm{Limber}}_\ell + \Delta C_\ell ,
\qquad
\Delta C_\ell = C^{\mathrm{FKEM}}_\ell\left[P_\mathrm{sep}\right]
              - C^{\mathrm{Limber}}_\ell\left[P_\mathrm{sep}\right]
\qquad (2 \le \ell \le \ell_\mathrm{cap} - 1) .
```

- $`C^{EE,\mathrm{Limber}}_\ell`$: the full Limber E-mode spectrum, with
  the nonlinear matter power and every alignment term.
- $`\Delta C_\ell`$: the FKEM correction, zero at other multipoles. Both
  of its terms project the lensing weight plus the $`A_1`$ alignment term
  of the two source bins: the linear part of $`C^{EE}_\ell`$.
- $`P_\mathrm{sep}(k, a) = \left[D(a)/D(a_\mathrm{piv})\right]^2 P_\mathrm{lin}(k, a_\mathrm{piv})`$:
  a separable total-matter spectrum. $`P_\mathrm{lin}`$ is the linear
  total-matter spectrum of the CAMB tables, $`D`$ the linear growth factor
  and $`a`$ the scale factor.
- $`a_\mathrm{piv} = 1/(1 + \bar z/2)`$: the pivot, the scale factor at
  which a pair reads $`P_\mathrm{lin}`$. Here $`\bar z`$ is the mean
  redshift, after its photo-z shift, of the nearer source bin of the pair
  (the bin with the smaller mean).

FKEM projects exactly only a spectrum that factorizes into one function of
$`k`$ times one function of redshift, and $`P_\mathrm{sep}`$ is such a
spectrum. Both codes keep $`C^{BB}_\ell`$ and the TATT terms in $`A_2`$ and
$`b_\mathrm{TA}`$ at their Limber values.

### :interrobang: FAQ: How does CosmoLike apply the shear correction? <a name="shear-cosmolike"></a>

[`cclbench/cosmolike_side.py`](cclbench/cosmolike_side.py) reads
CosmoLike through its pip package. The named settings `mcmc`, `post` and
`fisher` of the package select FKEM shear, `adopt_limber_ss: 0`. The
adapter stops when the compiled module reports another value.

Each CosmoLike file of the `pip` stage records the shear setting under
`meta` → `likelihood`: `adopt_limber_ss`, `nonlimber_tolerance_ss` and
`shear_mode` (`resolved` for the named setting, `historical_limber` when
Limber shear is forced). It also stores the shifted mean redshift of each
source bin as `source_zmean`.

The real-space vector $`\xi_\pm`$ adds $`\Delta C_\ell`$ in blocks of 16
multipoles:

- With `nonlimber_tolerance_ss` above zero, CosmoLike stops correcting a
  pair after the first block whose correction at its last multipole is,
  in magnitude, below the tolerance times the pair's Limber
  $`C^{EE}_\ell`$. The stop multipole can differ from pair to pair. The
  `mcmc` key has a tolerance above zero.
- At the `post` and `fisher` keys the tolerance is zero, and every pair is
  corrected up to $`\ell_\mathrm{cap} - 1`$.

### :interrobang: FAQ: Where does the harmonic export switch to Limber? <a name="harmonic-boundary"></a>

The harmonic export reads the shear spectra with the setting of the vector:

- With FKEM shear, it reads `C_ss_tomo` for
  $`2 \le \ell \le \ell_\mathrm{cap} - 2`$ and `C_ss_tomo_limber` from
  $`\ell_\mathrm{cap} - 1`$ on. `C_ss_tomo` never stops a pair early, and
  it adds $`\Delta C_\ell`$ only below $`\ell_\mathrm{cap} - 1`$.
- With Limber shear, it reads `C_ss_tomo_limber` at every $`\ell \ge 2`$.
- Only the projection self-check exports harmonic spectra and the angular
  operators. The `pip` stage stores the data vector without them, together
  with the calculator tables, the source and lens samples, the bin
  ordering, the mask and the metadata.

At $`\ell_\mathrm{cap} - 1`$ the export is Limber, while the vector at zero
tolerance adds $`\Delta C_\ell`$. At `mcmc` the vector can also leave a
pair at Limber from its stop multipole on. The export passed through the
shared transform is therefore a Fourier-space diagnostic at `mcmc`, not an
exact round trip of the `mcmc` vector. The full round trip
([Repeat the projection self-check](#self-check)) runs at the
zero-tolerance `fisher` key.

### :interrobang: FAQ: How does CCL apply the matched correction? <a name="shear-ccl"></a>

[`cclbench/ccl_side.py`](cclbench/ccl_side.py) adds $`\Delta C_\ell`$ to
CCL's Limber $`C^{EE}_\ell`$ when the CosmoLike file records
`adopt_limber_ss: 0`. A file without that key counts as Limber shear and
receives no correction. For a file with FKEM shear, the code:

1. builds $`P_\mathrm{sep}`$ at the pivot of each source bin from the
   linear spectrum of the CAMB tables;
2. gives each pair the $`P_\mathrm{sep}`$ of its nearer bin;
3. projects the two source tracers of the pair (lensing weight and
   $`A_1`$ term) with $`P_\mathrm{sep}`$, once with FKEM and once with
   Limber, and takes the difference;
4. computes the difference on every integer from 2 to the largest
   requested multipole below $`\ell_\mathrm{cap}`$ (at least 3), then
   interpolates it linearly to the requested multipoles;
5. stops with an error when CCL does not use FKEM at all of those integers.

The correction enters every CCL vector: Test A, Test B, the released
flat-sky row and the negative controls. It does not change
$`C^{BB}_\ell`$, the TATT terms in $`A_2`$ and $`b_\mathrm{TA}`$, the FKEM
switch $`\ell_\mathrm{cap} - 2`$ and lens pivots of $`w`$ and $`\gamma_t`$,
or the settings of the candidates `c0` to `c3`.

### :interrobang: FAQ: Do the two codes use the same numerical grid? <a name="numerical-grid"></a>

The two codes compute the same scientific model: the same kernel, pivot,
separable spectrum and multipole range of $`\Delta C_\ell`$. They do not
compute it on the same numerical nodes:

- CCL samples the radial kernels on its own logarithmic grid of
  `fkem_Nchi` comoving distances, from `fkem_chi_min` to the far end of the
  two kernels. CosmoLike uses its own FFTLog grid.
- CCL corrects every pair at every multipole below $`\ell_\mathrm{cap}`$:
  its switch is fixed. CosmoLike at `mcmc` can stop a pair early.
- Every candidate sets `fkem_chi_min: None`. CCL then warns and uses its
  own fallback of $`10^{-6}`$ Mpc.

A Test A score includes the numerical differences between the two FKEM
implementations.

## Appendices with reference tables <a name="appendix_reference"></a>

### :interrobang: FAQ: Which stages does the campaign run? <a name="stages"></a>

`scripts/run_end_to_end.sh` runs the stages of
[`cclbench/run.py`](cclbench/run.py) in this order, after it checks that
the two CCL interpreters import the expected builds. Every output file is
written whole or not at all, with a record of its inputs, settings and
package identity.

**Table 16.** The stages of the campaign, in the order of the driver: the
environment of each stage and the files it writes.

| Order | Stage | Environment | Result |
|---:|---|---|---|
| 1 | `forecast` | `env_cosmolike` | NLA and TATT Fisher matrices at the `fisher` key |
| 2 | `bank` | `env_cosmolike` | 75 screened points per IA model |
| 3 | `operator` | `env_cosmolike` | CosmoLike's bin-averaged operator at `mcmc` and `post` |
| 4 | `pip` | `env_cosmolike` | CosmoLike vectors: focused at `mcmc` and `post`, broad and held at `post` |
| 5 | `ccl` | `env_ccl_release` | candidates `c0` to `c3` on the focused points, shared transform |
| 6 | `select` | `env_cosmolike` | the reference checks and the selected setting |
| 7 | `ccl` | `env_ccl_release` | the selected setting on the broad and held points |
| 8 | `ccl` | `env_ccl_branch` | Test B vectors on the focused and broad points |
| 9 | `ccl` | `env_ccl_release` | flat-sky vectors on the focused and broad points |
| 10 | `ccl` | `env_ccl_release` | the four TATT negative controls and the bin 1 shear diagnostic |
| 11 | `report` | `env_cosmolike` | the Test A, Test B and flat-sky rows |
| 12 | `check` | `env_cosmolike` | the completeness check |

The `report` stage scores the selected setting on the points of Table 7
([How to read the scores](#reading)).

### :interrobang: FAQ: How are the forecasts and point samples made? <a name="sampling"></a>

`forecast` builds each Fisher matrix from five-point derivatives of the
CosmoLike vector and adds the Gaussian priors. It stops when the matrix is
not positive definite. The option `--verify-stencils` repeats each
derivative at half the step and requires a relative difference below 3%.

`bank` draws three samples of 25 points with seed 1296: the focused, broad
and held samples of [How to read the scores](#reading). Every draw must
pass the screens of Table 17.

**Table 17.** The screens that every draw of the `bank` stage must pass.

| Screen | Condition |
|---|---|
| Prior boxes | every parameter with a flat prior inside its box |
| Baryon density | Ω<sub>b</sub>h² < 0.035 |
| σ₈ | 0.6 ≤ σ₈ ≤ 1.0, from CAMB |
| Amplitude cut | (10⁹ A<sub>s</sub> / 2.1) × max<sub>i</sub> (b<sub>1,i</sub> / b<sub>1,i</sub> at the center)² ≤ 8, with i the lens bin |

A rejected draw, or one that CAMB refuses, is replaced by the next draw of
the same seeded sequence.

### :interrobang: FAQ: What do the reference checks require? <a name="reference"></a>

`select` first checks two references at each of the 25 focused points:

1. CosmoLike `mcmc` against CosmoLike `post`.
2. CCL `c2` against CCL `c3`.

Each comparison must give $`\Delta\chi^2 < 0.2`$ at every focused point, or
`select` stops and selects nothing. The first check confirms that the
`mcmc` settings are accurate where the gate applies; it never changes them.
The second confirms that the two finest CCL settings agree.

### :interrobang: FAQ: Which CCL candidates does Test A compare? <a name="selection"></a>

`select` then scores four candidates, in this fixed order of cost, against
CosmoLike `mcmc` on the 25 focused points
([`cclbench/settings.py`](cclbench/settings.py)). Table 5 says what each
setting controls.

**Table 18.** The values of the eight varied CCL settings in each
candidate, from the coarsest `c0` to the finest `c3`.

| Setting | `fkem_Nchi` | `kernel_samples` | `integration_epsrel` | `limber_epsrel` | `limber_rule` | `pt_nk_per_decade` | `pt_z_samples` | `correlation_samples` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `c0` | 1000 | 256 | 1e-4 | 1e-4 | 4 | 160 | 301 | 15000 |
| `c1` | 2000 | 512 | 5e-5 | 5e-5 | 4 | 160 | 451 | 20000 |
| `c2` | 4000 | 1024 | 1e-5 | 1e-5 | 6 | 160 | 601 | 30000 |
| `c3` | 8000 | 2048 | 1e-6 | 1e-6 | 6 | 320 | 1201 | 60000 |

The first candidate with $`\Delta\chi^2 < 0.2`$ at all 25 focused points is
selected, separately for NLA and TATT. If none passes, `select` stops with
an error. Timing never selects a candidate. The selection is written to
`runs/selection/nla.json` and `runs/selection/tatt.json`.

**Table 19.** The CCL settings that all candidates share.

| Setting | Value |
|---|---|
| `fkem_chi_min` | `None` |
| `linear_reference` | `lens_pivot` (linear spectrum anchored at each lens bin's mean redshift) |
| `limber_method` | `qag_quad` |
| `dchi_integration` | 5 |
| `dlogk_integration` | 0.025 |
| `ell_max` | CosmoLike's `lmax` (100000 at `mcmc`, 200000 at `post`) |
| `l_limber` | CosmoLike's `lmax_nonlimber` minus 2 (FKEM up to and including it for w and γ<sub>t</sub>) |

Up to the switch multipole `l_limber`, FKEM projects the linear part of
$`C_\ell`$ without the Limber approximation, whose error grows toward low
$`\ell`$. Cosmic shear uses the same `fkem_Nchi`, `fkem_chi_min` and
`limber_method` with its own pivot and switch
([FAQ: What is the FKEM shear correction?](#shear)).

### :interrobang: FAQ: What do the negative controls change? <a name="negative-controls"></a>

For TATT, `report` also scores five changed predictions at the selected
setting, with released CCL and the shared transform: four required
negative controls and one diagnostic.

**Table 20.** The four required negative controls and the bin 1 shear
diagnostic: the change each one makes and the point where it is scored.
m is the shear calibration of a source bin (`LSST_M1` to `LSST_M5`).

| Control | Role | Change | Point |
|---|---|---|---|
| `lens_bias_1pct` | required | b₁ of lens bin 1 times 1.01 | focused point 0 |
| `limber_only_clustering` | required | w(θ) from Limber C<sub>ℓ</sub> only | focused point 0 |
| `shear_or_ia_1pct` | required | m of every source bin plus 0.01 | focused point 0 |
| `tatt_a2_bta_or_bb` | required | A₂ = b<sub>TA</sub> = 0 | the broad point with the largest ∣A₂∣ |
| `shear_bin1_1pct` | diagnostic | m of source bin 1 plus 0.01 | focused point 0 |

Each required control must give $`\Delta\chi^2 \ge 0.2`$ against
CosmoLike and against the unchanged CCL vector at the same point;
otherwise `report` stops. The controls show that the 0.2 gate detects
changes of this size.

The shear control adds the same 0.01 to the calibration of all five
source bins. This is one additive offset on each shear leg, so it changes
every cosmic-shear and galaxy–galaxy lensing spectrum.

The diagnostic is the earlier form of the shear control: it shifts only
source bin 1, so it changes only the spectra with a bin 1 shear leg.

- `report` saves its two scores, against CosmoLike and against the
  unchanged CCL vector, under `diagnostics.shear_bin1_1pct` of the report.
- The two scores never count toward a pass, and a small score does not
  stop `report`.
- `check` requires that the two scores exist at focused point 0 and are
  finite and non-negative.

### :interrobang: FAQ: What does the completeness check compare? <a name="completeness"></a>

`check` reads every saved file again and compares its record with the
current inputs, settings, code and packages. It then validates the
selections and the reports.

## Appendices about reproduction and troubleshooting <a name="appendix_reproduction"></a>

### :interrobang: FAQ: How do the scripts check the environments? <a name="environment-checks"></a>

`setup.sh` stops before any change when an input is missing, when the PR
checkout is at another commit, or when `BENCH_ENV_ROOT` (default `.local`)
already holds one of the three environments.

The scripts and stages check the environments:

- `scripts/run_end_to_end.sh` stops when two of the three interpreters are
  the same.
- The released CCL stages stop unless pyccl is 3.3.3, installed as a
  package, without the PR's `theta_max` argument.
- The Test B stage stops unless pyccl is a Git source tree at `647ad4a4`
  with the `theta_max` argument.
- One report row never combines vectors from two CCL installations.
- FAST-PT 4.0.0 calls `np.trapz`, which the pinned NumPy 1.26.4 provides.
  The TATT calculation stops when NumPy lacks it.

### :interrobang: FAQ: How can users change the Slurm layout? <a name="slurm-layout"></a>

Edit the partition, QOS and account lines of
[`scripts/run_uofa.sbatch`](scripts/run_uofa.sbatch) for another cluster.
The job file sets `BENCH_RANKS` to its Slurm task count and
`BENCH_THREADS` to its Slurm CPUs per task.

The driver sets `OMP_NUM_THREADS` to `BENCH_THREADS` and keeps the BLAS
libraries at one thread. The variables of Table 21 change the parallel
layout.

**Table 21.** The variables of the parallel layout and their defaults.

| Variable | What it sets | Default |
|---|---|---|
| `BENCH_RANKS` | worker processes | the Slurm task count, else 18 |
| `BENCH_THREADS` | OpenMP threads per process | the Slurm CPUs per task, else 5 |
| `BENCH_POST_RANKS` | processes for every matrix phase except `pip_focused` and `ccl_a_focused` | the smaller of `BENCH_RANKS` and 9 |

The driver stops when a rank or thread count is not a positive integer, or
when `BENCH_POST_RANKS` exceeds `BENCH_RANKS`. Inside a Slurm job, it also
stops when the ranks or the threads exceed the allocation.

### :interrobang: FAQ: How does `--resume` choose the files it reuses? <a name="resume"></a>

`--resume` reuses a saved file only when its recorded inputs, settings and
package identity match the current ones; otherwise the run stops. Without
`--resume`, an existing output file stops the run.

Every output file carries this record
([FAQ: Which stages does the campaign run?](#stages)). The completeness
check reads the same records
([FAQ: What does the completeness check compare?](#completeness)).

### :interrobang: FAQ: What does the Limber replay check? <a name="replay-details"></a>

[`tests/replay_limber.py`](tests/replay_limber.py) recomputes one saved
CosmoLike vector with Limber shear forced
([Replay the Limber pilot](#replay)). It compares the recomputed vector
with the saved one byte for byte.

The replay stops with an error when:

1. the saved file records another point, bank or covariance;
2. the saved file records an `adopt_limber_ss` value other than 1 (the
   historical pilot has no such field, and a missing field counts as
   Limber shear);
3. the saved mask differs from the covariance mask;
4. the recomputed nuisance parameters differ from the saved ones;
5. the two vectors differ in any byte.

Before the last check it prints one JSON line with `archive_sha256`,
`bitwise_equal` and the $`\Delta\chi^2`$ scores of the two vectors.

### :interrobang: FAQ: What does the shear correction check test? <a name="fkem-check-details"></a>

[`tests/check_fkem_shear.py`](tests/check_fkem_shear.py) reads one NLA
file of the `pip` stage (a CosmoLike file) with FKEM shear
(`adopt_limber_ss: 0`). Its
`lmax_nonlimber` gives the cap $`\ell_\mathrm{cap}`$ of
[FAQ: What is the FKEM shear correction?](#shear). The check evaluates CCL
candidate `c2` at $`\ell`$ = 1, 2, 3, 20, 52, $`\ell_\mathrm{cap}-2`$,
$`\ell_\mathrm{cap}-1`$, $`\ell_\mathrm{cap}`$ and $`\ell_\mathrm{cap}+1`$.
It runs NLA, then TATT at the stress point $`A_2 = -1.36`$,
$`\eta_2 = -2.5`$, $`b_\mathrm{TA} = 1`$, each with and without the shear
correction, and checks:

1. $`C^{gg}_\ell`$, $`C^{gE}_\ell`$ and $`C^{BB}_\ell`$ are identical with
   and without the correction.
2. The $`C^{EE}_\ell`$ correction is zero at $`\ell < 2`$ and
   $`\ell \ge \ell_\mathrm{cap}`$, and nonzero at $`\ell = 2`$ and
   $`\ell = \ell_\mathrm{cap} - 1`$.
3. TATT has a nonzero $`C^{BB}_\ell`$, and its $`C^{EE}_\ell`$ correction
   equals the NLA correction to a relative tolerance of $`10^{-12}`$ and
   an absolute tolerance of $`10^{-19}`$.

The correction depends only on the lensing weight and $`A_1`$, so the TATT
terms leave it unchanged. The check compares CCL with itself; Test A
compares CCL with CosmoLike. The commands are in
[Check the CCL shear correction](#fkem-check).

### :interrobang: FAQ: What does the projection self-check test? <a name="self-check-details"></a>

The self-check passes CosmoLike's own $`C_\ell`$ through the shared
transform and compares the result with CosmoLike's own real-space vector.
Its recorded scores are in the [local checks](#local-checks).

The self-check runs at the `fisher` key because its non-Limber tolerances
are zero: no pair of the real-space vector stops its FKEM correction
early, in $`w`$, $`\gamma_t`$ or cosmic shear
([FAQ: How does CosmoLike apply the shear correction?](#shear-cosmolike)).

The scoring writes `round_trip_scores.json` in `BENCH_RUNS`. It stops when a
round trip exceeds $`\Delta\chi^2 = 0.005`$, or when the stress point gives
$`\Delta\chi^2 < 0.2`$ with $`R(\ell)`$, $`\ell = 1`$ or $`C^{BB}_\ell`$ left
out. It accepts only a covariance built at the `fisher` key with 959
retained entries.

### :interrobang: FAQ: How can users score a saved pair with the project covariance? <a name="project-covariance"></a>

This optional check scores one saved pair again with the covariance of the
Cocoa `lsst_y1` project in place of the synthetic one. A pair is a saved
CosmoLike vector and the CCL vector built from it. The check is advisory:

- It prints the scores and gives no pass or fail.
- It selects no setting, and the campaign does not run it.
- It writes no file and does not change the synthetic archive. The
  synthetic covariance stays the covariance of every gate.

It reads two files from the `data` folder of the Cocoa `lsst_y1` project:

- `lsst_y1_cov`: the project covariance as ten-column CosmoCov text. As in
  CosmoLike, the covariance of an entry pair is the sum of columns 8 and 9
  (counted from 0).
- `lsst_y1_M1_GGLOLAP0.05.mask`: the full LSST Y1 M1 mask, 1560 rows of an
  index and 0 or 1.

**Step :one:**: score a matching saved pair with the CosmoLike interpreter.

```bash
PYTHONPATH="$PWD" "$BENCH_PIP_PY" -m cclbench.project_covariance "$BENCH_COVARIANCE" PIP_POINT.npz CCL_POINT.npz --covariance /absolute/path/to/lsst_y1/data/lsst_y1_cov --mask /absolute/path/to/lsst_y1/data/lsst_y1_M1_GGLOLAP0.05.mask
```

The names `PIP_POINT.npz` and `CCL_POINT.npz` are placeholders for one
matching saved pair in `BENCH_RUNS`:

- `PIP_POINT.npz`: a CosmoLike vector of the `pip` stage, for example
  `pip/nla/focused/000_mcmc.npz` (focused NLA point 0 at `mcmc`).
- `CCL_POINT.npz`: the CCL vector built from that file, for example
  `ccl/release/nla/focused/000_c2_shared.npz` (released CCL, candidate
  `c2`, shared transform). A focused CCL vector is built from the `mcmc`
  file of its point, a broad or held one from the `post` file. A negative
  control or the bin 1 shear diagnostic is refused.

Before it scores, the command checks all 1560 entries:

- The synthetic archive has the n(z) tables, angular bins and layout of
  this sample, was made at the `fisher` key with
  $`\ell_\mathrm{max} = 100000`$, and keeps 959 entries.
- The mask lists the 1560 entries in order and keeps the same 959 entries
  as the synthetic mask.
- The covariance holds every entry pair. A row $`(j, i)`$ that repeats the
  pair $`(i, j)`$ must carry the same values. The 959 × 959 retained block
  must be positive definite.
- The two vectors have the same IA model, sample and point. The CosmoLike
  file was made with this synthetic archive and the current `survey.py`,
  and the CCL vector was built from this CosmoLike file.

It prints one JSON line with the keys of Table 22.

**Table 22.** The keys of the JSON line of the project-covariance
cross-check.

| Key | Content |
|---|---|
| `advisory_only` | `true` |
| `delta_chi2` | the total Δχ² over the 959 retained entries |
| `marginal_delta_chi2` | the marginal Δχ² of `xip`, `xim`, `gs` and `gg` |
| `sha256` | the SHA-256 of the five input files |

The probe names `xip`, `xim`, `gs` and `gg` stand for $`\xi_+`$, $`\xi_-`$,
$`\gamma_t`$ and $`w`$.

## Appendices about the repository <a name="appendix_repository"></a>

### :interrobang: FAQ: Where is each part of the benchmark? <a name="layout"></a>

**Table 23.** The files and folders of the benchmark.

| Path | Content |
|---|---|
| [`cclbench/survey.py`](cclbench/survey.py) | the LSST Y1 sample |
| [`cclbench/points.py`](cclbench/points.py) | Fisher forecasts, priors and point samples |
| [`cclbench/cosmolike_side.py`](cclbench/cosmolike_side.py) | CosmoLike vectors, C<sub>ℓ</sub> and the CAMB tables passed to CCL |
| [`cclbench/ccl_side.py`](cclbench/ccl_side.py) | CCL spectra with the FKEM shear correction, CCL's own transforms and the negative controls |
| [`cclbench/compare.py`](cclbench/compare.py) | the shared transform and the Δχ² scores |
| [`cclbench/settings.py`](cclbench/settings.py) | the four CCL candidates and the thresholds |
| [`cclbench/run.py`](cclbench/run.py) | the stages and their file records |
| [`cclbench/project_covariance.py`](cclbench/project_covariance.py) | the optional cross-check with the LSST Y1 project covariance |
| [`cclbench/project_export.py`](cclbench/project_export.py) | the twelve inputs of a five-survey comparison, exported from an installed CoCoA project |
| [`cclbench/project_cocoa.py`](cclbench/project_cocoa.py) | the CoCoA clock of a five-survey comparison |
| [`cclbench/project_timing.py`](cclbench/project_timing.py) | the CCL selection and clock of a five-survey comparison |
| [`cclbench/project_interpolation.py`](cclbench/project_interpolation.py), [`cclbench/multipole_table.py`](cclbench/multipole_table.py) | the high-ℓ interpolation scan and the Roman Fourier shear endpoints |
| [`scripts/compare_survey.py`](scripts/compare_survey.py), [`scripts/render_performance_table.py`](scripts/render_performance_table.py) | the driver of one survey and the generator of Table 1 |
| [`scripts/`](scripts/) | environment setup, the campaign driver, the completeness check and the Slurm file |
| [`tests/`](tests/) | unit tests, smoke checks, the projection self-check and the two regression checks |
| [`records/`](records/) | committed records of the local checks, of the Xeon comparison and of the five-survey comparison |
| [`compile_ccl.sh`](compile_ccl.sh), [`set_installation_options.sh`](set_installation_options.sh), [`ccldev.yml`](ccldev.yml) | the PR build recipe that `setup.sh` reuses |

The output folder `runs/` is not committed.

### :interrobang: FAQ: Where are the earlier studies? <a name="earlier"></a>

These pages keep the earlier CoCoA and CCL comparisons with their recorded
settings and versions:

- [`docs/archive/2026-11.md`](docs/archive/2026-11.md): the Firecrown
  tester replay, LSST Y1 full-grid timings, the refreshed October accuracy
  tests and the non-Limber reference.
- [`docs/archive/2026-10.md`](docs/archive/2026-10.md): the LSST Y1 and
  Roman-Real study and the Limber false-convergence diagnostic.
- [`archive/`](archive/): their saved vectors, logs and figures, read-only.
- [`cocoa_comparison/`](cocoa_comparison/): their scripts and guides.
  `cclbench` builds the CCL calculator with
  `cocoa_comparison/accuracy/ccl_model.py`.
- [`diagnostics/`](diagnostics/): the Limber quadrature diagnostics.
- The top-level `ccl_test_*.py`, `cloelib_test_*.py` and
  `ccl_timing_breakdown_roman_fourier.py` scripts, with their n(z) and
  data-vector files: standalone CCL and cloelib scripts. The October study
  scores the modeling choices of `ccl_test_lsst.py` and `ccl_test_roman.py`.
- [`docs/INSTALLATION.md`](docs/INSTALLATION.md) and
  [`docs/COSMOLIKE_CONFIGURATION.md`](docs/COSMOLIKE_CONFIGURATION.md): the
  environments and CosmoLike settings of those studies.
