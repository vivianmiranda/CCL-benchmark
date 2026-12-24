# CCL settings against the CosmoLike LSST Y1 3x2pt prediction

This repository tests which numerical settings of DESC-CCL (the LSST DESC
Core Cosmology Library) reproduce the LSST Y1 real-space 3x2pt prediction
of CosmoLike at its fixed `mcmc` settings. Only CCL settings change.
CosmoLike's named settings `mcmc`, `post` and `fisher` are never modified.

**Status:** the full Test A, Test B and released flat-sky results are
pending the three-environment campaign. No CCL setting is selected. The
[local checks](#local-checks) test the code, the point samples and the
projection; they are not a Test A or Test B result.

## Contents

1. [The question](#question)
2. [The LSST Y1 sample](#sample)
3. [Results](#results)
4. [Three Python environments](#environments)
5. [Run the benchmark](#run)
6. [What each stage decides](#stages)
7. [Cosmic shear below the non-Limber cap](#shear)
8. [The w(θ) covariance cushion](#cushion)
9. [Repository layout](#layout)
10. [Earlier studies](#earlier)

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

Three rows answer the question:

| Row | CCL build | Real-space transform | Pass rule |
|---|---|---|---|
| Test A | released CCL 3.3.3 | CosmoLike's bin-averaged operator applied to CCL's $`C_\ell`$ (the shared transform) | $`\Delta\chi^2 < 0.2`$ against CosmoLike `mcmc` at all 25 focused points |
| Test B | CCL PR #1296 at `647ad4a4` | CCL's own full-sky, bin-averaged Legendre transform | $`\Delta\chi^2 < 0.2`$ against CosmoLike `mcmc` at all 25 focused points |
| Released flat-sky | released CCL 3.3.3 | CCL's flat-sky FFTLog transform at area-weighted bin centers | none |

- **Test A** selects the CCL settings of the harmonic spectra $`C_\ell`$.
  Released CCL 3.3.3 has no bin-averaged transform (its `pyccl.correlation`
  has no `theta_max` argument), so CosmoLike's operator projects its
  spectra.
- **Test B** runs at the setting that Test A selects. It checks CCL's own
  transform, independently of the shared transform.
- **Released flat-sky** shows users of released CCL the size of the
  real-space difference with its built-in transform.

## The LSST Y1 sample <a name="sample"></a>

[`cclbench/survey.py`](cclbench/survey.py) defines the synthetic LSST Y1
sample. It follows the standalone LSST Y1 3x2pt example, and the TJPCov
benchmark receives the same arrays. The forecast, operator and CosmoLike
stages record the SHA-256 of `survey.py`, and the unit tests pin it.

| Quantity | Value |
|---|---|
| Area | 12300 deg² |
| Lens density | 18 galaxies per arcmin² |
| Source density | 10 galaxies per arcmin² |
| Shape noise | $`\sigma_e = 0.26`$ per ellipticity component |
| Lens bins | 5, photo-z edges 0.2, 0.4, 0.6, 0.8, 1.0, 1.2 |
| Lens parent n(z) | $`z_0 = 0.26`$, $`\alpha = 0.94`$, $`\sigma_{z0} = 0.03`$ |
| Source bins | 5, equal numbers of galaxies |
| Source parent n(z) | $`z_0 = 0.13`$, $`\alpha = 0.78`$, $`\sigma_{z0} = 0.05`$ |
| Angular bins | 26 logarithmic bins from 2.5 to 900 arcmin |
| Data vector | 15 $`\xi_+`$ pairs, 15 $`\xi_-`$ pairs, 25 $`\gamma_t`$ pairs and 5 $`w`$ autocorrelations: 1560 entries |
| Retained entries | 959 after the scale mask ([`records/local_validation.json`](records/local_validation.json)) |

The parent density is proportional to $`z^2 \exp[-(z/z_0)^\alpha]`$. At
true redshift $`z`$ the photo-z is Gaussian with standard deviation
$`\sigma_{z0}(1+z)`$.

The sample center (from `survey.py` and [`cclbench/points.py`](cclbench/points.py)):

| Parameter | Value |
|---|---|
| $`\Omega_m`$ | 0.30 |
| $`\Omega_b`$ | 0.048 |
| $`H_0`$ | 68 km/s/Mpc |
| $`n_s`$ | 0.965 |
| $`10^9 A_s`$ | 2.1 |
| $`m_\nu`$ | 0 |
| $`w_0`$ | −1 |
| $`w_a`$ | 0 |
| $`\tau`$ (CAMB) | 0.0697186 |
| $`b_1`$, lens bin 1 | 1.72716 |
| $`b_1`$, lens bin 2 | 1.65168 |
| $`b_1`$, lens bin 3 | 1.61423 |
| $`b_1`$, lens bin 4 | 1.92886 |
| $`b_1`$, lens bin 5 | 2.11633 |
| $`A_1`$ (NLA and TATT) | 0.606102 |
| $`\eta_1`$ (NLA and TATT) | −1.51541 |
| $`A_2`$ (TATT) | 0.05 |
| $`\eta_2`$ (TATT) | −1.51541 |
| $`b_\mathrm{TA}`$ (TATT) | 0.05 |
| Photo-z shifts $`\Delta z`$ and shear calibration $`m`$ | 0 |

Two models describe the intrinsic alignment (IA) of source-galaxy shapes
with the surrounding matter. NLA, the nonlinear alignment model, has an
amplitude $`A_1`$ with redshift slope $`\eta_1`$. TATT, the tidal alignment
and tidal torquing model, adds a torquing amplitude $`A_2`$ with slope
$`\eta_2`$ and a density-weighting coefficient $`b_\mathrm{TA}`$.

A shear field has E modes, which are gradient-like, and B modes, which are
curl-like. Their power spectra are $`C^{EE}_\ell`$ and $`C^{BB}_\ell`$.
Lensing and NLA produce E modes only; TATT also produces B modes.

The NLA model has 29 free parameters: seven cosmological parameters
($`10^9 A_s`$, $`n_s`$, $`H_0`$, $`\Omega_b`$, $`\Omega_m`$, $`w_0`$ and
$`w_0 + w_a`$), five lens biases, $`A_1`$ and $`\eta_1`$, and 15
calibration parameters (five lens shifts, five source shifts and five
$`m`$). The TATT model adds $`A_2`$, $`\eta_2`$ and $`b_\mathrm{TA}`$, for
32 parameters.

The TATT center has nonzero $`A_2`$ because at $`A_2 = 0`$ the derivative
with respect to $`\eta_2`$ is zero, and the Fisher matrix is singular. The
prior boxes and Gaussian prior widths are in `points.py`.

The covariance is an input file, read from `BENCH_COVARIANCE`. The
repository does not ship it. The LSST Y1 example of the standalone
CosmoLike core computes it
([Make the synthetic covariance](#make-covariance)). The run refuses a file
whose n(z) tables, angular bins or 1560-entry layout differ from this
sample. The recorded local checks used the covariance whose SHA-256 is in
[`records/local_validation.json`](records/local_validation.json).

## Results <a name="results"></a>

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

### Local checks <a name="local-checks"></a>

The checks below ran locally on Apple arm64. They used two CosmoLike
installations, recorded in
[`records/local_validation.json`](records/local_validation.json):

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

| Comparison | $`\Delta\chi^2`$, NLA center | $`\Delta\chi^2`$, TATT center | $`\Delta\chi^2`$, TATT stress point |
|---|---:|---:|---:|
| Shared transform against CosmoLike's vector | $`1.34\times10^{-5}`$ | $`1.34\times10^{-5}`$ | $`1.34\times10^{-5}`$ |
| 64 against 128 quadrature nodes per angular bin | $`4.9\times10^{-19}`$ | $`4.9\times10^{-19}`$ | $`5.3\times10^{-19}`$ |
| Factor $`R(\ell)`$ left out | 0.170 | 0.170 | 0.357 |
| $`\ell = 1`$ of $`w(\theta)`$ left out | 0.225 | 0.225 | 0.225 |
| $`C^{BB}_\ell`$ left out | $`1.34\times10^{-5}`$ | $`1.21\times10^{-4}`$ | 1532 |

The shared transform reproduces CosmoLike below the self-check limit of
$`\Delta\chi^2 = 0.005`$. The factor $`R(\ell)`$ is defined in
[the selection section](#selection). NLA has no B-modes, so leaving out
$`C^{BB}_\ell`$ there gives the round-trip value.

This record holds Limber cosmic-shear values: the `cosmolike_side.py`
identified by its SHA-256 exported every shear multipole from
`C_ss_tomo_limber`. A self-check with the current adapter includes the
FKEM shear correction ([Cosmic shear below the non-Limber cap](#shear))
and is a separate calculation.

#### Single-point pilot <a name="pilot"></a>

The record is [`records/local_validation.json`](records/local_validation.json).
The pilot uses focused NLA point 0, released CCL 3.3.3 with the shared
transform, and the installed wheel for CosmoLike. Both codes computed
cosmic shear with the Limber approximation at every multipole. The pilot
stays as the record of that Limber calculation.

| Comparison | $`\Delta\chi^2`$ |
|---|---:|
| CosmoLike `mcmc` against CosmoLike `post` | 0.0104325 |
| CCL `c2` against CCL `c3` | $`8.43\times10^{-6}`$ |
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
6. The four negative controls.

The half-step derivative check of the forecasts (the `--verify-stencils`
option of the `forecast` stage) is also open. `scripts/run_end_to_end.sh`
does not request it.

## Three Python environments <a name="environments"></a>

Released CCL and the PR build both import as `pyccl`, so they cannot share
one Python process. The CosmoLike wheel runs in a third environment.
[`scripts/setup.sh`](scripts/setup.sh) builds all three from a local wheel
folder and never downloads.

| Environment | Python | Packages | Stages |
|---|---|---|---|
| `env_cosmolike` | 3.11 | `cosmolike-core` with its `camb` extra, NumPy 1.26.4, SciPy, pytest | `forecast`, `bank`, `operator`, `pip`, `select`, `report`, `check` |
| `env_ccl_release` | 3.12 | pyccl 3.3.3, FAST-PT 4.0.0, NumPy 1.26.4, SciPy | Test A, released flat-sky row, negative controls |
| `env_ccl_branch` | 3.12 | CCL PR #1296 at `647ad4a4` built by `compile_ccl.sh`, FAST-PT 4.0.0, NumPy 1.26.4, SciPy | Test B |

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

## Run the benchmark <a name="run"></a>

We assume Bash, Conda, a local Git checkout of CCL PR #1296 at `647ad4a4`,
a local folder of wheels and a checkout of the standalone CosmoLike core
with its pip environment. Run every command from the `CCL-benchmark`
folder, except the two steps of
[Make the synthetic covariance](#make-covariance).

### Build the environments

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
                     pyyaml, setuptools, wheel, swig

**Step :four:**: build the three environments.

```bash
bash scripts/setup.sh
```

The script stops before any change when an input is missing, when the PR
checkout is at another commit, or when `BENCH_ENV_ROOT` (default `.local`)
already holds one of the three environments. It compiles a private copy
of the PR checkout.

**Step :five:**: paste into the shell the four `export` lines that
`setup.sh` prints last. They set `BENCH_PIP_PY`, `BENCH_RELEASE_PY`,
`BENCH_BRANCH_PY` and `BENCH_BRANCH_SOURCE`.

### Check the environments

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

### Regression checks before the campaign <a name="regression"></a>

Run these two checks before submitting the campaign, together with the
unit tests and the [projection self-check](#self-check). The campaign
scripts do not run them, and the two check scripts write no file. Their
inputs come from the [single-point pilot](#pilot): its output folder,
with its bank, and the covariance archive it used. The repository does
not ship them.

#### Replay the Limber pilot <a name="replay"></a>

[`tests/replay_limber.py`](tests/replay_limber.py) computes one saved
CosmoLike vector again with Limber cosmic shear forced
(`adopt_limber_ss: 1`). It compares the recomputed vector with the saved
one byte for byte. By default it replays the pilot: focused NLA point 0
at `mcmc`.

**Step :one:**: replay the pilot with the CosmoLike interpreter.

```bash
PYTHONPATH="$PWD" "$BENCH_PIP_PY" tests/replay_limber.py --runs /absolute/path/to/pilot/runs --covariance "$BENCH_COVARIANCE"
```

- `--runs`: name the pilot's output folder, which holds `banks/nla.json`
  and `pip/nla/focused/000_mcmc.npz`.
- `--covariance`: name the covariance archive the pilot used.
- `--model`, `--index` and `--accuracy`: choose another saved vector
  (defaults `NLA`, `0` and `mcmc`).
- `--threads`: set the number of CosmoLike threads (default 4).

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

#### Check the CCL shear correction <a name="fkem-check"></a>

[`tests/check_fkem_shear.py`](tests/check_fkem_shear.py) reads one NLA
file of the `pip` stage (a CosmoLike file) with FKEM shear
(`adopt_limber_ss: 0`). Its
`lmax_nonlimber` gives the cap $`\ell_\mathrm{cap}`$ of
[Cosmic shear below the non-Limber cap](#shear). The check evaluates CCL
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
compares CCL with CosmoLike.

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

### Run the campaign

The full campaign runs on one cluster node.
[`scripts/run_uofa.sbatch`](scripts/run_uofa.sbatch) asks for 18 tasks of
5 CPUs for 18 hours and runs `scripts/run_end_to_end.sh`. Edit its
partition, QOS and account lines for another cluster.

**Step :one:**: name the covariance archive of
[Make the synthetic covariance](#make-covariance) and the output folder.

```bash
export BENCH_COVARIANCE="/absolute/path/to/lsst-fisher.npz"
```

```bash
export BENCH_RUNS="/absolute/path/to/runs"
```

**Step :two:**: submit the campaign from the same shell, so the job
receives the `BENCH_` variables.

```bash
sbatch scripts/run_uofa.sbatch
```

**Step :three:**: after an interruption, submit it again with `--resume`.

```bash
sbatch scripts/run_uofa.sbatch --resume
```

`--resume` reuses a saved file only when its recorded inputs, settings and
package identity match the current ones; otherwise the run stops. Without
`--resume`, an existing output file stops the run.

**Step :four:**: check that every output exists and matches its record.

```bash
bash scripts/check_end_to_end.sh
```

On success it prints this line:

    Complete NLA and TATT pip banks and Test A/B/advisory reports

Otherwise it stops with the number of missing or mismatched files.

The driver sets `OMP_NUM_THREADS` to `BENCH_THREADS` and keeps the BLAS
libraries at one thread. These variables change the parallel layout:

    BENCH_RANKS:      worker processes (default: the Slurm task count, else 18)
    BENCH_THREADS:    OpenMP threads per process (default: the Slurm CPUs per task, else 5)
    BENCH_POST_RANKS: processes for every matrix phase except pip_focused and ccl_a_focused
                      (default: the smaller of BENCH_RANKS and 9)

> [!NOTE]
> `bash scripts/run_end_to_end.sh` runs the same stages in the current
> shell without Slurm, one task after another.

### Repeat the projection self-check <a name="self-check"></a>

The self-check runs at the `fisher` key because its non-Limber tolerances
are zero: no pair of the real-space vector stops its FKEM correction
early, in $`w`$, $`\gamma_t`$ or cosmic shear
([Cosmic shear below the non-Limber cap](#shear)).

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

The scoring writes `round_trip_scores.json` in `BENCH_RUNS`. It stops when a
round trip exceeds $`\Delta\chi^2 = 0.005`$, or when the stress point gives
$`\Delta\chi^2 < 0.2`$ with $`R(\ell)`$, $`\ell = 1`$ or $`C^{BB}_\ell`$ left
out. It accepts only a covariance built at the `fisher` key with 959
retained entries.

### Cross-check a saved pair with the project covariance <a name="project-covariance"></a>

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
  control is refused.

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

It prints one JSON line with these keys:

    advisory_only:        true
    delta_chi2:           the total Delta chi2 over the 959 retained entries
    marginal_delta_chi2:  the marginal Delta chi2 of xip, xim, gs and gg
    sha256:               the SHA-256 of the five input files

The probe names `xip`, `xim`, `gs` and `gg` stand for $`\xi_+`$, $`\xi_-`$,
$`\gamma_t`$ and $`w`$.

## What each stage decides <a name="stages"></a>

`scripts/run_end_to_end.sh` runs the stages of
[`cclbench/run.py`](cclbench/run.py) in this order, after it checks that
the two CCL interpreters import the expected builds. Every output file is
written whole or not at all, with a record of its inputs, settings and
package identity.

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
| 10 | `ccl` | `env_ccl_release` | the four TATT negative controls |
| 11 | `report` | `env_cosmolike` | the Test A, Test B and flat-sky rows |
| 12 | `check` | `env_cosmolike` | the completeness check |

### Forecasts and point samples

`forecast` builds each Fisher matrix from five-point derivatives of the
CosmoLike vector and adds the Gaussian priors. It stops when the matrix is
not positive definite. The option `--verify-stencils` repeats each
derivative at half the step and requires a relative difference below 3%.

`bank` draws three samples of 25 points with seed 1296:

- **Focused:** 13 points inside the joint 68% Fisher region and 12 between
  the joint 68% and 95% regions.
- **Broad:** prior draws, Gaussian for $`\Delta z`$ and $`m`$ and uniform in
  the boxes of the other parameters.
- **Held:** broad draws with $`\Omega_m`$, $`A_s`$ and the five lens biases
  held at the sample center.

Every draw must pass these screens:

    prior boxes:     every parameter with a flat prior inside its box
    baryon density:  Omega_b h^2 < 0.035
    sigma_8:         0.6 <= sigma_8 <= 1.0, from CAMB
    amplitude cut:   (10^9 A_s / 2.1) * max_i (b1_i / b1_i at the center)^2 <= 8

A rejected draw, or one that CAMB refuses, is replaced by the next draw of
the same seeded sequence.

### Reference checks <a name="reference"></a>

`select` first checks two references at each of the 25 focused points:

1. CosmoLike `mcmc` against CosmoLike `post`.
2. CCL `c2` against CCL `c3`.

Each comparison must give $`\Delta\chi^2 < 0.2`$ at every focused point, or
`select` stops and selects nothing. The first check confirms that the
`mcmc` settings are accurate where the gate applies; it never changes them.
The second confirms that the two finest CCL settings agree.

### Selection: Test A <a name="selection"></a>

`select` then scores four candidates, in this fixed order of cost, against
CosmoLike `mcmc` on the 25 focused points
([`cclbench/settings.py`](cclbench/settings.py)):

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

All candidates share these settings:

    fkem_chi_min:      None
    linear_reference:  lens_pivot (linear spectrum anchored at each lens bin's mean redshift)
    limber_method:     qag_quad
    dchi_integration:  5
    dlogk_integration: 0.025
    ell_max:           CosmoLike's lmax (100000 at mcmc, 200000 at post)
    l_limber:          CosmoLike's lmax_nonlimber minus 2 (FKEM up to and including it for w and gamma_t)

FKEM is the non-Limber method of
[Fang, Krause, Eifler and MacCrann](https://arxiv.org/abs/1911.11947).
Up to the switch multipole `l_limber`, it projects the linear part of
$`C_\ell`$ without the Limber approximation, whose error grows toward low
$`\ell`$. Cosmic shear uses the same `fkem_Nchi`, `fkem_chi_min` and
`limber_method` with its own pivot and switch
([Cosmic shear below the non-Limber cap](#shear)).

The shared transform evaluates every integer multipole from $`\ell = 1`$ to
$`\ell_\mathrm{max} - 1`$, with $`\ell_\mathrm{max}`$ CosmoLike's value at the
point's settings:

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
- The spectra carry the shear calibration factors $`(1+m_i)(1+m_j)`$ for
  shear and $`(1+m_j)`$ for $`\gamma_t`$ before the projection.

### Report: Test A, Test B and flat-sky rows

`report` scores the selected setting:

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
- Test B calls `pyccl.correlation` with `method="legendre"` and the upper
  bin edges as `theta_max`.
- The flat-sky row calls `pyccl.correlation` with `method="fftlog"` at
  $`\theta_c = \arccos\left[(\cos\theta_\mathrm{low} + \cos\theta_\mathrm{high})/2\right]`$,
  the area-weighted center of each bin.
- Both own transforms build $`\xi_+`$ from $`C^{EE}_\ell + C^{BB}_\ell`$ and
  $`\xi_-`$ from $`C^{EE}_\ell - C^{BB}_\ell`$.
- Each row lists the total and the marginal per-probe $`\Delta\chi^2`$.

### Negative controls

For TATT, `report` also scores four changed predictions at the selected
setting, with released CCL and the shared transform:

| Control | Change | Point |
|---|---|---|
| `lens_bias_1pct` | $`b_1`$ of lens bin 1 times 1.01 | focused point 0 |
| `limber_only_clustering` | $`w(\theta)`$ from Limber $`C_\ell`$ only | focused point 0 |
| `shear_or_ia_1pct` | $`m`$ of source bin 1 plus 0.01 | focused point 0 |
| `tatt_a2_bta_or_bb` | $`A_2 = b_\mathrm{TA} = 0`$ | the broad point with the largest $`\lvert A_2\rvert`$ |

Each control must give $`\Delta\chi^2 \ge 0.2`$ against CosmoLike and
against the unchanged CCL vector at the same point; otherwise `report`
stops. The controls show that the 0.2 gate detects changes of this size.

### Completeness check

`check` reads every saved file again and compares its record with the
current inputs, settings, code and packages. It then validates the
selections and the reports.

## Cosmic shear below the non-Limber cap <a name="shear"></a>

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

### CosmoLike: the vector and the harmonic export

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

### CCL: the matched correction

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

### Same model, different numerical nodes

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

## The w(θ) covariance cushion <a name="cushion"></a>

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

## Repository layout <a name="layout"></a>

| Path | Content |
|---|---|
| [`cclbench/survey.py`](cclbench/survey.py) | the LSST Y1 sample |
| [`cclbench/points.py`](cclbench/points.py) | Fisher forecasts, priors and point samples |
| [`cclbench/cosmolike_side.py`](cclbench/cosmolike_side.py) | CosmoLike vectors, $`C_\ell`$ and the CAMB tables passed to CCL |
| [`cclbench/ccl_side.py`](cclbench/ccl_side.py) | CCL spectra with the FKEM shear correction, CCL's own transforms and the negative controls |
| [`cclbench/compare.py`](cclbench/compare.py) | the shared transform and the $`\Delta\chi^2`$ scores |
| [`cclbench/settings.py`](cclbench/settings.py) | the four CCL candidates and the thresholds |
| [`cclbench/run.py`](cclbench/run.py) | the stages and their file records |
| [`cclbench/project_covariance.py`](cclbench/project_covariance.py) | the optional cross-check with the LSST Y1 project covariance |
| [`scripts/`](scripts/) | environment setup, the campaign driver, the completeness check and the Slurm file |
| [`tests/`](tests/) | unit tests, smoke checks, the projection self-check and the two regression checks |
| [`records/`](records/) | committed records of the local checks |
| [`compile_ccl.sh`](compile_ccl.sh), [`set_installation_options.sh`](set_installation_options.sh), [`ccldev.yml`](ccldev.yml) | the PR build recipe that `setup.sh` reuses |

The output folder `runs/` is not committed.

## Earlier studies <a name="earlier"></a>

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
