# Reproduce the LSST Y1 TATT comparison

This directory contains the current comparison, its input exports, output
vectors, settings and reports. The older `../scripts/` workflow and October
results are retained as a historical study. The current workflow uses only
the adjacent `code_comparison/cocoa/Cocoa` installation for CoCoA. It rejects
a binary imported from another checkout.

The current matched fiducial gives **Δχ² = 0.00208736496** against
high-accuracy CoCoA, with all **959** M1 entries; see
[`score_fid_matched_high.json`](results/20261126/score_fid_matched_high.json).
Use `--profile baseline --settings cocoa_comparison/accuracy/matched.json`.
Photo-z shifts and shear calibration are zero in both codes. The original
CCL reference gave 0.0221190805 against the same high-accuracy input export.
Further convergence and parameter checks have separate reports; a passing
fiducial does not establish a bound over the cosmological or IA prior.

The stronger matched refinement gives **Δχ² = 0.00160115353** against
high-accuracy CoCoA; chosen versus refined CCL gives **0.000457123907**.
Across the additional four cosmology points and TATT stress point, the
largest matched CCL–frozen CoCoA value is **0.00622544**. Frozen versus high
CoCoA gives **0.00340909** at the fiducial. All are below 0.2.
The [main README](../../README.md) presents timing status first, followed
by the settings, complete result table and plots. The five-evaluation 1/4/8-thread performance matrix is saved in
`results/20261126/timing_quiet_five/`.

## 1. What is compared

The model has 5 source and 5 lens bins, 15 shear pairs, 25 lens–source pairs
and 5 clustering autos. TATT includes EE and BB; the real-space transform
uses EE+BB for xi+ and EE−BB for xi−. Galaxy bias is linear, magnification
and point-mass amplitudes vanish, and baryonic feedback is off. RSD enters
gg, but not ggl. Non-Limber gg and ggl are both enabled. The ggl non-Limber
kernel contains the linear IA term; the additional TATT loop terms enter
in Limber, matching CoCoA's split.

CoCoA's frozen `lsst_y1/tests` configuration is the numerical starting point.
It uses `integration_accuracy=3`, `accuracyboost=1`,
`internal_accuracyboost=1`, `lmax=65000`, `lmax_nonlimber=200`, and zero
non-Limber early-exit tolerances. Its `--accuracy high` export reads the
actual `HIGH_ACCURACY_LIKELIHOOD` and `HIGH_ACCURACY_CAMB_EXTRA_ARGS` from the
test harness: boosts 3 and 2, integration level 10, lmax 200000,
`kmax_boltzmann=40`, and CAMB AccuracyBoost 2, k_per_logint 50, kmax 50.
It never regenerates or changes the test references.

The exporter captures the actual `ci.set_cosmology` arguments and converts
their h-dependent units to Mpc. CCL's `CosmologyCalculator` receives these
tables. The growth factor comes from that same call, including CoCoA's
current growth convention. Effective n(z) is sampled directly from the
initialized native functions, so histogram-edge conventions and normalization
are shared. These arrays are saved; reproducing CCL does not require running
CoCoA again. The redshift sampling itself is a convergence parameter.

CoCoA's shear and gg Fourier outputs use its C++ wrappers. The pinned LSST
Y1 binding does not expose non-Limber ggl, so the exporter calls the public
`C_gs_tomo_ells` batch symbol in that **same loaded library** with ctypes.
This is the production Fourier routine, not a replacement implementation.
It also exports Limber gg and ggl controls.

### The FKEM anchor and the non-Limber residual

Both codes approximate the low-ell linear projection with separable growth.
Write the reference spectrum as

$$
P_{\mathrm{sep},i}(k,a)=D^2(a)\,
\frac{P_{\mathrm{lin}}(k,a_{p,i})}{D^2(a_{p,i})},
\qquad a_{p,i}=[1+\bar z_{\mathrm{lens},i}]^{-1},\quad D(1)=1.
$$

Current CoCoA chooses the **lens-bin mean redshift** (the bin's effective
center, not the midpoint of its hard edges). The separable approximation
is exact at this anchor, so its error accumulates across the bin width
instead of all the way from z=0. This matters when growth depends on k,
including the massive-neutrino cosmology used here. If growth were exactly
scale independent, the anchor would cancel algebraically.

The pinned CCL FKEM implementation evaluates `pk(k, 1.0, cosmo)` in its exact
linear term, hence uses a **z=0 anchor** by default. Its default Limber
subtraction evaluates the supplied full linear table. Current CoCoA uses
the bin-centered **separable** reference in both pieces of the split:

$$
C_\ell \simeq C_{\ell,\mathrm{exact}}[P_{\mathrm{sep},i}]
+ C_{\ell,\mathrm{Limber}}[P_{\mathrm{NL}}]
- C_{\ell,\mathrm{Limber}}[P_{\mathrm{sep},i}].
$$

Our `linear_reference="lens_pivot"` setting supplies that per-bin `Pk2D`
through CCL's public `p_of_k_a_lin` argument. Evaluating this table at a=1
returns `P_lin(k,a_p)/D(a_p)^2`, and the same table gives the consistent
Limber subtraction. **Both changes are part of matching the reference**;
the residual reduction must not all be attributed to moving the anchor
without checking the subtraction. `z0_separable` is a separate control
that retains z=0 while making the subtraction consistent.

This inconsistency is an **implementation defect for scale-dependent linear
growth**: the exact and subtracted terms represent different linear models.
It introduces the spurious term
`C_Limber[D²(a) P_lin(k,1)] − C_Limber[P_lin(k,a)]`, independently of
FFTLog convergence. It vanishes for exactly separable growth, which can
hide the defect in simpler tests. The fix is to use a consistent separable
reference in both terms; choosing the bin-centered anchor is an additional
approximation improvement used by CoCoA.

The fixed-quadrature control makes that distinction quantitative at ell=20:

| reference in CCL | gg lens 1 residual | ggl lens 1 × source 5 residual |
|---|---:|---:|
| original exact z=0 / full-table subtraction | +0.0332275% | +0.0398276% |
| consistent separable z=0 | −0.0009157% | +0.0053366% |
| consistent lens-bin anchor | −0.0008419% | +0.0054222% |

These controls use 1024 kernel samples and rule 6, so they differ from the
older 256-sample table below. For these particular residuals at ell=20,
**fixing the subtraction accounts for most of the reduction**; this point
alone does not demonstrate a large additional improvement from the anchor.
`reproduce_fkem_split.py` checks the spurious-term identity using CCL alone
at a fixed z=0 anchor, without relying on a CoCoA reference projection:

```bash
.local/bin/python cocoa_comparison/accuracy/reproduce_fkem_split.py \
  "$OUT/cocoa_fid_high_cfastpt.npz" --output "$OUT/reproduce_fkem_split.json"
```

This leaves the shared nonlinear spectrum and FAST-PT's physical z=0
linear input unchanged. It applies to **both gg and ggl**. For ggl, the
linear IA term is in the FKEM part and additional TATT terms stay in Limber.
Both power arguments must be `Pk2D` objects: this CCL revision otherwise
warns and falls back to Limber on mixed argument types. The benchmark
treats that warning as an error.

The isolated reference change, keeping the original 2000 chi samples and
256 kernel samples, gives these residuals (CCL / high-accuracy CoCoA − 1):

| pair | ell | original CCL | matched separable reference |
|---|---:|---:|---:|
| gg, lens 1 auto | 20 | +0.0332278% | −0.0008416% |
| gg, lens 1 auto | 198 | −0.0142147% | +0.0000917% |
| ggl, lens 1 × source 5 | 20 | +0.0311820% | −0.0032205% |
| ggl, lens 1 × source 5 | 198 | −0.0163130% | −0.0020624% |

Thus the large coherent non-Limber pattern in the original plot is mostly
a reference-model mismatch, rather than too few chi samples. Residual
quadrature, interpolation and kernel-sampling errors still need convergence
checks. Increasing the lensing-kernel sampling shifts the remaining ggl
residual; it must not be chosen to cancel another error at one multipole.
The full matched preset uses 1024 kernel samples and stronger quadrature.

Reproduce the isolated controls with:

```bash
.local/bin/python cocoa_comparison/accuracy/scan_nonlimber.py \
  "$OUT/cocoa_fid_high_cfastpt.npz" --output "$OUT/nonlimber_scan"
.local/bin/python cocoa_comparison/accuracy/scan_quadrature.py \
  "$OUT/cocoa_fid_high_cfastpt.npz" --output "$OUT/quadrature_scan"
```

Their arrays and settings are saved in `results/20261126/nonlimber_scan/`
and `quadrature_scan/`. The original archives reconstruct the bin means
from their dense sampled native n(z); new exports also save native `zmean`
values directly. Both routes are recorded by the saved settings/inputs.

Source: [CoCoA pivot and consistent split](https://github.com/SBU-COSMOLIKE/cocoa-cosmolike-core/blob/75238a28f964c2e892f037c874e895dc6bd2cfcf/cosmolike/cosmo2D.c#L10354),
[CCL FKEM at the pinned PR](https://github.com/LSSTDESC/CCL/blob/647ad4a401f646dec13cebcf32dd0b4d2164eb6b/pyccl/nonlimber/_nonlimber_FKEM.py).

### Quadrature is an independent accuracy requirement

The recent wgg node increase is a reason to test quadrature independently
of FFTLog sampling. In the exact CoCoA source used here, the gg batch rule
has 128 nodes at integration level 0, 256 at level 1, **1024 at the frozen
test level 3**, and **8192 at the high test level 10**, before its gg
multiplier. Thus these test references already exceed 256 nodes. The
`zmean` moment integration has its own refinement rule.

CCL uses adaptive Gauss–Kronrod, so its rule number is not comparable to
CoCoA's total fixed Gauss–Legendre node count. The matched preset uses
rule 6 (61 points per adaptive interval), relative tolerances 1e-5, and
1024 lensing-kernel samples. The quadrature scan tightens tolerances to
1e-7 and independently tests spline integration with 1 Mpc chi spacing
and 0.005 log-k spacing. FKEM's internal Limber terms remain `qag_quad` in
this CCL revision, even when the outer Limber method is `spline`.

The saved quadrature scan finds maximum per-pair relative L2 changes of
3.36e-7 (ggl) and 2.59e-7 (gg) when tightening the adaptive tolerances.
The finer independent spline control (`quadrature_spline_fine.json`,
0.25 Mpc and 0.00125 log-k spacing) agrees at 3.36e-7 and 2.56e-7,
respectively. A relatively larger fractional change in a nearly zero BB
cross-bin tail is recorded too; relative residuals there are ill-conditioned.
Across all BB samples, the maximum absolute difference normalized by the
largest BB signal is only 5.53e-8 in the fine spline control. This is a
sampled diagnostic, supplemented by the full real-space refinement above.

## 2. Install and select the builds

The directory layout is:

```text
code_comparison/
  CCL/                 # PR #1296, 647ad4a401f646dec13cebcf32dd0b4d2164eb6b
  CCL-benchmark/       # this repository; CCL Python in .local/
  cocoa/Cocoa/         # compiled LSST Y1 interface and private Python
  firecrown_3x2pt_forecast/
```

Use the repository's CCL installation instructions and `setup_ccl.sh` /
`compile_ccl.sh`, or `../build_ccl_pr.sh`, to build the pinned PR. The new
CCL driver checks its imported source path, revision and `theta_max` API.
Use the compiled adjacent CoCoA installation and source its `start_cocoa.sh`
after activating its base Conda environment. Keep the two Python environments
separate. The current local base environment names are `ccl` and `cocoapy311`.

All paths below are relative to the stated working directory. Set one thread
for accuracy work on a busy machine. Reproduction requires NumPy/SciPy,
CCL and FAST-PT on the CCL side, and the normal CoCoA dependencies on its side.

## 3. Export the CoCoA reference and convergence controls

In a CoCoA shell, starting in `code_comparison/cocoa/Cocoa`:

```bash
conda activate cocoapy311
source start_cocoa.sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
BENCH=../../CCL-benchmark
OUT="$BENCH/cocoa_comparison/accuracy/results/reproduction"
bash "$BENCH/cocoa_comparison/accuracy/run_cocoa_exports.sh" "$OUT" fid
```

This serial script saves four full archives: frozen CFASTPT, high-accuracy
CFASTPT, frozen Python FAST-PT and frozen Python FAST-PT with doubled PT
boosts. Logs are beside the vectors. To cover the original five cosmologies
and a stronger TATT point, append `omm_lo omm_hi ns_lo ns_hi tatt_stress`.
The stress point has A1=0.7, eta1=−1.7, A2=−1.36, eta2=−2.5, bTA=1.
The fiducial uses the LSST test TATT amplitudes, including A2=bTA=0.05.

For one export only:

```bash
python "$BENCH/cocoa_comparison/accuracy/export_cocoa.py" \
  "$OUT/cocoa_fid_frozen_cfastpt.npz" --accuracy frozen --pt cfastpt
```

Each archive includes `dv`, `mask`, `icov`, `ell`, `ee`, `bb`, `gs`, `gg`,
Limber controls, theta edges, n(z), power/background/growth tables and JSON
metadata (parameters, options, commits, binary hash and source location).
Spectra have shape `(pair, ell)`; source pairs are i≤j, ggl is lens-major,
and gg is the five autos. The full real vector has 1560 rows, ordered
xi+, xi−, gamma_t, w, with 26 theta bins per pair.

## 4. Compute CCL in Fourier and real space

In `code_comparison/CCL-benchmark`, using its CCL private Python:

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
OUT=cocoa_comparison/accuracy/results/reproduction
.local/bin/python cocoa_comparison/accuracy/ccl_model.py \
  "$OUT/cocoa_fid_high_cfastpt.npz" --profile baseline \
  --settings cocoa_comparison/accuracy/matched.json --space both \
  --output "$OUT/ccl_fid_matched.npz"
```

`--space both` saves all four Fourier spectrum blocks and the real vector.
`--space fourier` omits the real transform. It uses the same ell grid unless
you supply `--ell-file` with a one-column increasing list. Such output is
**point spectra**, not bandpower averages. Do not compare its cost with a
bandpower likelihood unless the window integration and pair list also match.

The default full grid includes every integer below 400, then a logarithmic
grid to the selected lmax. `profiles.json` records every adjustable CCL
setting. `baseline`, `candidate`, and `refined` are scan labels, not accuracy
guarantees. `--settings file.json` overrides individual keys for an isolated
convergence experiment and records the actual settings in the output.

`fkem_Nchi` applies to **both** gg and ggl. CoCoA's Fourier correction is
active for ell < cap−1; with cap=200 and integer sampled ell, CCL therefore
uses `l_limber=198`. The real-space result is independently checked against
CoCoA's production vector, including the hand-off neighborhood.

The PR's transform is evaluated only for pairs with retained theta bins.
Every retained entry must be finite: errors stop the run. No failing
retained pair can be silently removed to obtain a smaller chi-squared.

## 5. Decide whether settings are accurate enough

```bash
.local/bin/python cocoa_comparison/accuracy/score.py \
  "$OUT/cocoa_fid_high_cfastpt.npz" "$OUT/ccl_fid_matched.npz" \
  --output "$OUT/score_fid_matched.json" --require-pass
```

The statistic is **(d_CCL−d_CoCoA)^T C_masked^-1 (d_CCL−d_CoCoA)**.
The mask is fixed before comparison. It is not the subtraction of two
chi-squared values against observed data. Per-probe entries zero the other
residuals, and therefore do not sum to the full statistic when probes are
correlated. Fourier reports provide residual norms on the common ell domain;
they do not apply the real-space covariance to Fourier spectra.

Run the complete saved-input CCL scan and both internal convergence checks:

```bash
bash cocoa_comparison/accuracy/run_ccl_accuracy.sh "$OUT" fid
```

For a recommended preset, require the cross-code value below 0.2 **and**
small changes under CCL refinement and CoCoA's high-accuracy test settings.
Check multiple cosmologies and the TATT stress point. The FASTPT/CFASTPT
scores are separate implementation checks, with the same covariance metric.
If a preset fails, keep the failed report and isolate the responsible
setting; do not tune masks, reference vectors or physics to force a pass.

## 6. Time a complete model, including FAST-PT

Only time after accuracy validation, on an idle machine. Disk reads and
imports happen before timing. Two warm-ups are discarded, then the driver
cycles through distinct input cosmologies. Every evaluation constructs a new
`CosmologyCalculator`, tracers and `EulerianPTCalculator`; the timer includes
the FAST-PT convolutions, TATT spectra, all projections and the requested
real-space transforms. The report includes a FAST-PT/PT component and the
inclusive `model_total_s`. CAMB is excluded, since tables are shared inputs.

For example, after exporting fiducial and Omega_m=0.25 at matching accuracy:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
.local/bin/python cocoa_comparison/accuracy/ccl_model.py \
  "$OUT/cocoa_fid_high_cfastpt.npz" "$OUT/cocoa_omm_lo_high_cfastpt.npz" \
  --profile baseline --settings cocoa_comparison/accuracy/matched.json \
  --space both --timing-rounds 2 \
  --output "$OUT/timing_ccl_real_1thread.json"
```

Repeat with **4 and 8 OpenMP threads**, always keeping BLAS at 1, and with `--space fourier` for the documented
Fourier grid. The default timing command refuses a busy machine; the explicit
`--allow-busy-timing` option labels an exploratory run as such. Accuracy
archives carry diagnostic wall times only, not a fresh performance claim.

CoCoA's production likelihood timer includes internal CFASTPT. For a Python
FAST-PT CoCoA run, add the `fastpt` theory component's time to its likelihood
time; excluding that theory timer would omit the PT computation. The old
`../scripts/cocoa_timing.py` measures CFASTPT real space only and the archived
October timings are not new measurements of these numerical settings.

For the complete **1, 4, 8 OpenMP** comparison, start in the active CoCoA
shell and reserve the machine before running:

```bash
BENCH=../../CCL-benchmark/cocoa_comparison/accuracy
OUT="$BENCH/results/reproduction"
bash "$BENCH/run_timing_matrix.sh" --quiet-machine-confirmed \
  "$OUT/timing" "$OUT/cocoa_fid_frozen_cfastpt.npz" \
  "$OUT/cocoa_omm_lo_frozen_cfastpt.npz"
```

The script starts fresh processes for CCL+Python FAST-PT, CoCoA+CFASTPT,
and CoCoA+Python FAST-PT in both spaces at all three thread counts, with
BLAS fixed at 1. `TIMING_ROUNDS` defaults to 3 after two warm-ups. The
reserved-machine flag prevents earlier rows' load-average history from
being mistaken for unrelated work; it must only be used when the machine
has actually been reserved. No measured speedup is inferred from setting
an environment variable: the summary checks the OpenMP runtime's thread
count and consistency of the saved vectors across threads.

Every model's vectors and inclusive PT timing are saved. `summary.json`
and `summary.md` report median, mean, range, speedup and efficiency. The
Fourier rows compute all 45 pairs plus 15 BB spectra on the same saved
integer/logarithmic point grid in both codes, exported to `fourier_ell.txt`.
They **do not implement the forecast's 20 bandpower windows** and their
runtime must not be labeled a reproduction of that likelihood. Real-space
rows use each code's validated numerical settings for the fixed LSST mask.
Using frozen CoCoA here is deliberate: its internal convergence to the
high-accuracy reference is checked separately.

`time_cocoa.py --validate-only` compares its production prediction callback
against the saved exports, without producing performance statistics. Its
Python FAST-PT path adds the theory component's measured time to the
prediction time; CFASTPT is already inside the prediction time. Both paths
exclude CAMB and the likelihood quadratic. The reserved-window matrix is complete: five evaluations per row, with
thread-invariant vectors and all timed CCL–CoCoA Δχ² values below 0.00623.
No accuracy-run diagnostic wall time is used as a speed claim.

## 7. What the Firecrown timing does and does not establish

The [direct original-versus-accurate comparison](FORECAST.md) now replays the
actual factory on this same M2 Pro, using its own 540 bandpowers and covariance.
Original versus strict CoCoA gives **Δχ²=535.787902**; good-accuracy CCL versus
the same reference gives **0.0324528**. The direct original-versus-good CCL
difference is **529.095853**. Five-evaluation timing averages and every vector
are saved in `results/20261126/forecast/`. This is the full model difference,
including the requested TATT reference, without an effect decomposition.

The linked forecast reports 0.95 seconds per one-thread evaluation.
Its factory specifies 5 clustering autos, **7** ggl pairs and
15 shear pairs, linear alignment, and Eisenstein–Hu plus halofit. Its inputs
also have different n(z), cosmology, magnification and scale selection.
The earlier CCL-benchmark table used an Apple M2 Pro, 8 OpenMP threads,
CAMB inputs and real-space transforms. In particular, its 17.962-second row
was **Roman-Real NLA**, not LSST Y1 TATT.

The source audit follows the factory through Firecrown **1.16.2**:
`TwoPoint.int_options=None` is preserved by its theory object, then
converted to empty keyword arguments for `ccl.angular_cl`. The CCL default
is `l_limber=-1`, i.e. **all Limber for gg and ggl**. RSD enabled on a tracer
does not enable non-Limber projection. This is an audit of the posted
source; the new direct comparison additionally executes the original factory
under Firecrown 1.16.2 and the pinned CCL PR.
[`audit_forecast.py`](audit_forecast.py) saves source URLs and SHA256 hashes;
see [the audit report](results/20261126/audit_firecrown.json).

Sources: [forecast results](https://github.com/LSSTDESC/firecrown_3x2pt_forecast/blob/main/RESULTS.md),
[factory](https://github.com/LSSTDESC/firecrown_3x2pt_forecast/blob/main/forecast_3x2pt.py),
the adjacent LSST Y1 `tests/cocoa_test_utils.py`, `test_accuracy.py` and
`test_fastpt.py`, and this repository's archived comparison.

## 8. Regenerate the README figures from saved vectors

From `code_comparison/CCL-benchmark` (no model recomputation):

```bash
OUT=cocoa_comparison/accuracy/results/20261126
.local/bin/python cocoa_comparison/accuracy/plot_results.py \
  "$OUT/cocoa_fid_high_cfastpt.npz" "$OUT/ccl_fid_matched_high_inputs.npz" \
  --output "$OUT/figures/fid_matched_high"
.local/bin/python cocoa_comparison/accuracy/plot_nonlimber_fix.py \
  "$OUT/cocoa_fid_high_cfastpt.npz" "$OUT/ccl_fid_baseline_high_inputs.npz" \
  "$OUT/ccl_fid_matched_high_inputs.npz" \
  --output "$OUT/figures/nonlimber_before_after.png"
.local/bin/python cocoa_comparison/accuracy/summarize_quadrature.py \
  "$OUT/quadrature_scan"
```

The first command writes `.fourier.png` and `.real.png`. The second writes
the before/after non-Limber figure, with a separate enlarged view of the
remaining residual. Both plot scripts only read saved spectra/vectors.
The full settings and input hashes live in each NPZ archive's JSON `meta`
field; load it using `json.loads(str(archive["meta"]))` with pickle disabled.
