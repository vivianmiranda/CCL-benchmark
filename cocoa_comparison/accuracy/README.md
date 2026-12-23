# Reproduce the LSST Y1 TATT benchmark

The LSST Y1 benchmark compares the full-grid Fourier spectra and masked
real-space predictions of CCL PR #1296 and CoCoA. The matched CCL preset gives
**Δχ² = 0.00208736496** against high-accuracy CoCoA on all **959** retained
M1 entries. The [result archive](../../archive/cocoa_comparison/accuracy/results/20261126/README.md) contains the
vectors, convergence checks and five-evaluation timing matrix. The
[Firecrown forecast replay](FORECAST.md) uses the forecast's own 540
windowed Fourier bandpowers and covariance.

## Model and shared inputs

The model has five source bins and five lens bins, with 15 shear pairs,
25 galaxy–galaxy lensing pairs (ggl) and five clustering autos (gg). TATT
supplies EE and BB. The real-space transform uses EE+BB for ξ₊ and EE−BB
for ξ₋. The comparison uses linear galaxy bias, zero photo-z shifts,
shear calibration, magnification and point-mass amplitudes, and no baryonic
feedback. RSD enters gg only. Non-Limber gg and ggl are enabled, with
linear IA in the non-Limber ggl kernel and the additional TATT loop terms
projected in Limber.

The exporter captures the arrays passed to CoCoA's `set_cosmology`,
converts the h-dependent units to Mpc, and samples the initialized native
n(z) functions. CCL's `CosmologyCalculator` consumes the resulting
power, growth and background tables, including CoCoA's growth from CAMB
linear power at k = 0.05 Mpc⁻¹.
This shares the effective n(z) and its normalization across codes. The
saved archives are sufficient to run CCL without a new CoCoA export.
The n(z) sampling density is a convergence parameter. Exports also record
native lens-bin `zmean` values. The archived inputs predate that field,
so the driver reconstructs their means from the dense sampled n(z).

CoCoA's shear and gg point spectra come from its C++ wrappers. The pinned
LSST Y1 binding exposes the native ggl batch computation through the
loaded library's public `C_gs_tomo_ells` symbol, which the exporter calls
with ctypes. The export also includes separate Limber gg and ggl controls.

## Numerical settings

The CoCoA reference derives from the frozen `lsst_y1/tests` configuration.
The exporter verifies the frozen fixtures before running and enables
non-Limber gg and ggl with zero early-exit tolerances. The
`--accuracy high` export reads the harness's
`HIGH_ACCURACY_LIKELIHOOD` and `HIGH_ACCURACY_CAMB_EXTRA_ARGS`.
The [CosmoLike configuration](../../docs/COSMOLIKE_CONFIGURATION.md)
traces the implementation and configuration layers behind these choices.

| setting | frozen CoCoA | high-accuracy CoCoA |
|---|---:|---:|
| `integration_accuracy` | 3 | 10 |
| `accuracyboost` / `internal_accuracyboost` | 1 / 1 | 3 / 2 |
| `lmax` | 65000 | 200000 |
| `lmax_nonlimber` | 200 | 200 |
| `kmax_boltzmann` (Mpc⁻¹) | 5 | 40 |
| CAMB `AccuracyBoost` / `k_per_logint` / `kmax` | 1.05 / 15 / 7.5 | 2 / 50 / 50 |

For CCL, select `--profile baseline --settings matched.json` with the
settings path resolved from the working directory. The native-FKEM control
uses `baseline` alone. For the stronger joint refinement, use
`--profile refined --settings quadrature_strict.json`.
[Profiles](profiles.json) and the [matched overrides](matched.json) record
the adjustable values. Each output records the settings actually used.

| component | matched CCL setting |
|---|---|
| FKEM for gg and ggl | 2000 χ samples, default lower χ limit, `l_limber=198` |
| FKEM linear reference | per-lens-bin separable spectrum in both the exact term and the Limber subtraction |
| Lensing-kernel sampling | 1024 samples |
| Limber quadrature | adaptive `qag_quad`, Gauss–Kronrod rule 6 (61 points per interval), both relative tolerances 1e-5 |
| Fourier grid for real-space transforms | all integer multipoles 2–399, then 1500 log-spaced samples to 65000 converted to integers with duplicates removed |
| Real-space transform | PR #1296's full-sky Legendre bin average using both θ edges, `N_ELL_CORR=15000`, `ELL_MAX_CORR=65000` |
| TATT / FAST-PT | 160 k samples per decade over log₁₀k = [−5, 2.3], 301 redshift samples through z = 6 for these inputs, extrapolation [−6, 3], padding 1, `P_window=[0.2, 0.2]`, `C_window=0.65` |

CoCoA's Fourier correction is active for integer ℓ ≤ 198 at a cap of 200.
CCL uses that boundary for both gg and ggl. The real-space score independently
tests the production vector across the hand-off. CCL transforms pairs with
retained θ bins and stops on any nonfinite retained entry.

## Reproduce and score an accuracy run

Use the [installation guide](../../docs/INSTALLATION.md) for the adjacent
CoCoA installation and pinned CCL build. Start in
`code_comparison/cocoa/Cocoa` with CoCoA's Conda environment active, and
source its activation script. The exporter checks that the compiled
LSST Y1 module came from this checkout.

```bash
source start_cocoa.sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
BENCH=../../CCL-benchmark/cocoa_comparison/accuracy
OUT="$BENCH/results/reproduction"
bash "$BENCH/run_cocoa_exports.sh" "$OUT" fid
```

For each point the script exports frozen and high-accuracy CFASTPT, plus
frozen Python FAST-PT with the test harness's default and doubled PT
boosts. The full set of point arguments is
`fid omm_lo omm_hi ns_lo ns_hi tatt_stress`. The timing matrix uses the
first five, with Ωₘ = 0.25 or 0.35 and nₛ = 0.92 or 1.01 at the four
nonfiducial points. The TATT stress point uses A₁ = 0.7, η₁ = −1.7,
A₂ = −1.36, η₂ = −2.5 and bTA = 1. The test fiducial uses A₂ = bTA = 0.05.

For a single CoCoA export from that shell:

```bash
python "$BENCH/export_cocoa.py" "$OUT/cocoa_fid_frozen_cfastpt.npz" \
  --accuracy frozen --pt cfastpt
```

From `code_comparison/CCL-benchmark` in a separate CCL shell, run the
matched calculation and score the result against high-accuracy CoCoA:

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
BENCH=cocoa_comparison/accuracy
OUT="$BENCH/results/reproduction"
.local/bin/python "$BENCH/ccl_model.py" "$OUT/cocoa_fid_high_cfastpt.npz" \
  --profile baseline --settings "$BENCH/matched.json" --space both \
  --output "$OUT/ccl_fid_matched.npz"
.local/bin/python "$BENCH/score.py" \
  "$OUT/cocoa_fid_high_cfastpt.npz" "$OUT/ccl_fid_matched.npz" \
  --output "$OUT/score_fid_matched.json" --require-pass
```

To run the baseline-to-refined scans, the matched joint refinement, and
the CoCoA accuracy and PT comparisons on these exports:

```bash
bash "$BENCH/run_ccl_accuracy.sh" "$OUT" fid
```

For a Fourier-only calculation, use `--space fourier` and optionally pass
`--ell-file` with a one-column, strictly increasing multipole grid.
This produces point spectra. Window contraction is implemented in the
[forecast replay](FORECAST.md).

The score is the quadratic of the difference between the two theory vectors,

$$\Delta\chi^2 = (d_{\rm CCL}-d_{\rm CoCoA})^{\mathsf T}
C_{\rm M1}^{-1}(d_{\rm CCL}-d_{\rm CoCoA}).$$

Both vectors use the same fixed M1 mask and precision. Per-probe entries
zero the residuals of other probes. Cross-probe covariance terms make
the full statistic nonadditive. Fourier reports give residual norms on the
common ell domain. A score below 0.2 passes for the evaluated point.
The [saved checks](../../archive/cocoa_comparison/accuracy/results/20261126/README.md#real-space-accuracy) include
the matched CCL refinement, frozen-to-high CoCoA comparison, other
cosmologies and the TATT stress point. Their scope is the tested points.

## The FKEM anchor and the non-Limber residual

Both codes use a separable linear reference in the low-ℓ projection.
For the CoCoA reference of lens bin i, write

$$
P_{\mathrm{sep},i}(k,a)=D^2(a)\,
\frac{P_{\mathrm{lin}}(k,a_{p,i})}{D^2(a_{p,i})},
\qquad a_{p,i}=[1+\bar z_{\mathrm{lens},i}]^{-1},\quad D(1)=1.
$$

The anchor is the mean of the fiducial lens n(z), which is unshifted
and unstretched in this benchmark. The approximation is exact there,
so for scale-dependent growth the bin-centered choice
limits the redshift extrapolation across the bin. With exactly separable
growth the anchor cancels algebraically. CoCoA uses the same reference
in the two linear terms of the split,

$$
C_\ell \simeq C_{\ell,\mathrm{exact}}[P_{\mathrm{sep},i}]
+ C_{\ell,\mathrm{Limber}}[P_{\mathrm{NL}}]
- C_{\ell,\mathrm{Limber}}[P_{\mathrm{sep},i}].
$$

The pinned CCL FKEM evaluates the linear power at a = 1 in the exact
term and uses the full input linear table in the Limber subtraction.
For scale-dependent growth this inconsistent split adds
`C_Limber[D²(a) P_lin(k,1)] − C_Limber[P_lin(k,a)]`, independently
of FFTLog convergence. It cancels for exactly separable growth.

The matched setting `linear_reference="lens_pivot"` supplies a per-bin
`Pk2D` to CCL's public `p_of_k_a_lin`. At a = 1 the table returns
Pₗᵢₙ(k,aₚ)/D(aₚ)², and the same table gives the separable Limber subtraction.
The nonlinear spectrum and FAST-PT's physical z = 0 linear input remain
the shared CAMB spectra. This treatment applies to both gg and ggl.
When supplying custom linear power for this CCL revision, pass both
power arguments as `Pk2D` objects. The driver raises an error on CCL's
mixed-type fallback warning.

The fixed-quadrature control holds kernel sampling at 1024 and the adaptive
rule at 6. The fractional residuals at ℓ = 20 are CCL / high-accuracy CoCoA − 1.

| CCL reference | gg, lens 1 auto | ggl, lens 1 × source 5 |
|---|---:|---:|
| Native FKEM, exact z = 0 / full-table subtraction | +0.0332275% | +0.0398276% |
| Consistent separable z = 0 | −0.0009157% | +0.0053366% |
| Consistent lens-bin anchor | −0.0008419% | +0.0054222% |

The consistent subtraction accounts for most of the change in these two
examples. The additional change from moving the anchor is small at this
multipole. The CCL-only identity check measures the inconsistent term
directly at fixed z = 0 with the same FFTLog grid and tracers.

The isolated reference change at 2000 χ samples, 256 kernel samples and
the baseline quadrature settings gives these residuals:

| pair | ℓ | native FKEM | matched separable reference |
|---|---:|---:|---:|
| gg, lens 1 auto | 20 | +0.0332278% | −0.0008416% |
| gg, lens 1 auto | 198 | −0.0142147% | +0.0000917% |
| ggl, lens 1 × source 5 | 20 | +0.0311820% | −0.0032205% |
| ggl, lens 1 × source 5 | 198 | −0.0163130% | −0.0020624% |

Changing the reference suppresses the coherent residual at fixed χ
sampling. Kernel sampling and quadrature still shift the smaller
remaining ggl residual. The matched preset uses independent convergence
controls for those settings. [CoCoA pivot and consistent split](https://github.com/SBU-COSMOLIKE/cocoa-cosmolike-core/blob/75238a28f964c2e892f037c874e895dc6bd2cfcf/cosmolike/cosmo2D.c#L10354) · [CCL FKEM at the pinned PR](https://github.com/LSSTDESC/CCL/blob/647ad4a401f646dec13cebcf32dd0b4d2164eb6b/pyccl/nonlimber/_nonlimber_FKEM.py).

## Quadrature controls

CoCoA's pinned gg auto batch uses a fixed Gauss–Legendre order per panel.
The base order is 128 at integration level 0, 256 at level 1, 1024 at
frozen level 3 and 8192 at high level 10. The benchmark's gg multiplier
is 1.0, so the frozen and high runs use those base orders. The `zmean`
integral uses its own refinement rule. CCL's 61-point adaptive rule
counts nodes per interval. See the
[CosmoLike configuration](../../docs/COSMOLIKE_CONFIGURATION.md) for the
angular quadrature and growth settings in the pinned source.

The scan tightens both CCL tolerances to 1e-7, and independently tests
Limber spline integration at χ spacing 1 Mpc and log-k spacing 0.005.
The fine spline control uses 0.25 Mpc and 0.00125. FKEM's internal Limber
terms use `qag_quad` even when the outer Limber method is `spline` in
this revision.

| sampled control | largest per-pair relative L2 change, ggl | gg |
|---|---:|---:|
| Tighter adaptive tolerance | 3.36e-7 | 2.59e-7 |
| Fine spline | 3.36e-7 | 2.56e-7 |

A nearly zero BB cross-bin tail has a larger fractional residual.
Across BB, the largest absolute change is 5.53e-8 times the largest
BB signal in the fine spline control. The full real-space refinement
also checks the covariance-weighted impact.
[Quadrature arrays and settings](../../archive/cocoa_comparison/accuracy/results/20261126/quadrature_scan/scan.json) ·
[Convergence summary](../../archive/cocoa_comparison/accuracy/results/20261126/quadrature_scan/convergence_summary.json).

From the benchmark root in the same CCL shell:

```bash
INPUT="$OUT/cocoa_fid_high_cfastpt.npz"
.local/bin/python "$BENCH/reproduce_fkem_split.py" "$INPUT" \
  --output "$OUT/reproduce_fkem_split.json"
.local/bin/python "$BENCH/scan_nonlimber.py" "$INPUT" --output "$OUT/nonlimber_scan"
.local/bin/python "$BENCH/scan_quadrature.py" "$INPUT" --output "$OUT/quadrature_scan"
.local/bin/python "$BENCH/summarize_quadrature.py" "$OUT/quadrature_scan"
```

## Reproduce the five-evaluation timing matrix

The recorded [timing matrix](../../archive/cocoa_comparison/accuracy/results/20261126/timing_quiet_five/summary.md)
uses exactly **five distinct cosmologies after two warm-ups** for every
row at 1, 4 and 8 OpenMP threads, with BLAS fixed at 1. CCL's Fourier
stage and real-space total come from the same `--space both` evaluation.
CoCoA's Fourier workload uses the same full point grid for all 45 pairs
and 15 BB spectra. Its real-space row uses the production prediction with
the frozen settings, whose convergence is checked against high accuracy.

The inclusive timers cover cosmology/tracer preparation from precomputed
inputs, FAST-PT or CFASTPT, projection and, for real-space rows, the
transforms. Each CCL evaluation constructs a new `CosmologyCalculator`,
tracers and `EulerianPTCalculator`. CoCoA's native prediction timer
includes CFASTPT. For Python FAST-PT it adds the separate Cobaya
`fastpt` theory timer to the prediction timer. CAMB generation, the
likelihood quadratic, disk I/O and imports are outside these timers.
The timing callbacks can be checked with `time_cocoa.py --validate-only`.
[Saved callback validation](../../archive/cocoa_comparison/accuracy/results/20261126/README.md#files-and-provenance).

Reserve an idle machine and start in the active `code_comparison/cocoa/Cocoa`
shell. Use the five frozen CFASTPT files from the [export step](#reproduce-and-score-an-accuracy-run),
or set `OUT="$BENCH/../../archive/cocoa_comparison/accuracy/results/20261126"` to use the saved exports.

```bash
BENCH=../../CCL-benchmark/cocoa_comparison/accuracy
OUT="$BENCH/results/reproduction"
TIMING_OUT="$BENCH/results/reproduction/timing"
python "$BENCH/run_reserved_window.py" "$TIMING_OUT" \
  "$OUT/cocoa_fid_frozen_cfastpt.npz" \
  "$OUT/cocoa_omm_lo_frozen_cfastpt.npz" \
  "$OUT/cocoa_omm_hi_frozen_cfastpt.npz" \
  "$OUT/cocoa_ns_lo_frozen_cfastpt.npz" \
  "$OUT/cocoa_ns_hi_frozen_cfastpt.npz" --seconds 1800
python "$BENCH/summarize_reserved_window.py" "$TIMING_OUT"
python "$BENCH/score_timed_vectors.py" "$TIMING_OUT"
```

The runner uses the matched fiducial spectrum in the archive to set the
Fourier grid. It launches one process per engine, space and thread
configuration, using one combined space for CCL. If the reserved window
runs out, repeat with `--resume` and the same inputs and output directory
to skip complete five-evaluation jobs. The summary checks actual OpenMP
counts and vector consistency across thread counts, and reports means,
medians, ranges and speedups. Look for `completed_matrix: true` in
`summary.json` for all 18 timing rows. The score script uses the actual
timed CCL and CoCoA+CFASTPT real-space vectors. The largest score in the
recorded matrix was 0.00622544.
[Timing reports](../../archive/cocoa_comparison/accuracy/results/20261126/timing_quiet_five/summary.json) ·
[Timed-vector scores](../../archive/cocoa_comparison/accuracy/results/20261126/timing_quiet_five/accuracy_timed_vectors.json).

For exploratory runs, `run_timing_matrix.sh` defaults to three passes
over the supplied points after two warm-ups. Use the five-point reserved
runner above for the protocol used in the archive. Accuracy-only wall
times are diagnostics.

## Regenerate plots from saved vectors

From `code_comparison/CCL-benchmark`:

```bash
BENCH=cocoa_comparison/accuracy
OUT="$BENCH/../../archive/cocoa_comparison/accuracy/results/20261126"
.local/bin/python "$BENCH/plot_results.py" \
  "$OUT/cocoa_fid_high_cfastpt.npz" "$OUT/ccl_fid_matched_high_inputs.npz" \
  --output "$OUT/figures/fid_matched_high"
.local/bin/python "$BENCH/plot_nonlimber_fix.py" \
  "$OUT/cocoa_fid_high_cfastpt.npz" "$OUT/ccl_fid_baseline_high_inputs.npz" \
  "$OUT/ccl_fid_matched_high_inputs.npz" \
  --output "$OUT/figures/nonlimber_before_after.png"
.local/bin/python "$BENCH/plot_timing.py" "$OUT/timing_quiet_five"
```

The first command writes `.fourier.png` and `.real.png`. The
non-Limber figure includes a magnified view of the remaining residual.
The archive guide documents the [vector layout and metadata](../../archive/cocoa_comparison/accuracy/results/20261126/README.md#files-and-provenance).
