# Limber quadrature on two October inputs

The current CCL build at PR #1296 (`647ad4a`) reproduced false convergence with
the 41-point QAG default. The 61-point QAG rule and `1e-5` relative tolerance
used in the [November benchmark](../../../../../../../docs/archive/2026-11.md#numerical-settings)
resolved both selected overlaps. Both tests use the original multipole
ℓ = 355.655882 and lens bins 4 × 5, with nonlinear power and density-only
tracers. The input families are the frozen PR #1313 distributions and the
October stress case that adds a 15% shared Gaussian population centered at
z = 0.9408667013 with σ_z = 0.003. These two cases were selected for their
archived failures. See the [October diagnosis](../../../../../../docs/archive/2026-10.md#ccl_qag).

| Input | CCL independent CQUAD reference | 41-point QAG, `1e-4` | 61-point QAG, `1e-5` | CCL spline at default sampling |
|---|---:|---:|---:|---:|
| Frozen PR #1313 | 3.3653154701 × 10⁻⁷ | −4.02246% | +0.00093664% | −0.00128723% |
| σ_z = 0.003 stress input | 1.2816116359 × 10⁻⁶ | −78.75055% | +0.00001316% | −80.78402% |

Errors are signed percentages relative to the positive CQUAD value for the
same input. The native QAG calls returned finite spectra without warnings.
Direct replay through the linked GSL 2.7 library reproduced the native values
and returned status 0 in both cases, after 41 evaluations with the 41-point
rule. The 61-point rule took 305 and 2,989 evaluations, respectively. CQUAD
uses the same CCL kernel and power evaluators at `1e-7` relative tolerance
over the full native integration interval. For the frozen case, the whole
interval and four equal subintervals agree to 5.90 × 10⁻¹⁰ fractionally.
For the stress case, subdividing at additional points around the Gaussian
agrees to 5.32 × 10⁻¹¹, and doubling the supplied redshift samples to 40,001
changes the reference by 1.88 × 10⁻⁷ fractionally. The CCL results save the
value and GSL return status for each reference segment.
[Frozen CCL outputs](original_ccl.json) · [Stress CCL outputs](narrow_ccl.json).

## CoCoA covariance spectra

CosmoLike core `75238a2` evaluates all 15 density-only Limber gg pairs on
seven fixed scale-factor panels. Across the quadrature ladder, the redshift
and power tables stay fixed. `integration_accuracy` selects the corresponding
Gauss–Legendre order through the current covariance accuracy profile.

| Nodes per panel | Frozen 4 × 5 | Frozen max across 15 pairs | Stress 4 × 5 | Stress max across 15 pairs |
|---:|---:|---:|---:|---:|
| 96 | −0.001605% | 0.006948% | −0.520370% | 0.705199% |
| 128 | −0.001561% | 0.001561% | −0.015500% | 0.018446% |
| 256 | −0.000012% | 0.000031% | −0.001525% | 0.002369% |
| 512 | −0.000003% | 0.000009% | −0.000251% | 0.000334% |
| 1024 | −0.0000002% | 0.0000006% | −0.0000096% | 0.0000105% |
| 2048 | +0.00000002% | 0.00000010% | +0.00000027% | 0.00000344% |

Each percentage uses the same CoCoA spectrum at 4096 nodes per panel as
its denominator. With the 0.01% tolerance used in October, all 15 frozen
pairs pass at 96 nodes, while the stress input needs 256 nodes for all 15
pairs to pass. The refined CoCoA 4 × 5 value differs from CCL CQUAD by
+0.058377% for the frozen input and −0.017612% for the stress input. These
cross-code offsets also include the respective kernel and table interpolation
conventions. The native call exports spectra used by the covariance module.
[Frozen CoCoA outputs](original_cocoa.json) · [Stress CoCoA outputs](narrow_cocoa.json).

## CoCoA ordinary gg batch

The ordinary Limber gg batch returns five auto-spectra with RSD and uses
its own quadrature. The per-probe factor `integration_accuracy_gg` scales
the base order selected by the level. The table compares each setting with
the level-10, multiplier-2 evaluation of the same auto-spectra. All five
stress denominators are between 1.40 × 10⁻⁶ and 1.72 × 10⁻⁶.

| Integration level | gg multiplier | Nodes per panel | Frozen max change | Stress max change |
|---:|---:|---:|---:|---:|
| 0 | 1 | 128 | 0.017770% | 61.87305% |
| 0 | 2 | 256 | 0.013800% | 37.57478% |
| 0 | 4 | 512 | 0.016599% | 33.31668% |
| 3 | 1 | 1024 | 0.001461% | 0.73025% |
| 10 | 1 | 8192 | 0.000001% | 0.002374% |
| 10 | 2 | 16384 | Reference | Reference |

## Reproduction

From the benchmark root, choose a fresh output folder. The runner verifies
the archived input hashes, the native OpenMP thread count, and the compiled
binary locations. CoCoA ingests the CCL/CAMB background, growth, and power
tables, with the archived refinement to 11,993 wavenumber nodes. The JSON
records contain all 15 CCL and covariance-owned CoCoA spectra per setting,
the five ordinary gg auto-spectra per setting, the shared-table hashes, and
the exact Python and native binary provenance. The CCL stage recreates the
shared tables used by the CoCoA stage.
[Frozen CCL/CAMB tables](shared/known.npz) · [Stress CCL/CAMB tables](shared/fixed_ppf.npz).

```bash
benchmark=$PWD
run="$benchmark/cocoa_comparison/accuracy/results/reproduction/october_refresh/limber"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export MPLCONFIGDIR="$benchmark/work/october_refresh/limber/matplotlib"
script=cocoa_comparison/accuracy/october_refresh/limber_refresh.py

for scenario in original narrow; do
  .local/bin/python "$script" ccl --case "$scenario" \
    --output "$run" --shared-directory "$run" || exit
done

conda activate cocoapy311 || exit
cd ../cocoa/Cocoa && source start_cocoa.sh && cd "$benchmark" || exit
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1

for scenario in original narrow; do
  python "$script" cocoa --case "$scenario" \
    --output "$run" --shared-directory "$run" || exit
done
```
