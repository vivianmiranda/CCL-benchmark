# Original forecast versus the accurate calculation

This comparison uses the original forecast's **540 Fourier bandpowers**:
15 shear EE, 7 galaxy–shear and 5 clustering spectra, each with 20 windows.
The windows, ordering, redshift distributions and covariance come directly
from `forecast_3x2pt_srd_y1.sacc`. It does not apply the real-space LSST Y1
mask or covariance to this Fourier vector.

The result is the complete model difference, with no effect decomposition:

$$\Delta\chi^2=(d_1-d_2)^T C_{\rm forecast}^{-1}(d_1-d_2).$$

The original factory uses NLA, all-Limber projection, and Eisenstein–Hu
plus halofit. The accurate CCL calculation uses CAMB tables, TATT,
non-Limber gg and ggl, and the validated `baseline` + `matched.json`
numerical settings. CoCoA's stricter `lsst_y1/tests` configuration supplies
the reference. The original forecast differs from that reference by
**535.787902**; accurate CCL differs by **0.0324528**. Directly comparing
original and accurate CCL gives **529.095853**. These are fiducial results.
The large difference is a full modeling difference, not an isolated CCL
integration error or a general bound over the parameter prior.

[Measured timing and accuracy table](results/20261126/forecast/summary.md) ·
[Individual measurements and checks](results/20261126/forecast/summary.json).

## Timing definition

All runs use this same M2 Pro, 1/4/8 OpenMP threads, and one BLAS thread.
Each average contains five distinct cosmologies after two untimed warm-ups:
fiducial, Omega_c ±0.005, and sigma8 ±0.005. Inputs, output vectors and each
individual elapsed time are saved in `results/20261126/forecast/`.

- Original: the actual Firecrown factory, including EH/halofit preparation
  and the likelihood quadratic. It has no FAST-PT step.
- Accurate CCL: loading supplied CAMB tables into `CosmologyCalculator`,
  tracers, FAST-PT, all selected spectra and the original bandpower windows.
  CAMB generation and the likelihood quadratic are excluded.
- CoCoA: native projection, CFASTPT, windows and likelihood quadratic.
  Reports also retain a separate full elapsed time including CAMB. The
  initial sigma8-to-As calibration is outside the measurements.

These are prediction timings with the stated boundaries; the accurate CCL
row is not a CAMB-inclusive end-to-end forecast runtime. The native CoCoA
binding computes 25 ggl pairs internally before selecting the original 7;
this extra work is included. Both accurate implementations also compute
the TATT BB spectra. The output compared in all cases is the same 540 EE,
gg and ggl bandpowers. Numerical sampling is allowed to differ.
The accurate preset directly evaluates every active integer multipole from
20 to 2000 before applying the windows; the original retains Firecrown's
logarithmic interpolation grid. These timings describe the validated
presets, not a minimum achievable CCL runtime at the 0.2 accuracy threshold.

The native CoCoA reference averages **2.99310 / 0.92383 / 0.60500 s** at
1/4/8 threads, including CFASTPT. Including its CAMB call gives
**4.76588 / 1.62961 / 1.13063 s**. These use the same five cosmologies and
windows. Individual measurements are in `cocoa_good_*/report.json`.

## Matching the forecast inputs

The forecast's cosmology, sigma8, n(z), lens biases, zero photo-z shifts,
and leading IA term are matched. Original `mag_bias=0` is a number-count
slope: its magnification coefficient is **5s−2 = −2**, not zero. The CoCoA
mapping therefore sets all `LSST_BMAG_i=-2`. SACC redshifts are treated as
sample centers with linear interpolation. Native effective n(z), bin means,
growth, background and power tables are exported for CCL.

The leading CoCoA A1 is `CCL_IA_normalization / 0.01389` = 0.999051934,
with eta1=0, matching the forecast's IA amplitude of one. The original NLA
model does not specify the extra TATT parameters. For this requested TATT
comparison we use the golden-test values **A2=0.05, bTA=0.05,
eta2=−1.51541**, with the CoCoA pivot 1+z=1.62. These are an explicit
reference-model choice. RSD enters gg and ggl in the original factory;
the accurate model follows CoCoA's convention of RSD in gg only.

The frozen CoCoA timing preset differs from its high-accuracy reference by
**0.0221810**, and accurate CCL differs from frozen CoCoA by **0.00138826**,
both under this forecast covariance. The high reference uses the actual
test-harness settings (integration level 10, boosts 3/2, CAMB AccuracyBoost
2 and k_per_logint 50). The timing preset uses integration level 3 and
boosts 1/1. Both include non-Limber gg and ggl with zero early-exit tolerances.

## Reproduce

Use the adjacent compiled `code_comparison/cocoa/Cocoa`, CCL PR #1296
commit `647ad4a401f646dec13cebcf32dd0b4d2164eb6b`, and forecast checkout
`5df4c7ba27ea524e55c494f2010dd269b1ba5ca0`. The original is replayed with
Firecrown 1.16.2; its saved noiseless vector is recovered to Δχ²=7.61e-6.
The source SACC and factory hashes are recorded in each original report.

From `code_comparison/CCL-benchmark`:

```bash
bash cocoa_comparison/accuracy/setup_forecast_env.sh
BENCH=cocoa_comparison/accuracy
OUT="$BENCH/results/forecast_reproduction"
mkdir -p "$OUT"
for threads in 1 4 8; do
  OMP_NUM_THREADS=$threads OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    work/forecast_env/bin/python "$BENCH/original_forecast.py" \
    --output "$OUT/original_$threads.npz"
done
```

The isolated environment has two documented import-only adjustments:
unused cluster likelihood imports and an unused NumCosmo n(z) generator
import are omitted to avoid requiring their unrelated dependencies.
`prepare_firecrown_imports.py` saves the exact diffs. The forecast factory,
two-point implementations and scientific settings are unchanged.

In an activated adjacent CoCoA shell, after sourcing `start_cocoa.sh`:

```bash
BENCH=../../CCL-benchmark/cocoa_comparison/accuracy
OUT="$BENCH/results/forecast_reproduction"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMPI_MCA_btl=self
OMP_NUM_THREADS=1 python "$BENCH/forecast_cocoa.py" "$OUT/original_1.npz" \
  --accuracy high --output "$OUT/cocoa_high"
for threads in 1 4 8; do
  OMP_NUM_THREADS=$threads python "$BENCH/forecast_cocoa.py" \
    "$OUT/original_1.npz" --accuracy frozen --timing \
    --output "$OUT/cocoa_good_$threads"
done
```

Back in `CCL-benchmark`, using its CCL environment:

```bash
BENCH=cocoa_comparison/accuracy
OUT="$BENCH/results/forecast_reproduction"
for threads in 1 4 8; do
  OMP_NUM_THREADS=$threads OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    .local/bin/python "$BENCH/forecast_ccl.py" "$OUT/original_1.npz" \
    "$OUT/cocoa_good_1" --timing --output "$OUT/ccl_good_$threads.npz"
done
OPENBLAS_NUM_THREADS=1 .local/bin/python "$BENCH/summarize_forecast.py" "$OUT"
```

Run timing processes sequentially on a reserved quiet machine. Imports,
disk I/O and exporting the predictions are outside each timer. Accuracy-only
runs without `--timing` are not performance results. The summary validates
five measured evaluations, OpenMP settings, cross-thread vectors, covariance
positive definiteness and the accuracy threshold before writing its tables.
