# Firecrown tester and benchmark TATT comparison

The replay evaluates the specific Firecrown tester factory and the matched
CCL and CoCoA TATT models on the same **540 Fourier bandpowers**. The
forecast SACC supplies 20 windows for each of 15 shear EE pairs, seven
galaxy–shear pairs and five clustering autos, together with the ordering,
n(z) and covariance. The [LSST Y1 full-grid benchmark](README.md) uses a
different observable and its own M1 mask and covariance.

Both the tester and the benchmark TATT implementation use CCL. The tester
is the factory in `LSSTDESC/firecrown_3x2pt_forecast` at the pinned revision;
its choices do not establish CCL’s recommended defaults. This comparison
does not assess CCL’s recommendations or isolate CCL’s numerical error.

## Fiducial model differences and numerical agreement

The statistic is the quadratic of the difference of two predicted bandpower
vectors under the forecast covariance,

$$\Delta\chi^2=(d_1-d_2)^{\mathsf T} C_{\rm forecast}^{-1}(d_1-d_2).$$

| model comparison | Δχ² |
|---|---:|
| Firecrown tester (as configured) vs high-accuracy CoCoA TATT | 535.787902 |
| Benchmark CCL TATT vs high-accuracy CoCoA TATT | 0.0324528 |
| Firecrown tester (as configured) vs benchmark CCL TATT | 529.095853 |
| Frozen vs high-accuracy CoCoA TATT | 0.0221810 |
| Benchmark CCL TATT vs frozen CoCoA TATT | 0.00138826 |

The tester-to-TATT differences combine changes in IA, matter power,
projection and other model conventions. Their scope is the evaluated
fiducial under the forecast covariance. The matched CCL–CoCoA TATT
comparisons pass the 0.2 target at the fiducial, and the actual timed
CCL vectors also pass against the corresponding frozen CoCoA vectors
at all five cosmologies and three thread counts.
[Saved vectors and checks](../../archive/cocoa_comparison/accuracy/results/20261126/forecast/summary.json).

## Forecast and reference models

The tester factory uses NLA, Eisenstein–Hu plus halofit, and all-Limber
gg and ggl. In Firecrown 1.16.2, `TwoPoint.int_options=None` reaches the
theory object and becomes empty keyword arguments for `ccl.angular_cl`.
The pinned `angular_cl` API default is `l_limber=-1`, so the tester’s RSD tracers
are projected in Limber. The source audit records URLs and SHA256
hashes. This documents how that factory reaches the API default; it does
not establish a recommended production configuration. The local replay
uses the tester factory itself.
[Forecast factory](https://github.com/LSSTDESC/firecrown_3x2pt_forecast/blob/5df4c7ba27ea524e55c494f2010dd269b1ba5ca0/forecast_3x2pt.py) ·
[Source audit](../../archive/cocoa_comparison/accuracy/results/20261126/audit_firecrown.json).

### Matching the forecast inputs

The TATT models match the forecast's cosmological parameters and σ₈,
redshift distributions, lens biases, zero photo-z shifts and leading IA
term. Firecrown's `mag_bias=0` is the slope s, which gives a
magnification coefficient of 5s−2 = −2. The CoCoA mapping sets
`LSST_BMAG_i=-2`. CoCoA treats the SACC redshifts as centers with linear
interpolation and exports the initialized native effective n(z), native
lens-bin means and CAMB power, growth and background tables to CCL.

The CoCoA A₁ amplitude is `CCL_IA_normalization / 0.01389` =
0.999051934, and η₁ = 0, matching the forecast's IA amplitude of one.
The TATT reference adds the golden-test choices A₂ = 0.05, bTA = 0.05,
η₂ = −1.51541, with IA pivot 1+z = 1.62. The original includes RSD in
gg and ggl. The TATT calculations use CoCoA's convention of RSD in gg
only and non-Limber projection for both gg and ggl.

CCL uses `baseline` with [matched overrides](matched.json). CoCoA's
high-accuracy reference uses the LSST Y1 harness's integration level 10,
boosts 3/2, CAMB `AccuracyBoost=2`, `k_per_logint=50`, a CAMB
`kmax=50` and `kmax_boltzmann=40`. Its frozen timing configuration uses
level 3 and boosts 1/1. Both CoCoA configurations set the non-Limber
early-exit tolerances to zero. [Numerical settings](README.md#numerical-settings) ·
[CosmoLike configuration](../../docs/COSMOLIKE_CONFIGURATION.md).

## Recorded timing and scope

The benchmark ran on an Apple M2 Pro with BLAS set to one thread.
Each row gives mean seconds per model over **five distinct cosmologies
after two warm-ups**. The points are the fiducial, $\Omega_c$ ±0.005 and
σ₈ ±0.005.

| calculation | 1 OpenMP thread | 4 threads | 8 threads |
|---|---:|---:|---:|
| Firecrown tester (as configured) | 1.35880 | 0.46681 | 0.32062 |
| Benchmark CCL TATT + Python FAST-PT | 36.12686 | 15.31081 | 11.89604 |
| Frozen CoCoA + CFASTPT prediction | 2.99310 | 0.92383 | 0.60500 |
| Frozen CoCoA + CFASTPT including CAMB | 4.76588 | 1.62961 | 1.13063 |

- **Firecrown** measures EH/halofit preparation and the original
  likelihood, including the quadratic. This model has no FAST-PT
  calculation.
- **CCL TATT** measures cosmology construction from supplied CAMB
  tables, tracer setup, Python FAST-PT, projection and window
  contraction. CAMB generation and the likelihood quadratic are outside
  the timer.
- **CoCoA TATT** measures the native prediction with CFASTPT,
  projection, window contraction and the likelihood quadratic. The
  report also measures elapsed time including CAMB. The initial
  σ₈-to-Aₛ calibration is outside both measures.

The original keeps Firecrown's logarithmic interpolation grid. The
TATT presets evaluate each integer ℓ from 20 to 2000 that contributes
to the windows. Both TATT implementations also compute BB. CoCoA
computes all 25 ggl pairs internally, then selects the forecast's
seven. The saved outputs therefore share the same 540 EE, gg and ggl
bandpowers while the work inside the timers differs. The table measures
these specific presets. The forecast repository's published 0.95 s
one-thread figure describes its posted measurement.
[Posted forecast timing](https://github.com/LSSTDESC/firecrown_3x2pt_forecast/blob/5df4c7ba27ea524e55c494f2010dd269b1ba5ca0/RESULTS.md) ·
[Recorded timing samples](../../archive/cocoa_comparison/accuracy/results/20261126/forecast/summary.json).

## Reproduce the forecast comparison

Use CCL PR #1296 at `647ad4a401f646dec13cebcf32dd0b4d2164eb6b`,
the adjacent compiled `code_comparison/cocoa/Cocoa` and the adjacent
`code_comparison/firecrown_3x2pt_forecast` at
`5df4c7ba27ea524e55c494f2010dd269b1ba5ca0`.
The recorded Firecrown 1.16.2 replay recovers the saved noiseless
forecast vector to Δχ² = 7.61e-6. Each replay report records the SACC
and factory hashes. Use a reserved quiet machine and run the timing
processes serially. [Build instructions](../../docs/INSTALLATION.md).

From `code_comparison/CCL-benchmark` in the CCL environment, set up
Firecrown and replay the original:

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

The setup script installs Firecrown into `work/forecast_env`. It omits
unused eager cluster imports and an unused NumCosmo n(z) generator
import from that isolated environment. It records the installed
package list and the import-only diffs alongside the saved benchmark
results. [Recorded import patches](../../archive/cocoa_comparison/accuracy/results/20261126/README.md#forecast-bandpowers).

From `code_comparison/cocoa/Cocoa` in its active Conda environment,
source `start_cocoa.sh` before exporting the reference and timed points:

```bash
source start_cocoa.sh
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

Return to the separate CCL shell in `code_comparison/CCL-benchmark`.
Run matched CCL on the CoCoA tables and validate the comparison:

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

The summary checks the positive-definite covariance, exactly five measured
evaluations, thread configuration, agreement across thread counts and
the TATT accuracy target. It writes `summary.json`, `summary.md` and
`comparison.png`. Imports, disk I/O and writing archived predictions are
outside the timers. The high-accuracy CoCoA export is an accuracy-only run.
