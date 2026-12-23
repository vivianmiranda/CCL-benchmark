# Reproduce the October accuracy refresh

This guide reproduces the fixed-point LSST Y1 and Roman-Real comparisons
with the current compiled CoCoA and CCL PR #1296. The separate [LSST Y1
benchmark guide](../README.md) describes the performance presets and timing
runs. [Refresh results](../../../archive/cocoa_comparison/accuracy/results/20261126/october_refresh/README.md) ·
[Archived October study](../../../docs/archive/2026-10.md).

## Environments and builds

Use the CoCoA installation at `../cocoa/Cocoa` relative to the
`CCL-benchmark` root. Build both the LSST Y1 and Roman-Real interfaces
there, and activate its Python 3.11 Conda base (`cocoapy311` in the
recorded run). Run the CCL stages with the benchmark's private
`.local/bin/python` in a shell without `start_cocoa.sh` active. Both
CCL drivers check the revision and the bin-averaging API. The native
exporters check the compiled interface and CAMB paths and verify the
frozen fixtures. [Environment setup](../../../docs/INSTALLATION.md).

| Component | Recorded source revision |
|---|---|
| CoCoA | `8503fe7a9d132e11c05b7e0713eaa37503a4700c` |
| CosmoLike core | `75238a28f964c2e892f037c874e895dc6bd2cfcf` |
| LSST Y1 | `bbdd2117aa131d3dfc308b17eadb9ef248028ad2` |
| Roman-Real | `f23a108b6ad3e8980cc36946eeff20d788ac0076` |
| CAMB | `6c978c716e163157c95191ee1c089e8b36c8adb9` |
| CCL PR #1296 | `647ad4a401f646dec13cebcf32dd0b4d2164eb6b` |

| Native binary | Recorded SHA-256 |
|---|---|
| LSST Y1 interface | `acec0eaf6cb7639b5adb89871e8c5e45f2a1d05054143311e91c388b4ec6e9ec` |
| Roman-Real interface | `d0f10410451b1651e9ccaa751739410bf1a626e383b9959a3ff9fd8d85f4a5e0` |
| CAMB `camblib.so` | `1d91ca915600e9ff9e72d20e6946c412853400309b1e4346163dac93cf242200` |

## Parameter points and masks

Both surveys run each IA prescription at $w=-1$ and $w=-0.9$, with
$w_a=0$, $H_0=67.32$, $\Omega_m=0.3$, $\Omega_b=0.04$,
$n_s=0.96605$, $A_s=2.1\times 10^{-9}$, and $m_\nu=0.06$ eV.
They use the project fiducial linear biases and neutral photo-z shifts,
shear calibration, magnification, point masses, and baryonic feedback.
CCL reads the power, background, growth and effective n(z) exported from
each native CoCoA evaluation. CoCoA measures growth at
$k=0.05\;\mathrm{Mpc}^{-1}$.

| IA prescription | $A_1$ | $\eta_1$ | $A_2$ | $\eta_2$ | $b_{\rm TA}$ |
|---|---:|---:|---:|---:|---:|
| LSST Y1 NLA | 0.606102 | −1.51541 | 0 | — | 0 |
| Roman-Real NLA | 0.6 | −1.5 | 0 | — | 0 |
| TATT in both surveys | 0.7 | −1.7 | −1.36 | −2.5 | 1 |

LSST Y1 uses the fixed M1 mask `lsst_y1_M1_GGLOLAP0.05.mask` with 959
of 1,560 entries. Roman-Real uses `example1.dataset` and its fixed
`example1.mask` with 1,950 of 2,115 entries. This includes all 13 retained
angular bins for lens 8 × source 3. The recorded Roman baseline runs use
the regular CCL transform for that pair and the rest of the retained
vector. CoCoA uses CFASTPT for TATT, and CCL uses Python FAST-PT. Both
runners use one OpenMP thread and one BLAS thread.

## Run LSST Y1

Set these paths from the benchmark root in each shell used below.

```bash
bench=$(pwd -P)
refresh="$bench/cocoa_comparison/accuracy/october_refresh"
run="$bench/cocoa_comparison/accuracy/results/reproduction/october_refresh"
```

Activate the CoCoA Conda base and launch the serial runner. It sources
`start_cocoa.sh` in a subshell for the native exports and then uses the
private CCL interpreter with the CoCoA activation out of scope.

```bash
conda activate cocoapy311
bash "$refresh/lsst_run.sh" "$run/lsst"
```

The runner exports the four frozen cases and a high-accuracy real-space
CoCoA reference for TATT at $w=-0.9$. It saves the three CCL projection
variants, their vectors and spectra, and the fixed-mask scores as NPZ
and JSON with companion logs. The suffixes `wm1` and `wm09` denote
$w=-1$ and $w=-0.9$, respectively. One archived case can also be
recomputed from a CCL shell using its saved inputs.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
archived="$bench/archive/cocoa_comparison/accuracy/results/20261126/october_refresh/lsst"
"$bench/.local/bin/python" "$refresh/lsst_ccl.py" \
  "$archived/cocoa_tatt_wm09_frozen.npz" "$run/lsst/ccl_tatt_wm09.npz" \
  --high-reference "$archived/cocoa_tatt_wm09_high.npz"
```

The LSST multipole grid has a cutoff of 65,000. The CCL settings come
from [baseline](../profiles.json) with the [matched overrides](../matched.json),
including 2,000 FKEM radial samples, 1,024 kernel samples, and `qag_quad`
rule 6 at relative tolerance $10^{-5}$. Native and bin-anchored CCL hold
those settings fixed. The point spectra match the CoCoA Fourier entry
point's non-Limber correction through $\ell=198$. The full-sky real-space
transform uses the correction through $\ell=199$, matching the CoCoA
production real-space cutoff. The archive includes `real_switch_ell`
and the per-projection gg and ggl entries at that multipole.

## Run Roman-Real

Run the two export phases in the adjacent CoCoA environment.

```bash
(
  cd "$bench/../cocoa/Cocoa" || exit
  conda activate cocoapy311 || exit
  source start_cocoa.sh || exit
  bash "$refresh/roman_run.sh" "$run/roman" cocoa || exit
  bash "$refresh/roman_run.sh" "$run/roman" cocoa-high tatt_m09
)
```

In a separate CCL shell, project the exported tables, run the matched
refinement at the representative TATT point, and score the vectors.

```bash
bash "$refresh/roman_run.sh" "$run/roman" ccl
bash "$refresh/roman_run.sh" "$run/roman" ccl-refined tatt_m09
bash "$refresh/roman_run.sh" "$run/roman" score
```

The `cocoa`, `ccl`, and `score` phases default to the four cases
`nla_m1 nla_m09 tatt_m1 tatt_m09`. Pass an individual case after a phase
to rerun it. The scorer picks up any matching high-accuracy CoCoA and
refined CCL archives in the run directory.

Roman CCL uses `l_limber=199` for the real-space projection,
`fkem_chi_min=1e-6` Mpc, and the frozen Roman export's `lmax=100000`.
The [Roman profiles](roman_ccl.py) use 2,000 and 4,000 FKEM radial
samples, 1,024 and 2,048 kernel samples, and rule 6 with relative tolerance
$10^{-5}$ and $10^{-6}$ for baseline and refinement, respectively.
The refinement keeps the same CoCoA input table and mask. The native
high-accuracy convergence export uses its own CoCoA settings.

## Reproduce the Limber tests and combined summary

Follow the [Limber reproduction guide](../../../archive/cocoa_comparison/accuracy/results/20261126/october_refresh/limber/README.md#reproduction)
to create the `limber` subdirectory alongside `lsst` and `roman`.
Once all score reports are present, use the CCL shell to generate the
Markdown and JSON summary.

```bash
"$bench/.local/bin/python" "$refresh/summarize_refresh.py" "$run"
```

To check the published scripts and results without rerunning cosmology,
execute this from the repository root. The manifest covers this refresh's
scripts, tables, vectors, reports, logs and figures.

```bash
(cd archive && shasum -a 256 -c cocoa_comparison/accuracy/results/20261126/october_refresh/SHA256SUMS)
```
