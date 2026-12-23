# CoCoA–CCL benchmark results · 2026-11-26

The archive contains the theory vectors, numerical settings, accuracy
scores, timing samples and logs behind the [November study](../../../../../docs/archive/2026-11.md).
Use the [LSST Y1 reproduction guide](../../README.md) for full-grid spectra
and masked real-space predictions, and the [forecast guide](../../FORECAST.md)
for the windowed bandpower comparison.

## Refreshed October accuracy tests

The [October-test reruns](october_refresh/README.md) cover LSST Y1 and
Roman-Real with NLA and TATT at w = −1 and −0.9, using the current
CosmoLike build and growth convention. They include all retained Roman
pairs, native versus matched FKEM, all-Limber controls, strict-reference
checks, and the two selected Limber integration failures. Saved input
tables and vectors accompany the [summary](october_refresh/summary.md)
and [reproduction guide](../../october_refresh/README.md).
These are accuracy runs, not replacements for the measured timing matrix.

## Real-space accuracy

Each score is the quadratic of the difference between two theory vectors
on the fixed 959-entry LSST Y1 M1 mask. The acceptance target is Δχ² < 0.2.

| comparison | Δχ² | report |
|---|---:|---|
| Fiducial, native-FKEM CCL vs high-accuracy CoCoA | 0.0221190805 | [Score](score_fid_baseline_high.json) |
| Fiducial, matched CCL vs high-accuracy CoCoA | 0.00208736496 | [Score](score_fid_matched_high.json) |
| Fiducial, jointly refined matched CCL vs high-accuracy CoCoA | 0.00160115353 | [Score](score_fid_matched_refined_high.json) |
| Fiducial, matched CCL vs jointly refined matched CCL | 0.000457123907 | [Convergence](convergence_fid_matched_ccl.json) |
| Fiducial, frozen vs high-accuracy CoCoA | 0.00340908702 | [Convergence](convergence_fid_cocoa.json) |
| Ωₘ = 0.25, matched CCL vs frozen CoCoA | 0.00346589789 | [Score](score_omm_lo_matched.json) |
| Ωₘ = 0.35, matched CCL vs frozen CoCoA | 0.00622543860 | [Score](score_omm_hi_matched.json) |
| nₛ = 0.92, matched CCL vs frozen CoCoA | 0.00400454713 | [Score](score_ns_lo_matched.json) |
| nₛ = 1.01, matched CCL vs frozen CoCoA | 0.00379413127 | [Score](score_ns_hi_matched.json) |
| TATT stress point, matched CCL vs frozen CoCoA | 0.00393541701 | [Score](score_tatt_stress_matched.json) |
| Fiducial, Python FAST-PT vs CFASTPT within CoCoA | 8.17598e-9 | [Score](score_fid_fastpt.json) |
| TATT stress point, Python FAST-PT vs CFASTPT within CoCoA | 2.48694e-6 | [Score](score_tatt_stress_fastpt.json) |

The matched preset uses the per-lens-bin separable reference, stronger
quadrature and denser lensing kernels. The native-FKEM control uses CCL's
standard split with the same shared high-accuracy input archive. The
six matched parameter cases establish accuracy at the sampled points.

## Full-grid timing

The [full-grid timing table](timing_quiet_five/summary.md) covers 1, 4
and 8 OpenMP threads, with five distinct cosmologies following two
warm-ups per run. It includes CCL with Python FAST-PT and CoCoA with both
CFASTPT and Python FAST-PT. CCL's Fourier stage and real-space total are
measured in the same evaluation. CoCoA times native Fourier spectra
on the common [point grid](timing_quiet_five/fourier_ell.txt) and production
real-space vectors in separate processes.

The [timing report](timing_quiet_five/summary.json) indexes the individual
runs and their thread checks. The [timed-vector scores](timing_quiet_five/accuracy_timed_vectors.json)
compare CCL and CoCoA+CFASTPT at the same points and thread counts, with a
maximum Δχ² of 0.00622544. The
[discarded two-evaluation window](timing_quiet_1239/window.json) is retained
for provenance. Diagnostic wall times in accuracy exports are excluded
from the timing table.

## Forecast bandpowers

The forecast archive uses the Firecrown tester factory's 540 bandpowers,
windows and covariance. Its fiducial Δχ² is 535.787902 against high-accuracy
CoCoA TATT. The benchmark CCL TATT preset scores 0.0324528 against that reference.
The direct tester-to-benchmark CCL comparison gives 529.095853. The
[forecast timing table](forecast/summary.md) uses five cosmologies after
two warm-ups for this workload.
[Forecast vectors, samples and covariance checks](forecast/summary.json).
Both configurations use CCL; the tester is not treated as CCL’s recommended
default configuration. These are full model differences.

- The `original_{1,4,8}.npz` files contain the original predictions,
  windows, tracers, covariance and observed mean from the input SACC.
- The `ccl_good_{1,4,8}.npz` and `cocoa_good_{1,4,8}/point*.npz` files
  contain the TATT predictions used for timing. The high-accuracy CoCoA
  reference is [`cocoa_high/point0.npz`](forecast/cocoa_high/point0.npz).
- The versioned [Firecrown source audit](audit_firecrown.json) records
  how the tester reaches the pinned API’s all-Limber default. Environment files include the
  [package list](forecast_requirements.txt), [cluster import diff](forecast/unused_cluster_imports.patch)
  and [NumCosmo import diff](forecast/unused_nz_generator_imports.patch).

## Files and provenance

- **`cocoa_*.npz`** contains native real and Fourier vectors, Limber
  controls, θ edges, the fixed mask and precision, shared CAMB/growth/background
  tables and effective n(z). Metadata records parameter values, likelihood
  settings, source revisions and compiled-binary hashes.
- **`ccl_*.npz`** contains the Fourier and real-space predictions, the
  effective numerical settings and the CoCoA input hashes and metadata.
  `matched` refers to the per-lens separable reference. `baseline`
  alone denotes the native-FKEM LSST Y1 control.
- **`score_*.json` and `convergence_*.json`** record covariance
  quadratics, all-pair Fourier residuals and input file hashes.
- [Non-Limber scan](nonlimber_scan/scan.json) and
  [quadrature scan](quadrature_scan/scan.json) record the isolated
  reference, FKEM/kernel sampling and quadrature controls.
- The [CCL-only FKEM split check](reproduce_fkem_split.json) verifies
  the spurious-subtraction identity to relative L2 error 2.49e-12
  (gg with RSD) and 2.87e-12 (ggl without IA).
- The [NLA limit check](check_nla_limit.json) finds relative L2 below
  3.71e-5 between TATT assembly in that limit and the composite NLA
  tracer, with BB exactly zero.
- **`validate_cocoa_timer_*.{json,vectors.npz}`** verifies both CoCoA
  timing callbacks against the exports for each PT implementation and
  space. These are accuracy checks.
- [Figures](figures/) contains the native-FKEM and matched comparisons
  and the before/after non-Limber plot.

NumPy archives can be opened with `allow_pickle=False`. Load the metadata
with `json.loads(str(archive["meta"]))`. LSST Y1 spectra have shape
`(pair, ell)`. Shear pairs are upper triangular, ggl is lens-major and
gg has five autos. The full real-space vector has 1560 entries ordered
ξ₊, ξ₋, γₜ and w, with 26 θ bins per pair. For nearly zero Fourier
signals, use absolute residuals alongside fractional residuals.
