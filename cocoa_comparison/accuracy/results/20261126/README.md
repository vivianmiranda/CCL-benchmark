# LSST Y1 comparison: 2026-11-26

These files contain accuracy experiments, their data vectors and logs.
**Five-evaluation performance timings at 1/4/8 threads are complete** in
`timing_quiet_five/`. The direct original-forecast comparison uses its own
540 bandpowers and covariance in `forecast/`; see the
[forecast reproduction guide](../../FORECAST.md). Model wall times inside
accuracy-only metadata are diagnostics, not benchmark results.

The [main README](../../../../README.md) puts timings first and presents the
plots and result table. The [reproduction guide](../../README.md) explains
the environments, shared tables, model conventions, numerical settings,
commands and timing boundaries.

## Main results

All real-space statistics use the fixed 959-entry LSST Y1 M1 mask and the
quadratic of the difference of the two theory vectors. The target is 0.2.

| report | Δχ² |
|---|---:|
| `score_fid_baseline_high.json` — original CCL, high CoCoA inputs | 0.0221190805 |
| `score_fid_matched_high.json` — matched reference and stronger quadrature/kernels | 0.00208736496 |
| `score_fid_matched_refined_high.json` — stronger joint refinement | 0.00160115353 |
| `convergence_fid_matched_ccl.json` — chosen versus refined CCL | 0.000457123907 |
| `convergence_fid_cocoa.json` — frozen versus high CoCoA | 0.00340908702 |
| `score_omm_lo_matched.json` | 0.00346589789 |
| `score_omm_hi_matched.json` | 0.00622543860 |
| `score_ns_lo_matched.json` | 0.00400454713 |
| `score_ns_hi_matched.json` | 0.00379413127 |
| `score_tatt_stress_matched.json` | 0.00393541701 |
| `score_fid_fastpt.json` — Python FAST-PT versus CFASTPT in CoCoA | 8.17598e-9 |
| `score_tatt_stress_fastpt.json` — same check, stronger TATT | 2.48694e-6 |

Fiducial cross-code and joint refinement use the high-accuracy CoCoA
reference. The other five matched parameter points use frozen CoCoA.
This validates these saved points, not the entire prior.

## Files and provenance

- `cocoa_*.npz`: native real/Fourier outputs, Limber controls, fixed mask and
  precision, captured CAMB/growth/background tables, native sampled n(z),
  parameters, likelihood settings, source revisions and binary hashes.
- `ccl_*.npz`: spectra and real-space vectors from the pinned CCL PR,
  including the actual settings, input hash, input metadata and diagnostic
  model-component wall times. `matched` denotes the per-lens separable
  reference; `baseline` without `matched` is the original CCL reference.
- `score_*.json` and `convergence_*.json`: covariance quadratics and all-pair
  Fourier residual diagnostics. Each identifies and hashes its input files.
- `nonlimber_scan/`: isolated reference and FKEM/kernel sampling controls.
- `quadrature_scan/`: fixed-reference quadrature controls; adaptive, spline
  and finer spline arrays, multipoles and convergence summary.
- `reproduce_fkem_split.{json,npz}`: CCL-only subtraction-defect reproducer.
  The predicted and observed spurious contributions agree to relative L2
  2.49e-12 (gg with RSD) and 2.87e-12 (ggl without IA).
- `check_nla_limit.json`: TATT assembly reduces to the composite NLA tracer
  to relative L2 below 3.71e-5; BB vanishes exactly.
- `validate_cocoa_timer_*.{json,vectors.npz}`: the timing callbacks reproduce
  native exports exactly, for both PT implementations and both spaces.
  These runs intentionally contain no performance statistics.
- `audit_firecrown.json`: the versioned source audit, URLs and SHA256 hashes.
- `figures/`: original-control, matched Fourier/real, and before/after plots.

NumPy archives contain numeric arrays and JSON strings, and can be opened
with `allow_pickle=False`. All spectra are `(pair, ell)`; shear pairs are
upper triangular, ggl is lens-major, and gg is the five autos. Fourier
percentage residuals near zero-crossings or negligible cross-bin tails are
not reliable accuracy measures; inspect absolute residuals as well.
