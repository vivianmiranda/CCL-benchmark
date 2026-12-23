#!/bin/bash
set -euo pipefail
repo="$(cd "$(dirname "$0")/.." && pwd -P)"
: "${BENCH_RUNS:?Set BENCH_RUNS to the output folder}"
: "${BENCH_COVARIANCE:?Set BENCH_COVARIANCE to the matching LSST covariance}"
: "${BENCH_PIP_PY:?Set BENCH_PIP_PY to the pip CosmoLike interpreter}"
unset ROOTDIR PYTHONHOME
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 PYTHONNOUSERSITE=1
PYTHONPATH="$repo" "$BENCH_PIP_PY" -m cclbench.run check \
  --runs "$BENCH_RUNS" --covariance "$BENCH_COVARIANCE"
