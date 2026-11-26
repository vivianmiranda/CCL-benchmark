#!/usr/bin/env bash
# Run from the active code_comparison/cocoa/Cocoa environment, on a reserved
# quiet machine. Each row starts a fresh process. Imports/CAMB/disk I/O are
# excluded on both sides; FAST-PT or CFASTPT is included in every model total.
set -euo pipefail
scripts=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
if [ "${1:-}" != "--quiet-machine-confirmed" ]; then
  echo 'Usage: run_timing_matrix.sh --quiet-machine-confirmed OUTPUT INPUT1.npz INPUT2.npz [INPUT...]' >&2
  echo 'Run only after reserving the machine for the serial 1/4/8-thread matrix.' >&2
  exit 2
fi
shift
output=${1:?Output directory required}
shift
if [ "$#" -lt 2 ]; then echo 'At least two distinct cosmologies are required' >&2; exit 2; fi
mkdir -p "$output"
output=$(cd "$output" && pwd)
ccl_python=${CCL_PYTHON:-"$scripts/../../.local/bin/python"}
cocoa_python=${COCOA_PYTHON:-$(command -v python)}
rounds=${TIMING_ROUNDS:-3}
# The full common Fourier grid is part of the workload, saved explicitly.
# This is a point-spectrum benchmark, not the forecast's 20 bandpowers.
"$cocoa_python" - "$1" "$output/fourier_ell.txt" <<'PY'
import sys
import numpy as np
with np.load(sys.argv[1]) as z:
    np.savetxt(sys.argv[2], z['ell'], fmt='%.17g')
PY
for threads in 1 4 8; do
  export OMP_NUM_THREADS=$threads OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
  for space in fourier real; do
    ell_args=()
    if [ "$space" = fourier ]; then ell_args=(--ell-file "$output/fourier_ell.txt"); fi
    env -u PYTHONPATH "$ccl_python" "$scripts/ccl_model.py" "$@" \
      --profile baseline --settings "$scripts/matched.json" --space "$space" \
      "${ell_args[@]}" --timing-rounds "$rounds" --quiet-machine-confirmed \
      --output "$output/ccl_${space}_${threads}.json" > "$output/ccl_${space}_${threads}.log" 2>&1
    for pt in cfastpt fastpt; do
      "$cocoa_python" "$scripts/time_cocoa.py" "$@" --pt "$pt" --space "$space" \
        "${ell_args[@]}" --rounds "$rounds" --quiet-machine-confirmed \
        --output "$output/cocoa_${pt}_${space}_${threads}.json" \
        > "$output/cocoa_${pt}_${space}_${threads}.log" 2>&1
    done
  done
done
env -u PYTHONPATH "$ccl_python" "$scripts/summarize_timing.py" "$output"
