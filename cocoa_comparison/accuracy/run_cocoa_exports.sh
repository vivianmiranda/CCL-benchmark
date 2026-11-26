#!/usr/bin/env bash
# Run from the active code_comparison/cocoa/Cocoa environment, serially.
set -euo pipefail
scripts=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
output=${1:?Usage: run_cocoa_exports.sh OUTPUT_DIRECTORY [POINT ...]}
shift
mkdir -p "$output"
output=$(cd "$output" && pwd)
if [ "$#" -eq 0 ]; then set -- fid; fi
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1}
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for point in "$@"; do
  for accuracy in frozen high; do
    python "$scripts/export_cocoa.py" "$output/cocoa_${point}_${accuracy}_cfastpt.npz" \
      --point "$point" --accuracy "$accuracy" \
      > "$output/cocoa_${point}_${accuracy}_cfastpt.log" 2>&1
  done
  for pt in fastpt fastpt-high; do
    python "$scripts/export_cocoa.py" "$output/cocoa_${point}_frozen_${pt}.npz" \
      --point "$point" --pt "$pt" \
      > "$output/cocoa_${point}_frozen_${pt}.log" 2>&1
  done
done
