#!/usr/bin/env bash
# Activate the adjacent CoCoA Conda environment before running this script.
set -eo pipefail
scripts=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
benchmark=$(cd "$scripts/../../.." && pwd)
cocoa=$(cd "$benchmark/../cocoa/Cocoa" && pwd)
output=${1:?Usage: bash lsst_run.sh OUTPUT_DIRECTORY}
mkdir -p "$output"
output=$(cd "$output" && pwd)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 COBAYA_NOMPI=1

run_logged() {
  local log=$1
  shift
  printf '%s\n' "Writing $log"
  local command
  printf -v command '%q ' "$@"
  printf '%s\n' "${command% }" > "$log"
  "$@" >> "$log" 2>&1
}

(
  cd "$cocoa"
  source start_cocoa.sh
  export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
  for ia in nla tatt; do
    for tag in wm09 wm1; do
      w=-0.9
      if [ "$tag" = wm1 ]; then w=-1; fi
      stem="$output/cocoa_${ia}_${tag}_frozen"
      run_logged "$stem.log" python "$scripts/lsst_export.py" "$stem.npz" --ia "$ia" --w "$w"
    done
  done
  stem="$output/cocoa_tatt_wm09_high"
  run_logged "$stem.log" python "$scripts/lsst_export.py" "$stem.npz" \
    --ia tatt --w -0.9 --accuracy high --real-only
)

for ia in nla tatt; do
  for tag in wm09 wm1; do
    stem="$output/ccl_${ia}_${tag}"
    extra=()
    if [ "$ia/$tag" = tatt/wm09 ]; then
      extra=(--high-reference "$output/cocoa_tatt_wm09_high.npz")
    fi
    run_logged "$stem.log" "$benchmark/.local/bin/python" "$scripts/lsst_ccl.py" \
      "$output/cocoa_${ia}_${tag}_frozen.npz" "$stem.npz" "${extra[@]}"
  done
done
