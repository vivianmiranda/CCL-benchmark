#!/usr/bin/env bash
# CCL_PYTHON defaults to CCL-benchmark/.local/bin/python; no Conda mixing.
set -euo pipefail
scripts=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
python=${CCL_PYTHON:-"$scripts/../../.local/bin/python"}
output=${1:?Usage: run_ccl_accuracy.sh EXPORT_DIRECTORY [POINT ...]}
shift
output=$(cd "$output" && pwd)
if [ "$#" -eq 0 ]; then set -- fid; fi
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1}
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for point in "$@"; do
  input="$output/cocoa_${point}_high_cfastpt.npz"
  for profile in baseline candidate refined; do
    result="$output/ccl_${point}_${profile}_high_inputs.npz"
    "$python" "$scripts/ccl_model.py" "$input" --profile "$profile" --space both --output "$result" \
      > "$output/ccl_${point}_${profile}_high_inputs.log" 2>&1
    "$python" "$scripts/score.py" "$input" "$result" \
      --output "$output/score_${point}_${profile}.json"
  done
  "$python" "$scripts/score.py" "$output/ccl_${point}_refined_high_inputs.npz" \
    "$output/ccl_${point}_candidate_high_inputs.npz" --covariance "$input" \
    --output "$output/convergence_${point}_ccl.json"
  "$python" "$scripts/score.py" "$input" "$output/cocoa_${point}_frozen_cfastpt.npz" \
    --output "$output/convergence_${point}_cocoa.json"
  for pt in fastpt fastpt-high; do
    "$python" "$scripts/score.py" "$output/cocoa_${point}_frozen_cfastpt.npz" \
      "$output/cocoa_${point}_frozen_${pt}.npz" \
      --output "$output/score_${point}_${pt}.json"
  done
  for profile in baseline refined; do
    settings="$scripts/matched.json"
    if [ "$profile" = refined ]; then settings="$scripts/quadrature_strict.json"; fi
    result="$output/ccl_${point}_matched_${profile}_high_inputs.npz"
    "$python" "$scripts/ccl_model.py" "$input" --profile "$profile" --settings "$settings" \
      --space both --output "$result" > "$output/ccl_${point}_matched_${profile}_high_inputs.log" 2>&1
    "$python" "$scripts/score.py" "$input" "$result" \
      --output "$output/score_${point}_matched_${profile}.json" --require-pass
  done
  "$python" "$scripts/score.py" "$output/ccl_${point}_matched_refined_high_inputs.npz" \
    "$output/ccl_${point}_matched_baseline_high_inputs.npz" --covariance "$input" \
    --output "$output/convergence_${point}_matched_ccl.json"
done
