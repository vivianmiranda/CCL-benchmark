#!/usr/bin/env bash
# Run one serial phase. For the CoCoA phases, source the adjacent Cocoa
# start_cocoa.sh in its Conda environment first. Use a separate CCL shell.
set -eo pipefail
scripts=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
output=${1:?Usage: roman_run.sh OUTPUT_DIRECTORY PHASE [CELL ...]}
phase=${2:?PHASE is cocoa, ccl, cocoa-high, ccl-refined or score}
shift 2
mkdir -p "$output"
output=$(cd "$output" && pwd)
ccl_python="${CCL_PYTHON:-$scripts/../../../.local/bin/python}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export COBAYA_NOMPI=1

if [ "$#" -eq 0 ]; then
  case "$phase" in
    cocoa-high|ccl-refined) set -- tatt_m09 ;;
    *) set -- nla_m1 nla_m09 tatt_m1 tatt_m09 ;;
  esac
fi
for cell; do
  case "$cell" in
    nla_m1|tatt_m1) w=-1 ;;
    nla_m09|tatt_m09) w=-0.9 ;;
    *) echo "Unknown Roman-Real cell: $cell" >&2; exit 2 ;;
  esac
  ia=${cell%_*}
  co="$output/roman_cocoa_${cell}"
  cc="$output/roman_ccl_${cell}"
  case "$phase" in
    cocoa)
      python "$scripts/roman_export.py" "$co.npz" --ia "$ia" --w "$w" > "$co.log" 2>&1 ;;
    cocoa-high)
      python "$scripts/roman_export.py" "${co}_high.npz" --ia "$ia" --w "$w" \
        --accuracy high > "${co}_high.log" 2>&1 ;;
    ccl)
      "$ccl_python" "$scripts/roman_ccl.py" "$co.npz" "$cc.npz" > "$cc.log" 2>&1 ;;
    ccl-refined)
      "$ccl_python" "$scripts/roman_ccl.py" "$co.npz" "${cc}_refined.npz" \
        --profile refined --matched-only > "${cc}_refined.log" 2>&1 ;;
    score)
      extra=()
      if [ -e "${co}_high.npz" ]; then extra+=(--high-cocoa "${co}_high.npz"); fi
      if [ -e "${cc}_refined.npz" ]; then extra+=(--refined-ccl "${cc}_refined.npz"); fi
      "$ccl_python" "$scripts/roman_score.py" "$co.npz" "$cc.npz" \
        "$output/roman_score_$cell.json" "${extra[@]}" ;;
    *) echo "Unknown Roman-Real phase: $phase" >&2; exit 2 ;;
  esac
  echo "Roman-Real $phase $cell complete"
done
