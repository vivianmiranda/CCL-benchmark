#!/bin/bash
# Local or one-node srun orchestration; no submission or remote connection.
set -euo pipefail
repo="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)"
: "${BENCH_RUNS:?Set BENCH_RUNS to the output folder}"
: "${BENCH_COVARIANCE:?Set BENCH_COVARIANCE to the matching LSST real-space covariance}"
: "${BENCH_PIP_PY:?Set BENCH_PIP_PY to the pip CosmoLike interpreter}"
: "${BENCH_RELEASE_PY:?Set BENCH_RELEASE_PY to released CCL 3.3.3 Python}"
: "${BENCH_BRANCH_PY:?Set BENCH_BRANCH_PY to PR #1296 Python}"
: "${BENCH_BRANCH_SOURCE:?Set BENCH_BRANCH_SOURCE to the isolated PR checkout}"
unset ROOTDIR PYTHONPATH PYTHONHOME
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1
if [[ -n "${OMPI_COMM_WORLD_RANK:-}${PMI_RANK:-}${SLURM_PROCID:-}" ]]; then
  echo 'Run the driver once in the batch shell. Only matrix steps use srun.' >&2
  exit 1
fi
ranks="${BENCH_RANKS:-${SLURM_NTASKS:-18}}"
threads="${BENCH_THREADS:-${SLURM_CPUS_PER_TASK:-5}}"
post_ranks="${BENCH_POST_RANKS:-}"
for count in "$ranks" "${post_ranks:-1}" "$threads"; do
  if [[ ! "$count" =~ ^[1-9][0-9]{0,5}$ ]]; then
    echo 'Rank and thread counts must be positive integers' >&2
    exit 1
  fi
done
if [[ -z "$post_ranks" ]]; then
  post_ranks=$((ranks < 9 ? ranks : 9))
fi
if (( post_ranks > ranks )); then
  echo 'BENCH_POST_RANKS must not exceed BENCH_RANKS' >&2
  exit 1
fi
if [[ -n "${SLURM_JOB_ID:-}" ]]; then
  if (( ranks > ${SLURM_NTASKS:?} || threads > ${SLURM_CPUS_PER_TASK:?} )); then
    echo 'Requested workers exceed the Slurm allocation' >&2
    exit 1
  fi
fi
if [[ "$BENCH_PIP_PY" == "$BENCH_RELEASE_PY" || "$BENCH_PIP_PY" == "$BENCH_BRANCH_PY" ||
      "$BENCH_RELEASE_PY" == "$BENCH_BRANCH_PY" ]]; then
  echo 'Use three separate environments' >&2
  exit 1
fi
for python in "$BENCH_PIP_PY" "$BENCH_RELEASE_PY" "$BENCH_BRANCH_PY"; do
  [[ -x "$python" ]] || { echo "Missing interpreter $python" >&2; exit 1; }
done
[[ -s "$BENCH_COVARIANCE" ]] || { echo 'Missing LSST covariance' >&2; exit 1; }
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export NUMEXPR_NUM_THREADS=1 OMP_DYNAMIC=FALSE OMP_NUM_THREADS="$threads"
common=(--runs "$BENCH_RUNS" --covariance "$BENCH_COVARIANCE" --threads "$threads")
case "$*" in
  "") ;;
  --resume) common+=(--resume) ;;
  *) echo 'Usage: run_end_to_end.sh [--resume]' >&2; exit 1 ;;
esac

pip_run() { PYTHONPATH="$repo" "$BENCH_PIP_PY" -m cclbench.run "$@"; }
matrix() {
  local environment="$1" phase="$2" count="$3" interpreter path
  case "$environment" in
    pip) interpreter="$BENCH_PIP_PY"; path="$repo";;
    release) interpreter="$BENCH_RELEASE_PY"; path="$repo";;
    branch) interpreter="$BENCH_BRANCH_PY"; path="$BENCH_BRANCH_SOURCE:$repo";;
    *) echo "Unknown environment $environment" >&2; return 1;;
  esac
  if [ -n "${SLURM_JOB_ID:-}" ]; then
    srun --ntasks="$count" --cpus-per-task="$threads" --cpu-bind=cores \
      env PYTHONPATH="$path" "$interpreter" -m cclbench.run matrix \
      --phase "$phase" "${common[@]}"
  else
    PYTHONPATH="$path" "$interpreter" -m cclbench.run matrix \
      --phase "$phase" "${common[@]}"
  fi
}

# Reject mismatched CCL builds before starting either Fisher calculation.
PYTHONPATH="$repo" "$BENCH_RELEASE_PY" -c '
from cclbench.run import _ccl_expected, code_identity
_ccl_expected("release", code_identity("ccl"), None)'
PYTHONPATH="$BENCH_BRANCH_SOURCE:$repo" "$BENCH_BRANCH_PY" -c '
from cclbench.run import _ccl_expected, code_identity, PR_1296
_ccl_expected("branch", code_identity("ccl"), PR_1296)'

for model in NLA TATT; do
  pip_run forecast "${common[@]}" --model "$model"
  pip_run bank "${common[@]}" --model "$model"
done
for accuracy in mcmc post; do
  pip_run operator "${common[@]}" --accuracy "$accuracy" --nquad 64
done
matrix pip pip_focused "$ranks"
matrix pip pip_post_focused "$post_ranks"
matrix pip pip_advisory "$post_ranks"
matrix release ccl_a_focused "$ranks"
matrix release ccl_a_refined "$post_ranks"
for model in NLA TATT; do
  pip_run select "${common[@]}" --model "$model"
done
matrix release ccl_a_advisory "$post_ranks"
matrix branch ccl_b "$post_ranks"
matrix release ccl_flat "$post_ranks"
matrix release ccl_controls "$post_ranks"
for model in NLA TATT; do
  pip_run report "${common[@]}" --model "$model"
done
pip_run check "${common[@]}"
