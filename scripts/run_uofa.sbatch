#!/bin/bash
#SBATCH --job-name=CCLbench
#SBATCH --output=%x-%j.out
#SBATCH --error=%x-%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=18
#SBATCH --cpus-per-task=5
#SBATCH --exclusive
#SBATCH --time=18:00:00
#SBATCH --partition=high_priority
#SBATCH --qos=user_qos_timeifler
#SBATCH --account=timeifler
#SBATCH --export=ALL

set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?}"
export BENCH_RANKS="${SLURM_NTASKS:?}"
export BENCH_THREADS="${SLURM_CPUS_PER_TASK:?}"
exec bash scripts/run_end_to_end.sh "$@"
