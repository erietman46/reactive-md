#!/usr/bin/env bash
#SBATCH -p highmem
#SBATCH -w c109
#SBATCH -n 1
#SBATCH -c 1
#SBATCH --time=04:00:00
#SBATCH -o /dev/null
# One line of <work dir>/cases.txt per array task, each pinned to its own
# core, spread over the CCXs: sbatch --array=0-71 bench.sbatch <work dir>
set -euo pipefail
W=$1
read -r variant n rep < <(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "$W/cases.txt")
core=$(( (SLURM_ARRAY_TASK_ID * 8) % 256 + (SLURM_ARRAY_TASK_ID * 8) / 256 ))
exec taskset -c "$core" "$W/run_case.sh" "$W" "$variant" "$n" "$rep"
