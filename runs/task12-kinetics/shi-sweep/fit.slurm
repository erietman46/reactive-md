#!/bin/bash
# One fit_radial run per array task (the histogram job and the s_hi fits).
#
#     sbatch fit.slurm <dir>                      the histogram job
#     sbatch --array=0-11 fit.slurm <sweep dir>   one fit per line of tasks.txt
#
# Runs fit_radial with the arguments in args.txt of the run directory
# (make_inputs.py writes them), with OMP_NUM_THREADS = the cores of the
# task. A run that wrote its outputs before is skipped.
#SBATCH --job-name=shi-sweep
#SBATCH --ntasks=1
#SBATCH --mem-per-cpu=1G
#SBATCH --output=%x-%A_%a.out
set -euo pipefail

dir=$1
fit=${FIT_RADIAL:?submit with submit.sh, which exports FIT_RADIAL}
if [ -n "${SLURM_ARRAY_TASK_ID:-}" ]; then
    dir="$dir/$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "$dir/tasks.txt")"
fi
cd "$dir"
if [ -s Kp_fit.dat ] || { [ "$(basename "$dir")" = histogram ] && [ -s radial_pmf.dat ]; }; then
    echo "$dir: done before, skipped"
    exit 0
fi
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}
echo "$dir on $(hostname) with $OMP_NUM_THREADS threads, started $(date)"
# shellcheck disable=SC2046  # args.txt holds the arguments, split on purpose
"$fit" $(cat args.txt) > stdout.txt 2> stderr.txt
