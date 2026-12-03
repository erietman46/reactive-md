#!/bin/bash
# One MD run per array task, on one core. The binary is serial (no
# threads), so Slurm packs 48 of these tasks on a node.
#
#     sbatch --array=0-39 run.slurm <size dir> [tasks file]   (submit.sh does this)
#
# Array task k runs the run directory on line k+1 of the tasks file in
# <size dir> (default tasks.txt).
# A run whose time step blows up ends with status "failed" (exit code 1,
# Slurm state FAILED) and all its tables; the other tasks carry on.
#SBATCH --job-name=no2-md
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=1G
#SBATCH --output=%x-%A_%a.out
# Ask the run to stop 5 minutes before the time limit: it then closes
# like a finished one (all tables, output.h5) with status "interrupted".
#SBATCH --signal=B:USR1@300
set -euo pipefail

size_dir=$1
mc=${MC_BIN:?submit with submit.sh, which exports MC_BIN}
tasks=${2:-tasks.txt}
name=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "$size_dir/$tasks")
cd "$size_dir/$name"

if grep -qs "status *: completed" stdout.txt; then
    echo "$name: already completed, skipped"
    exit 0
fi
echo "$name on $(hostname), started $(date)"
# exec: the run itself receives the USR1 of --signal=B:...
exec "$mc" input.json > stdout.txt 2> stderr.txt
