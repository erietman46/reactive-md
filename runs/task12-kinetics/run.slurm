#!/bin/bash
# One task-12 MD run per array task, on one core (the binary is serial).
#
#     sbatch --array=0-N run.slurm <campaign dir>      (submit.sh does this)
#
# Array task k runs the run directory on line k+1 of <campaign dir>/tasks.txt.
# A run that completed before is skipped, so a resubmission only runs the rest.
#SBATCH --job-name=task12
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=1G
#SBATCH --output=%x-%A_%a.out
# Ask the run to stop 5 minutes before the time limit: it then closes
# like a finished one (all tables, output.h5) with status "interrupted".
#SBATCH --signal=B:USR1@300
set -euo pipefail

campaign=$1
mc=${MC_BIN:?submit with submit.sh, which exports MC_BIN}
name=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "$campaign/tasks.txt")
cd "$campaign/$name"

if grep -qs "status *: completed" stdout.txt; then
    echo "$name: already completed, skipped"
    exit 0
fi
echo "$name on $(hostname), started $(date)"
# exec: the run itself receives the USR1 of --signal=B:...
exec "$mc" input.json > stdout.txt 2> stderr.txt
