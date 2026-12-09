#!/bin/bash
# A job array of packed serial runs: array element k runs the lines
# k*RUNS_PER_JOB+1 .. (k+1)*RUNS_PER_JOB of TASKS (run directories,
# relative to the campaign directory), CORES_PER_JOB at a time on its
# share of a node. submit.sh writes the command line:
#
#     sbatch --array=0-K --cpus-per-task=C --time=T pack.slurm CAMPAIGN_DIR TASKS RUNS_PER_JOB
#
# The binary is serial (one core per run); a thin-node allocation of
# Snellius is at least 1/8 node, so the runs share it.
#SBATCH --job-name=kickanchored
#SBATCH --ntasks=1
#SBATCH --mem-per-cpu=2G
#SBATCH --output=%x-%A_%a.out
# Ask every run to stop 10 minutes before the time limit: it then closes
# like a finished one (all tables, output.h5) with status "interrupted"
# and runs again from the start on resubmission.
#SBATCH --signal=B:USR1@600
set -uo pipefail

campaign=$1
tasks=$2
per_job=$3
mc=${MC_BIN:?submit with submit.sh, which exports MC_BIN}
here=${RUNS_DIR:?submit with submit.sh, which exports RUNS_DIR}
cores=${SLURM_CPUS_PER_TASK:-1}
first=$((SLURM_ARRAY_TASK_ID * per_job + 1))
last=$(((SLURM_ARRAY_TASK_ID + 1) * per_job))

echo "array element $SLURM_ARRAY_TASK_ID on $(hostname): runs $first-$last of $campaign/$tasks, $cores at a time, $(date)"
# The stop file keeps xargs from starting further runs.
export STOP_FILE="$campaign/.stop-$SLURM_JOB_ID-$SLURM_ARRAY_TASK_ID"
rm -f "$STOP_FILE"
# The runs in their own process group, so that the time-limit warning
# reaches every mc of this job and nothing else.
sed -n "${first},${last}p" "$campaign/$tasks" | sed "s|^|$campaign/|" |
    setsid xargs -P "$cores" -I{} "$here/run_one.sh" "$mc" {} &
group=$!
trap 'touch "$STOP_FILE"; pkill -USR1 -g "$group" -x mc' USR1
# wait returns early on the signal: wait again for the runs to close.
while kill -0 "$group" 2> /dev/null; do wait "$group"; done
rm -f "$STOP_FILE"
echo "done $(date)"
