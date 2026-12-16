#!/bin/bash
# Submit the runs of a campaign written by a make_inputs.py:
#     ./submit.sh CAMPAIGN_DIR [TASKS]
# CAMPAIGN_DIR holds the run directories, TASKS (default tasks.txt) their
# list and jobs.json the estimated wall time of the longest run
# ("hours") written by the generator. Every array element takes
# CORES_PER_JOB x WAVES runs (WAVES so that an element lasts at most
# about PACK_HOURS; one wave when PACK_HOURS is 0, as on HAL, whose
# serial queue gives every run its own core), CORES_PER_JOB at a time; the
# time limit is 2.5 x the estimate per wave, at least 30 minutes and at
# most MAX_JOB_HOURS (config.sh). Completed runs are skipped, so resubmitting the same
# campaign finishes what is left.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
source "$here/config.sh"
campaign=$(realpath "$1")
tasks=${2:-tasks.txt}
if [ ! -x "$MC_BIN" ]; then echo "submit.sh: no binary $MC_BIN (run setup.sh)" >&2; exit 1; fi
n=$(grep -c . "$campaign/$tasks")
hours=$(python3 -c "import json,sys; print(json.load(open(sys.argv[1]))['hours'])" "$campaign/jobs.json")
# Waves per element: as many as fit in PACK_HOURS.
waves=$(python3 -c "import math,sys; h=2.5*float(sys.argv[1]); print(max(1, min(int(sys.argv[2]), int(float(sys.argv[3]) // max(h, 0.5)))))" "$hours" "$(( (n + CORES_PER_JOB - 1) / CORES_PER_JOB ))" "${PACK_HOURS:-24}")
per_job=$((CORES_PER_JOB * waves))
elements=$(( (n + per_job - 1) / per_job ))
limit=$(python3 -c "import sys; m=max(30, round(60*2.5*float(sys.argv[1])*int(sys.argv[2]))); m=min(m, 60*int(sys.argv[3])); print(f'{m//60:02d}:{m%60:02d}:00')" "$hours" "$waves" "${MAX_JOB_HOURS:-24}")
mapfile -t common < <(slurm_common)
echo "$n runs of $campaign: $elements array elements of $per_job runs ($CORES_PER_JOB cores, $waves waves), time limit $limit"
cd "$campaign"
sbatch "${common[@]}" --partition="$PARTITION" --cpus-per-task="$CORES_PER_JOB" --mem-per-cpu="${MEM_PER_CPU:-2G}" \
    --array=0-$((elements - 1)) --time="$limit" \
    --export=ALL,MC_BIN="$MC_BIN",RUNS_DIR="$here" \
    "$here/pack.slurm" "$campaign" "$tasks" "$per_job"
