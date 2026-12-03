#!/bin/bash
# Roadmap task 12: reaction kinetics of the NO2 baseline and the
# matched-equilibrium toy families (models/, from select_families.py).
# Writes the inputs to $RUNS_ROOT/task12-kinetics with make_inputs.py and
# submits them as one Slurm job array. Resubmitting skips the runs that
# already completed.
#
#     TOY_TIME_STEP_FS=... ./submit.sh                 # NO2 and every toy model
#     ./submit.sh no2-baseline                         # NO2 only
#     TOY_TIME_STEP_FS=... ./submit.sh models/toy-D4-*.json
#
# Further arguments go to make_inputs.py (e.g. --production-tau 3000).
# The settings shared by every campaign come from ../config.sh.
set -euo pipefail
cd "$(dirname "$0")"
source ../config.sh
if [[ "$ACCOUNT" == *FACULTY* ]]; then
    echo "submit.sh: set ACCOUNT in runs/config.sh first" >&2
    exit 1
fi
if [ ! -x "$MC_BIN" ]; then
    echo "submit.sh: no binary at $MC_BIN; run runs/setup.sh first" >&2
    exit 1
fi

# The production time steps in fs. NO2: PRODUCTION_TIME_STEP_FS of
# config.sh (dt* = 1.25e-4 from task 7). The toys (a = 0.2 sigma, patch
# 8.947 amu) need their own task 7 sweep: set TOY_TIME_STEP_FS from it;
# make_inputs.py refuses the toys without it.
NO2_TIME_STEP_FS=$PRODUCTION_TIME_STEP_FS
TOY_TIME_STEP_FS=${TOY_TIME_STEP_FS:-}

out="$RUNS_ROOT/task12-kinetics"
toy=()
if [ -n "$TOY_TIME_STEP_FS" ]; then toy=(--toy-dt-fs "$TOY_TIME_STEP_FS"); fi
python3 make_inputs.py "$out" "$@" --no2-dt-fs "$NO2_TIME_STEP_FS" "${toy[@]}"
mkdir -p "$out/logs"

limit=$(python3 ../md/time_limit.py "$out")
tasks=$(wc -l < "$out/tasks.txt")
sbatch --account="$ACCOUNT" --partition="$PARTITION" --time="$limit" \
    --array=0-$((tasks - 1)) --chdir="$out/logs" --job-name=task12 "$PWD/../md/run.slurm" "$out"
echo "submitted $tasks runs of task 12 (time limit $limit each); follow with: squeue --me"
