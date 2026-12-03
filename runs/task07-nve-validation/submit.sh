#!/bin/bash
# Roadmap task 7: the NVE validation.
#     ./submit.sh prepare    # NO2: the start states of the two fluids (NVT, ~2 min)
#     ./submit.sh sweep      # NO2, once they completed: every test at every step
#     ./submit.sh toys [MODEL ...]
#                            # the toy models of ../md/toy_models.json (default
#                            # all; the pilot: ind_D4_B10): the preparations,
#                            # then (a dependent job array) the sweeps
# Runs in $RUNS_ROOT/task07-nve-validation (the toys in its toys/<model>/).
# Resubmitting skips the runs that already completed.
set -euo pipefail
stage=${1:?usage: submit.sh prepare|sweep|toys [MODEL ...]}
shift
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

out="$RUNS_ROOT/task07-nve-validation"
mkdir -p "$out/logs"

# prepare: 2 runs of under a minute; sweep: 42 runs per model, the longest
# (dense, dt* = 0.0000625, 1.6 million steps) about 7 minutes. A run that
# blows up ends at once with status "failed": that is a result, not an
# error of the campaign.
array() { # tasks dir, job name, extra sbatch options...
    local dir=$1 name=$2
    shift 2
    sbatch --parsable --account="$ACCOUNT" --partition="$PARTITION" --time=01:00:00 \
        --array=0-$(($(wc -l < "$dir/tasks.txt") - 1)) --chdir="$out/logs" \
        --job-name="$name" "$@" "$PWD/../md/run.slurm" "$dir"
}

case "$stage" in
prepare | sweep)
    python3 make_inputs.py "$stage" "$out"
    dir="$out"
    if [ "$stage" = prepare ]; then dir="$out/prepare"; fi
    array "$dir" "task07-$stage" > /dev/null
    ;;
toys)
    # Every model's preparation in one array, every model's sweep in a
    # second that starts once all preparations completed (the fluids of
    # the sweep restart from the preparations' final states by path).
    toys="$out/toys"
    mkdir -p "$toys/prepare" "$toys/sweep"
    : > "$toys/prepare/tasks.txt"
    : > "$toys/sweep/tasks.txt"
    models=("$@")
    if [ ${#models[@]} -eq 0 ]; then
        read -ra models <<< "$(python3 -c "import sys; sys.path.insert(0, '../md'); import template; print(*template.toy_names())")"
    fi
    for model in "${models[@]}"; do
        python3 make_inputs.py prepare "$toys/$model" --model "$model"
        python3 make_inputs.py sweep "$toys/$model" --model "$model" --linked
        sed "s|^|../$model/prepare/|" "$toys/$model/prepare/tasks.txt" >> "$toys/prepare/tasks.txt"
        sed "s|^|../$model/|" "$toys/$model/tasks.txt" >> "$toys/sweep/tasks.txt"
    done
    p=$(array "$toys/prepare" task07-toys-prepare)
    array "$toys/sweep" task07-toys-sweep --dependency="afterok:$p" > /dev/null
    ;;
*)
    echo "usage: submit.sh prepare|sweep|toys [MODEL ...]" >&2
    exit 1
    ;;
esac
echo "submitted task 7 ($stage); follow with: squeue --me"
