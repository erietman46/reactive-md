#!/bin/bash
# Task 12: the NO2 kinetics at high temperature (make_inputs.py here).
#     ./submit.sh pilot              # 2 ns at 500 and 600 K, 2 replicas: check first
#     ./submit.sh full [--rho ...]   # 450-700 K, 4 replicas, 20 ns
# Writes the inputs to $RUNS_ROOT/task12-no2-temperature[-pilot] and
# submits the Monte Carlo array, then the MD array: md task k once mc
# task k has completed (--dependency=aftercorr: tasks_mc.txt and
# tasks_md.txt list the same names). Resubmitting skips the completed
# runs. Uses ../../config.sh, ../../md/run.slurm and ../../md/time_limit.py.
set -euo pipefail
stage=${1:?usage: submit.sh pilot|full [make_inputs.py options]}
shift
cd "$(dirname "$0")"
source ../../config.sh
if [[ "$ACCOUNT" == *FACULTY* ]]; then
    echo "submit.sh: set ACCOUNT in runs/config.sh first" >&2
    exit 1
fi
if [ ! -x "$MC_BIN" ]; then
    echo "submit.sh: no binary at $MC_BIN; run runs/setup.sh first" >&2
    exit 1
fi

case "$stage" in
pilot) out="$RUNS_ROOT/task12-no2-temperature-pilot" && python3 make_inputs.py "$out" --pilot "$@" ;;
full) out="$RUNS_ROOT/task12-no2-temperature" && python3 make_inputs.py "$out" "$@" ;;
*)
    echo "usage: submit.sh pilot|full [make_inputs.py options]" >&2
    exit 1
    ;;
esac
mkdir -p "$out/logs"

submit() { # series, extra sbatch options...
    local series=$1
    shift
    local tasks="tasks_$series.txt"
    sbatch --parsable --account="$ACCOUNT" --partition="$PARTITION" \
        --time="$(python3 ../../md/time_limit.py "$out/$series" "../$tasks")" \
        --array=0-$(($(wc -l < "$out/$tasks") - 1)) --chdir="$out/logs" \
        --job-name="task12T-$series" "$@" "$PWD/../../md/run.slurm" "$out/$series" "../$tasks"
}

mc=$(submit mc)
submit md --dependency="aftercorr:$mc" > /dev/null
echo "submitted the NO2 kinetics ($stage); follow with: squeue --me"
echo "then: python3 collect.py $out"
