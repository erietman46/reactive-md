#!/bin/bash
# Roadmap task 8: chemical equilibrium and trimers (README.md here).
#     ./submit.sh pilot    # the subset of make_inputs.py --pilot, ~3 core-hours
#     ./submit.sh full     # the campaign
# Writes the inputs to $RUNS_ROOT/task08-equilibrium[-pilot] and submits one job
# array per series: grid, prepare and dilute at once; dimers task k once
# task k of prepare has completed (--dependency=aftercorr); md once the
# whole grid has (afterok). Resubmitting skips the completed runs.
# Uses ../config.sh, ../md/run.slurm and ../md/time_limit.py, as every
# campaign.
set -euo pipefail
stage=${1:?usage: submit.sh pilot|full}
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

case "$stage" in
pilot) out="$RUNS_ROOT/task08-equilibrium-pilot" && python3 make_inputs.py "$out" --pilot ;;
full) out="$RUNS_ROOT/task08-equilibrium" && python3 make_inputs.py "$out" ;;
*)
    echo "usage: submit.sh pilot|full" >&2
    exit 1
    ;;
esac
mkdir -p "$out/logs"

submit() { # series, extra sbatch options...
    local series=$1
    shift
    local tasks="tasks_$series.txt"
    sbatch --parsable --account="$ACCOUNT" --partition="$PARTITION" \
        --time="$(python3 ../md/time_limit.py "$out/$series" "../$tasks")" \
        --array=0-$(($(wc -l < "$out/$tasks") - 1)) --chdir="$out/logs" \
        --job-name="task08eq-$series" "$@" "$PWD/../md/run.slurm" "$out/$series" "../$tasks"
}

grid=$(submit grid)
prepare=$(submit prepare)
submit dilute > /dev/null
submit dimers --dependency="aftercorr:$prepare" > /dev/null
submit md --dependency="afterok:$grid" > /dev/null
echo "submitted task 8 (equilibrium, $stage); follow with: squeue --me"
echo "then: python3 collect.py $out"
