#!/bin/bash
# Campaign B: Monte Carlo, then MD (README.md here).
# Writes the inputs to $RUNS_ROOT/campaign-B and submits the Monte Carlo
# array, then one MD array per size once every Monte Carlo run has
# completed (afterok). Resubmitting skips the completed runs.
# Uses ../config.sh, ../md/run.slurm and ../md/time_limit.py.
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

out="$RUNS_ROOT/campaign-B"
python3 make_inputs.py "$out"
mkdir -p "$out/logs"

submit() { # series, extra sbatch options...
    local series=$1
    shift
    local tasks="tasks_$series.txt"
    sbatch --parsable --account="$ACCOUNT" --partition="$PARTITION" \
        --time="$(python3 ../md/time_limit.py "$out/$series" "../$tasks")" \
        --array=0-$(($(wc -l < "$out/$tasks") - 1)) --chdir="$out/logs" \
        --job-name="campB-$series" "$@" "$PWD/../md/run.slurm" "$out/$series" "../$tasks"
}

mc=$(submit mc)
submit N256 --dependency="afterok:$mc" > /dev/null
submit N2048 --dependency="afterok:$mc" > /dev/null
echo "submitted campaign B; follow with: squeue --me"
echo "then: python3 collect.py $out"
