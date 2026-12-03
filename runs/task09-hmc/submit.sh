#!/bin/bash
# Roadmap task 9: hybrid Monte Carlo against the local moves (README.md
# in runs/). Writes the inputs to $RUNS_ROOT/task09-hmc and submits one
# job array per series. Resubmitting skips the completed runs.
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

out="$RUNS_ROOT/task09-hmc"
python3 make_inputs.py "$out"
mkdir -p "$out/logs"

for series in local hybrid; do
    sbatch --account="$ACCOUNT" --partition="$PARTITION" \
        --time="$(python3 ../md/time_limit.py "$out/$series" "../tasks_$series.txt")" \
        --array=0-$(($(wc -l < "$out/tasks_$series.txt") - 1)) --chdir="$out/logs" \
        --job-name="task09-$series" "$PWD/../md/run.slurm" "$out/$series" "../tasks_$series.txt" > /dev/null
done
echo "submitted task 9 (hybrid MC); follow with: squeue --me"
echo "then: python3 collect.py $out"
