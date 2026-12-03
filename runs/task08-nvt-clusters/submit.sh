#!/bin/bash
# Roadmap task 8: equilibrium and clusters in NVT (SVR) at the production
# time step PRODUCTION_TIME_STEP_REDUCED of config.sh, with the time-step
# control at CONTROL_TIME_STEP_REDUCED. Writes the inputs to
# $RUNS_ROOT/task08-nvt-clusters and submits per size three job arrays:
# mainA, control, and mainB, whose task k starts once task k of mainA has
# completed (--dependency=aftercorr). Resubmitting skips the runs that
# already completed.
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

out="$RUNS_ROOT/task08-nvt-clusters"
export MC_BIN PATCH_MASS_AMU
python3 make_inputs.py "$PRODUCTION_TIME_STEP_REDUCED" "$CONTROL_TIME_STEP_REDUCED" "$out"
mkdir -p "$out/logs"

# The time limit of a series: 2.5 times the expected run time, from the
# steps of its first input and about 8000 time steps per second for 256
# molecules, 700 for 2048 (measured on a 2.1 GHz Xeon). The account is
# charged for the time used, not the time asked.
time_limit() {
    python3 -c "
import json
d = json.load(open('$1/input.json'))
rate = {256: 8000, 2048: 700}[$2]
steps = d['NumberOfCycles'] + d['NumberOfEquilibrationCycles']
minutes = max(30, int(2.5 * steps / rate / 60) + 1)
print(f'{minutes // 60:02d}:{minutes % 60:02d}:00')"
}

submit() { # size, series, extra sbatch options...
    local n=$1 series=$2
    shift 2
    local tasks="tasks_$series.txt"
    sbatch --parsable --account="$ACCOUNT" --partition="$PARTITION" \
        --time="$(time_limit "$out/N$n/$(head -1 "$out/N$n/$tasks")" "$n")" \
        --array=0-$(($(wc -l < "$out/N$n/$tasks") - 1)) --chdir="$out/logs" \
        --job-name="task08-N$n-$series" "$@" "$PWD/../md/run.slurm" "$out/N$n" "$tasks"
}

for n in 256 2048; do
    a=$(submit "$n" mainA)
    submit "$n" control > /dev/null
    submit "$n" mainB --dependency="aftercorr:$a" > /dev/null
done
echo "submitted task 8; follow with: squeue --me"
