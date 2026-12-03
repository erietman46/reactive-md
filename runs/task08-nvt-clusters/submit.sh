#!/bin/bash
# Roadmap task 8: equilibrium and clusters in NVT (SVR) at the production
# time step PRODUCTION_TIME_STEP_FS of config.sh (set it from task 7).
# Writes the inputs to $RUNS_ROOT/task08-nvt-clusters and submits one job
# array per size. Resubmitting skips the runs that already completed.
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
python3 make_inputs.py "$PRODUCTION_TIME_STEP_FS" "$out"
mkdir -p "$out/logs"

# The time limit: 2.5 times the expected run time (2.05 ns of production
# plus 51 ps of equilibration at 0.5 fs), from about 8000 time steps per
# second for 256 molecules and 700 for 2048 (measured on a 2.1 GHz Xeon).
# The account is charged for the time used, not the time asked.
for n in 256 2048; do
    time=$(python3 -c "
rate = {256: 8000, 2048: 700}[$n]
steps = 2.0547e6 / $PRODUCTION_TIME_STEP_FS + 102720
minutes = max(30, int(2.5 * steps / rate / 60) + 1)
print(f'{minutes // 60:02d}:{minutes % 60:02d}:00')")
    sbatch --account="$ACCOUNT" --partition="$PARTITION" --time="$time" \
        --array=0-$(($(wc -l < "$out/N$n/tasks.txt") - 1)) --chdir="$out/logs" \
        --job-name="task08-N$n" "$PWD/../md/run.slurm" "$out/N$n"
done
echo "submitted task 8; follow with: squeue --me"
