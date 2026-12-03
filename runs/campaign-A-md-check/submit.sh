#!/bin/bash
# Write the inputs of campaign A and submit one job array per size.
#     ./submit.sh
# Resubmitting skips the runs that already completed.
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

out="$RUNS_ROOT/campaign-A"
python3 make_inputs.py "$out"
export MC_BIN
mkdir -p "$out/logs"

# The time limit fits the slowest run of the size (dt = 0.25 fs) with a
# margin of about 2x; the account is charged for the time used, not asked.
#   N = 256:  ~20 min per run at dt = 0.25 fs
#   N = 2048: ~4 h per run at dt = 0.25 fs
for size in 256:02:00:00 2048:10:00:00; do
    n=${size%%:*}
    time=${size#*:}
    tasks=$(wc -l < "$out/N$n/tasks.txt")
    sbatch --account="$ACCOUNT" --partition="$PARTITION" --time="$time" \
        --array=0-$((tasks - 1)) --chdir="$out/logs" \
        "$PWD/run.slurm" "$out/N$n"
done
echo "submitted; follow with: squeue --me"
