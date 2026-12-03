#!/bin/bash
# Roadmap task 7: the NVE validation, in two steps.
#     ./submit.sh prepare    # the start states of the two fluids (NVT, ~2 min)
#     ./submit.sh sweep      # once they completed: every test at every step
# Runs in $RUNS_ROOT/task07-nve-validation. Resubmitting skips the runs
# that already completed.
set -euo pipefail
stage=${1:?usage: submit.sh prepare|sweep}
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
export MC_BIN PATCH_MASS_AMU
python3 make_inputs.py "$stage" "$out"
mkdir -p "$out/logs"

# prepare: 2 runs of under a minute; sweep: 42 runs, the longest (dense,
# dt* = 0.0000625, 1.6 million steps) about 7 minutes. A run that blows
# up ends at once with status "failed": that is a result, not an error
# of the campaign.
dir="$out"
if [ "$stage" = prepare ]; then dir="$out/prepare"; fi
sbatch --account="$ACCOUNT" --partition="$PARTITION" --time=01:00:00 \
    --array=0-$(($(wc -l < "$dir/tasks.txt") - 1)) --chdir="$out/logs" \
    --job-name="task07-$stage" "$PWD/../md/run.slurm" "$dir"
echo "submitted task 7 ($stage); follow with: squeue --me"
