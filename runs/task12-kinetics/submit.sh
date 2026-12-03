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
# The settings shared by every campaign (ACCOUNT, PARTITION, RUNS_ROOT,
# MC_BIN) come from runs/config.sh of branch delftblue-runs; without it,
# export them before calling this script.
set -euo pipefail
cd "$(dirname "$0")"
if [ -f ../config.sh ]; then source ../config.sh; fi
: "${ACCOUNT:?set ACCOUNT (runs/config.sh)}" "${PARTITION:?set PARTITION}"
: "${RUNS_ROOT:?set RUNS_ROOT}" "${MC_BIN:?set MC_BIN}"
if [[ "$ACCOUNT" == *FACULTY* ]]; then
    echo "submit.sh: set ACCOUNT in runs/config.sh first" >&2
    exit 1
fi
if [ ! -x "$MC_BIN" ]; then
    echo "submit.sh: no binary at $MC_BIN; run runs/setup.sh first" >&2
    exit 1
fi

# The production time steps in fs. NO2: dt* = 1.25e-4 from task 7. The
# toys (a = 0.2 sigma, patch 8.947 amu) need their own task 7 sweep: set
# TOY_TIME_STEP_FS from it; make_inputs.py refuses the toys without it.
NO2_TIME_STEP_FS=${NO2_TIME_STEP_FS:-0.21402559}
TOY_TIME_STEP_FS=${TOY_TIME_STEP_FS:-}

out="$RUNS_ROOT/task12-kinetics"
toy=()
if [ -n "$TOY_TIME_STEP_FS" ]; then toy=(--toy-dt-fs "$TOY_TIME_STEP_FS"); fi
python3 make_inputs.py "$out" "$@" --no2-dt-fs "$NO2_TIME_STEP_FS" "${toy[@]}"
mkdir -p "$out/logs"

# The time limit: 2.5 times the longest run at about 8000 time steps per
# second for 256 molecules (task 8, a 2.1 GHz Xeon); at least 30 minutes.
limit=$(python3 - "$out" <<'PY'
import json, sys
from pathlib import Path
root = Path(sys.argv[1])
def steps(name):
    d = json.loads((root / name / "input.json").read_text())
    return d["NumberOfCycles"] + d["NumberOfEquilibrationCycles"]
longest = max(steps(n) for n in (root / "tasks.txt").read_text().split())
minutes = max(30, int(2.5 * longest / 8000 / 60) + 1)
print(f"{minutes // 60:02d}:{minutes % 60:02d}:00")
PY
)
tasks=$(wc -l < "$out/tasks.txt")
export MC_BIN
sbatch --account="$ACCOUNT" --partition="$PARTITION" --time="$limit" \
    --array=0-$((tasks - 1)) --chdir="$out/logs" "$PWD/run.slurm" "$out"
echo "submitted $tasks runs of task 12 (time limit $limit each); follow with: squeue --me"
