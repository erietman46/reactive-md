#!/bin/bash
# Roadmap task 8: chemical equilibrium and trimers (README.md here).
# Writes the inputs to $RUNS_ROOT/task08-equilibrium and submits one job
# array per series: grid, prepare and dilute at once; dimers task k once
# task k of prepare has completed (--dependency=aftercorr); md once the
# whole grid has (afterok). Resubmitting skips the completed runs.
# Needs runs/config.sh and runs/md/run.slurm (branch delftblue-runs).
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

out="$RUNS_ROOT/task08-equilibrium"
export MC_BIN PATCH_MASS_AMU
python3 make_inputs.py "$out"
mkdir -p "$out/logs"

# The time limit of a series: 2.5 times the longest expected run, from
# the cycles of its inputs and the cost measured on a local machine
# (README: Cost); at least an hour.
time_limit() {
    python3 - "$out" "$1" << 'EOF'
import json, sys
from pathlib import Path
root, series = Path(sys.argv[1]), sys.argv[2]
names = (root / f"tasks_{series}.txt").read_text().split()
worst = 0.0
for name in names:
    d = json.loads((root / series / name / "input.json").read_text())
    n = d["Components"][0]["CreateNumberOfMolecules"]
    cycles = d["NumberOfCycles"] + d["NumberOfEquilibrationCycles"]
    if d["SimulationType"] == "MolecularDynamics":
        seconds = cycles / 8000.0  # time steps per second, 256 molecules
    else:
        edge = d["Systems"][0]["BoxLengths"][0]
        rho_star = n * 3.727**3 / edge**3
        # ms per cycle (N moves): about 0.3 + 1.7 rho*, 256 molecules or fewer
        seconds = cycles * (0.3 + 1.7 * rho_star) * 1e-3
    worst = max(worst, seconds)
minutes = max(60, int(2.5 * worst / 60) + 1)
print(f"{minutes // 60:02d}:{minutes % 60:02d}:00")
EOF
}

submit() { # series, extra sbatch options...
    local series=$1
    shift
    local tasks="tasks_$series.txt"
    sbatch --parsable --account="$ACCOUNT" --partition="$PARTITION" \
        --time="$(time_limit "$series")" \
        --array=0-$(($(wc -l < "$out/$tasks") - 1)) --chdir="$out/logs" \
        --job-name="task08eq-$series" "$@" "$PWD/../md/run.slurm" "$out/$series" "../$tasks"
}

grid=$(submit grid)
prepare=$(submit prepare)
submit dilute > /dev/null
submit dimers --dependency="aftercorr:$prepare" > /dev/null
submit md --dependency="afterok:$grid" > /dev/null
echo "submitted task 8 (equilibrium); follow with: squeue --me"
echo "then: python3 collect.py $out"
