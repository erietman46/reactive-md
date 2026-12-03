#!/bin/bash
# Roadmap task 11: the transport of NO2 (README.md here).
#     ./submit.sh pilot    # rho* 0.4: 2 short transport runs, the phase check, argon
#     ./submit.sh full     # the campaign
# Writes the inputs to $RUNS_ROOT/task11-viscosity[-pilot] and submits one
# job array per series: mc, phase-mc and argon at once; md task k once mc
# task k has completed (--dependency=aftercorr: tasks_mc.txt and
# tasks_md.txt list the same names), phase likewise after phase-mc.
# Resubmitting skips the completed runs.
# Uses ../config.sh, ../md/run.slurm and ../md/time_limit.py.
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
pilot) out="$RUNS_ROOT/task11-viscosity-pilot" && python3 make_inputs.py "$out" --pilot ;;
full) out="$RUNS_ROOT/task11-viscosity" && python3 make_inputs.py "$out" ;;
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
        --job-name="task11-$series" "$@" "$PWD/../md/run.slurm" "$out/$series" "../$tasks"
}

mc=$(submit mc)
submit md --dependency="aftercorr:$mc" > /dev/null
phase=$(submit phase-mc)
submit phase --dependency="aftercorr:$phase" > /dev/null
submit argon > /dev/null
echo "submitted task 11 (transport, $stage); follow with: squeue --me"
echo "then: python3 collect.py $out"
