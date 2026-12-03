#!/bin/bash
# The liquid N2O4 transport sweep (make_inputs.py; README.md here).
#     ./submit.sh check    # the test first: 2 x 1 ns per temperature, about 6 core-hours
#     ./submit.sh full     # the sweep, about 45 core-hours
# One job array per series: mc at once, md task k once mc task k has
# completed. Resubmitting skips the completed runs.
set -euo pipefail
stage=${1:?usage: submit.sh check|full}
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
check) out="$RUNS_ROOT/task14-liquid-check" && python3 make_inputs.py "$out" --check ;;
full) out="$RUNS_ROOT/task14-liquid" && python3 make_inputs.py "$out" ;;
*)
    echo "usage: submit.sh check|full" >&2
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
        --job-name="task14-$series" "$@" "$PWD/../md/run.slurm" "$out/$series" "../$tasks"
}

mc=$(submit mc)
submit md --dependency="aftercorr:$mc" > /dev/null
echo "submitted the liquid sweep ($stage); follow with: squeue --me"
if [ "$stage" = check ]; then
    echo "then: python3 check.py $out"
else
    echo "then: python3 collect.py $out"
fi
