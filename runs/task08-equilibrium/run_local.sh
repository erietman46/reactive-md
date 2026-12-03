#!/bin/bash
# Run series of the campaign without Slurm (the --test and --smoke checks):
#     ./run_local.sh MC_BINARY ROOT JOBS SERIES...
# runs every directory listed in ROOT/tasks_<series>.txt, JOBS at a time,
# the series one after the other (so dimers/ and md/ find the states of
# prepare/ and grid/ when listed after them); skips completed runs.
set -euo pipefail
mc=$(realpath "$1")
root=$2
jobs=$3
shift 3
for series in "$@"; do
    sed "s|^|$root/$series/|" "$root/tasks_$series.txt" |
        xargs -P "$jobs" -I{} sh -c '
            cd "$1" || exit 1
            grep -qs "status *: completed" stdout.txt && exit 0
            "$2" input.json > stdout.txt 2> stderr.txt || echo "FAILED: $1"
        ' run {} "$mc"
done
