#!/bin/bash
# The job arrays of a campaign without Slurm: the --test check of the
# inputs on a login node or a laptop.
#     ./run_local.sh MC_BINARY JOBS DIR [TASKS]
# runs every run directory listed in TASKS (default tasks.txt; a path
# relative to DIR, as for md/run.slurm), JOBS at a time, in DIR/<name>/,
# exactly as md/run.slurm runs one array task: input.json, stdout.txt,
# stderr.txt; a completed run is skipped. Prints FAILED for a run that
# did not complete (a blown-up time step of task 7 is such a result).
set -euo pipefail
mc=$(realpath "$1")
jobs=$2
dir=$3
tasks=${4:-tasks.txt}
sed "s|^|$dir/|" "$dir/$tasks" |
    xargs -P "$jobs" -I{} sh -c '
        cd "$1" || exit 1
        grep -qs "status *: completed" stdout.txt && exit 0
        "$2" input.json > stdout.txt 2> stderr.txt || echo "FAILED: $1"
    ' run {} "$mc"
