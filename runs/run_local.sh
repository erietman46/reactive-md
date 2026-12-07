#!/bin/bash
# The runs of a campaign without Slurm: the --test check of the inputs
# on a login node or a laptop.
#     ./run_local.sh MC_BINARY JOBS CAMPAIGN_DIR [TASKS]
# runs every run directory listed in TASKS (default tasks.txt), JOBS at a
# time, exactly as pack.slurm runs them (run_one.sh).
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
mc=$(realpath "$1")
jobs=$2
campaign=$(realpath "$3")
tasks=${4:-tasks.txt}
sed "s|^|$campaign/|" "$campaign/$tasks" | xargs -P "$jobs" -I{} "$here/run_one.sh" "$mc" {}
