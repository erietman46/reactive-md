#!/bin/bash
# Launch the whole of Stage 1 on a SLURM cluster with one command, from the
# repository root on a login node, after building (pipeline/slurm/build.sh):
#
#     pipeline/slurm/launch_stage1.sh --account ACCOUNT [options]
#
# Submits three dependent jobs and returns:
#   1. verification (stage1.py verify: the Rust and Python test suites)
#   2. the MC array (stage1.py prepare-mc), only if 1 succeeded
#   3. a follow-up job (stage1_next.sh) that resubmits unfinished MC runs,
#      then collects, prepares and submits the time-step scans, and after
#      those collects again and evaluates the gate (the gate is NOT written).
# Progress: $PATCHY_RUNS/stage1/tasks/launch.log, `squeue -u $USER`,
# python3 pipeline/stage1.py status.
#
# Options:
#   --account A        SLURM account (or PATCHY_ACCOUNT); required on DelftBlue
#   --partition P      override the cluster profile's partition
#   --cores N          tasks per array element (default: the profile)
#   --mc-args "..."    extra arguments for stage1.py prepare-mc
#                      (e.g. "--families 3 --barriers 7 9" for a first test)
#   --timestep-args "..."  extra arguments for stage1.py prepare-timestep
#   --after JOBID      the verification waits for this job (the build of
#                      ./full.sh submit-s1); the binary may not exist yet
#   --dry-run          prepare the task lists and scripts, submit nothing
set -eu
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd "$HERE/../.." && pwd)"
source "$HERE/env.sh"
DRY=0
AFTER=""
MC_ARGS=""
TIMESTEP_ARGS=""
while [ $# -gt 0 ]; do
    case $1 in
        --account) PATCHY_ACCOUNT=$2; shift 2 ;;
        --partition) PATCHY_PARTITION=$2; shift 2 ;;
        --cores) PATCHY_CORES=$2; shift 2 ;;
        --mc-args) MC_ARGS=$2; shift 2 ;;
        --timestep-args) TIMESTEP_ARGS=$2; shift 2 ;;
        --after) AFTER=$2; shift 2 ;;
        --dry-run) DRY=1; shift ;;
        -h | --help) sed -n '2,27p' "$0"; exit 0 ;;
        *) echo "launch_stage1: unknown option $1" >&2; exit 1 ;;
    esac
done
export PATCHY_ACCOUNT="${PATCHY_ACCOUNT:-}"
export PATCHY_REPO="$REPO"
cd "$REPO"
echo "cluster profile: $PATCHY_CLUSTER; runs: ${PATCHY_RUNS:-pipeline/runs}; binary: $PATCHY_MD"
if [ -z "$AFTER" ]; then
    [ -x "$PATCHY_MD" ] || { echo "no binary $PATCHY_MD: run pipeline/slurm/build.sh first" >&2; exit 1; }
fi
python3 -c "import numpy" 2> /dev/null || {
    echo "python3 lacks numpy: set PATCHY_MODULES (see pipeline/slurm/env.sh) or pip install --user numpy" >&2
    exit 1
}
python3 -c "import matplotlib" 2> /dev/null ||
    echo "warning: python3 lacks matplotlib: the figures are skipped (./full.sh tries the module py-matplotlib and pip)" >&2
python3 -c "import pytest" 2> /dev/null || {
    echo "python3 lacks pytest (needed by the verification job): pip install --user pytest" >&2
    exit 1
}
type cargo > /dev/null 2>&1 || { echo "cargo not found (the verification job runs cargo test)" >&2; exit 1; }
if [ -n "${PATCHY_RUNS:-}" ]; then
    mkdir -p "$PATCHY_RUNS"
else
    echo "warning: PATCHY_RUNS unset, using pipeline/runs inside the repository" >&2
    export PATCHY_RUNS="$REPO/pipeline/runs"
fi
TASKDIR="$PATCHY_RUNS/stage1/tasks"
mkdir -p "$TASKDIR/logs"
COMMON=()
[ -n "$PATCHY_ACCOUNT" ] && COMMON+=(--account "$PATCHY_ACCOUNT")
[ -n "${PATCHY_PARTITION:-}" ] && COMMON+=(--partition "$PATCHY_PARTITION")
[ -n "${PATCHY_CORES:-}" ] && COMMON+=(--cores "$PATCHY_CORES")
# the follow-up jobs run prepare-timestep with the same cluster options
TS_ALL="${COMMON[*]+${COMMON[*]}} $TIMESTEP_ARGS"
{
    echo "export PATCHY_ACCOUNT=$(printf %q "$PATCHY_ACCOUNT")"
    echo "export PATCHY_PARTITION=$(printf %q "${PATCHY_PARTITION:-}")"
    echo "TIMESTEP_ARGS=$(printf %q "$TS_ALL")"
} > "$TASKDIR/launch.env"
# shellcheck disable=SC2086
python3 pipeline/stage1.py prepare-mc ${COMMON[@]+"${COMMON[@]}"} $MC_ARGS
[ -e "$TASKDIR/mc.sbatch" ] || { echo "prepare-mc wrote no mc.sbatch" >&2; exit 1; }
if [ $DRY -eq 1 ]; then
    echo "dry run: nothing submitted. Scripts: $TASKDIR/mc.sbatch, $HERE/stage1_next.sh"
    exit 0
fi
OPTS=()
[ -n "$PATCHY_ACCOUNT" ] && OPTS+=(--account="$PATCHY_ACCOUNT")
[ -n "${PATCHY_PARTITION:-}" ] && OPTS+=(--partition="$PATCHY_PARTITION")
DEP=()
[ -n "$AFTER" ] && DEP=(--kill-on-invalid-dep=yes --dependency=afterok:"$AFTER")
# a refused submission cancels the jobs of the chain already queued
abort() { echo "launch_stage1: $1 was not accepted: cancelling ${*:2}" >&2; [ $# -gt 1 ] && scancel "${@:2}"; exit 1; }
jv=$(sbatch --parsable ${OPTS[@]+"${OPTS[@]}"} ${DEP[@]+"${DEP[@]}"} --job-name=patchy_s1_verify --time=02:00:00 --ntasks=1 \
    --cpus-per-task=8 --mem-per-cpu=2G --output="$TASKDIR/logs/verify_%j.out" "$HERE/stage1_next.sh" verify) || abort "the verification job" ${AFTER:+"$AFTER"}
jm=$(sbatch --parsable --kill-on-invalid-dep=yes --dependency=afterok:"$jv" "$TASKDIR/mc.sbatch") ||
    abort "the MC array" ${AFTER:+"$AFTER"} "$jv"
jn=$(sbatch --parsable ${OPTS[@]+"${OPTS[@]}"} --dependency=afterany:"$jm" --job-name=patchy_s1_next \
    --time=04:00:00 --ntasks=1 --cpus-per-task=1 --mem-per-cpu=3900M --output="$TASKDIR/logs/next_%j.out" \
    "$HERE/stage1_next.sh" mc 1) || abort "the follow-up job" ${AFTER:+"$AFTER"} "$jv" "$jm"
echo "$(date +%FT%T) launch: ${AFTER:+build $AFTER, }verify $jv, mc $jm, follow-up $jn (commit $(git rev-parse --short HEAD 2> /dev/null || echo ?))" | tee -a "$TASKDIR/launch.log"
echo "follow progress: squeue -u \$USER; tail -f $TASKDIR/launch.log; python3 pipeline/stage1.py status"
