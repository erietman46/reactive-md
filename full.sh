#!/bin/bash
# The research pipeline (pipeline/, the single-bond double-well patchy LJ
# with RATTLE) on DelftBlue, HAL or Snellius, with the cluster settings of
# runs/config.sh (account, partition, cores, job limit, Python modules,
# RUNS_ROOT). From the repository root on the login node:
#
#     git pull && ./full.sh submit-s1     # build, verify, MC, time-step scans, gate evaluation
#     ./full.sh status-s1                 # runs per campaign, the queue, the launch log
#     ./full.sh collect-s1                # collect again, copy the results into pipeline/results/stage1
#     ./full.sh gate-s1                   # evaluate the gate; ./full.sh gate-s1 --write to approve
#     ./full.sh dry-s1                    # prepare the inputs and scripts, submit nothing
#
# submit-s1 sends one chain of jobs and returns at once:
#   1. the build of patchy_md on a compute node (BUILD_PARTITION, BUILD_CPUS,
#      BUILD_RUSTFLAGS; the crates are fetched here first)
#   2. the verification (Rust and Python test suites), after 1 succeeded
#   3. the MC array: 240 runs (D = 2, 3, 4 x dW = 6.5, 7, 8, 9 x rho* = 0.005,
#      0.01, 0.02, 0.05 x 4 replicas, N = 1000, plus the finite-size series),
#      CORES_PER_JOB runs side by side per array element, after 2 succeeded
#   4. a follow-up job: resubmits unfinished runs (they continue from their
#      checkpoints), collects, submits the 12 time-step scans, and after
#      them collects and evaluates the gate (NOT written: ./full.sh gate-s1
#      --write after reviewing the report).
# Running submit-s1 again is safe: existing inputs are kept, completed runs
# are skipped, unfinished ones continue.
#
# The runs go to $RUNS_ROOT/patchy-pipeline (scratch: not backed up),
# the build to $RUNS_ROOT/cargo-target, the binary to $RUNS_ROOT/bin/patchy_md.
# S1_MC_ARGS / S1_TIMESTEP_ARGS add arguments to stage1.py prepare-mc /
# prepare-timestep, e.g. S1_MC_ARGS="--families 3 --barriers 7 9" ./full.sh submit-s1
here=$(cd "$(dirname "$0")" && pwd)
cd "$here" || exit 1
source runs/config.sh
[ -f "$HOME/.cargo/env" ] && source "$HOME/.cargo/env"
set -uo pipefail

# runs/config.sh -> the pipeline's environment (pipeline/slurm/env.sh)
case $CLUSTER in
    delftblue | snellius) export PATCHY_CLUSTER=$CLUSTER ;;
    *) export PATCHY_CLUSTER=local ;;
esac
export PATCHY_REPO="$here"
export PATCHY_ACCOUNT="$ACCOUNT"
export PATCHY_PARTITION="$PARTITION"
export PATCHY_CORES="$CORES_PER_JOB"
export PATCHY_MAX_HOURS="$MAX_JOB_HOURS"
export PATCHY_MEM_PER_CPU="$MEM_PER_CPU"
export PATCHY_MODULES="$PYTHON_MODULES"
export PATCHY_RUNS="$RUNS_ROOT/patchy-pipeline"
export PATCHY_MD="$RUNS_ROOT/bin/patchy_md"
export CARGO_TARGET_DIR="$RUNS_ROOT/cargo-target"
export CARGO_NET_OFFLINE=true  # the jobs build and test from the crates fetched here
source pipeline/slurm/env.sh
S1="$PATCHY_RUNS/stage1"
RESULTS="$here/pipeline/results/stage1"

# Python packages the stage drivers and the verification need beyond numpy
python_ok() {
    python3 -c "import numpy" 2> /dev/null || {
        echo "full.sh: python3 has no numpy (PYTHON_MODULES in runs/config.sh)" >&2
        return 1
    }
    local pkg
    for pkg in pytest matplotlib; do
        if ! python3 -c "import $pkg" 2> /dev/null; then
            echo "full.sh: installing $pkg for this user (python3 -m pip install --user $pkg)"
            python3 -m pip install --user --quiet "$pkg" ||
                { echo "full.sh: could not install $pkg" >&2; [ "$pkg" = matplotlib ] || return 1; }
        fi
    done
}

common_opts() {
    local out=()
    mapfile -t out < <(slurm_common)
    printf '%s\n' "${out[@]+"${out[@]}"}"
}

submit_s1() {  # extra arguments go to launch_stage1.sh (e.g. --dry-run)
    python_ok || exit 1
    command -v cargo > /dev/null || { echo "full.sh: no cargo: run runs/setup.sh once (it installs Rust)" >&2; exit 1; }
    echo "== cluster $CLUSTER: partition $PARTITION, $CORES_PER_JOB cores per job, ${ACCOUNT:-default account}, jobs <= ${MAX_JOB_HOURS} h"
    echo "== runs: $PATCHY_RUNS; binary: $PATCHY_MD; commit $(git rev-parse --short HEAD)"
    mkdir -p "$S1/tasks/logs"
    CARGO_NET_OFFLINE=false cargo fetch || { echo "full.sh: cargo fetch failed" >&2; exit 1; }
    local dry=0 a
    for a in "$@"; do [ "$a" = --dry-run ] && dry=1; done
    local launch=(pipeline/slurm/launch_stage1.sh)
    [ -n "${S1_MC_ARGS:-}" ] && launch+=(--mc-args "$S1_MC_ARGS")
    [ -n "${S1_TIMESTEP_ARGS:-}" ] && launch+=(--timestep-args "$S1_TIMESTEP_ARGS")
    if [ $dry -eq 1 ]; then
        "${launch[@]}" --after none --dry-run
        return
    fi
    local opts jb
    mapfile -t opts < <(common_opts)
    jb=$(sbatch --parsable ${opts[@]+"${opts[@]}"} --partition="$BUILD_PARTITION" --cpus-per-task="$BUILD_CPUS" \
        --ntasks=1 --mem-per-cpu=2G --time=00:45:00 --job-name=patchy-build \
        --output="$S1/tasks/logs/build_%j.out" pipeline/slurm/build_patchy.slurm) ||
        { echo "full.sh: the build job was not accepted" >&2; exit 1; }
    echo "== build job $jb"
    "${launch[@]}" --after "$jb" "$@"
}

status_s1() {
    if [ -d "$S1/tasks" ]; then python3 pipeline/stage1.py status; else echo "no stage 1 under $S1"; fi
    [ -f "$S1/tasks/launch.log" ] && { echo; tail -5 "$S1/tasks/launch.log"; }
    if command -v squeue > /dev/null; then
        echo
        squeue --me --format="%.18i %.20j %.8T %.10M %.10l %R"
    fi
}

copy_results() {
    mkdir -p "$RESULTS"
    local f
    for f in report.md summary.json verification.json gate_evaluation.txt; do
        [ -f "$S1/$f" ] && cp "$S1/$f" "$RESULTS/"
    done
    [ -d "$S1/figures" ] && mkdir -p "$RESULTS/figures" && cp "$S1"/figures/*.{png,csv} "$RESULTS/figures/" 2> /dev/null
    echo "results copied to pipeline/results/stage1 (commit them: scratch is cleaned)"
}

case ${1:-} in
    submit-s1) shift; submit_s1 "$@" ;;
    dry-s1) shift; submit_s1 --dry-run "$@" ;;
    status-s1) status_s1 ;;
    collect-s1) python3 pipeline/stage1.py collect && copy_results ;;
    gate-s1) shift; python3 pipeline/stage1.py gate "$@" | tee "$S1/gate_evaluation.txt"; copy_results ;;
    *)
        echo "usage: ./full.sh submit-s1 | dry-s1 | status-s1 | collect-s1 | gate-s1 [--write]" >&2
        exit 1
        ;;
esac
