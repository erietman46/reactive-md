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
#     ./full.sh cancel-s1                 # cancel the queued Stage 1 jobs (not the PatchyLJ ones)
#     ./full.sh resume-s1                 # MC done: rebuild, rerun the unfinished time-step scans, finish
#     ./full.sh extend-s1                 # revised validation: extend undersampled MC, more replicas,
#                                         # finite-size series of D2/D4, then the two-part evaluation
#     ./full.sh gate-s1 --write           # approve Stage 1 (common density rho* = 0.005, the default policy)
#     ./full.sh submit-s2                 # Stage 2 MD pilots at the approved production density
#     ./full.sh extend-s2                 # more rounds of pilot extension (after submit-s2 stopped)
#     ./full.sh status-s2 | collect-s2 | gate-s2 [--write] | cancel-s2
#     ./full.sh submit-s3                 # Stage 3 production, phase 1 (needs the APPROVED plan
#                                         # pipeline/gates/stage3_plan.json); stops after phase 1
#     ./full.sh extend-s3 2               # phase 2 (to 2.5 %), after reviewing phase 1
#     ./full.sh status-s3 | collect-s3 | cancel-s3
#     ./full.sh gkcheck-s3 [--states MODEL...]   (read-only Green-Kubo cutoff check, login node)
#     ./full.sh helfand-s3 [--states MODEL...] [--out DIR]   (the same with the Einstein-Helfand analysis, batch job)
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
export PATCHY_PYLIB="$PATCHY_RUNS/pylib"  # Python packages installed here (env.sh: PYTHONPATH)
mkdir -p "$PATCHY_PYLIB"
source pipeline/slurm/env.sh
S1="$PATCHY_RUNS/stage1"
S2="$PATCHY_RUNS/stage2"
RESULTS="$here/pipeline/results/stage1"
RESULTS2="$here/pipeline/results/stage2"
S3="$PATCHY_RUNS/stage3"
RESULTS3="$here/pipeline/results/stage3"

# Python packages the stage drivers and the verification need beyond numpy:
# pytest (required) and matplotlib (the figures; skipped without it). Tried
# in turn: the cluster's module py-NAME, pip into $PATCHY_PYLIB, and for
# pytest its pure-Python wheels from PyPI (pipeline/slurm/fetch_wheels.py:
# the python module of DelftBlue's 2026 stack has no pip).
have() { python3 -c "import $1" 2> /dev/null; }
get_pkg() {
    local pkg=$1
    if type module > /dev/null 2>&1 && module load "py-$pkg" > /dev/null 2>&1; then
        if have "$pkg" && have numpy; then
            export PATCHY_MODULES="$PATCHY_MODULES py-$pkg"  # the jobs load it too
            echo "full.sh: $pkg from the module py-$pkg"
            return 0
        fi
        module unload "py-$pkg" > /dev/null 2>&1
    fi
    if python3 -m pip --version > /dev/null 2>&1; then
        python3 -m pip install --quiet --target "$PATCHY_PYLIB" "$pkg" && have "$pkg" &&
            { echo "full.sh: $pkg installed with pip into $PATCHY_PYLIB"; return 0; }
    fi
    if [ "$pkg" = pytest ]; then
        python3 pipeline/slurm/fetch_wheels.py "$PATCHY_PYLIB" pytest && have pytest && return 0
    fi
    return 1
}
python_ok() {
    have numpy || {
        echo "full.sh: python3 ($(command -v python3)) has no numpy (PYTHON_MODULES in runs/config.sh)" >&2
        return 1
    }
    have pytest || get_pkg pytest || {
        echo "full.sh: could not install pytest (needed by the verification job)" >&2
        return 1
    }
    have matplotlib || get_pkg matplotlib ||
        echo "full.sh: no matplotlib (no module py-matplotlib, no pip): the figures are skipped; the reports and summaries are complete" >&2
    return 0
}

common_opts() {
    local out=()
    mapfile -t out < <(slurm_common)
    printf '%s\n' "${out[@]+"${out[@]}"}"
}

# the build of patchy_md on a compute node; prints the job id
build_job() {
    local opts
    mapfile -t opts < <(common_opts)
    sbatch --parsable ${opts[@]+"${opts[@]}"} --partition="$BUILD_PARTITION" --cpus-per-task="$BUILD_CPUS" \
        --ntasks=1 --mem-per-cpu=2G --time=00:45:00 --job-name=patchy-build \
        --output="$S1/tasks/logs/build_%j.out" pipeline/slurm/build_patchy.slurm ||
        { echo "full.sh: the build job was not accepted" >&2; return 1; }
}

# Continue a Stage 1 whose MC is complete but whose time-step scans are not
# (or must be redone): rebuild, prepare the scans again (finished ones are
# kept, interrupted ones resume after their last finished sub-run), submit
# them and the follow-up job that collects, evaluates the gate and copies
# the results (as at the end of submit-s1).
resume_s1() {
    python_ok || exit 1
    command -v cargo > /dev/null || { echo "full.sh: no cargo: run runs/setup.sh once (it installs Rust)" >&2; exit 1; }
    [ -f "$S1/tasks/mc.tsv" ] && [ -f "$S1/tasks/launch.env" ] ||
        { echo "full.sh: no Stage 1 launched under $S1: ./full.sh submit-s1" >&2; exit 1; }
    python3 pipeline/slurm/pending.py "$S1/tasks/mc.tsv"
    [ $? -eq 10 ] && { echo "full.sh: MC runs are unfinished: ./full.sh submit-s1 continues them" >&2; exit 1; }
    local TIMESTEP_ARGS=""
    # shellcheck disable=SC1091
    source "$S1/tasks/launch.env"  # the cluster options of the launch (TIMESTEP_ARGS)
    CARGO_NET_OFFLINE=false cargo fetch || { echo "full.sh: cargo fetch failed" >&2; exit 1; }
    # shellcheck disable=SC2086
    python3 pipeline/stage1.py prepare-timestep $TIMESTEP_ARGS || exit 1
    python3 pipeline/slurm/pending.py "$S1/tasks/timestep.tsv"
    local opts jb jt jn
    mapfile -t opts < <(common_opts)
    jb=$(build_job) || exit 1
    local sb
    sb=$(python3 pipeline/stage1.py rerun timestep) || { echo "full.sh: no unfinished time-step scans" >&2; exit 1; }
    grep "#SBATCH --time\|#SBATCH --array\|#SBATCH --cpus" "$sb"
    jt=$(sbatch --parsable --kill-on-invalid-dep=yes --dependency=afterok:"$jb" "$sb") ||
        { scancel "$jb"; echo "full.sh: the scans were not accepted; build $jb cancelled" >&2; exit 1; }
    jn=$(sbatch --parsable ${opts[@]+"${opts[@]}"} --partition="$PARTITION" --dependency=afterany:"$jt" \
        --job-name=patchy_s1_next --time=04:00:00 --ntasks=1 --cpus-per-task=1 --mem-per-cpu=3900M \
        --output="$S1/tasks/logs/next_%j.out" pipeline/slurm/stage1_next.sh timestep 1) ||
        { scancel "$jb" "$jt"; echo "full.sh: the follow-up job was not accepted; build and scans cancelled" >&2; exit 1; }
    echo "$(date +%FT%T) resume: build $jb, time-step scans $jt, follow-up $jn (commit $(git rev-parse --short HEAD))" |
        tee -a "$S1/tasks/launch.log"
}

# The revised Stage 1 validation (2026-12-20): rebuild (the MC extension needs
# the current patchy_md), verify, then rounds of stage1.py extend-mc (runs with
# fewer than 200 effective samples continue from their checkpoints, states
# with a large pooled error get more replicas, the finite-size series of
# D2_dW7 and D4_dW7 are added; rho* = 0.05 is not extended), each followed by
# a check job; after the last round: collect, the two-part evaluation, the
# results copied to pipeline/results/stage1 (the gate is NOT written).
# S1_EXTEND_ARGS adds arguments to extend-mc (e.g. "--max-replicas 8").
extend_s1() {
    python_ok || exit 1
    command -v cargo > /dev/null || { echo "full.sh: no cargo: run runs/setup.sh once (it installs Rust)" >&2; exit 1; }
    [ -f "$S1/tasks/mc.tsv" ] && [ -f "$S1/tasks/launch.env" ] ||
        { echo "full.sh: no Stage 1 launched under $S1: ./full.sh submit-s1" >&2; exit 1; }
    python3 pipeline/slurm/pending.py "$S1/tasks/mc.tsv"
    [ $? -eq 10 ] && { echo "full.sh: MC runs of the first campaign are unfinished: ./full.sh submit-s1 continues them" >&2; exit 1; }
    CARGO_NET_OFFLINE=false cargo fetch || { echo "full.sh: cargo fetch failed" >&2; exit 1; }
    export EXTEND_ARGS="${S1_EXTEND_ARGS:-}"  # the jobs inherit the environment
    # a new launch continues the round numbering of the earlier ones (their
    # task lists mc2rN.tsv are kept) and runs at most MAX_ROUNDS (4) rounds
    local first=1 f n
    for f in "$S1"/tasks/mc2r*.tsv; do
        n=${f##*/mc2r}
        n=${n%.tsv}
        [[ $n =~ ^[0-9]+$ ]] && [ "$n" -ge "$first" ] && first=$((n + 1))
    done
    export EXTEND_LAST_ROUND=$((first + ${MAX_ROUNDS:-4} - 1))
    local opts jb jv jx
    mapfile -t opts < <(common_opts)
    jb=$(build_job) || exit 1
    jv=$(sbatch --parsable ${opts[@]+"${opts[@]}"} --partition="$PARTITION" --kill-on-invalid-dep=yes \
        --dependency=afterok:"$jb" --job-name=patchy_s1_verify --time=02:00:00 --ntasks=1 --cpus-per-task=8 \
        --mem-per-cpu=2G --output="$S1/tasks/logs/verify_%j.out" pipeline/slurm/stage1_next.sh verify) ||
        { scancel "$jb"; echo "full.sh: the verification job was not accepted; build $jb cancelled" >&2; exit 1; }
    jx=$(sbatch --parsable ${opts[@]+"${opts[@]}"} --partition="$PARTITION" --kill-on-invalid-dep=yes \
        --dependency=afterok:"$jv" --job-name=patchy_s1_next --time=04:00:00 --ntasks=1 --cpus-per-task=1 \
        --mem-per-cpu=3900M --output="$S1/tasks/logs/next_%j.out" pipeline/slurm/stage1_next.sh extend "$first") ||
        { scancel "$jb" "$jv"; echo "full.sh: the extension job was not accepted; build and verification cancelled" >&2; exit 1; }
    echo "$(date +%FT%T) extend: build $jb, verify $jv, extension rounds $first-$EXTEND_LAST_ROUND from job $jx (commit $(git rev-parse --short HEAD))" |
        tee -a "$S1/tasks/launch.log"
    echo "follow: ./full.sh status-s1; the plan of each round is in $S1/tasks/logs/next_*.out"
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
    local jb
    jb=$(build_job) || exit 1
    echo "== build job $jb"
    "${launch[@]}" --after "$jb" "$@" || {
        # launch_stage1.sh cancels what it queued; the build is ours
        scancel "$jb" 2> /dev/null
        echo "full.sh: the launch failed; build job $jb cancelled, nothing of Stage 1 is queued" >&2
        exit 1
    }
}

# the Stage 1 jobs of this user (by job name; the PatchyLJ jobs are not touched)
S1_JOBS='^(patchy-build|patchy_s1_verify|patchy_s1_next|patchy_(mc|mc2r[0-9]+|timestep)(_rerun)?)$'
cancel_s1() {
    local ids
    ids=$(squeue --me -h -o "%i %j" | awk -v re="$S1_JOBS" '$2 ~ re {print $1}')
    if [ -z "$ids" ]; then echo "no Stage 1 jobs queued"; return; fi
    echo "cancelling: $(echo "$ids" | tr '\n' ' ')"
    # shellcheck disable=SC2086
    scancel $ids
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
    for f in report.md summary.json verification.json gate_evaluation.txt validation_report.md validation.json \
        equilibrium_reference.json; do
        [ -f "$S1/$f" ] && cp "$S1/$f" "$RESULTS/"
    done
    [ -d "$S1/figures" ] && mkdir -p "$RESULTS/figures" && cp "$S1"/figures/*.{png,csv} "$RESULTS/figures/" 2> /dev/null
    echo "results copied to pipeline/results/stage1 (commit them: scratch is cleaned)"
}

# Stage 2 (2026-12-21): MD pilots of the Stage-1-approved production states
# (rho* = 0.005, all 12 models, N = 1000, 4 replicas from distinct Stage-1 MC
# states) and the size series of D2/D3/D4_dW7 (N = 2000, 4096, 8000), then up
# to MAX_ROUNDS rounds of stage2.py extend-md (unresolved pilots continue from
# their checkpoints, within the per-replica budget), then collect and the
# Stage-2 gate evaluation (NOT written). Needs pipeline/gates/stage1.json with
# ready_for_stage2 (./full.sh gate-s1 --write, committed and pulled).
# S2_PILOT_ARGS / S2_EXTEND_ARGS add arguments to stage2.py prepare / extend-md
# (e.g. S2_EXTEND_ARGS="--budget 400").
stage1_approved() {
    python3 -c '
import json, sys
try:
    g = json.load(open("pipeline/gates/stage1.json"))
except Exception:
    sys.exit("full.sh: no pipeline/gates/stage1.json: approve Stage 1 first (./full.sh gate-s1 --write), commit, pull")
if not g.get("ready_for_stage2"):
    sys.exit("full.sh: pipeline/gates/stage1.json is not ready_for_stage2")
n = sum(e.get("role") == "production" for e in g.get("approved", []))
print("Stage-1 gate: policy %s, rho* %s, dt %s, %d production states"
      % (g.get("density_policy"), g.get("production_density"), g.get("dt"), n))
'
}

s2_launch() {  # s2_launch FIRST_ROUND (0: prepare and submit the pilots)
    python_ok || exit 1
    command -v cargo > /dev/null || { echo "full.sh: no cargo: run runs/setup.sh once (it installs Rust)" >&2; exit 1; }
    stage1_approved || exit 1
    mkdir -p "$S2/tasks/logs"
    CARGO_NET_OFFLINE=false cargo fetch || { echo "full.sh: cargo fetch failed" >&2; exit 1; }
    export S2_EXTEND_ARGS="${S2_EXTEND_ARGS:-}"  # the jobs inherit the environment
    local first=$1
    export S2_LAST_ROUND=$((first + ${MAX_ROUNDS:-4}))
    [ "$first" -gt 0 ] && S2_LAST_ROUND=$((first + ${MAX_ROUNDS:-4} - 1))
    local opts jb jp jn sb
    mapfile -t opts < <(common_opts)
    if [ "$first" -eq 0 ]; then
        # shellcheck disable=SC2086
        python3 pipeline/stage2.py prepare ${S2_PILOT_ARGS:-} > /dev/null ||
            { echo "full.sh: stage2.py prepare failed" >&2; exit 1; }
        sb=$(python3 pipeline/stage2.py rerun pilot) ||
            { echo "full.sh: every pilot is complete: ./full.sh extend-s2 continues with the extension rounds" >&2; exit 1; }
        grep "#SBATCH --time\|#SBATCH --array\|#SBATCH --cpus" "$sb"
    fi
    jb=$(build_job) || exit 1
    if [ "$first" -eq 0 ]; then
        jp=$(sbatch --parsable --kill-on-invalid-dep=yes --dependency=afterok:"$jb" "$sb") ||
            { scancel "$jb"; echo "full.sh: the pilot array was not accepted; build $jb cancelled" >&2; exit 1; }
        jn=$(sbatch --parsable ${opts[@]+"${opts[@]}"} --partition="$PARTITION" --dependency=afterany:"$jp" \
            --job-name=patchy_s2_next --time=04:00:00 --ntasks=1 --cpus-per-task=2 --mem-per-cpu=3900M \
            --output="$S2/tasks/logs/next_%j.out" pipeline/slurm/stage2_next.sh pilot 1 0) ||
            { scancel "$jb" "$jp"; echo "full.sh: the follow-up job was not accepted; build and pilots cancelled" >&2; exit 1; }
        echo "$(date +%FT%T) submit-s2: build $jb, pilots $jp, follow-up $jn, extension rounds 1-$S2_LAST_ROUND (commit $(git rev-parse --short HEAD))" |
            tee -a "$S2/tasks/launch.log"
    else
        jn=$(sbatch --parsable ${opts[@]+"${opts[@]}"} --partition="$PARTITION" --kill-on-invalid-dep=yes \
            --dependency=afterok:"$jb" --job-name=patchy_s2_next --time=04:00:00 --ntasks=1 --cpus-per-task=2 \
            --mem-per-cpu=3900M --output="$S2/tasks/logs/next_%j.out" pipeline/slurm/stage2_next.sh extend 1 "$first") ||
            { scancel "$jb"; echo "full.sh: the extension job was not accepted; build $jb cancelled" >&2; exit 1; }
        echo "$(date +%FT%T) extend-s2: build $jb, extension rounds $first-$S2_LAST_ROUND from job $jn (commit $(git rev-parse --short HEAD))" |
            tee -a "$S2/tasks/launch.log"
    fi
    echo "follow: ./full.sh status-s2; the plan of each round is in $S2/tasks/logs/next_*.out"
}

extend_s2() {
    [ -f "$S2/tasks/pilot.tsv" ] || { echo "full.sh: no Stage 2 pilots under $S2: ./full.sh submit-s2" >&2; exit 1; }
    local first=1 f n
    for f in "$S2"/tasks/pilotr*.tsv; do
        n=${f##*/pilotr}
        n=${n%.tsv}
        [[ $n =~ ^[0-9]+$ ]] && [ "$n" -ge "$first" ] && first=$((n + 1))
    done
    s2_launch "$first"
}

S2_JOBS='^(patchy_s2_next|patchy_pilot(r[0-9]+)?(_rerun)?)$'
cancel_s2() {
    local ids
    ids=$(squeue --me -h -o "%i %j" | awk -v re="$S2_JOBS" '$2 ~ re {print $1}')
    if [ -z "$ids" ]; then echo "no Stage 2 jobs queued"; return; fi
    echo "cancelling: $(echo "$ids" | tr '\n' ' ')"
    # shellcheck disable=SC2086
    scancel $ids
}

status_s2() {
    if [ -d "$S2/tasks" ]; then python3 pipeline/stage2.py status; else echo "no stage 2 under $S2"; fi
    [ -f "$S2/tasks/launch.log" ] && { echo; tail -5 "$S2/tasks/launch.log"; }
    if command -v squeue > /dev/null; then
        echo
        squeue --me --format="%.18i %.20j %.8T %.10M %.10l %R"
    fi
}

copy_results2() {
    mkdir -p "$RESULTS2"
    local f
    for f in report.md summary.json gate_evaluation.txt; do
        [ -f "$S2/$f" ] && cp "$S2/$f" "$RESULTS2/"
    done
    [ -d "$S2/figures" ] && mkdir -p "$RESULTS2/figures" && cp "$S2"/figures/*.{png,csv} "$RESULTS2/figures/" 2> /dev/null
    echo "results copied to pipeline/results/stage2 (commit them: scratch is cleaned)"
}

# Stage 3 (2026-12-28, scope A): production of D, eta, lambda and the reaction
# kinetics of all 12 models (rho* = 0.005, T* = 1, dt* = 5e-5, N = 1000,
# 8 replicas; the Stage-2 pilots are copied and continued) plus the size
# comparison N = 8000 of D2/D3/D4_dW7. Phase 1 to 5 %, up to MAX_ROUNDS
# extension rounds, collect; the chain STOPS there for review. extend-s3 2
# runs phase 2 (to 2.5 %). Needs the approved plan pipeline/gates/stage3_plan.json
# (criteria: pipeline/patchy/plan3.py) and the Stage-2 closure gates/stage2.json.
s3_launch() {  # s3_launch PHASE FIRST_ROUND (1 0: prepare and submit phase 1)
    python_ok || exit 1
    command -v cargo > /dev/null || { echo "full.sh: no cargo: run runs/setup.sh once (it installs Rust)" >&2; exit 1; }
    local phase=$1 first=$2 opts jb jp jn sb
    export MAX_ROUNDS=${MAX_ROUNDS:-4}
    if [ "$first" -gt "$MAX_ROUNDS" ]; then
        echo "full.sh: phase $phase already ran $MAX_ROUNDS rounds (max_rounds_per_phase of the plan)" >&2
        exit 1
    fi
    mkdir -p "$S3/tasks/logs"
    CARGO_NET_OFFLINE=false cargo fetch || { echo "full.sh: cargo fetch failed" >&2; exit 1; }
    mapfile -t opts < <(common_opts)
    if [ "$first" -eq 0 ]; then
        python3 pipeline/stage3.py prepare > /dev/null || { echo "full.sh: stage3.py prepare failed (approved plan?)" >&2; exit 1; }
        sb=$(python3 pipeline/stage3.py rerun p1) ||
            { echo "full.sh: every phase-1 run is complete: ./full.sh extend-s3 1 continues" >&2; exit 1; }
        grep "#SBATCH --time\|#SBATCH --array\|#SBATCH --cpus" "$sb"
    else
        python3 pipeline/stage3.py extend --phase "$phase" --campaign "p${phase}r${first}" --dry-run || exit 1
    fi
    jb=$(build_job) || exit 1
    if [ "$first" -eq 0 ]; then
        jp=$(sbatch --parsable --kill-on-invalid-dep=yes --dependency=afterok:"$jb" "$sb") ||
            { scancel "$jb"; echo "full.sh: the phase-1 array was not accepted; build $jb cancelled" >&2; exit 1; }
        jn=$(sbatch --parsable ${opts[@]+"${opts[@]}"} --partition="$PARTITION" --dependency=afterany:"$jp" \
            --job-name=patchy_s3_next --time=04:00:00 --ntasks=1 --cpus-per-task=2 --mem-per-cpu=3900M \
            --output="$S3/tasks/logs/next_%j.out" pipeline/slurm/stage3_next.sh run 1 1 0) ||
            { scancel "$jb" "$jp"; echo "full.sh: the follow-up job was not accepted; build and array cancelled" >&2; exit 1; }
        echo "$(date +%FT%T) submit-s3: build $jb, phase 1 $jp, follow-up $jn, rounds 1-$MAX_ROUNDS (commit $(git rev-parse --short HEAD))" |
            tee -a "$S3/tasks/launch.log"
    else
        jn=$(sbatch --parsable ${opts[@]+"${opts[@]}"} --partition="$PARTITION" --kill-on-invalid-dep=yes \
            --dependency=afterok:"$jb" --job-name=patchy_s3_next --time=04:00:00 --ntasks=1 --cpus-per-task=2 \
            --mem-per-cpu=3900M --output="$S3/tasks/logs/next_%j.out" pipeline/slurm/stage3_next.sh extend "$phase" "$first") ||
            { scancel "$jb"; echo "full.sh: the extension job was not accepted; build $jb cancelled" >&2; exit 1; }
        echo "$(date +%FT%T) extend-s3: build $jb, phase $phase rounds $first-$MAX_ROUNDS from job $jn (commit $(git rev-parse --short HEAD))" |
            tee -a "$S3/tasks/launch.log"
    fi
    echo "follow: ./full.sh status-s3; the plan of each round is in $S3/tasks/logs/next_*.out"
}

extend_s3() {  # extend_s3 PHASE
    local phase=${1:-2} first=1 f n
    [ -f "$S3/tasks/p1.tsv" ] || { echo "full.sh: no Stage 3 runs under $S3: ./full.sh submit-s3" >&2; exit 1; }
    [[ $phase =~ ^[12]$ ]] || { echo "full.sh: extend-s3 1 | 2" >&2; exit 1; }
    for f in "$S3"/tasks/p"${phase}"r*.tsv; do
        n=${f##*/p${phase}r}
        n=${n%.tsv}
        [[ $n =~ ^[0-9]+$ ]] && [ "$n" -ge "$first" ] && first=$((n + 1))
    done
    s3_launch "$phase" "$first"
}

S3_JOBS='^(patchy_s3_next|patchy_p[12](r[0-9]+)?(_rerun)?)$'
cancel_s3() {
    local ids
    ids=$(squeue --me -h -o "%i %j" | awk -v re="$S3_JOBS" '$2 ~ re {print $1}')
    if [ -z "$ids" ]; then echo "no Stage 3 jobs queued"; return; fi
    echo "cancelling: $(echo "$ids" | tr '\n' ' ')"
    # shellcheck disable=SC2086
    scancel $ids
}

status_s3() {
    if [ -d "$S3/tasks" ]; then python3 pipeline/stage3.py status; else echo "no stage 3 under $S3"; fi
    [ -f "$S3/tasks/launch.log" ] && { echo; tail -5 "$S3/tasks/launch.log"; }
    if command -v squeue > /dev/null; then
        echo
        squeue --me --format="%.18i %.20j %.8T %.10M %.10l %R"
    fi
}

collect_s3() {
    python3 pipeline/stage3.py collect || exit 1
    mkdir -p "$RESULTS3/latest"
    local f
    for f in report.md summary.json; do
        [ -f "$S3/$f" ] && cp "$S3/$f" "$RESULTS3/latest/"
    done
    echo "results copied to pipeline/results/stage3/latest (commit them: scratch is cleaned)"
}

gkcheck_s3() {  # read-only Green-Kubo cutoff check of the finished Stage-3 states
    python_ok || exit 1
    python3 pipeline/gk_check.py "$@" || exit 1
    echo "written to pipeline/results/stage3/gkcheck (commit and push it)"
}

helfand_s3() {  # the same check with the Einstein-Helfand analysis, as a batch job (reads the stress series)
    local opts j
    mapfile -t opts < <(common_opts)
    mkdir -p "$S3/tasks/logs"
    j=$(sbatch --parsable ${opts[@]+"${opts[@]}"} --partition="$PARTITION" --job-name=patchy_helfand \
        --time=03:00:00 --ntasks=1 --cpus-per-task=2 --mem-per-cpu=3900M \
        --output="$S3/tasks/logs/helfand_%j.out" pipeline/slurm/gkcheck.sh --helfand "$@") ||
        { echo "full.sh: the Helfand job was not accepted" >&2; exit 1; }
    echo "submitted job $j (log: $S3/tasks/logs/helfand_$j.out); when squeue no longer lists it, commit and push the --out directory"
}

case ${1:-} in
    submit-s1) shift; submit_s1 "$@" ;;
    resume-s1) resume_s1 ;;
    extend-s1) extend_s1 ;;
    dry-s1) shift; submit_s1 --dry-run "$@" ;;
    status-s1) status_s1 ;;
    cancel-s1) cancel_s1 ;;
    collect-s1) python3 pipeline/stage1.py collect && copy_results ;;
    gate-s1) shift; python3 pipeline/stage1.py gate "$@" | tee "$S1/gate_evaluation.txt"; copy_results ;;
    submit-s2) s2_launch 0 ;;
    extend-s2) extend_s2 ;;
    status-s2) status_s2 ;;
    cancel-s2) cancel_s2 ;;
    collect-s2) python3 pipeline/stage2.py collect && copy_results2 ;;
    gate-s2) shift; mkdir -p "$S2"; python3 pipeline/stage2.py gate "$@" | tee "$S2/gate_evaluation.txt"; copy_results2 ;;
    submit-s3) s3_launch 1 0 ;;
    extend-s3) shift; extend_s3 "$@" ;;
    status-s3) status_s3 ;;
    cancel-s3) cancel_s3 ;;
    collect-s3) collect_s3 ;;
    gkcheck-s3) shift; gkcheck_s3 "$@" ;;
    helfand-s3) shift; helfand_s3 "$@" ;;
    *)
        echo "usage: ./full.sh submit-s1 | resume-s1 | extend-s1 | dry-s1 | status-s1 | cancel-s1 | collect-s1 | gate-s1 [--write]" >&2
        echo "       ./full.sh submit-s2 | extend-s2 | status-s2 | cancel-s2 | collect-s2 | gate-s2 [--write]" >&2
        echo "       ./full.sh submit-s3 | extend-s3 [1|2] | status-s3 | cancel-s3 | collect-s3 | gkcheck-s3 [--states ...] | helfand-s3 [--states ...] [--out DIR]" >&2
        exit 1
        ;;
esac
