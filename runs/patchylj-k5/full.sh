#!/bin/bash
# The constant-K PatchyLJ family K = 5 sigma^3 (models/patchy_lj/K5):
# task 7 (the NVE validation and the time step, isolated dimers 200 ps)
# and stage 1 (the Monte Carlo screening), full production, in two rounds,
# on DelftBlue or HAL (../config.sh), with the generators and collectors
# of runs/patchylj/. From runs/patchylj-k5/ on the login node:
#
#     ./full.sh submit        # both rounds as two jobs (../patchylj/full.slurm), b after a
#     ./full.sh status        # completed runs per campaign, the queue
#     ./full.sh collect       # collect everything again
#     ./full.sh submit-pilot  # optional: the small stage 1 pilot alone
#     ./full.sh submit-dilute # the dilute stage 1 (rounds dilute-a, then dilute-b)
#     ./full.sh collect-dilute
#
# or by hand: ./full.sh a, ./full.sh b, then submit.sh each campaign.
# LOCAL=JOBS ./full.sh local runs the pilot and task 7 here, JOBS at a
# time (run_local.sh), then collects.
#
# Every campaign goes to $RUNS_ROOT/patchylj-k5: the campaigns and the
# results of the old toys (runs/patchylj, $RUNS_ROOT/patchylj) stay as
# they are. The results go to runs/patchylj-k5/task07/RESULTS.md,
# runs/patchylj-k5/stage1/ (RESULTS.md, screening_database.json) and, for
# the pilot, runs/patchylj-k5/stage1-pilot/.
#
# Round a (no prerequisites), about 18 core-hours:
#   task07-prepare      the SVR start states of the task 7 fluids, every member
#                       (100 ps at 0.25 fs)
#   stage1-grid         the 5 members x rho* = 0.05, 0.1, 0.2, 0.3, 0.4, 0.5,
#                       0.6, N = 256, 2 replicas, T* = 1, 50 000 + 200 000
#                       cycles (70 runs)
#   stage1-size         the same points at N = 1024, 1 replica (35 runs)
# Round b (needs round a), a few core-hours:
#   task07-sweep        6 time steps x 6 systems x 5 members: the pairs 20 ps,
#                       the isolated dimer 200 ps, the fluids 100 ps (180 runs)
# Round pilot (optional, no prerequisites):
#   stage1-grid-pilot   rho* = 0.1, 0.2, 0.4, 0.6, N = 128, 2 replicas, a tenth
#                       of the cycles (40 runs)
# Round dilute-a (the dilute screening, no prerequisites), about 15 core-hours
# by the cost model (a few in practice):
#   stage1-grid-dilute  the 5 members x rho* = 0.005, 0.01, 0.02, 0.03, 0.04,
#                       N = 256, 2 replicas, 100 000 + 1 000 000 cycles (50
#                       runs); rho* = 0.05 is reused from stage1-grid
# Round dilute-b (needs dilute-a; its collect picks the densities):
#   stage1-size-dilute  N = 1024, 1 replica, at the recommended and reference
#                       densities of the strict and relaxed selections of
#                       dilute.py that lack an N = 1024 point (rho* = 0.05 is
#                       reused from stage1-size); at most 20 runs
# A dilute campaign that exists is not generated again (only its missing
# runs are run): the results stay reproducible.
#
# SUBMIT=echo ./full.sh a   prints the submissions instead of sending them.
# QUEUE=FILE ./full.sh a    appends the campaign directories to FILE.
# EXTRA="--test" adds flags to every generator (tiny runs, a check of the inputs).
set -uo pipefail
here=$(cd "$(dirname "$0")" && pwd)
cd "$here"
source ../config.sh
SUBMIT=${SUBMIT:-$here/../submit.sh}
read -r -a extra <<< "${EXTRA:-}"
ROOT="$RUNS_ROOT/patchylj-k5"
GEN="$here/../patchylj"

MODELS=(patchy:K=5,B=1.5 patchy:K=5,B=3 patchy:K=5,B=5 patchy:K=5,B=7 patchy:K=5,B=10)
FAMILY_ARGS=(--family 5 --barriers 1.5 3 5 7 10)
STAGE1_ARGS=("${FAMILY_ARGS[@]}" --series grid size --densities 0.05 0.1 0.2 0.3 0.4 0.5 0.6)
PILOT_ARGS=("${FAMILY_ARGS[@]}" --densities 0.1 0.2 0.4 0.6 --pilot --replicas 2)
CAMPAIGNS=(task07-prepare task07-sweep stage1-grid stage1-size stage1-grid-pilot stage1-grid-dilute stage1-size-dilute)
DILUTE_DENSITIES=(0.005 0.01 0.02 0.03 0.04)
DILUTE_ARGS=("${FAMILY_ARGS[@]}" --suffix dilute --eq-cycles 100000 --cycles 1000000 --frames 200)

failed=()

sb() {
    local cores=$1 hours=$2
    shift 2
    if [ "$cores" -gt "$FULL_CORES" ]; then cores=$FULL_CORES; fi
    if [ "$CLUSTER" = hal ]; then hours=$((hours * 3)); fi
    if [ "$hours" -gt "$MAX_JOB_HOURS" ]; then hours=$MAX_JOB_HOURS; fi
    local common
    mapfile -t common < <(slurm_common)
    sbatch --parsable "${common[@]}" --partition="$FULL_PARTITION" --cpus-per-task="$cores" \
        --time="$(printf '%02d:00:00' "$hours")" "$@"
}

# gen DIR CAMPAIGN... -- ARGS: the generator of runs/patchylj/DIR with ARGS
# (campaigns under $ROOT), then submit.sh (or the QUEUE file) per CAMPAIGN.
gen() {
    local dir=$1; shift
    local camps=()
    while [ "$1" != "--" ]; do camps+=("$1"); shift; done
    shift
    echo "== $dir: make_inputs.py $* --root $ROOT ${extra[*]}"
    if ! (cd "$GEN/$dir" && python3 make_inputs.py "$@" --root "$ROOT" "${extra[@]}"); then
        failed+=("$dir $*")
        return
    fi
    for camp in "${camps[@]}"; do
        if [ -n "${QUEUE:-}" ]; then
            echo "$ROOT/$camp" >> "$QUEUE"
        else
            "$SUBMIT" "$ROOT/$camp" || failed+=("submit $camp")
        fi
    done
}

round_a() {
    gen task07-nve-validation task07-prepare -- prepare --models "${MODELS[@]}"
    gen stage1-screening stage1-grid stage1-size -- "${STAGE1_ARGS[@]}"
}

round_pilot() {
    gen stage1-screening stage1-grid-pilot -- "${PILOT_ARGS[@]}"
}

# once CAMPAIGN DIR -- ARGS: gen, unless CAMPAIGN exists: then only queue or
# submit it again (its completed runs are skipped).
once() {
    local camp=$1
    if [ -f "$ROOT/$camp/manifest.json" ]; then
        echo "== $camp exists: not generated again"
        if [ -n "${QUEUE:-}" ]; then echo "$ROOT/$camp" >> "$QUEUE"; else "$SUBMIT" "$ROOT/$camp" || failed+=("submit $camp"); fi
        return
    fi
    shift
    gen "$@"
}

round_dilute_a() {
    once stage1-grid-dilute stage1-screening stage1-grid-dilute -- "${DILUTE_ARGS[@]}" --series grid \
        --densities "${DILUTE_DENSITIES[@]}"
}

# The N = 1024 check of the densities the dilute collect recommends.
round_dilute_b() {
    if [ -f "$ROOT/stage1-size-dilute/manifest.json" ]; then
        once stage1-size-dilute
        return
    fi
    local dens
    dens=$(cd "$GEN/stage1-screening" && python3 dilute.py $(dilute_campaigns) --print-validate) || {
        failed+=("dilute.py --print-validate"); return; }
    if [ -z "$dens" ]; then
        echo "== dilute-b: no density to check at N = 1024 (see runs/patchylj-k5/stage1-dilute/RESULTS.md)"
        return
    fi
    echo "== dilute-b: N = 1024 at rho* = $dens"
    # shellcheck disable=SC2086
    gen stage1-screening stage1-size-dilute -- "${DILUTE_ARGS[@]}" --series size --densities $dens
}

dilute_campaigns() {
    local c
    for c in stage1-grid-dilute stage1-size-dilute stage1-grid stage1-size; do
        if [ -f "$ROOT/$c/manifest.json" ]; then echo "$ROOT/$c"; fi
    done
}

collect_dilute() {
    if [ ! -f "$ROOT/stage1-grid-dilute/manifest.json" ]; then echo "== dilute: no stage1-grid-dilute under $ROOT"; return; fi
    # shellcheck disable=SC2046
    COLLECTOR=dilute.py collect_one stage1-dilute stage1-screening $(dilute_campaigns) --rho-max 0.05 --plots \
        --results-dir "$here/stage1-dilute"
    echo "Results: runs/patchylj-k5/stage1-dilute/ (RESULTS.md, dilute_database.json, plots/)"
}

round_b() {
    gen task07-nve-validation task07-sweep -- sweep --models "${MODELS[@]}" --durations dimer=200
}

logs="$ROOT/collect-full"
# collect_one NAME DIR ARGS: DIR's collect.py (COLLECTOR=dilute.py: that script) with ARGS.
collect_one() {
    local name=$1 dir=$2 script=${COLLECTOR:-collect.py}
    shift 2
    mkdir -p "$logs"
    echo "== $name: $script $*"
    if (cd "$GEN/$dir" && python3 "$script" "$@" > "$logs/$name.log" 2>&1); then
        echo "   ok: $logs/$name.log"
    else
        tail -5 "$logs/$name.log" | sed 's/^/   /'
        failed+=("$name (see $logs/$name.log)")
    fi
}

collect_stage1() {
    local camps=()
    for c in stage1-grid stage1-size; do
        if [ -f "$ROOT/$c/manifest.json" ]; then camps+=("$ROOT/$c"); fi
    done
    if [ ${#camps[@]} -gt 0 ]; then
        collect_one stage1 stage1-screening "${camps[@]}" --update-results --plots --results-dir "$here/stage1"
    else
        echo "== stage1: no production campaigns under $ROOT"
    fi
    if [ -f "$ROOT/stage1-grid-pilot/manifest.json" ]; then
        collect_one stage1-pilot stage1-screening "$ROOT/stage1-grid-pilot" --update-results --plots \
            --results-dir "$here/stage1-pilot"
    fi
}

collect_b() {
    if [ ! -f "$ROOT/task07-sweep/manifest.json" ]; then echo "== task07: no sweep under $ROOT"; return; fi
    collect_one task07 task07-nve-validation "$ROOT/task07-sweep" --update-results --plots \
        --results "$here/task07/RESULTS.md"
    echo
    echo "Results: runs/patchylj-k5/task07/RESULTS.md, runs/patchylj-k5/stage1/ (and stage1-pilot/)"
}

collect() {
    collect_stage1
    collect_b
}

status() {
    printf "%-36s %9s %7s\n" campaign completed failed
    for name in "${CAMPAIGNS[@]}"; do
        local camp="$ROOT/$name"
        [ -f "$camp/tasks.txt" ] || continue
        local n done=0 bad=0
        n=$(grep -c . "$camp/tasks.txt")
        while read -r run; do
            if grep -qs "status *: completed" "$camp/$run/stdout.txt"; then
                done=$((done + 1))
            elif [ -s "$camp/$run/stderr.txt" ]; then
                bad=$((bad + 1))
            fi
        done < "$camp/tasks.txt"
        printf "%-36s %4d/%-4d %7d\n" "$name" "$done" "$n" "$bad"
    done
    if command -v squeue > /dev/null; then
        echo
        squeue --me --format="%.18i %.12j %.8T %.10M %.10l %R"
    fi
}

# Both rounds as two jobs of ../patchylj/full.slurm (it runs ./full.sh of
# the submit directory, this one), b starting when a has ended. Round a:
# about 18 core-hours, the longest runs (N = 1024 at rho* = 0.6) about
# 0.5 h; round b: a few core-hours, the longest run (256 monomers at
# dt* = 1.25e-4, 100 ps) about 0.5 h. A run still going 10 minutes before
# the limit stops cleanly; the same submit finishes what is left.
submit() {
    local a b
    a=$(sb "$FULL_CORES" 4 --job-name=k5-a ../patchylj/full.slurm a) || exit 1
    b=$(sb "$FULL_CORES" 4 --job-name=k5-b --dependency=afterany:"$a" ../patchylj/full.slurm b) || exit 1
    echo "round a: job $a ($FULL_CORES cores of $FULL_PARTITION, $CLUSTER)"
    echo "round b: job $b ($FULL_CORES cores), starts when $a has ended"
    echo "progress: squeue --me; tail -f full-$a.out; ./full.sh status"
}

submit_dilute() {
    local a b
    a=$(sb "$FULL_CORES" 2 --job-name=k5-dil-a ../patchylj/full.slurm dilute-a) || exit 1
    b=$(sb "$FULL_CORES" 3 --job-name=k5-dil-b --dependency=afterany:"$a" ../patchylj/full.slurm dilute-b) || exit 1
    echo "round dilute-a: job $a ($FULL_CORES cores of $FULL_PARTITION, $CLUSTER)"
    echo "round dilute-b: job $b, starts when $a has ended (the N = 1024 check of the selected densities)"
    echo "progress: squeue --me; tail -f full-$a.out; ./full.sh status"
}

# The dilute rounds here, LOCAL (default 4) runs at a time.
local_dilute() {
    local jobs=${LOCAL:-4} camp
    SUBMIT=true round_dilute_a
    ../run_local.sh "$MC_BIN" "$jobs" "$ROOT/stage1-grid-dilute" || failed+=("local stage1-grid-dilute")
    collect_dilute
    SUBMIT=true round_dilute_b
    camp="$ROOT/stage1-size-dilute"
    if [ -f "$camp/manifest.json" ]; then
        ../run_local.sh "$MC_BIN" "$jobs" "$camp" || failed+=("local stage1-size-dilute")
        collect_dilute
    fi
}

submit_pilot() {
    local a
    a=$(sb "$FULL_CORES" 1 --job-name=k5-pilot ../patchylj/full.slurm pilot) || exit 1
    echo "stage 1 pilot: job $a; progress: squeue --me; tail -f full-$a.out; ./full.sh status"
}

# The pilot and task 7 here, LOCAL (default 4) runs at a time.
local_run() {
    local jobs=${LOCAL:-4}
    if [ ! -x "$MC_BIN" ]; then
        echo "full.sh local: no binary $MC_BIN (MC_BIN=... or ../setup.sh)" >&2
        exit 1
    fi
    SUBMIT=true round_pilot
    SUBMIT=true gen task07-nve-validation task07-prepare -- prepare --models "${MODELS[@]}"
    for camp in task07-prepare stage1-grid-pilot; do
        ../run_local.sh "$MC_BIN" "$jobs" "$ROOT/$camp" || failed+=("local $camp")
    done
    collect_stage1
    SUBMIT=true round_b
    ../run_local.sh "$MC_BIN" "$jobs" "$ROOT/task07-sweep" || failed+=("local task07-sweep")
    collect_b
}

case ${1:-} in
    a) round_a ;;
    b) round_b ;;
    pilot) round_pilot ;;
    dilute-a) round_dilute_a ;;
    dilute-b) round_dilute_b ;;
    submit-dilute) submit_dilute; exit 0 ;;
    collect-dilute) collect_dilute ;;
    local-dilute) local_dilute ;;
    submit) submit; exit 0 ;;
    submit-pilot) submit_pilot; exit 0 ;;
    status) status; exit 0 ;;
    collect) collect ;;
    collect-stage1) collect_stage1 ;;
    collect-b) collect_b ;;
    local) local_run ;;
    *) echo "usage: $0 submit | submit-pilot | submit-dilute | a | b | pilot | dilute-a | dilute-b | status | collect |" \
            "collect-stage1 | collect-b | collect-dilute | local | local-dilute" >&2
       exit 2 ;;
esac
if [ ${#failed[@]} -gt 0 ]; then
    echo
    echo "full.sh: these steps failed (see the messages above):"
    printf '  %s\n' "${failed[@]}"
    exit 1
fi
