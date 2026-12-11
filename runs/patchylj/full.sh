#!/bin/bash
# The PatchyLJ reruns of task 7 (the production time step) and stage 1
# (the Monte Carlo screening), in two rounds, on DelftBlue or HAL (the
# profile of ../config.sh: CLUSTER=hal or delftblue). From runs/patchylj/
# on the login node:
#
#     ./full.sh submit     # both rounds as two jobs, b after a (full.slurm)
#     ./full.sh status     # completed runs per campaign, the queue
#     ./full.sh collect    # every collect.py again (full.slurm does it at the end)
#     ./full.sh submit-s1x # the extra stage 1 series (distance, minimum), then stage 1 collected again
#
# or a round by hand: ./full.sh a, ./full.sh b (generate, then submit.sh
# each campaign as job arrays: on HAL one run per core of the serial
# queue).
#
# Every campaign goes to $RUNS_ROOT/patchylj (the KickAnchored campaigns
# stay in $RUNS_ROOT itself).
#
# Round a (no prerequisites):
#   task07-prepare   the SVR start states of the task 7 fluids
#   stage1-grid      D = 4, 6 x B = 3, 4, 5, 6, 7, 10 x rho* = 0.005, 0.0075,
#                    0.01, 0.0125, 0.015, 0.02, 0.05; N = 256, 2 replicas,
#                    T* = 1 (168 runs): the points of the full KickAnchored
#                    stage 1 (its rounds a and s1x)
#   stage1-size      the same points at N = 1024, 1 replica (84 runs)
# Round b (needs round a):
#   task07-sweep     6 time steps x 6 systems x 3 models: 20 ps isolated,
#                    100 ps periodic
# Round s1x (no prerequisites): the stage 1 series distance (the
# distance-only bond criterion) and minimum (B = 2).
#
# SUBMIT=echo ./full.sh a   prints the submissions instead of sending them.
# QUEUE=FILE ./full.sh a    appends the campaign directories to FILE
#                           (full.slurm runs them in its own allocation).
# EXTRA="--test" adds flags to every generator (the local check: tiny runs).
set -uo pipefail
here=$(cd "$(dirname "$0")" && pwd)
cd "$here"
source ../config.sh
SUBMIT=${SUBMIT:-$here/../submit.sh}
read -r -a extra <<< "${EXTRA:-}"
ROOT="$RUNS_ROOT/patchylj"

STAGE1_ARGS=(--depths 4 6 --barriers 3 4 5 6 7 10 --densities 0.005 0.0075 0.01 0.0125 0.015 0.02 0.05)
CAMPAIGNS=(task07-prepare task07-sweep stage1-grid stage1-size stage1-distance stage1-minimum)

failed=()

# sb CORES HOURS ARGS...: sbatch --parsable of full.slurm with the account,
# partition and node constraint of ../config.sh (FULL_PARTITION), CORES
# cores (at most FULL_CORES) and a time limit of HOURS on DelftBlue; on
# HAL, whose CPUs may be slower and whose limit is 168 h, three times HOURS.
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
# (campaigns under $ROOT), then submit.sh (or the QUEUE file) for every
# CAMPAIGN.
gen() {
    local dir=$1; shift
    local camps=()
    while [ "$1" != "--" ]; do camps+=("$1"); shift; done
    shift
    echo "== $dir: make_inputs.py $* --root $ROOT ${extra[*]}"
    if ! (cd "$here/$dir" && python3 make_inputs.py "$@" --root "$ROOT" "${extra[@]}"); then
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
    gen task07-nve-validation task07-prepare -- prepare
    gen stage1-screening stage1-grid stage1-size -- --series grid size "${STAGE1_ARGS[@]}"
}

round_s1x() {
    gen stage1-screening stage1-distance stage1-minimum -- --series distance minimum "${STAGE1_ARGS[@]}"
}

round_b() {
    gen task07-nve-validation task07-sweep -- sweep
}

# collect_one NAME DIR ARGS: collect.py of runs/patchylj/DIR, its output in
# $ROOT/collect-full/NAME.log.
logs="$ROOT/collect-full"
collect_one() {
    local name=$1 dir=$2
    shift 2
    mkdir -p "$logs"
    echo "== $name: collect.py $*"
    if (cd "$here/$dir" && python3 collect.py "$@" > "$logs/$name.log" 2>&1); then
        echo "   ok: $logs/$name.log"
    else
        tail -5 "$logs/$name.log" | sed 's/^/   /'
        failed+=("$name (see $logs/$name.log)")
    fi
}

collect_stage1() {
    local camps=()
    for c in stage1-grid stage1-size stage1-distance stage1-minimum; do
        if [ -f "$ROOT/$c/manifest.json" ]; then camps+=("$ROOT/$c"); fi
    done
    if [ ${#camps[@]} -eq 0 ]; then echo "== stage1: no campaigns under $ROOT"; return; fi
    collect_one stage1 stage1-screening "${camps[@]}" --update-results --plots
}

collect_b() {
    if [ ! -f "$ROOT/task07-sweep/manifest.json" ]; then echo "== task07: no sweep under $ROOT"; return; fi
    collect_one task07 task07-nve-validation "$ROOT/task07-sweep" --update-results --plots
    echo
    echo "Results: runs/patchylj/task07-nve-validation/RESULTS.md, runs/patchylj/stage1-screening/RESULTS.md"
    echo "and screening_database.json; set PATCHY_TIME_STEP_FS in runs/config.sh from the task 7 step"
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

# Both rounds as two jobs of full.slurm, b starting when a has ended.
# Round a: some 40 core-hours of Monte Carlo by the generators' estimates
# (the N = 1024 size runs the longest, about 0.3 h each): a whole node
# (FULL_CORES: 24 on DelftBlue, 28 on HAL) for at most 4 h (12 h on HAL).
# Round b: the task 7 sweep, some 5 core-hours, the longest run (256 rods
# at dt* = 1.25e-4, 100 ps) about 0.5 h.
submit() {
    local a b
    a=$(sb "$FULL_CORES" 4 --job-name=patchy-a full.slurm a) || exit 1
    b=$(sb "$FULL_CORES" 4 --job-name=patchy-b --dependency=afterany:"$a" full.slurm b) || exit 1
    echo "round a: job $a ($FULL_CORES cores of $FULL_PARTITION, $CLUSTER)"
    echo "round b: job $b ($FULL_CORES cores), starts when $a has ended"
    echo "progress: squeue --me; tail -f full-$a.out; ./full.sh status"
}

submit_s1x() {
    local a
    a=$(sb "$FULL_CORES" 4 --job-name=patchy-s1x full.slurm s1x) || exit 1
    echo "stage 1 distance and minimum series: job $a; then stage 1 is collected again"
    echo "progress: squeue --me; tail -f full-$a.out; ./full.sh status"
}

case ${1:-} in
    a) round_a ;;
    b) round_b ;;
    s1x) round_s1x ;;
    submit) submit; exit 0 ;;
    submit-s1x) submit_s1x; exit 0 ;;
    status) status; exit 0 ;;
    collect) collect ;;
    collect-stage1) collect_stage1 ;;
    collect-b) collect_b ;;
    *) echo "usage: $0 submit | submit-s1x | a | b | s1x | status | collect | collect-stage1 | collect-b" >&2
       exit 2 ;;
esac
if [ ${#failed[@]} -gt 0 ]; then
    echo
    echo "full.sh: these steps failed (see the messages above):"
    printf '  %s\n' "${failed[@]}"
    exit 1
fi
