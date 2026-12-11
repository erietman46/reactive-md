#!/bin/bash
# Every pilot campaign (--pilot, written to <campaign>-pilot under
# RUNS_ROOT) in three rounds; each round needs the runs of the round
# before it to have finished. On the DelftBlue login node, from runs/kickanchored/:
#
#     ./pilots.sh a        # no prerequisites
#     ./pilots.sh status   # until every round-a campaign is complete
#     ./pilots.sh b        # collects stage 1, then the MD of tasks 7-14, the stage 2 and 3 states
#     ./pilots.sh status
#     ./pilots.sh c        # the stage 2 and stage 3 MD
#     ./pilots.sh status
#     ./pilots.sh collect  # every collect.py on the pilot campaigns: RESULTS.md *-pilot blocks
#
# Running a round again regenerates its inputs and resubmits; completed
# runs are skipped, so this finishes what timed out or failed. A step that
# fails (a generator that finds missing start states) is reported at the
# end and does not stop the others.
#
# SUBMIT=echo ./pilots.sh a   prints the submissions instead of sending them.
# QUEUE=FILE ./pilots.sh a     appends the campaign directories to FILE
#                              instead of submitting them (pilots.slurm runs
#                              them in its own allocation).
# EXTRA="--test" adds flags to every generator (the local check: tiny runs).
set -uo pipefail
here=$(cd "$(dirname "$0")" && pwd)
cd "$here"
source ../config.sh
SUBMIT=${SUBMIT:-$here/../submit.sh}
read -r -a extra <<< "${EXTRA:-}"
db="$here/stage1-screening/screening_database-pilot.json"

# Python with numpy for collect.py: the modules of config.sh, when the
# module command exists (a login shell on the cluster).
if type module > /dev/null 2>&1; then
    # shellcheck disable=SC2086
    module load $PYTHON_MODULES > /dev/null 2>&1 || echo "pilots.sh: module load $PYTHON_MODULES failed" >&2
fi

failed=()
# gen DIR CAMPAIGN... -- ARGS: the generator of runs/kickanchored/DIR with ARGS, then
# submit.sh for every CAMPAIGN (without the -pilot suffix).
gen() {
    local dir=$1; shift
    local camps=()
    while [ "$1" != "--" ]; do camps+=("$1"); shift; done
    shift
    echo "== $dir: make_inputs.py $* --pilot ${extra[*]}"
    if ! (cd "$here/$dir" && python3 make_inputs.py "$@" --pilot "${extra[@]}"); then
        failed+=("$dir $*")
        return
    fi
    for camp in "${camps[@]}"; do
        if [ -n "${QUEUE:-}" ]; then
            echo "$RUNS_ROOT/$camp-pilot" >> "$QUEUE"
        else
            "$SUBMIT" "$RUNS_ROOT/$camp-pilot" || failed+=("submit $camp-pilot")
        fi
    done
}

# The task 14 series of plan.sh.
TASK14=(
    "slow --toys D=4,B=7 D=6,B=5 --ns 200"
    "fam --toys D=4,B=2 D=4,B=3 D=4,B=5 --ns 100"
    "depth --toys D=2,B=3 D=6,B=3 --ns 100"
    "dens --toys D=4,B=3 --densities 0.005 0.02 --ns 100"
    "vh --toys D=2,B=3 D=4,B=3 D=6,B=3 --tfactors 1.1 1.2 --ns 50"
)
STAGE1=(grid size distance hot minimum)

# gen_db: gen with --database "$db" (the stage 1 pilot selection); when
# that database has no suitable point, again without it: the generator's
# own pilot points (D = 4, rho* = 0.01 for stage 2; rho* = 0.01 for stage 3).
gen_db() {
    local before=${#failed[@]}
    gen "$@" --database "$db"
    if [ ${#failed[@]} -gt "$before" ]; then
        failed=("${failed[@]:0:$before}")
        echo "pilots.sh: no usable stage 1 pilot selection; the generator's default pilot points instead"
        gen "$@"
    fi
}

round_a() {
    gen task07-nve-validation task07-prepare -- prepare
    gen task08-equilibrium task08-equilibrium --
    gen task09-sampling task09-sampling -- mc
    gen task10-stress task10-stress --
    gen task11-viscosity task11-states -- states
    gen task12-kinetics task12-states -- states
    gen task13-transport task13-states -- states
    for s in "${TASK14[@]}"; do
        read -r -a a <<< "$s"
        gen task14-lowdensity "task14-states-${a[0]}" -- states --tag "${a[@]}"
    done
    gen stage1-screening "${STAGE1[@]/#/stage1-}" -- --series "${STAGE1[@]}"
}

round_b() {
    # Stage 1 first: its pilot database gives the stage 2 and 3 points.
    local camps=()
    for s in "${STAGE1[@]}"; do
        if [ -d "$RUNS_ROOT/stage1-$s-pilot" ]; then camps+=("$RUNS_ROOT/stage1-$s-pilot"); fi
    done
    local log="$RUNS_ROOT/stage1-collect-pilot.log"
    echo "== stage1-screening: collect.py ${camps[*]} --update-results > $log"
    (cd stage1-screening && python3 collect.py "${camps[@]}" --update-results > "$log" 2>&1) ||
        { tail -5 "$log"; failed+=("stage1-screening collect (see $log)"); }
    gen task07-nve-validation task07-sweep -- sweep
    gen task08-equilibrium task08-md-from-mc -- --series md-from-mc
    gen task09-sampling task09-sampling-md -- md
    gen task11-viscosity task11-viscosity -- md
    gen task12-kinetics task12-kinetics -- md
    gen task13-transport task13-transport -- md
    for s in "${TASK14[@]}"; do
        read -r -a a <<< "$s"
        gen task14-lowdensity "task14-${a[0]}" -- md --tag "${a[@]}"
    done
    gen_db stage2-validation stage2-states -- states
    gen_db stage3-production stage3-states -- states
}

round_c() {
    gen_db stage2-validation stage2-md stage2-nvt stage2-dt stage2-size -- md nvt dt size
    gen_db stage3-production stage3-md stage3-frozen stage3-size -- md frozen size
}

# Every collect.py on its pilot campaigns, with --update-results (the
# *-pilot blocks of RESULTS.md, the stage *-pilot.json files); the output
# of each in RUNS_ROOT/collect-pilot/<name>.log.
collect() {
    local logs="$RUNS_ROOT/collect-pilot" p="$RUNS_ROOT"
    mkdir -p "$logs"
    run() {
        local name=$1 dir=$2
        shift 2
        echo "== $name: collect.py $*"
        if (cd "$here/$dir" && python3 collect.py "$@" > "$logs/$name.log" 2>&1); then
            echo "   ok: $logs/$name.log"
        else
            tail -5 "$logs/$name.log" | sed 's/^/   /'
            failed+=("$name (see $logs/$name.log)")
        fi
    }
    run task07 task07-nve-validation "$p/task07-sweep-pilot" --update-results
    run task08 task08-equilibrium "$p/task08-equilibrium-pilot" --update-results
    run task09 task09-sampling "$p/task09-sampling-pilot" --update-results
    run task10 task10-stress "$p/task10-stress-pilot" --update-results
    run task11 task11-viscosity "$p/task11-viscosity-pilot" --update-results
    run task12 task12-kinetics "$p/task12-kinetics-pilot" --update-results
    run task13 task13-transport "$p/task13-transport-pilot" --update-results
    local t14=()
    for s in "${TASK14[@]}"; do t14+=("$p/task14-${s%% *}-pilot"); done
    run task14 task14-lowdensity "${t14[@]}" --csv "$logs/task14.csv"
    local s1=()
    for s in "${STAGE1[@]}"; do
        if [ -d "$p/stage1-$s-pilot" ]; then s1+=("$p/stage1-$s-pilot"); fi
    done
    run stage1 stage1-screening "${s1[@]}" --update-results
    run stage2 stage2-validation "$p/stage2-md-pilot" --states "$p/stage2-states-pilot" --nvt "$p/stage2-nvt-pilot" \
        --dt "$p/stage2-dt-pilot" --size "$p/stage2-size-pilot" --update-results
    run stage3 stage3-production "$p/stage3-md-pilot" --frozen "$p/stage3-frozen-pilot" --size "$p/stage3-size-pilot" \
        --update-results
}

# Per pilot campaign: runs completed / listed, and the jobs still queued.
status() {
    printf "%-34s %9s %7s\n" campaign completed failed
    for camp in "$RUNS_ROOT"/*-pilot; do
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
        printf "%-34s %4d/%-4d %7d\n" "$(basename "$camp")" "$done" "$n" "$bad"
    done
    if command -v squeue > /dev/null; then
        echo
        squeue --me --format="%.18i %.12j %.8T %.10M %.10l %R"
    fi
}

case ${1:-} in
    a) round_a ;;
    b) round_b ;;
    c) round_c ;;
    status) status; exit 0 ;;
    collect) collect ;;
    *) echo "usage: $0 a | b | c | status | collect" >&2; exit 2 ;;
esac
if [ ${#failed[@]} -gt 0 ]; then
    echo
    echo "pilots.sh: these steps failed (see the messages above):"
    printf '  %s\n' "${failed[@]}"
    exit 1
fi
echo
if [ "$1" = collect ]; then
    echo "pilots.sh: collected; the RESULTS.md files of runs/kickanchored/ have their *-pilot blocks (git diff)"
elif [ -n "${QUEUE:-}" ]; then
    echo "pilots.sh: round $1 generated, campaigns listed in $QUEUE"
else
    echo "pilots.sh: round $1 submitted; follow it with ./pilots.sh status"
fi
