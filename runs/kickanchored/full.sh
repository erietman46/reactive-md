#!/bin/bash
# The full campaigns that follow the pilots (no --pilot): task 7 (the
# production time step), stage 1 (the final toy screening) and stage 2
# (the MD validation), in two rounds; round b needs the Monte Carlo start
# states of round a. From runs/kickanchored/ on the DelftBlue login node:
#
#     ./full.sh submit     # both rounds as two jobs, b after a (full.slurm)
#     ./full.sh status     # completed runs per campaign, the queue
#     ./full.sh collect    # every collect.py again (full.slurm does it at the end)
#     ./full.sh submit-s1x # the extra stage 1 densities (round s1x), then stage 1 collected again
#     ./full.sh submit-s2  # the stage 2 follow-up (rounds s2a, s2b), then stage 2 collected
#
# or a round by hand: ./full.sh a, ./full.sh b (generate, then submit.sh
# each campaign as job arrays).
#
# Round a (no prerequisites):
#   task07-prepare   the SVR start states of the task 7 fluids
#   stage1-grid      D = 4, 6 x B = 3, 4, 5, 6, 7, 10 x rho* = 0.005, 0.01,
#                    0.02, 0.05; N = 256, 2 replicas, T* = 1 (96 runs)
#   stage1-size      the same points at N = 1024, 1 replica (48 runs)
#   stage2-states    the MC start states of the four stage 2 points (and
#                    of the size series at N = 256, 1024, 4096)
#   stage2-mclong    MC four times as long, 3 independent seeds per point
#   stage2-starts    MC start states at T* = 0.9 and 1.5 of the B = 5 points
# Round b (needs round a):
#   task07-sweep     6 time steps x 6 systems x 4 models: 20 ps isolated,
#                    100 ps periodic
#   stage2-md        50 ns NVE, N = 256, 3 replicas per point
#   stage2-nvt       the same in NVT (SVR), 2 replicas
#   stage2-dt        NVE at 0.25, 0.5, 1 fs, 200 ps
#   stage2-size      D = 4, B = 5: N = 256, 1024, 4096, 20 ns, 2 replicas
#   stage2-relax     NVT MD at T* = 1 from the T* = 0.9 and 1.5 starts:
#                    10 ns SVR equilibration, 20 ns production
#
# Round s1x (no prerequisites): the stage 1 screening at the densities
# between those of round a, rho* = 0.0075, 0.0125, 0.015 (STAGE1_EXTRA), in
# RUNS_ROOT/stage1-extra; the stage 1 collect then takes both.
#
# The stage 2 points are given by hand (STAGE2_POINTS): the stage 1 pilot
# selection, D = 4 at rho* = 0.02 and D = 6 at rho* = 0.01, B = 5 and 7;
# stage 2 therefore did not wait for the full stage 1. This is the record of
# the December 2026 run. The final stage 1 selection (D = 4 at rho* = 0.015,
# D = 6 at 0.0075) is in screening_database.json; stage2-validation/
# make_inputs.py uses it when --points is not given.
#
# The stage 2 follow-up (rounds s2a: Monte Carlo, s2b: MD), after the
# December 2026 run above settled checks 1, 2, 4 (three points), 5 and 6 at
# the STAGE2_POINTS and left open: the composition from both sides (its
# dimer-rich start condensed, its monomer-rich start had not converged
# after 30 ns), the size series (a condensed N = 4096 start) and the
# settings at the final stage 1 densities, where stage 3 runs.
#   stage2-composition/  at the STAGE2_POINTS, N = 256:
#     stage2-starts      MC at T* = 1.5 (few dimers), 2 seeds per point
#     stage2-relax       NVT MD from those and from a gas of dimers
#                        (f_d = 1): 2 replicas per side, 100 ns
#   stage2-final/        at the stage 1 selection (screening_database.json:
#                        D = 4 at rho* = 0.015, D = 6 at 0.0075), B = 5, 7:
#     stage2-states      MC start states, 5 replicas, and the size series
#     stage2-mclong      MC four times as long, 3 seeds
#     stage2-starts      as above
#     stage2-md          NVE, 5 replicas x 60 ns (>= 200 events at B = 7)
#     stage2-nvt         NVT, 2 replicas x 60 ns
#     stage2-dt          NVE at 0.25, 0.5, 0.85, 1 fs, 200 ps
#     stage2-size        D = 4, B = 5: N = 256, 1024, 4096, 2 replicas, 20 ns
#     stage2-relax       as above, 100 ns
# The December stage 2 is collected again with the new relax runs
# (validation-composition.json); stage2-final writes validation.json.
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

STAGE1_ARGS=(--depths 4 6 --barriers 3 4 5 6 7 10)
STAGE1_EXTRA=(--densities 0.0075 0.0125 0.015)
STAGE2_POINTS=(D=4,B=5,rho=0.02 D=4,B=7,rho=0.02 D=6,B=5,rho=0.01 D=6,B=7,rho=0.01)
S2_FINAL_ARGS=(--replicas 5 --ns 60)
CAMPAIGNS=(task07-prepare task07-sweep stage1-grid stage1-size stage1-extra/stage1-grid stage1-extra/stage1-size
           stage2-states stage2-mclong stage2-starts
           stage2-md stage2-nvt stage2-dt stage2-size stage2-relax
           stage2-composition/stage2-starts stage2-composition/stage2-relax
           stage2-final/stage2-states stage2-final/stage2-mclong stage2-final/stage2-starts
           stage2-final/stage2-md stage2-final/stage2-nvt stage2-final/stage2-dt stage2-final/stage2-size
           stage2-final/stage2-relax)

failed=()

# sb CORES HOURS ARGS...: sbatch --parsable of full.slurm with the account,
# partition and node constraint of config.sh (FULL_PARTITION), CORES cores
# (at most FULL_CORES) and a time limit of HOURS on DelftBlue; on HAL,
# whose CPUs may be slower and whose limit is 168 h, three times HOURS.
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
# gen DIR CAMPAIGN... -- ARGS: the generator of runs/kickanchored/DIR with ARGS, then
# submit.sh (or the QUEUE file) for every CAMPAIGN.
gen() {
    local dir=$1; shift
    local camps=()
    while [ "$1" != "--" ]; do camps+=("$1"); shift; done
    shift
    echo "== $dir: make_inputs.py $* ${extra[*]}"
    if ! (cd "$here/$dir" && python3 make_inputs.py "$@" "${extra[@]}"); then
        failed+=("$dir $*")
        return
    fi
    for camp in "${camps[@]}"; do
        if [ -n "${QUEUE:-}" ]; then
            echo "$RUNS_ROOT/$camp" >> "$QUEUE"
        else
            "$SUBMIT" "$RUNS_ROOT/$camp" || failed+=("submit $camp")
        fi
    done
}

round_a() {
    gen task07-nve-validation task07-prepare -- prepare
    gen stage1-screening stage1-grid stage1-size -- --series grid size "${STAGE1_ARGS[@]}"
    gen stage2-validation stage2-states stage2-mclong stage2-starts -- states mclong starts \
        --points "${STAGE2_POINTS[@]}"
}

round_s1x() {
    gen stage1-screening stage1-extra/stage1-grid stage1-extra/stage1-size -- --series grid size \
        "${STAGE1_ARGS[@]}" "${STAGE1_EXTRA[@]}" --root "$RUNS_ROOT/stage1-extra"
}

round_b() {
    gen task07-nve-validation task07-sweep -- sweep
    gen stage2-validation stage2-md stage2-nvt stage2-dt stage2-size stage2-relax -- md nvt dt size relax \
        --points "${STAGE2_POINTS[@]}"
}

round_s2a() {
    gen stage2-validation stage2-composition/stage2-starts -- starts --points "${STAGE2_POINTS[@]}" \
        --root "$RUNS_ROOT/stage2-composition"
    gen stage2-validation stage2-final/stage2-states stage2-final/stage2-mclong stage2-final/stage2-starts -- \
        states mclong starts "${S2_FINAL_ARGS[@]}" --root "$RUNS_ROOT/stage2-final"
}

round_s2b() {
    gen stage2-validation stage2-composition/stage2-relax -- relax --points "${STAGE2_POINTS[@]}" \
        --root "$RUNS_ROOT/stage2-composition"
    gen stage2-validation stage2-final/stage2-md stage2-final/stage2-nvt stage2-final/stage2-dt \
        stage2-final/stage2-size stage2-final/stage2-relax -- md nvt dt size relax "${S2_FINAL_ARGS[@]}" \
        --root "$RUNS_ROOT/stage2-final"
}

# run NAME DIR ARGS: collect.py of runs/kickanchored/DIR, its output in
# RUNS_ROOT/collect-full/NAME.log.
logs="$RUNS_ROOT/collect-full"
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
    local p=$RUNS_ROOT camps=()
    for c in stage1-grid stage1-size stage1-extra/stage1-grid stage1-extra/stage1-size; do
        if [ -f "$p/$c/manifest.json" ]; then camps+=("$p/$c"); fi
    done
    collect_one stage1 stage1-screening "${camps[@]}" --update-results
}

# Round b: task 7 and stage 2 (stage 1 was collected after round a).
collect_b() {
    local p=$RUNS_ROOT
    collect_one task07 task07-nve-validation "$p/task07-sweep" --update-results
    collect_one stage2 stage2-validation "$p/stage2-md" --states "$p/stage2-states" --nvt "$p/stage2-nvt" \
        --dt "$p/stage2-dt" --size "$p/stage2-size" --mc-long "$p/stage2-mclong" --starts "$p/stage2-starts" \
        --relax "$p/stage2-relax" --update-results
    echo
    echo "Results: runs/kickanchored/task07-nve-validation/RESULTS.md, runs/kickanchored/stage1-screening/RESULTS.md and"
    echo "screening_database.json, runs/kickanchored/stage2-validation/RESULTS.md and validation.json"
}

# The stage 2 follow-up: the December points with the new relax runs
# (validation-composition.json, RESULTS.md block validation-composition),
# then the final points (validation.json, block validation).
collect_s2() {
    local p=$RUNS_ROOT c=$RUNS_ROOT/stage2-composition f=$RUNS_ROOT/stage2-final
    if [ -f "$c/stage2-relax/manifest.json" ] && [ ! -f "$p/stage2-md/manifest.json" ]; then
        echo "== stage2-composition: skipped, the December campaigns ($p/stage2-md, -states, -nvt, -dt,"
        echo "   -size, -mclong) are not here (they are on DelftBlue): copy them into $p and run"
        echo "   ./full.sh collect-s2 again"
    elif [ -f "$c/stage2-relax/manifest.json" ]; then
        collect_one stage2-composition stage2-validation "$p/stage2-md" --states "$p/stage2-states" \
            --nvt "$p/stage2-nvt" --dt "$p/stage2-dt" --size "$p/stage2-size" --mc-long "$p/stage2-mclong" \
            --starts "$c/stage2-starts" --relax "$c/stage2-relax" --tag composition --update-results --plots
    fi
    if [ -f "$f/stage2-md/manifest.json" ]; then
        collect_one stage2-final stage2-validation "$f/stage2-md" --states "$f/stage2-states" --nvt "$f/stage2-nvt" \
            --dt "$f/stage2-dt" --size "$f/stage2-size" --mc-long "$f/stage2-mclong" --starts "$f/stage2-starts" \
            --relax "$f/stage2-relax" --update-results --plots
    fi
    echo
    echo "Results: runs/kickanchored/stage2-validation/RESULTS.md, validation.json (final points) and"
    echo "validation-composition.json (the December points); plots in the stage2-md/plots directories"
}

collect() {
    collect_stage1
    collect_b
}

status() {
    printf "%-36s %9s %7s\n" campaign completed failed
    for name in "${CAMPAIGNS[@]}"; do
        local camp="$RUNS_ROOT/$name"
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
# Round a: some 25 core-hours of Monte Carlo, the longest run about 1 h
# (the generators' estimates) on 24 cores. Round b: some 75 core-hours,
# the longest run (N = 4096, 20 ns) about 11.5 h: 8 cores finish it
# alongside the rest in about 12 h. The education limit is 24 h.
submit() {
    local a b
    a=$(sb 24 4 --job-name=full-a full.slurm a) || exit 1
    b=$(sb 8 24 --job-name=full-b --dependency=afterany:"$a" full.slurm b) || exit 1
    echo "round a: job $a (24 cores, at most 4 h)"
    echo "round b: job $b (8 cores, at most 24 h), starts when $a has ended"
    echo "progress: squeue --me; tail -f full-$a.out; ./full.sh status"
}

# Round s1x as one job: some 13 core-hours of Monte Carlo (the generators'
# estimate; about 20 on compute-p1), the longest run about 0.5 h.
submit_s1x() {
    local a
    a=$(sb 24 3 --job-name=stage1x full.slurm s1x) || exit 1
    echo "stage 1 extra densities: job $a (24 cores, at most 3 h); then stage 1 is collected again"
    echo "progress: squeue --me; tail -f full-$a.out; ./full.sh status"
}

# Rounds s2a and s2b as two jobs, s2b after s2a. s2a: Monte Carlo, some
# 30 core-hours, the longest run (the N = 4096 start states) about 2 h.
# s2b: MD, some 210 core-hours on compute-p1 (the measured speed, 1.7x
# the estimates), the longest runs (N = 4096, 20 ns) about 12 h: 24 cores
# finish in about 13 h. On HAL: one 28-core node of parallel-28, time
# limits three times as long (its CPU speed is not measured yet).
submit_s2() {
    local a b
    a=$(sb "$FULL_CORES" 4 --job-name=s2a full.slurm s2a) || exit 1
    b=$(sb "$FULL_CORES" 24 --job-name=s2b --dependency=afterok:"$a" full.slurm s2b) || exit 1
    echo "round s2a: job $a ($FULL_CORES cores of $FULL_PARTITION, $CLUSTER)"
    echo "round s2b: job $b ($FULL_CORES cores), starts when $a has completed"
    echo "progress: squeue --me; tail -f full-$a.out; ./full.sh status"
}

case ${1:-} in
    a) round_a ;;
    s2a) round_s2a ;;
    s2b) round_s2b ;;
    submit-s2) submit_s2; exit 0 ;;
    collect-s2) collect_s2 ;;
    s1x) round_s1x ;;
    submit-s1x) submit_s1x; exit 0 ;;
    b) round_b ;;
    submit) submit; exit 0 ;;
    status) status; exit 0 ;;
    collect) collect ;;
    collect-stage1) collect_stage1 ;;
    collect-b) collect_b ;;
    *) echo "usage: $0 submit | submit-s1x | submit-s2 | a | b | s1x | s2a | s2b | status | collect |" \
            "collect-stage1 | collect-b | collect-s2" >&2
       exit 2 ;;
esac
if [ ${#failed[@]} -gt 0 ]; then
    echo
    echo "full.sh: these steps failed (see the messages above):"
    printf '  %s\n' "${failed[@]}"
    exit 1
fi
