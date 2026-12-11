#!/bin/bash -l
# A round of full.sh in one allocation: generate its inputs (from the
# results of the round before), run all its runs side by side on the
# cores of this job, the longest first, then collect. `./full.sh submit`
# sends both rounds (a, then b after it, with their own core counts and
# time limits); by hand:
#
#     sbatch full.slurm a
#     sbatch --cpus-per-task=8 --time=24:00:00 --dependency=afterany:<job a> full.slurm b
#     squeue --me; tail -f full-<jobid>.out; ./full.sh status
#
# After round a (and s1x) it collects stage 1 (screening_database.json),
# after round b task 7 and stage 2, after round s2b the stage 2 follow-up
# (validation.json). A run still going 10
# minutes before the limit stops cleanly; the same sbatch again finishes
# what is left (completed runs are skipped).
#
# DelftBlue rejects a job without --partition, --time, --ntasks,
# --cpus-per-task and --mem-per-cpu. --account: the education account of
# config.sh (keep the two the same); education jobs run at most 24 h.
#SBATCH --job-name=full
#SBATCH --account=education-eemcs-courses-tw3740tu
#SBATCH --partition=compute-p1
#SBATCH --time=06:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=24
#SBATCH --mem-per-cpu=2G
#SBATCH --output=full-%j.out
#SBATCH --signal=B:USR1@600
set -uo pipefail

# Slurm runs a copy of this script: runs/ is the submit directory.
cd "$SLURM_SUBMIT_DIR"
here=$(pwd)
source ./config.sh
if [ ! -x "$MC_BIN" ]; then
    echo "full.slurm: no binary $MC_BIN: run ./setup.sh on the login node first" >&2
    exit 1
fi
cores=${SLURM_CPUS_PER_TASK:-1}
rounds=("$@")
if [ ${#rounds[@]} -eq 0 ]; then rounds=(a b); fi
echo "full.slurm: rounds ${rounds[*]}, job $SLURM_JOB_ID on $(hostname), $cores cores, $(date)"
echo "binary $MC_BIN, runs under $RUNS_ROOT"

# The time-limit warning: every mc of the current round stops and writes
# its output (status "interrupted"); no further round starts.
# The stop file keeps xargs from starting further runs (run_one.sh).
stop=0
group=""
export STOP_FILE="$RUNS_ROOT/.stop-full-$SLURM_JOB_ID"
mkdir -p "$RUNS_ROOT"
rm -f "$STOP_FILE"
trap 'stop=1; touch "$STOP_FILE"; if [ -n "$group" ]; then pkill -USR1 -g "$group" -x mc; fi' USR1

for round in "${rounds[@]}"; do
    if [ "$stop" = 1 ]; then break; fi
    queue=$(mktemp)
    echo
    echo "=== round $round: generating the inputs, $(date)"
    QUEUE=$queue ./full.sh "$round"
    # The runs of the round that are not complete yet, the longest first
    # (the estimates of jobs.json), as full paths.
    list=$(mktemp)
    python3 - "$queue" > "$list" <<'EOF'
import json, re, sys
from pathlib import Path
runs = []
for camp in dict.fromkeys(Path(sys.argv[1]).read_text().split()):
    camp = Path(camp)
    jobs = json.loads((camp / "jobs.json").read_text())
    for run in (camp / "tasks.txt").read_text().split():
        out = camp / run / "stdout.txt"
        if out.exists() and re.search(r"status *: completed", out.read_text(errors="replace")):
            continue
        runs.append((jobs.get("runs", {}).get(run, jobs["hours"]), str(camp / run)))
for _, path in sorted(runs, reverse=True):
    print(path)
EOF
    echo "=== round $round: $(grep -c . "$list") runs on $cores cores, $(date)"
    # In their own process group, so that the warning reaches every mc.
    setsid xargs -a "$list" -P "$cores" -I{} "$here/run_one.sh" "$MC_BIN" {} &
    group=$!
    # wait returns early on the signal: wait again for the runs to close.
    while kill -0 "$group" 2> /dev/null; do wait "$group"; done
    group=""
    rm -f "$queue" "$list"
    echo "=== round $round: done, $(date)"
    if [ "$stop" = 1 ]; then break; fi
    echo "=== round $round: collecting, $(date)"
    case $round in
        b) ./full.sh collect-b ;;
        s2a) ;;  # the start states only: nothing to collect yet
        s2b) ./full.sh collect-s2 ;;
        *) ./full.sh collect-stage1 ;;
    esac
done

rm -f "$STOP_FILE"
echo
./full.sh status
if [ "$stop" = 1 ]; then
    echo "full.slurm: stopped at the time limit; the same sbatch again finishes what is left"
fi
echo "full.slurm: finished $(date)"
