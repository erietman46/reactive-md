#!/bin/bash
# Run line LINE of a task list (pipeline/patchy/workflow.py format:
# kind<TAB>run dir<TAB>input file<TAB>estimated hours):
#     run_task.sh TASKS.tsv LINE
# kind md|mc: patchy_md md|mc INPUT --out DIR (continues from the
# checkpoint; a completed run returns at once). kind timestep: patchy_md
# timestep INPUT (skipped when DIR/timestep_results.json exists; resumes
# from DIR/timestep_results.partial.jsonl).
# stdout/stderr are appended to DIR/stdout.txt, DIR/stderr.txt and every
# attempt is logged in DIR/attempts.log (start, end, exit code, host).
# Exit code of patchy_md: 0 completed, 2 stopped cleanly (rerun to
# continue), 3 failed (inspect), 1 input error.
set -u
tasks=$1
line=$2
source "$(dirname "${BASH_SOURCE[0]}")/env.sh"
IFS=$'\t' read -r kind dir input _hours < <(sed -n "${line}p" "$tasks")
[ -n "${kind:-}" ] || { echo "run_task: no line $line in $tasks" >&2; exit 1; }
cd "$dir" || { echo "run_task: no directory $dir" >&2; exit 1; }
if [ "$kind" = timestep ]; then
    [ -e timestep_results.json ] && exit 0
    rm -f INTERRUPTED
    touch RUNNING
fi
if [ "$kind" != timestep ] && [ -e status.json ] && grep -q '"state": *"completed"' status.json; then
    exit 0
fi
start=$(date +%s)
if [ "$kind" = timestep ]; then
    "$PATCHY_MD" timestep "$input" --out "$dir/timestep_results.json" >> stdout.txt 2>> stderr.txt &
else
    "$PATCHY_MD" "$kind" "$input" --out "$dir" >> stdout.txt 2>> stderr.txt &
fi
pid=$!
trap 'kill -TERM $pid 2> /dev/null' TERM INT
wait $pid
code=$?
# a TERM during wait returns early: wait again for the clean checkpoint
if kill -0 $pid 2> /dev/null; then wait $pid; code=$?; fi
rm -f RUNNING
# a scan stopped by a signal resumes after its last finished sub-run when resubmitted
if [ "$kind" = timestep ] && [ ! -e timestep_results.json ] && { [ $code -eq 143 ] || [ $code -eq 130 ] || [ $code -eq 2 ]; }; then
    touch INTERRUPTED
fi
echo -e "$(date -d @"$start" +%FT%T)\t$(date +%FT%T)\t$code\t$(hostname)\t${SLURM_JOB_ID:-local}" >> attempts.log
exit $code
