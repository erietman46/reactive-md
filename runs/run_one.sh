#!/bin/bash
# Run one run directory as every job script runs it:
#     run_one.sh MC_BINARY RUN_DIR
# input.json -> stdout.txt, stderr.txt in RUN_DIR. A run whose stdout.txt
# already says `status : completed` is skipped, so a resubmission only
# runs what is left. A run that needs a file of another run (task 7
# starts from prepared states) waits for nothing: it fails with a clear
# error when the file is missing. Prints FAILED for a run that did not
# complete (a blown-up time step of task 7 is such a result, not a bug).
# When the file STOP_FILE (environment) exists, no new run starts: the job
# scripts create it at the time-limit warning.
mc=$1
dir=$2
if [ -n "${STOP_FILE:-}" ] && [ -e "$STOP_FILE" ]; then exit 0; fi
cd "$dir" || { echo "FAILED (no directory): $dir"; exit 0; }
if grep -qs "status *: completed" stdout.txt; then exit 0; fi
"$mc" input.json > stdout.txt 2> stderr.txt
code=$?
if ! grep -qs "status *: completed" stdout.txt; then
    echo "FAILED (exit $code, $(grep -m1 -o 'status *: [a-z]*' stdout.txt)): $dir"
fi
exit 0
