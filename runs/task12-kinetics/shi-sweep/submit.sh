#!/bin/bash
# Task 12: the s_hi barrier sweep (README.md of task12-kinetics).
#     ./submit.sh
# Builds fits/quintic-fit/fit_radial on a compute node, then submits the
# histogram job (once: about 70 minutes on 4 cores, a 117 MB file in
# $RUNS_ROOT/task12-shi-sweep/histogram/) and the fits, one per s_hi, as
# an array that starts once the histogram exists (afterok). Resubmitting
# skips what is done; a histogram already on disk is loaded, not rebuilt.
set -euo pipefail
cd "$(dirname "$0")"
source ../../config.sh
if [[ "$ACCOUNT" == *FACULTY* ]]; then
    echo "submit.sh: set ACCOUNT in runs/config.sh first" >&2
    exit 1
fi

out="$RUNS_ROOT/task12-shi-sweep"
export FIT_RADIAL="$RUNS_ROOT/bin/fit_radial"
python3 make_inputs.py "$out"
mkdir -p "$out/logs"

# fit_radial (C++17, OpenMP): built on the partition it runs on, with the
# 2026 GCC module where it loads, else the system compiler. DelftBlue
# refuses a job without a memory request, so every sbatch here gives one.
build=$(sbatch --parsable --account="$ACCOUNT" --partition="$PARTITION" --time=00:15:00 \
    --ntasks=1 --cpus-per-task=1 --mem-per-cpu=2G --chdir="$out/logs" --job-name=fit-radial-build \
    --wrap="module load 2026 cpu gcc 2> /dev/null || true; make -C '$PWD/../../../fits/quintic-fit' fit_radial \
        && mkdir -p '$(dirname "$FIT_RADIAL")' && cp '$PWD/../../../fits/quintic-fit/fit_radial' '$FIT_RADIAL'")

# The histogram: once, 4 threads (the sampling scales; the 117 MB file
# is reused by every fit and every later submission).
hist=$(sbatch --parsable --account="$ACCOUNT" --partition="$PARTITION" --time=03:00:00 \
    --cpus-per-task=4 --mem-per-cpu=1G --chdir="$out/logs" --job-name=shi-histogram \
    --dependency="afterok:$build" "$PWD/fit.slurm" "$out/histogram")

# The fits: single-threaded after the histogram is loaded.
n=$(wc -l < "$out/tasks.txt")
sbatch --account="$ACCOUNT" --partition="$PARTITION" --time=04:00:00 \
    --cpus-per-task=1 --mem-per-cpu=2G --array=0-$((n - 1)) --chdir="$out/logs" \
    --job-name=shi-fit --dependency="afterok:$hist" "$PWD/fit.slurm" "$out" > /dev/null
echo "submitted the s_hi sweep ($n fits after the histogram); follow with: squeue --me"
echo "then: python3 collect.py $out"
