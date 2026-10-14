#!/usr/bin/env bash
# Times the MD inputs of this folder with mc and LAMMPS on one core.
# Usage: run.sh <mc binary> <lmp binary> <work dir>
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
mc=$(realpath "$1"); lmp=$(realpath "$2"); work=$3
mkdir -p "$work"; cd "$work"
export OMP_NUM_THREADS=1
for f in "$here"/mc/*.json; do
    name=$(basename "$f" .json)
    mkdir -p "mc_$name"
    (cd "mc_$name" && "$mc" "$f" > log 2>&1)
    echo "mc $name: $(grep timesteps_per_second "mc_$name/log" | tail -1)"
done
for f in "$here"/lammps/in.*; do
    name=$(basename "$f")
    for sf in "" "-sf omp -pk omp 1"; do
        # shellcheck disable=SC2086
        "$lmp" -in "$f" -log none $sf 2>/dev/null | grep -E "^Loop time|^Pair |^Neigh " \
            | sed "s/^/lammps $name ${sf:+omp} | /"
    done
done
