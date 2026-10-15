#!/usr/bin/env bash
# Runs the c109 benchmark suite: every run on its own core, all at once.
#
# Usage, on the whole node:
#   srun -p highmem -w c109 -n1 -c 256 --exclusive --time=01:00:00 \
#       md-performance-report/c109/suite/run_suite.sh <work dir> <label> <mc binary | -> [lammps]
#
# <work dir>/inputs is the output of make_inputs.py. The runs go to
# <work dir>/runs/<label>/<case>/<N>/rep<r>. <mc binary> is the build to
# time; it is kept as <work dir>/bin/<label>/mc. `-` times no mc build.
# `lammps` adds the LAMMPS CSVR cases (lmp_avx512 -sf omp -pk omp 1)
# under the label `lammps`.
set -euo pipefail
W=$(realpath "$1")
label=$2
bin=$3
with_lammps=${4:-}
REPS=3
MD_SIZES="1000 2000 5000 10000"
MC_SIZES="250 500 1500 2000"

jobs=()
if [ "$bin" != - ]; then
    mkdir -p "$W/bin/$label"
    cp "$bin" "$W/bin/$label/mc"
    for r in $(seq $REPS); do
        for case in md md_nosample; do for n in $MD_SIZES; do jobs+=("mc $label $case $n $r"); done; done
        for case in mc mc_grid mc_fullscan mc_sample; do for n in $MC_SIZES; do jobs+=("mc $label $case $n $r"); done; done
    done
fi
if [ "$with_lammps" = lammps ]; then
    for r in $(seq $REPS); do
        for case in lammps_csvr lammps_csvr_nosample; do
            for n in $MD_SIZES; do jobs+=("lmp lammps $case $n $r"); done
        done
    done
fi

njobs=${#jobs[@]}
# The runs are spread evenly over the cores in $CORES (whitespace
# separated core numbers, default all 256). Two suites that share the node
# take disjoint lists, e.g. CORES="$(seq 0 2 255)" and CORES="$(seq 1 2 255)".
read -ra cores <<< "$(echo ${CORES:-$(seq 0 255)})"
stride=$((${#cores[@]} / njobs))
if [ "$stride" -lt 1 ]; then
    echo "more runs ($njobs) than cores (${#cores[@]})" >&2
    exit 1
fi
i=0
for job in "${jobs[@]}"; do
    read -r code lab case n r <<< "$job"
    core=${cores[$((i * stride))]}
    i=$((i + 1))
    d=$W/runs/$lab/$case/$n/rep$r
    rm -rf "$d"
    mkdir -p "$d"
    if [ "$code" = mc ]; then
        cp "$W/inputs/$case/$n/input.json" "$d/"
        cmd=("$W/bin/$lab/mc" input.json)
    else
        cp "$W/inputs/$case/$n/simulation.in" "$d/"
        cmd=(lmp_avx512 -i simulation.in -sf omp -pk omp 1)
    fi
    (cd "$d" && OMP_NUM_THREADS=1 taskset -c "$core" "${cmd[@]}" > log 2>&1; echo "core $core $(hostname)" > host) &
done
wait
echo "$njobs runs in $W/runs (core stride $stride)"
