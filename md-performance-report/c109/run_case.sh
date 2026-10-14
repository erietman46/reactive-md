#!/usr/bin/env bash
# Runs one benchmark case on one core: run_case.sh <work dir> <variant> <N> <rep>
# variant: mc-default, mc-native, mc-native-lto, mcnosample-<build>, lammps, raspa3
set -euo pipefail
W=$1; variant=$2; n=$3; rep=$4
export OMP_NUM_THREADS=1
run=$W/runs/$variant/$n/rep$rep
rm -rf "$run"; mkdir -p "$run"; cd "$run"
case $variant in
    mc-*) cp "$W/inputs/mc/$n/input.json" .; cmd=("$W/target-${variant#mc-}/release/mc" input.json) ;;
    mcnosample-*) cp "$W/inputs/mc_nosample/$n/input.json" .; cmd=("$W/target-${variant#mcnosample-}/release/mc" input.json) ;;
    lammps) cp "$W/inputs/lammps/$n/simulation.in" .; cmd=(lmp_avx512 -i simulation.in -sf omp -pk omp 1) ;;
    raspa3) cp "$W/inputs/raspa3/$n/"*.json .; cmd=(raspa3_3.1.0_avx512) ;;
esac
start=$(date +%s.%N)
"${cmd[@]}" > log 2>&1
end=$(date +%s.%N)
echo "wall_s $(echo "$end - $start" | bc) host $(hostname) cpu $(taskset -pc $$ | awk '{print $NF}')" > wall
