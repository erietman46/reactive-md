#!/bin/bash
# The task 14 production: ./plan.sh states, wait for those jobs, then ./plan.sh md.
#   slow   D=4,B=7 and D=6,B=5 (slow reactions), 200 ns
#   fam    D=4 with B = 1, 2, 3, 5 (same well, other barriers), 100 ns
#   depth  D=2,B=3 and D=6,B=3 (other wells), 100 ns
#   dens   D=4,B=3 at rho* = 0.005 and 0.02 (mass action, density), 100 ns
#   vh     B=3 at D = 2, 4, 6 and T = 1.1, 1.2 T* (van 't Hoff), 50 ns, 2 replicas
# All at rho* = 0.01 and T* unless stated, N = 256, 4 replicas.
set -euo pipefail
cd "$(dirname "$0")"
source ../config.sh
stage=$1
gen() {
    local tag=$1; shift
    python3 make_inputs.py "$stage" --tag "$tag" "$@"
    if [ "$stage" = states ]; then ../submit.sh "$RUNS_ROOT/task14-states-$tag"; else ../submit.sh "$RUNS_ROOT/task14-$tag"; fi
}
gen slow  --toys D=4,B=7 D=6,B=5 --ns 200
gen fam   --toys D=4,B=1 D=4,B=2 D=4,B=3 D=4,B=5 --ns 100
gen depth --toys D=2,B=3 D=6,B=3 --ns 100
gen dens  --toys D=4,B=3 --densities 0.005 0.02 --ns 100
gen vh    --toys D=2,B=3 D=4,B=3 D=6,B=3 --tfactors 1.1 1.2 --replicas 2 --ns 50
