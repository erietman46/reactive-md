#!/bin/sh
# The whole cross-check (README.md): build, the mc runs, the LAMMPS runs
# and the two comparisons, in work/ beside this script.
#
#     sh run_all.sh            # needs: cargo, pip install lammps mpich h5py numpy
#
# RANKS (default 8) is the number of LAMMPS MPI ranks: at least two
# along every axis, see run_lammps.py.
set -eu

here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../.." && pwd)
ranks=${RANKS:-8}
export CARGO_INCREMENTAL=0 CARGO_TARGET_DIR="$root/target"

cargo build --release --manifest-path "$root/Cargo.toml"
cargo build --release --manifest-path "$here/rust_state/Cargo.toml"
mc="$CARGO_TARGET_DIR/release/mc"
rust_state="$CARGO_TARGET_DIR/release/rust_state"

# The start: 256 molecules at rho* = 0.4, 10 ps NVT at 300 K.
mkdir -p "$here/work/equilibrate" "$here/work/nve"
cd "$here/work/equilibrate"
rm -f output.h5
"$mc" "$here/equilibrate.json" > mc.log
python "$here/h5_to_data.py" "$here/equilibrate.json" output.h5 state.data

# Check 1: that state in both codes.
"$rust_state" "$here/equilibrate.json" output.h5 > rust_state.json
mpiexec -n "$ranks" python "$here/run_lammps.py" single "$here/equilibrate.json" state.data lammps_single.npz
python "$here/compare.py" single "$here/equilibrate.json" rust_state.json lammps_single.npz | tee check1.md

# Check 2: 10000 NVE steps from it (nve.json reads ../equilibrate/output.h5).
cd "$here/work/nve"
rm -f output.h5
"$mc" "$here/nve.json" > mc.log
mpiexec -n "$ranks" python "$here/run_lammps.py" nve "$here/nve.json" ../equilibrate/state.data lammps_nve.npz 10000 0.21402559 10
python "$here/compare.py" nve "$here/nve.json" output.h5 lammps_nve.npz | tee check2.md
