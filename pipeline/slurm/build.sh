#!/bin/bash
# Build the release binary once on the cluster (login node):
#     pipeline/slurm/build.sh
# The default CPU target is x86-64-v3 (AVX2: Intel since Haswell, AMD
# since Zen), so a binary built on a login node also runs on compute nodes
# of another CPU generation. RUSTFLAGS="-C target-cpu=native" builds for the
# machine you are on instead (build on the partition you run on).
# Needs cargo: `module load rust` if the cluster has it, else rustup in the
# home directory (curl https://sh.rustup.rs -sSf | sh -s -- -y --profile minimal).
set -eu
source "$(dirname "${BASH_SOURCE[0]}")/env.sh"
cd "$(dirname "${BASH_SOURCE[0]}")/../.."
if ! type cargo > /dev/null 2>&1 && type module > /dev/null 2>&1; then
    module load rust > /dev/null 2>&1 || true
fi
type cargo > /dev/null 2>&1 || {
    echo "build.sh: no cargo. Install it: curl https://sh.rustup.rs -sSf | sh -s -- -y --profile minimal" >&2
    exit 1
}
cargo fetch  # every dependency, also those of the tests: the verification job may run offline
RUSTFLAGS="${RUSTFLAGS:--C target-cpu=x86-64-v3}" cargo build --release --bin patchy_md
./target/release/patchy_md > /dev/null 2>&1 || true
echo "built $(pwd)/target/release/patchy_md"
