#!/bin/bash
# Build the release binary once on the cluster (login node or a short job):
#     pipeline/slurm/build.sh
# Uses the target CPU of the build machine; build on the partition you run on.
set -eu
cd "$(dirname "${BASH_SOURCE[0]}")/../.."
RUSTFLAGS="${RUSTFLAGS:--C target-cpu=native}" cargo build --release --bin patchy_md
./target/release/patchy_md 2> /dev/null; true
echo "built $(pwd)/target/release/patchy_md"
