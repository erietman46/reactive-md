#!/bin/bash -l
# Build patchy_md on a compute node (submitted by ./full.sh submit-s1, which
# first downloads the crates on the login node). Partition, cores, account
# and time come from full.sh's sbatch line (runs/config.sh: BUILD_PARTITION,
# BUILD_CPUS, BUILD_RUSTFLAGS). The build directory is CARGO_TARGET_DIR and
# the binary goes to PATCHY_MD (both on scratch, set by full.sh).
set -euo pipefail
cd "${PATCHY_REPO:?PATCHY_REPO (the repository root) must be set}"
source pipeline/slurm/env.sh
[ -f "$HOME/.cargo/env" ] && source "$HOME/.cargo/env"
RUSTFLAGS="${BUILD_RUSTFLAGS:--C target-cpu=native}" cargo build --release --offline \
    --jobs "${SLURM_CPUS_PER_TASK:-1}" --bin patchy_md
src="${CARGO_TARGET_DIR:-$PATCHY_REPO/target}/release/patchy_md"
mkdir -p "$(dirname "$PATCHY_MD")"
cp "$src" "$PATCHY_MD.new" && mv "$PATCHY_MD.new" "$PATCHY_MD"
echo "built on $(hostname): $(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2)"
echo "commit: $(git rev-parse --short HEAD)"
echo "binary: $PATCHY_MD (RUSTFLAGS ${BUILD_RUSTFLAGS:--C target-cpu=native})"
