#!/bin/bash
# Build the release binary on a compute node, for its CPU. Submitted by
# setup.sh, which first downloads the crates on the login node. The
# account and partition come from setup.sh's sbatch command line
# (config.sh).
#SBATCH --job-name=mc-build
#SBATCH --time=00:30:00
#SBATCH --ntasks=1
#SBATCH --mem-per-cpu=2G
#SBATCH --cpus-per-task=16
#SBATCH --output=build-%j.out
set -euo pipefail

# Slurm runs a copy of this script: runs/ is the submit directory.
cd "$SLURM_SUBMIT_DIR"
source ./config.sh
if [ -f "$HOME/.cargo/env" ]; then source "$HOME/.cargo/env"; fi

# The build directory on scratch, not in the small home.
export CARGO_TARGET_DIR="$RUNS_ROOT/cargo-target"
RUSTFLAGS="-C target-cpu=native" cargo build --release --offline \
    --jobs "$SLURM_CPUS_PER_TASK" --manifest-path ../Cargo.toml

mkdir -p "$(dirname "$MC_BIN")"
cp "$CARGO_TARGET_DIR/release/mc" "$MC_BIN"
echo "built on $(hostname): $(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2)"
echo "commit: $(git -C .. rev-parse --short HEAD)"
echo "binary: $MC_BIN"
