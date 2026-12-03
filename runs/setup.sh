#!/bin/bash
# One-time setup on a DelftBlue login node, from runs/:
#     ./setup.sh
# 1. installs Rust with rustup into $HOME if cargo is missing,
# 2. downloads the crates (the compute nodes have no internet),
# 3. builds the binary on a compute node (build.slurm) and waits for it,
# 4. prints the path of the binary.
# Run it again after pulling new code: it rebuilds.
set -euo pipefail
cd "$(dirname "$0")"
source ./config.sh

if [[ "$ACCOUNT" == *FACULTY* ]]; then
    echo "setup.sh: set ACCOUNT in runs/config.sh first" >&2
    exit 1
fi

# 1. Rust; the minimal profile (no docs) keeps ~/.rustup small.
if [ -f "$HOME/.cargo/env" ]; then source "$HOME/.cargo/env"; fi
if ! command -v cargo > /dev/null; then
    curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs |
        sh -s -- -y --profile minimal --no-modify-path
    source "$HOME/.cargo/env"
fi
cargo --version

# 2. The crates, into ~/.cargo/registry.
cargo fetch --manifest-path ../Cargo.toml

# 3. The build, on the partition the runs use (prints the job's output).
mkdir -p "$RUNS_ROOT"
sbatch --wait --account="$ACCOUNT" --partition="$PARTITION" build.slurm
cat "$(ls -t build-*.out | head -1)"

# 4.
if [ ! -x "$MC_BIN" ]; then
    echo "setup.sh: the build failed, see runs/build-*.out" >&2
    exit 1
fi
echo "setup.sh: the binary is $MC_BIN"
