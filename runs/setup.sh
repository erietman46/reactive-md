#!/bin/bash
# One-time setup on the login node of DelftBlue or HAL (config.sh), from
# runs/:
#     ./setup.sh
# 1. installs Rust with rustup into $HOME if cargo is missing,
# 2. downloads the crates on the login node,
# 3. builds the binary on a compute node of BUILD_PARTITION (build.slurm)
#    and waits for it,
# 4. prints the path of the binary,
# 5. on HAL (PYTHON_VENV): makes the Python virtual environment with
#    numpy and matplotlib, if it is missing.
# Run it again after every `git pull` that changes the code: it rebuilds.
set -euo pipefail
cd "$(dirname "$0")"
source ./config.sh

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
mapfile -t common < <(slurm_common)
sbatch --wait "${common[@]}" --partition="$BUILD_PARTITION" --cpus-per-task="$BUILD_CPUS" build.slurm
cat "$(ls -t build-*.out | head -1)"

# 4.
if [ ! -x "$MC_BIN" ]; then
    echo "setup.sh: the build failed, see runs/build-*.out" >&2
    exit 1
fi
echo "setup.sh: the binary is $MC_BIN"

# 5.
if [ -n "${PYTHON_VENV:-}" ] && [ ! -f "$PYTHON_VENV/bin/activate" ]; then
    if python3 -m venv "$PYTHON_VENV"; then
        "$PYTHON_VENV/bin/pip" install --quiet numpy matplotlib
        echo "setup.sh: Python environment $PYTHON_VENV (config.sh activates it)"
    else
        echo "setup.sh: python3 -m venv failed (python3-venv missing?); install numpy and matplotlib" \
            "with: pip install --user --break-system-packages numpy matplotlib" >&2
    fi
fi
python3 -c "import numpy" 2> /dev/null && echo "setup.sh: numpy ok" ||
    echo "setup.sh: python3 has no numpy: collect.py needs it" >&2
