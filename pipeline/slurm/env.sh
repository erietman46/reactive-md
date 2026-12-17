# shellcheck shell=bash
# Environment of every patchy pipeline job (sourced by the generated
# .sbatch scripts, run_task.sh, build.sh and the launchers).
#
# PATCHY_CLUSTER selects the profile in clusters.json (SLURM defaults of
# the stage drivers); it is guessed from the host name and can be set by
# hand. The run-root and module values below must match clusters.json
# (pipeline/tests/test_analysis.py checks that they do).
#
# NOT verified on the clusters themselves: partition and module names, the
# scratch locations. Check `sinfo`, `module avail`, the cluster docs.
#   - PATCHY_RUNS: the run directories (scratch is not backed up; the stage
#     drivers' summaries and reports are small and can be copied back).
#   - PATCHY_MD: the binary, built once with pipeline/slurm/build.sh.
#   - PATCHY_MODULES: modules for Python + numpy + matplotlib (the stage
#     drivers; the MD tasks need none). Set PATCHY_MODULES="" to skip.
if [ -z "${PATCHY_CLUSTER:-}" ]; then
    case $(hostname -f 2> /dev/null || hostname) in
        *delftblue*) PATCHY_CLUSTER=delftblue ;;
        *snellius*) PATCHY_CLUSTER=snellius ;;
        *) PATCHY_CLUSTER=local ;;
    esac
fi
export PATCHY_CLUSTER
case $PATCHY_CLUSTER in
    delftblue)
        : "${PATCHY_RUNS:=/scratch/${USER:-x}/reactive-md-runs/patchy-pipeline}"
        : "${PATCHY_MODULES=2026 cpu python py-numpy}"
        ;;
    snellius)
        : "${PATCHY_RUNS:=/scratch-shared/${USER:-x}/patchy-runs}"
        : "${PATCHY_MODULES=2024 Python/3.12.3-GCCcore-13.3.0 SciPy-bundle/2024.05-gfbf-2024a matplotlib/3.9.2-gfbf-2024a}"
        ;;
    *)
        : "${PATCHY_MODULES=}"
        ;;
esac
[ -n "${PATCHY_RUNS:-}" ] && export PATCHY_RUNS
REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
export PATCHY_MD="${PATCHY_MD:-$REPO_DIR/target/release/patchy_md}"
if [ -n "$PATCHY_MODULES" ] && type module > /dev/null 2>&1; then
    # shellcheck disable=SC2086
    module load $PATCHY_MODULES > /dev/null 2>&1 || echo "env.sh: module load $PATCHY_MODULES failed (set PATCHY_MODULES)" >&2
fi
# Python packages installed without pip (full.sh: pytest from PyPI's wheels)
: "${PATCHY_PYLIB:=${PATCHY_RUNS:+$PATCHY_RUNS/pylib}}"
if [ -n "$PATCHY_PYLIB" ] && [ -d "$PATCHY_PYLIB" ]; then
    export PATCHY_PYLIB
    case ":${PYTHONPATH:-}:" in
        *":$PATCHY_PYLIB:"*) ;;
        *) export PYTHONPATH="${PYTHONPATH:+$PYTHONPATH:}$PATCHY_PYLIB" ;;
    esac
fi
# cargo installed with rustup in the home directory
[ -d "$HOME/.cargo/bin" ] && case ":$PATH:" in *":$HOME/.cargo/bin:"*) ;; *) export PATH="$HOME/.cargo/bin:$PATH" ;; esac
export OMP_NUM_THREADS=1
