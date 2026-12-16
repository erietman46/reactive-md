# Environment of every patchy pipeline job (sourced by the generated
# .sbatch scripts and by run_task.sh). Edit once per cluster.
#
# Snellius (SURF): NOT VERIFIED on the machine yet. Before the first
# submission check: the partition names (`sinfo`), the module names
# (`module avail Python`), the budget (`accinfo`) and the scratch policy.
#   - PATCHY_RUNS: the run directories (scratch-shared is not backed up;
#     the stage drivers copy the collected summaries into the repository).
#   - PATCHY_MD: the binary, built once with pipeline/slurm/build.sh.
if [ -z "${PATCHY_RUNS:-}" ]; then
    if [ -d "/scratch-shared/${USER:-x}" ]; then
        export PATCHY_RUNS="/scratch-shared/$USER/patchy-runs"
    fi
fi
REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
export PATCHY_MD="${PATCHY_MD:-$REPO_DIR/target/release/patchy_md}"
# Python with numpy/scipy/matplotlib for the stage drivers (not needed by
# the MD tasks themselves). Override with PATCHY_MODULES="" to skip.
case $(hostname -f 2> /dev/null || hostname) in
    *snellius*) : "${PATCHY_MODULES=2024 Python/3.12.3-GCCcore-13.3.0 SciPy-bundle/2024.05-gfbf-2024a matplotlib/3.9.2-gfbf-2024a}" ;;
    *) : "${PATCHY_MODULES=}" ;;
esac
if [ -n "$PATCHY_MODULES" ] && type module > /dev/null 2>&1; then
    # shellcheck disable=SC2086
    module load $PATCHY_MODULES > /dev/null 2>&1 || echo "env.sh: module load $PATCHY_MODULES failed" >&2
fi
export OMP_NUM_THREADS=1
