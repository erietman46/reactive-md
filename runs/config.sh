# The settings of every cluster script in runs/ (DelftBlue or HAL), for
# the PatchyLJ campaigns (runs/patchylj, under $RUNS_ROOT/patchylj): edit
# them once, here.
# setup.sh, build.slurm, submit.sh and pack.slurm read this file; the
# Python generators read the variables it exports (and fall back to the
# same defaults when run by hand without it).
#
# DelftBlue: in use since December 2026. HAL: see its profile below.

# The cluster: delftblue (default) or hal (the HAL9000 cluster). Set
# CLUSTER=hal in ~/.bashrc on HAL (the jobs inherit it); without it, a
# host name that starts with "hal" selects hal.
if [ -z "${CLUSTER:-}" ]; then
    case $(hostname -s 2> /dev/null) in
        hal*) CLUSTER=hal ;;
        *) CLUSTER=delftblue ;;
    esac
fi

case $CLUSTER in
hal)
    # HAL9000 (Hal_Cluster documentation, version 9): Ubuntu 24.04, Slurm,
    # no module system, no account. Nodes of different ages: the binary
    # is built for x86-64-v3 (AVX2) and every job asks for AVX2 nodes
    # (SLURM_CONSTRAINT); `sinf` lists the features.
    # NOT VERIFIED on HAL yet: check `sinf`, the free space of RUNS_ROOT
    # and that the AVX2 feature exists before the first submission.
    ACCOUNT=""
    # submit.sh: job arrays on the serial queue, one run per core and
    # element (168 h limit, about 830 cores).
    PARTITION="serial"
    CORES_PER_JOB=1
    MAX_JOB_HOURS=168
    PACK_HOURS=0
    # full.sh rounds (full.slurm): one whole 28-core node, 168 h.
    FULL_PARTITION="parallel-28"
    FULL_CORES=28
    # The build (setup.sh, build.slurm).
    BUILD_PARTITION="parallel-short"
    BUILD_CPUS=6
    BUILD_RUSTFLAGS="-C target-cpu=x86-64-v3"
    SLURM_CONSTRAINT="AVX2"
    # The run directories and the binary; a RUNS_ROOT set before (in
    # ~/.bashrc, or inherited by a job) wins.
    RUNS_ROOT="${RUNS_ROOT:-$HOME/reactive-md-runs}"
    # Python with numpy (and matplotlib for --plots): a virtual
    # environment that setup.sh makes (a PYTHON_VENV set before wins).
    PYTHON_MODULES=""
    PYTHON_VENV="${PYTHON_VENV:-$HOME/venv-reactive-md}"
    ;;
*)
    CLUSTER=delftblue
    # The budget (sbatch --account). `accinfo` lists yours; leave it empty
    # to use your default budget.
    ACCOUNT="education-eemcs-courses-tw3740tu"
    # compute-p1: 48-core Intel nodes, at most 3996 MB per core. pack.slurm
    # runs CORES_PER_JOB serial runs side by side in one allocation. The
    # binary is built for the CPU of PARTITION (-C target-cpu=native):
    # build and run on the same partition.
    PARTITION="compute-p1"
    CORES_PER_JOB=24
    # The longest job the account may run, hours (DelftBlue education:
    # 24): submit.sh caps its time limits at this.
    MAX_JOB_HOURS=24
    # submit.sh packs runs one after another into an array element up to
    # this many hours.
    PACK_HOURS=24
    FULL_PARTITION="compute-p1"
    FULL_CORES=24
    BUILD_PARTITION="compute-p1"
    BUILD_CPUS=16
    BUILD_RUSTFLAGS="-C target-cpu=native"
    SLURM_CONSTRAINT=""
    # Everything large lives on scratch (the home quota is small): the
    # cargo build directory, the binary and the run directories. Scratch
    # is not backed up and is cleaned after some weeks: copy the collected
    # results (collect.py writes them into runs/taskNN/) back to the
    # repository. A RUNS_ROOT set before wins.
    RUNS_ROOT="${RUNS_ROOT:-/scratch/$USER/reactive-md-runs}"
    # Python 3 with numpy for the generators and collect.py (the
    # generators need only the standard library).
    PYTHON_MODULES="2026 cpu python py-numpy"
    PYTHON_VENV=""
    ;;
esac
MC_BIN="$RUNS_ROOT/bin/mc"

# Python: the modules, or the virtual environment.
if [ -n "$PYTHON_MODULES" ] && type module > /dev/null 2>&1; then
    # shellcheck disable=SC2086
    module load $PYTHON_MODULES > /dev/null 2>&1 || echo "config.sh: module load $PYTHON_MODULES failed" >&2
fi
if [ -n "$PYTHON_VENV" ] && [ -f "$PYTHON_VENV/bin/activate" ] && [ -z "${VIRTUAL_ENV:-}" ]; then
    # shellcheck disable=SC1091
    source "$PYTHON_VENV/bin/activate"
fi

# sbatch options of config.sh: the account and the node constraint.
slurm_common() {
    local out=()
    if [ -n "$ACCOUNT" ]; then out+=(--account="$ACCOUNT"); fi
    if [ -n "$SLURM_CONSTRAINT" ]; then out+=(--constraint="$SLURM_CONSTRAINT"); fi
    if [ ${#out[@]} -gt 0 ]; then printf '%s\n' "${out[@]}"; fi
}

# The production time step in fs of the PatchyLJ toys: 0.214 fs
# (dt* = 1.25e-4), the step task 7 justifies for all three tested toys
# (runs/patchylj/task07-nve-validation/RESULTS.md; D = 4, B = 3 alone
# passes up to 0.428 fs).
PATCHY_TIME_STEP_FS="0.214"
# The production time step in fs of the constant-K family K = 5 sigma^3
# (models/patchy_lj/K5): 0.428 fs (dt* = 2.5e-4), the step task 7 of the
# family justifies for all five barriers (runs/patchylj-k5/task07/RESULTS.md;
# B = 1.5, 3, 7, 10 pass up to 0.856 fs, B = 5 up to 0.428 fs).
PATCHY_K5_TIME_STEP_FS="0.428"

export CLUSTER ACCOUNT PARTITION CORES_PER_JOB MAX_JOB_HOURS PACK_HOURS RUNS_ROOT MC_BIN
export FULL_PARTITION FULL_CORES BUILD_PARTITION BUILD_CPUS BUILD_RUSTFLAGS SLURM_CONSTRAINT
export PYTHON_MODULES PYTHON_VENV
export PATCHY_TIME_STEP_FS PATCHY_K5_TIME_STEP_FS
