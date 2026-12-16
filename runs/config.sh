# The settings of every cluster script in runs/ (DelftBlue, HAL or
# Snellius), for
# the PatchyLJ campaigns (under $RUNS_ROOT/patchylj): edit
# them once, here.
# setup.sh, build.slurm, submit.sh and pack.slurm read this file; the
# Python generators read the variables it exports (and fall back to the
# same defaults when run by hand without it).
#
# DelftBlue: in use since December 2026. HAL and Snellius: see their
# profiles below.

# The cluster: delftblue (default), hal (the HAL9000 cluster) or snellius
# (SURF, the Stage 3 production). Set CLUSTER=... in ~/.bashrc (the jobs
# inherit it); without it, a host name that starts with "hal" selects hal
# and a full host name with "snellius" selects snellius.
if [ -z "${CLUSTER:-}" ]; then
    case $(hostname -f 2> /dev/null || hostname) in
        hal*) CLUSTER=hal ;;
        *snellius*) CLUSTER=snellius ;;
        *) CLUSTER=delftblue ;;
    esac
fi
# The memory per core of a run (sbatch --mem-per-cpu); the runs of 1024
# monomers need some 100 MB. A profile may lower it to its nodes' share.
MEM_PER_CPU="2G"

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
snellius)
    # Snellius (SURF): Slurm, the module environment of a year (2024),
    # AMD Rome nodes (128 cores, 1.75 GB per core) on the `rome` partition
    # and Genoa nodes (192 cores) on `genoa`; jobs of a partial node take
    # whole eighths (16 cores on rome) and are charged per core-hour of the
    # budget (sbatch --account, `accinfo` lists yours).
    # NOT VERIFIED on Snellius yet: check the partitions (`sinfo`), the
    # module names (`module avail Python SciPy-bundle`), the budget, and
    # the scratch policy before the first submission.
    ACCOUNT=""
    PARTITION="rome"
    CORES_PER_JOB=16
    MAX_JOB_HOURS=120
    PACK_HOURS=24
    MEM_PER_CPU="1G"
    BUILD_PARTITION="rome"
    BUILD_CPUS=16
    BUILD_RUSTFLAGS="-C target-cpu=native"
    SLURM_CONSTRAINT=""
    # scratch-shared is not backed up and is cleaned of files untouched
    # for some weeks: collect.py writes the results into the repository.
    RUNS_ROOT="${RUNS_ROOT:-/scratch-shared/$USER/reactive-md-runs}"
    PYTHON_MODULES="2024 Python/3.12.3-GCCcore-13.3.0 SciPy-bundle/2024.05-gfbf-2024a matplotlib/3.9.2-gfbf-2024a"
    PYTHON_VENV=""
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

# The production time step in fs of the PatchyLJ models (Table 2,
# models/patchy_lj): 0.4 fs (dt* = 2.3e-4). The NVE energy drift stays
# second order in dt up to 0.4 fs and not at 0.5 fs: the steep inner wall
# of the double well (r_b = 0.6 sigma) and the 6-degree patch switch set it
# (src/md/patchy_forces/tests.rs).
PATCHY_TIME_STEP_FS="0.4"

export CLUSTER ACCOUNT PARTITION CORES_PER_JOB MAX_JOB_HOURS PACK_HOURS MEM_PER_CPU RUNS_ROOT MC_BIN
export BUILD_PARTITION BUILD_CPUS BUILD_RUSTFLAGS SLURM_CONSTRAINT
export PYTHON_MODULES PYTHON_VENV
export PATCHY_TIME_STEP_FS
