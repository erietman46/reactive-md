# The settings of every Snellius script in runs/: edit them once, here.
# setup.sh, build.slurm, submit.sh and pack.slurm read this file; the
# Python generators read the variables it exports (and fall back to the
# same defaults when run by hand without it).
#
# NOT VERIFIED against the Snellius documentation (it was not reachable
# when these scripts were written): the partition names and core counts,
# the minimum allocation, the scratch path and the module names. Check
# them once with `sinfo -s`, `accinfo`, `module avail` / `module spider`
# and the SURF user documentation before the first submission.

# The budget (sbatch --account). `accinfo` lists yours; leave it empty to
# use your default budget.
ACCOUNT="education-eemcs-courses-tw3740tu"

# rome: AMD EPYC 7H12 nodes, 128 cores; genoa: AMD EPYC 9654 nodes, 192
# cores. The smallest allocation of a thin partition is 1/8 node (16
# cores on rome, 24 on genoa), billed whether used or not: pack.slurm
# runs CORES_PER_JOB serial runs side by side in one allocation. The
# binary is built for the CPU of PARTITION (-C target-cpu=native): build
# and run on the same partition.
PARTITION="compute-p1"
CORES_PER_JOB=24
# The longest job the account may run, hours (DelftBlue education: 24):
# submit.sh caps its time limits at this.
MAX_JOB_HOURS=24

# Everything large lives on scratch (the home quota is small): the cargo
# build directory, the binary and the run directories. Scratch is not
# backed up and is cleaned after some weeks: copy the collected results
# (collect.py writes them into runs/taskNN/) back to the repository.
RUNS_ROOT="/scratch/$USER/kickanchored"
MC_BIN="$RUNS_ROOT/bin/mc"

# Python 3 with numpy for the generators and collect.py (the generators
# need only the standard library). `module spider SciPy-bundle` lists
# the versions; a toolchain year has to be loaded first.
PYTHON_MODULES="2026 cpu python py-numpy"

# The production time steps in fs, per model family: task 7 fixes them
# (runs/task07-nve-validation/RESULTS.md); the generators of tasks 8-13
# read them. Until the full task 7 sweep has run, 0.5 fs (dt* = 2.9e-4)
# for both families: the pilot sweep passed the rms criterion at 0.43 fs
# for every system (the NO2 encounter and the stiffest toy dimer need it)
# but could not judge the drift.
NO2_TIME_STEP_FS="0.5"
TOY_TIME_STEP_FS="0.5"

export ACCOUNT PARTITION CORES_PER_JOB MAX_JOB_HOURS RUNS_ROOT MC_BIN
export NO2_TIME_STEP_FS TOY_TIME_STEP_FS
