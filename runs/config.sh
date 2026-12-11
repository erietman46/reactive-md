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

# The production time steps in fs, per model family, from task 7
# (runs/task07-nve-validation/RESULTS.md, the full sweep of 2026-12-11):
# - NO2: 0.214 fs (dt* = 1.25e-4), the justified step by the task 7
#   criterion; only the head-on encounter fails at 0.43 fs (on its drift).
# - toys: 0.85 fs (dt* = 5e-4 is 0.856 fs), justified for D = 4, B = 3 and
#   D = 10, B = 10 and confirmed for D = 4, 6 (B = 5, 7) at 1 fs by stage 2.
#   Toys with D < 4 need 0.43 fs (D = 1, B = 10: the bound dimer); give
#   those campaigns TOY_TIME_STEP_FS=0.43.
NO2_TIME_STEP_FS="0.214"
TOY_TIME_STEP_FS="0.85"

export ACCOUNT PARTITION CORES_PER_JOB MAX_JOB_HOURS RUNS_ROOT MC_BIN
export NO2_TIME_STEP_FS TOY_TIME_STEP_FS
