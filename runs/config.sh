# The settings of every DelftBlue script in runs/: edit them once, here.
# setup.sh, build.slurm and the submit scripts read this file.

# Your project account (sbatch --account). Find yours with
#     sacctmgr show associations user=$USER format=account
# It looks like research-<faculty>-<department> or education-<faculty>-<course>.
ACCOUNT="research-FACULTY-DEPARTMENT" # <-- FILL IN

# compute-p1: Phase 1 nodes, 48 cores (Intel Xeon). compute-p2: Phase 2
# nodes, 64 cores (AMD). The binary is built for the CPU of the partition
# it was built on (-C target-cpu=native): build and run on the same one.
PARTITION="compute-p1"

# Everything large lives on scratch (the home quota is small): the cargo
# build directory, the binary and the run directories.
RUNS_ROOT="/scratch/$USER/no2-runs"
MC_BIN="$RUNS_ROOT/bin/mc"

# The patch mass in amu of the NO2 molecule (46.0055 amu); the core
# takes the rest. It sets the moment of inertia, and the stable time
# step depends on it.
# PLACEHOLDER: empty = the code's default, half the mass on each site.
# Set it once task 5 (roadmap 6.1) has decided the masses, then run task 7.
PATCH_MASS_AMU=""

# The production time step in fs of tasks 8 and 11.
# PLACEHOLDER: set it from the result of task 7 (the largest step that
# passes the dense-fluid test, see runs/README.md), then submit task 8.
PRODUCTION_TIME_STEP_FS=0.5
