# The settings of every DelftBlue script in runs/: edit them once, here.
# setup.sh, build.slurm, every submit.sh and the generators (through the
# variables submit.sh exports) read this file. A generator run by hand
# without it takes the same values as its defaults.

# Your project account (sbatch --account). Find yours with
#     sacctmgr show associations user=$USER format=account
# It looks like research-<faculty>-<department> or education-<faculty>-<course>.
ACCOUNT="research-FACULTY-DEPARTMENT" # <-- FILL IN

# compute-p1: Phase 1 nodes, 48 cores (Intel Xeon). compute-p2: Phase 2
# nodes, 64 cores (AMD). Not checked against the DelftBlue documentation:
# confirm with `sinfo -s`. The binary is built for the CPU of the
# partition it was built on (-C target-cpu=native): build and run on the
# same one.
PARTITION="compute-p1"

# Everything large lives on scratch (the home quota is small): the cargo
# build directory, the binary and the run directories.
RUNS_ROOT="/scratch/$USER/no2-runs"
MC_BIN="$RUNS_ROOT/bin/mc"

# The NO2 molecule (46.0055 amu): the core-patch distance a = 0.325 sigma
# and the patch mass that gives the moment of inertia of the C2 axis of
# NO2 (docs/molecules.md, "Site masses and inertia"): 2.913844 amu on the
# patch, 43.091656 amu on the core, I = 4.004 amu A^2, I* = 0.006266. The
# stable time step depends on the masses, so every campaign uses these.
CORE_PATCH_DISTANCE_A="1.211275"
PATCH_MASS_AMU="2.913844"
# The toy models (a = 0.2 sigma, md/toy_models.json): 8.947 amu keeps
# the I* of NO2.
TOY_PATCH_MASS_AMU="8.947"

# The NO2 molecular-dynamics time step of every campaign (fs): dt* =
# 1.25e-4 of tau = sigma sqrt(m / epsilon) = 1712.2047 fs, from the task 7
# validation (README.md, Task 7). The control runs of a campaign that has
# them use half of it, dt* = 6.25e-5. Task 7 itself sweeps the step.
PRODUCTION_TIME_STEP_FS="0.21402559"
CONTROL_TIME_STEP_FS="0.10701279"

# What the generators and run scripts read from the environment.
export MC_BIN CORE_PATCH_DISTANCE_A PATCH_MASS_AMU TOY_PATCH_MASS_AMU
export PRODUCTION_TIME_STEP_FS CONTROL_TIME_STEP_FS
