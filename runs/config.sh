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
# step depends on it. Task 5 (roadmap 6.1; README "Site masses and
# inertia" on anchor-md-clusters): 2.913844 amu, core 43.091656 amu,
# I = 4.004 amu A^2, I* = 0.006266 (the rotational speed of the C2 axis
# of NO2). Toy models with a = 0.2 sigma keep I* with 8.947 amu.
# Empty = the code's own default, half the mass on each site.
PATCH_MASS_AMU="2.913844"
# The patch mass in amu of the toy models of task 7 (a = 0.2 sigma,
# md/toy_models.json): 8.947 amu keeps I* = 0.006266 of NO2.
TOY_PATCH_MASS_AMU="8.947"

# The production time step of tasks 8 and 11 in reduced units,
# dt* = dt / tau, tau = sigma sqrt(m / epsilon) = 1712.2047 fs for NO2.
# The generators convert it to fs from the model in md/template.json.
# Chosen from task 7 (runs/README.md, section 2): dt* = 1.25e-4 =
# 0.21402558 fs. The control of task 8 runs at half of it, 6.25e-5 =
# 0.10701279 fs.
PRODUCTION_TIME_STEP_REDUCED=1.25e-4
CONTROL_TIME_STEP_REDUCED=6.25e-5
