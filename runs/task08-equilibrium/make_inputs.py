#!/usr/bin/env python3
"""Write the inputs of roadmap task 8: chemical equilibrium and trimers.

    python3 make_inputs.py OUT_DIR            # the campaign
    python3 make_inputs.py OUT_DIR --pilot    # the pilot: PILOT's subset, full lengths
    python3 make_inputs.py OUT_DIR --test     # every run, a few hundred cycles

The model is examples/mc-nvt-anchor-no2.json (NO2 baseline, quintic
switches, ShiftedForce at 2.5 sigma) with the NO2 sites of ../config.sh
(../md/template.py: PatchMass 2.913844 amu, CorePatchDistance 1.211275 A). Every
run samples the clusters (bond criterion R < Rc = 0.70 sigma, roadmap
Table 1) with the patch contacts of the bonds and a few snapshots of the
clusters of 3 or more. Four series, each a directory of run directories
and a tasks_<series>.txt (line k: the run of Slurm array index k):

  grid/T<T>_rho<rho>_r<k>   AVBMC Monte Carlo of 256 molecules from an
                            all-monomer (random) start: the seven JANAF
                            temperatures x RHO_STARS, REPLICAS each
  prepare/T<T>_rho<rho>_r<k>
                            the all-dimer start of the START_CHECKS state
                            points: Monte Carlo at PREPARE_T K, where the
                            equilibrium is all dimers
  dimers/T<T>_rho<rho>_r<k> the same Monte Carlo as grid/, from the
                            final state of prepare/ (waits for it)
  dilute/T<T>_r<k>          the dilute check: DILUTE_N molecules in a box
                            of rho*(T) = min(1 / K_n*(T), DILUTE_RHO_MAX)
                            (K_n from kn_exact.py; a large box at low T),
                            at least DILUTE_RHO_MIN, long runs
  md/T300_rho0.4_r<k>       the MD cross-check: NVT (SVR, 100 fs) at
                            dt* = 1.25e-4 (0.214 fs) from the final state of
                            grid/T300_rho0.4_r<k> (waits for the grid)

The equilibrium of the grid is checked from both sides at START_CHECKS:
grid/ (monomers) and dimers/ (dimers) must meet within their errors.
"""

import json
import sys
from pathlib import Path

sys.dont_write_bytecode = True  # no __pycache__ in runs/
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "md"))
from kn_exact import Model, kn  # noqa: E402  (this directory)
from template import box_edge, load_mc_template, production_time_step_fs, write_run, write_tasks  # noqa: E402

EXAMPLE = Path(__file__).resolve().parents[2] / "examples" / "mc-nvt-anchor-no2.json"

TEMPERATURES = [250.0, 298.15, 300.0, 350.0, 400.0, 450.0, 500.0]  # the JANAF points of the fit
# From the gas to the liquid: 0.01 and 0.05 are gases where the ideal
# mass action is close (B2 rho ~ 1-5%), 0.2 a dense gas, 0.4 the
# transport state point of tasks 8 and 11, 0.8 the liquid.
RHO_STARS = [0.01, 0.05, 0.2, 0.4, 0.8]
N_GRID = 256
REPLICAS = 4
START_CHECKS = [(300.0, 0.4), (300.0, 0.05)]  # (T, rho*) also started from dimers
PREPARE_T = 200.0  # K: K_n* ~ 1e9, every molecule bonded

DILUTE_N = 128
DILUTE_RHO_MAX = 2e-3  # rho*: B2 rho below 1%
DILUTE_RHO_MIN = 2.6e-5  # rho*: a box edge of at most about 800 A (the cell lists)
DILUTE_REPLICAS = 8

MD_STATE = (300.0, 0.4)
MD_TIME_STEP_FS = production_time_step_fs()  # dt* = 1.25e-4 (../config.sh, task 7)
THERMOSTAT_TAU_FS = 100.0

# Cycles (a Monte Carlo cycle is N trial moves) and MD steps, and the
# clusters sample interval; the test lengths only check the inputs.
LENGTHS = {
    "production": {
        # equilibration, production: in the liquid AVBMC changes a bond
        # about once per 4000 cycles (README), so 1e6 cycles give a few
        # hundred independent changes of the composition
        "grid": (200000, 1000000),
        "prepare": (20000, 1000),
        "dilute": (100000, 2000000),
        "md": (5000, 9400000),  # 1 ps of thermostat, then 2.0 ns
        "clusters_mc": 10,
        "clusters_dilute": 10,
        "clusters_md": 100,  # 21 fs
    },
    "test": {
        "grid": (100, 200),
        "prepare": (200, 100),
        "dilute": (100, 200),
        "md": (100, 200),
        "clusters_mc": 10,
        "clusters_dilute": 10,
        "clusters_md": 10,
    },
}
FIRST_SEED = 20260801

# The pilot (--pilot): the start checks at 300 K (rho* 0.05 and 0.4, from
# monomers and from dimers, with the MD cross-check at 0.4) and the dilute
# check at 300 K, 2 replicas each, at the full lengths; some 3 core-hours.
PILOT = {"temperatures": [300.0], "rho_stars": [0.05, 0.4], "replicas": 2}


def monte_carlo(d, label, t, n, rho_star, cycles, clusters_every, seed):
    """The Monte Carlo of `n` molecules at `t` K and rho* `rho_star`."""
    d = json.loads(json.dumps(d))
    equilibration, production = cycles
    d["Description"] = (
        f"Task 8 {label}: {n} rigid NO2 (anchor, quintic), NVT AVBMC Monte Carlo at {t} K, "
        f"rho* = {rho_star:g}, seed {seed}"
    )
    d["ExternalTemperature"] = t
    d["RandomSeed"] = seed
    d["NumberOfEquilibrationCycles"] = equilibration
    d["NumberOfCycles"] = max(production, 1)
    every = max(1, (equilibration + production) // 200)
    d["Output"] = {
        "PrintFrequency": max(1, (equilibration + production) // 20),
        "EquilibrationSamples": {"Frequency": every},
        "ProductionSamples": {"Frequency": every},
    }
    d["Sampling"] = {
        "Averages": {"Frequency": clusters_every},
        "Clusters": {
            "Frequency": clusters_every,
            "BondCutoff": 2.6089,
            "PatchContacts": True,
            "ClusterSnapshots": 5,
        },
    }
    d["Systems"][0]["BoxLengths"] = [box_edge(d, n, rho_star)] * 3
    d["Components"][0]["CreateNumberOfMolecules"] = n
    return d


def molecular_dynamics(d, t, n, rho_star, steps, clusters_every, seed, restart):
    """NVT molecular dynamics from the Monte Carlo state `restart`."""
    d = monte_carlo(d, "md", t, n, rho_star, steps, clusters_every, seed)
    d["SimulationType"] = "MolecularDynamics"
    d["Description"] = (
        f"Task 8 MD cross-check: {n} rigid NO2 from the Monte Carlo state {restart}, "
        f"NVT (SVR {THERMOSTAT_TAU_FS:g} fs) at {t} K, rho* = {rho_star:g}, dt = {MD_TIME_STEP_FS} fs, seed {seed}"
    )
    d["RestartFile"] = restart
    d["MolecularDynamics"] = {"TimeStep": MD_TIME_STEP_FS, "Thermostat": {"TimeConstant": THERMOSTAT_TAU_FS}}
    d["Sampling"]["Clusters"]["FractionCorrelation"] = True
    system = d["Systems"][0]
    for key in ["Translation", "Rotation", "Reorientation", "AVBMC"]:
        system.pop(key, None)
    return d


def dilute_density(t, model):
    """rho*(T) of the dilute check: f_d about 1/2 where the box allows."""
    k_star = kn(t, model)[0] / model.sigma**3
    return min(DILUTE_RHO_MAX, max(DILUTE_RHO_MIN, 1.0 / k_star))


def main():
    profiles = {"--test": "test", "--pilot": "production"}
    args = [a for a in sys.argv[1:] if a not in profiles]
    if len(args) != 1:
        sys.exit(__doc__)
    root = Path(args[0])
    profile = next((profiles[a] for a in sys.argv[1:] if a in profiles), "production")
    lengths = LENGTHS[profile]
    temperatures, rho_stars = TEMPERATURES, RHO_STARS
    replicas, dilute_replicas = REPLICAS, DILUTE_REPLICAS
    if "--pilot" in sys.argv:
        temperatures, rho_stars = PILOT["temperatures"], PILOT["rho_stars"]
        replicas = dilute_replicas = PILOT["replicas"]
    base = load_mc_template()
    model = Model(EXAMPLE)
    tasks = {}
    seed = FIRST_SEED

    for t in temperatures:
        for rho in rho_stars:
            for r in range(1, replicas + 1):
                name = f"T{t:g}_rho{rho:g}_r{r:02d}"
                d = monte_carlo(base, "grid", t, N_GRID, rho, lengths["grid"], lengths["clusters_mc"], seed)
                write_run(root, "grid", name, d, tasks)
                seed += 1
                if (t, rho) in START_CHECKS:
                    prepare = monte_carlo(
                        base, "prepare", PREPARE_T, N_GRID, rho, lengths["prepare"], lengths["clusters_mc"], seed
                    )
                    write_run(root, "prepare", name, prepare, tasks)
                    d = monte_carlo(base, "dimers", t, N_GRID, rho, lengths["grid"], lengths["clusters_mc"], seed + 1)
                    d["RestartFile"] = f"../../prepare/{name}/output.h5"
                    write_run(root, "dimers", name, d, tasks)
                    seed += 2
                if (t, rho) == MD_STATE:
                    restart = f"../../grid/{name}/output.h5"
                    d = molecular_dynamics(
                        base, t, N_GRID, rho, lengths["md"], lengths["clusters_md"], seed, restart
                    )
                    write_run(root, "md", name, d, tasks)
                    seed += 1

    for t in temperatures:
        rho = dilute_density(t, model)
        for r in range(1, dilute_replicas + 1):
            name = f"T{t:g}_r{r:02d}"
            d = monte_carlo(base, "dilute", t, DILUTE_N, rho, lengths["dilute"], lengths["clusters_dilute"], seed)
            write_run(root, "dilute", name, d, tasks)
            seed += 1

    write_tasks(root, tasks)


if __name__ == "__main__":
    main()
