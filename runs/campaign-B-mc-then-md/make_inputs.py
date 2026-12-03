#!/usr/bin/env python3
"""Write the inputs of campaign B: Monte Carlo, then MD.

    python3 make_inputs.py OUT_DIR            # the campaign
    python3 make_inputs.py OUT_DIR --test     # every run, a few hundred steps

The time-step test of the dimer-rich fluid. Molecular Monte Carlo with
AVBMC (../md/template.py: load_mc_template) brings rigid NO2 at rho* =
0.4 and 300 K to its chemical equilibrium (about 97% of the molecules in
dimers), which MD from a random start reaches only after nanoseconds
(task 8). Each final state (output.h5, the MC -> MD restart: velocities
drawn at ExternalTemperature) then starts two MD runs: a short SVR
equilibration (EQUILIBRATION_PS) and NVE production of 300 tau, at the
production time step (series mainA) and at half of it (series control),
both from ../config.sh. collect.py (the integration: conserved energy,
drift, momentum, bond residual; the clusters: dimer fraction, bond
length, lifetimes, the state-gated diffusion) compares the two:

  mc/N<n>_r<k>          AVBMC Monte Carlo of n molecules, its own seed
  N<n>/mainA_r<k>       NVE at dt* = 1.25e-4 (0.21402559 fs) from mc/N<n>_r<k>
  N<n>/control_r<k>     NVE at dt* = 6.25e-5 (0.10701279 fs), the same start

at n = 256 and 2048. tasks_mc.txt and tasks_N<n>.txt list the runs
(line k: Slurm array index k).
"""

import json
import sys
from pathlib import Path

sys.dont_write_bytecode = True  # no __pycache__ in runs/
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "md"))
from template import (  # noqa: E402  (../md/template.py)
    box_edge,
    control_time_step_fs,
    load_mc_template,
    load_template,
    production_time_step_fs,
    steps,
    tau_fs,
    write_run,
    write_tasks,
)

TEMPERATURE_K = 300.0
RHO_STAR = 0.4
SIZES = {256: 4, 2048: 2}  # molecules: replicas
FIRST_SEED = 20261201
THERMOSTAT_TAU_FS = 100.0

LENGTHS = {
    "production": {
        # Monte Carlo cycles (N moves each); the dimer fraction settles
        # within 5e4 cycles at rho* 0.4 from a random start (task 8)
        "mc": (100000, 10000),
        "equilibration_ps": 10.0,
        "production_tau": 300.0,
    },
    "test": {"mc": (100, 100), "equilibration_ps": 0.02, "production_tau": 0.05},
}


def monte_carlo(base, n, cycles, seed):
    d = json.loads(json.dumps(base))
    equilibration, production = cycles
    d["Description"] = (
        f"Campaign B start state: {n} rigid NO2, NVT AVBMC Monte Carlo at {TEMPERATURE_K:g} K, "
        f"rho* = {RHO_STAR:g}, seed {seed}"
    )
    d["ExternalTemperature"] = TEMPERATURE_K
    d["RandomSeed"] = seed
    d["NumberOfEquilibrationCycles"] = equilibration
    d["NumberOfCycles"] = production
    every = max(1, (equilibration + production) // 200)
    d["Output"] = {
        "PrintFrequency": max(1, (equilibration + production) // 20),
        "EquilibrationSamples": {"Frequency": every},
        "ProductionSamples": {"Frequency": every},
    }
    clusters = load_template()["Sampling"]["Clusters"]
    d["Sampling"] = {
        "Averages": {"Frequency": 10},
        "Clusters": {"Frequency": 10, **{k: clusters[k] for k in ["BondCutoff", "DimerCutoff", "MonomerCutoff"]}},
    }
    d["Systems"][0]["BoxLengths"] = [box_edge(d, n, RHO_STAR)] * 3
    d["Components"][0]["CreateNumberOfMolecules"] = n
    return d


def molecular_dynamics(base, series, n, lengths, dt, seed, restart):
    d = json.loads(json.dumps(base))
    tau = tau_fs(d)
    d["Description"] = (
        f"Campaign B {series}: {n} rigid NO2 from the Monte Carlo state {restart}, SVR "
        f"({THERMOSTAT_TAU_FS:g} fs) for {lengths['equilibration_ps']:g} ps, then NVE for "
        f"{lengths['production_tau']:g} tau at dt = {dt} fs (dt* = {dt / tau:.4g}), {TEMPERATURE_K:g} K, "
        f"rho* = {RHO_STAR:g}, seed {seed}"
    )
    d["Ensemble"] = "NVE"
    d["ExternalTemperature"] = TEMPERATURE_K
    d["RandomSeed"] = seed
    d["RestartFile"] = restart
    d["MolecularDynamics"] = {"TimeStep": dt, "EquilibrationThermostat": {"TimeConstant": THERMOSTAT_TAU_FS}}
    d["NumberOfEquilibrationCycles"] = steps(lengths["equilibration_ps"] * 1000.0, dt)
    d["NumberOfCycles"] = steps(lengths["production_tau"] * tau, dt)

    # The same sample times in both series: every 0.1 tau, clusters every
    # 100 fs, 100 trajectory frames (the bond residual); at most a
    # twentieth of the production (the --test runs).
    def every_fs(t):
        return min(steps(t, dt), max(1, d["NumberOfCycles"] // 20))

    d["Output"] = {
        "PrintFrequency": max(1, d["NumberOfCycles"] // 20),
        "EquilibrationSamples": {"Frequency": every_fs(0.1 * tau)},
        "ProductionSamples": {"Frequency": every_fs(0.1 * tau)},
        "Trajectory": {"Frequency": max(1, d["NumberOfCycles"] // 100)},
    }
    clusters = d["Sampling"]["Clusters"]
    clusters.update(Frequency=every_fs(100.0), Diffusion=True)
    d["Sampling"] = {"Averages": {"Frequency": every_fs(10.0)}, "Clusters": clusters}
    d["Systems"][0]["BoxLengths"] = [box_edge(d, n, RHO_STAR)] * 3
    d["Components"][0]["CreateNumberOfMolecules"] = n
    return d


def main():
    args = [a for a in sys.argv[1:] if a != "--test"]
    if len(args) != 1:
        sys.exit(__doc__)
    root = Path(args[0])
    lengths = LENGTHS["test" if "--test" in sys.argv else "production"]
    mc_base, md_base = load_mc_template(), load_template()
    series_steps = {"mainA": production_time_step_fs(), "control": control_time_step_fs()}
    tasks, seed = {}, FIRST_SEED
    for n, replicas in SIZES.items():
        for r in range(1, replicas + 1):
            start = f"N{n}_r{r:02d}"
            write_run(root, "mc", start, monte_carlo(mc_base, n, lengths["mc"], seed), tasks)
            restart = f"../../mc/{start}/output.h5"
            for series, dt in series_steps.items():
                d = molecular_dynamics(md_base, series, n, lengths, dt, seed + 1, restart)
                write_run(root, f"N{n}", f"{series}_r{r:02d}", d, tasks)
            seed += 2
    write_tasks(root, tasks)


if __name__ == "__main__":
    main()
