#!/usr/bin/env python3
"""Write the NO2 high-temperature kinetics of task 12 (roadmap 13).

    python3 make_inputs.py OUT_DIR [--rho RHO ...]   # the campaign (rho* 0.4)
    python3 make_inputs.py OUT_DIR --pilot           # 2 ns at 500 and 600 K first
                                                     # (rho* 0.4 and 0.05)
    python3 make_inputs.py OUT_DIR --test            # every run, a few hundred steps

At 300 K a stable NO2 dimer needs some 16 kT to break (a lifetime of
about 1 us), so MD at 300 K sees almost no dissociations. The rates are
measured instead at TEMPERATURES, where the barrier is a few kT lower,
and collect.py extrapolates them to 300 K along an Arrhenius line.

The NO2 anchor model of ../../md/template.json with the sites and the
production time step of ../../config.sh (PatchMass 2.913844 amu,
CorePatchDistance 1.211275 A, dt = 0.21402559 fs), 256 molecules at
rho* 0.4 (--rho sets others, e.g. --rho 0.4 0.05: a time step at rho*
0.05 costs 0.4 of one at 0.4, but the dilute fluid has fewer dimers and
so fewer events; the pilot runs both, to decide). Like task 11 and
campaign B, every MD run starts from the equilibrium state of an AVBMC
Monte Carlo run at its temperature (the MC -> MD restart, velocities
drawn at ExternalTemperature): MD from a random start reaches the
chemical equilibrium only after nanoseconds, and the production must
start in it. Then SVR (100 fs) for EQUILIBRATION_PS and NVE production
(as the task 12 campaign: no thermostat perturbs the kinetics) with the
clusters sampler of task 12 (template.json: bonds and stable dimers
below 0.70 sigma, stable monomers beyond 0.88 sigma, the PMF barrier
top; samples every 0.001 tau): the committed events, k_a, k_d, the
lifetime and waiting-time distributions and tau_r. Two series:

  mc/T<T>_rho<rho>_r<k>   AVBMC Monte Carlo of 256 molecules at T, rho*
  md/T<T>_rho<rho>_r<k>   the kinetics from the final state of mc/ of
                          the same name (it waits for it: submit.sh)

tasks_<series>.txt lists the runs (line k: Slurm array index k). The
pilot (--pilot, its own OUT_DIR) is the same at 500 and 600 K, 2
replicas, 2 ns of production: collect.py on it gives the event counts
to expect before the full runs are submitted.
"""

import argparse
import json
import sys
from pathlib import Path

sys.dont_write_bytecode = True  # no __pycache__ in runs/
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "md"))
from template import (  # noqa: E402  (../../md/template.py)
    box_edge,
    load_mc_template,
    load_template,
    production_time_step_fs,
    steps,
    tau_fs,
    write_run,
    write_tasks,
)

TEMPERATURES_K = [450.0, 500.0, 550.0, 600.0, 700.0]
PILOT_TEMPERATURES_K = [500.0, 600.0]
MOLECULES = 256
RHO_STARS = {"production": [0.4], "pilot": [0.4, 0.05], "test": [0.4, 0.05]}
REPLICAS = {"production": 4, "pilot": 2, "test": 1}
FIRST_SEED = {"production": 20261301, "pilot": 20261401, "test": 20261301}
THERMOSTAT_TAU_FS = 100.0

LENGTHS = {
    # Monte Carlo cycles (N moves each): f_d settles within 5e4 cycles at
    # rho* 0.4 from a random start at 300 K (task 8), faster when hot
    "production": {"mc": (100000, 10000), "equilibration_ps": 20.0, "production_ps": 20000.0},
    "pilot": {"mc": (100000, 10000), "equilibration_ps": 20.0, "production_ps": 2000.0},
    "test": {"mc": (100, 100), "equilibration_ps": 0.02, "production_ps": 0.05},
}
# The sample intervals in tau = 1712.2 fs, as the task 12 campaign
# (../make_inputs.py): clusters every 0.001 tau resolve the events and
# their recrossings; energy, temperature and pressure every 0.05 tau.
CLUSTERS_TAU = 0.001
SAMPLES_TAU = 0.05


def monte_carlo(base, t, rho, cycles, seed):
    d = json.loads(json.dumps(base))
    equilibration, production = cycles
    d["Description"] = (
        f"Task 12 NO2 kinetics, start state: {MOLECULES} rigid NO2, NVT AVBMC Monte Carlo at {t:g} K, "
        f"rho* = {rho:g}, seed {seed}"
    )
    d["ExternalTemperature"] = t
    d["RandomSeed"] = seed
    d["NumberOfEquilibrationCycles"] = equilibration
    d["NumberOfCycles"] = production
    every = max(1, (equilibration + production) // 100)
    d["Output"] = {
        "PrintFrequency": max(1, (equilibration + production) // 10),
        "EquilibrationSamples": {"Frequency": every},
        "ProductionSamples": {"Frequency": every},
    }
    clusters = load_template()["Sampling"]["Clusters"]
    d["Sampling"] = {
        "Averages": {"Frequency": 10},
        "Clusters": {"Frequency": 10, **{k: clusters[k] for k in ["BondCutoff", "DimerCutoff", "MonomerCutoff"]}},
    }
    d["Systems"][0]["BoxLengths"] = [box_edge(d, MOLECULES, rho)] * 3
    d["Components"][0]["CreateNumberOfMolecules"] = MOLECULES
    return d


def kinetics(base, t, rho, lengths, dt, seed, restart):
    d = json.loads(json.dumps(base))
    tau = tau_fs(d)
    d["Description"] = (
        f"Task 12 NO2 kinetics: {MOLECULES} rigid NO2 at {t:g} K, rho* = {rho:g}, from the Monte Carlo state "
        f"{restart}: SVR ({THERMOSTAT_TAU_FS:g} fs) for {lengths['equilibration_ps']:g} ps, then "
        f"{lengths['production_ps']:g} ps of NVE at dt = {dt} fs; seed {seed}"
    )
    d["Ensemble"] = "NVE"
    d["ExternalTemperature"] = t
    d["RandomSeed"] = seed
    d["RestartFile"] = restart
    d["MolecularDynamics"] = {"TimeStep": dt, "EquilibrationThermostat": {"TimeConstant": THERMOSTAT_TAU_FS}}
    d["NumberOfEquilibrationCycles"] = steps(lengths["equilibration_ps"] * 1000.0, dt)
    d["NumberOfCycles"] = steps(lengths["production_ps"] * 1000.0, dt)

    # At most a twentieth of the production (the --test runs are shorter
    # than the sample intervals).
    def every_tau(t_tau):
        return min(steps(t_tau * tau, dt), max(1, d["NumberOfCycles"] // 20))

    d["Output"] = {
        "PrintFrequency": max(1, d["NumberOfCycles"] // 20),
        "EquilibrationSamples": {"Frequency": every_tau(SAMPLES_TAU)},
        "ProductionSamples": {"Frequency": every_tau(SAMPLES_TAU)},
    }
    d["Sampling"]["Clusters"]["Frequency"] = every_tau(CLUSTERS_TAU)
    d["Systems"][0]["BoxLengths"] = [box_edge(d, MOLECULES, rho)] * 3
    d["Components"][0]["CreateNumberOfMolecules"] = MOLECULES
    return d


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("out", type=Path)
    p.add_argument("--rho", type=float, nargs="+", help="rho* = N sigma^3 / V (default 0.4; pilot 0.4 0.05)")
    mode = p.add_mutually_exclusive_group()
    mode.add_argument("--pilot", action="store_true", help="2 ns at 500 and 600 K, 2 replicas")
    mode.add_argument("--test", action="store_true", help="every run a few hundred steps")
    args = p.parse_args()

    profile = "test" if args.test else "pilot" if args.pilot else "production"
    lengths = LENGTHS[profile]
    temperatures = PILOT_TEMPERATURES_K if args.pilot else TEMPERATURES_K
    dt = production_time_step_fs()
    mc_base, md_base = load_mc_template(), load_template()
    tasks, seed = {}, FIRST_SEED[profile]
    for rho in args.rho or RHO_STARS[profile]:
        for t in temperatures:
            for r in range(1, REPLICAS[profile] + 1):
                name = f"T{t:g}_rho{rho:g}_r{r:02d}"
                write_run(args.out, "mc", name, monte_carlo(mc_base, t, rho, lengths["mc"], seed), tasks)
                restart = f"../../mc/{name}/output.h5"
                d = kinetics(md_base, t, rho, lengths, dt, seed + 1, restart)
                write_run(args.out, "md", name, d, tasks)
                seed += 2
    write_tasks(args.out, tasks)
    print(
        f"{profile}: NO2 at dt = {dt} fs, {lengths['equilibration_ps']:g} ps SVR + "
        f"{lengths['production_ps']:g} ps NVE per run"
    )


if __name__ == "__main__":
    main()
