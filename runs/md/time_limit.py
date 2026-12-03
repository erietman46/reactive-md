#!/usr/bin/env python3
"""The Slurm time limit of one series of a campaign.

    python3 time_limit.py DIR [TASKS]

The same arguments as run.slurm: the runs DIR/<line>/input.json of every
line of the tasks file TASKS (default tasks.txt; a path relative to DIR).
Estimates the longest of them from its cycles and the cost measured on a
local machine (one core, release build), and prints SAFETY times it as
HH:MM:SS, at least an hour. The rates (runs/README.md, "Cost"):

  MD, rigid NO2      NO2_STEPS_PER_S time steps per second at 256
                     molecules and rho* 0.4, the cost proportional to N
                     and to (0.3 + 1.7 rho*) as for the Monte Carlo (the
                     pairs); the transport samplers (Viscosity,
                     ThermalConductivity) cost TRANSPORT more
  MD, atoms          ATOM_STEPS_PER_S time steps per second at 500 atoms
  Monte Carlo        (0.3 + 1.7 rho*) ms per cycle (N trial moves) at 256
                     molecules, proportional to N; a HybridMC move adds
                     its expected force passes per cycle
"""

import json
import sys
from pathlib import Path

NO2_STEPS_PER_S = 8000.0  # 256 molecules, rho* 0.4, clusters every 100 fs (task 8)
SAFETY = 2.5
# 5900 steps per second with the samplers of task 11 against 7700 with
# the clusters of task 12 every 8 steps, on a shared 4-core machine; rho*
# 0.6 took 1.43 times rho* 0.4 there (the density factor below: 1.35)
TRANSPORT = 1.3
ATOM_STEPS_PER_S = 1000.0  # 500 Lennard-Jones atoms, cut-off 2.5 sigma (measured: 1050)


def pair_cost(rho_star):
    """The relative cost of the pairs at rho* (ms per cycle of 256 molecules in MC)."""
    return 0.3 + 1.7 * rho_star


def seconds(d):
    """The expected CPU seconds of the input `d`."""
    comp = d["Components"][0]
    n = comp["CreateNumberOfMolecules"]
    cycles = d["NumberOfCycles"] + d["NumberOfEquilibrationCycles"]
    if d["SimulationType"] == "MolecularDynamics" and "Sites" not in comp:
        return cycles / ATOM_STEPS_PER_S * n / 500.0
    sigma = comp["ForceField"]["Parameters"]["Sigma"]
    system = d["Systems"][0]
    rho_star = n * sigma**3 / system["BoxLengths"][0] ** 3
    if d["SimulationType"] == "MolecularDynamics":
        cost = cycles / NO2_STEPS_PER_S * n / 256.0 * pair_cost(rho_star) / pair_cost(0.4)
        if {"Viscosity", "ThermalConductivity"} & set(d.get("Sampling", {})):
            cost *= TRANSPORT
        return cost
    per_cycle = pair_cost(rho_star) * 1e-3 * n / 256.0
    hybrid = system.get("HybridMC")
    if hybrid:
        moves = sum(
            system.get(k, {}).get("Probability", 0.0) for k in ["Translation", "Rotation", "Reorientation"]
        ) + sum(system.get("AVBMC", {}).get(k, 0.0) for k in ["InProbability", "OutProbability"])
        trials = n * hybrid["Probability"] / (moves + hybrid["Probability"])
        length = hybrid.get("FixedSteps", (hybrid.get("MaximumSteps", 1) + 1) / 2)
        per_cycle += trials * length / NO2_STEPS_PER_S * n / 256.0
    return cycles * per_cycle


def main():
    if len(sys.argv) not in (2, 3):
        sys.exit(__doc__)
    root = Path(sys.argv[1])
    tasks = sys.argv[2] if len(sys.argv) == 3 else "tasks.txt"
    names = (root / tasks).read_text().split()
    worst = max(seconds(json.loads((root / name / "input.json").read_text())) for name in names)
    minutes = max(60, int(SAFETY * worst / 60) + 1)
    print(f"{minutes // 60:02d}:{minutes % 60:02d}:00")


if __name__ == "__main__":
    main()
