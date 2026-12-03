#!/usr/bin/env python3
"""Write the inputs of campaign A (MD check) from template.json.

    python3 make_inputs.py OUT_DIR          # the production inputs
    python3 make_inputs.py OUT_DIR --test   # the same runs, a few hundred steps each

One run directory per (size, ensemble, time step, replica), with its
input.json, and per size a tasks.txt that lists the run directories, one
per line: line k is the task of Slurm array index k (run.slurm).

Every length of the run is set in physical time, so all time steps
sample at the same times: the production, the samples, the cluster
sampling (every 2 fs, the longest time step, so the lifetimes of all
time steps share one lag grid) and the trajectory (the restart point of
a failed step).
"""

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent

SIZES = [256, 2048]
ENSEMBLES = ["NVT", "NVE"]
TIME_STEPS_FS = [0.25, 0.5, 1.0, 2.0]
REPLICAS = 8

RHO_STAR = 0.4  # N sigma^3 / V
SIGMA_A = 3.727
EQUILIBRATION_TIME_STEP_FS = 0.5
THERMOSTAT_TAU_FS = 100.0  # SVR: NVT in both stages, NVE in the equilibration only

# Lengths in physical time: production, test (--test).
LENGTHS = {
    "production": {
        "equilibration_ps": 50.0,
        "production_ps": 2000.0,
        "samples_fs": 100.0,
        "clusters_fs": 2.0,
        "trajectory_ps": 50.0,
        "print_ps": 50.0,
    },
    "test": {
        "equilibration_ps": 0.05,
        "production_ps": 0.2,  # at least 100 time steps of 2 fs
        "samples_fs": 5.0,
        "clusters_fs": 2.0,
        "trajectory_ps": 0.05,
        "print_ps": 0.05,
    },
}


def steps(time_fs, dt_fs):
    """The whole number of time steps of `time_fs` (at least 1)."""
    return max(1, round(time_fs / dt_fs))


def make_input(template, n, ensemble, dt, seed, lengths):
    d = json.loads(json.dumps(template))  # a deep copy
    box = (n / RHO_STAR) ** (1.0 / 3.0) * SIGMA_A
    d["Description"] = (
        f"Campaign A (MD check): {n} rigid NO2, anchor potential, rho* = {RHO_STAR}, "
        f"300 K, {ensemble}, time step {dt} fs, seed {seed}"
    )
    d["Ensemble"] = ensemble
    d["RandomSeed"] = seed
    d["NumberOfEquilibrationCycles"] = steps(
        lengths["equilibration_ps"] * 1000, EQUILIBRATION_TIME_STEP_FS
    )
    d["NumberOfCycles"] = steps(lengths["production_ps"] * 1000, dt)

    md = d["MolecularDynamics"]
    md["TimeStep"] = dt
    md["EquilibrationTimeStep"] = EQUILIBRATION_TIME_STEP_FS
    thermostat = "Thermostat" if ensemble == "NVT" else "EquilibrationThermostat"
    md[thermostat] = {"TimeConstant": THERMOSTAT_TAU_FS}

    out = d["Output"]
    out["PrintFrequency"] = steps(lengths["print_ps"] * 1000, dt)
    out["EquilibrationSamples"]["Frequency"] = steps(
        lengths["samples_fs"], EQUILIBRATION_TIME_STEP_FS
    )
    out["ProductionSamples"]["Frequency"] = steps(lengths["samples_fs"], dt)
    out["Trajectory"]["Frequency"] = steps(lengths["trajectory_ps"] * 1000, dt)

    d["Sampling"]["Clusters"]["Frequency"] = steps(lengths["clusters_fs"], dt)
    d["Systems"][0]["BoxLengths"] = [round(box, 6)] * 3
    d["Components"][0]["CreateNumberOfMolecules"] = n
    return d


def main():
    args = [a for a in sys.argv[1:] if a != "--test"]
    if len(args) != 1:
        sys.exit(__doc__)
    root = Path(args[0])
    lengths = LENGTHS["test" if "--test" in sys.argv else "production"]
    template = json.loads((HERE / "template.json").read_text())

    seed = 20261200  # every run of the campaign gets its own seed
    for n in SIZES:
        tasks = []
        for ensemble in ENSEMBLES:
            for dt in TIME_STEPS_FS:
                for r in range(1, REPLICAS + 1):
                    seed += 1
                    name = f"{ensemble.lower()}_dt{dt}_r{r:02d}"
                    run_dir = root / f"N{n}" / name
                    run_dir.mkdir(parents=True, exist_ok=True)
                    d = make_input(template, n, ensemble, dt, seed, lengths)
                    (run_dir / "input.json").write_text(json.dumps(d, indent=2) + "\n")
                    tasks.append(name)
        (root / f"N{n}" / "tasks.txt").write_text("\n".join(tasks) + "\n")
        print(f"{root / f'N{n}'}: {len(tasks)} runs (tasks.txt)")


if __name__ == "__main__":
    main()
