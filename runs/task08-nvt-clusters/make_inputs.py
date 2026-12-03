#!/usr/bin/env python3
"""Write the inputs of roadmap task 8 (equilibrium and clusters, NVT).

    python3 make_inputs.py TIME_STEP_FS OUT_DIR          # the production inputs
    python3 make_inputs.py TIME_STEP_FS OUT_DIR --test   # a few hundred steps each

TIME_STEP_FS is the production time step, chosen from the result of
task 7 (config.sh: PRODUCTION_TIME_STEP_FS). One run directory per
(size, replica), <size dir>/nvt_r<replica>/input.json; per size a
tasks.txt lists the run directories, one per line: line k is the task
of Slurm array index k (../md/run.slurm).

Lengths are physical times in units of tau = sigma sqrt(m / epsilon) of
NO2, computed below (1.712 ps).
"""

import json
import math
import sys
from pathlib import Path

sys.dont_write_bytecode = True  # no __pycache__ in runs/
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "md"))
from template import load_template, site_masses  # noqa: E402  (runs/md/template.py)

SIZES = [256, 2048]
REPLICAS = 8
RHO_STAR = 0.4  # N sigma^3 / V

# The preparation: from a random start, SVR at 300 K (time constant
# 100 fs) at 0.5 fs, then the production with the same thermostat.
EQUILIBRATION_TIME_STEP_FS = 0.5
THERMOSTAT_TAU_FS = 100.0

# Lengths in units of tau: production, test (--test).
LENGTHS = {
    "production": {
        "equilibration": 30.0,  # 51 ps
        "production": 1200.0,  # 2.05 ns
        "samples": 0.05,  # 86 fs: energy, T, P
        "clusters": 0.001,  # 1.7 fs: the events and lifetimes
        "trajectory": 10.0,  # 17 ps: the restart point of a failed step
        "print": 25.0,
    },
    "test": {
        "equilibration": 0.03,
        "production": 0.2,
        "samples": 0.005,
        "clusters": 0.001,
        "trajectory": 0.1,
        "print": 0.1,
    },
}


def steps(time_fs, dt_fs):
    """The whole number of time steps of `time_fs` (at least 1)."""
    return max(1, round(time_fs / dt_fs))


def make_input(template, tau_fs, n, dt, seed, lengths):
    d = json.loads(json.dumps(template))  # a deep copy
    sigma = template["Components"][0]["ForceField"]["Parameters"]["Sigma"]
    box = (n / RHO_STAR) ** (1.0 / 3.0) * sigma
    d["Description"] = (
        f"Task 8: {n} rigid NO2, anchor potential, rho* = {RHO_STAR}, 300 K, NVT (SVR), "
        f"dt = {dt} fs (dt* = {dt / tau_fs:.6g}), seed {seed}"
    )
    d["Ensemble"] = "NVT"
    d["RandomSeed"] = seed
    d["NumberOfEquilibrationCycles"] = steps(lengths["equilibration"] * tau_fs, EQUILIBRATION_TIME_STEP_FS)
    d["NumberOfCycles"] = max(100, steps(lengths["production"] * tau_fs, dt))
    d["MolecularDynamics"] = {
        "TimeStep": dt,
        "EquilibrationTimeStep": EQUILIBRATION_TIME_STEP_FS,
        "Thermostat": {"TimeConstant": THERMOSTAT_TAU_FS},
    }
    out = d["Output"]
    out["PrintFrequency"] = steps(lengths["print"] * tau_fs, dt)
    out["EquilibrationSamples"]["Frequency"] = steps(lengths["samples"] * tau_fs, EQUILIBRATION_TIME_STEP_FS)
    out["ProductionSamples"]["Frequency"] = steps(lengths["samples"] * tau_fs, dt)
    out["Trajectory"]["Frequency"] = steps(lengths["trajectory"] * tau_fs, dt)
    d["Sampling"]["Clusters"]["Frequency"] = steps(lengths["clusters"] * tau_fs, dt)
    d["Systems"][0]["BoxLengths"] = [round(box, 6)] * 3
    d["Components"][0]["CreateNumberOfMolecules"] = n
    return d


def main():
    args = [a for a in sys.argv[1:] if a != "--test"]
    if len(args) != 2:
        sys.exit(__doc__)
    dt, root = float(args[0]), Path(args[1])
    lengths = LENGTHS["test" if "--test" in sys.argv else "production"]
    template = load_template()  # md/template.json, the masses of PATCH_MASS_AMU (config.sh)
    comp = template["Components"][0]
    params = comp["ForceField"]["Parameters"]
    tau_fs = params["Sigma"] * 1e-10 * math.sqrt(comp["Mass"] * 1.66053906660e-27 / (params["Epsilon"] * 1.380649e-23)) * 1e15

    seed = 20262200  # every run gets its own seed
    for n in SIZES:
        tasks = []
        for r in range(1, REPLICAS + 1):
            seed += 1
            name = f"nvt_r{r:02d}"
            run_dir = root / f"N{n}" / name
            run_dir.mkdir(parents=True, exist_ok=True)
            d = make_input(template, tau_fs, n, dt, seed, lengths)
            (run_dir / "input.json").write_text(json.dumps(d, indent=2) + "\n")
            tasks.append(name)
        (root / f"N{n}" / "tasks.txt").write_text("\n".join(tasks) + "\n")
        core, patch = site_masses(template)
        print(f"{root / f'N{n}'}: {len(tasks)} runs (tasks.txt), dt = {dt} fs = {dt / tau_fs:.6g} tau, core/patch {core:g}/{patch:g} amu")


if __name__ == "__main__":
    main()
