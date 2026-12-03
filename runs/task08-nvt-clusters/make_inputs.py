#!/usr/bin/env python3
"""Write the inputs of roadmap task 8 (equilibrium and clusters, NVT).

    python3 make_inputs.py DT_STAR CONTROL_DT_STAR OUT_DIR          # the campaign
    python3 make_inputs.py DT_STAR CONTROL_DT_STAR OUT_DIR --test   # a few hundred steps each

DT_STAR is the production time step in units of tau = sigma sqrt(m /
epsilon) (config.sh: PRODUCTION_TIME_STEP_REDUCED, from task 7), and
CONTROL_DT_STAR the smaller step of the time-step control
(CONTROL_TIME_STEP_REDUCED); both are converted to fs here, with tau of
the model in ../md/template.json (1712.2047 fs for NO2).

Per size and replica three runs, in <OUT_DIR>/N<size>/:

  mainA_r<k>    equilibration, then production 0 - 300 tau at DT_STAR
  mainB_r<k>    production 300 - 1200 tau at DT_STAR, from the final
                state of mainA_r<k> (it waits for it: submit.sh)
  control_r<k>  the same equilibration (same seed, same step: the same
                state), then production 0 - 300 tau at CONTROL_DT_STAR

The main run is split at 300 tau because the dimer fraction still drifts
(the runs start from monomers): the control is compared with the same
window of the main run, mainA, not with a later one. Per series a
tasks_<series>.txt lists its run directories, one per line: line k is
the task of Slurm array index k (../md/run.slurm).
"""

import json
import sys
from pathlib import Path

sys.dont_write_bytecode = True  # no __pycache__ in runs/
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "md"))
from template import load_template, site_masses, tau_fs  # noqa: E402  (runs/md/template.py)

SIZES = [256, 2048]
REPLICAS = 8
RHO_STAR = 0.4  # N sigma^3 / V
FIRST_SEED = 20262201  # replica k of size n: its own seed, shared by mainA and control

# The preparation: from a random start, SVR at 300 K (time constant
# 100 fs) at 0.5 fs, then the production with the same thermostat.
EQUILIBRATION_TIME_STEP_FS = 0.5
THERMOSTAT_TAU_FS = 100.0

# Lengths in units of tau: the campaign, the check (--test).
LENGTHS = {
    "production": {
        "equilibration": 30.0,  # 51 ps
        "mainA": 300.0,  # 0.51 ns
        "mainB": 900.0,  # 1.54 ns: 1200 tau (2.05 ns) of main production in all
        "control": 300.0,  # a quarter of the main run, the window of mainA
        "samples": 0.05,  # 86 fs: energy, T, P
        "clusters": 0.001,  # 1.7 fs: the events, lifetimes and displacements
        "trajectory": 10.0,  # 17 ps
        "print": 25.0,
    },
    "test": {
        "equilibration": 0.03,
        "mainA": 0.05,
        "mainB": 0.1,
        "control": 0.05,
        "samples": 0.005,
        "clusters": 0.001,
        "trajectory": 0.025,
        "print": 0.05,
    },
}
SERIES = ["mainA", "mainB", "control"]


def steps(time_fs, dt_fs):
    """The whole number of time steps of `time_fs` (at least 1)."""
    return max(1, round(time_fs / dt_fs))


def make_input(template, tau, n, series, dt_star, seed, replica, lengths):
    d = json.loads(json.dumps(template))  # a deep copy
    dt = round(dt_star * tau, 10)
    sigma = template["Components"][0]["ForceField"]["Parameters"]["Sigma"]
    box = (n / RHO_STAR) ** (1.0 / 3.0) * sigma
    window = {"mainA": "0-300", "mainB": "300-1200", "control": "0-300"}[series]
    d["Description"] = (
        f"Task 8 {series}: {n} rigid NO2, anchor potential, rho* = {RHO_STAR}, 300 K, NVT (SVR), "
        f"dt* = {dt_star:g} (dt = {dt:.8f} fs), production {window} tau, seed {seed}"
    )
    d["Ensemble"] = "NVT"
    d["RandomSeed"] = seed
    d["NumberOfCycles"] = max(100, steps(lengths[series] * tau, dt))
    d["MolecularDynamics"] = {"TimeStep": dt, "Thermostat": {"TimeConstant": THERMOSTAT_TAU_FS}}
    out = d["Output"]
    if series == "mainB":
        # Continue mainA: its final sites and velocities, no equilibration.
        d["RestartFile"] = f"../mainA_r{replica:02d}/coordnew.xyz"
        d["NumberOfEquilibrationCycles"] = 0
        out.pop("EquilibrationSamples", None)
    else:
        d["NumberOfEquilibrationCycles"] = steps(lengths["equilibration"] * tau, EQUILIBRATION_TIME_STEP_FS)
        d["MolecularDynamics"]["EquilibrationTimeStep"] = EQUILIBRATION_TIME_STEP_FS
        out["EquilibrationSamples"]["Frequency"] = steps(lengths["samples"] * tau, EQUILIBRATION_TIME_STEP_FS)
    out["PrintFrequency"] = steps(lengths["print"] * tau, dt)
    out["ProductionSamples"]["Frequency"] = steps(lengths["samples"] * tau, dt)
    out["Trajectory"]["Frequency"] = steps(lengths["trajectory"] * tau, dt)
    clusters = d["Sampling"]["Clusters"]
    clusters["Frequency"] = steps(lengths["clusters"] * tau, dt)
    clusters["Diffusion"] = True  # the centre-of-mass displacements of monomers and dimers
    d["Systems"][0]["BoxLengths"] = [round(box, 6)] * 3
    d["Components"][0]["CreateNumberOfMolecules"] = n
    return d


def main():
    args = [a for a in sys.argv[1:] if a != "--test"]
    if len(args) != 3:
        sys.exit(__doc__)
    dt_main, dt_control, root = float(args[0]), float(args[1]), Path(args[2])
    lengths = LENGTHS["test" if "--test" in sys.argv else "production"]
    template = load_template()  # md/template.json, the masses of PATCH_MASS_AMU (config.sh)
    tau = tau_fs(template)
    dt_of = {"mainA": dt_main, "mainB": dt_main, "control": dt_control}

    seed = FIRST_SEED
    for n in SIZES:
        tasks = {s: [] for s in SERIES}
        for r in range(1, REPLICAS + 1):
            for series in SERIES:
                name = f"{series}_r{r:02d}"
                run_dir = root / f"N{n}" / name
                run_dir.mkdir(parents=True, exist_ok=True)
                # mainB continues mainA; its thermostat gets a seed of its own.
                s = seed + 1000 if series == "mainB" else seed
                d = make_input(template, tau, n, series, dt_of[series], s, r, lengths)
                (run_dir / "input.json").write_text(json.dumps(d, indent=2) + "\n")
                tasks[series].append(name)
            seed += 1
        for series in SERIES:
            (root / f"N{n}" / f"tasks_{series}.txt").write_text("\n".join(tasks[series]) + "\n")
        core, patch = site_masses(template)
        print(
            f"{root / f'N{n}'}: {REPLICAS} replicas x {', '.join(SERIES)}; dt* {dt_main:g} = {dt_main * tau:.8f} fs, "
            f"control {dt_control:g} = {dt_control * tau:.8f} fs (tau {tau:.4f} fs); core/patch {core:g}/{patch:g} amu"
        )


if __name__ == "__main__":
    main()
