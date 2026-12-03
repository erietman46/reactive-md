#!/usr/bin/env python3
"""Write the run directories of task 12 (reaction kinetics, roadmap 13).

    python3 make_inputs.py OUT_DIR [MODEL ...] [options]
    python3 make_inputs.py OUT_DIR --test          # a few hundred steps each

Every MODEL, a model file or `no2-baseline` (default: the NO2 baseline of
model.py and every models/*.json that select_families.py wrote), gets REPLICAS run directories
OUT_DIR/<model>/r<NN>/input.json, each with its own seed: a random start,
1000 tau (--equilibration-tau) of SVR-thermostatted equilibration at the
target temperature, then 1000 tau (--production-tau) of NVE production (physical dynamics, as
roadmap 13.1 asks; no thermostat perturbs the kinetics) with the clusters
sampler: the events, rate constants, lifetime and waiting-time
distributions and the dimer-fraction relaxation (docs/cluster-sampling.md).
OUT_DIR/<model>/model.json keeps the model's parameters and targets for
collect.py. OUT_DIR/tasks.txt lists the run directories, line k for Slurm array index
k (../md/run.slurm); submit.sh submits it.

The time step, both stages: NO2 at --no2-dt-fs (default 0.21402559 fs,
dt* = 1.25e-4, the production step from task 7, PRODUCTION_TIME_STEP_FS
of ../config.sh); the toys (a = 0.2 sigma, a heavier patch) at --toy-dt-fs,
which has no default: set it from their own task 7 sweep (TOY_TIME_STEP_FS
in submit.sh). --test falls back to the NO2 step for them, to check the
inputs only.

The run length must be at least 20 relaxation times of the dimer fraction
of the slowest model (the run warns otherwise, and collect.py flags it);
lengthen all runs with --production-tau TAU, or one model's with
--production-tau MODEL=TAU, after a first look.
"""

import argparse
import json
import sys
from pathlib import Path

sys.dont_write_bytecode = True  # no __pycache__ in runs/
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "md"))
from model import NO2_BASELINE, engine_input, read_model, tau_fs  # noqa: E402
from template import production_time_step_fs, set_no2_sites  # noqa: E402  (../md/template.py)

HERE = Path(__file__).resolve().parent
NO2_TIME_STEP_FS = production_time_step_fs()  # dt* = 1.25e-4, PRODUCTION_TIME_STEP_FS of ../config.sh
REPLICAS = 8
MOLECULES = 256
RHO_STAR = 0.4  # N sigma^3 / V
FIRST_SEED = 20261201

# Lengths in tau = 1712.2 fs: the campaign and the check (--test).
LENGTHS = {
    "production": {
        # From a random start of monomers: NO2 dimerises slowly (task 8: f_d
        # still rising after 1.5 ns at 300 K), and the NVE production must
        # start in equilibrium.
        "equilibration": 1000.0,  # 1.7 ns
        "production": 1000.0,  # 1.7 ns
        "samples": 0.05,  # energy, T, P
        "clusters": 0.001,  # 1.7 fs: resolves the events and recrossings
        "print": 25.0,
    },
    "test": {
        "equilibration": 0.02,
        "production": 0.05,
        "samples": 0.005,
        "clusters": 0.001,
        "print": 0.025,
    },
}


def steps(time_fs, dt_fs):
    """The whole number of time steps of `time_fs` (at least 1)."""
    return max(1, round(time_fs / dt_fs))


def run_input(template, model, dt, seed, production_tau, lengths):
    """The input of one run of `model` from its engine-input `template`."""
    tau = tau_fs()
    d = json.loads(json.dumps(template))  # a deep copy
    d["Description"] = (
        f"Task 12 {model['name']}: NVE production {production_tau:g} tau after "
        f"{lengths['equilibration']:g} tau of SVR equilibration at {model['temperature_K']} K, "
        f"dt = {dt:.8f} fs, seed {seed}"
    )
    d["RandomSeed"] = seed
    d["NumberOfEquilibrationCycles"] = steps(lengths["equilibration"] * tau, dt)
    d["NumberOfCycles"] = steps(production_tau * tau, dt)
    md = d["MolecularDynamics"]
    md["TimeStep"] = md["EquilibrationTimeStep"] = dt
    out = d["Output"]
    out["PrintFrequency"] = steps(lengths["print"] * tau, dt)
    out["EquilibrationSamples"]["Frequency"] = steps(lengths["samples"] * tau, dt)
    out["ProductionSamples"]["Frequency"] = steps(lengths["samples"] * tau, dt)
    d["Sampling"]["Clusters"]["Frequency"] = steps(lengths["clusters"] * tau, dt)
    return d


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("out", type=Path)
    p.add_argument("models", nargs="*", help="model files or no2-baseline (default: no2-baseline + models/*.json)")
    p.add_argument("--no2-dt-fs", type=float, default=NO2_TIME_STEP_FS)
    p.add_argument("--toy-dt-fs", type=float, default=None, help="the toys' step from their task 7 sweep")
    p.add_argument("--replicas", type=int, default=REPLICAS)
    p.add_argument("--molecules", type=int, default=MOLECULES)
    p.add_argument("--rho", type=float, default=RHO_STAR, help="rho* = N sigma^3 / V")
    p.add_argument(
        "--production-tau",
        action="append",
        default=[],
        metavar="[MODEL=]TAU",
        help="production length in tau, for all models or one (repeatable)",
    )
    p.add_argument("--equilibration-tau", type=float, default=None, help="equilibration length in tau (default 1000)")
    p.add_argument("--test", action="store_true")
    args = p.parse_args()

    lengths = dict(LENGTHS["test" if args.test else "production"])
    if args.equilibration_tau is not None:
        lengths["equilibration"] = args.equilibration_tau
    production = {}
    for item in args.production_tau:
        name, _, value = item.rpartition("=")
        production[name or "*"] = float(value)

    names = args.models or ["no2-baseline", *sorted((HERE / "models").glob("*.json"))]
    models = [
        (NO2_BASELINE, engine_input(NO2_BASELINE)) if name == "no2-baseline" else read_model(Path(name))
        for name in names
    ]

    tasks, seed = [], FIRST_SEED
    for model, template in models:
        toy = model["a"] != NO2_BASELINE["a"]
        dt = args.toy_dt_fs if toy else args.no2_dt_fs
        if dt is None:
            if not args.test:
                sys.exit(f"make_inputs.py: {model['name']} is a toy model: set --toy-dt-fs from its task 7 sweep")
            dt = args.no2_dt_fs
        template = json.loads(json.dumps(template))
        # The size and density of this campaign (the template's are defaults).
        template["Systems"] = engine_input(model, args.molecules, args.rho)["Systems"]
        template["Components"][0]["CreateNumberOfMolecules"] = args.molecules
        if not toy:
            set_no2_sites(template)  # PatchMass and CorePatchDistance of ../config.sh
        production_tau = production.get(model["name"], production.get("*", lengths["production"]))
        if args.test:
            production_tau = lengths["production"]
        (args.out / model["name"]).mkdir(parents=True, exist_ok=True)
        (args.out / model["name"] / "model.json").write_text(json.dumps(model, indent=2) + "\n")
        for r in range(1, args.replicas + 1):
            name = f"{model['name']}/r{r:02d}"
            run_dir = args.out / name
            run_dir.mkdir(parents=True, exist_ok=True)
            d = run_input(template, model, dt, seed, production_tau, lengths)
            (run_dir / "input.json").write_text(json.dumps(d, indent=2) + "\n")
            tasks.append(name)
            seed += 1
        steps_per_run = d["NumberOfEquilibrationCycles"] + d["NumberOfCycles"]
        print(
            f"{model['name']}: {args.replicas} replicas, dt {dt:.8f} fs, production {production_tau:g} tau "
            f"({steps_per_run} steps per run)"
        )
    (args.out / "tasks.txt").write_text("\n".join(tasks) + "\n")
    print(f"{len(tasks)} runs in {args.out}, listed in tasks.txt")


if __name__ == "__main__":
    main()
