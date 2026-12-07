#!/usr/bin/env python3
"""Task 9: the constrained hybrid Monte Carlo (HMC) of the rods.

The move itself (Maxwell-Boltzmann bead velocities projected onto the
rod constraints, centre-of-mass velocity removed, H0 = U + K, exactly
`FixedSteps` RATTLE steps, min(1, exp(-beta dH)), full rollback on
rejection) is in src/moves/molecule_mc/hybrid.rs; its reversibility,
rollback, constraint and free-rotor checks are unit tests (`cargo test
--release molecule_mc`). This campaign measures how it samples, against
local moves and NVT molecular dynamics, per model and density (N = 256):

    local      translations, rotations, reorientations, AVBMC
    hmc100     local + HybridMC with FixedSteps 100 (the roadmap's move)
    hmcmax100  local + HybridMC with MaximumSteps 100 (lengths 1..100)
    hmconly    HybridMC FixedSteps 100 and AVBMC, no local moves
    nvtmd      NVT molecular dynamics (SVR), the physical reference, from the
               final state of `local` (stage md, campaign task09-hmc-md)

The hybrid time step starts at the production MD step, is tuned towards
65% acceptance in the equilibration only and frozen in the production.
Its weight makes a hybrid trial (100 force passes) cost about as much
as the local trials of a cycle. collect.py compares the means (U, P,
f_d), the acceptance, and the effective sample size per CPU hour.

    python3 make_inputs.py [--models ...] [--test]
    ../submit.sh $RUNS_ROOT/task09-hmc
    # when it has finished:
    python3 make_inputs.py md
    ../submit.sh $RUNS_ROOT/task09-hmc-md
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "lib"))
import common as c  # noqa: E402

MODELS = ["no2", "seed:T=1,D=4,B=4"]
DENSITIES = [0.2, 0.4]
N = 256


def md(args):
    t = args.test
    source = Path(args.root or c.runs_root()) / "task09-hmc"
    camp = c.Campaign("task09-hmc-md", args.root, t)
    for spec in args.models:
        model = c.load_model(spec)
        name = model["name"]
        dt = c.production_dt(model)
        for rho in args.densities:
            for seed in range(1, (args.replicas or 3) + 1):
                start = source / name / f"rho{rho:g}" / "local" / f"s{seed}" / "output.h5"
                if not t and not start.exists():
                    sys.exit(f"{start} is missing: run task09-hmc first")
                nvt = c.shrink(c.steps_for(50.0, dt), t)
                nve = c.shrink(c.steps_for(1000.0, dt), t)
                every = max(1, round(20.0 / dt))
                inp = c.md_input(model, N, rho, dt, nvt, nve, seed=100 + seed, sample_every=every)
                inp["Ensemble"] = "NVT"
                inp["MolecularDynamics"] = {"TimeStep": dt, "Thermostat": {"TimeConstant": 100.0}}
                inp["RestartFile"] = str(start)
                c.add_clusters(inp, model, every)
                inp["Description"] += " (task 9: NVT MD reference from the local MC state)"
                camp.add(f"{name}/rho{rho:g}/nvtmd/s{seed}", inp,
                         {**c.model_meta(model), "n": N, "rho": rho, "seed": seed, "method": "nvtmd",
                          "temperature_K": c.temperature_k(model), "dt_fs": dt},
                         c.md_hours(N, nvt + nve, rho))
    camp.write()


def main():
    ap = c.parser(__doc__, MODELS)
    ap.add_argument("stage", nargs="?", choices=["mc", "md"], default="mc")
    ap.add_argument("--densities", type=float, nargs="+", default=DENSITIES)
    args = ap.parse_args()
    if args.stage == "md":
        md(args)
        return
    t = args.test
    camp = c.Campaign("task09-hmc", args.root, t)
    for spec in args.models:
        model = c.load_model(spec)
        name = model["name"]
        dt = c.production_dt(model)
        # Local weights 1 + 1 + 0.25 + 0.25 + 0.25 = 2.75 per molecule;
        # a hybrid trial costs ~100 N single-molecule energies.
        weight = round(2.75 / (100 * N), 7)
        for rho in args.densities:
            for seed in range(1, (args.replicas or 3) + 1):
                cycles, eq = c.shrink(100_000, t, 200), c.shrink(20_000, t, 100)
                common = {**c.model_meta(model), "n": N, "rho": rho, "seed": seed,
                          "temperature_K": c.temperature_k(model)}
                variants = {
                    "local": None,
                    "hmc100": {"Probability": weight, "TimeStep": dt, "FixedSteps": 100},
                    "hmcmax100": {"Probability": weight, "TimeStep": dt, "MaximumSteps": 100},
                    "hmconly": {"Probability": 0.02, "TimeStep": dt, "FixedSteps": 100},
                }
                for method, hybrid in variants.items():
                    run_cycles = cycles // 20 if method == "hmconly" else cycles
                    run_eq = eq // 20 if method == "hmconly" else eq
                    if t:
                        run_cycles, run_eq = max(run_cycles, 100), max(run_eq, 100)
                    inp = c.mc_input(model, N, rho, run_cycles, run_eq, seed=seed, sample_every=10, hybrid=hybrid)
                    if method == "hmconly":
                        for k in ("Translation", "Rotation", "Reorientation"):
                            del inp["Systems"][0][k]
                        inp["Output"]["EquilibrationSamples"]["Frequency"] = 1
                        inp["Output"]["ProductionSamples"]["Frequency"] = 1
                        inp["Sampling"]["Averages"]["Frequency"] = 1
                    c.add_clusters(inp, model, 10 if method != "hmconly" else 1)
                    inp["Description"] += f" (task 9: {method})"
                    extra = 1.0 if hybrid is None else 2.0
                    camp.add(f"{name}/rho{rho:g}/{method}/s{seed}", inp, {**common, "method": method},
                             c.mc_hours(N, run_cycles + run_eq, rho, extra))
    camp.write()


if __name__ == "__main__":
    main()
