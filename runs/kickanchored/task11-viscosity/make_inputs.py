#!/usr/bin/env python3
"""Task 11: the pressure and the shear viscosity.

Stages (campaigns under RUNS_ROOT):

    make_inputs.py states    task11-states: AVBMC Monte Carlo start states
                             (an equilibrated composition) of every point
    make_inputs.py md        task11-viscosity: from each state SVR (NVT) for
                             100 ps, then NVE; the LJ benchmark needs no state

The MD series:

    lj        argon at T* = 0.722, rho* = 0.8442 (N = 500, cut-off 2.5 sigma):
              the Einstein-Helfand viscosity against eta* = 3.24 (Meier,
              Laesecke and Kabelac 2004, full potential) and the pressure
    main      per model at rho* = 0.2, 0.4, 0.6, N = 256, 5 replicas, 2 ns NVE:
              the stress tensor every 10 fs (Green-Kubo, xy, xz, yz and the
              normal differences) and the Helfand moments every 2 fs
    size      rho* = 0.4 with N = 512 and 1024 (3 replicas)
    timestep  rho* = 0.4 at half the production step (3 replicas)
    short     rho* = 0.4, 50 ps with the stress tensor every step: the short-time
              (constraint, rotational) part of the stress autocorrelation

    python3 make_inputs.py states [--models ...] [--pilot | --test]
    ../../submit.sh $RUNS_ROOT/task11-states
    python3 make_inputs.py md [--models ...] [--pilot | --test]
    ../../submit.sh $RUNS_ROOT/task11-viscosity

--pilot writes task11-states-pilot and task11-viscosity-pilot: the main
series only, N = 128, one replica, a tenth as long (200 ps of NVE), and
the short series; enough for the plateau region of the Helfand moments
and the cost per nanosecond.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
import common as c  # noqa: E402

MODELS = ["no2", "toy:D=4,B=3"]
DENSITIES = [0.2, 0.4, 0.6]
STATES = "task11-states"


def points(args):
    """(series, model, rho, n, seed, dt factor) of every rod run."""
    reps = args.replicas or (1 if args.pilot else 5)
    out = []
    for spec in args.models:
        model = c.load_model(spec)
        n = c.pilot_n(256, args.pilot)
        for rho in DENSITIES:
            out += [("main", model, rho, n, s, 1.0) for s in range(1, reps + 1)]
        if args.pilot:
            out += [("short", model, 0.4, n, 1, 1.0)]
            continue
        out += [("size", model, 0.4, n, s, 1.0) for n in (512, 1024) for s in range(1, 4)]
        out += [("timestep", model, 0.4, 256, s, 0.5) for s in range(1, 4)]
        out += [("short", model, 0.4, 256, 1, 1.0)]
    return out


def argon(t, seed, pilot=False):
    edge = round((500 / 0.8442) ** (1 / 3) * 3.405, 6)
    return {
        "SimulationType": "MolecularDynamics",
        "Description": "Task 11 LJ benchmark: argon at T* = 0.722, rho* = 0.8442, the Einstein-Helfand viscosity",
        "Ensemble": "NVE", "ExternalTemperature": round(0.722 * 119.8, 4), "RandomSeed": seed,
        "NumberOfEquilibrationCycles": c.shrink(20000, t, 200, pilot),
        "NumberOfCycles": c.shrink(400000, t, 200, pilot),
        "MolecularDynamics": {"TimeStep": 5.0, "EquilibrationThermostat": {"TimeConstant": 500.0}},
        "Output": {"PrintFrequency": 40000, "EquilibrationSamples": {"Frequency": 100},
                   "ProductionSamples": {"Frequency": 100}},
        "Sampling": {"Averages": {"Frequency": 100},
                     "Viscosity": {"Frequency": 2, "OrderNBlocks": 6, "OrderNBlockElements": 10}},
        "Systems": [{"BoxLengths": [edge] * 3}],
        "Components": [{"Name": "Ar", "Mass": 39.948, "CreateNumberOfMolecules": 500,
                        "ForceField": {"Potential": "LennardJones",
                                       "Parameters": {"Epsilon": 119.8, "Sigma": 3.405, "Cutoff": 8.5125}}}],
    }


def md(args):
    t, pilot = args.test, args.pilot
    camp = c.Campaign(c.campaign_name("task11-viscosity", args), args.root, t)
    states = c.campaign_name(STATES, args)
    for seed in range(1, 2 if pilot else 4):
        camp.add(f"lj/s{seed}", argon(t, seed, pilot), {"series": "lj", "model": "argon", "n": 500, "rho": 0.8442,
                                                 "seed": seed, "dt_fs": 5.0, "temperature_K": 86.4956},
                 c.md_hours(500, 420000, 1.0) / 4)
    for series, model, rho, n, seed, factor in points(args):
        dt = round(c.production_dt(model) * factor, 6)
        ps = 50.0 if series == "short" else 2000.0
        nvt = c.shrink(c.steps_for(100.0, dt), t, 200, pilot)
        nve = c.shrink(c.steps_for(ps, dt), t, 200, pilot)
        every = max(1, round(20.0 / dt))
        inp = c.md_input(model, n, rho, dt, nvt, nve, seed=seed, sample_every=every)
        inp["RestartFile"] = c.state_file(states, model, rho, n, seed, args.root, t)
        stress_every = 1 if series == "short" else max(1, round(10.0 / dt))
        helfand_every = max(1, round(2.0 / dt))
        inp["Sampling"]["StressTensor"] = {"Frequency": stress_every}
        inp["Sampling"]["Viscosity"] = {"Frequency": helfand_every, "OrderNBlocks": 6, "OrderNBlockElements": 10}
        c.add_clusters(inp, model, every)
        inp["Description"] += f" (task 11 {series}: pressure and viscosity)"
        camp.add(f"{series}/{model['name']}/rho{rho:g}/n{n}/dt{dt:g}/s{seed}", inp,
                 {**c.model_meta(model), "series": series, "n": n, "rho": rho, "seed": seed, "dt_fs": dt,
                  "stress_every_fs": stress_every * dt, "temperature_K": c.temperature_k(model)},
                 c.md_hours(n, nvt + nve, rho) * 1.2)
    camp.write()


def main():
    ap = c.parser(__doc__, MODELS)
    ap.add_argument("stage", choices=["states", "md"])
    args = ap.parse_args()
    if args.stage == "states":
        todo = sorted({(m["name"], rho, n, s): (m, rho, n, s) for _, m, rho, n, s, _ in points(args)}.items())
        c.write_states(c.campaign_name(STATES, args), [v for _, v in todo], args.root, args.test,
                       pilot=args.pilot)
    else:
        md(args)


if __name__ == "__main__":
    main()
