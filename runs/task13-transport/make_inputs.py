#!/usr/bin/env python3
"""Task 13: diffusion, thermal conductivity and viscosity of the reactive fluid.

One NVE trajectory per run gives every transport coefficient at once:

    Diffusion                 the order-n MSD of the unwrapped centres of mass
                              (Einstein: D = slope / 6) and the Onsager
                              coefficient of the single component (the COM
                              displacement: zero while the momentum is);
    VelocityAutocorrelation   the Green-Kubo check of D (the running integral
                              of the COM velocity autocorrelation);
    Viscosity                 the Einstein-Helfand moments of the molecular
                              pressure tensor (task 11 is the detailed study);
    ThermalConductivity       the Einstein-Helfand moments of the molecular
                              heat current (Green-Kubo of J_q, the same integral);
    Clusters                  f_d, tau_r (FractionCorrelation) and the state-gated
                              monomer and dimer diffusion (Diffusion).

Series (N = 256 unless stated, 3 replicas):

    family       the matched-equilibrium family of task 12 (T* = 1, D = 4,
                 B = 1.5, 3, 5, 7) at rho* = 0.1 and 0.4: eta, D, lambda
                 against tau_r at fixed T, rho and f_d
    density      NO2 (300 K) and the toy T* = 1, D = 4, B = 4 at rho* = 0.1,
                 0.2, 0.4, 0.6
    temperature  NO2 at 350, 400, 500 K and the toys T* = 0.5, 2 (D = 4, B = 4)
                 at rho* = 0.4 (with rho* = 0.4 of the density series: T = 300 K, T* = 1)
    size         NO2 and the toy B = 4 at rho* = 0.4 with N = 512, 1024: the
                 finite-size (Yeh-Hummer) correction of D

Stages (campaigns under RUNS_ROOT):

    python3 make_inputs.py states [--test]; ../submit.sh $RUNS_ROOT/task13-states
    python3 make_inputs.py md [--test];     ../submit.sh $RUNS_ROOT/task13-transport
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "lib"))
import common as c  # noqa: E402

FAMILY = "T=1,D=4:1.5,3,5,7"
FAMILY_DENSITIES = [0.1, 0.4]
DENSITY_MODELS = ["no2", "seed:T=1,D=4,B=4"]
DENSITIES = [0.1, 0.2, 0.4, 0.6]
NO2_TEMPERATURES = [350.0, 400.0, 500.0]
TOY_TEMPERATURES = ["seed:T=0.5,D=4,B=4", "seed:T=2,D=4,B=4"]
SIZES = [512, 1024]
STATES = "task13-states"


def points(args):
    """(series, model, rho, n, temperature, seed) of every run."""
    reps = args.replicas or 3
    seeds = range(1, reps + 1)
    out = []
    base, _, barriers = args.family.partition(":")
    for b in barriers.split(","):
        model = c.load_model(f"seed:{base},B={b}")
        out += [("family", model, rho, 256, c.temperature_k(model), s) for rho in FAMILY_DENSITIES for s in seeds]
    for spec in DENSITY_MODELS:
        model = c.load_model(spec)
        out += [("density", model, rho, 256, c.temperature_k(model), s) for rho in DENSITIES for s in seeds]
        out += [("size", model, 0.4, n, c.temperature_k(model), s) for n in SIZES for s in seeds]
    no2 = c.load_model("no2")
    out += [("temperature", no2, 0.4, 256, t, s) for t in NO2_TEMPERATURES for s in seeds]
    for spec in TOY_TEMPERATURES:
        model = c.load_model(spec)
        out += [("temperature", model, 0.4, 256, c.temperature_k(model), s) for s in seeds]
    return out


def state_name(model, rho, n, temperature, seed):
    return f"{model['name']}/rho{rho:g}/n{n}/T{temperature:g}/s{seed}"


def states(args, pts):
    t = args.test
    camp = c.Campaign(STATES, args.root, t)
    done = set()
    for _, model, rho, n, temperature, seed in pts:
        name = state_name(model, rho, n, temperature, seed)
        if name in done:
            continue
        done.add(name)
        cyc, eq = c.shrink(100_000, t, 200), c.shrink(100_000, t, 100)
        inp = c.mc_input(model, n, rho, cyc, eq, temperature=temperature, seed=1000 + seed, sample_every=10)
        c.add_clusters(inp, model, 10)
        inp["Description"] += " (the equilibrated start state of the MD of task 13)"
        camp.add(name, inp, {**c.model_meta(model), "rho": rho, "n": n, "seed": seed, "method": "mc",
                             "temperature_K": temperature}, c.mc_hours(n, cyc + eq, rho))
    camp.write()


def md(args, pts):
    t = args.test
    camp = c.Campaign("task13-transport", args.root, t)
    for series, model, rho, n, temperature, seed in pts:
        dt = c.production_dt(model)
        nvt, nve = c.shrink(c.steps_for(100.0, dt), t), c.shrink(c.steps_for(args.ns * 1000.0, dt), t)
        every = max(1, round(10.0 / dt))
        fine = max(1, round(2.0 / dt))
        inp = c.md_input(model, n, rho, dt, nvt, nve, temperature=temperature, seed=seed, sample_every=every * 10)
        start = Path(args.root or c.runs_root()) / STATES / state_name(model, rho, n, temperature, seed) / "output.h5"
        if not t and not start.exists():
            sys.exit(f"{start} is missing: run the states stage first")
        inp["RestartFile"] = str(start)
        s = inp["Sampling"]
        s["Diffusion"] = {"Frequency": every, "OrderNBlocks": 8, "OrderNBlockElements": 10}
        s["VelocityAutocorrelation"] = {"Frequency": max(1, round(5.0 / dt)), "MaxLag": 4000, "OriginInterval": 20}
        s["Viscosity"] = {"Frequency": fine, "OrderNBlocks": 7, "OrderNBlockElements": 10}
        s["ThermalConductivity"] = {"Frequency": fine, "OrderNBlocks": 7, "OrderNBlockElements": 10}
        cl = c.add_clusters(inp, model, every, fraction=True)
        cl.update({"Diffusion": True, "Correlator": "OrderN", "OrderNBlocks": 8, "OrderNBlockElements": 10})
        inp["Description"] += f" (task 13 {series}: transport)"
        camp.add(f"{series}/{model['name']}/rho{rho:g}/n{n}/T{temperature:g}/s{seed}", inp,
                 {**c.model_meta(model), "series": series, "n": n, "rho": rho, "seed": seed, "dt_fs": dt,
                  "temperature_K": temperature,
                  "B_target": model["name"].split("-B")[-1].split("-")[0] if "-B" in model["name"] else None},
                 c.md_hours(n, nvt + nve, rho) * 1.5)
    camp.write()


def main():
    ap = c.parser(__doc__, [])
    ap.add_argument("stage", choices=["states", "md"])
    ap.add_argument("--family", default=FAMILY, help=f"matched-equilibrium family (default {FAMILY})")
    ap.add_argument("--ns", type=float, default=2.0, help="NVE production per run (ns; default 2)")
    args = ap.parse_args()
    pts = points(args)
    (states if args.stage == "states" else md)(args, pts)


if __name__ == "__main__":
    main()
