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

    family       the matched-equilibrium family of task 12 (D = 4, B = 3, 5,
                 7, 10: the same K, barriers from 3 to 10 k_B T*) at rho* =
                 0.1 and 0.4: eta, D, lambda against tau_r at fixed T, rho and f_d
    density      NO2 (298.15 K) and the toy D = 4, B = 3 (T* = 1) at rho* = 0.1,
                 0.2, 0.4, 0.6
    temperature  NO2 at 350, 400, 500 K and the toy D = 4, B = 3 at T/T* = 0.8
                 and 1.25, rho* = 0.4 (with rho* = 0.4 of the density series)
    size         NO2 and the toy D = 4, B = 3 at rho* = 0.4 with N = 512, 1024:
                 the finite-size (Yeh-Hummer) correction of D
    toys         (with --toys) the transport map of the toy table: every toy of
                 the selection (`all` = the 171 models with B >= 2, `D=4` a row, `B=3` a
                 column, `D=4,B=3` one model) at T* = 1 and --toy-densities
                 (default 0.4), --toy-replicas (default 2) replicas each

    --series picks the series (default family density temperature size, plus
    toys when --toys is given).

Stages (campaigns under RUNS_ROOT):

    python3 make_inputs.py states [--pilot | --test]; ../../submit.sh $RUNS_ROOT/task13-states
    python3 make_inputs.py md [--pilot | --test];     ../../submit.sh $RUNS_ROOT/task13-transport

The whole toy table without B = 1 (about 171 x 2 x 0.9 = 315 core-hours at 2 ns):

    python3 make_inputs.py states --series toys --toys all
    python3 make_inputs.py md --series toys --toys all

--pilot writes task13-states-pilot and task13-transport-pilot: N = 128,
one replica, a tenth of the NVE time (0.2 ns): the short-time parts of
the MSD, the VACF and the Helfand moments, and the cost per nanosecond
of every model, before the production.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
import common as c  # noqa: E402

FAMILY = "D=4:3,5,7,10"
FAMILY_DENSITIES = [0.1, 0.4]
REFERENCE_TOY = "toy:D=4,B=3"
DENSITY_MODELS = ["no2", REFERENCE_TOY]
DENSITIES = [0.1, 0.2, 0.4, 0.6]
NO2_TEMPERATURES = [350.0, 400.0, 500.0]
TOY_TEMPERATURE_FACTORS = [0.8, 1.25]
SIZES = [512, 1024]
STATES = "task13-states"
SERIES = ["family", "density", "temperature", "size"]


def points(args):
    """(series, model, rho, n, temperature, seed) of every run."""
    pilot = args.pilot
    reps = args.replicas or (1 if pilot else 3)
    seeds = range(1, reps + 1)
    n0 = c.pilot_n(256, pilot)
    series = args.series or (SERIES + (["toys"] if args.toys else []))
    out = []
    if "family" in series:
        base, _, barriers = args.family.partition(":")
        if barriers in ("", "all"):
            barriers = ",".join(f"{b:g}" for b in c.TOY_BARRIERS)
        for b in barriers.split(","):
            model = c.load_model(f"toy:{base},B={b}")
            out += [("family", model, rho, n0, c.temperature_k(model), s) for rho in FAMILY_DENSITIES for s in seeds]
    for spec in DENSITY_MODELS:
        model = c.load_model(spec)
        if "density" in series:
            out += [("density", model, rho, n0, c.temperature_k(model), s) for rho in DENSITIES for s in seeds]
        if "size" in series and not pilot:
            out += [("size", model, 0.4, n, c.temperature_k(model), s) for n in SIZES for s in seeds]
    if "temperature" in series:
        no2 = c.load_model("no2")
        out += [("temperature", no2, 0.4, n0, t, s) for t in NO2_TEMPERATURES for s in seeds]
        toy = c.load_model(REFERENCE_TOY)
        out += [("temperature", toy, 0.4, n0, round(f * c.temperature_k(toy), 4), s)
                for f in TOY_TEMPERATURE_FACTORS for s in seeds]
    if "toys" in series:
        toy_seeds = range(1, (args.toy_replicas or (1 if pilot else 2)) + 1)
        for spec in c.toy_specs(args.toys or ["all"]):
            model = c.load_model(spec)
            out += [("toys", model, rho, n0, c.temperature_k(model), s)
                    for rho in args.toy_densities for s in toy_seeds]
    return out


def state_name(model, rho, n, temperature, seed):
    return f"{model['name']}/rho{rho:g}/n{n}/T{temperature:g}/s{seed}"


def states(args, pts):
    t, pilot = args.test, args.pilot
    camp = c.Campaign(c.campaign_name(STATES, args), args.root, t)
    done = set()
    for _, model, rho, n, temperature, seed in pts:
        name = state_name(model, rho, n, temperature, seed)
        if name in done:
            continue
        done.add(name)
        cyc, eq = c.shrink(100_000, t, 200, pilot), c.shrink(100_000, t, 100, pilot)
        inp = c.mc_input(model, n, rho, cyc, eq, temperature=temperature, seed=1000 + seed, sample_every=10)
        c.add_clusters(inp, model, 10)
        inp["Description"] += " (the equilibrated start state of the MD of task 13)"
        camp.add(name, inp, {**c.model_meta(model), "rho": rho, "n": n, "seed": seed, "method": "mc",
                             "temperature_K": temperature}, c.mc_hours(n, cyc + eq, rho))
    camp.write()


def md(args, pts):
    t, pilot = args.test, args.pilot
    name = c.campaign_name("task13-transport", args)
    if args.series == ["toys"]:
        name = name.replace("task13-transport", "task13-toys")
    camp = c.Campaign(name, args.root, t)
    states_dir = Path(args.root or c.runs_root()) / c.campaign_name(STATES, args)
    for series, model, rho, n, temperature, seed in pts:
        dt = c.production_dt(model)
        nvt = c.shrink(c.steps_for(100.0, dt), t, 200, pilot)
        nve = c.steps_for(args.ns * 100.0, dt) if pilot and not t else c.shrink(c.steps_for(args.ns * 1000.0, dt), t)
        every = max(1, round(10.0 / dt))
        fine = max(1, round(2.0 / dt))
        inp = c.md_input(model, n, rho, dt, nvt, nve, temperature=temperature, seed=seed, sample_every=every * 10)
        start = states_dir / state_name(model, rho, n, temperature, seed) / "output.h5"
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
                  "temperature_K": temperature, "B_target": model.get("B")},
                 c.md_hours(n, nvt + nve, rho) * 1.5)
    camp.write()


def main():
    ap = c.parser(__doc__, [])
    ap.add_argument("stage", choices=["states", "md"])
    ap.add_argument("--family", default=FAMILY, help=f"matched-equilibrium family (default {FAMILY})")
    ap.add_argument("--ns", type=float, default=2.0, help="NVE production per run (ns; default 2)")
    ap.add_argument("--series", nargs="+", choices=SERIES + ["toys"],
                    help="the series (default: family density temperature size, and toys with --toys)")
    ap.add_argument("--toys", nargs="+", help="the toys of the toys series: all, D=<D>, B=<B>, D=<D>,B=<B>")
    ap.add_argument("--toy-densities", type=float, nargs="+", default=[0.4])
    ap.add_argument("--toy-replicas", type=int)
    args = ap.parse_args()
    pts = points(args)
    (states if args.stage == "states" else md)(args, pts)


if __name__ == "__main__":
    main()
