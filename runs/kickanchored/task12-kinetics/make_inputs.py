#!/usr/bin/env python3
"""Task 12: independently adjustable reaction kinetics.

Matched-equilibrium families come straight from the controlled-barrier
toy table: at fixed well depth D the toys share exactly the same
equilibrium constant K (the PMF well, R < R_h = 0.78 sigma, is the same)
while the barrier B (the PMF barrier in k_B T* at T* = 1) varies, so

    T, rho, f_d fixed  ->  tau_r variable.

The default families are D = 4 and D = 2, each with B = 3, 5, 7, 10
(fast to slow; B = 1 is left out); --families changes them ("D=4:1,2,3", "D=6:all"). NO2
runs as a temperature series over the JANAF range (298.15-500 K) for the
Arrhenius parameters of k_d.

Stages (campaigns under RUNS_ROOT):

    make_inputs.py states   task12-states: AVBMC Monte Carlo start states
    make_inputs.py md       task12-kinetics: SVR (NVT) 100 ps, then NVE with
                            the clusters sampler: committed association and
                            dissociation events, rates, lifetimes, waiting
                            times, the dimer-fraction autocorrelation C_f(t)
                            and tau_r = int C_f dt

    python3 make_inputs.py states [--pilot | --test]; ../../submit.sh $RUNS_ROOT/task12-states
    python3 make_inputs.py md [--pilot | --test];     ../../submit.sh $RUNS_ROOT/task12-kinetics

--pilot writes task12-states-pilot and task12-kinetics-pilot: N = 128,
one replica, a tenth of the NVE time (0.5 ns): the event counts and
tau_r tell how long the production must be (at least 20 tau_r).
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
import common as c  # noqa: E402

FAMILIES = ["D=4:3,5,7,10", "D=2:3,5,7,10"]
DENSITIES = [0.1, 0.4]
NO2_TEMPERATURES = [298.15, 350.0, 400.0, 450.0, 500.0]
STATES = "task12-states"


def family_models(spec):
    base, _, barriers = spec.partition(":")
    base = base[4:] if base.startswith("toy:") else base
    if barriers in ("", "all"):
        barriers = ",".join(f"{b:g}" for b in c.TOY_BARRIERS)
    return [(base, b, c.load_model(f"toy:{base},B={b}")) for b in barriers.split(",")]


def points(args):
    """(series, family, model, rho, temperature, seed)."""
    reps = args.replicas or (1 if args.pilot else 3)
    out = []
    for fam in args.families:
        for base, _, model in family_models(fam):
            for rho in args.densities:
                out += [("family", base, model, rho, c.temperature_k(model), s) for s in range(1, reps + 1)]
    if not args.no_no2:
        no2 = c.load_model("no2")
        for temperature in NO2_TEMPERATURES:
            out += [("no2-temperature", "no2", no2, 0.1, temperature, s) for s in range(1, reps + 1)]
    return out


def main():
    ap = c.parser(__doc__, [])
    ap.add_argument("stage", choices=["states", "md"])
    ap.add_argument("--families", nargs="+", default=FAMILIES)
    ap.add_argument("--densities", type=float, nargs="+", default=DENSITIES)
    ap.add_argument("--ns", type=float, default=5.0, help="NVE production per run (ns; default 5)")
    ap.add_argument("--no-no2", action="store_true", help="leave out the NO2 temperature series")
    args = ap.parse_args()
    t, pilot = args.test, args.pilot
    pts = points(args)
    n = c.pilot_n(256, pilot)
    states = c.campaign_name(STATES, args)
    if args.stage == "states":
        camp = c.Campaign(states, args.root, t)
        for series, fam, model, rho, temperature, seed in pts:
            cyc, eq = c.shrink(100_000, t, 200, pilot), c.shrink(100_000, t, 100, pilot)
            inp = c.mc_input(model, n, rho, cyc, eq, temperature=temperature, seed=1000 + seed, sample_every=10)
            c.add_clusters(inp, model, 10)
            camp.add(f"{model['name']}/rho{rho:g}/T{temperature:g}/s{seed}", inp,
                     {**c.model_meta(model), "rho": rho, "n": n, "seed": seed, "temperature_K": temperature},
                     c.mc_hours(n, cyc + eq, rho))
        camp.write()
        return
    camp = c.Campaign(c.campaign_name("task12-kinetics", args), args.root, t)
    for series, fam, model, rho, temperature, seed in pts:
        dt = c.production_dt(model)
        # The pilot: a tenth of the NVE time, not capped at PILOT_STEPS
        # (the events need it).
        nvt = c.shrink(c.steps_for(100.0, dt), t, 200, pilot)
        nve = c.steps_for(args.ns * 100.0, dt) if pilot and not t else c.shrink(c.steps_for(args.ns * 1000.0, dt), t)
        every = max(1, round(10.0 / dt))
        inp = c.md_input(model, n, rho, dt, nvt, nve, temperature=temperature, seed=seed, sample_every=every * 10)
        start = Path(args.root or c.runs_root()) / states / model["name"] / f"rho{rho:g}" / f"T{temperature:g}" / f"s{seed}" / "output.h5"
        if not t and not start.exists():
            sys.exit(f"{start} is missing: run the states stage first")
        inp["RestartFile"] = str(start)
        clusters = c.add_clusters(inp, model, every, lifetime=True, fraction=True)
        clusters.update({"Correlator": "OrderN", "OrderNBlocks": 8, "OrderNBlockElements": 10})
        inp["Description"] += f" (task 12 {series}: reaction kinetics)"
        camp.add(f"{series}/{model['name']}/rho{rho:g}/T{temperature:g}/s{seed}", inp,
                 {**c.model_meta(model), "series": series, "family": fam, "n": n, "rho": rho, "seed": seed,
                  "temperature_K": temperature, "dt_fs": dt,
                  "B_target": model.get("B") if series == "family" else None},
                 c.md_hours(n, nvt + nve, rho))
    camp.write()


if __name__ == "__main__":
    main()
