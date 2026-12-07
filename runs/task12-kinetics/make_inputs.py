#!/usr/bin/env python3
"""Task 12: independently adjustable reaction kinetics.

Matched-equilibrium families come straight from the toy model generator:
at fixed T* and dimer class D its records share (nearly) the same K_n
while the barrier class B (the PMF barrier in k_BT) varies, so

    T, rho, f_d fixed  ->  tau_r variable.

The default families are T* = 1, D = 4 with B = 1.5, 3, 5, 7 (fast to slow)
and T* = 1, D = 2 with B = 3.5, 5, 7; --families changes them
("T=1,D=4:1.5,3,5,7"). The NO2 baseline is too slow at 300 K (its bond is
~25 kT deep) and runs as a temperature series (450-700 K) for an
Arrhenius extrapolation.

Stages (campaigns under RUNS_ROOT):

    make_inputs.py states   task12-states: AVBMC Monte Carlo start states
    make_inputs.py md       task12-kinetics: SVR (NVT) 100 ps, then NVE with
                            the clusters sampler: committed association and
                            dissociation events, rates, lifetimes, waiting
                            times, the dimer-fraction autocorrelation C_f(t)
                            and tau_r = int C_f dt

    python3 make_inputs.py states [--test]; ../submit.sh $RUNS_ROOT/task12-states
    python3 make_inputs.py md [--test];     ../submit.sh $RUNS_ROOT/task12-kinetics
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "lib"))
import common as c  # noqa: E402

FAMILIES = ["T=1,D=4:1.5,3,5,7", "T=1,D=2:3.5,5,7"]
DENSITIES = [0.1, 0.4]
NO2_TEMPERATURES = [450.0, 500.0, 550.0, 600.0, 700.0]
STATES = "task12-states"


def family_models(spec):
    base, _, barriers = spec.partition(":")
    return [(base, b, c.load_model(f"seed:{base},B={b}")) for b in barriers.split(",")]


def points(args):
    """(series, family, model, rho, temperature, seed)."""
    reps = args.replicas or 3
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
    t = args.test
    pts = points(args)
    n = 256
    if args.stage == "states":
        camp = c.Campaign(STATES, args.root, t)
        for series, fam, model, rho, temperature, seed in pts:
            cyc, eq = c.shrink(100_000, t, 200), c.shrink(100_000, t, 100)
            inp = c.mc_input(model, n, rho, cyc, eq, temperature=temperature, seed=1000 + seed, sample_every=10)
            c.add_clusters(inp, model, 10)
            camp.add(f"{model['name']}/rho{rho:g}/T{temperature:g}/s{seed}", inp,
                     {**c.model_meta(model), "rho": rho, "n": n, "seed": seed, "temperature_K": temperature},
                     c.mc_hours(n, cyc + eq, rho))
        camp.write()
        return
    camp = c.Campaign("task12-kinetics", args.root, t)
    for series, fam, model, rho, temperature, seed in pts:
        dt = c.production_dt(model)
        nvt, nve = c.shrink(c.steps_for(100.0, dt), t), c.shrink(c.steps_for(args.ns * 1000.0, dt), t)
        every = max(1, round(10.0 / dt))
        inp = c.md_input(model, n, rho, dt, nvt, nve, temperature=temperature, seed=seed, sample_every=every * 10)
        start = Path(args.root or c.runs_root()) / STATES / model["name"] / f"rho{rho:g}" / f"T{temperature:g}" / f"s{seed}" / "output.h5"
        if not t and not start.exists():
            sys.exit(f"{start} is missing: run the states stage first")
        inp["RestartFile"] = str(start)
        clusters = c.add_clusters(inp, model, every, lifetime=True, fraction=True)
        clusters.update({"Correlator": "OrderN", "OrderNBlocks": 8, "OrderNBlockElements": 10})
        inp["Description"] += f" (task 12 {series}: reaction kinetics)"
        camp.add(f"{series}/{model['name']}/rho{rho:g}/T{temperature:g}/s{seed}", inp,
                 {**c.model_meta(model), "series": series, "family": fam, "n": n, "rho": rho, "seed": seed,
                  "temperature_K": temperature, "dt_fs": dt,
                  "B_target": model["name"].split("-B")[-1].split("-")[0] if series == "family" else None},
                 c.md_hours(n, nvt + nve, rho))
    camp.write()


if __name__ == "__main__":
    main()
