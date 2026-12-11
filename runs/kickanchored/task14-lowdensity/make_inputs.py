#!/usr/bin/env python3
"""Task 14: the dilute, homogeneous reacting gas at T* ~ 1.

One NVE trajectory per run gives the equilibrium, the kinetics and the
transport of one toy at a density low enough to stay one phase:

    Clusters             f_d, the association and dissociation events (k_a,
                         k_d), tau_r, the state-gated diffusion of monomers
                         and dimers
    Diffusion, VACF      self-diffusion
    Viscosity            shear viscosity (Einstein-Helfand)
    ThermalConductivity  lambda_eq (heat current, Einstein-Helfand) and, with
                         Clusters, the dimer current: the Onsager split into
                         the frozen lambda_J=0 and the reactive part

Stages (campaigns under RUNS_ROOT):

    python3 make_inputs.py states --toys D=4,B=3 ... --densities 0.01 [--tfactors 1 0.9 1.1]
    python3 make_inputs.py md     --toys D=4,B=3 ... --densities 0.01 [--tfactors ...] --ns 50

--pilot: N = 128, one replica, a tenth of the time.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
import common as c  # noqa: E402

STATES = "task14-states"
#: Seconds per molecule and MD step of the dilute gas on one core (measured
#: 1.9e-7 at rho* = 0.005-0.02, N = 256), times 1.3 for safety.
MD_SECONDS = 2.5e-7


def points(args):
    reps = args.replicas or (1 if args.pilot else 4)
    n = c.pilot_n(args.n, args.pilot)
    out = []
    for spec in c.toy_specs(args.toys):
        model = c.load_model(spec)
        for f in args.tfactors:
            t = round(f * c.temperature_k(model), 4)
            out += [(model, rho, n, t, s) for rho in args.densities for s in range(1, reps + 1)]
    return out


def tag(args):
    return f"-{args.tag}" if args.tag else ""


def state_name(model, rho, n, temperature, seed):
    return f"{model['name']}/rho{rho:g}/n{n}/T{temperature:g}/s{seed}"


def states(args, pts):
    camp = c.Campaign(c.campaign_name(STATES + tag(args), args), args.root, args.test)
    for model, rho, n, t, seed in pts:
        cyc = c.shrink(100_000, args.test, 200, args.pilot)
        inp = c.mc_input(model, n, rho, cyc, cyc, temperature=t, seed=1000 + seed, sample_every=10)
        c.add_clusters(inp, model, 10)
        camp.add(state_name(model, rho, n, t, seed), inp,
                 {**c.model_meta(model), "rho": rho, "n": n, "seed": seed, "method": "mc", "temperature_K": t},
                 c.mc_hours(n, 2 * cyc, rho))
    camp.write()


def md(args, pts):
    t_ = args.test
    camp = c.Campaign(c.campaign_name("task14-" + (args.tag or "lowdensity"), args), args.root, t_)
    states_dir = Path(args.root or c.runs_root()) / c.campaign_name(STATES + tag(args), args)
    for model, rho, n, temperature, seed in pts:
        dt = c.production_dt(model)
        nvt = c.shrink(c.steps_for(200.0, dt), t_, 200, args.pilot)
        nve = c.steps_for(args.ns * 100.0, dt) if args.pilot and not t_ else c.shrink(c.steps_for(args.ns * 1000.0, dt), t_)
        every = max(1, round(10.0 / dt))
        fine = max(1, round(4.0 / dt))
        inp = c.md_input(model, n, rho, dt, nvt, nve, temperature=temperature, seed=seed, sample_every=every * 10)
        start = states_dir / state_name(model, rho, n, temperature, seed) / "output.h5"
        if not t_ and not start.exists():
            sys.exit(f"{start} is missing: run the states stage first")
        inp["RestartFile"] = str(start)
        s = inp["Sampling"]
        s["Diffusion"] = {"Frequency": every, "OrderNBlocks": 8, "OrderNBlockElements": 10}
        s["VelocityAutocorrelation"] = {"Frequency": max(1, round(20.0 / dt)), "MaxLag": 4000, "OriginInterval": 20}
        s["Viscosity"] = {"Frequency": fine, "OrderNBlocks": 8, "OrderNBlockElements": 10}
        s["ThermalConductivity"] = {"Frequency": fine, "OrderNBlocks": 8, "OrderNBlockElements": 10}
        cl = c.add_clusters(inp, model, every, lifetime=True, fraction=True)
        cl.update({"Diffusion": True, "Correlator": "OrderN", "OrderNBlocks": 8, "OrderNBlockElements": 10})
        inp["Description"] += " (task 14: dilute reacting gas)"
        camp.add(f"{model['name']}/rho{rho:g}/n{n}/T{temperature:g}/s{seed}", inp,
                 {**c.model_meta(model), "n": n, "rho": rho, "seed": seed, "dt_fs": dt,
                  "temperature_K": temperature, "B_target": model.get("B")},
                 n * (nvt + nve) * MD_SECONDS / 3600.0)
    camp.write()


def main():
    ap = c.parser(__doc__, [])
    ap.add_argument("stage", choices=["states", "md"])
    ap.add_argument("--toys", nargs="+", required=True, help="toys: D=<D>,B=<B> ...")
    ap.add_argument("--densities", type=float, nargs="+", default=[0.01])
    ap.add_argument("--tfactors", type=float, nargs="+", default=[1.0], help="T / T* of the runs (default 1)")
    ap.add_argument("--n", type=int, default=256)
    ap.add_argument("--tag", help="campaign suffix: task14-states-<tag> and task14-<tag>")
    ap.add_argument("--ns", type=float, default=50.0, help="NVE production per run (ns; default 50)")
    args = ap.parse_args()
    pts = points(args)
    (states if args.stage == "states" else md)(args, pts)


if __name__ == "__main__":
    main()
