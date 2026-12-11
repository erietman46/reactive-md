#!/usr/bin/env python3
"""Stage 2 (phase IV): validate the reaction kinetics and the transport
methodology on the state points of the stage 1 screening, before any
production.

The points: by default every D with a recommended density in the stage 1
database (runs/kickanchored/stage1-screening/screening_database.json, or --database),
at the barriers B = 5 and 7 (--barriers), the pair whose equilibrium
composition agreed best; or given by hand, --points D=4,B=5,rho=0.01 ...

Series (campaigns under RUNS_ROOT; `states` first, the rest restart from
its final states):

    states   NVT Monte Carlo with AVBMC (chemical bond criterion): the
             equilibrated start states, and the MC composition the MD must
             reproduce; every point and replica, and the size series
    md       SVR (NVT) 200 ps, then NVE production (--ns, default 50 ns):
             clusters with lifetimes, events, stable states and the
             dimer-fraction relaxation; self-diffusion (MSD, order-n) and
             a VACF out to 1 ns; viscosity and thermal conductivity
             (Einstein-Helfand, with the dimer current); 200 trajectory
             frames; samples every ps (energy, temperatures)
    nvt      the same production in NVT (SVR, tau = 1 ps), 2 replicas: the
             MD composition with a thermostat
    dt       NVE from the same states at dt = 0.25, 0.5 and 1.0 fs (--dts),
             200 ps each: energy conservation and temperature
    size     the md production at N = 256, 1024, 4096 (--sizes) for the
             first point (--size-ns, default 20 ns), 2 replicas: finite-size
             effects of composition, kinetics and transport

The composition checks (check 3: do MC and MD reach the same equilibrium?):

    mclong   AVBMC Monte Carlo four times as long as the states (--mc-long-
             cycles, default 400000 + 400000), with independent seeds
             (11, 12, 13): is the MC composition converged?
    starts   AVBMC start states at other temperatures (--start-temperatures,
             default T* = 1.5: few dimers), --relax-replicas (default 2)
             seeds, of the points with a barrier of --relax-barriers (default
             every point): the monomer-rich side
    relax    NVT MD (SVR) at the target T* = 1 from both sides: from the
             starts states (monomer-rich) and from a hand-built homogeneous
             gas of dimers (f_d = 1, lib/states.py dimer_gas; --no-dimer-
             start leaves it out), --relax-replicas each; a short SVR
             equilibration (--relax-equil-ns, default 0.2 ns), then
             --relax-ns (default 100 ns) NVT production, whose potential
             energy every ps follows the composition. Both sides must reach
             one composition, the MD equilibrium, and it must be the MC one.
             (A dimer-rich start from MC at T* = 0.9 condenses near the
             boundary: the December 2026 run; the dimer gas replaces it.)

collect.py evaluates the eight checks of the validation checklist and
writes validation.json: the time step, N, replicas and production length
stage 3 takes.

    python3 make_inputs.py states mclong starts [--pilot]
    python3 make_inputs.py md nvt dt size relax [--pilot]
    python3 collect.py $RUNS_ROOT/stage2-md --states $RUNS_ROOT/stage2-states --nvt $RUNS_ROOT/stage2-nvt \\
        --dt $RUNS_ROOT/stage2-dt --size $RUNS_ROOT/stage2-size --mc-long $RUNS_ROOT/stage2-mclong \\
        --starts $RUNS_ROOT/stage2-starts --relax $RUNS_ROOT/stage2-relax --update-results
"""

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "lib"))
import common as c  # noqa: E402
import reactive_md as rmd  # noqa: E402
import states as start_states  # noqa: E402

DATABASE = HERE.parent / "stage1-screening" / "screening_database.json"


def parse_point(text):
    kv = dict(item.split("=") for item in text.split(","))
    return {"D": float(kv["D"]), "B": float(kv["B"]), "rho": float(kv["rho"]), "T_star": float(kv.get("T", 1.0))}


def points_from_database(path, barriers, t_star):
    db = json.loads(Path(path).read_text())
    out = []
    for s in db["selection"].values():
        if s["series"] != "grid" or abs(s["T_star"] - t_star) > 1e-9 or s["recommended_density"] is None:
            continue
        out += [{"D": s["D"], "B": b, "rho": s["recommended_density"], "T_star": t_star} for b in barriers]
    return out


def selected_points(args):
    if args.points:
        return [parse_point(p) for p in args.points]
    path = Path(args.database) if args.database else DATABASE
    if not path.exists():
        if args.test or args.pilot:
            print(f"{path} missing: the test/pilot points D=4, B={args.barriers}, rho*=0.01", file=sys.stderr)
            return [{"D": 4.0, "B": b, "rho": 0.01, "T_star": 1.0} for b in args.barriers]
        sys.exit(f"{path} is missing: run and collect stage 1 first, or give --points D=..,B=..,rho=..")
    pts = points_from_database(path, args.barriers, args.t_star)
    if not pts:
        sys.exit(f"{path}: no D with a suitable density at T* = {args.t_star:g}; give --points")
    return pts


def model_of(p):
    return c.load_model(f"toy:D={p['D']:g},B={p['B']:g}")


def run_name(model, p, n, seed, extra=""):
    return rmd.point_name(model, p, n, seed, extra)


def state_name(model, p, n, seed):
    return run_name(model, p, n, seed)


def runs(args):
    """(point, model, n, seed) of the md series and of the size series."""
    pts = selected_points(args)
    reps = args.replicas or (1 if args.pilot else 3)
    n = c.pilot_n(args.n, args.pilot)
    main = [(p, model_of(p), n, s) for p in pts for s in range(1, reps + 1)]
    sizes = [c.pilot_n(x, args.pilot) for x in args.sizes]
    if args.pilot and len(set(sizes)) < 2:  # the pilot box cap leaves one size: compare 128 with 512
        sizes = [c.PILOT_N, 4 * c.PILOT_N]
    size_reps = 1 if args.pilot else 2
    size = [(pts[0], model_of(pts[0]), m, s) for m in dict.fromkeys(sizes) for s in range(1, size_reps + 1)]
    return main, size


def states(args):
    main, size = runs(args)
    camp = c.Campaign(c.campaign_name("stage2-states", args), args.root, args.test)
    unique = {(p["D"], p["B"], p["rho"], p["T_star"], n, seed): (p, model, n, seed) for p, model, n, seed in main + size}
    for p, model, n, seed in unique.values():
        cyc = c.shrink(100_000, args.test, 200, args.pilot)
        inp, meta, h = rmd.state_input(model, p, n, seed, cyc, args.test, args.bond_energy_eps, "stage 2 start state")
        camp.add(state_name(model, p, n, seed), inp, meta, h)
    camp.write({"stage": 2, "series": "states"})


def mclong(args):
    main, _ = runs(args)
    camp = c.Campaign(c.campaign_name("stage2-mclong", args), args.root, args.test)
    reps = 1 if args.pilot else args.mc_long_replicas
    points = {(p["D"], p["B"], p["rho"], p["T_star"], n): (p, model, n) for p, model, n, _ in main}
    for p, model, n in points.values():
        for seed in range(11, 11 + reps):
            cyc = c.shrink(args.mc_long_cycles, args.test, 200, args.pilot)
            inp, meta, h = rmd.state_input(model, p, n, seed, cyc, args.test, args.bond_energy_eps,
                                           "stage 2 long Monte Carlo")
            camp.add(state_name(model, p, n, seed), inp, {**meta, "series": "mclong"}, h)
    camp.write({"stage": 2, "series": "mclong"})


def relax_points(args):
    """(point, model, n) of the starts and relax series: the main points
    with a barrier of --relax-barriers (every point without it)."""
    main, _ = runs(args)
    out = {}
    for p, model, n, _ in main:
        if args.relax_barriers is None or any(abs(p["B"] - b) < 1e-9 for b in args.relax_barriers):
            out[(p["D"], p["B"], p["rho"], p["T_star"], n)] = (p, model, n)
    return list(out.values())


def relax_replicas(args):
    return 1 if args.pilot else args.relax_replicas


def starts(args):
    camp = c.Campaign(c.campaign_name("stage2-starts", args), args.root, args.test)
    for p, model, n in relax_points(args):
        for t in args.start_temperatures:
            q = {**p, "T_star": t}
            for seed in range(1, relax_replicas(args) + 1):
                cyc = c.shrink(100_000, args.test, 200, args.pilot)
                inp, meta, h = rmd.state_input(
                    model, q, n, seed, cyc, args.test, args.bond_energy_eps,
                    f"stage 2 start state at T* = {t:g} (composition away from T* = {p['T_star']:g})")
                camp.add(state_name(model, q, n, seed), inp,
                         {**meta, "series": "starts", "target_T_star": p["T_star"]}, h)
    camp.write({"stage": 2, "series": "starts"})


def relax(args):
    """NVT MD at the target T* from both sides: the starts states (seed s
    from the start of seed s) and the dimer gas."""
    camp = c.Campaign(c.campaign_name("stage2-relax", args), args.root, args.test)
    states_dir = Path(args.root or c.runs_root()) / c.campaign_name("stage2-starts", args)
    dt_of = {}
    for p, model, n in relax_points(args):
        dt = dt_of.setdefault(model["name"], c.production_dt(model))
        common = dict(test=args.test, pilot=args.pilot, ensemble="NVT", sampling=True,
                      bond_energy_eps=args.bond_energy_eps, equil_ps=1000.0 * args.relax_equil_ns)
        for seed in range(1, relax_replicas(args) + 1):
            for k, t in enumerate(args.start_temperatures):
                start = states_dir / state_name(model, {**p, "T_star": t}, n, seed) / "output.h5"
                inp, meta, h = rmd.production_input(
                    model, p, n, 20 * seed + k, args.relax_ns, dt, start,
                    label=f"stage 2 relaxation from the T* = {t:g} composition", **common)
                camp.add(run_name(model, p, n, seed, f"/from-T{t:g}"), inp,
                         {**meta, "series": "relax", "replica": seed, "start": f"T*={t:g}", "start_T_star": t,
                          "equil_ns": args.relax_equil_ns}, h)
            if args.dimer_start:
                rods = start_states.dimer_gas(model, n, p["rho"], meta_temperature(p), seed=100 + seed)
                inp, meta, h = rmd.production_input(
                    model, p, n, 20 * seed + 9, args.relax_ns, dt, "start.xyz", check_start=False,
                    label="stage 2 relaxation from a gas of dimers (f_d = 1)", **common)
                inp["Systems"][0]["BoxLengths"] = [rods.box] * 3
                camp.add(run_name(model, p, n, seed, "/from-dimers"), inp,
                         {**meta, "series": "relax", "replica": seed, "start": "dimers", "start_f_d": 1.0,
                          "equil_ns": args.relax_equil_ns}, h,
                         {"start.xyz": rods.xyz(f"stage 2 gas of {n // 2} dimers, {model['name']}")})
    camp.write({"stage": 2, "series": "relax"})


def meta_temperature(p):
    """The temperature in K of a point (T* epsilon), as the inputs use it."""
    return round(p["T_star"] * c.EPSILON_K, 4)


def md_run(args, p, model, n, seed, ns, ensemble="NVE", dt=None, sampling=True, extra=""):
    states_dir = Path(args.root or c.runs_root()) / c.campaign_name("stage2-states", args)
    start = states_dir / state_name(model, p, n, seed) / "output.h5"
    return rmd.production_input(model, p, n, seed, ns, dt or c.production_dt(model), start, args.test, args.pilot,
                                ensemble, sampling, args.bond_energy_eps, label=f"stage 2 validation{extra}")


def md(args, series):
    main, size = runs(args)
    camp = c.Campaign(c.campaign_name(f"stage2-{series}", args), args.root, args.test)
    if series == "md":
        for p, model, n, seed in main:
            inp, meta, h = md_run(args, p, model, n, seed, args.ns)
            camp.add(run_name(model, p, n, seed), inp, {**meta, "series": series}, h)
    elif series == "nvt":
        for p, model, n, seed in main:
            if seed > 2:
                continue
            inp, meta, h = md_run(args, p, model, n, seed, args.ns, ensemble="NVT")
            camp.add(run_name(model, p, n, seed), inp, {**meta, "series": series}, h)
    elif series == "dt":
        seen = set()
        for p, model, n, seed in main:
            if seed != 1 or (p["D"], p["B"]) in seen:
                continue
            seen.add((p["D"], p["B"]))
            for dt in args.dts:
                inp, meta, h = md_run(args, p, model, n, seed, 0.2, dt=dt, sampling=False, extra=f", dt {dt:g} fs")
                inp["Output"]["ProductionSamples"] = {"Frequency": max(1, round(10.0 / dt))}
                inp["Sampling"]["Averages"] = {"Frequency": max(1, round(10.0 / dt))}
                camp.add(run_name(model, p, n, seed, f"/dt{dt:g}"), inp, {**meta, "series": series}, h)
    elif series == "size":
        for p, model, n, seed in size:
            inp, meta, h = md_run(args, p, model, n, seed, args.size_ns)
            camp.add(run_name(model, p, n, seed), inp, {**meta, "series": series}, h)
    camp.write({"stage": 2, "series": series})


def main():
    ap = c.parser(__doc__, [])
    ap.add_argument("series", nargs="+", choices=["states", "md", "nvt", "dt", "size", "mclong", "starts", "relax"])
    ap.add_argument("--database", help=f"the stage 1 database (default {DATABASE})")
    ap.add_argument("--points", nargs="+", help="points by hand: D=4,B=5,rho=0.01[,T=1] ...")
    ap.add_argument("--barriers", type=float, nargs="+", default=[5.0, 7.0])
    ap.add_argument("--t-star", type=float, default=1.0)
    ap.add_argument("--n", type=int, default=256)
    ap.add_argument("--sizes", type=int, nargs="+", default=[256, 1024, 4096])
    ap.add_argument("--ns", type=float, default=50.0, help="NVE production per run, ns (default 50)")
    ap.add_argument("--size-ns", type=float, default=20.0, help="production of the size series, ns (default 20)")
    ap.add_argument("--dts", type=float, nargs="+", default=[0.25, 0.5, 0.85, 1.0],
                    help="time steps of the dt series, fs (default 0.25 0.5 0.85 1.0; 0.85 is task 7's)")
    ap.add_argument("--bond-energy-eps", type=float, default=rmd.BOND_ENERGY_EPS)
    ap.add_argument("--mc-long-cycles", type=int, default=400_000,
                    help="equilibration and production cycles of the mclong series (default 400000 each)")
    ap.add_argument("--mc-long-replicas", type=int, default=3)
    ap.add_argument("--relax-barriers", type=float, nargs="+",
                    help="the barriers of the points of the starts and relax series (default: every point)")
    ap.add_argument("--start-temperatures", type=float, nargs="+", default=[1.5],
                    help="T* of the Monte Carlo starts (default 1.5: few dimers)")
    ap.add_argument("--no-dimer-start", dest="dimer_start", action="store_false",
                    help="no relax run from the gas of dimers")
    ap.add_argument("--relax-replicas", type=int, default=2, help="replicas per start of the relax series")
    ap.add_argument("--relax-equil-ns", type=float, default=0.2, help="SVR equilibration of the relax series, ns")
    ap.add_argument("--relax-ns", type=float, default=100.0, help="NVT production of the relax series, ns")
    args = ap.parse_args()
    make = {"states": states, "mclong": mclong, "starts": starts, "relax": relax}
    for series in args.series:
        make[series](args) if series in make else md(args, series)


if __name__ == "__main__":
    main()
