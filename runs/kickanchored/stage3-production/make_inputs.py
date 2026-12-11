#!/usr/bin/env python3
"""Stage 3: the reactive transport production over the barrier B at fixed
well depth D, equilibrium constant K, density and temperature.

The models: toys D = 2, 4, 6 (--depths) x B = 3 ... 7 (--barriers; B = 1 is
excluded, B = 2 is for later); the density of each D is the recommended
one of the stage 1 database (runs/kickanchored/stage1-screening/screening_database.json,
or --densities D=rho ...). The time step 0.5 fs (--dt), the number of
molecules, the production length and the fit window come from stage 2
(runs/kickanchored/stage2-validation/validation.json, or --n, --ns); 5 replicas.

Series (campaigns under RUNS_ROOT; `states` first):

    states   NVT Monte Carlo with AVBMC (chemical bond criterion): the
             equilibrated start states of every run below
    md       SVR (NVT) 200 ps, then NVE: composition, the kinetics (k_a, k_d,
             tau_r, lifetimes), self-diffusion (MSD and VACF), the
             stable-state monomer and dimer diffusion, the mutual
             (Maxwell-Stefan) diffusion, viscosity and thermal conductivity
             with its reactive part (the dimer current), trajectory frames
             for g(R) and the homogeneity
    frozen   the frozen-reaction reference: the same D, density and K with
             the barrier B = 10 (--frozen-barrier), whose bonds neither
             form nor break during the run; the composition is the
             equilibrium one of its MC start state; lambda_frozen,
             D and eta without reactions
    size     every (D, B) again at N = 1024 (--size-n), 2 replicas
             (--size-replicas), --size-ns: the finite-size correction of
             D (Yeh-Hummer) and the Knudsen number of lambda

The higher-temperature fallback: --t-star 1.5 refits every toy to T* =
1.5 with K and B kept (scripts/pair_integrals.py rescale) and writes the
campaigns stage3-<series>-T1.5.

    python3 make_inputs.py states [--pilot]
    python3 make_inputs.py md frozen size [--pilot]
    python3 collect.py $RUNS_ROOT/stage3-md --frozen $RUNS_ROOT/stage3-frozen --size $RUNS_ROOT/stage3-size \\
        --update-results --plots
"""

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "lib"))
sys.path.insert(0, str(HERE.parents[2] / "scripts"))
import common as c  # noqa: E402
import reactive_md as rmd  # noqa: E402

DATABASE = HERE.parent / "stage1-screening" / "screening_database.json"
VALIDATION = HERE.parent / "stage2-validation" / "validation.json"
SERIES = ("states", "md", "frozen", "size")


def densities(args):
    """{D: rho*} from --densities or the stage 1 database."""
    if args.densities:
        out = {}
        for item in args.densities:
            d, rho = item.split("=")
            out[float(d)] = float(rho)
        missing = [d for d in args.depths if d not in out]
        if missing:
            sys.exit(f"--densities gives no density for D = {missing}")
        return out
    path = Path(args.database) if args.database else DATABASE
    if not path.exists():
        if args.test or args.pilot:
            print(f"{path} missing: the test/pilot density rho* = 0.01", file=sys.stderr)
            return {d: 0.01 for d in args.depths}
        sys.exit(f"{path} is missing: run and collect stage 1, or give --densities D=rho ...")
    db = json.loads(path.read_text())
    out = {}
    for s in db["selection"].values():
        if s["series"] == "grid" and abs(s["T_star"] - 1.0) < 1e-9 and s["recommended_density"] is not None:
            out.setdefault(float(s["D"]), s["recommended_density"])
    missing = [d for d in args.depths if d not in out]
    if missing:
        sys.exit(f"{path}: no suitable density for D = {missing}; give --densities D=rho ...")
    return out


def settings(args):
    """n, ns and the fit window: the command line, else validation.json,
    else the defaults (N = 256, 50 ns)."""
    path = Path(args.validation) if args.validation else VALIDATION
    rec = {}
    if path.exists():
        rec = json.loads(path.read_text()).get("recommended", {})
        if not args.test:
            print(f"{path}: {json.dumps(rec)}", file=sys.stderr)
            if rec.get("dt_fs") and abs(rec["dt_fs"] - args.dt) > 1e-12:
                print(f"note: stage 2 allows dt = {rec['dt_fs']} fs; the production uses --dt {args.dt} fs",
                      file=sys.stderr)
    elif not (args.test or args.pilot):
        print(f"{path} missing: N and the length are the defaults or the command line", file=sys.stderr)
    n = args.n or int(rec.get("n") or 256)
    ns = args.ns or float(rec.get("ns") or 50.0)
    return n, ns, rec.get("fit_ps")


def model_for(depth, barrier, args):
    base = c.load_model(f"toy:D={depth:g},B={barrier:g}")
    if abs(args.t_star - 1.0) < 1e-12:
        return {**base, "spec": f"toy:D={depth:g},B={barrier:g}"}
    folder = Path(args.root or c.runs_root()) / name("models", args)
    spec = rmd.refit(base, args.t_star, folder)
    return {**c.load_model(spec), "spec": spec}


def name(series, args):
    base = f"stage3-{series}" + ("" if abs(args.t_star - 1.0) < 1e-12 else f"-T{args.t_star:g}")
    return c.campaign_name(base, args)


def runs(args):
    """{series: [(point, model, n, seed)]} of md, frozen and size."""
    rho = densities(args)
    n, ns, _ = settings(args)
    n = c.pilot_n(n, args.pilot)
    reps = args.replicas or (1 if args.pilot else 5)
    out = {"md": [], "frozen": [], "size": []}
    for depth in args.depths:
        p = {"D": depth, "rho": rho[depth], "T_star": args.t_star}
        for barrier in args.barriers:
            model = model_for(depth, barrier, args)
            point = {**p, "B": barrier}
            out["md"] += [(point, model, n, s) for s in range(1, reps + 1)]
            size_n = c.pilot_n(args.size_n, args.pilot)
            if args.pilot and size_n == n:
                size_n = 4 * c.PILOT_N
            size_reps = 1 if args.pilot else args.size_replicas
            out["size"] += [(point, model, size_n, s) for s in range(1, size_reps + 1)]
        frozen = model_for(depth, args.frozen_barrier, args)
        out["frozen"] += [({**p, "B": args.frozen_barrier}, frozen, n, s) for s in range(1, reps + 1)]
    return out, ns


def start_file(args, model, p, n, seed):
    return Path(args.root or c.runs_root()) / name("states", args) / rmd.point_name(model, p, n, seed) / "output.h5"


def make(series, args):
    all_runs, ns = runs(args)
    camp = c.Campaign(name(series, args), args.root, args.test)
    total = 0.0
    if series == "states":
        unique = {}
        for p, model, n, seed in all_runs["md"] + all_runs["frozen"] + all_runs["size"]:
            unique[(model["name"], p["rho"], n, seed)] = (p, model, n, seed)
        for p, model, n, seed in unique.values():
            cyc = c.shrink(args.state_cycles, args.test, 200, args.pilot)
            inp, meta, h = rmd.state_input(model, p, n, seed, cyc, args.test, args.bond_energy_eps,
                                           "stage 3 start state")
            camp.add(rmd.point_name(model, p, n, seed), inp, {**meta, "spec": model["spec"]}, h)
            total += h
    else:
        length = args.size_ns if series == "size" else ns
        for p, model, n, seed in all_runs[series]:
            inp, meta, h = rmd.production_input(
                model, p, n, seed, length, args.dt, start_file(args, model, p, n, seed), args.test, args.pilot,
                bond_energy_eps=args.bond_energy_eps, label=f"stage 3 {series}")
            camp.add(rmd.point_name(model, p, n, seed), inp,
                     {**meta, "spec": model["spec"], "series": series, "frozen": series == "frozen"}, h)
            total += h
    camp.write({"stage": 3, "series": series})
    print(f"  about {total:.0f} core-hours in all")


def main():
    ap = c.parser(__doc__, [])
    ap.add_argument("series", nargs="+", choices=SERIES)
    ap.add_argument("--depths", type=float, nargs="+", default=[2.0, 4.0, 6.0])
    ap.add_argument("--barriers", type=float, nargs="+", default=[3.0, 4.0, 5.0, 6.0, 7.0])
    ap.add_argument("--frozen-barrier", type=float, default=10.0,
                    help="the barrier of the frozen-reaction reference (default 10)")
    ap.add_argument("--densities", nargs="+", help="D=rho* per depth, instead of the stage 1 database")
    ap.add_argument("--database", help=f"the stage 1 database (default {DATABASE})")
    ap.add_argument("--validation", help=f"the stage 2 validation.json (default {VALIDATION})")
    ap.add_argument("--t-star", type=float, default=1.0,
                    help="the temperature T*; other than 1 refits every toy (K and B kept): the fallback")
    ap.add_argument("--dt", type=float, default=0.5, help="time step, fs (default 0.5)")
    ap.add_argument("--n", type=int, help="molecules (default: stage 2, else 256)")
    ap.add_argument("--ns", type=float, help="NVE production per replica, ns (default: stage 2, else 50)")
    ap.add_argument("--size-n", type=int, default=1024)
    ap.add_argument("--size-replicas", type=int, default=2)
    ap.add_argument("--size-ns", type=float, default=20.0)
    ap.add_argument("--state-cycles", type=int, default=100_000,
                    help="MC equilibration and production cycles of the start states")
    ap.add_argument("--bond-energy-eps", type=float, default=rmd.BOND_ENERGY_EPS)
    args = ap.parse_args()
    if 1.0 in args.barriers:
        sys.exit("B = 1 is excluded: its shelf contacts are not chemical bonds (see README)")
    for series in args.series:
        make(series, args)


if __name__ == "__main__":
    main()
