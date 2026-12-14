#!/usr/bin/env python3
"""Stage 2 for the PatchyLJ monomers: reaction kinetics, MD equilibrium
validation and transport pilots, before any stage 3 production.

The points: the members of the constant-K family (--family 5: K = 5 sigma^3,
B = 1.5, 3, 5, 7, 10 kT) at the densities of the dilute stage 1 (primary
rho* = 0.01, reference 0.005), T* = 1, the production time step of
config.sh (0.428 fs for K5).

Series (campaigns `stage2-<series>[-SUFFIX]` under --root, by default
RUNS_ROOT/patchylj-k5; `states` first, the MD series restart from it):

    states   NVT Monte Carlo with the stage 1 protocol (AVBMC, chemical bond
             criterion R < r_top and U < -3 eps), one independent state per
             MD replica (seeds 2000 + s; stage 1 used 1000 + s): the MD
             start states and the MC composition the MD must reproduce
    md       the pilot: SVR (NVT, tau = 1 ps) 250 ps from a states run (the
             velocities and angular velocities drawn at T), then NVE with
             every sampler (reactive_md.production_input), N = 1024; replicas
             and length per barrier from DURATION (--ns and --replicas
             override): 5 ns (B = 1.5) to 25 ns (B >= 5) per replica, 8
             replicas for B >= 7 (the reactions, not the crossings, set the
             length: a stabilized dimer lives about 3 ns at B = 1.5 and much
             longer above; the high barriers give bounds and are extended)
    size     the md production at N = 256 and 4096 (--sizes) for the size
             points (--size-points; default B = 1.5 and 5 at rho* = 0.01, B = 5
             at 0.005): composition, kinetics and transport against N = 1024
    starts   Monte Carlo states (the states protocol) at T* = 0.9 and 1.15
             (--start-temperatures; f_d about 0.19 and 0.03 at rho* = 0.01,
             against 0.085 at T* = 1; both homogeneous gases): the two sides
             of the composition check
    relax    NVT MD at T* = 1 (SVR throughout, translation and rotation
             apart) from the starts states, at rho* = 0.01 and B = 1.5 and 3
             (--relax-barriers; B = 5 relaxes in about 50 ns, B >= 7 in
             hundreds to thousands): --relax-equil-ps of thermal
             equilibration (20 ps, far shorter than tau_chem, so the
             composition stays at the start), then --relax-prod estimated
             chemical relaxation times (TAU_R_NS) of production, whose f_d(t)
             from both sides must relax to the MC f_d at T* = 1 with one time
             tau_relax, the direct check of tau_chem from the events.
             (A start far from equilibrium, a gas of bound dimers or of
             unbound monomers, relaxes far slower than the linear regime: in
             the dilute gas, activation and stabilization need collisions.)

Every MD run checks itself: energy and temperatures every ps, 200
trajectory frames for the homogeneity. collect.py turns the campaigns into
the kinetics database, the MD-MC comparison, the transport pilots, the
durations each barrier needs and the stage 3 recommendation.

Adaptive extensions: `--suffix ext1 --seed-offset 100` adds new replicas
(new MC states first) where collect.py asks for them (`--only B=10,rho=0.01`).

    python3 make_inputs.py states starts               # first; then run them
    python3 make_inputs.py md size relax
    python3 make_inputs.py states md --only B=10,rho=0.01 --suffix ext1 --seed-offset 100
    python3 collect.py $RUNS_ROOT/patchylj-k5/stage2-{md,size,relax} --states $RUNS_ROOT/patchylj-k5/stage2-states \\
        --results-dir ../../patchylj-k5/stage2 --plots
"""

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "lib"))
sys.path.insert(0, str(HERE.parents[2] / "scripts"))
import common as c  # noqa: E402
import reactive_md as rmd  # noqa: E402

FAMILY = "patchylj-k5"
#: (replicas, ns per replica) of the md pilot per barrier at N = 1024. The TST
#: estimate of stage 1 (dissociations per ns at rho* = 0.01: B = 1.5 1.9e4, 3
#: 4e3, 5 515, 7 67, 10 3.2) is 15-25 times too high: the local test of
#: December 2026 (2 x 0.4 ns) measured k_d = kappa k_TST with kappa = 0.04-0.07
#: (B = 1.5: 395 dissociations per ns, B = 5: 15), the low-pressure regime of
#: a dilute gas, where activation and stabilization of a bond need collisions.
#: With kappa ~ 0.05: tau_r = 1 / (k_d + 4 k_a [M]) ~ 0.09 ns (B = 1.5), 0.5,
#: 2.3, ~25 and ~500 ns (B = 10). 40 ns per barrier for the transport pilots
#: (dilute-gas Green-Kubo, mean free time ~ 24 ps at rho* = 0.01) and 20 tau_r
#: per replica up to B = 5; B = 7 and 10 are slower than any affordable
#: replica, so many independent replicas, each started in equilibrium from its
#: own MC state (the replica mean needs no 20 tau_r), and their events give
#: bounds (B = 10: ~15 dissociations at rho* = 0.01) for the adaptive
#: extension that collect.py prices.
DURATION = {1.5: (4, 5.0), 3.0: (4, 10.0), 5.0: (4, 25.0), 7.0: (8, 25.0), 10.0: (8, 25.0)}
SIZE_POINTS = ["B=1.5,rho=0.01", "B=5,rho=0.01", "B=5,rho=0.005"]


def parse_kv(text):
    return {k: float(v) for k, v in (item.split("=") for item in text.split(","))}


def models(args):
    return [c.load_model(f"patchy:K={args.family:g},B={b:g}") for b in args.barriers]


def wanted(args, b, rho):
    """--only B=..,rho=..: restrict to those points."""
    if not args.only:
        return True
    for item in args.only:
        kv = parse_kv(item)
        if all(abs(v - {"B": b, "rho": rho}[k]) < 1e-9 for k, v in kv.items()):
            return True
    return False


def duration(args, b):
    reps, ns = DURATION.get(b, (4, 10.0))
    return args.replicas or reps, args.ns or ns


def size_points(args):
    return [parse_kv(p) for p in args.size_points]


def name(series, args):
    return f"stage2-{series}" + (f"-{args.suffix}" if args.suffix else "")


def seeds(args, count):
    return range(args.seed_offset + 1, args.seed_offset + count + 1)


def md_runs(args):
    """(series, model, rho, n, seed, ns) of the md and size series."""
    out = []
    for model in models(args):
        b = model["B"]
        for rho in args.densities:
            if not wanted(args, b, rho):
                continue
            reps, ns = duration(args, b)
            out += [("md", model, rho, args.n, s, ns) for s in seeds(args, reps)]
    for p in size_points(args):
        model = c.load_model(f"patchy:K={args.family:g},B={p['B']:g}")
        if not wanted(args, p["B"], p["rho"]):
            continue
        for n in args.sizes:
            reps = args.size_replicas.get(n, 2)
            out += [("size", model, p["rho"], n, s, args.size_ns) for s in seeds(args, reps)]
    return out


def states(args):
    camp = c.Campaign(name("states", args), args.root, args.test)
    done = set()
    for _, model, rho, n, seed, _ in md_runs(args):
        key = (model["name"], rho, n, seed)
        if key in done:
            continue
        done.add(key)
        inp, meta, h = rmd.state_input(model, rho, n, args.t_star, seed, args.state_eq_cycles, args.state_cycles,
                                       args.test, args.bond_energy_eps)
        camp.add(rmd.point_name(model, rho, n, args.t_star, seed), inp, {**meta, "series": "states"}, h)
    camp.write({"stage": 2, "series": "states"})


def start_of(args, model, rho, n, seed):
    states_dir = Path(args.root) / name("states", args)
    return states_dir / rmd.point_name(model, rho, n, args.t_star, seed) / "output.h5"


_CUT = {}


def cutoffs(model):
    if model["name"] not in _CUT:
        _CUT[model["name"]] = rmd.stable_cutoffs(model)
    return _CUT[model["name"]]


def md(args, series):
    camp = c.Campaign(name(series, args), args.root, args.test)
    for s_, model, rho, n, seed, ns in md_runs(args):
        if s_ != series:
            continue
        dc, mc_ = cutoffs(model)
        inp, meta, h = rmd.production_input(
            model, rho, n, args.t_star, seed, ns, c.production_dt(model), start_of(args, model, rho, n, seed),
            args.test, bond_energy_eps=args.bond_energy_eps, label=f"stage 2 {series}", equil_ps=args.equil_ps,
            dimer_cutoff=dc, monomer_cutoff=mc_, check_start=not args.dry_run)
        camp.add(rmd.point_name(model, rho, n, args.t_star, seed), inp, {**meta, "series": series}, h)
    camp.write({"stage": 2, "series": series})


#: The chemical relaxation times tau_chem (ns) at rho* = 0.01 (about twice
#: at 0.005, the low-pressure regime): B = 1.5 from the reactive events of
#: the local test (2 x 5 ns: 4.1 ns; every crossing counted gives 0.09 ns,
#: the transients); the others scaled by the low-pressure (Lindemann) rate
#: exp(-E_0/kT) (E_0/kT)^(s-1) over the dissociation barriers, s = 2 ... 3:
#: estimates for the sizes, which the pilot replaces.
TAU_R_NS = {1.5: 4.0, 3.0: 15.0, 5.0: 75.0, 7.0: 450.0, 10.0: 7500.0}


def start_points(args):
    """(model, rho, T*, seed) of the starts series."""
    out = []
    rho = args.relax_density
    for model in models(args):
        if model["B"] not in args.relax_barriers or not wanted(args, model["B"], rho):
            continue
        for t in args.start_temperatures:
            out += [(model, rho, t, s) for s in seeds(args, args.relax_replicas)]
    return out


def starts(args):
    camp = c.Campaign(name("starts", args), args.root, args.test)
    for model, rho, t, seed in start_points(args):
        inp, meta, h = rmd.state_input(model, rho, args.n, t, seed, args.state_eq_cycles, args.state_cycles,
                                       args.test, args.bond_energy_eps,
                                       what=f"stage 2 start at T* = {t:g} (the composition away from T* = {args.t_star:g})")
        camp.add(rmd.point_name(model, rho, args.n, t, seed), inp,
                 {**meta, "series": "starts", "target_T_star": args.t_star}, h)
    camp.write({"stage": 2, "series": "starts"})


def relax(args):
    camp = c.Campaign(name("relax", args), args.root, args.test)
    starts_dir = Path(args.root) / name("starts", args)
    for model, rho, t, seed in start_points(args):
        b = model["B"]
        tau = TAU_R_NS.get(b, 1.0)
        dc, mc_ = cutoffs(model)
        scale = 0.01 / rho     # the low-pressure regime: tau_chem ~ 1 / rho
        equil_ps = args.relax_equil_ps
        ns = min(max(args.relax_min_ns, args.relax_prod * tau * scale), args.relax_max_ns)
        start = starts_dir / rmd.point_name(model, rho, args.n, t, seed) / "output.h5"
        inp, meta, h = rmd.production_input(
            model, rho, args.n, args.t_star, 40 + seed, ns, c.production_dt(model), start, args.test, ensemble="NVT",
            bond_energy_eps=args.bond_energy_eps, equil_ps=equil_ps, dimer_cutoff=dc, monomer_cutoff=mc_,
            check_start=not args.dry_run, label=f"stage 2 relaxation from the T* = {t:g} composition")
        camp.add(rmd.point_name(model, rho, args.n, args.t_star, seed, f"/from-T{t:g}"), inp,
                 {**meta, "series": "relax", "side": f"T*={t:g}", "start_T_star": t, "replica": seed}, h)
    camp.write({"stage": 2, "series": "relax"})


def main():
    ap = c.parser(__doc__, [])
    ap.add_argument("series", nargs="+", choices=["states", "starts", "md", "size", "relax"])
    ap.add_argument("--family", type=float, default=5.0, metavar="K", help="the constant-K family (default 5)")
    ap.add_argument("--barriers", type=float, nargs="+", default=[1.5, 3.0, 5.0, 7.0, 10.0])
    ap.add_argument("--densities", type=float, nargs="+", default=[0.01, 0.005])
    ap.add_argument("--t-star", type=float, default=1.0)
    ap.add_argument("--n", type=int, default=1024)
    ap.add_argument("--ns", type=float, help="NVE production per md run, ns (default: DURATION per barrier)")
    ap.add_argument("--equil-ps", type=float, default=250.0, help="SVR before the production, ps (default 250)")
    ap.add_argument("--only", nargs="+", help="only these points: B=10,rho=0.01 ... (the adaptive extensions)")
    ap.add_argument("--suffix", help="campaigns stage2-<series>-SUFFIX (extensions; existing campaigns are kept)")
    ap.add_argument("--seed-offset", type=int, default=0,
                    help="the first replica is seed OFFSET + 1 (extensions: new, independent seeds)")
    ap.add_argument("--state-eq-cycles", type=int, default=100_000)
    ap.add_argument("--state-cycles", type=int, default=200_000)
    ap.add_argument("--sizes", type=int, nargs="+", default=[256, 4096])
    ap.add_argument("--size-points", nargs="+", default=SIZE_POINTS)
    ap.add_argument("--size-ns", type=float, default=10.0)
    ap.add_argument("--relax-density", type=float, default=0.01)
    ap.add_argument("--relax-barriers", type=float, nargs="+", default=[1.5, 3.0],
                    help="barriers of the relax series (default 1.5 3; B = 5 needs about 300 ns)")
    ap.add_argument("--start-temperatures", type=float, nargs="+", default=[0.9, 1.15],
                    help="T* of the Monte Carlo starts of the relax series (default 0.9 1.15)")
    ap.add_argument("--relax-replicas", type=int, default=2,
                    help="replicas per side (default 2: one replica's f_d wanders by 2 sqrt(N_D) / N over tau_chem)")
    ap.add_argument("--relax-equil-ps", type=float, default=20.0,
                    help="relax: the thermal equilibration before the trace, ps (default 20, << tau_chem)")
    ap.add_argument("--relax-prod", type=float, default=6.0, help="relax production in tau_chem (default 6)")
    ap.add_argument("--relax-min-ns", type=float, default=4.0, help="the shortest relax production, ns (4)")
    ap.add_argument("--relax-max-ns", type=float, default=80.0, help="the longest relax production, ns (80)")
    ap.add_argument("--bond-energy-eps", type=float, default=rmd.BOND_ENERGY_EPS)
    ap.add_argument("--dry-run", action="store_true",
                    help="write the MD inputs without the states (the cost estimate; not for running)")
    args = ap.parse_args()
    args.size_replicas = {256: 4, 4096: 2}
    args.root = args.root or str(c.family_root(FAMILY))
    if args.pilot:
        sys.exit("stage 2 has no --pilot: its md series is the pilot (use --test for a check of the inputs)")
    for series in args.series:
        {"states": states, "starts": starts, "relax": relax}.get(series, lambda a: md(a, series))(args)


if __name__ == "__main__":
    main()
