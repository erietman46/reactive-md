#!/usr/bin/env python3
"""Stage 1 (phase III) for the PatchyLJ monomers: Monte Carlo phase and
equilibrium screening.

Cheap NVT Monte Carlo with AVBMC, before any MD: which state points are
one homogeneous fluid with a useful dimer fraction, and at which do the
barriers of one well depth D keep the same equilibrium composition?

Series (one campaign each, `stage1-<series>` under RUNS_ROOT/patchylj):

    grid       D = 4, 6 x B = 3, 4, 5, 6, 7, 10 x rho* = 0.005, 0.0075, 0.01,
               0.0125, 0.015, 0.02, 0.05 at T* = 1, N = 256, 2 replicas; the
               chemical bond criterion (BondCutoff R_c = r_top and
               BondEnergy)
    size       the same points at N = 1024 (--size-n), 1 replica: the
               larger-system check of homogeneity and composition
    distance   the same points with the distance-only criterion R < r_top,
               1 replica
    minimum    the lowest admissible barrier: B = 2 (--minimum-barriers; B = 1
               is left out of every campaign) at every D and density, 1 replica

Every run: 50 000 equilibration and 200 000 production cycles (a cycle is
N trial moves), translations, rotations, reorientations and AVBMC within
R < r_top; the averages (energy, pressure), the clusters (populations,
dimer fraction, bond lengths, the patch contacts by bond weight with the
bond-energy histograms) and 100 trajectory frames of the production,
from which collect.py computes g(R), the structure factor at the smallest
wavevectors, the cell-count statistics and their drift.

NOTE: the K of the PatchyLJ table (its KA_lnK column, the design target
of each depth D) is 1e6 ... 1e9 sigma^3 (D = 4: 1.7e7), so f_d is close
to 1 at every density of the grid (see README.md).

    python3 make_inputs.py --pilot                 # grid only, N = 128, a tenth of the cycles
    python3 make_inputs.py                         # grid
    python3 make_inputs.py --series size distance minimum
    python3 make_inputs.py --family 5 --barriers 1.5 3 5 7 10 --densities 0.1 0.2 0.4 0.6 --pilot \
        --root $RUNS_ROOT/patchylj-k5          # the constant-K family (runs/patchylj-k5)
    python3 make_inputs.py --family 5 --barriers 1.5 3 5 7 10 --densities 0.005 0.01 0.02 0.03 0.04 \
        --suffix dilute --eq-cycles 100000 --cycles 1000000 --root $RUNS_ROOT/patchylj-k5   # stage1-grid-dilute
    python3 collect.py $RUNS_ROOT/patchylj/stage1-grid [$RUNS_ROOT/patchylj/stage1-size ...] --update-results
"""

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "lib"))
sys.path.insert(0, str(HERE.parents[2] / "scripts"))
import common as c  # noqa: E402

SERIES = ("grid", "size", "distance", "minimum")
FAMILY = "patchylj"
#: The default chemical bond criterion: a pair within R_c is bonded when
#: its pair energy lies below this (epsilon). A PatchyLJ pair inside R_c = r_top without its patches facing feels the
#: repulsive core (U > 0); a bonded one lies near -eps_b (-24 ... -31).
BOND_ENERGY_EPS = -3.0


def screening_model(spec):
    model = c.load_model(spec)
    if not c.is_patchy(model):
        sys.exit(f"{spec}: not a PatchyLJ model (patchy:D=..,B=..)")
    return model


def run_input(model, n, rho, temperature, seed, args, chemical=True):
    cyc = c.shrink(args.cycles, args.test, 400, args.pilot)
    eq = c.shrink(args.eq_cycles, args.test, 200, args.pilot)
    every = 10 if not args.test else 5
    inp = c.mc_input(model, n, rho, cyc, eq, temperature=temperature, seed=1000 + seed, sample_every=every)
    cl = c.add_clusters(inp, model, every, contacts=True)
    cl["MaxClusterSize"] = 6
    if chemical:
        cl["BondEnergy"] = round(args.bond_energy_eps * c.EPSILON_K, 4)
    frames = max(2, min(args.frames, cyc // every))
    inp["Output"]["Trajectory"] = {"Frequency": max(1, cyc // frames), "File": "traject.xyz", "Unwrapped": False}
    crit = f"chemical (R < R_c, U < {args.bond_energy_eps:g} eps)" if chemical else "distance only (R < R_c)"
    inp["Description"] += f"; stage 1 screening, bond criterion {crit}, {frames} frames"
    hours = c.mc_hours(n, cyc + eq, rho)
    return inp, hours, {"cycles": cyc, "eq_cycles": eq, "frames": frames, "criterion": "chemical" if chemical
                        else "distance", "bond_energy_eps": args.bond_energy_eps if chemical else None}


def series_points(series, args):
    """(model, n, rho, T [K], seed, T*, D, B) of one series."""
    pilot = args.pilot
    n = c.pilot_n(args.n, pilot)
    reps = args.replicas or (1 if pilot or series != "grid" else 2)
    barriers = args.minimum_barriers if series == "minimum" else args.barriers
    out = []
    if args.family is not None:  # the members of a constant-K family: no depth label
        specs = [(None, b, f"patchy:K={args.family:g},B={b:g}") for b in barriers]
    else:
        specs = [(d, b, f"patchy:D={d:g},B={b:g}") for d in args.depths for b in barriers]
    for depth, barrier, spec in specs:
        model = screening_model(spec)
        for t_star in args.tfactors:
            size = c.pilot_n(args.size_n, pilot) if series == "size" else n
            kelvin = round(t_star * c.EPSILON_K, 4)
            for rho in args.densities:
                for s in range(1, reps + 1):
                    out.append((model, size, rho, kelvin, s, t_star, depth, barrier))
    return out


def make(series, args):
    name = f"stage1-{series}" + (f"-{args.suffix}" if args.suffix else "")
    camp = c.Campaign(c.campaign_name(name, args), args.root, args.test)
    for model, n, rho, kelvin, seed, t_star, depth, barrier in series_points(series, args):
        inp, hours, extra = run_input(model, n, rho, kelvin, seed, args, chemical=series != "distance")
        spec = model.get("spec") or (f"patchy:D={depth:g},B={barrier:g}" if depth is not None
                                     else f"patchy:K={model['K_target']:g},B={barrier:g}")
        meta = {**c.model_meta(model), "spec": spec, "family": model.get("family"), "series": series, "rho": rho, "n": n,
                "seed": seed, "method": "mc",
                "temperature_K": kelvin, "T_star": t_star, "D": depth, "B": barrier, **extra}
        camp.add(f"{model['name']}/rho{rho:g}/n{n}/T{t_star:g}/s{seed}", inp, meta, hours)
    camp.write({"stage": 1, "series": series})


def main():
    ap = c.parser(__doc__, [])
    ap.add_argument("--series", nargs="+", default=["grid"], choices=SERIES)
    ap.add_argument("--depths", type=float, nargs="+", default=[4.0, 6.0])
    ap.add_argument("--family", type=float, metavar="K",
                    help="the members of the constant-K family K (sigma^3) at --barriers instead of the toys of --depths")
    ap.add_argument("--barriers", type=float, nargs="+", default=[3.0, 4.0, 5.0, 6.0, 7.0, 10.0])
    ap.add_argument("--minimum-barriers", type=float, nargs="+", default=[2.0])
    ap.add_argument("--densities", type=float, nargs="+",
                    default=[0.005, 0.0075, 0.01, 0.0125, 0.015, 0.02, 0.05])
    ap.add_argument("--suffix", help="campaigns stage1-<series>-SUFFIX (the dilute screening: dilute), so that "
                                     "existing campaigns are never rewritten")
    ap.add_argument("--tfactors", type=float, nargs="+", default=[1.0], help="T / T* of the toys (default 1)")
    ap.add_argument("--n", type=int, default=256)
    ap.add_argument("--size-n", type=int, default=1024)
    ap.add_argument("--cycles", type=int, default=200_000, help="production cycles (default 200000)")
    ap.add_argument("--eq-cycles", type=int, default=50_000, help="equilibration cycles (default 50000)")
    ap.add_argument("--frames", type=int, default=100, help="trajectory frames of the production (default 100)")
    ap.add_argument("--bond-energy-eps", type=float, default=BOND_ENERGY_EPS,
                    help=f"the chemical bond criterion: pair energy below this, epsilon (default {BOND_ENERGY_EPS})")
    args = ap.parse_args()
    args.root = args.root or str(c.family_root(FAMILY))
    for series in args.series:
        make(series, args)


if __name__ == "__main__":
    main()
