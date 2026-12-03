#!/usr/bin/env python3
"""Select matched-equilibrium toy families with different barriers (task 12.2).

    python3 select_families.py TOY_MODELS_TSV [OUT_DIR] [options]

TOY_MODELS_TSV is fits/quintic-fit/toy_models.tsv (branch fit7-optimization):
one toy model per row, reduced units (a = 0.2 sigma, T* = 1), columns

    switching D_target B_target k0 delta s_lo s_hi z_lo z_hi D B R_h K_n source

with D = -W(R_b) the PMF well depth, B = W(R_h) + 1 the PMF barrier from the
outer Lennard-Jones minimum (kT), R_h the barrier top and
K_n = 2 pi int_0^{R_h} R^2 g0 dR the dilute association constant (sigma^3).

A family is a set of models whose equilibrium matches and whose barrier does
not: within one D_target, the models with K_n within --k-tol (relative) and
D within --d-tol (epsilon) of a reference model, and with the facing-geometry
bond length R_min within --rb-tol (sigma). R_min is the minimum of U(R, s)
with the patches facing, s = |R - 2a|: the zero-temperature bond length, a
proxy for the PMF bond length R_b, which the table does not hold. Of each
such window the slowest model (highest B), the fastest (lowest B) and the
one closest to their mid barrier make the family; per D_target the window
with the widest barrier span is kept, among the models up to --max-barrier.

The barrier rules the rates only roughly (Arrhenius, exp(-B)): the family's
measured timescales come from the MD of task 12.1, and matching D and K_n
does not match the finite-density dimer fraction or the local structure,
which the runs check (roadmap 13.2).

Writes to OUT_DIR (default ./models):
  families.tsv                 one row per selected model
  <D>-<speed>.json             per model its parameters and engine input
                               (model.py), speed fast/intermediate/slow
and prints the families and how well each is matched.
"""

import argparse
import csv
import math
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True  # no __pycache__ in runs/
from model import write_model  # noqa: E402  (runs/task12-kinetics/model.py)

A = 0.2  # the anchor of every toy model, sigma
TEMPERATURE_K = 262.17  # T* = 1
NUMERIC = ["D_target", "B_target", "k0", "delta", "s_lo", "s_hi", "z_lo", "z_hi", "D", "B", "R_h", "K_n"]
SPEEDS = ["fast", "intermediate", "slow"]

# The stable-state window of the cluster sampler about the barrier top
# R_h: stable dimers below R_h - DIMER_MARGIN, stable monomers beyond
# R_h + MONOMER_MARGIN (sigma). Starting points: check them against the
# bond-length histogram of the runs, as for NO2 (docs/cluster-sampling.md).
DIMER_MARGIN = 0.15
MONOMER_MARGIN = 0.10


def smoothstep(y):
    """S(y) = 6y^5 - 15y^4 + 10y^3 on [0, 1], 0 below, 1 above (roadmap Eq. 3)."""
    y = np.clip(y, 0.0, 1.0)
    return y**3 * (10 + y * (-15 + 6 * y))


def facing_energy(m, r):
    """U(R, s) in epsilon with the patches facing (s = |R - 2a|), roadmap Eqs. (2)-(3)."""
    s = np.abs(r - 2 * A)
    k = m["k0"] + (1 - m["k0"]) * smoothstep((s - m["s_lo"]) / (m["s_hi"] - m["s_lo"]))
    eps = m["delta"] + (1 - m["delta"]) * smoothstep((s - m["z_lo"]) / (m["z_hi"] - m["z_lo"]))
    q6 = (k / r) ** 6
    return 4 * eps * q6 * (q6 - 1)


R_GRID = np.linspace(0.2, 0.8, 6001)  # 1e-4 sigma


def facing_minimum(m):
    """R_min: where the facing-geometry energy is lowest (sigma)."""
    return float(R_GRID[np.argmin(facing_energy(m, R_GRID))])


def read_models(path):
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    models = []
    for r in rows:
        m = {k: float(r[k]) for k in NUMERIC}
        m["switching"], m["source"] = r["switching"], r["source"]
        models.append(m)
    return models


def best_family(group, k_tol, d_tol, rb_tol):
    """The fast/intermediate/slow triple of the widest barrier span among
    the windows of `group` (one D_target), or None."""
    best = None
    log_k = np.log([m["K_n"] for m in group])
    depth = np.array([m["D"] for m in group])
    r_min = np.array([m["R_min"] for m in group])
    for i in range(len(group)):
        inside = (
            (np.abs(log_k - log_k[i]) <= math.log1p(k_tol))
            & (np.abs(depth - depth[i]) <= d_tol)
            & (np.abs(r_min - r_min[i]) <= rb_tol)
        )
        window = [group[j] for j in np.flatnonzero(inside)]
        if len(window) < 3:
            continue
        window.sort(key=lambda m: m["B"])
        fast, slow = window[0], window[-1]
        middle = 0.5 * (fast["B"] + slow["B"])
        intermediate = min(window[1:-1], key=lambda m: abs(m["B"] - middle))
        span = slow["B"] - fast["B"]
        if best is None or span > best[0]:
            best = (span, [fast, intermediate, slow])
    return best[1] if best else None


def spread(family, key):
    values = [m[key] for m in family]
    return max(values) - min(values)


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("tsv", type=Path)
    p.add_argument("out", type=Path, nargs="?", default=Path("models"))
    p.add_argument("--k-tol", type=float, default=0.05, help="relative K_n tolerance (default 0.05)")
    p.add_argument("--d-tol", type=float, default=0.05, help="D tolerance in epsilon (default 0.05)")
    p.add_argument("--rb-tol", type=float, default=0.005, help="R_min tolerance in sigma (default 0.005)")
    p.add_argument(
        "--max-barrier",
        type=float,
        default=12.0,
        help="leave out models with B above this (kT; default 12: each kT more costs a factor e in MD time; inf for all)",
    )
    p.add_argument("--min-span", type=float, default=1.0, help="the smallest barrier span of a family (kT, default 1)")
    args = p.parse_args()

    models = [m for m in read_models(args.tsv) if m["B"] <= args.max_barrier]
    for m in models:
        m["R_min"] = facing_minimum(m)
    args.out.mkdir(parents=True, exist_ok=True)

    columns = ["family", "speed", "name", *NUMERIC, "R_min", "switching", "source"]
    rows = []
    print(
        f"{len(models)} toy models up to B = {args.max_barrier} kT; tolerances: K_n {args.k_tol:.0%}, "
        f"D {args.d_tol} epsilon, R_min {args.rb_tol} sigma\n"
    )
    print("family  speed         B(kT)  D(eps)  K_n(sigma^3)  R_h(sigma)  R_min(sigma)  exp(B - B_fast)")
    for d in sorted({m["D_target"] for m in models}):
        group = [m for m in models if m["D_target"] == d]
        family = best_family(group, args.k_tol, args.d_tol, args.rb_tol)
        name = f"D{d:g}"
        if family is None or family[-1]["B"] - family[0]["B"] < args.min_span:
            print(f"{name:6}  none: no three models within the tolerances span {args.min_span} kT")
            continue
        for speed, m in zip(SPEEDS, family):
            m.update(
                name=f"toy-{name}-{speed}",
                family=name,
                speed=speed,
                a=A,
                temperature_K=TEMPERATURE_K,
                bond_cutoff=round(m["R_h"], 4),
                dimer_cutoff=round(m["R_h"] - DIMER_MARGIN, 4),
                monomer_cutoff=round(m["R_h"] + MONOMER_MARGIN, 4),
            )
            ratio = math.exp(m["B"] - family[0]["B"])
            print(
                f"{name:6}  {speed:12}  {m['B']:5.2f}  {m['D']:6.3f}  {m['K_n']:12.4g}  {m['R_h']:10.4f}  "
                f"{m['R_min']:12.4f}  {ratio:.3g}"
            )
            write_model(args.out / f"{m['name']}.json", {k: v for k, v in m.items() if k not in ("family", "speed")})
            rows.append(m)
        k = [m["K_n"] for m in family]
        print(
            f"{'':6}  matched: K_n spread {(max(k) - min(k)) / np.mean(k):.1%}, D spread {spread(family, 'D'):.3f} eps, "
            f"R_min spread {spread(family, 'R_min'):.4f} sigma, R_h spread {spread(family, 'R_h'):.3f} sigma; "
            f"barrier span {family[-1]['B'] - family[0]['B']:.2f} kT"
        )
    with open(args.out / "families.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=columns, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    print(f"\n{len(rows)} models in {args.out}/ (families.tsv and one <name>.json each)")


if __name__ == "__main__":
    main()
