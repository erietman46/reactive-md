#!/usr/bin/env python3
"""Two-body integrals of the PatchyLJ models, without a simulation: the
dilute association constant K, the second virial coefficient B2 and its
bonded / nonbonded split, the association energy and the dissociation
enthalpy, and the potential of mean force.

    python3 pair_integrals.py show patchy:D=4,B=3 [--T-star 1] [--tail shifted-force]
    python3 pair_integrals.py table --toys D=2 D=4 D=6 --T-star 1 [--csv out.csv]
    python3 pair_integrals.py check                 # all 190 toys against the table K

A model is a spec of scripts/patchylj_model.py (patchy:D=4,B=3,
patchy-D4-B3 or a model file); in `--toys`, D=4 (every B), B=3 (every
D), D=4,B=3 or all. Reduced units: sigma = epsilon = k_B = 1; K and B2
in sigma^3, energies in epsilon and in k_B T.

The pair energy depends on R and the two patch cosines c_i, c_j only (U
= U0(R) + g(c_i) g(c_j) B(R) [Ub(R) - U0(R)]), and the cosines of
independent, uniformly oriented monomers are independent and uniform on [-1,
1]: <f>_R = 1/4 int int f dc_i dc_j, exactly, by Gauss-Legendre over the
switch of g (g = 0 and g = 1 outside it). The tail treatment (`--tail`)
acts on the core U0 alone, as in the code. Then

    K    = 2 pi int_0^{R_c} R^2 <exp(-U/T)>_R dR         ([D] / [M]^2)
    B2   = -2 pi int_0^inf R^2 (<exp(-U/T)>_R - 1) dR
    B2_nb = B2 + K                                       (the nonbonded part: the physical-cluster split)
    dU_assoc = <U>_bond = T^2 d ln K / dT                 (exactly, classically)
    dH_diss  = -dU_assoc + T                              (per dimer, ideal gas: Butler-Brokaw's Delta H)

Needs numpy.
"""

import argparse
import csv
import json
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import patchylj_model as plm  # noqa: E402

TW = 2.0 ** (1.0 / 6.0)
CUTOFF = 2.5
TAILS = ("none", "shifted", "shifted-force")


def u_lj(r):
    x = r ** -6.0
    return 4.0 * (x * x - x)


def du_lj(r):
    x = r ** -6.0
    return -24.0 * (2.0 * x * x - x) / r


def smootherstep(x):
    x = np.clip(x, 0.0, 1.0)
    return x * x * x * (10.0 - 15.0 * x + 6.0 * x * x)


class PatchyPair:
    """The PatchyLJ pair energy of a model of scripts/patchylj_model.py
    (reduced units) and its orientation average."""

    def __init__(self, model, tail="shifted-force", cutoff=CUTOFF, nodes=32):
        if tail not in TAILS:
            raise SystemExit(f"--tail: one of {', '.join(TAILS)}")
        p = model["patch"]
        self.eps_b, self.r_b, self.w_b = p["eps_b"], p["r_b"], p["w_b"]
        self.sigma_b = p["r_b"] / TW
        self.cutoff = cutoff
        self.shift = 0.0 if tail == "none" else u_lj(cutoff)
        self.slope = du_lj(cutoff) if tail == "shifted-force" else 0.0
        theta, dtheta = math.radians(p["theta_max_deg"]), math.radians(p["dtheta_deg"])
        c_out, c_in = math.cos(theta + dtheta), math.cos(max(0.0, theta - dtheta))
        # The distribution of g(c) for c uniform on [-1, 1]: 0 below c_out,
        # 1 above c_in, the switch in between (Gauss-Legendre).
        x, w = np.polynomial.legendre.leggauss(nodes)
        c = c_out + (c_in - c_out) * (1.0 + x) / 2.0
        self.g = np.concatenate([[0.0, 1.0], smootherstep((c - c_out) / (c_in - c_out))])
        self.gw = np.concatenate([[(1.0 + c_out) / 2.0, (1.0 - c_in) / 2.0], (c_in - c_out) / 4.0 * w])

    def centre(self, r):
        """U0 with the tail treatment, 0 beyond the cut-off."""
        u = u_lj(r) - self.shift - (r - self.cutoff) * self.slope
        return np.where(r < self.cutoff, u, 0.0)

    def bond(self, r):
        """B(r) [Ub(r) - U0(r)] (both plain Lennard-Jones)."""
        b = 1.0 - smootherstep((r - self.r_b) / self.w_b)
        x = (self.sigma_b / r) ** 6
        return b * (4.0 * self.eps_b * (x * x - x) - u_lj(r))

    def average(self, R, T):
        """<exp(-U/T)>_R and <U exp(-U/T)>_R over the two cosines."""
        R = np.asarray(R, dtype=float)
        uc = self.centre(R)
        bond = self.bond(R)
        gg = np.outer(self.g, self.g).ravel()
        ww = np.outer(self.gw, self.gw).ravel()
        boltz = np.empty_like(R)
        energy = np.empty_like(R)
        for lo in range(0, len(R), 512):
            u = uc[lo:lo + 512, None] + gg[None, :] * bond[lo:lo + 512, None]
            with np.errstate(over="ignore"):
                e = np.exp(-u / T)
            boltz[lo:lo + 512] = e @ ww
            energy[lo:lo + 512] = np.nan_to_num(u * e) @ ww
        return boltz, energy


def gauss(lo, hi, n):
    x, w = np.polynomial.legendre.leggauss(n)
    return 0.5 * (hi - lo) * x + 0.5 * (hi + lo), 0.5 * (hi - lo) * w


def radial_grid(hi, fine_until=1.3):
    """Composite Gauss-Legendre nodes and weights on (0.1, hi): 0.0025 sigma
    panels through the core, the well and the barrier, 0.02 beyond."""
    edges = list(np.arange(0.10, min(fine_until, hi), 0.0025)) + list(np.arange(fine_until, hi, 0.02)) + [hi]
    edges = sorted(set(e for e in edges if e <= hi))
    xs, ws = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        if b > a:
            x, w = gauss(a, b, 8)
            xs.append(x)
            ws.append(w)
    return np.concatenate(xs), np.concatenate(ws)


def orientation_average(pair, R, T):
    """<exp(-U/T)>_R and <U exp(-U/T)>_R over independent uniform
    orientations, for every R."""
    return pair.average(R, T)


def integrals(pair, T, rc, upper=None):
    """K, B2, B2_nb, <U>_bond and dH_diss at temperature T (epsilon)."""
    upper = upper or (pair.cutoff if pair.shift or pair.slope else 6.0)
    R, w = radial_grid(upper)
    boltz, energy = orientation_average(pair, R, T)
    jac = 4.0 * math.pi * R * R * w
    bond = R < rc
    K = 0.5 * float(np.sum(jac[bond] * boltz[bond]))
    u_bond = float(np.sum(jac[bond] * energy[bond]) / np.sum(jac[bond] * boltz[bond])) if K > 0 else float("nan")
    b2 = -0.5 * float(np.sum(jac * (boltz - 1.0)))
    if pair.shift == 0.0 and pair.slope == 0.0:  # untruncated LJ: the analytic tail beyond `upper`
        b2 += 0.5 * 4.0 * math.pi * (4.0 / T) * (upper ** -3 / 3.0 - upper ** -9 / 9.0) * (-1.0)
    return {"K": K, "lnK": math.log(K) if K > 0 else float("nan"), "B2": b2, "B2_nb": b2 + K,
            "U_bond": u_bond, "dU_assoc": u_bond, "dH_diss": -u_bond + T, "dH_diss_kT": (-u_bond + T) / T}


def pmf(pair, T, rc):
    """The potential of mean force W(R) = -T ln <exp(-U/T)>_R and the
    generator's D and B in k_B T: D = -W at the well minimum (W = 0 apart),
    B = W at the barrier top R_h less W at the outer contact minimum R_o."""
    R = np.linspace(0.2, 1.6, 2801)
    g, _ = orientation_average(pair, R, T)
    with np.errstate(divide="ignore"):
        W = -T * np.log(g)
    inner = R < rc
    i = int(np.argmin(np.where(inner, W, np.inf)))
    outer = (R >= rc) & (R <= 1.6)
    o = int(np.argmin(np.where(outer, W, np.inf)))
    h = i + int(np.argmax(W[i:o + 1]))
    return {"D_pmf_kT": -W[i] / T, "B_pmf_kT": (W[h] - W[o]) / T, "R_b": float(R[i]), "R_h": float(R[h]),
            "R_o": float(R[o])}


def describe(spec, T_star, tail, rc=None):
    model = plm.load(spec)
    pair = PatchyPair(model, tail)
    rc = rc or model["bond_cutoff_sigma"]
    T = T_star if T_star is not None else model["T_star"]
    out = integrals(pair, T, rc)
    out.update(pmf(pair, T, rc))
    out.update({"model": model["name"], "T_star": T, "tail": tail, "R_c": rc, "D": model["D"],
                "B": model["B"], "K_table": model["observables"]["K"]})
    return out


def toys(selection):
    out = []
    for item in selection:
        body = item[len(plm.PREFIX):] if item.startswith(plm.PREFIX) else item
        if body == "all":
            out += [f"patchy:D={d:g},B={b:g}" for d in plm.TOY_DEPTHS for b in plm.TOY_BARRIERS]
        elif "," in body and body.startswith("D="):
            out.append(f"patchy:{body}")
        elif body.startswith("D="):
            out += [f"patchy:{body},B={b:g}" for b in plm.TOY_BARRIERS]
        elif body.startswith("B="):
            out += [f"patchy:D={d:g},{body}" for d in plm.TOY_DEPTHS]
        else:
            out.append(item)
    return list(dict.fromkeys(out))


COLUMNS = ["model", "D", "B", "T_star", "tail", "K", "K_table", "D_pmf_kT", "B_pmf_kT", "B2", "B2_nb",
           "dU_assoc", "dH_diss_kT"]


def fmt(v):
    if isinstance(v, float):
        return f"{v:.6g}"
    return "" if v is None else str(v)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name in ("show", "table", "check"):
        p = sub.add_parser(name)
        p.add_argument("--tail", default="shifted-force", choices=TAILS,
                       help="the tail treatment of the core LJ (default shifted-force, as the runs)")
        p.add_argument("--T-star", type=float, help="temperature in epsilon (default the model's)")
        if name == "show":
            p.add_argument("model")
        if name == "check":
            p.add_argument("--patchy", action="store_true", help="(the default; kept for old scripts)")
        if name == "table":
            p.add_argument("--toys", nargs="+", default=["D=2", "D=4", "D=6"])
            p.add_argument("--models", nargs="+", default=[])
            p.add_argument("--csv")
            p.add_argument("--json")
    args = ap.parse_args(argv)
    if args.cmd == "show":
        print(json.dumps(describe(args.model, args.T_star, args.tail), indent=1))
    elif args.cmd == "table":
        rows = [describe(m, args.T_star, args.tail) for m in toys(args.toys) + args.models]
        print(" ".join(f"{c:>12}" for c in COLUMNS))
        for r in rows:
            print(" ".join(f"{fmt(r.get(c)):>12}" for c in COLUMNS))
        if args.csv:
            with open(args.csv, "w", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=COLUMNS, extrasaction="ignore")
                w.writeheader()
                w.writerows(rows)
        if args.json:
            Path(args.json).write_text(json.dumps(rows, indent=1) + "\n")
    elif args.cmd == "check":
        worst = 0.0
        for spec in toys(["patchy:all"]):
            r = describe(spec, 1.0, "none")
            err = abs(math.log(r["K"] / r["K_table"]))
            worst = max(worst, err)
            if err > 1e-2:
                print(f"{r['model']}: K = {r['K']:.6g}, table K = {r['K_table']:.6g} (ln ratio {err:.1e})")
        print(f"190 PatchyLJ toys, plain LJ: the largest |ln K - ln K_table| is {worst:.2e}")
        sf = describe("patchy:D=4,B=3", 1.0, "shifted-force")
        print(f"with the shifted-force tail of the runs, patchy D=4,B=3: K = {sf['K']:.5g} "
              f"(table {sf['K_table']:.5g}, ratio {sf['K'] / sf['K_table']:.4f})")


if __name__ == "__main__":
    main()
