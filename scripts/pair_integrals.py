#!/usr/bin/env python3
"""Two-body integrals of the KickAnchored models, without a simulation:
the dilute association constant K, the second virial coefficient B2
and its bonded / nonbonded split, the association energy and the
dissociation enthalpy, and the temperature refit of a toy model.

    python3 pair_integrals.py show toy:D=4,B=3 [--T-star 1] [--tail shifted-force]
    python3 pair_integrals.py table --toys D=2 D=4 D=6 --T-star 1 [--csv out.csv]
    python3 pair_integrals.py check                 # all 190 toys against the generator's K_n
    python3 pair_integrals.py rescale toy:D=4,B=3 --T-star 1.5 --out D4B3_T1.5.csv [--match-K]

A model is a spec of scripts/kickanchored_model.py (no2, toy:D=4,B=3,
knots:FILE.csv[:d=..][:rc=..][:T=..]) or a PatchyLJ toy of
scripts/patchylj_model.py (patchy:D=4,B=3). Reduced units: sigma = epsilon =
k_B = 1; K and B2 in sigma^3, energies in epsilon and in k_B T.

The pair energy of two rods with centre distance R and anchor distance
s is U = u_LJ(R) + w(s), w(s) = U_axis(s + 2d) - u_LJ(s + 2d) for s <
s_c = 2^(1/6) - 2d, else 0; the tail treatment (`--tail`) acts on the
centre term u_LJ(R) only, as in the code. With the anchors a_i = c_i +
d u_i of independent, uniformly oriented rods, s = |R + d (u_j - u_i)|
and |u_j - u_i| = x has the density x/2 on [0, 2]: the orientation
average at fixed R is exactly the one-dimensional integral

    <f>_R = 1 / (4 R d) int_{R-2d}^{R+2d} s f(s) (2 - |s - R| / d) ds,

evaluated with Gauss-Legendre nodes (no sampling noise). Then

    K    = 2 pi int_0^{R_c} R^2 <exp(-U/T)>_R dR         ([D] / [M]^2, the K_n of the generator)
    B2   = -2 pi int_0^inf R^2 (<exp(-U/T)>_R - 1) dR
    B2_nb = B2 + K                                       (the nonbonded part: the physical-cluster split)
    dU_assoc = <U>_bond = T^2 d ln K / dT                 (exactly, classically)
    dH_diss  = -dU_assoc + T                              (per dimer, ideal gas: Butler-Brokaw's Delta H)

`rescale` makes the higher-temperature version of a toy: the axis
profile scaled by f = T_new / T* below R_c and blended back to plain
LJ by a C2 quintic step between R_c and 2^(1/6) (U_new = U_axis [1 + (f
- 1) g(r)]); the well and barrier keep their depth in k_B T while the
LJ attraction, and with it the condensation, weakens. --match-K tunes f
so that K(T_new) equals K(T*) of the original exactly; --match-B adds a
separate scale f_b of the barrier zone (0.65 sigma to R_c, joined to the
well zone below 0.5 sigma by a C2 step) tuned to keep the PMF barrier B
in k_B T. The output is a knots CSV for
`knots:FILE.csv:d=..:rc=..:T=<K>`.

PatchyLJ: the pair energy depends on R and the two patch cosines c_i,
c_j only (U = U0(R) + g(c_i) g(c_j) B(R) [Ub(R) - U0(R)]), and the
cosines of independent, uniformly oriented rods are independent and
uniform on [-1, 1]: <f>_R = 1/4 int int f dc_i dc_j, exactly, by
Gauss-Legendre over the switch of g (g = 0 and g = 1 outside it). The
tail acts on U0 alone, as in the code; `rescale` is for the KickAnchored
knots only.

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
import kickanchored_model as km  # noqa: E402
import patchylj_model as plm  # noqa: E402

TW = 2.0 ** (1.0 / 6.0)
R0, H, KNOTS = 0.15, 0.01, 97
CLOSING = (-1.0, 0.0, 72.0 * 2.0 ** (-1.0 / 3.0))
CUTOFF = 2.5
TAILS = ("none", "shifted", "shifted-force")


def u_lj(r):
    x = r ** -6.0
    return 4.0 * (x * x - x)


def du_lj(r):
    x = r ** -6.0
    return -24.0 * (2.0 * x * x - x) / r


def knots_of(spec):
    """The knots, anchor offset d, bond cut-off R_c (sigma) and design
    temperature (epsilon) of a model spec."""
    model = km.load(spec)
    if model["kind"] == "toy":
        knots = next(k for d, b, k in km.toy_rows() if d == model["D"] and b == model["B"])
    elif model["kind"] == "no2":
        knots = km.read_knot_csv(km.NO2_KNOTS)
    else:
        knots = [tuple(k) for k in model["knots"]]
    return model, np.array(knots, dtype=float)


class Axis:
    """U_axis(r) in reduced units, vectorized: the core below r = 0.15,
    the quintic Hermite spline through the knots, plain LJ from 2^(1/6)."""

    def __init__(self, knots):
        knots = np.asarray(knots, dtype=float)
        self.k = np.vstack([knots, CLOSING])
        self.r = np.append(R0 + H * np.arange(KNOTS), TW)
        u0, d0, c0 = knots[0]
        self.p = -R0 * c0 / d0 - 1.0
        self.a = -R0 * d0 / self.p
        self.e0 = u0

    def __call__(self, r):
        r = np.asarray(r, dtype=float)
        out = np.empty_like(r)
        lj = r >= TW
        out[lj] = u_lj(r[lj])
        core = r < R0
        out[core] = self.e0 + self.a * ((R0 / r[core]) ** self.p - 1.0)
        mid = ~(lj | core)
        rm = r[mid]
        i = np.minimum(((rm - R0) / H).astype(int), KNOTS - 1)
        lo, hi = self.r[i], self.r[i + 1]
        h = hi - lo
        (u0, d0, s0), (u1, d1, s1) = self.k[i].T, self.k[i + 1].T
        c = [u0, u0 + h * d0 / 5, u0 + 2 * h * d0 / 5 + h * h * s0 / 20,
             u1 - 2 * h * d1 / 5 + h * h * s1 / 20, u1 - h * d1 / 5, u1]
        t = (rm - lo) / h
        b = (1, 5, 10, 10, 5, 1)
        out[mid] = sum(b[j] * t ** j * (1 - t) ** (5 - j) * c[j] for j in range(6))
        return out


class Pair:
    """The pair energy U(R, s) of one model (reduced units)."""

    def __init__(self, knots, d, tail="shifted-force", cutoff=CUTOFF):
        if tail not in TAILS:
            raise SystemExit(f"--tail: one of {', '.join(TAILS)}")
        self.axis = Axis(knots)
        self.d = float(d)
        self.cutoff = cutoff
        self.shift = 0.0 if tail == "none" else u_lj(cutoff)
        self.slope = du_lj(cutoff) if tail == "shifted-force" else 0.0
        self.sc = TW - 2.0 * self.d

    def centre(self, r):
        """The centre term u_LJ(R) with the tail treatment, 0 beyond the cut-off."""
        u = u_lj(r) - self.shift - (r - self.cutoff) * self.slope
        return np.where(r < self.cutoff, u, 0.0)

    def w(self, s):
        x = np.minimum(s, self.sc) + 2.0 * self.d
        return np.where(s < self.sc, self.axis(x) - u_lj(x), 0.0)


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
        self.d = 0.0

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


def orientation_average(pair, R, T, panels=48, nodes=8):
    """<exp(-U/T)>_R and <U exp(-U/T)>_R over independent uniform
    orientations, for every R (the triangle-weight formula of the module).

    With delta = s - (R - 2d), the distance from the facing anchors, the
    weight is delta / d up to 2d and (4d - delta) / d beyond. The pair
    energy rises steeply from the facing geometry (by u_LJ'(R) per sigma:
    some 1e7 epsilon/sigma in the well of a toy, d = 1e-4), so the nodes
    are Gauss-Legendre panels in ln(delta), from 1e-13 (4d) to 4d: any
    steepness is resolved."""
    if isinstance(pair, PatchyPair):
        return pair.average(R, T)
    d = pair.d
    uc = pair.centre(R)
    if d <= 0:
        u = uc + pair.w(R)
        b = np.exp(-u / T)
        return b, u * b
    top = 4.0 * d
    edges = np.linspace(math.log(top * 1e-13), math.log(top), panels + 1)
    x, wq = np.polynomial.legendre.leggauss(nodes)
    lnd = np.concatenate([0.5 * (b - a) * x + 0.5 * (a + b) for a, b in zip(edges[:-1], edges[1:])])
    wl = np.concatenate([0.5 * (b - a) * wq for a, b in zip(edges[:-1], edges[1:])])
    delta = np.exp(lnd)
    weight = np.where(delta <= 2.0 * d, delta, top - delta) / d * delta * wl  # W(delta) d(delta)
    boltz = np.zeros_like(R)
    energy = np.zeros_like(R)
    for lo in range(0, len(R), 512):
        r = R[lo:lo + 512]
        s = r[:, None] - 2.0 * d + delta[None, :]
        u = uc[lo:lo + 512, None] + pair.w(s)
        e = np.exp(-u / T)
        f = s * weight[None, :] / (4.0 * r[:, None] * d)
        boltz[lo:lo + 512] = (f * e).sum(axis=1)
        energy[lo:lo + 512] = (f * u * e).sum(axis=1)
    return boltz, energy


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
    if plm.is_spec(spec):
        model = plm.load(spec)
        pair = PatchyPair(model, tail)
        rc = rc or model["bond_cutoff_sigma"]
        T = T_star if T_star is not None else model["T_star"]
        out = integrals(pair, T, rc)
        out.update(pmf(pair, T, rc))
        out.update({"model": model["name"], "T_star": T, "tail": tail, "R_c": rc, "d": 0.0, "D": model["D"],
                    "B": model["B"], "Kn_generator": model["observables"]["K"]})
        return out
    model, knots = knots_of(spec)
    pair = Pair(knots, model["d_sigma"], tail)
    rc = rc or model["bond_cutoff_sigma"]
    T = T_star if T_star is not None else model["T_star"]
    out = integrals(pair, T, rc)
    out.update(pmf(pair, T, rc))
    out.update({"model": model["name"], "T_star": T, "tail": tail, "R_c": rc, "d": model["d_sigma"]})
    if model.get("D") is not None:
        out.update({"D": model["D"], "B": model["B"], "Kn_generator": model.get("observables", {}).get("Kn")})
    return out


# --- the temperature refit ---


def smoothstep_down(r, a, b):
    """g = 1 below a, 0 above b, C2 (quintic) in between; g, g', g''."""
    x = np.clip((r - a) / (b - a), 0.0, 1.0)
    inside = (r > a) & (r < b)
    g = 1.0 - (10 * x ** 3 - 15 * x ** 4 + 6 * x ** 5)
    dg = np.where(inside, -(30 * x ** 2 - 60 * x ** 3 + 30 * x ** 4) / (b - a), 0.0)
    d2g = np.where(inside, -(60 * x - 180 * x ** 2 + 120 * x ** 3) / (b - a) ** 2, 0.0)
    return g, dg, d2g


#: The well zone of the refit ends here (sigma): the scale f acts below
#: WELL_END, the barrier scale f_b from BARRIER_START to R_c.
WELL_END, BARRIER_START = 0.50, 0.65


def rescaled_knots(knots, f, start, fb=None):
    """The knots of U_axis m(r): m = f below WELL_END (the well), f_b from
    BARRIER_START to `start` (the barrier; f_b = f unless given), and 1
    from 2^(1/6) on, joined by C2 quintic steps; the closing knot stays
    plain LJ."""
    fb = f if fb is None else fb
    r = R0 + H * np.arange(KNOTS)
    u, du, d2u = np.asarray(knots, dtype=float).T
    go, dgo, d2go = smoothstep_down(r, start, TW)
    gi, dgi, d2gi = smoothstep_down(r, WELL_END, BARRIER_START)
    m = 1.0 + (fb - 1.0) * go + (f - fb) * gi
    dm = (fb - 1.0) * dgo + (f - fb) * dgi
    d2m = (fb - 1.0) * d2go + (f - fb) * d2gi
    return np.column_stack([u * m, du * m + u * dm, d2u * m + 2 * du * dm + u * d2m])


def solve(fn, target, x0, tol=1e-9, steps=30):
    """x with fn(x) = target by the secant method from x0 and 1.05 x0
    (fn smooth and monotone near the root)."""
    x1, x2 = x0, 1.05 * x0
    y1, y2 = fn(x1) - target, fn(x2) - target
    for _ in range(steps):
        if abs(y2) < tol or y2 == y1:
            break
        x1, x2, y1 = x2, x2 - y2 * (x2 - x1) / (y2 - y1), y2
        x2 = max(x2, 0.05 * x0)
        y2 = fn(x2) - target
    if abs(y2) > 1e-6:
        raise SystemExit(f"the refit did not converge ({y2:.2e})")
    return x2


def rescale(spec, T_new, tail, match_k, start=None, match_b=False):
    model, knots = knots_of(spec)
    T0 = model["T_star"]
    rc = model["bond_cutoff_sigma"]
    start = start or rc
    d = model["d_sigma"]
    base = Pair(knots, d, tail)
    target = integrals(base, T0, rc)
    target.update(pmf(base, T0, rc))

    def pair(f, fb):
        return Pair(rescaled_knots(knots, f, start, fb), d, tail)

    f = fb = T_new / T0
    for _ in range(4 if match_b else 1):
        if match_k:
            f = solve(lambda x: integrals(pair(x, fb), T_new, rc)["lnK"], target["lnK"], f)
            fb = fb if match_b else f
        if match_b:
            fb = solve(lambda x: pmf(pair(f, x), T_new, rc)["B_pmf_kT"], target["B_pmf_kT"], fb, tol=1e-7)
    new = rescaled_knots(knots, f, start, fb)
    if not (new[0][1] < 0):
        raise SystemExit("the rescaled core has U'(0.15) >= 0")
    got = integrals(pair(f, fb), T_new, rc)
    got.update(pmf(pair(f, fb), T_new, rc))
    return model, new, (f, fb), target, got


def write_knots(path, knots):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["knot", "r", "U", "dU_dr", "d2U_dr2"])
        for k, (u, du, d2u) in enumerate(knots):
            w.writerow([k, f"{R0 + H * k:.2f}", repr(float(u)), repr(float(du)), repr(float(d2u))])


def toys(selection):
    out = []
    for item in selection:
        if plm.is_spec(item):
            body = item[len(plm.PREFIX):]
            if body == "all":
                out += [f"patchy:D={d:g},B={b:g}" for d in plm.TOY_DEPTHS for b in plm.TOY_BARRIERS]
            elif "," in body or body.startswith("patchy-D"):
                out.append(item)
            elif body.startswith("D="):
                out += [f"patchy:{body},B={b:g}" for b in plm.TOY_BARRIERS]
            elif body.startswith("B="):
                out += [f"patchy:D={d:g},{body}" for d in plm.TOY_DEPTHS]
            continue
        item = item[4:] if item.startswith("toy:") else item
        if item == "all":
            out += [f"toy:D={d:g},B={b:g}" for d in km.TOY_DEPTHS for b in km.TOY_BARRIERS]
        elif "," in item:
            out.append(f"toy:{item}")
        elif item.startswith("D="):
            out += [f"toy:{item},B={b:g}" for b in km.TOY_BARRIERS]
        elif item.startswith("B="):
            out += [f"toy:D={d:g},{item}" for d in km.TOY_DEPTHS]
        else:
            out.append(item)
    return list(dict.fromkeys(out))


COLUMNS = ["model", "D", "B", "T_star", "tail", "K", "Kn_generator", "D_pmf_kT", "B_pmf_kT", "B2", "B2_nb",
           "dU_assoc", "dH_diss_kT"]


def fmt(v):
    if isinstance(v, float):
        return f"{v:.6g}"
    return "" if v is None else str(v)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name in ("show", "table", "check", "rescale"):
        p = sub.add_parser(name)
        p.add_argument("--tail", default="shifted-force", choices=TAILS,
                       help="the tail treatment of the centre LJ (default shifted-force, as the runs)")
        p.add_argument("--T-star", type=float, help="temperature in epsilon (default the model's)")
        if name in ("show", "rescale"):
            p.add_argument("model")
        if name == "check":
            p.add_argument("--patchy", action="store_true", help="the 190 PatchyLJ toys against their table K")
        if name == "table":
            p.add_argument("--toys", nargs="+", default=["D=2", "D=4", "D=6"])
            p.add_argument("--models", nargs="+", default=[])
            p.add_argument("--csv")
            p.add_argument("--json")
        if name == "rescale":
            p.add_argument("--out", required=True, help="the knots CSV to write")
            p.add_argument("--match-K", action="store_true", help="tune the well scale so that K(T_new) = K(T*)")
            p.add_argument("--match-B", action="store_true",
                           help="also tune the barrier scale so that the PMF barrier B in k_B T is kept")
            p.add_argument("--start", type=float, help="where the blend to LJ starts (sigma; default R_c)")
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
    elif args.cmd == "check" and args.patchy:
        worst = 0.0
        for spec in toys(["patchy:all"]):
            r = describe(spec, 1.0, "none")
            err = abs(math.log(r["K"] / r["Kn_generator"]))
            worst = max(worst, err)
            if err > 1e-2:
                print(f"{r['model']}: K = {r['K']:.6g}, table K = {r['Kn_generator']:.6g} (ln ratio {err:.1e})")
        print(f"190 PatchyLJ toys, plain LJ: the largest |ln K - ln K_table| is {worst:.2e}")
        sf = describe("patchy:D=4,B=3", 1.0, "shifted-force")
        print(f"with the shifted-force tail of the runs, patchy D=4,B=3: K = {sf['K']:.5g} "
              f"(table {sf['Kn_generator']:.5g}, ratio {sf['K'] / sf['Kn_generator']:.4f})")
    elif args.cmd == "check":
        worst = 0.0
        for spec in toys(["all"]):
            r = describe(spec, 1.0, "none")
            err = abs(r["K"] / r["Kn_generator"] - 1.0)
            worst = max(worst, err)
            if err > 1e-3:
                print(f"{r['model']}: K = {r['K']:.6g}, generator K_n = {r['Kn_generator']:.6g} ({err:.1e})")
        print(f"190 toys, plain LJ: the largest relative difference from the generator's K_n is {worst:.2e}")
        sf = describe("toy:D=4,B=3", 1.0, "shifted-force")
        print(f"with the shifted-force tail of the runs, toy D=4,B=3: K = {sf['K']:.5g} "
              f"(generator {sf['Kn_generator']:.5g}, ratio {sf['K'] / sf['Kn_generator']:.4f})")
    elif args.cmd == "rescale":
        if plm.is_spec(args.model):
            raise SystemExit("rescale refits the KickAnchored axis knots: not available for PatchyLJ models")
        T_new = args.T_star
        if T_new is None:
            raise SystemExit("rescale needs --T-star (the new temperature in epsilon)")
        model, new, (f, fb), target, got = rescale(args.model, T_new, args.tail, args.match_K, args.start,
                                                   args.match_B)
        write_knots(args.out, new)
        kelvin = T_new * km.EPSILON_K
        print(f"{args.out}: {model['name']} at T* = {T_new:g} ({kelvin:.2f} K), well scale f = {f:.6f}, "
              f"barrier scale f_b = {fb:.6f}")
        print(f"  K   {target['K']:.6g} at T* = {model['T_star']:g}  ->  {got['K']:.6g}")
        print(f"  B2_nb {target['B2_nb']:.5g}  ->  {got['B2_nb']:.5g} (sigma^3; the nonbonded attraction weakens)")
        print(f"  dH_diss {target['dH_diss_kT']:.4g} kT  ->  {got['dH_diss_kT']:.4g} kT")
        print(f"  PMF depth D {target['D_pmf_kT']:.4g} kT -> {got['D_pmf_kT']:.4g} kT, "
              f"barrier B {target['B_pmf_kT']:.4g} kT -> {got['B_pmf_kT']:.4g} kT")
        print(f"  model: knots:{args.out}:d={model['d_sigma']:g}:rc={model['bond_cutoff_sigma']:g}:T={kelvin:.4f}")


if __name__ == "__main__":
    main()
