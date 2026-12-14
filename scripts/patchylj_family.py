#!/usr/bin/env python3
"""PatchyLJ families of constant association constant: a target K, a
set of PMF barriers, and the diagnostics of every member.

    python3 patchylj_family.py verify                      # the K of the old table, checked from scratch
    python3 patchylj_family.py solve [--K 5] [--barriers 1.5 3 5 7 10] [--out models/patchy_lj/K5]
    python3 patchylj_family.py depths [--K 5] [--barrier 5]  # eps_b against the patch angle at fixed K
    python3 patchylj_family.py temperature [--K 5] [--temps 0.95 0.975 1 1.025 1.05]  # K(T), no refit

The pair energy is that of scripts/patchylj_model.py (one Lennard-Jones
sphere with one angular patch per monomer):

    U = U0(r) + g(c_i) g(c_j) B(r) [Ub(r) - U0(r)]

with the core U0 (sigma = epsilon = 1, the tail of the runs on U0 alone:
shifted force at 2.5 sigma), the bond Lennard-Jones Ub (eps_b, minimum at
r_b), the radial switch B (1 at r_b, 0 at r_b + w_b) and the patch switch
g (1 within theta_max - dtheta, 0 beyond theta_max + dtheta). The potential
of mean force of two monomers averages over both patch directions,

    exp(-W(r)/kT) = <exp(-U/kT)>_{c_i, c_j}        (c_i, c_j uniform on [-1, 1]),

and with the bond criterion r < r_top (the barrier top of W)

    K  = rho_D / rho_M^2 = 2 pi int_0^r_top r^2 exp(-W/kT) dr     (sigma^3)
    dW = W(r_top) - W(r_out)                                         (r_out: the outer LJ contact minimum)

`solve` keeps the dimer geometry of the old toys (r_b = 0.85 sigma,
theta_max = 25 deg, dtheta = 8 deg) and the core, and solves eps_b and w_b
of every barrier for the target K: eps_b fixes the depth of the bonded
well, w_b how fast the bond switches off and so the barrier. Everything
is computed with the potential as the runs simulate it (shifted-force
core at 2.5 sigma); the plain-LJ values are reported next to it.

Diagnostics per member: the PMF (well, barrier top, outer minimum), K
with the chemical criterion of the runs (pair energy below -3 eps as
well), the bonded volume K exp(W_1/kT) and the well widths, the facing
(on-axis) energy, force and stiffness, the bond vibration period, the
largest radial force and torque, the thermal crossing times of the
switches, the steric one-bond-per-patch criterion and a Monte Carlo
estimate of the trimer suppression: of the bonding volume of a patch,
the fraction left once it holds a partner.

`temperature` evaluates the members of an existing family table, as they
are (no refit), at other temperatures by the same pair quadrature: K(T)
with the bond criterion of the runs held fixed (R < R_c = r_top(T* = 1)
and, for K_chem, U < -3 eps), the PMF barrier dW(T) and the reaction
thermodynamics of association M + M -> D in the standard state
c = 1 sigma^-3: dA = -kT ln K, dU = -d ln K / d(1/kT) (van 't Hoff of
the concentration K, checked against the Boltzmann-weighted bond
energy), dS = (dU - dA)/T, dH = dU - kT and dCv = d dU/dT; and the
split of the barrier free energy into its energy and entropy parts. It
writes into <family>/temperature/ (refuses to overwrite without --force).

`solve` writes, into --out (it refuses to overwrite an existing table
unless --force): the table (patchyLJ_K<K>_family.csv), the diagnostics
(diagnostics.json), the plots (plots/) and REPORT.md. The table is what
scripts/patchylj_model.py reads for the specs patchy:K=5,B=3.

Needs numpy (and matplotlib for the plots).
"""

import argparse
import csv
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import pair_integrals as pi  # noqa: E402
import patchylj_model as plm  # noqa: E402

GEOMETRY = {"r_b": 0.85, "theta_max_deg": 25.0, "dtheta_deg": 8.0}
TAIL = "shifted-force"
#: The chemical bond criterion of the runs: a pair within r_top is bonded
#: when its energy lies below this (epsilon; runs/patchylj/stage1-screening).
BOND_ENERGY = -3.0
#: The monomer mass and moment of inertia in reduced units (m = 1,
#: I = 0.1 m sigma^2), and the time unit tau in fs.
MASS, INERTIA = 1.0, 0.1
TAU_FS = plm.tau_fs()
GRID = np.arange(0.62, 1.70, 0.0005)


# --- the pair ---


class Pair(pi.PatchyPair):
    """The PatchyLJ pair of `patch` (reduced units) with the switches and
    the full three-dimensional energy."""

    def __init__(self, patch, tail=TAIL, nodes=32):
        super().__init__({"patch": patch}, tail, nodes=nodes)
        self.patch = dict(patch)
        th, dth = math.radians(patch["theta_max_deg"]), math.radians(patch["dtheta_deg"])
        self.theta_out = th + dth
        self.theta_in = max(0.0, th - dth)
        self.c_out, self.c_in = math.cos(self.theta_out), math.cos(self.theta_in)

    def gsw(self, c):
        return pi.smootherstep((np.asarray(c) - self.c_out) / (self.c_in - self.c_out))

    def dgsw(self, c):
        x = np.clip((np.asarray(c) - self.c_out) / (self.c_in - self.c_out), 0.0, 1.0)
        return 30.0 * x * x * (1.0 - x) ** 2 / (self.c_in - self.c_out)

    def facing(self, r):
        """The pair energy of facing patches (g_i = g_j = 1)."""
        r = np.asarray(r, dtype=float)
        return self.centre(r) + self.bond(r)

    def energy(self, rij, ni, nj):
        """U of pairs: rij = c_j - c_i (n, 3), unit orientations ni, nj."""
        r = np.sqrt(np.sum(rij * rij, axis=1))
        u = rij / r[:, None]
        ci = np.sum(ni * u, axis=1)
        cj = -np.sum(nj * u, axis=1)
        return self.centre(r) + self.gsw(ci) * self.gsw(cj) * self.bond(r)

    def parts(self, R, T=1.0, threshold=BOND_ENERGY):
        """<exp(-U/T)>_R and <exp(-U/T) [U < threshold]>_R over the cosines."""
        R = np.asarray(R, dtype=float)
        uc, bond = self.centre(R), self.bond(R)
        gg = np.outer(self.g, self.g).ravel()
        ww = np.outer(self.gw, self.gw).ravel()
        total, low = np.empty_like(R), np.empty_like(R)
        for lo in range(0, len(R), 512):
            u = uc[lo:lo + 512, None] + gg[None, :] * bond[lo:lo + 512, None]
            with np.errstate(over="ignore"):
                e = np.exp(-u / T)
            total[lo:lo + 512] = e @ ww
            low[lo:lo + 512] = np.where(u < threshold, e, 0.0) @ ww
        return total, low


def patch_of(eps_b, w_b, geometry=None):
    g = dict(GEOMETRY if geometry is None else geometry)
    return {"eps_b": float(eps_b), "w_b": float(w_b), "r_b": g["r_b"], "theta_max_deg": g["theta_max_deg"],
            "dtheta_deg": g["dtheta_deg"]}


def vertex(R, W, i):
    """The extremum of the parabola through grid points i - 1, i, i + 1."""
    a, b, c = W[i - 1], W[i], W[i + 1]
    d = a - 2.0 * b + c
    t = (a - c) / (2.0 * d) if d else 0.0
    return float(R[i] + t * (R[1] - R[0])), float(b - (a - c) * t / 4.0)


def bonded_integral(pair, hi, T=1.0, lo=0.62):
    """2 pi int_lo^hi r^2 <exp(-U/T)> dr, total and below the chemical
    threshold (Gauss-Legendre panels of 0.0025 sigma)."""
    edges = np.append(np.arange(lo, hi, 0.0025), hi)
    xs, ws = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        if b > a:
            x, w = pi.gauss(a, b, 8)
            xs.append(x)
            ws.append(w)
    r, w = np.concatenate(xs), np.concatenate(ws)
    total, low = pair.parts(r, T)
    jac = 2.0 * math.pi * r * r * w
    return float(np.sum(jac * total)), float(np.sum(jac * low))


def analyse(patch, T=1.0, tail=TAIL, full=False):
    """The PMF extrema, K and dW of `patch`; None when W has no bonded
    well with a barrier before the outer contact minimum."""
    pair = Pair(patch, tail)
    total, _ = pair.parts(GRID, T)
    with np.errstate(divide="ignore"):
        W = -np.log(total)
    mins = [i for i in range(1, len(GRID) - 1) if W[i] < W[i - 1] and W[i] <= W[i + 1]]
    if len(mins) < 2:
        return None
    i1 = mins[0]
    io = min(mins[1:], key=lambda i: W[i])
    it = i1 + int(np.argmax(W[i1:io + 1]))
    if it in (i1, io):
        return None
    r1, w1 = vertex(GRID, W, i1)
    rt, wt = vertex(GRID, W, it)
    ro, wo = vertex(GRID, W, io)
    K, K_chem = bonded_integral(pair, rt, T)
    out = {"K": K, "lnK": math.log(K), "K_chem": K_chem, "r1": r1, "w1": w1 / T, "r_top": rt, "w_top": wt / T,
           "r_out": ro, "w_out": wo / T, "dW": (wt - wo) / T, "break_barrier": (wt - w1) / T}
    if full:
        out["_R"], out["_W"] = GRID, W / T
    return out


# --- the solver ---


def solve_eps(lnK, w_b, geometry=None, T=1.0, guess=10.0, tol=1e-7):
    """eps_b with ln K = lnK at fixed w_b (ln K rises with eps_b, slope ~ 1/T)."""
    def f(eb):
        a = analyse(patch_of(eb, w_b, geometry), T)
        return None if a is None else a["lnK"] - lnK

    lo, flo = guess, f(guess)
    step = 1.0
    while flo is None:  # no barrier: deepen the bond
        lo += step
        flo = f(lo)
        if lo > guess + 40:
            return None
    hi, fhi = lo, flo
    while flo > 0:
        hi, fhi = lo, flo
        lo -= step
        flo = f(lo)
        if flo is None or lo < 0:
            return None
    while fhi <= 0:
        lo, flo = hi, fhi
        hi += step
        fhi = f(hi)
        if fhi is None or hi > guess + 60:
            return None
    for _ in range(60):  # Illinois
        m = (lo * fhi - hi * flo) / (fhi - flo)
        fm = f(m)
        if fm is None:
            return None
        if abs(fm) < tol:
            return m
        if (fm < 0) == (flo < 0):
            lo, flo = m, fm
            fhi /= 2
        else:
            hi, fhi = m, fm
            flo /= 2
    return m


def solve(K, dW, geometry=None, T=1.0, wb_range=(0.01, 1.0)):
    """eps_b and w_b of the member with association constant K (sigma^3)
    and barrier dW (kT); {'feasible': False, 'reason': ...} when there is
    none."""
    lnK = math.log(K)
    memo = {}

    def at(u):
        if u not in memo:
            wb = math.exp(u)
            guess = next(iter(memo.values()))["eps_b"] if memo and next(iter(memo.values())) else 10.0
            eb = solve_eps(lnK, wb, geometry, T, guess)
            if eb is None:
                memo[u] = None
            else:
                a = analyse(patch_of(eb, wb, geometry), T)
                memo[u] = None if a is None else {"eps_b": eb, "w_b": wb, **a}
        return memo[u]

    u0, u1 = math.log(wb_range[0]), math.log(wb_range[1])
    narrow, wide = at(u0), at(u1)
    while wide is None and u1 > u0 + 0.1:  # the widest switch with a barrier
        u1 -= 0.1
        wide = at(u1)
    if narrow is None or wide is None:
        return {"feasible": False, "reason": f"K = {K} has no bonded well with a barrier in w_b = {wb_range}"}
    if dW > narrow["dW"]:
        return {"feasible": False, "reason": f"dW = {dW} kT above the largest reachable {narrow['dW']:.2f} kT "
                                             f"(w_b = {wb_range[0]} sigma)"}
    if dW < wide["dW"]:
        return {"feasible": False, "reason": f"dW = {dW} kT below the smallest reachable {wide['dW']:.2f} kT "
                                             f"(w_b = {math.exp(u1):.3f} sigma: a wider switch merges the bonded well "
                                             "into the outer contact)"}
    lo, flo, hi, fhi = u0, narrow["dW"] - dW, u1, wide["dW"] - dW
    best = None
    for _ in range(60):
        m = (lo * fhi - hi * flo) / (fhi - flo) if fhi != flo else 0.5 * (lo + hi)
        s = at(m)
        if s is None:
            m = 0.5 * (lo + hi)
            s = at(m)
            if s is None:
                break
        fm = s["dW"] - dW
        best = s
        if abs(fm) < 1e-5:
            break
        if (fm > 0) == (flo > 0):
            lo, flo = m, fm
            fhi /= 2
        else:
            hi, fhi = m, fm
            flo /= 2
    if best is None:
        return {"feasible": False, "reason": "no solution found"}
    return {"feasible": True, **best}


# --- the diagnostics ---


def well_widths(R, W, r1, w1, r_top, delta=1.0):
    """The inner and outer r where W = w1 + delta within the bonded well."""
    target = w1 + delta
    inside = (R <= r_top)
    idx = np.where(inside)[0]
    i1 = idx[np.argmin(W[idx])]
    left = None
    for i in range(i1, 0, -1):
        if W[i - 1] >= target > W[i] or W[i - 1] >= target >= W[i]:
            left = R[i - 1] + (target - W[i - 1]) * (R[i] - R[i - 1]) / (W[i] - W[i - 1])
            break
    right = None
    for i in range(i1, len(R) - 1):
        if R[i + 1] > r_top:
            break
        if W[i + 1] >= target > W[i]:
            right = R[i] + (target - W[i]) * (R[i + 1] - R[i]) / (W[i + 1] - W[i])
            break
    return left, right


def mechanics(patch, res, T=1.0):
    """Facing energy, forces, stiffness, torques and switch crossing times."""
    pair = Pair(patch)
    r = np.arange(0.70, 1.40, 0.0001)
    uf = pair.facing(r)
    fr = -np.gradient(uf, r)
    imin = int(np.argmin(uf))
    k = float(np.gradient(np.gradient(uf, r), r)[imin])
    mu = MASS / 2.0
    period = 2.0 * math.pi * math.sqrt(mu / k)
    region = (r >= r[imin]) & (r <= res["r_top"] + 0.05)
    f_out = float(np.max(np.abs(fr[region])))
    inner = (r >= 0.78) & (r <= r[imin])
    f_in = float(np.max(np.abs(fr[inner])))
    # The PMF mean force between the well and the outer contact.
    R, W = res["_R"], res["_W"]
    sel = (R >= res["r1"]) & (R <= res["r_out"])
    f_pmf = float(np.max(np.abs(np.gradient(W, R)[sel])))
    # The torque on i with j facing: |dU/dtheta_i| = g'(c) sin(theta) g_j B |Ub - U0|.
    th = np.radians(np.linspace(pair.theta_in * 180 / math.pi, pair.theta_out * 180 / math.pi, 400))
    rr = np.arange(0.80, res["r_top"] + 0.02, 0.0005)
    drive = np.abs(pair.bond(rr))  # B (Ub - U0), plain LJ both
    tq = pair.dgsw(np.cos(th))[None, :] * np.sin(th)[None, :] * drive[:, None]
    tq_r1 = pair.dgsw(np.cos(th)) * np.sin(th) * abs(float(pair.bond(np.array([res["r1"]]))[0]))
    v_th = math.sqrt(T / mu)
    w_th = math.sqrt(T / INERTIA)
    return {
        "facing_min_r": float(r[imin]), "facing_min_u": float(uf[imin]),
        "bond_stiffness": k, "vibration_period_tau": period, "vibration_period_fs": period * TAU_FS,
        "thermal_amplitude": math.sqrt(T / k),
        "max_force_inner": f_in, "max_force_outward": f_out, "max_pmf_force_kT": f_pmf,
        "max_torque": float(np.max(tq)), "max_torque_at_r1": float(np.max(tq_r1)),
        "radial_switch_crossing_fs": patch["w_b"] / v_th * TAU_FS,
        "patch_switch_crossing_fs": 2.0 * math.radians(patch["dtheta_deg"]) / w_th * TAU_FS,
        "_r": r, "_uf": uf, "_fr": fr, "_th": th, "_tq_r1": tq_r1,
    }


def cone(rng, axis, theta_max, n):
    """n unit vectors uniform on the cap of half-angle theta_max about
    the unit vectors `axis` (n, 3)."""
    cmin = math.cos(theta_max)
    c = rng.uniform(cmin, 1.0, n)
    s = np.sqrt(1.0 - c * c)
    phi = rng.uniform(0.0, 2.0 * math.pi, n)
    a = np.asarray(axis)
    # An orthonormal frame about each axis.
    t = np.where(np.abs(a[:, :1]) < 0.9, np.array([[1.0, 0.0, 0.0]]), np.array([[0.0, 1.0, 0.0]]))
    e1 = np.cross(a, t)
    e1 /= np.linalg.norm(e1, axis=1)[:, None]
    e2 = np.cross(a, e1)
    return c[:, None] * a + s[:, None] * (np.cos(phi)[:, None] * e1 + np.sin(phi)[:, None] * e2)


def bonded_samples(pair, rng, n, r_top, lo=0.75):
    """Partners k of monomer i (at the origin, patch along z) in the
    bonding region: the direction within the cone of i, r in [lo, r_top]
    (density r^2), the orientation of k within its cone about the
    direction to i. Returns positions and orientations."""
    z = np.tile([0.0, 0.0, 1.0], (n, 1))
    u = cone(rng, z, pair.theta_out, n)
    r = np.cbrt(rng.uniform(lo ** 3, r_top ** 3, n))
    nk = cone(rng, -u, pair.theta_out, n)
    return u * r[:, None], nk


def trimer_suppression(patch, res, T=1.0, n_dimers=800, n_partners=40000, seed=5):
    """Of the bonding volume of the patch of i, the fraction S left once
    i holds a partner j: S = <<exp(-(U_ik + U_jk)/T)>_k>_dimers /
    <exp(-U_ik/T)>_k, the dimers Boltzmann weighted. The bonding volume
    of a free patch, v_site = int d^3r <exp(-U_ik/T)>_{n_k} over the region,
    is 2 K (the bonded part); a dimer binds a third monomer with 2 S v_site
    per free-monomer density, so N_T / N_D ~ 2 S v_site rho_M."""
    pair = Pair(patch)
    rng = np.random.default_rng(seed)
    rt, lo = res["r_top"], 0.75
    zi = np.array([[0.0, 0.0, 1.0]])
    # The dimers: j in the bonding region of i, weighted by exp(-U_ij/T).
    xj, nj = bonded_samples(pair, rng, 50 * n_dimers, rt, lo)
    wj = np.exp(-pair.energy(xj, np.repeat(zi, len(xj), 0), nj) / T)
    pick = rng.choice(len(xj), size=n_dimers, p=wj / wj.sum())
    xj, nj = xj[pick], nj[pick]
    # The partners k, the same set for every dimer.
    xk, nk = bonded_samples(pair, rng, n_partners, rt, lo)
    ni = np.repeat(zi, n_partners, 0)
    bik = np.exp(-pair.energy(xk, ni, nk) / T)
    free = float(bik.mean())
    vals = np.empty(n_dimers)
    for d in range(n_dimers):
        njk = np.repeat(nj[d:d + 1], n_partners, 0)
        ujk = pair.energy(xk - xj[d], njk, nk)
        with np.errstate(over="ignore"):
            vals[d] = float(np.mean(bik * np.exp(-ujk / T)))
    s = vals.mean() / free
    err = vals.std(ddof=1) / math.sqrt(n_dimers) / free
    cap = 2.0 * math.pi * (1.0 - math.cos(pair.theta_out))
    region = cap * (rt ** 3 - lo ** 3) / 3.0 * (1.0 - math.cos(pair.theta_out)) / 2.0
    v_site = free * region
    return {"S": float(s), "S_err": float(err), "v_site": float(v_site), "v_site_over_2K": float(v_site / (2 * res["K"])),
            "steric_2rb_sin": 2.0 * patch["r_b"] * math.sin(pair.theta_out),
            "steric_2rtop_sin": 2.0 * rt * math.sin(pair.theta_out)}


def ideal_fd(K, rho):
    """The dimer fraction of ideal mass action at total density rho."""
    x = K * rho
    return 1.0 - (math.sqrt(1.0 + 8.0 * x) - 1.0) / (4.0 * x)


def rho_m(K, rho):
    return rho * (1.0 - ideal_fd(K, rho))


# --- verification of the old table ---


def brute_force_orientations(pair, r, n=4_000_000, seed=1, T=1.0):
    """<exp(-U/T)> at centre distance r over uniform 3D orientations."""
    rng = np.random.default_rng(seed)
    acc = 0.0
    m = 0
    for chunk in range(0, n, 500_000):
        k = min(500_000, n - chunk)
        ni = rng.normal(size=(k, 3))
        ni /= np.linalg.norm(ni, axis=1)[:, None]
        nj = rng.normal(size=(k, 3))
        nj /= np.linalg.norm(nj, axis=1)[:, None]
        rij = np.tile([0.0, 0.0, r], (k, 1))
        acc += float(np.sum(np.exp(-pair.energy(rij, ni, nj) / T)))
        m += k
    return acc / m


def brute_force_K(pair, r_top, n=20_000_000, seed=2, T=1.0):
    """K = 1/2 int_{r < r_top} d^3r <exp(-U/T)>: uniform points in the
    ball and uniform 3D orientations (no shells, no cosine quadrature)."""
    rng = np.random.default_rng(seed)
    vals = []
    for chunk in range(0, n, 500_000):
        k = min(500_000, n - chunk)
        x = rng.uniform(-r_top, r_top, size=(k, 3))
        x = x[np.sum(x * x, axis=1) < r_top * r_top]
        x = x[np.sum(x * x, axis=1) > 0.6 ** 2]  # exp(-U0) < 1e-100 inside 0.6 sigma
        ni = rng.normal(size=(len(x), 3))
        ni /= np.linalg.norm(ni, axis=1)[:, None]
        nj = rng.normal(size=(len(x), 3))
        nj /= np.linalg.norm(nj, axis=1)[:, None]
        e = np.exp(-pair.energy(x, ni, nj) / T)
        vals.append((float(e.sum()), k))
    total = sum(v for v, _ in vals)
    count = sum(k for _, k in vals)
    cube = (2.0 * r_top) ** 3
    # Batch spread for an error bar.
    per = np.array([v / k for v, k in vals]) * cube / 2.0
    return total / count * cube / 2.0, float(per.std(ddof=1) / math.sqrt(len(per)))


def verify(args):
    out = {}
    lines = []
    toy = plm.load("patchy:D=4,B=3")
    p = toy["patch"]
    plain = Pair(p, "none")
    a_plain = analyse(p, 1.0, "none")
    lines.append(f"Old toy D=4,B=3: eps_b = {p['eps_b']:.4f}, w_b = {p['w_b']:.4f}; table K = {toy['observables']['K']:.6g}")
    lines.append(f"  K, cosine quadrature, plain LJ: {a_plain['K']:.6g} (ln ratio "
                 f"{math.log(a_plain['K'] / toy['observables']['K']):+.2e})")
    for r in (a_plain["r1"], a_plain["r_top"], 1.12):
        q, _ = plain.parts(np.array([r]))
        bf = brute_force_orientations(plain, r, n=args.samples)
        lines.append(f"  <exp(-U/kT)> at r = {r:.4f}: quadrature {q[0]:.6g}, random 3D unit vectors {bf:.6g} "
                     f"(ratio {bf / q[0]:.4f})")
        out.setdefault("orientation_check", []).append({"r": r, "quadrature": float(q[0]), "brute_force": bf})
    kb, kb_err = brute_force_K(plain, a_plain["r_top"], n=args.samples * 5)
    lines.append(f"  K, Monte Carlo in the ball r < r_top with random orientations: {kb:.4g} +- {kb_err:.2g}")
    # The decomposition: K = v_b exp(-W_1/kT), W_1 ~ -eps_b + orientation penalty.
    v_b = a_plain["K"] * math.exp(a_plain["w1"])
    pen = a_plain["w1"] + p["eps_b"]
    lines.append(f"  W_1 = {a_plain['w1']:.3f} kT at r_1 = {a_plain['r1']:.4f}; bonded volume K exp(W_1/kT) = {v_b:.4f} sigma^3; "
                 f"W_1 + eps_b = {pen:.3f} kT (the orientation penalty)")
    a_sf = analyse(p, 1.0, TAIL)
    lines.append(f"  with the shifted-force core of the runs: K = {a_sf['K']:.6g} (ratio {a_sf['K'] / a_plain['K']:.4f})")
    # Stage 1: the ideal dimer fraction against the measured one.
    for rho in (0.005, 0.05):
        lines.append(f"  ideal mass action at rho* = {rho}: f_d = {ideal_fd(a_sf['K'], rho):.5f}, "
                     f"N_M = {256 * (1 - ideal_fd(a_sf['K'], rho)):.2f} of 256")
    old = list(plm.rows())
    eb = [r["eps_b"] for r in old]
    ks = [r["K_sigma3"] for r in old]
    ka = [r["KA_U1"] for r in old]
    lines.append(f"  the 190 toys: eps_b = {min(eb):.2f} ... {max(eb):.2f} eps, K = {min(ks):.3g} ... {max(ks):.3g} sigma^3, "
                 f"lnK = KA_lnK (the targets copied from the anchored-site model, whose bonded wells KA_U1 are "
                 f"{max(ka):.1f} ... {min(ka):.1f} kT)")
    lines.append("  conventions: K = rho_D / rho_M^2 = (1/2) int 4 pi r^2 exp(-W/kT) dr (the 1/2: identical monomers), "
                 "number densities in sigma^-3 (rho* = N sigma^3 / V), kT = epsilon (T* = 1, 262.17 K); stage 1 measures "
                 "K = (N_D / V) / (N_M / V)^2 with V = N / rho* in sigma^3 (runs/patchylj/stage1-screening/collect.py)")
    out.update({"eps_b_range": [min(eb), max(eb)], "K_range": [min(ks), max(ks)]})
    out.update({"toy": toy["name"], "K_table": toy["observables"]["K"], "K_plain": a_plain["K"], "K_brute": kb,
                "K_brute_err": kb_err, "K_sf": a_sf["K"], "w1_plain": a_plain["w1"], "v_b": v_b,
                "orientation_penalty": pen, "lines": lines})
    print("\n".join(lines))
    return out


# --- the family ---


def member(K, dW, geometry=None, T=1.0, trimers=True):
    s = solve(K, dW, geometry, T)
    if not s["feasible"]:
        return s
    patch = patch_of(s["eps_b"], s["w_b"], geometry)
    res = analyse(patch, T, full=True)
    res_plain = analyse(patch, T, "none")
    left, right = well_widths(res["_R"], res["_W"], res["r1"], res["w1"], res["r_top"])
    mech = mechanics(patch, res, T)
    lj = analyse_core_only(T)
    row = {
        "B": dW, "K_target": K, "feasible": True, **{k: v for k, v in res.items() if not k.startswith("_")},
        **{k: patch[k] for k in ("eps_b", "w_b", "r_b", "theta_max_deg", "dtheta_deg")},
        "kT": T, "sigma_b": patch["r_b"] / 2 ** (1 / 6),
        "K_plain": res_plain["K"] if res_plain else float("nan"),
        "dW_plain": res_plain["dW"] if res_plain else float("nan"),
        "v_b": res["K"] * math.exp(res["w1"]),
        "well_left_1kT": left, "well_right_1kT": right,
        "well_width_1kT": (right - left) if left and right else float("nan"),
        "switch_end": patch["r_b"] + patch["w_b"],
        "w_out_shift": res["w_out"] - lj["w_out"],
        **{k: v for k, v in mech.items() if not k.startswith("_")},
    }
    if trimers:
        row.update(trimer_suppression(patch, res, T))
    row["_res"], row["_mech"] = res, mech
    return row


_CORE = {}


def analyse_core_only(T=1.0):
    """The outer contact minimum of the core alone (no bond)."""
    if T not in _CORE:
        pair = pi.PatchyPair({"patch": patch_of(0.0, 0.1)}, TAIL)
        u = pair.centre(GRID) / T
        i = int(np.argmin(u))
        _CORE[T] = {"r_out": float(GRID[i]), "w_out": float(u[i])}
    return _CORE[T]


def flags(row, rows):
    """Warnings: where a member departs from the family's constraints."""
    out = []
    depths = [r["w1"] for r in rows if r.get("feasible")]
    if depths and abs(row["w1"] - float(np.median(depths))) > 0.5:
        out.append(f"well depth W_1 = {row['w1']:.2f} kT departs from the family median {np.median(depths):.2f} kT by > 0.5 kT")
    if row["switch_end"] > row["r_out"]:
        out.append(f"the bond switch reaches beyond the outer contact minimum (r_b + w_b = {row['switch_end']:.3f} > "
                   f"r_out = {row['r_out']:.3f} sigma): facing pairs at contact feel part of the bond; the "
                   f"orientation-averaged outer minimum moves by {row['w_out_shift']:+.3f} kT")
    if abs(row["w_out_shift"]) > 0.05:
        out.append(f"the outer contact minimum moved by {row['w_out_shift']:+.3f} kT (the nonbonded contact is not the core's)")
    if row.get("steric_2rb_sin", 0) > 1.0:
        out.append(f"two partners fit on one patch at r_b (2 r_b sin theta_out = {row['steric_2rb_sin']:.3f} > 1)")
    if row.get("S", 0) > 0.01:
        out.append(f"trimer suppression weak: S = {row['S']:.3g}")
    if row["vibration_period_fs"] / 20 < 0.2:
        out.append(f"stiff: the bond vibration period {row['vibration_period_fs']:.0f} fs asks for dt < 0.2 fs")
    return out


COLUMNS = ["B", "K_target", "K", "lnK", "dW", "eps_b", "w_b", "r_b", "theta_max_deg", "dtheta_deg", "kT", "sigma_b",
           "r1", "w1", "r_top", "w_top", "r_out", "w_out", "break_barrier", "K_chem", "K_plain", "dW_plain", "v_b",
           "well_left_1kT", "well_right_1kT", "well_width_1kT", "switch_end", "w_out_shift", "bond_stiffness",
           "vibration_period_fs", "thermal_amplitude", "max_force_inner", "max_force_outward", "max_pmf_force_kT",
           "max_torque", "max_torque_at_r1", "radial_switch_crossing_fs", "patch_switch_crossing_fs",
           "steric_2rb_sin", "steric_2rtop_sin", "S", "S_err", "v_site_over_2K"]


def fmt(v, digits=6):
    if v is None:
        return ""
    if isinstance(v, float):
        return f"{v:.{digits}g}"
    return str(v)


def write_table(path, rows):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(COLUMNS)
        for r in rows:
            if r.get("feasible"):
                w.writerow([fmt(r.get(c), 10) for c in COLUMNS])


def plots(rows, K, out):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib missing: no plots", file=sys.stderr)
        return []
    out.mkdir(parents=True, exist_ok=True)
    good = [r for r in rows if r.get("feasible")]
    cmap = plt.get_cmap("viridis")
    col = {r["B"]: cmap(i / max(1, len(good) - 1)) for i, r in enumerate(good)}
    files = []
    core = pi.PatchyPair({"patch": patch_of(0.0, 0.1)}, TAIL)

    fig, ax = plt.subplots(1, 2, figsize=(12, 4.5))
    for r in good:
        res = r["_res"]
        for a in ax:
            a.plot(res["_R"], res["_W"], color=col[r["B"]], label=f"B = {r['B']:g}: dW = {r['dW']:.2f}, W_1 = {r['w1']:.2f}")
            a.plot([r["r_top"]], [r["w_top"]], "o", color=col[r["B"]])
    for a in ax:
        a.plot(GRID, core.centre(GRID), "k--", lw=1, label="core U0 (shifted force)")
        a.set_xlabel("r / sigma")
        a.set_ylabel("W(r) / kT")
        a.axhline(0, color="#aaa", lw=0.5)
    ax[0].set_xlim(0.75, 1.6)
    ax[0].set_ylim(-5, 12)
    ax[0].set_title(f"PMF of the K = {K:g} sigma^3 family (dots: barrier tops r_top)")
    ax[0].legend(fontsize=7)
    ax[1].set_xlim(0.78, 1.0)
    ax[1].set_ylim(-4, 11)
    ax[1].set_title("the bonded well and the barrier")
    fig.tight_layout()
    files.append(out / "pmf.png")
    fig.savefig(files[-1], dpi=130)
    plt.close(fig)

    fig, ax = plt.subplots(1, 2, figsize=(12, 4.5))
    for r in good:
        m = r["_mech"]
        ax[0].plot(m["_r"], m["_uf"], color=col[r["B"]], label=f"B = {r['B']:g}")
        ax[1].plot(m["_r"], m["_fr"], color=col[r["B"]], label=f"B = {r['B']:g}")
    ax[0].set_ylim(-12, 15)
    ax[0].set_ylabel("U facing / epsilon")
    ax[1].set_ylim(-700, 250)
    ax[1].set_ylabel("radial force -dU/dr facing / (epsilon / sigma)")
    for a in ax:
        a.set_xlim(0.78, 1.3)
        a.set_xlabel("r / sigma")
        a.axhline(0, color="#aaa", lw=0.5)
        a.legend(fontsize=7)
    ax[0].set_title("facing patches (g_i = g_j = 1)")
    ax[1].set_title("the force along the bond")
    fig.tight_layout()
    files.append(out / "facing_energy_force.png")
    fig.savefig(files[-1], dpi=130)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(6.5, 4.5))
    for r in good:
        m = r["_mech"]
        ax.plot(np.degrees(m["_th"]), m["_tq_r1"], color=col[r["B"]], label=f"B = {r['B']:g}")
    ax.set_xlabel("patch angle theta_i (deg), partner facing")
    ax.set_ylabel("|torque| at r_1 / (epsilon / rad)")
    ax.set_title("the torque of the patch switch")
    ax.legend(fontsize=7)
    fig.tight_layout()
    files.append(out / "torque.png")
    fig.savefig(files[-1], dpi=130)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(6.5, 4.5))
    rho = np.logspace(-3, 0, 200)
    ax.semilogx(rho, [ideal_fd(K, x) for x in rho], label=f"K = {K:g} sigma^3")
    ax.semilogx(rho, [ideal_fd(1.7e7, x) for x in rho], "--", label="old D = 4 toys, K = 1.7e7 sigma^3")
    for x in (0.1, 0.2, 0.4, 0.6):
        ax.plot([x], [ideal_fd(K, x)], "ko")
    ax.axhspan(0.1, 0.9, color="#e5f4e8", zorder=0)
    ax.set_xlabel("rho* = N sigma^3 / V")
    ax.set_ylabel("dimer fraction f_d (ideal mass action)")
    ax.set_title("composition; dots: the stage 1 pilot densities")
    ax.legend(fontsize=8)
    fig.tight_layout()
    files.append(out / "composition.png")
    fig.savefig(files[-1], dpi=130)
    plt.close(fig)
    return files


def depth_scan(K, dW, angles, dtheta=8.0, trimers=True):
    """The family member K, dW at other patch half-angles: shallower
    (wider patches) and deeper (narrower patches) energetic wells."""
    rows = []
    for th in angles:
        geo = {"r_b": GEOMETRY["r_b"], "theta_max_deg": th, "dtheta_deg": dtheta}
        r = member(K, dW, geo, trimers=trimers)
        r["theta_max_deg"] = th
        rows.append(r)
    return rows


def nt_text(r, rho):
    s, e = r.get("S", float("nan")), r.get("S_err", float("nan"))
    bound = s + 3 * e
    if bound < 1e-10:
        return f"< {2 * 1e-10 * r['v_site'] * rho_m(r['K'], rho):.0e}"
    return f"{2 * s * r['v_site'] * rho_m(r['K'], rho):.1e}"


def s_text(r):
    """S, or its upper bound when the Monte Carlo cannot resolve it."""
    s, e = r.get("S", float("nan")), r.get("S_err", float("nan"))
    if not np.isfinite(s):
        return "-"
    if s + 3 * e < 1e-10:
        return "< 1e-10"
    return f"{s:.2e} +- {e:.1e}"


def md_table(header, rows):
    out = ["| " + " | ".join(header) + " |", "|" + "|".join("---" for _ in header) + "|"]
    out += ["| " + " | ".join(row) + " |" for row in rows]
    return "\n".join(out)


def report(K, rows, scan, ver, files, out):
    good = [r for r in rows if r.get("feasible")]
    bad = [r for r in rows if not r.get("feasible")]
    L = [f"# PatchyLJ family K = {K:g} sigma^3 at T* = 1", "",
         "_Generated by scripts/patchylj_family.py solve; do not edit by hand._", "",
         "One monomer: one Lennard-Jones bead (the core) with one angular patch; a dimer: two beads, two centres, two patches. "
         "The pair energy U = U0 + g(c_i) g(c_j) B(r) [Ub - U0] depends on the centre distance r and the two patch angles. "
         f"Geometry and core as the old toys: r_b = {GEOMETRY['r_b']} sigma, theta_max = {GEOMETRY['theta_max_deg']:g} deg, "
         f"dtheta = {GEOMETRY['dtheta_deg']:g} deg, core sigma = epsilon = 1 with the shifted-force tail at 2.5 sigma (as simulated). "
         "eps_b and w_b of each member are solved for K and the barrier dW = W(r_top) - W(r_out).", "",
         "## 1. The old table, checked", ""]
    if ver:
        L += ["```"] + ver["lines"] + ["```", ""]
        L += ["The integral is right: the cosine quadrature of the table, random 3D orientation vectors and a "
              "Monte Carlo over the ball r < r_top give the same K; the orientation normalization (each patch cosine "
              "uniform on [-1, 1], 1/4 dc_i dc_j), the bonded domain (r < r_top, the barrier top), the 1/2 of identical "
              "monomers and the reduced units hold, and stage 1 measured the predicted composition "
              "(f_d = 0.998 at rho* = 0.005).", "",
              "Why K ~ 10^7 sigma^3: K = v_b exp(-W_1 / kT), with the bonded volume v_b = K exp(W_1/kT) "
              f"~ {ver['v_b']:.2f} sigma^3 (a shell of the width of the well) and the PMF well "
              f"W_1 ~ -eps_b + {ver['orientation_penalty']:.2f} kT: the bond energy less the orientation penalty "
              "-ln P (both patches within their cones, P ~ 1e-3). The old toys have eps_b = "
              f"{ver['eps_b_range'][0]:.1f} ... {ver['eps_b_range'][1]:.1f} eps because their K was set to the lnK "
              "of the earlier anchored-site model (the table's KA_lnK column), whose bonded wells were 18 to 25 kT deep: "
              f"W_1 ~ -17 ... -24 kT and K = {ver['K_range'][0]:.2g} ... {ver['K_range'][1]:.2g} sigma^3. At any "
              "density above 1e-4 sigma^-3 nearly every monomer is bound. K = 5 sigma^3 needs W_1 ~ -3 kT, "
              "eps_b ~ 10 eps.", ""]
    L += ["## 2. The family", "",
          md_table(["B (target dW)", "K (sigma^3)", "K_chem", "K plain LJ", "dW (kT)", "eps_b (eps)", "w_b (sigma)",
                    "W_1 (kT)", "r_1", "r_top = R_c", "break barrier (kT)", "W_out (kT)"],
                   [[f"{r['B']:g}", f"{r['K']:.4f}", f"{r['K_chem']:.4f}", f"{r['K_plain']:.4f}", f"{r['dW']:.3f}",
                     f"{r['eps_b']:.4f}", f"{r['w_b']:.4f}", f"{r['w1']:.3f}", f"{r['r1']:.4f}", f"{r['r_top']:.4f}",
                     f"{r['break_barrier']:.3f}", f"{r['w_out']:.3f}"] for r in good]), "",
          "K_chem: the part of K with the pair energy below -3 eps too (the chemical bond criterion of the runs). "
          "K plain LJ: the same parameters without the tail.", "",
          "## 3. The bonded well", "",
          md_table(["B", "bonded volume K e^{W_1/kT} (sigma^3)", "W <= W_1 + 1 kT from", "to", "width (sigma)",
                    "r_b + w_b", "outer minimum shift (kT)"],
                   [[f"{r['B']:g}", f"{r['v_b']:.4f}", fmt(r['well_left_1kT'], 4), fmt(r['well_right_1kT'], 4),
                     f"{r['well_width_1kT']:.4f}", f"{r['switch_end']:.4f}", f"{r['w_out_shift']:+.3f}"] for r in good]), "",
          "## 4. Forces and torques", "",
          md_table(["B", "stiffness (eps/sigma^2)", "vibration period (fs)", "thermal amplitude (sigma)",
                    "max |F| inside (eps/sigma)", "max |F| outward (eps/sigma)", "max |dW/dr| (kT/sigma)",
                    "max torque at r_1 (eps/rad)", "max torque, r <= r_top (eps/rad)", "radial switch crossing (fs)",
                    "patch switch crossing (fs)"],
                   [[f"{r['B']:g}", f"{r['bond_stiffness']:.0f}", f"{r['vibration_period_fs']:.0f}",
                     f"{r['thermal_amplitude']:.4f}", f"{r['max_force_inner']:.0f}", f"{r['max_force_outward']:.0f}",
                     f"{r['max_pmf_force_kT']:.1f}", f"{r['max_torque_at_r1']:.1f}", f"{r['max_torque']:.1f}",
                     f"{r['radial_switch_crossing_fs']:.0f}",
                     f"{r['patch_switch_crossing_fs']:.0f}"] for r in good]), "",
          "Facing patches (g_i = g_j = 1): the stiffness at the minimum, the vibration period 2 pi sqrt(mu / k) "
          "(mu = m / 2), the largest radial forces inside the minimum and outward of it (the switch of B and the "
          "barrier), the largest orientation-averaged mean force. The torque |dU/dtheta_i| = g'(c) sin(theta) g_j B "
          "|Ub - U0| acts only in the switch of g (17 ... 33 deg) inside the bond range: at the well minimum r_1, and "
          "the largest for r between 0.8 sigma (the repulsive wall, rarely reached) and r_top; crossing times at the thermal "
          "speeds sqrt(kT / mu) and sqrt(kT / I) (I = 0.1 m sigma^2).", "",
          "## 5. One bond per patch: trimer suppression", "",
          md_table(["B", "2 r_b sin(theta_out)", "2 r_top sin(theta_out)", "S", "v_site / 2K",
                    "N_T / N_D at rho* = 0.1", "0.2", "0.4", "0.6"],
                   [[f"{r['B']:g}", f"{r['steric_2rb_sin']:.3f}", f"{r['steric_2rtop_sin']:.3f}",
                     s_text(r), f"{r['v_site_over_2K']:.3f}"]
                    + [nt_text(r, x) for x in (0.1, 0.2, 0.4, 0.6)]
                    for r in good]), "",
          "theta_out = theta_max + dtheta. S: of the bonding volume of a patch (partner within the cone and r_top, "
          "facing), the Boltzmann-weighted fraction left once the patch holds a partner (Monte Carlo over bonded dimers "
          "and third monomers; the core of the two partners overlaps). v_site / 2K ~ 1 checks the bonding volume "
          "against K. N_T / N_D ~ 2 S v_site rho_M: the bifurcated trimers per dimer at the ideal monomer density.", "",
          "## 6. Composition", "",
          md_table(["rho*", "f_d (ideal)", "N_M / N", "N_D / N"],
                   [[f"{x:g}", f"{ideal_fd(K, x):.3f}", f"{1 - ideal_fd(K, x):.3f}", f"{ideal_fd(K, x) / 2:.3f}"]
                    for x in (0.05, 0.1, 0.2, 0.4, 0.6)]), "",
          "Ideal mass action (dilute limit; at rho* >= 0.2 the non-ideality of the fluid shifts it: stage 1 measures it).", ""]
    L += ["## 7. Flags and infeasible members", ""]
    any_flag = False
    for r in good:
        for f in flags(r, rows):
            L.append(f"- B = {r['B']:g}: {f}")
            any_flag = True
    for r in bad:
        L.append(f"- B = {r['B']:g}: **infeasible**: {r['reason']}")
        any_flag = True
    if not any_flag:
        L.append("None.")
    L.append("")
    if scan:
        L += ["## 8. Other well depths at the same K (the patch angle)", "",
              f"At fixed K the energetic depth eps_b is set by the orientational entropy of the bond: narrower patches, "
              f"deeper bonds. The member dW = {scan[0]['B']:g} kT at other theta_max (dtheta = 8 deg):", "",
              md_table(["theta_max (deg)", "eps_b (eps)", "w_b (sigma)", "W_1 (kT)", "2 r_b sin(theta_out)", "S",
                        "max torque at r_1 (eps/rad)", "vibration period (fs)"],
                       [[f"{r['theta_max_deg']:g}"] + ([f"{r['eps_b']:.3f}", f"{r['w_b']:.4f}", f"{r['w1']:.3f}",
                                                         f"{r['steric_2rb_sin']:.3f}", s_text(r),
                                                         f"{r['max_torque_at_r1']:.0f}", f"{r['vibration_period_fs']:.0f}"]
                                                        if r.get("feasible") else ["infeasible: " + r["reason"]] + [""] * 6)
                        for r in scan]), ""]
    L += ["## Plots", ""] + [f"- `{f.relative_to(out)}`" for f in files]
    (out / "REPORT.md").write_text("\n".join(L) + "\n")


def cmd_solve(args):
    out = Path(args.out) if args.out else plm.MODELS / f"K{args.K:g}"
    table = out / f"patchyLJ_K{args.K:g}_family.csv"
    if table.exists() and not args.force:
        sys.exit(f"{table} exists: the family is not overwritten (--force to rebuild it, or --out elsewhere)")
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    ver = verify(args) if not args.no_verify else None
    rows = []
    for b in args.barriers:
        r = member(args.K, b, trimers=not args.no_trimers)
        r["B"] = b
        rows.append(r)
        if r.get("feasible"):
            print(f"B = {b:g}: eps_b = {r['eps_b']:.5f}, w_b = {r['w_b']:.5f}, K = {r['K']:.5f}, dW = {r['dW']:.4f}, "
                  f"W_1 = {r['w1']:.3f}, r_top = {r['r_top']:.4f}, S = {r.get('S', float('nan')):.2e} ({time.time() - t0:.0f} s)")
        else:
            print(f"B = {b:g}: infeasible: {r['reason']}")
    scan = depth_scan(args.K, args.scan_barrier, args.scan_angles, trimers=not args.no_trimers) if args.scan_angles else []
    write_table(table, rows)
    files = plots(rows, args.K, out / "plots")
    clean = lambda r: {k: v for k, v in r.items() if not k.startswith("_")}  # noqa: E731
    diag = {"K_target": args.K, "T_star": 1.0, "geometry": GEOMETRY, "tail": TAIL, "bond_energy_eps": BOND_ENERGY,
            "members": [clean(r) for r in rows], "depth_scan": [clean(r) for r in scan],
            "verification": {k: v for k, v in (ver or {}).items() if k != "lines"},
            "flags": {f"B={r['B']:g}": flags(r, rows) for r in rows if r.get("feasible")}}
    (out / "diagnostics.json").write_text(json.dumps(diag, indent=1, default=float) + "\n")
    report(args.K, rows, scan, ver, files, out)
    print(f"wrote {table}, {out / 'diagnostics.json'}, {out / 'REPORT.md'} and {len(files)} plots ({time.time() - t0:.0f} s)")


# --- the temperature dependence of an existing family (no refit) ---


def table_members(K):
    """The rows of the family table patchyLJ_K<K>_family.csv as floats."""
    path = plm.MODELS / f"K{K:g}" / f"patchyLJ_K{K:g}_family.csv"
    if not path.exists():
        sys.exit(f"{path} is missing: run `solve --K {K:g}` first")
    with open(path) as fh:
        return [{k: float(v) for k, v in r.items() if v not in ("", None)} for r in csv.DictReader(fh)]


def lnk_fixed(pair, rc, T):
    """ln K and ln K_chem with the run criterion held fixed (R < rc, U < -3)."""
    k, kc = bonded_integral(pair, rc, T)
    return math.log(k), math.log(kc)


def thermo_at(pair, patch, rc, T, h=0.002):
    """K, K_chem, the PMF extrema and the reaction thermodynamics at T
    (energies in epsilon, the d ln K derivatives by central differences
    in beta = 1/T of the quadrature itself)."""
    lk, lkc = lnk_fixed(pair, rc, T)
    lo, hi = lnk_fixed(pair, rc, T / (1 + h)), lnk_fixed(pair, rc, T / (1 - h))  # beta (1 + h), beta (1 - h)
    beta = 1.0 / T
    dU = -(hi[0] - lo[0]) / (-2 * h * beta)  # -d lnK / d beta; hi is at the smaller beta
    dU_chem = -(hi[1] - lo[1]) / (-2 * h * beta)
    res = analyse(patch, T)
    out = {"T_star": T, "K": math.exp(lk), "K_chem": math.exp(lkc), "lnK": lk, "lnK_chem": lkc,
           "dA_assoc": -T * lk, "dU_assoc": dU, "dS_assoc": (dU + T * lk) / T, "dH_assoc": dU - T,
           "dA_assoc_chem": -T * lkc, "dU_assoc_chem": dU_chem, "dS_assoc_chem": (dU_chem + T * lkc) / T}
    ib = pi.integrals(pair, T, rc)  # the Boltzmann-weighted bond energy (R < rc, every orientation)
    out["U_bond"] = ib["U_bond"]
    out["B2_nb"] = ib["B2_nb"]
    if res is not None:
        out.update({"r_top_T": res["r_top"], "w1_kT": res["w1"], "w_top_kT": res["w_top"], "w_out_kT": res["w_out"],
                    "dW_kT": res["dW"], "break_barrier_kT": res["break_barrier"], "K_pmf": res["K"]})
        # the barrier free energy F = T dW(T): its energy E = d(F/T)/d beta and entropy part -T S = F - E
        a, b = analyse(patch, T / (1 + 5 * h)), analyse(patch, T / (1 - 5 * h))
        if a is not None and b is not None:
            e = (a["dW"] - b["dW"]) / (2 * 5 * h * beta)
            out.update({"dW_energy": e, "dW_minus_TS": T * res["dW"] - e,
                        "break_energy": (a["break_barrier"] - b["break_barrier"]) / (2 * 5 * h * beta)})
    return out


TEMP_COLUMNS = ["B", "T_star", "K", "K_chem", "K_over_K1", "dA_assoc", "dU_assoc", "U_bond", "dH_assoc", "dS_assoc",
                "dCv_assoc", "dU_assoc_chem", "dS_assoc_chem", "dW_kT", "dW_energy", "dW_minus_TS", "break_barrier_kT",
                "break_energy", "w1_kT", "w_top_kT", "w_out_kT", "r_top_T", "K_pmf", "B2_nb", "fd_rho0.01",
                "fd_rho0.05"]


def temperature_scan(K, temps):
    rows = []
    for m in table_members(K):
        patch = patch_of(m["eps_b"], m["w_b"], {"r_b": m["r_b"], "theta_max_deg": m["theta_max_deg"],
                                                "dtheta_deg": m["dtheta_deg"]})
        pair = Pair(patch)
        rc = m["r_top"]
        member_rows = [dict(thermo_at(pair, patch, rc, T), B=m["B"]) for T in temps]
        ref = next((r for r in member_rows if abs(r["T_star"] - 1.0) < 1e-9), None)
        ref_k = ref["K_chem"] if ref else thermo_at(pair, patch, rc, 1.0)["K_chem"]
        for r in member_rows:
            r["K_over_K1"] = r["K_chem"] / ref_k
            r["fd_rho0.01"] = ideal_fd(r["K_chem"], 0.01)
            r["fd_rho0.05"] = ideal_fd(r["K_chem"], 0.05)
        # dCv = d dU / dT by a quadratic through the scan (at least three temperatures)
        if len(temps) >= 3:
            ts = np.array([r["T_star"] for r in member_rows])
            c = np.polyfit(ts, [r["dU_assoc"] for r in member_rows], 2)
            for r in member_rows:
                r["dCv_assoc"] = float(2 * c[0] * r["T_star"] + c[1])
        rows += member_rows
        print(f"B = {m['B']:g}: K_chem(T) = " + ", ".join(f"{r['K_chem']:.3f}" for r in member_rows)
              + f"; dU = {ref['dU_assoc'] if ref else float('nan'):.3f} eps")
    return rows


def temperature_plots(rows, out):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        return []
    out.mkdir(parents=True, exist_ok=True)
    fig, axes = plt.subplots(1, 3, figsize=(13, 4))
    for b in sorted({r["B"] for r in rows}):
        g = sorted((r for r in rows if r["B"] == b), key=lambda r: r["T_star"])
        t = [r["T_star"] for r in g]
        axes[0].plot([1 / x for x in t], [r["lnK_chem"] for r in g], "o-", label=f"B = {b:g} kT")
        axes[1].plot(t, [r["dW_kT"] for r in g], "o-", label=f"B = {b:g}")
        axes[2].plot(t, [r["fd_rho0.05"] for r in g], "o-", label=f"B = {b:g}")
    axes[0].set_xlabel("1 / T*")
    axes[0].set_ylabel("ln (K_chem / sigma^3)")
    axes[1].set_xlabel("T*")
    axes[1].set_ylabel("PMF barrier dW (kT)")
    axes[2].set_xlabel("T*")
    axes[2].set_ylabel("ideal f_d at rho* = 0.05")
    axes[0].legend(fontsize=8)
    fig.tight_layout()
    path = out / "K_of_T.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return [path]


def temperature_report(K, temps, rows, files, out):
    f = lambda v, d=4: "" if v is None or (isinstance(v, float) and not math.isfinite(v)) else f"{v:.{d}g}"  # noqa: E731
    lines = [f"# The family K = {K:g} sigma^3 at T* = {', '.join(f'{t:g}' for t in temps)} (pair quadrature, no refit)",
             "",
             "Generated by `python3 scripts/patchylj_family.py temperature`. Every member as tabled "
             "(patchyLJ_K5_family.csv: eps_b, w_b and the geometry fixed), evaluated at other temperatures with "
             "the bond criterion of the runs held fixed: R < R_c = r_top(T* = 1) and U < -3 eps (K_chem; K without "
             "the energy cut). Energies in epsilon (= kT at T* = 1); the standard state of the association "
             "M + M -> D is c = 1 sigma^-3:",
             "",
             "- dA = -kT ln K (the standard Helmholtz energy of association),",
             "- dU = -d ln K / d(1/kT) (van 't Hoff of the concentration K; U_bond, the Boltzmann-weighted pair "
             "energy of R < R_c, is the independent check: for a pair, dU = U_bond),",
             "- dS = (dU - dA) / T, dH = dU - kT (one molecule fewer), dCv = d dU / dT,",
             "- dW: the PMF barrier W(r_top) - W(r_out) in kT at T, split into its energy part "
             "(d dW/d(1/kT), epsilon) and its entropy part -T dS = T dW - energy.",
             "", "## K and the association thermodynamics (chemical criterion)", ""]
    hdr = ["B (kT at T*=1)", "T*", "K_chem", "K_chem / K_chem(1)", "K (R < R_c)", "dA", "dU (vH)", "U_bond",
           "dH", "dS (k)", "dCv (k)", "ideal f_d, rho*=0.01", "ideal f_d, rho*=0.05"]
    body = [[f(r["B"]), f(r["T_star"]), f(r["K_chem"]), f(r["K_over_K1"]), f(r["K"]), f(r["dA_assoc_chem"]),
             f(r["dU_assoc_chem"]), f(r["U_bond"]), f(r["dU_assoc_chem"] - r["T_star"]), f(r["dS_assoc_chem"]),
             f(r.get("dCv_assoc")), f(r["fd_rho0.01"], 3), f(r["fd_rho0.05"], 3)] for r in rows]
    lines += [md_table(hdr, body), "", "## The PMF barrier", ""]
    hdr = ["B", "T*", "dW (kT)", "energy part (eps)", "-T dS part (eps)", "break barrier W_top - W_1 (kT)",
           "its energy part (eps)", "W_1 (kT)", "W_top (kT)", "W_out (kT)", "r_top(T) (sigma)"]
    body = [[f(r["B"]), f(r["T_star"]), f(r.get("dW_kT")), f(r.get("dW_energy")), f(r.get("dW_minus_TS")),
             f(r.get("break_barrier_kT")), f(r.get("break_energy")), f(r.get("w1_kT")), f(r.get("w_top_kT")),
             f(r.get("w_out_kT")), f(r.get("r_top_T"))] for r in rows]
    lines += [md_table(hdr, body), ""]
    # the summary across barriers
    lines += ["## Across the barriers", ""]
    hdr = ["B", "K_chem(0.95) / K_chem(1.05)", "dU at T*=1 (eps)", "dS at T*=1 (k)", "dW(0.95) - dW(1.05) (kT)",
           "barrier energy part at T*=1 (eps)"]
    body = []
    for b in sorted({r["B"] for r in rows}):
        g = {round(r["T_star"], 6): r for r in rows if r["B"] == b}
        lo, hi, one = g.get(round(min(temps), 6)), g.get(round(max(temps), 6)), g.get(1.0)
        body.append([f(b), f(lo["K_chem"] / hi["K_chem"]) if lo and hi else "",
                     f(one["dU_assoc_chem"]) if one else "", f(one["dS_assoc_chem"]) if one else "",
                     f(lo.get("dW_kT", float("nan")) - hi.get("dW_kT", float("nan"))) if lo and hi else "",
                     f(one.get("dW_energy")) if one else ""])
    lines += [md_table(hdr, body), ""]
    if files:
        lines += ["## Plot", ""] + [f"![{p.stem}]({p.relative_to(out).as_posix()})" for p in files] + [""]
    (out / "REPORT.md").write_text("\n".join(lines))


def cmd_temperature(args):
    out = Path(args.out) if args.out else plm.MODELS / f"K{args.K:g}" / "temperature"
    table = out / "K_of_T.csv"
    if table.exists() and not args.force:
        sys.exit(f"{table} exists: not overwritten (--force, or --out elsewhere)")
    out.mkdir(parents=True, exist_ok=True)
    temps = sorted(set(args.temps))
    rows = temperature_scan(args.K, temps)
    with open(table, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(TEMP_COLUMNS)
        for r in rows:
            w.writerow([fmt(r.get(c), 10) for c in TEMP_COLUMNS])
    files = temperature_plots(rows, out)
    temperature_report(args.K, temps, rows, files, out)
    print(f"wrote {table}, {out / 'REPORT.md'} and {len(files)} plot(s)")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    v = sub.add_parser("verify")
    v.add_argument("--samples", type=int, default=4_000_000)
    s = sub.add_parser("solve")
    s.add_argument("--K", type=float, default=5.0, help="the target association constant (sigma^3, default 5)")
    s.add_argument("--barriers", type=float, nargs="+", default=[1.5, 3.0, 5.0, 7.0, 10.0])
    s.add_argument("--out", help="the family directory (default models/patchy_lj/K<K>)")
    s.add_argument("--force", action="store_true", help="rebuild an existing family table")
    s.add_argument("--samples", type=int, default=4_000_000)
    s.add_argument("--no-verify", action="store_true")
    s.add_argument("--no-trimers", action="store_true")
    s.add_argument("--scan-angles", type=float, nargs="*", default=[15.0, 20.0, 25.0, 28.0])
    s.add_argument("--scan-barrier", type=float, default=5.0)
    d = sub.add_parser("depths")
    d.add_argument("--K", type=float, default=5.0)
    d.add_argument("--barrier", type=float, default=5.0)
    d.add_argument("--angles", type=float, nargs="+", default=[15.0, 20.0, 25.0, 28.0])
    t = sub.add_parser("temperature")
    t.add_argument("--K", type=float, default=5.0)
    t.add_argument("--temps", type=float, nargs="+", default=[0.95, 0.975, 1.0, 1.025, 1.05])
    t.add_argument("--out", help="default models/patchy_lj/K<K>/temperature")
    t.add_argument("--force", action="store_true")
    args = ap.parse_args(argv)
    if args.cmd == "temperature":
        cmd_temperature(args)
        return
    if args.cmd == "verify":
        verify(args)
    elif args.cmd == "solve":
        cmd_solve(args)
    else:
        for r in depth_scan(args.K, args.barrier, args.angles):
            print(json.dumps({k: v for k, v in r.items() if not k.startswith("_") and not isinstance(v, np.ndarray)},
                             default=float))


if __name__ == "__main__":
    main()
