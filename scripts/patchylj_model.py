#!/usr/bin/env python3
"""PatchyLJ models for `mc`: the single-bond patchy Lennard-Jones
potential with the C2 double-well bond (models/patchy_lj/README.md), its
potential of mean force, association constant and parameter design, and
ready inputs of a run (`load`, `physical`, `md_input`, `mc_input`):
NVT -> NVE molecular dynamics, NVT molecular dynamics, or NVT Monte Carlo
with AVBMC.

A monomer is one Lennard-Jones sphere with one angular patch: a centre
and a unit orientation vector (the patch direction). The pair energy of
two monomers (R = c_j - c_i, r = |R|, c_i = n_i . R/r, c_j = -n_j . R/r:
the cosines of the two patch angles) is

    U = U0(r) + g(c_i) g(c_j) [Ub(r) - U0(r)]

with U0 the Lennard-Jones core (sigma, epsilon, truncated and shifted at
r_c = 2.5 sigma), g(c) = S((c - c_out) / (c_in - c_out)) the patch switch
between the cosines of theta_max + dtheta and theta_max - dtheta, S the
smootherstep x^3 (10 - 15 x + 6 x^2), and Ub the double well, C2 in r:

    r <= r_b         LJ(sigma_b = r_b / 2^(1/6), eps_b): the bond, -eps_b at r_b
    r_b < r <= r_h   -eps_b + dU1 f(x; a1),  x = (r - r_b) / (r_h - r_b),  dU1 = u_h + eps_b
    r_h < r < r_0    u_0 + dU2 f(z; a2),     z = (r_0 - r) / (r_0 - r_h),  dU2 = u_h - u_0
    r >= r_0         U0

with r_0 = 2^(1/6) sigma, u_0 = U0(r_0), f(x; a) = S(x) + (a/2) x^2 (1 -
x)^3 and a1 = 72 eps_b (r_h - r_b)^2 / (r_b^2 dU1), a2 = 72 eps (r_0 -
r_h)^2 / (r_0^2 dU2) (each below 20: a monotonic S-curve).

The PMF w(r) = -kT ln <exp(-U/kT)> averages over two independent
uniform orientations (Gauss-Legendre over the switch); K = 2 pi
int_0^{R_c} r^2 exp(-w/kT) dr = rho_D / rho_M^2, R_c the PMF barrier
top r_bar. The barrier dW = w(r_bar) - w(r_0), the well w_1 = w(r_1),
r_1 the inner minimum near r_b.

A model is given as one of

    patchy:W1=-3,DW=7          a model of Table 2 of the note (W1 = -2, -3, -4, -10;
                               DW = 6.5, 7, 8, 9; r_b = 0.6, r_h = 0.85, theta_max = 27,
                               dtheta = 3; kT = epsilon): the input names its PatchModel
    patchy-W3-DW7              its name
    patchy:K=5,DW=7            a member of the constant-K family K = 5 sigma^3
                               (models/patchy_lj/K5/family.csv, `family`; the
                               shifted-force core; patchy:K=5,DW=7,TAIL=Shifted
                               the same family solved for the shifted core)
    patchy-K5-DW7              its name (patchy-K5-DW7-Shifted)
    path/to/model.json         a model file this script wrote (`solve --out`, `save`):
                               the input gives its parameters

Units: sigma = 3.727 A, eps/k_B = 262.17 K and m = 46.0055 amu (the NO2
scales), so tau = sigma sqrt(m/eps) = 1712.2 fs; the models are designed
at k_B T* = eps (262.17 K). A monomer turns as a linear rotor with the
moment of inertia of a uniform sphere of diameter sigma, I = 0.1 m
sigma^2 = 63.905 amu A^2 (`mc`'s default for `Monomer`; mechanics only).

Commands:

    list   [--W1 -3] [--DW 7]                      the models of Table 2
    family [--K 5] [--DW 6.5 7 8 9 10] [--tails ShiftedForce Shifted] [--plot-only]
                                                    solve a constant-K family into models/patchy_lj/K<K>/
    show   MODEL [--kT 1]                          parameters, curvatures, w_1, dW, r_bar, K
    pmf    MODEL [--kT 1] [--out pmf.csv]          the facing pair energy and the PMF
    solve  (--W1 -3 | --K 5) --DW 7.5 [--kT 1] [--tail Shifted] [--rb 0.6] [--rh 0.85] [--theta 27] [--dtheta 3]
           [--out m.json]                          eps_b and u_h of a target well (or K) and barrier
    save   MODEL OUT.json                          the model file (input blocks included)
    input  MODEL OUT.json [options]                a ready input of the model

`input` options: --method md (NVT -> NVE, default) | nvt-md (NVT MD
production) | mc (NVT Monte Carlo with AVBMC); --n 256, --rho 0.4 (rho* =
N sigma^3 / V), --temperature-K (default the model's), --dt-fs (default
0.4), --nvt-ps 100, --nve-ps 1000, --mc-cycles 20000, --mc-eq-cycles
10000, --tail Shifted, --seed, --no-clusters, --transport (diffusion,
VACF, viscosity, thermal conductivity), --stress (the stress_tensor
table), --restart FILE, --pilot (N = 128, 10 ps NVT + 20 ps NVE or 2000 +
2000 MC cycles).

Needs numpy.
"""

import argparse
import csv
import json
import math
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
MODELS = ROOT / "models" / "patchy_lj"
TABLE = MODELS / "single_bond_models.csv"

SIGMA_A = 3.727
EPSILON_K = 262.17
MASS_AMU = 46.0055
#: The moment of inertia of a monomer, a uniform sphere of diameter
#: sigma: 0.1 m sigma^2 in amu A^2 (the default of `Monomer`).
INERTIA_AMU_A2 = 0.1 * MASS_AMU * SIGMA_A ** 2
TW = 2.0 ** (1.0 / 6.0)
CUTOFF_SIGMA = 2.5
WELLS = [-2.0, -3.0, -4.0, -10.0]
BARRIERS = [6.5, 7.0, 8.0, 9.0]
#: The geometry of the models of Table 2 (reduced units, degrees).
GEOMETRY = {"r_b": 0.6, "r_h": 0.85, "theta_max_deg": 27.0, "dtheta_deg": 3.0}
#: The largest dimensionless curvature of a monotonic S-curve.
ALPHA_MAX = 20.0
PREFIX = "patchy:"
#: The production time step in fs: the NVE scatter stays second order up
#: to 0.4 fs (src/md/patchy_forces/tests.rs).
DEFAULT_DT_FS = 0.4


def is_spec(spec):
    """Whether `spec` names a PatchyLJ model of this script."""
    s = str(spec).strip()
    return s.startswith(PREFIX) or s.startswith("patchy-W") or s.startswith("patchy-K")


# --- the potential (reduced units: sigma = epsilon = 1) ---


def smootherstep(x):
    x = np.clip(x, 0.0, 1.0)
    return x * x * x * (10.0 - 15.0 * x + 6.0 * x * x)


def s_curve(x, alpha):
    """f(x; a) = S(x) + (a/2) x^2 (1 - x)^3 on [0, 1]."""
    return smootherstep(x) + 0.5 * alpha * x * x * (1.0 - x) ** 3


def lj(r, sigma=1.0, eps=1.0):
    x = (sigma / np.asarray(r, dtype=float)) ** 6
    return 4.0 * eps * (x * x - x)


TAILS = ("Shifted", "ShiftedForce", "Truncated")


def shift(tail="Shifted", cutoff=CUTOFF_SIGMA):
    """The energy shift of the core: U_LJ(r_c) unless truncated."""
    return 0.0 if tail == "Truncated" else float(lj(cutoff))


def lj_slope(r):
    x = (1.0 / float(r)) ** 6
    return -24.0 * (2.0 * x * x - x) / float(r)


def linear(r, tail="Shifted", cutoff=CUTOFF_SIGMA):
    """The linear term of the shifted-force tail, (r - r_c) U_LJ'(r_c)
    inside r_c (zero for the other tails). As in the Rust kernel it is
    part of the core and so of the whole pair energy: U_b - U_0 does not
    change with the tail's force shift."""
    r = np.asarray(r, dtype=float)
    if tail != "ShiftedForce":
        return np.zeros_like(r)
    return np.where(r < cutoff, (r - cutoff) * lj_slope(cutoff), 0.0)


def core(r, tail="Shifted", cutoff=CUTOFF_SIGMA):
    """U0: the LJ core cut at r_c with the tail's shift (and the linear
    term of ShiftedForce)."""
    r = np.asarray(r, dtype=float)
    return np.where(r < cutoff, lj(r) - shift(tail, cutoff), 0.0) - linear(r, tail, cutoff)


def alphas(p, tail="Shifted"):
    """The dimensionless curvatures (a1, a2) of the two S-curves."""
    u0 = -1.0 - shift(tail)
    du1, du2 = p["u_h"] + p["eps_b"], p["u_h"] - u0
    a1 = 72.0 * p["eps_b"] * (p["r_h"] - p["r_b"]) ** 2 / (p["r_b"] ** 2 * du1)
    a2 = 72.0 * (TW - p["r_h"]) ** 2 / (TW ** 2 * du2)
    return a1, a2


def check(p, tail="Shifted"):
    """The conditions of PatchyLj::new on the bond: r_b < r_h < r_0, u_h
    above both minima, both S-curves monotonic."""
    u0 = -1.0 - shift(tail)
    if not (0.0 < p["r_b"] < p["r_h"] < TW):
        raise ValueError(f"r_b = {p['r_b']}, r_h = {p['r_h']}: need r_b < r_h < 2^(1/6)")
    if not (p["u_h"] > -p["eps_b"] and p["u_h"] > u0):
        raise ValueError(f"u_h = {p['u_h']} must lie above -eps_b = {-p['eps_b']} and u_0 = {u0}")
    a1, a2 = alphas(p, tail)
    if max(a1, a2) >= ALPHA_MAX:
        raise ValueError(f"alpha_1 = {a1:.3f}, alpha_2 = {a2:.3f}: both must lie below {ALPHA_MAX}")


def bond(r, p, tail="Shifted"):
    """The facing pair energy Ub(r): the double well built on the core
    with its energy shift, plus the tail's linear term (ShiftedForce)."""
    r = np.asarray(r, dtype=float)
    u0 = -1.0 - shift(tail)
    a1, a2 = alphas(p, tail)
    rb, rh, eb, uh = p["r_b"], p["r_h"], p["eps_b"], p["u_h"]
    x = np.clip((r - rb) / (rh - rb), 0.0, 1.0)
    z = np.clip((TW - r) / (TW - rh), 0.0, 1.0)
    return np.select(
        [r <= rb, r <= rh, r < TW],
        [lj(np.maximum(r, 1e-3), rb / TW, eb), -eb + (uh + eb) * s_curve(x, a1), u0 + (uh - u0) * s_curve(z, a2)],
        core(r, tail) + linear(r, tail),
    ) - linear(r, tail)


def facing(r, p, tail="Shifted"):
    """The pair energy of facing patches (c_i = c_j = 1): Ub."""
    return bond(r, p, tail)


def orientation_nodes(p, n=48):
    """(g, probability) of one cosine uniform on [-1, 1]: inside the
    patch, turned away, and the Gauss-Legendre nodes of the switch."""
    c_out = math.cos(math.radians(p["theta_max_deg"] + p["dtheta_deg"]))
    c_in = math.cos(math.radians(max(0.0, p["theta_max_deg"] - p["dtheta_deg"])))
    x, w = np.polynomial.legendre.leggauss(n)
    c = c_out + (c_in - c_out) * (1.0 + x) / 2.0
    g = np.concatenate([[1.0, 0.0], smootherstep((c - c_out) / (c_in - c_out))])
    prob = np.concatenate([[(1.0 - c_in) / 2.0, (1.0 + c_out) / 2.0], (c_in - c_out) / 4.0 * w])
    return g, prob


def pmf(r, p, kT=1.0, tail="Shifted"):
    """The PMF w(r) in epsilon at k_B T = kT epsilon."""
    r = np.atleast_1d(np.asarray(r, dtype=float))
    g, prob = orientation_nodes(p)
    u0 = core(r, tail)
    ub = np.where(r < TW, bond(r, p, tail), u0)
    gg, pp = np.outer(g, g).ravel(), np.outer(prob, prob).ravel()
    # The weighted form (1 - w) U0 + w Ub: the steep core is multiplied by
    # 1 - w before the sum, no difference of two large numbers.
    e = -((1.0 - gg[None, :]) * u0[:, None] + gg[None, :] * ub[:, None]) / kT
    top = e.max(axis=1)
    return -kT * (top + np.log((pp[None, :] * np.exp(e - top[:, None])).sum(axis=1)))


def extrema(p, kT=1.0, tail="Shifted"):
    """The PMF well (r_1, w_1 / kT) near r_b, the barrier top (r_bar,
    w_bar / kT) and dW = (w(r_bar) - w(r_0)) / kT."""
    r = np.linspace(p["r_b"] - 0.08, p["r_b"] + 0.12, 4001)
    w = pmf(r, p, kT, tail)
    i = int(np.argmin(w))
    r2 = np.linspace(p["r_b"] + 0.05, TW, 4001)
    w2 = pmf(r2, p, kT, tail)
    j = int(np.argmax(w2))
    w0 = float(pmf(TW, p, kT, tail)[0])
    return (float(r[i]), float(w[i]) / kT), (float(r2[j]), float(w2[j]) / kT), (float(w2[j]) - w0) / kT


def association_constant(p, kT=1.0, r_c=None, tail="Shifted"):
    """K = 2 pi int_0^{R_c} r^2 exp(-w/kT) dr in sigma^3 (R_c: the PMF
    barrier top unless given)."""
    if r_c is None:
        r_c = extrema(p, kT, tail)[1][0]
    n = 8000
    r = np.linspace(0.5 * p["r_b"], r_c, n + 1)
    f = r * r * np.exp(-pmf(r, p, kT, tail) / kT)
    weights = np.ones(n + 1)
    weights[1:-1:2], weights[2:-1:2] = 4.0, 2.0
    return 2.0 * math.pi * (r[1] - r[0]) / 3.0 * float((weights * f).sum())


def solve(well, barrier, kT=1.0, geometry=None, tail="Shifted", start=None):
    """eps_b and u_h (epsilon) of the PMF well w_1 = `well` kT and the
    barrier dW = `barrier` kT at k_B T = kT (Newton on the two targets;
    eps_b sets the well, u_h the barrier, nearly independently)."""
    p = dict(GEOMETRY if geometry is None else geometry)
    p["eps_b"], p["u_h"] = start or (abs(well) + 6.24, barrier - 7.09)
    for _ in range(30):
        def miss(q):
            (_, w1), _, dw = extrema(q, kT, tail)
            return np.array([w1 - well, dw - barrier])
        f = miss(p)
        if np.abs(f).max() < 1e-6:
            break
        jac = np.empty((2, 2))
        for k, key in enumerate(["eps_b", "u_h"]):
            q = dict(p)
            q[key] += 1e-5
            jac[:, k] = (miss(q) - f) / 1e-5
        step = np.linalg.solve(jac, -f)
        p["eps_b"] += float(step[0])
        p["u_h"] += float(step[1])
    check(p, tail)
    return p


def solve_k(k_target, barrier, kT=1.0, geometry=None, tail="Shifted", start=None):
    """eps_b and u_h of the association constant K = `k_target` sigma^3
    (R < r_bar) and the PMF barrier dW = `barrier` kT at k_B T = kT:
    Newton on (ln K - ln K_target, dW - dW_target). eps_b sets K (ln K
    rises by about 0.93 per epsilon of eps_b), u_h the barrier (dW ~ u_h
    + 7.09), nearly independently."""
    p = dict(GEOMETRY if geometry is None else geometry)
    p["eps_b"], p["u_h"] = start or (9.2444 + math.log(k_target / 2.692) / 0.93, barrier - 7.09)

    def miss(q):
        (_, _), (r_bar, _), dw = extrema(q, kT, tail)
        return np.array([math.log(association_constant(q, kT, r_bar, tail) / k_target), dw - barrier])

    for _ in range(40):
        f = miss(p)
        if np.abs(f).max() < 1e-9:
            break
        jac = np.empty((2, 2))
        for k, key in enumerate(["eps_b", "u_h"]):
            q = dict(p)
            q[key] += 1e-6
            jac[:, k] = (miss(q) - f) / 1e-6
        step = np.linalg.solve(jac, -f)
        p["eps_b"] += float(step[0])
        p["u_h"] += float(step[1])
    else:
        raise SystemExit(f"solve_k: no convergence for K = {k_target}, dW = {barrier} (miss {f})")
    check(p, tail)
    return p


# --- the models ---

#: The tail the constant-K families are solved for by default: the
#: shifted-force core, whose force is continuous at the cut-off (molecular
#: dynamics). `family --tail Shifted` solves the same family for Thijs's
#: shifted core; a model's K and dW hold only for the tail it was solved
#: for.
FAMILY_TAIL = "ShiftedForce"
#: The barriers of the K = 5 family (Stage 1, task 1.2).
FAMILY_BARRIERS = [6.5, 7.0, 8.0, 9.0, 10.0]
FAMILY_COLUMNS = ["K_target", "DW_target", "tail", "eps_b", "u_h", "alpha_1", "alpha_2", "r1", "w1_kT",
                  "r_bar", "w_bar_kT", "K", "dW_kT", "r_b", "r_h", "theta_max_deg", "dtheta_deg"]


def family_dir(k):
    return MODELS / f"K{k:g}"


def family_name(k, barrier, tail=FAMILY_TAIL):
    suffix = "" if tail == FAMILY_TAIL else f"-{tail}"
    return f"patchy-K{k:g}-DW{barrier:g}{suffix}"


def family_rows(k):
    path = family_dir(k) / "family.csv"
    if not path.exists():
        raise SystemExit(f"{path} is missing: python3 scripts/patchylj_model.py family --K {k:g}")
    with open(path) as f:
        for row in csv.DictReader(f):
            yield {key: (v if key == "tail" else float(v)) for key, v in row.items()}


def family_member(k, barrier, tail=FAMILY_TAIL):
    for row in family_rows(k):
        if math.isclose(row["DW_target"], barrier) and row["tail"] == tail:
            patch = {key: row[key] for key in ("r_b", "r_h", "theta_max_deg", "dtheta_deg", "eps_b", "u_h")}
            m = model_dict(patch, family_name(k, barrier, tail),
                           f"constant-K family K = {k:g} sigma^3, dW = {barrier:g} kT ({tail} core)",
                           barrier=barrier, tail=tail, family=f"K{k:g}")
            m["K_target"] = k
            return m
    raise SystemExit(f"no member dW = {barrier:g} ({tail}) of the family K = {k:g} in {family_dir(k)}/family.csv")


def family_specs(k, barriers=None, tail=FAMILY_TAIL):
    """The specs of the members of family K (all barriers of its table
    unless `barriers`)."""
    have = sorted({row["DW_target"] for row in family_rows(k) if row["tail"] == tail})
    use = have if barriers is None else [b for b in barriers if any(math.isclose(b, h) for h in have)]
    suffix = "" if tail == FAMILY_TAIL else f",TAIL={tail}"
    return [f"{PREFIX}K={k:g},DW={b:g}{suffix}" for b in use]


def plot_family(k, tail=FAMILY_TAIL, kT=1.0):
    """models/patchy_lj/K<k>/pmf.png: the facing energy Ub and the PMF of
    every member (needs matplotlib)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    rows_ = [r for r in family_rows(k) if r["tail"] == tail]
    r = np.linspace(0.5, 1.8, 2601)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2), constrained_layout=True)
    colors = plt.cm.viridis(np.linspace(0.0, 0.85, len(rows_)))
    for row, color in zip(rows_, colors):
        p = {key: row[key] for key in ("r_b", "r_h", "theta_max_deg", "dtheta_deg", "eps_b", "u_h")}
        label = f"dW = {row['DW_target']:g} kT"
        axes[0].plot(r, bond(r, p, tail), color=color, label=label)
        axes[1].plot(r, pmf(r, p, kT, tail) / kT, color=color, label=label)
    axes[0].plot(r, core(r, tail), "k--", lw=1, label="U_0 (core)")
    axes[1].plot(r, core(r, tail) / kT, "k--", lw=1, label="U_0 / kT")
    axes[0].set(xlabel="r / sigma", ylabel="U_b / epsilon (facing patches)", ylim=(-11, 6),
                title=f"Facing pair energy, K = {k:g} sigma^3 family ({tail})")
    axes[1].set(xlabel="r / sigma", ylabel="w(r) / k_B T", ylim=(-4.5, 11),
                title=f"PMF at k_B T = {kT:g} epsilon")
    for ax in axes:
        ax.axhline(0, color="grey", lw=0.5)
        ax.legend(fontsize=8)
    out = family_dir(k) / "pmf.png"
    fig.savefig(out, dpi=150)
    print(f"wrote {out}")


def write_family(k, barriers, tails, kT=1.0, geometry=None):
    """Solve the family K = k for every barrier and tail and write
    models/patchy_lj/K<k>/family.csv (never over an existing file)."""
    out = family_dir(k)
    path = out / "family.csv"
    if path.exists():
        raise SystemExit(f"{path} exists: the family is fixed once written (remove it by hand to re-solve)")
    out.mkdir(parents=True, exist_ok=True)
    rows_out, start = [], None
    for tail in tails:
        for b in barriers:
            p = solve_k(k, b, kT, geometry, tail, start)
            start = (p["eps_b"], p["u_h"] + 1.0)
            (r1, w1), (r_bar, w_bar), dw = extrema(p, kT, tail)
            a1, a2 = alphas(p, tail)
            row = {"K_target": k, "DW_target": b, "tail": tail, "eps_b": p["eps_b"], "u_h": p["u_h"],
                   "alpha_1": a1, "alpha_2": a2, "r1": r1, "w1_kT": w1, "r_bar": r_bar, "w_bar_kT": w_bar,
                   "K": association_constant(p, kT, r_bar, tail), "dW_kT": dw,
                   **{key: p[key] for key in ("r_b", "r_h", "theta_max_deg", "dtheta_deg")}}
            rows_out.append(row)
            print(f"  {tail:12s} dW = {b:5g}: eps_b = {p['eps_b']:.6f}, u_h = {p['u_h']:.6f}, "
                  f"K = {row['K']:.6f}, dW = {dw:.6f}, w_1 = {w1:.4f}, r_bar = {r_bar:.4f}, alphas {a1:.2f} {a2:.2f}")
        start = None
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=FAMILY_COLUMNS)
        w.writeheader()
        for row in rows_out:
            w.writerow({key: (f"{v:.10g}" if isinstance(v, float) else v) for key, v in row.items()})
    print(f"wrote {path}")
    return rows_out



def rows():
    """Table 2 of the note as dicts of floats."""
    with open(TABLE) as f:
        for row in csv.DictReader(f):
            yield {k: float(v) for k, v in row.items()}


def model_name(well, barrier):
    return f"patchy-W{abs(well):g}-DW{barrier:g}"


def model_dict(patch, name, source, patch_model=None, temperature=EPSILON_K, well=None, barrier=None,
               tail="Shifted", family=None):
    kT = float(temperature) / EPSILON_K
    (r1, w1), (r_bar, w_bar), dw = extrema(patch, kT, tail)
    a1, a2 = alphas(patch, tail)
    return {
        "name": name,
        "kind": "patchy",
        "potential": "PatchyLJ",
        "source": source,
        "patch_model": patch_model,
        "W1": well,
        "DW": barrier,
        "bond_cutoff_sigma": round(r_bar, 4),
        "temperature_K": float(temperature),
        "T_star": kT,
        "patch": dict(patch),
        "tail": tail,
        "family": family,
        "observables": {"K": association_constant(patch, kT, r_bar, tail), "w1_kT": w1, "r1": r1, "dW_kT": dw,
                        "r_bar": r_bar, "w_bar_kT": w_bar, "alpha_1": a1, "alpha_2": a2},
        "axis_minimum": [patch["r_b"], -patch["eps_b"]],
        "axis_maximum": [patch["r_h"], patch["u_h"]],
    }


def tabulated(well, barrier):
    for row in rows():
        if math.isclose(row["W1"], well) and math.isclose(row["DW"], barrier):
            patch = dict(GEOMETRY, eps_b=row["eps_b"], u_h=row["u_h"])
            m = model_dict(patch, model_name(well, barrier), f"Table 2 single-bond model W1 = {well:g}, DW = {barrier:g}",
                           f"W1={well:g},DW={barrier:g}", well=well, barrier=barrier)
            m["bond_cutoff_sigma"] = row["r_bar"]  # the PatchModel's bond criterion in mc
            return m
    raise SystemExit(f"no PatchyLJ model W1 = {well:g}, DW = {barrier:g}: W1 = -2, -3, -4, -10 and DW = 6.5, 7, 8, 9")


def load(spec):
    spec = str(spec).strip()
    body = spec[len(PREFIX):] if spec.startswith(PREFIX) else spec
    if body.upper().startswith("K="):
        want = {k.strip().upper(): v.strip() for k, v in (item.split("=") for item in body.split(","))}
        tail = want.get("TAIL", FAMILY_TAIL)
        tail = next((t for t in TAILS if t.lower() == tail.lower()), tail)
        return family_member(float(want["K"]), float(want["DW"]), tail)
    if body.startswith("patchy-K"):
        rest = body[8:]
        tail = FAMILY_TAIL
        for t in TAILS:
            if rest.endswith("-" + t):
                rest, tail = rest[: -len(t) - 1], t
        k, barrier = rest.split("-DW")
        return family_member(float(k), float(barrier), tail)
    if body.upper().startswith("W1="):
        want = {k.strip().upper(): float(v) for k, v in (item.split("=") for item in body.split(","))}
        return tabulated(want["W1"], want["DW"])
    if body.startswith("patchy-W"):
        well, barrier = body[8:].split("-DW")
        return tabulated(-float(well), float(barrier))
    if Path(spec).exists():
        return json.loads(Path(spec).read_text())
    raise SystemExit(f"unknown PatchyLJ model {spec!r}: patchy:W1=<w_1>,DW=<dW>, patchy:K=<K>,DW=<dW>[,TAIL=<tail>] "
                     "or a model file")


def all_models():
    return [tabulated(w, b) for w in WELLS for b in BARRIERS]


# --- the inputs ---


def tau_fs():
    amu, kb = 1.66053906660e-27, 1.380649e-23
    return SIGMA_A * 1e-10 * math.sqrt(MASS_AMU * amu / (EPSILON_K * kb)) * 1e15


def model_tail(model, tail=None):
    """The core tail of the inputs of `model`: `tail` if given, else the
    tail the model was solved for (Shifted for Table 2)."""
    if tail is not None and model.get("tail") and tail != model["tail"]:
        raise SystemExit(f"model {model['name']} was solved for the tail {model['tail']}, not {tail}: "
                         "its K and dW hold for that tail only")
    return tail or model.get("tail", "Shifted")


def is_patchy(model):
    """Whether `model` is a PatchyLJ model of this script (every model is)."""
    return model.get("kind") == "patchy"


def potential_name(model):
    """The pair potential of `model`."""
    return "PatchyLJ"


def physical(model, tail=None, cutoff_sigma=CUTOFF_SIGMA):
    """The ForceField and Monomer blocks of an input in Angstrom and Kelvin
    (the Monomer block empty: the default moment of inertia
    INERTIA_AMU_A2)."""
    tail = model_tail(model, tail)
    params = {"Sigma": SIGMA_A, "Epsilon": EPSILON_K, "Cutoff": round(cutoff_sigma * SIGMA_A, 9)}
    ff = {"Potential": "PatchyLJ", "Tail": tail}
    if model.get("patch_model"):
        ff["PatchModel"] = model["patch_model"]
    else:  # a solved or hand-made model: its parameters
        p = model["patch"]
        params.update(BondEpsilon=round(p["eps_b"] * EPSILON_K, 6), BondDistance=round(p["r_b"] * SIGMA_A, 9),
                      BarrierDistance=round(p["r_h"] * SIGMA_A, 9), BarrierEnergy=round(p["u_h"] * EPSILON_K, 6),
                      PatchAngle=p["theta_max_deg"], PatchWidth=p["dtheta_deg"],
                      BondCutoff=round(model["bond_cutoff_sigma"] * SIGMA_A, 9))
    ff["Parameters"] = params
    return {
        "ForceField": ff,
        "Monomer": {},
        "Mass": MASS_AMU,
        "TemperatureK": round(model["temperature_K"], 6),
        "BondCutoffA": round(model["bond_cutoff_sigma"] * SIGMA_A, 6),
    }


def box_edge(n, rho):
    return round((n / rho) ** (1 / 3) * SIGMA_A, 6)


def default_dt(model):
    return DEFAULT_DT_FS


def component(model, n, tail, name="N"):
    p = physical(model, tail)
    return {"Name": name, "Mass": p["Mass"], "CreateNumberOfMolecules": n, "Monomer": p["Monomer"],
            "ForceField": p["ForceField"]}


def add_transport(d, dt, sample):
    every = max(1, round(2.0 / dt))  # every 2 fs
    d["Sampling"].update(
        Diffusion={"Frequency": sample, "OrderNBlocks": 5, "OrderNBlockElements": 10},
        VelocityAutocorrelation={"Frequency": every, "MaxLag": 5000, "OriginInterval": 50},
        Viscosity={"Frequency": every, "OrderNBlocks": 5, "OrderNBlockElements": 10},
        ThermalConductivity={"Frequency": every, "OrderNBlocks": 5, "OrderNBlockElements": 10},
    )


def md_input(model, n=256, rho=0.4, temperature=None, dt_fs=None, nvt_ps=100.0, nve_ps=1000.0,
             tail=None, seed=None, clusters=True, transport=False, stress=False,
             restart=None, name="N", ensemble="NVE", thermostat_fs=100.0):
    """Molecular dynamics of `model`: `nvt_ps` of SVR (NVT) equilibration,
    then `nve_ps` of production in `ensemble` (NVE, or NVT with the same
    thermostat)."""
    p = physical(model, tail)
    temperature = p["TemperatureK"] if temperature is None else temperature
    dt = dt_fs or default_dt(model)
    nvt, prod = max(0, round(nvt_ps * 1000 / dt)), max(1, round(nve_ps * 1000 / dt))
    sample = max(1, round(10.0 / dt))  # every 10 fs
    md = {"TimeStep": dt}
    if ensemble == "NVT":  # the thermostat in every cycle, equilibration included
        md["Thermostat"] = {"TimeConstant": thermostat_fs}
    elif nvt:
        md["EquilibrationThermostat"] = {"TimeConstant": thermostat_fs}
    d = {
        "SimulationType": "MolecularDynamics",
        "Description": (
            f"{potential_name(model)} monomers, model {model['name']} ({model['source']}): {n} monomers at rho* = {rho}, "
            f"T = {temperature} K; {nvt_ps} ps of SVR (NVT) equilibration, then {nve_ps} ps of {ensemble}, "
            f"dt = {dt} fs (dt* = {dt / tau_fs():.3g})"
        ),
        "Ensemble": ensemble,
        "ExternalTemperature": temperature,
        "NumberOfEquilibrationCycles": nvt,
        "NumberOfCycles": prod,
        "MolecularDynamics": md,
        "Output": {
            "PrintFrequency": max(1, prod // 20),
            "EquilibrationSamples": {"Frequency": sample},
            "ProductionSamples": {"Frequency": sample},
        },
        "Sampling": {"Averages": {"Frequency": sample}},
        "Systems": [{"BoxLengths": [box_edge(n, rho)] * 3}],
        "Components": [component(model, n, tail, name)],
    }
    if seed is not None:
        d["RandomSeed"] = seed
    if restart:
        d["RestartFile"] = restart
    if clusters:
        d["Sampling"]["Clusters"] = {
            "Frequency": sample,
            "BondCutoff": p["BondCutoffA"],
            "Lifetime": True,
            "FractionCorrelation": True,
        }
    if transport:
        add_transport(d, dt, sample)
    if stress:
        d["Sampling"]["StressTensor"] = {"Frequency": max(1, round(10.0 / dt))}
    return d


def mc_input(model, n=256, rho=0.4, cycles=20000, eq_cycles=10000, temperature=None, seed=None,
             sample_every=10, bonded_radius=None, avbmc=0.25, tail=None, clusters=True):
    """NVT Monte Carlo of `model`: translations, axis rotations,
    reorientations and the AVBMC moves (weights `avbmc`, 0 for none) that
    make and break the bonds in R < R_c."""
    p = physical(model, tail)
    temperature = p["TemperatureK"] if temperature is None else temperature
    system = {
        "BoxLengths": [box_edge(n, rho)] * 3,
        "Translation": {"Probability": 1.0, "MaximumDisplacement": 0.5},
        "Rotation": {"Probability": 1.0, "MaximumAngle": 0.5},
        "Reorientation": {"Probability": 0.25},
    }
    if avbmc:
        system["AVBMC"] = {"InProbability": avbmc, "OutProbability": avbmc,
                           "BondedRadius": bonded_radius or p["BondCutoffA"], "Concentration": 100.0}
    d = {
        "SimulationType": "MonteCarlo",
        "Description": f"{potential_name(model)} monomers, model {model['name']} ({model['source']}): NVT Monte Carlo with AVBMC "
                       f"of {n} molecules at rho* = {rho}, T = {temperature} K",
        "Ensemble": "NVT",
        "ExternalTemperature": temperature,
        "NumberOfCycles": int(cycles),
        "NumberOfEquilibrationCycles": int(eq_cycles),
        "Output": {
            "PrintFrequency": max(1, int(cycles) // 10),
            "EquilibrationSamples": {"Frequency": sample_every},
            "ProductionSamples": {"Frequency": sample_every},
        },
        "Sampling": {"Averages": {"Frequency": sample_every}},
        "Systems": [system],
        "Components": [component(model, n, tail)],
    }
    if seed is not None:
        d["RandomSeed"] = seed
    if clusters:
        d["Sampling"]["Clusters"] = {"Frequency": sample_every, "BondCutoff": p["BondCutoffA"]}
    return d


def describe(model):
    p = physical(model)
    pt, ob = model["patch"], model["observables"]
    lines = [
        f"{model['name']}: {model['source']}",
        f"  PatchModel {model.get('patch_model') or '(parameters)'}; eps_b = {pt['eps_b']:.6g} eps, "
        f"u_h = {pt['u_h']:.6g} eps, r_b = {pt['r_b']:g} sigma, r_h = {pt['r_h']:g} sigma, "
        f"theta_max = {pt['theta_max_deg']:g} deg, dtheta = {pt['dtheta_deg']:g} deg",
        f"  alpha_1 = {ob['alpha_1']:.3f}, alpha_2 = {ob['alpha_2']:.3f} (monotonic below {ALPHA_MAX:g})",
        f"  PMF at T* = {model['T_star']:.6g}: w_1 = {ob['w1_kT']:.4f} kT at {ob['r1']:.4f} sigma; "
        f"barrier top {ob['w_bar_kT']:.4f} kT at r_bar = {ob['r_bar']:.4f} sigma; dW = {ob['dW_kT']:.4f} kT",
        f"  K = {ob['K']:.6g} sigma^3 (rho_D / rho_M^2, R < r_bar)",
        f"  R_c = {model['bond_cutoff_sigma']:g} sigma = {p['BondCutoffA']} A, I = {INERTIA_AMU_A2:.6g} amu A^2",
        f"  T = {p['TemperatureK']} K, tau = {tau_fs():.2f} fs",
        "  ForceField: " + json.dumps(p["ForceField"]),
    ]
    return "\n".join(lines)


PILOT = {"n": 128, "nvt_ps": 10.0, "nve_ps": 20.0, "mc_cycles": 2000, "mc_eq_cycles": 2000}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="command", required=True)
    ls = sub.add_parser("list")
    ls.add_argument("--W1", type=float)
    ls.add_argument("--DW", type=float)
    sh = sub.add_parser("show")
    sh.add_argument("model")
    sh.add_argument("--kT", type=float, default=1.0)
    pm = sub.add_parser("pmf")
    pm.add_argument("model")
    pm.add_argument("--kT", type=float, default=1.0)
    pm.add_argument("--out")
    so = sub.add_parser("solve")
    target = so.add_mutually_exclusive_group(required=True)
    target.add_argument("--W1", type=float, help="the PMF well w_1 / kT (Thijs's targets)")
    target.add_argument("--K", type=float, help="the association constant K / sigma^3 (constant-K families)")
    so.add_argument("--DW", type=float, required=True)
    so.add_argument("--kT", type=float, default=1.0)
    so.add_argument("--tail", default="Shifted", choices=list(TAILS))
    so.add_argument("--rb", type=float, default=GEOMETRY["r_b"])
    so.add_argument("--rh", type=float, default=GEOMETRY["r_h"])
    so.add_argument("--theta", type=float, default=GEOMETRY["theta_max_deg"])
    so.add_argument("--dtheta", type=float, default=GEOMETRY["dtheta_deg"])
    so.add_argument("--out")
    fa = sub.add_parser("family")
    fa.add_argument("--K", type=float, default=5.0)
    fa.add_argument("--DW", type=float, nargs="+", default=FAMILY_BARRIERS)
    fa.add_argument("--tails", nargs="+", default=[FAMILY_TAIL, "Shifted"], choices=list(TAILS))
    fa.add_argument("--kT", type=float, default=1.0)
    fa.add_argument("--plot-only", action="store_true", help="only redraw pmf.png of the existing family")
    sv = sub.add_parser("save")
    sv.add_argument("model")
    sv.add_argument("out")
    sv.add_argument("--tail", default=None, choices=list(TAILS))
    ip = sub.add_parser("input")
    ip.add_argument("model")
    ip.add_argument("out")
    ip.add_argument("--method", default="md", choices=["md", "nvt-md", "mc"])
    ip.add_argument("--n", type=int)
    ip.add_argument("--rho", type=float, default=0.4)
    ip.add_argument("--temperature-K", type=float)
    ip.add_argument("--dt-fs", type=float)
    ip.add_argument("--nvt-ps", type=float)
    ip.add_argument("--nve-ps", type=float)
    ip.add_argument("--mc-cycles", type=int)
    ip.add_argument("--mc-eq-cycles", type=int)
    ip.add_argument("--tail", default=None, choices=list(TAILS))
    ip.add_argument("--seed", type=int)
    ip.add_argument("--no-clusters", action="store_true")
    ip.add_argument("--transport", action="store_true")
    ip.add_argument("--stress", action="store_true")
    ip.add_argument("--restart")
    ip.add_argument("--pilot", action="store_true", help="a small, short run: " + json.dumps(PILOT))
    a = ap.parse_args(argv)
    if a.command == "list":
        print(f"{'model':16s} {'W1':>6s} {'DW':>5s} {'eps_b':>8s} {'u_h':>8s} {'r_bar':>7s} {'K (sigma^3)':>12s}")
        for row in rows():
            if (a.W1 is not None and row["W1"] != a.W1) or (a.DW is not None and row["DW"] != a.DW):
                continue
            k = association_constant(dict(GEOMETRY, eps_b=row["eps_b"], u_h=row["u_h"]), 1.0, row["r_bar"])
            print(f"{model_name(row['W1'], row['DW']):16s} {row['W1']:6g} {row['DW']:5g} {row['eps_b']:8.4f} "
                  f"{row['u_h']:8.4f} {row['r_bar']:7.4f} {k:12.5g}")
    elif a.command == "show":
        m = load(a.model)
        if a.kT != 1.0:
            m = model_dict(m["patch"], m["name"], m["source"], m.get("patch_model"), a.kT * EPSILON_K,
                           m.get("W1"), m.get("DW"))
        print(describe(m))
    elif a.command == "pmf":
        m = load(a.model)
        r = np.round(np.arange(0.5, 2.5001, 0.0025), 6)
        w = pmf(r, m["patch"], a.kT)
        u = facing(r, m["patch"])
        lines = ["r_sigma,U_facing_eps,w_kT"] + [f"{x:.4f},{y:.8g},{z / a.kT:.8g}" for x, y, z in zip(r, u, w)]
        if a.out:
            Path(a.out).write_text("\n".join(lines) + "\n")
            print(f"wrote {a.out}")
        else:
            print("\n".join(lines))
    elif a.command == "solve":
        geometry = {"r_b": a.rb, "r_h": a.rh, "theta_max_deg": a.theta, "dtheta_deg": a.dtheta}
        if a.K is not None:
            patch = solve_k(a.K, a.DW, a.kT, geometry, a.tail)
            m = model_dict(patch, f"patchy-K{a.K:g}-DW{a.DW:g}-solved",
                           f"solved for K = {a.K:g} sigma^3, DW = {a.DW:g} kT at kT = {a.kT:g} epsilon ({a.tail} core)",
                           temperature=a.kT * EPSILON_K, barrier=a.DW, tail=a.tail)
        else:
            patch = solve(a.W1, a.DW, a.kT, geometry, a.tail)
            m = model_dict(patch, f"patchy-W{abs(a.W1):g}-DW{a.DW:g}-solved",
                           f"solved for W1 = {a.W1:g}, DW = {a.DW:g} kT at kT = {a.kT:g} epsilon ({a.tail} core)",
                           temperature=a.kT * EPSILON_K, well=a.W1, barrier=a.DW, tail=a.tail)
        print(describe(m))
        if a.out:
            Path(a.out).write_text(json.dumps(m, indent=2) + "\n")
            print(f"wrote {a.out}")
    elif a.command == "family":
        if not a.plot_only:
            write_family(a.K, a.DW, a.tails, a.kT)
        plot_family(a.K, a.tails[0], a.kT)
    elif a.command == "save":
        m = load(a.model)
        m["input_blocks"] = physical(m, a.tail)
        Path(a.out).write_text(json.dumps(m, indent=2) + "\n")
        print(f"wrote {a.out}")
    elif a.command == "input":
        m = load(a.model)
        size = PILOT if a.pilot else {"n": 256, "nvt_ps": 100.0, "nve_ps": 1000.0, "mc_cycles": 20000,
                                      "mc_eq_cycles": 10000}
        pick = lambda value, key: size[key] if value is None else value  # noqa: E731
        n = pick(a.n, "n")
        if a.method == "mc":
            d = mc_input(m, n, a.rho, pick(a.mc_cycles, "mc_cycles"), pick(a.mc_eq_cycles, "mc_eq_cycles"),
                         a.temperature_K, a.seed, tail=a.tail, clusters=not a.no_clusters)
        else:
            d = md_input(
                m, n, a.rho, a.temperature_K, a.dt_fs, pick(a.nvt_ps, "nvt_ps"), pick(a.nve_ps, "nve_ps"),
                a.tail, a.seed, not a.no_clusters, a.transport, a.stress, a.restart,
                ensemble="NVT" if a.method == "nvt-md" else "NVE",
            )
        if a.pilot:
            d["Description"] = "PILOT (a check, not a result): " + d["Description"]
        Path(a.out).write_text(json.dumps(d, indent=2) + "\n")
        print(f"wrote {a.out}")


if __name__ == "__main__":
    main()
