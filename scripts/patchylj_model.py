#!/usr/bin/env python3
"""PatchyLJ models for `mc`: the 190 toy models of the patchy
controlled-barrier table (models/patchy_lj/), converted to the input
blocks of a run and to ready inputs, with the same interface as
scripts/kickanchored_model.py (`load`, `physical`, `md_input`,
`mc_input`): NVT -> NVE molecular dynamics, NVT molecular dynamics, or
NVT Monte Carlo with AVBMC.

The PatchyLJ pair energy of two rods (centres c_i, c_j, orientations e_i,
e_j, R = c_j - c_i, r = |R|, c_i = e_i . R/r, c_j = -e_j . R/r) is

    U = U0(r) + g(c_i) g(c_j) B(r) [Ub(r) - U0(r)]

with U0 the Lennard-Jones core (sigma, epsilon; the tail acts on U0
only), Ub the bond Lennard-Jones (sigma_b = r_b / 2^(1/6), eps_b), B(r) =
1 - S((r - r_b) / w_b) the radial switch and g(c) = S((c - c_out) / (c_in
- c_out)) the patch switch between the cosines of theta_max + dtheta and
theta_max - dtheta; S is the smootherstep x^3 (10 - 15 x + 6 x^2). The
patches face when e_i points to j and e_j to i (as the anchors of the
KickAnchored rods).

A model is given as one of

    patchy:D=4,B=3             a toy of the table (D = 1, 1.5, ... 10; B = 1, 2, ... 10),
    patchy-D4-B3               its name
    path/to/model.json         a model file this script wrote (`save`)

The table was solved so that each toy has the association constant K of
the KickAnchored toy of the same D (models/patchy_lj/patchy_K_barrier.html)
and the barrier of the PMF in k_B T* of B (dW: W at the barrier top r_top
less W at the outer Lennard-Jones contact): theta_max = 25 deg, dtheta =
8 deg, r_b = 0.85 sigma for every toy; eps_b and w_b set K and dW. The
bond criterion is R < R_c = r_top (0.885 ... 0.997 sigma), the PMF
barrier top of the toy.

Units: sigma = 3.727 A, eps/k_B = 262.17 K and m = 46.0055 amu (as the
KickAnchored models), so tau = 1712.2 fs; the toys are designed at k_B T*
= eps (262.17 K). The rods have half length l = 0.25 sigma.

Commands:

    list   [--D 4] [--B 3]                       the toy table
    show   MODEL                                  parameters, the facing extrema, tau
    save   MODEL OUT.json                         the model file (input blocks included)
    input  MODEL OUT.json [options]               a ready input (options of kickanchored_model.py input)
"""

import argparse
import csv
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MODELS = ROOT / "models" / "patchy_lj"
TABLE = MODELS / "toy_patchyLJ_controlled_barrier_D1-10_B1-10.csv"

SIGMA_A = 3.727
EPSILON_K = 262.17
MASS_AMU = 46.0055
HALF_LENGTH_SIGMA = 0.25
TW = 2.0 ** (1.0 / 6.0)
TOY_DEPTHS = [1.0 + 0.5 * k for k in range(19)]
TOY_BARRIERS = [float(b) for b in range(1, 11)]
PREFIX = "patchy:"


def is_spec(spec):
    """Whether `spec` names a PatchyLJ model of this script."""
    s = str(spec).strip()
    return s.startswith(PREFIX) or s.startswith("patchy-D")


# --- the table ---


def rows():
    """The rows of the table as dicts of floats."""
    with open(TABLE) as f:
        for row in csv.DictReader(f):
            yield {k: float(v) for k, v in row.items()}


def toy_name(depth, barrier):
    return f"patchy-D{depth:g}-B{barrier:g}"


# --- the pair energy (reduced units), for `show` and the integrals ---


def smootherstep(x):
    x = min(max(x, 0.0), 1.0)
    return x * x * x * (10.0 - 15.0 * x + 6.0 * x * x)


def lj(r, sigma=1.0, eps=1.0):
    x = (sigma / r) ** 6
    return 4.0 * eps * (x * x - x)


def facing(model, r):
    """The pair energy of facing patches (c_i = c_j = 1) at the centre
    distance r, plain LJ core (no tail): the on-axis profile."""
    p = model["patch"]
    b = 1.0 - smootherstep((r - p["r_b"]) / p["w_b"])
    u0 = lj(r)
    ub = lj(r, p["r_b"] / TW, p["eps_b"])
    return u0 + b * (ub - u0)


def extrema(model):
    """The facing minimum (at r_b, -eps_b) and the maximum beyond it."""
    p = model["patch"]
    lo, hi = p["r_b"], p["r_b"] + p["w_b"] + 0.3
    rs = [lo + (hi - lo) * k / 4000 for k in range(4001)]
    us = [facing(model, r) for r in rs]
    peaks = [j for j in range(1, len(us) - 1) if us[j] >= us[j - 1] and us[j] >= us[j + 1]]
    top = (rs[peaks[0]], us[peaks[0]]) if peaks else None
    return (p["r_b"], facing(model, p["r_b"])), top


def model_dict(row, temperature=EPSILON_K, name=None):
    d, b = row["D"], row["B"]
    m = {
        "name": name or toy_name(d, b),
        "kind": "patchy",
        "potential": "PatchyLJ",
        "source": f"patchy controlled-barrier table D = {d:g}, B = {b:g}",
        "patch_model": f"D={d:g},B={b:g}",
        "axis_model": None,
        "D": d,
        "B": b,
        "d_sigma": 0.0,
        "patch_offset_sigma": row["r_b"] / 2.0,
        "bond_cutoff_sigma": row["toy_r_top"],
        "half_length_sigma": HALF_LENGTH_SIGMA,
        "temperature_K": float(temperature),
        "T_star": float(temperature) / EPSILON_K,
        "patch": {"eps_b": row["eps_b"], "w_b": row["w_b"], "r_b": row["r_b"],
                  "theta_max_deg": row["theta_max_deg"], "dtheta_deg": row["dtheta_deg"]},
        "observables": {
            "K": row["K_sigma3"], "lnK": row["lnK"], "dW_kT": row["dW_kT"],
            "D_pmf": -row["toy_w1"], "B_pmf": row["dW_kT"], "Rb_pmf": row["toy_r1"], "Rh_pmf": row["toy_r_top"],
            "W_top_kT": row["toy_w_top"], "break_barrier_kT": row["toy_break_barrier"],
            "KA_r1": row["KA_r1"], "KA_r_top": row["KA_r_top"], "KA_lnK": row["KA_lnK"],
        },
    }
    low, top = extrema(m)
    m["axis_minimum"] = list(low)
    m["axis_maximum"] = list(top) if top else None
    return m


def toy(depth, barrier):
    for row in rows():
        if row["D"] == depth and row["B"] == barrier:
            return model_dict(row)
    raise SystemExit(f"no PatchyLJ toy D = {depth}, B = {barrier}: D = 1, 1.5, ... 10 and B = 1, 2, ... 10")


def load(spec):
    spec = str(spec).strip()
    body = spec[len(PREFIX):] if spec.startswith(PREFIX) else spec
    if body.startswith("toy:"):
        body = body[4:]
    if body.startswith("D="):
        want = dict(item.strip().split("=") for item in body.split(","))
        return toy(float(want["D"]), float(want["B"]))
    if body.startswith("patchy-D"):
        depth, barrier = body[8:].split("-B")
        return toy(float(depth), float(barrier))
    if Path(spec).exists():
        return json.loads(Path(spec).read_text())
    raise SystemExit(f"unknown PatchyLJ model {spec!r}: patchy:D=<D>,B=<B> or a model file")


def all_toys():
    return [model_dict(row) for row in rows()]


# --- the inputs ---


def tau_fs():
    amu, kb = 1.66053906660e-27, 1.380649e-23
    return SIGMA_A * 1e-10 * math.sqrt(MASS_AMU * amu / (EPSILON_K * kb)) * 1e15


def physical(model, tail="ShiftedForce", cutoff_sigma=2.5):
    """The ForceField and Sites blocks of an input in Angstrom and Kelvin."""
    params = {"Sigma": SIGMA_A, "Epsilon": EPSILON_K, "Cutoff": round(cutoff_sigma * SIGMA_A, 9)}
    ff = {"Potential": "PatchyLJ", "Tail": tail}
    if model.get("patch_model"):
        ff["PatchModel"] = model["patch_model"]
    else:  # a refitted or hand-made model: its parameters
        p = model["patch"]
        params.update(BondEpsilon=round(p["eps_b"] * EPSILON_K, 6), BondDistance=round(p["r_b"] * SIGMA_A, 9),
                      BondWidth=round(p["w_b"] * SIGMA_A, 9), PatchAngle=p["theta_max_deg"],
                      PatchWidth=p["dtheta_deg"], BondCutoff=round(model["bond_cutoff_sigma"] * SIGMA_A, 9))
    ff["Parameters"] = params
    return {
        "ForceField": ff,
        "Sites": {"HalfLength": round(model["half_length_sigma"] * SIGMA_A, 9)},
        "Mass": MASS_AMU,
        "TemperatureK": round(model["temperature_K"], 6),
        "BondCutoffA": round(model["bond_cutoff_sigma"] * SIGMA_A, 6),
    }


def describe(model):
    p = physical(model)
    (rmin, umin), top = model["axis_minimum"], model["axis_maximum"]
    pt = model["patch"]
    lines = [
        f"{model['name']}: {model['source']}",
        f"  PatchModel {model.get('patch_model') or '(parameters)'}; eps_b = {pt['eps_b']:.6g} eps, "
        f"r_b = {pt['r_b']:g} sigma, w_b = {pt['w_b']:.6g} sigma, theta_max = {pt['theta_max_deg']:g} deg, "
        f"dtheta = {pt['dtheta_deg']:g} deg",
        f"  R_c = r_top = {model['bond_cutoff_sigma']:g} sigma = {p['BondCutoffA']} A, "
        f"l = {model['half_length_sigma']} sigma",
        f"  facing minimum {umin:.6g} eps at r = {rmin:.6g} sigma"
        + (f"; maximum {top[1]:.6g} eps at {top[0]:.6g} sigma" if top else "; no maximum beyond it"),
        f"  T = {p['TemperatureK']} K (T* = {model['T_star']:.6g}), tau = {tau_fs():.2f} fs",
        "  ForceField: " + json.dumps(p["ForceField"]),
        "  observables: " + json.dumps(model["observables"]),
    ]
    return "\n".join(lines)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="command", required=True)
    ls = sub.add_parser("list")
    ls.add_argument("--D", type=float)
    ls.add_argument("--B", type=float)
    sh = sub.add_parser("show")
    sh.add_argument("model")
    sv = sub.add_parser("save")
    sv.add_argument("model")
    sv.add_argument("out")
    sv.add_argument("--tail", default="ShiftedForce")
    a = ap.parse_args(argv)
    if a.command == "list":
        print(f"{'model':18s} {'K (sigma^3)':>12s} {'dW (kT)':>8s} {'eps_b':>8s} {'w_b':>7s} {'r_top':>7s}")
        for row in rows():
            if (a.D is not None and row["D"] != a.D) or (a.B is not None and row["B"] != a.B):
                continue
            print(f"{toy_name(row['D'], row['B']):18s} {row['K_sigma3']:12.4g} {row['dW_kT']:8.3f} "
                  f"{row['eps_b']:8.4f} {row['w_b']:7.4f} {row['toy_r_top']:7.4f}")
    elif a.command == "show":
        print(describe(load(a.model)))
    elif a.command == "save":
        m = load(a.model)
        m["input_blocks"] = physical(m, a.tail)
        Path(a.out).write_text(json.dumps(m, indent=2) + "\n")
        print(f"wrote {a.out}")


if __name__ == "__main__":
    import sys

    if len(sys.argv) > 1 and sys.argv[1] == "input":
        sys.path.insert(0, str(Path(__file__).resolve().parent))
        import kickanchored_model as km

        km.main(sys.argv[1:])
    else:
        main()
