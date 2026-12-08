#!/usr/bin/env python3
"""Independent NumPy reference of the KickAnchored pair potential of rigid
two-bead rods with the controlled-barrier axis profile, for
`tests/kick_anchored_reference.rs`.

The pair energy follows the model description (controlled-barrier NO2
potential and its toy models), written here from the formulas, not from
the Rust kernel:

    U(R, s) = u_LJ(R) + w(s),   w(s) = U_axis(s + 2d) - u_LJ(s + 2d)  (s + 2d < 2^(1/6) sigma, else 0)

with R = |c_j - c_i| the centre distance, s = |a_j - a_i| the anchor
distance, a = c + d e, e = (A - B) / 2l. The axis profile U_axis(r), in
reduced units:

- r < r0 = 0.15: the core E0 + A [(r0/r)^p - 1], the C2 continuation of
  the first knot (E0 = U0, p = -r0 U0''/U0' - 1, A = -r0 U0'/p);
- r0 <= r < 2^(1/6): the quintic Hermite spline through the knots
  r_k = 0.15 + 0.01 k (k = 0..96) and the closing knot 2^(1/6) with
  (U, U', U'') = (-1, 0, 72 2^(-1/3)), evaluated here in its Bernstein
  form (the control values c0..c5 of the description), the interval
  found by bisection;
- beyond: plain Lennard-Jones.

The knots are read from models/controlled_barrier/ (NO2_Uaxis_knots.csv
and the toy table, whose own core columns are checked against the
continuation above). The tail is a shifted force on u_LJ(R) at the
cut-off 2.5 sigma (w vanishes long before it).

The bead forces are the derivatives of U with respect to the bead
positions, the anchor a = lambda_A A + lambda_B B with lambda_A = (1 +
d/l)/2: they are computed analytically here and checked against central
differences of the energy before anything is written.

Writes into this folder:

- kick_anchored_models.json: the NO2 model (d = 0.05589 sigma) and the
  toy model D = 4, B = 3 (d = 1e-4 sigma) in Angstrom and Kelvin;
- kick_anchored_pairs.csv: random pairs in every region of the kernel
  (the core, the bond well, the rise or barrier, the outer part of the
  spline, plain LJ, the cut-off tail), their energy and the forces on
  the four beads;
- kick_anchored_systems.json: periodic boxes of rods, some of them
  bonded dimers and some across a box face, with the brute-force energy,
  bead forces and the molecular, Lennard-Jones ("core") and anchor
  ("patch") virials.

Run: python3 reference/kick_anchored_reference.py (NumPy only).
"""

import bisect
import csv
import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
MODELS = os.path.join(HERE, "..", "models", "controlled_barrier")
TW = 2.0 ** (1.0 / 6.0)
SIGMA, EPSILON = 3.727, 262.17  # NO2, Angstrom and Kelvin
MASS, HALF_LENGTH = 46.0055, 0.25 * SIGMA  # amu, Angstrom
CUTOFF = 2.5  # sigma
R0, H, KNOTS = 0.15, 0.01, 97


def u_lj(r):
    x = r ** -6
    return 4.0 * (x * x - x)


def du_lj(r):
    x = r ** -6
    return -24.0 * (2.0 * x * x - x) / r


def no2_knots():
    with open(os.path.join(MODELS, "NO2_Uaxis_knots.csv")) as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == KNOTS
    return [(float(r["U"]), float(r["dU_dr"]), float(r["d2U_dr2"])) for r in rows]


def toy_knots(depth, barrier):
    with open(os.path.join(MODELS, "toy_models_D1-10_B1-10.csv")) as f:
        for row in csv.reader(f):
            if row[0] == "D":
                continue
            x = [float(v) for v in row]
            if x[0] == depth and x[1] == barrier:
                knots = [tuple(x[5 + 3 * k: 8 + 3 * k]) for k in range(KNOTS)]
                return knots, tuple(x[2:5])
    raise KeyError((depth, barrier))


class Axis:
    """U_axis in reduced units with its derivative in r."""

    def __init__(self, knots, core=None):
        closing = (-1.0, 0.0, 72.0 * 2.0 ** (-1.0 / 3.0))
        self.r = [R0 + H * k for k in range(KNOTS)] + [TW]
        self.k = list(knots) + [closing]
        u0, d0, c0 = knots[0]
        self.p = -R0 * c0 / d0 - 1.0
        self.a = -R0 * d0 / self.p
        self.e0 = u0
        assert d0 < 0 and self.p > 0
        if core is not None:  # the table's own core columns
            assert np.allclose(core, (self.e0, self.a, self.p), rtol=1e-9), (core, self.e0, self.a, self.p)

    def __call__(self, r):
        if r >= TW:
            return u_lj(r), du_lj(r)
        if r < R0:
            y = (R0 / r) ** self.p
            return self.e0 + self.a * (y - 1.0), -self.a * self.p * y / r
        i = bisect.bisect_right(self.r, r) - 1
        r_lo, r_hi = self.r[i], self.r[i + 1]
        h = r_hi - r_lo
        (u0, d0, s0), (u1, d1, s1) = self.k[i], self.k[i + 1]
        c = [u0, u0 + h * d0 / 5, u0 + 2 * h * d0 / 5 + h * h * s0 / 20,
             u1 - 2 * h * d1 / 5 + h * h * s1 / 20, u1 - h * d1 / 5, u1]
        t = (r - r_lo) / h
        binom5, binom4 = [1, 5, 10, 10, 5, 1], [1, 4, 6, 4, 1]
        u = sum(binom5[j] * t ** j * (1 - t) ** (5 - j) * c[j] for j in range(6))
        du = 5 * sum(binom4[j] * t ** j * (1 - t) ** (4 - j) * (c[j + 1] - c[j]) for j in range(5))
        return u, du / h


class Model:
    """The pair energy and bead forces of one model in Angstrom and Kelvin."""

    def __init__(self, axis, d):
        self.axis = axis
        self.d = d  # sigma
        self.lam_a = 0.5 * (1 + d * SIGMA / HALF_LENGTH)
        self.u_c, self.du_c = u_lj(CUTOFF), du_lj(CUTOFF)

    def w(self, s):
        """w and dw/ds, reduced."""
        r = s + 2 * self.d
        if r >= TW:
            return 0.0, 0.0
        ua, dua = self.axis(r)
        return ua - u_lj(r), dua - du_lj(r)

    def pair(self, R, s):
        """U and the derivatives dU/dR, dU/ds in Kelvin and Kelvin/Angstrom."""
        Rr, sr = R / SIGMA, s / SIGMA
        if Rr >= CUTOFF:
            return 0.0, 0.0, 0.0
        u = u_lj(Rr) - self.u_c - (Rr - CUTOFF) * self.du_c
        du = du_lj(Rr) - self.du_c
        w, dw = self.w(sr)
        return EPSILON * (u + w), EPSILON * du / SIGMA, EPSILON * dw / SIGMA

    def energy_forces(self, beads_i, beads_j, shift=np.zeros(3)):
        """Energy and forces on (A_i, B_i, A_j, B_j); beads_j shifted by
        `shift` (a box image)."""
        (ai, bi), (aj, bj) = beads_i, (beads_j[0] + shift, beads_j[1] + shift)
        ci, cj = 0.5 * (ai + bi), 0.5 * (aj + bj)
        ei, ej = (ai - bi) / (2 * HALF_LENGTH), (aj - bj) / (2 * HALF_LENGTH)
        d = self.d * SIGMA
        rv = cj - ci
        sv = rv + d * (ej - ei)
        R, s = np.linalg.norm(rv), np.linalg.norm(sv)
        u, du, dw = self.pair(R, s)
        if u == 0.0 and du == 0.0:
            return 0.0, np.zeros((4, 3)), rv, sv, np.zeros(3), np.zeros(3)
        f_c = du * rv / R  # force on centre i
        f_a = dw * sv / s if s > 0 else np.zeros(3)  # force on anchor i
        lam_a, lam_b = self.lam_a, 1 - self.lam_a
        forces = np.array(
            [
                0.5 * f_c + lam_a * f_a,
                0.5 * f_c + lam_b * f_a,
                -(0.5 * f_c + lam_a * f_a),
                -(0.5 * f_c + lam_b * f_a),
            ]
        )
        return u, forces, rv, sv, f_c, f_a


def check_gradient(model, beads_i, beads_j, rng):
    """The forces are minus the gradient: central differences."""
    u, forces = model.energy_forces(beads_i, beads_j)[:2]
    h = 1e-6
    positions = [beads_i[0], beads_i[1], beads_j[0], beads_j[1]]
    scale = np.abs(forces).max() + EPSILON
    for k in range(4):
        for axis in range(3):
            plus = [p.copy() for p in positions]
            minus = [p.copy() for p in positions]
            plus[k][axis] += h
            minus[k][axis] -= h
            up = model.energy_forces((plus[0], plus[1]), (plus[2], plus[3]))[0]
            um = model.energy_forces((minus[0], minus[1]), (minus[2], minus[3]))[0]
            numeric = -(up - um) / (2 * h)
            assert abs(numeric - forces[k][axis]) < 1e-4 * scale, (k, axis, numeric, forces[k][axis])


def random_unit(rng):
    v = rng.normal(size=3)
    return v / np.linalg.norm(v)


def near(direction, spread, rng):
    """A unit vector within about `spread` rad of `direction`."""
    v = direction + spread * rng.normal(size=3)
    return v / np.linalg.norm(v)


def beads(c, e):
    return c + HALF_LENGTH * e, c - HALF_LENGTH * e


# (region, R_lo, R_hi in sigma, the spread of the orientations about
# facing anchors or None for random ones)
REGIONS = {
    "no2": [("core", 0.11, 0.14, 0.01), ("well", 0.56, 0.68, 0.05), ("rise", 0.68, 0.95, 0.3),
            ("outer", 0.95, 1.12, None), ("lj", 1.13, 2.0, None), ("tail", 2.0, 2.5, None)],
    "toy_D4_B3": [("core", 0.11, 0.14, 0.01), ("well", 0.25, 0.55, 0.01), ("rise", 0.55, 0.95, 0.02),
                  ("outer", 0.95, 1.12, None), ("lj", 1.13, 2.0, None), ("tail", 2.0, 2.5, None)],
}

# The on-axis bond minimum (sigma) of each model, for the dimers of the
# boxes.
BOND = {"no2": 0.6104, "toy_D4_B3": 0.36577}


def write_pairs(models, rng):
    header = ["model", "region"]
    for name in ["c_i", "e_i", "c_j", "e_j"]:
        header += [f"{name}_{x}" for x in "xyz"]
    header.append("energy")
    for name in ["f_a_i", "f_b_i", "f_a_j", "f_b_j"]:
        header += [f"{name}_{x}" for x in "xyz"]
    lines = [",".join(header)]
    for name, model in models.items():
        for region, lo, hi, spread in REGIONS[name]:
            for _ in range(80):
                R = SIGMA * rng.uniform(lo, hi)
                direction = random_unit(rng)
                ci = rng.uniform(-10, 10, size=3)
                cj = ci + R * direction
                if spread is None:
                    ei, ej = random_unit(rng), random_unit(rng)
                else:  # anchors about facing
                    ei, ej = near(direction, spread, rng), near(-direction, spread, rng)
                bi, bj = beads(ci, ei), beads(cj, ej)
                check_gradient(model, bi, bj, rng)
                u, forces = model.energy_forces(bi, bj)[:2]
                values = [*ci, *ei, *cj, *ej, u, *forces.ravel()]
                lines.append(",".join([name, region] + [repr(float(v)) for v in values]))
    with open(os.path.join(HERE, "kick_anchored_pairs.csv"), "w") as f:
        f.write("\n".join(lines) + "\n")
    return len(lines) - 1


def system(name, model, n, density, dimers, rng):
    """A periodic box of `n` rods: `dimers` bonded pairs (anchors facing
    at the bond minimum), the rest on a jittered lattice; the box face
    crossed by some."""
    edge = (n / density) ** (1 / 3) * SIGMA
    per = int(np.ceil(n ** (1 / 3)))
    step = edge / per
    sites = [(np.array([i, j, k]) + 0.5) * step for i in range(per) for j in range(per) for k in range(per)]
    rng.shuffle(sites)
    centres, rods = [], []
    spread = 0.03 if name == "no2" else 0.005
    for m in range(n - dimers):
        c = sites[m] + rng.uniform(-0.1, 0.1, size=3) * step
        if m < dimers:  # a bonded pair about this lattice point
            u = random_unit(rng)
            r_bond = SIGMA * BOND[name]
            for sign in (-1, 1):
                centres.append(c + sign * 0.5 * r_bond * u)
                rods.append(2 * HALF_LENGTH * near(-sign * u, spread, rng))
        else:
            centres.append(c)
            rods.append(2 * HALF_LENGTH * random_unit(rng))
    centres = np.array(centres)
    # A few across the faces: shift so that some centres sit next to them.
    centres[: n // 8] += np.array([0.45, -0.45, 0.45]) * step
    centres %= edge
    rods = np.array(rods)
    energy = 0.0
    forces = np.zeros((n, 2, 3))
    virials = {k: np.zeros((3, 3)) for k in ("molecular", "lennard_jones", "anchor")}
    for i in range(n):
        for j in range(i + 1, n):
            r = centres[j] - centres[i]
            shift = -edge * np.round(r / edge)
            if np.linalg.norm(r + shift) >= CUTOFF * SIGMA:
                continue
            bi = beads(centres[i], rods[i] / (2 * HALF_LENGTH))
            bj = beads(centres[j], rods[j] / (2 * HALF_LENGTH))
            u, f, rv, sv, f_c, f_a = model.energy_forces(bi, bj, shift)
            energy += u
            forces[i] += f[:2]
            forces[j] += f[2:]
            on_j = -(f_c + f_a)
            virials["molecular"] += np.outer(rv, on_j)
            virials["lennard_jones"] += np.outer(rv, -f_c)
            virials["anchor"] += np.outer(sv, -f_a)
    return {
        "model": name,
        "box_length": edge,
        "centres": centres.tolist(),
        "rods": rods.tolist(),
        "energy": energy,
        "forces_a": forces[:, 0].tolist(),
        "forces_b": forces[:, 1].tolist(),
        "virials": {k: v.tolist() for k, v in virials.items()},
    }


def main():
    rng = np.random.default_rng(20261208)
    toy, core = toy_knots(4.0, 3.0)
    spec = {
        "no2": ("NO2", Axis(no2_knots()), 0.05589),
        "toy_D4_B3": ("D=4,B=3", Axis(toy, core), 1e-4),
    }
    models = {name: Model(axis, d) for name, (_, axis, d) in spec.items()}
    out = {
        "units": "Angstrom, Kelvin, amu",
        "tail": "ShiftedForce",
        "mass": MASS,
        "half_length": HALF_LENGTH,
        "models": {
            name: {
                "axis_model": axis_model,
                "sigma": SIGMA,
                "epsilon": EPSILON,
                "anchor_offset": d * SIGMA,
                "cutoff": CUTOFF * SIGMA,
            }
            for name, (axis_model, _, d) in spec.items()
        },
    }
    with open(os.path.join(HERE, "kick_anchored_models.json"), "w") as f:
        json.dump(out, f, indent=1)
    count = write_pairs(models, rng)
    systems = [
        system("no2", models["no2"], 64, 0.4, 10, rng),
        system("no2", models["no2"], 125, 0.6, 20, rng),
        system("toy_D4_B3", models["toy_D4_B3"], 64, 0.4, 10, rng),
    ]
    with open(os.path.join(HERE, "kick_anchored_systems.json"), "w") as f:
        json.dump({"systems": systems}, f)
    print(f"{count} pairs, {len(systems)} systems written")


if __name__ == "__main__":
    main()
