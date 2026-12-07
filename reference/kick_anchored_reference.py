#!/usr/bin/env python3
"""Independent NumPy reference of the KickAnchored pair potential of rigid
two-bead rods, for `tests/kick_anchored_reference.rs`.

The pair energy follows the toy model generator
(`KickAnchored_KickQuintic_toy_model_generator_*.html`, its `KA.Uaxis`,
`KA.w` and `KA.U`), written here from the formulas, not from the Rust
kernel:

    U(R, s) = u_LJ(R) + w(s),   w(s) = U_axis(s + 2d) - u_LJ(s + 2d)  (s + 2d < 2^(1/6) sigma, else 0)

with R = |c_j - c_i| the centre distance, s = |a_j - a_i| the anchor
distance, a = c + d e, e = (A - B) / 2l, and the KickQuintic U_axis: the
inner wall -delta + A ((r_b/r)^6 - 1)^2 (A = kappa_b r_b^4 / 18), two
quintics in x = r^2 through (r_b^2, -delta), (r_h^2, E_h), (2^(1/3), -1)
with zero slopes and the end curvatures kappa_b, -kappa_h, kappa_f, plain
LJ beyond 2^(1/6) sigma. The tail is a shifted force on u_LJ(R) at the
cut-off 2.5 sigma (w vanishes long before it).

The bead forces are the derivatives of U with respect to the bead
positions, the anchor a = lambda_A A + lambda_B B with lambda_A = (1 +
d/l)/2: they are computed analytically here and checked against central
differences of the energy before anything is written.

Writes into this folder:

- kick_anchored_models.json: the NO2 baseline and one toy model of the
  generator (T = 1, D = 4, B = 4 seed) in Angstrom and Kelvin;
- kick_anchored_pairs.csv: random pairs in every region of the kernel
  (wall and bond well, barrier, outer well, plain LJ, the cut-off tail),
  their energy and the forces on the four beads;
- kick_anchored_systems.json: periodic boxes of rods, some of them
  bonded dimers and some across a box face, with the brute-force energy,
  bead forces and the molecular, Lennard-Jones ("core") and anchor
  ("patch") virials.

Run: python3 reference/kick_anchored_reference.py (NumPy only).
"""

import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
TW = 2.0 ** (1.0 / 6.0)
SIGMA, EPSILON = 3.727, 262.17  # NO2, Angstrom and Kelvin
MASS, HALF_LENGTH = 46.0055, 0.25 * SIGMA  # amu, Angstrom
CUTOFF = 2.5  # sigma

REDUCED = {
    "no2_baseline": dict(d=0.02858, delta=28.1808, rb=0.64486, rh=0.74486, Eh=-0.7434),
    "toy_T1_D4_B4": dict(
        d=0.00011879494706776528,
        delta=26.644910958747445,
        rb=0.050005291627380835,
        rh=0.765878765415982,
        Eh=2.5019114833062224,
    ),
}


def u_lj(r):
    x = r ** -6
    return 4.0 * (x * x - x)


def du_lj(r):
    x = r ** -6
    return -24.0 * (2.0 * x * x - x) / r


KAPPA_F = 4.0 * (156.0 * TW ** -14 - 42.0 * TW ** -8) / (4.0 * TW * TW)


def quintic(x1, e1, c1, x2, e2, c2):
    """Coefficients (ascending) in t = (x - x1)/(x2 - x1)."""
    length = x2 - x1
    de = e2 - e1
    h1, h2 = 0.5 * c1 * length ** 2, 0.5 * c2 * length ** 2
    return np.array([e1, 0.0, h1, 10 * de - 3 * h1 + h2, -15 * de + 3 * h1 - 2 * h2, 6 * de - h1 + h2])


def eh_min(delta, rb, rh):
    l1, l2 = rh * rh - rb * rb, TW * TW - rh * rh

    def bound(eh):
        kb = 10 * abs(eh + delta) / l1 ** 2
        kh = min(4 / 9 * KAPPA_F, kb)
        q0, q2 = kh * l2 * l2, KAPPA_F * l2 * l2
        return (0.75 * (q0 + q2) - np.sqrt(q0 * q2)) / 15 - 1

    e = bound(0.0)
    if 10 * abs(e + delta) / l1 ** 2 >= 4 / 9 * KAPPA_F:
        return e
    lo, hi = -1.0, 50.0
    for _ in range(200):
        m = 0.5 * (lo + hi)
        if m - bound(m) > 0:
            hi = m
        else:
            lo = m
    return hi


class Axis:
    """U_axis in reduced units with its derivative in r."""

    def __init__(self, delta, rb, rh, Eh, **_):
        assert Eh > eh_min(delta, rb, rh), "E_h below the KickQuintic bound"
        self.x1, self.x2, self.x3 = rb * rb, rh * rh, TW * TW
        l1 = self.x2 - self.x1
        self.kb = 10 * abs(Eh + delta) / l1 ** 2
        self.kh = min(4 / 9 * KAPPA_F, self.kb)
        self.wall = self.kb * self.x1 ** 2 / 18
        self.delta = delta
        self.q1 = np.polynomial.Polynomial(quintic(self.x1, -delta, self.kb, self.x2, Eh, -self.kh))
        self.q2 = np.polynomial.Polynomial(quintic(self.x2, Eh, -self.kh, self.x3, -1.0, KAPPA_F))

    def __call__(self, r):
        x = r * r
        if x >= self.x3:
            return u_lj(r), du_lj(r)
        if x <= self.x1:
            y = (self.x1 / x) ** 3
            return -self.delta + self.wall * (y - 1) ** 2, -12 * self.wall * (y - 1) * y / r
        q, x0, x_end = (self.q1, self.x1, self.x2) if x < self.x2 else (self.q2, self.x2, self.x3)
        t = (x - x0) / (x_end - x0)
        return q(t), q.deriv()(t) * 2 * r / (x_end - x0)


class Model:
    """The pair energy and bead forces of one model in Angstrom and Kelvin."""

    def __init__(self, reduced):
        self.axis = Axis(**reduced)
        self.d = reduced["d"]  # sigma
        self.lam_a = 0.5 * (1 + reduced["d"] * SIGMA / HALF_LENGTH)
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


REGIONS = {
    "no2_baseline": [("wall", 0.55, 0.64, 0.05), ("well", 0.62, 0.70, 0.08), ("barrier", 0.70, 0.80, 0.3),
                     ("outer", 0.80, 1.12, None), ("lj", 1.13, 2.0, None), ("tail", 2.0, 2.5, None)],
    "toy_T1_D4_B4": [("well", 0.30, 0.55, 0.01), ("barrier", 0.55, 0.85, 0.02), ("outer", 0.85, 1.12, None),
                     ("lj", 1.13, 2.0, None), ("tail", 2.0, 2.5, None)],
}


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
    reduced = REDUCED[name]
    centres, rods = [], []
    spread = 0.03 if name == "no2_baseline" else 0.005
    for m in range(n - dimers):
        c = sites[m] + rng.uniform(-0.1, 0.1, size=3) * step
        if m < dimers:  # a bonded pair about this lattice point
            u = random_unit(rng)
            r_bond = SIGMA * max(reduced["rb"], 0.4)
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
    rng = np.random.default_rng(20261207)
    models = {name: Model(p) for name, p in REDUCED.items()}
    out = {
        "units": "Angstrom, Kelvin, amu",
        "tail": "ShiftedForce",
        "mass": MASS,
        "half_length": HALF_LENGTH,
        "models": {
            name: {
                "sigma": SIGMA,
                "epsilon": EPSILON,
                "anchor_offset": p["d"] * SIGMA,
                "bond_depth": p["delta"] * EPSILON,
                "bond_length": p["rb"] * SIGMA,
                "barrier_length": p["rh"] * SIGMA,
                "barrier_energy": p["Eh"] * EPSILON,
                "cutoff": CUTOFF * SIGMA,
            }
            for name, p in REDUCED.items()
        },
    }
    with open(os.path.join(HERE, "kick_anchored_models.json"), "w") as f:
        json.dump(out, f, indent=1)
    count = write_pairs(models, rng)
    systems = [
        system("no2_baseline", models["no2_baseline"], 64, 0.4, 10, rng),
        system("no2_baseline", models["no2_baseline"], 125, 0.6, 20, rng),
        system("toy_T1_D4_B4", models["toy_T1_D4_B4"], 64, 0.4, 10, rng),
    ]
    with open(os.path.join(HERE, "kick_anchored_systems.json"), "w") as f:
        json.dump({"systems": systems}, f)
    print(f"{count} pairs, {len(systems)} systems written")


if __name__ == "__main__":
    main()
