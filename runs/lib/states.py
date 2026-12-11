"""Start states set by hand: extended XYZ files of beads with velocities,
as `mc` reads them for molecular dynamics (docs/molecules.md, Restarts):
the N beads B named after the component ("N"), then the N beads A ("X"),
every line `name x y z vx vy vz` in Angstrom and Angstrom/fs.

A rod has its centre c, its orientation e (from B to A), its half length
l, its centre velocity V and its angular velocity w (perpendicular to e):
A = c + l e, B = c - l e, v_A = V + w x (l e), v_B = V - w x (l e). The
anchor sits at c + d e, so two rods "face" when e_i points to j and e_j
to i.
"""

import math
import random

from common import KB_AMU, MASS_AMU, SIGMA_A, km


def _cross(a, b):
    return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]


def _unit(v):
    n = math.sqrt(sum(x * x for x in v))
    return [x / n for x in v]


def random_unit(rng):
    return _unit([rng.gauss(0, 1) for _ in range(3)])


def perpendicular_gauss(rng, e, std):
    """A Gaussian vector perpendicular to e, std per component."""
    w = [rng.gauss(0, std) for _ in range(3)]
    dot = sum(a * b for a, b in zip(w, e))
    return [a - dot * b for a, b in zip(w, e)]


class Rods:
    """Rods of mass m (two beads of m/2) and half length l in a cubic box."""

    def __init__(self, box, half_length=km.HALF_LENGTH_SIGMA * SIGMA_A, mass=MASS_AMU, name="N"):
        self.box = box
        self.l = half_length
        self.m = mass
        self.name = name
        self.rods = []  # (c, e, V, w)

    def add(self, c, e, v=(0.0, 0.0, 0.0), w=(0.0, 0.0, 0.0)):
        e = _unit(e)
        dot = sum(a * b for a, b in zip(w, e))
        w = [a - dot * b for a, b in zip(w, e)]  # no spin about the axis
        self.rods.append((list(c), e, list(v), w))

    def thermal(self, rng, temperature, translate=True, rotate=True):
        """Maxwell-Boltzmann centre and angular velocities at `temperature` K,
        then the total momentum removed."""
        kt = KB_AMU * temperature
        inertia = self.m * self.l ** 2
        out = []
        for c, e, _, _ in self.rods:
            v = [rng.gauss(0, math.sqrt(kt / self.m)) for _ in range(3)] if translate else [0.0] * 3
            w = perpendicular_gauss(rng, e, math.sqrt(kt / inertia)) if rotate else [0.0] * 3
            out.append((c, e, v, w))
        self.rods = out
        self.remove_momentum()

    def remove_momentum(self):
        n = len(self.rods)
        mean = [sum(r[2][k] for r in self.rods) / n for k in range(3)]
        self.rods = [(c, e, [v[k] - mean[k] for k in range(3)], w) for c, e, v, w in self.rods]

    def kinetic_k(self):
        """The kinetic energy in Kelvin."""
        total = 0.0
        for _, e, v, w in self.rods:
            spin = _cross(w, [self.l * x for x in e])
            for sign in (1, -1):
                u = [v[k] + sign * spin[k] for k in range(3)]
                total += 0.25 * self.m * sum(x * x for x in u)
        return total / KB_AMU

    def xyz(self, comment="start state"):
        lines_b, lines_a = [], []
        for c, e, v, w in self.rods:
            spin = _cross(w, [self.l * x for x in e])
            a = [(c[k] + self.l * e[k]) % self.box for k in range(3)]
            b = [(c[k] - self.l * e[k]) % self.box for k in range(3)]
            va = [v[k] + spin[k] for k in range(3)]
            vb = [v[k] - spin[k] for k in range(3)]
            lines_b.append(f"{self.name} " + " ".join(f"{x:.15g}" for x in b + vb))
            lines_a.append("X " + " ".join(f"{x:.15g}" for x in a + va))
        lattice = f"{self.box} 0.0 0.0 0.0 {self.box} 0.0 0.0 0.0 {self.box}"
        header = f'Properties=species:S:1:pos:R:3:velocities:R:3 Lattice="{lattice}" comment="{comment}"'
        return "\n".join([str(2 * len(self.rods)), header] + lines_b + lines_a) + "\n"


def two_rods(kind, model, temperature, box_sigma=12.0, seed=1):
    """The two-molecule systems of the NVE validation (roadmap task 7):

    free       two rods 6 sigma apart, beyond the cut-off, that only rotate
               (constant kinetic energy, fixed rod lengths);
    pair       two rods 1.2 sigma apart (the Lennard-Jones well), random
               orientations, thermal velocities: equal and opposite forces,
               energy, momentum and angular momentum conserved;
    dimer      a bound dimer: facing anchors at the on-axis minimum (NO2:
               0.6104 sigma), thermal velocities
               (stable vibration and rotation);
    encounter  two facing monomers 2 sigma apart that approach with a
               relative kinetic energy of 3 kT: they fall into the bond
               well and exchange potential and kinetic energy.
    """
    rng = random.Random(seed)
    box = box_sigma * SIGMA_A
    rods = Rods(box)
    mid = box / 2
    if kind == "free":
        rods.add([mid - 3 * SIGMA_A, mid, mid], random_unit(rng))
        rods.add([mid + 3 * SIGMA_A, mid, mid], random_unit(rng))
        rods.thermal(rng, temperature, translate=False)
    elif kind == "pair":
        r = 1.2 * SIGMA_A
        rods.add([mid - r / 2, mid, mid], random_unit(rng))
        rods.add([mid + r / 2, mid, mid], random_unit(rng))
        rods.thermal(rng, temperature)
    elif kind == "dimer":
        # At the on-axis minimum of U_axis (NO2: 0.6104 sigma; a toy: its
        # r_min, close to the PMF minimum R_b = 0.4 sigma of the design).
        r = float(model["axis_minimum"][0]) * SIGMA_A
        rods.add([mid - r / 2, mid, mid], [1, 0, 0])
        rods.add([mid + r / 2, mid, mid], [-1, 0, 0])
        rods.thermal(rng, temperature)
    elif kind == "encounter":
        r = 2.0 * SIGMA_A
        # The relative kinetic energy (reduced mass m/2) of 3 kT.
        speed = math.sqrt(2 * 3 * KB_AMU * temperature / (MASS_AMU / 2))
        rods.add([mid - r / 2, mid, mid], [1, 0, 0], v=[speed / 2, 0, 0])
        rods.add([mid + r / 2, mid, mid], [-1, 0, 0], v=[-speed / 2, 0, 0])
        # A little rotation, so the encounter is not exactly on axis.
        small = [(c, e, v, perpendicular_gauss(rng, e, 0.2 * math.sqrt(KB_AMU * temperature / (MASS_AMU * rods.l ** 2))))
                 for c, e, v, _ in rods.rods]
        rods.rods = small
        rods.remove_momentum()
    else:
        raise ValueError(kind)
    return rods


def dimer_gas(model, n, rho, temperature, seed=1):
    """A homogeneous gas of n / 2 bound dimers (f_d = 1) at rho* = rho: the
    dimer centres on random sites of a simple cubic lattice that fills the
    box, each dimer two facing rods at the on-axis minimum (as `dimer` of
    two_rods) along a random axis; thermal velocities, no total momentum.
    The dimer-rich start of the stage 2 composition test: Monte Carlo at a
    lower temperature gives more dimers but condenses near the boundary,
    a lattice of dimers cannot."""
    if n % 2:
        raise ValueError("dimer_gas needs an even n")
    rng = random.Random(seed)
    box = (n / rho) ** (1.0 / 3.0) * SIGMA_A
    rods = Rods(box)
    k = math.ceil((n / 2) ** (1.0 / 3.0) - 1e-9)
    sites = [(i, j, m) for i in range(k) for j in range(k) for m in range(k)]
    r = float(model["axis_minimum"][0]) * SIGMA_A
    spacing = box / k
    for i, j, m in rng.sample(sites, n // 2):
        c = [(x + 0.5) * spacing for x in (i, j, m)]
        u = random_unit(rng)
        rods.add([c[q] - 0.5 * r * u[q] for q in range(3)], u)
        rods.add([c[q] + 0.5 * r * u[q] for q in range(3)], [-x for x in u])
    rods.thermal(rng, temperature)
    return rods
