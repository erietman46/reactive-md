"""Start states set by hand: extended XYZ files of patchy monomers with
velocities, as `mc` reads them for molecular dynamics (docs/molecules.md,
Restarts): one line per monomer, named after the component ("N"),

    N x y z vx vy vz nx ny nz wx wy wz

the centre (Angstrom), its velocity (Angstrom/fs), the unit orientation n
(the patch direction) and the angular velocity w (rad/fs, perpendicular
to n: a monomer is a linear rotor, dn/dt = w x n).

A monomer has the mass m and the moment of inertia I = 0.1 m sigma^2 (a
uniform sphere of diameter sigma, `mc`'s default). The PatchyLJ patch
points along n, so two monomers "face" when n_i points to j and n_j to
i.
"""

import math
import random

from common import INERTIA_AMU_A2, KB_AMU, MASS_AMU, SIGMA_A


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


class Monomers:
    """Patchy monomers of mass m and moment of inertia I in a cubic box."""

    def __init__(self, box, inertia=INERTIA_AMU_A2, mass=MASS_AMU, name="N"):
        self.box = box
        self.inertia = inertia
        self.m = mass
        self.name = name
        self.monomers = []  # (c, n, V, w)

    def add(self, c, n, v=(0.0, 0.0, 0.0), w=(0.0, 0.0, 0.0)):
        n = _unit(n)
        dot = sum(a * b for a, b in zip(w, n))
        w = [a - dot * b for a, b in zip(w, n)]  # no spin about the patch axis
        self.monomers.append((list(c), n, list(v), w))

    def thermal(self, rng, temperature, translate=True, rotate=True):
        """Maxwell-Boltzmann centre and angular velocities at `temperature` K
        (w in the plane perpendicular to n), then the total momentum
        removed."""
        kt = KB_AMU * temperature
        out = []
        for c, n, _, _ in self.monomers:
            v = [rng.gauss(0, math.sqrt(kt / self.m)) for _ in range(3)] if translate else [0.0] * 3
            w = perpendicular_gauss(rng, n, math.sqrt(kt / self.inertia)) if rotate else [0.0] * 3
            out.append((c, n, v, w))
        self.monomers = out
        self.remove_momentum()

    def remove_momentum(self):
        count = len(self.monomers)
        mean = [sum(r[2][k] for r in self.monomers) / count for k in range(3)]
        self.monomers = [(c, n, [v[k] - mean[k] for k in range(3)], w) for c, n, v, w in self.monomers]

    def kinetic_k(self):
        """The kinetic energy in Kelvin, m |V|^2 / 2 + I |w|^2 / 2."""
        total = 0.0
        for _, _, v, w in self.monomers:
            total += 0.5 * self.m * sum(x * x for x in v) + 0.5 * self.inertia * sum(x * x for x in w)
        return total / KB_AMU

    def xyz(self, comment="start state"):
        lines = []
        for c, n, v, w in self.monomers:
            centre = [c[k] % self.box for k in range(3)]
            lines.append(f"{self.name} " + " ".join(f"{x:.15g}" for x in centre + v + n + w))
        lattice = f"{self.box} 0.0 0.0 0.0 {self.box} 0.0 0.0 0.0 {self.box}"
        header = (
            "Properties=species:S:1:pos:R:3:velocities:R:3:orientation:R:3:angular_velocity:R:3"
            f' Lattice="{lattice}" comment="{comment}"'
        )
        return "\n".join([str(len(self.monomers)), header] + lines) + "\n"


def two_monomers(kind, model, temperature, box_sigma=12.0, seed=1):
    """The two-monomer systems of the NVE validation (roadmap task 7):

    free       two monomers 6 sigma apart, beyond the cut-off, that only
               rotate (constant kinetic energy, unit orientations);
    pair       two monomers 1.2 sigma apart (the Lennard-Jones well),
               random orientations, thermal velocities: equal and
               opposite forces, energy, momentum and angular momentum
               conserved;
    dimer      a bound dimer: facing patches at the on-axis minimum of
               the pair energy, thermal velocities
               (stable vibration and rotation);
    encounter  two facing monomers 2 sigma apart that approach with a
               relative kinetic energy of 3 kT: they fall into the bond
               well and exchange potential and kinetic energy.
    """
    rng = random.Random(seed)
    box = box_sigma * SIGMA_A
    monomers = Monomers(box)
    mid = box / 2
    if kind == "free":
        monomers.add([mid - 3 * SIGMA_A, mid, mid], random_unit(rng))
        monomers.add([mid + 3 * SIGMA_A, mid, mid], random_unit(rng))
        monomers.thermal(rng, temperature, translate=False)
    elif kind == "pair":
        r = 1.2 * SIGMA_A
        monomers.add([mid - r / 2, mid, mid], random_unit(rng))
        monomers.add([mid + r / 2, mid, mid], random_unit(rng))
        monomers.thermal(rng, temperature)
    elif kind == "dimer":
        # At the minimum of the facing pair energy (scripts/patchylj_model.py,
        # the axis_minimum of the model).
        r = float(model["axis_minimum"][0]) * SIGMA_A
        monomers.add([mid - r / 2, mid, mid], [1, 0, 0])
        monomers.add([mid + r / 2, mid, mid], [-1, 0, 0])
        monomers.thermal(rng, temperature)
    elif kind == "encounter":
        r = 2.0 * SIGMA_A
        # The relative kinetic energy (reduced mass m/2) of 3 kT.
        speed = math.sqrt(2 * 3 * KB_AMU * temperature / (MASS_AMU / 2))
        monomers.add([mid - r / 2, mid, mid], [1, 0, 0], v=[speed / 2, 0, 0])
        monomers.add([mid + r / 2, mid, mid], [-1, 0, 0], v=[-speed / 2, 0, 0])
        # A little rotation, so the encounter is not exactly on axis.
        std = 0.2 * math.sqrt(KB_AMU * temperature / monomers.inertia)
        monomers.monomers = [(c, n, v, perpendicular_gauss(rng, n, std)) for c, n, v, _ in monomers.monomers]
        monomers.remove_momentum()
    else:
        raise ValueError(kind)
    return monomers
