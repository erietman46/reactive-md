#!/usr/bin/env python3
"""The exact dilute dimerisation constant of the NO2 anchor model.

    python3 kn_exact.py [input.json]       # default: the campaign's model

Roadmap eq. (5)-(6): for uniformly random orientations of two molecules
whose cores are R apart,

    g0(R; T) = < exp(-U(R, s) / kT) >_orientations,
    K_n(T)   = 2 pi int_0^Rc R^2 g0(R; T) dR          (A^3 per molecule),

and eq. (19), K_p = p0 K_n / kT with p0 = 1 bar (JANAF's standard state):
the K_p of 2 NO2 = N2O4 in bar^-1 times bar, dimensionless. The
orientational average needs no sampling: s = |R + a (n_j - n_i)|, and for
independent uniform n_i, n_j the length w = |n_j - n_i| has the density
w / 2 on [0, 2] and its direction is uniform, so s^2 is uniform on
[(R - a w)^2, (R + a w)^2] and

    p(s | R) = s / (4 R a) * |{w in [0, 2] : |R - s| <= a w <= R + s}|
             = s / (4 R a) * max(0, min(2, (R + s) / a) - |R - s| / a),

a closed form of the patch-distance histogram of fits/quintic-fit
(histogram.hpp, branch fit7-optimization). g0 is then a one-dimensional
integral over s, done on a grid fine enough for the depth switch
(z_hi - z_lo = 0.25 A); the result agrees with the sampled histogram of
results/no2_pmf_quintic_n1e8_298K.dat (column 2, g(R)) to its noise.

U is the pair energy of the simulation (anchor.rs: the quintic switches
and the shifted-force tail at the cut-off), so K_n is what the Monte
Carlo of the same model must give; the column without the tail is the
fitted model's own K_n (the tail lowers ln K_n by about 0.05 to 0.09:
it lifts U by -U_LJ(rc) - (R - rc) U_LJ'(rc) inside the bond).

Prints per JANAF temperature K_n (A^3 and sigma^3), ln K_p of the model
with and without the tail, ln K_p of JANAF, and the mean bonded core
distance <R> (R < Rc, weight R^2 g0). Importable: `kn(T)`, `janaf()`.
"""

import json
import math
import sys
from pathlib import Path

import numpy as np

KB = 1.380649e-23  # J/K
P0 = 1.0e5  # Pa: JANAF's standard pressure, 1 bar
RGAS = 8.314462618  # J/(mol K)
RC_SIGMA = 0.70  # the bond criterion, roadmap Table 1

DEFAULT_INPUT = Path(__file__).resolve().parents[2] / "examples" / "mc-nvt-anchor-no2.json"

# NIST-JANAF tables N-007 (NO2) and N-032 (N2O4): the Gibbs energies of
# formation in kJ/mol at the seven temperatures of the fit.
JANAF_DFG = {
    250.0: (48.355, 83.513),
    298.15: (51.258, 97.787),
    300.0: (51.371, 98.338),
    350.0: (54.445, 113.251),
    400.0: (57.560, 128.204),
    450.0: (60.703, 143.163),
    500.0: (63.867, 158.109),
}


def janaf():
    """ln K_p of 2 NO2 = N2O4 per JANAF temperature: -Delta_r G / RT."""
    return {t: -1000.0 * (n2o4 - 2.0 * no2) / (RGAS * t) for t, (no2, n2o4) in JANAF_DFG.items()}


class Model:
    """The anchor pair potential of an input (Angstrom, Kelvin), as anchor.rs."""

    def __init__(self, path=DEFAULT_INPUT):
        comp = json.loads(Path(path).read_text())["Components"][0]
        p = comp["ForceField"]["Parameters"]
        self.sigma, self.epsilon = p["Sigma"], p["Epsilon"]
        self.k0, self.delta = p["BondedSize"], p["BondDepth"]
        self.s_lo, self.s_hi = p["SizeSwitchLower"], p["SizeSwitchUpper"]
        self.z_lo, self.z_hi = p["DepthSwitchLower"], p["DepthSwitchUpper"]
        self.rc = p["Cutoff"]
        self.a = comp["Sites"]["CorePatchDistance"]
        tail = comp["ForceField"].get("Tail", "ShiftedForce")
        if tail != "ShiftedForce":
            sys.exit(f"kn_exact.py: only the ShiftedForce tail, not {tail}")
        lj = lambda r: 4 * self.epsilon * ((self.sigma / r) ** 12 - (self.sigma / r) ** 6)  # noqa: E731
        dlj = lambda r: 24 * self.epsilon / r * ((self.sigma / r) ** 6 - 2 * (self.sigma / r) ** 12)  # noqa: E731
        self.shift, self.slope = lj(self.rc), dlj(self.rc)
        self.bond_cutoff = RC_SIGMA * self.sigma

    @staticmethod
    def _switch(x, lo, hi):
        y = np.clip((x - lo) / (hi - lo), 0.0, 1.0)
        return y**3 * (10 + y * (-15 + 6 * y))

    def energy(self, r, s, tail=True):
        """U(R, s) in Kelvin (broadcasting)."""
        k = self.sigma - (self.sigma - self.k0) * (1 - self._switch(s, self.s_lo, self.s_hi))
        eps = self.epsilon - (self.epsilon - self.delta) * (1 - self._switch(s, self.z_lo, self.z_hi))
        q6 = (k / r) ** 6
        u = 4 * eps * (q6 * q6 - q6)
        if tail:
            u = u - self.shift - (r - self.rc) * self.slope
        return u

    def patch_density(self, r, s):
        """p(s | R) of uniformly random orientations (see the docstring)."""
        a = self.a
        width = np.minimum(2.0, (r + s) / a) - np.abs(r - s) / a
        return s / (4 * r * a) * np.clip(width, 0.0, None)


def g0(model, temperature, r, tail=True):
    """g0(R; T) at the core distances `r` (1-d array), by quadrature over s."""
    a = model.a
    # Fine where the depth switches, then coarser up to R + 2a.
    s = np.unique(
        np.concatenate(
            [
                np.linspace(0.0, 1.2 * model.z_hi, 2001),
                np.linspace(1.2 * model.z_hi, model.s_hi * 1.05, 2001),
                np.linspace(model.s_hi * 1.05, r.max() + 2 * a, 2001),
            ]
        )
    )
    rr, ss = np.meshgrid(r, s, indexing="ij")
    with np.errstate(over="ignore", divide="ignore", invalid="ignore"):
        boltzmann = np.exp(-model.energy(rr, ss, tail) / temperature)
    integrand = model.patch_density(rr, ss) * np.nan_to_num(boltzmann, posinf=0.0)
    return np.trapezoid(integrand, s, axis=1)


def kn(temperature, model=None, tail=True, points=801):
    """(K_n in A^3, the mean bonded core distance <R> in A) at `temperature` K."""
    model = model or Model()
    r = np.linspace(1e-3, model.bond_cutoff, points)
    weight = r**2 * g0(model, temperature, r, tail)
    k = 2 * math.pi * np.trapezoid(weight, r)
    mean_r = np.trapezoid(r * weight, r) / np.trapezoid(weight, r)
    return k, mean_r


def ln_kp(kn_a3, temperature):
    """ln K_p = ln(p0 K_n / kT), K_n in A^3 (roadmap eq. 19)."""
    return math.log(P0 * kn_a3 * 1e-30 / (KB * temperature))


def main():
    model = Model(sys.argv[1] if len(sys.argv) > 1 else DEFAULT_INPUT)
    reference = janaf()
    print(f"# Rc = {model.bond_cutoff:.4f} A (0.70 sigma); K_p = p0 K_n / kT, p0 = 1 bar")
    print("# T_K   Kn_A3         Kn_sigma3     lnKp_model  lnKp_no_tail  lnKp_JANAF  mean_R_A")
    for t in reference:
        k, mean_r = kn(t, model)
        k_plain, _ = kn(t, model, tail=False)
        print(
            f"{t:7.2f} {k:13.6e} {k / model.sigma**3:13.6e} {ln_kp(k, t):10.4f} "
            f"{ln_kp(k_plain, t):12.4f} {reference[t]:11.4f} {mean_r:9.4f}"
        )


if __name__ == "__main__":
    main()
