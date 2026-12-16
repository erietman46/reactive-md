"""Reference (numpy) implementation of the single-bond patchy Lennard-Jones
potential with the C2 double-well bond, in reduced units
(sigma_0 = epsilon_0 = m = k_B = 1).

    U(r1A, r1B, r2A, r2B) = (1 - G1 G2) U0(R) + G1 G2 Ub(R)          (Eq. 2)

with R = |r2A - r1A|, G_k = g(xi_k), xi_1 = n1 . R^, xi_2 = -n2 . R^,
n_k = (r_kB - r_kA)/|r_kB - r_kA|. The complement is evaluated as

    1 - G1 G2 = H1 + G1 H2,    H_k = S((cos th_in - xi_k)/(cos th_in - cos th_out))   (Eq. 2a)

so that no nearly equal numbers are subtracted. The site forces are
Eqs. (12)-(13) of "Tasks 3 and 4". This module is the readable reference
used by the model generator and by the tests; the production kernel is the
Rust one in src/rattle/potential.rs, tested against this module, against the
Fortran routine Patchforce and against the HTML generator.
"""

from __future__ import annotations

from dataclasses import dataclass, field, asdict
import math

import numpy as np

TWO_SIXTH = 2.0 ** (1.0 / 6.0)


def S(x):
    """Smootherstep 6x^5 - 15x^4 + 10x^3 on (0,1), 0 below, 1 above (C2)."""
    x = np.asarray(x, dtype=float)
    y = x * x * x * (10.0 + x * (-15.0 + 6.0 * x))
    return np.where(x <= 0.0, 0.0, np.where(x >= 1.0, 1.0, y))


def dS(x):
    x = np.asarray(x, dtype=float)
    y = 30.0 * x * x * (1.0 - x) ** 2
    return np.where((x > 0.0) & (x < 1.0), y, 0.0)


def d2S(x):
    x = np.asarray(x, dtype=float)
    y = 60.0 * x * (1.0 - x) * (1.0 - 2.0 * x)
    return np.where((x > 0.0) & (x < 1.0), y, 0.0)


def f_scurve(x, a):
    """f(x; a) = S(x) + (a/2) x^2 (1-x)^3 for 0 <= x <= 1."""
    x = np.asarray(x, dtype=float)
    return S(x) + 0.5 * a * x * x * (1.0 - x) ** 3


def df_scurve(x, a):
    x = np.asarray(x, dtype=float)
    y = x * (1.0 - x) ** 2 * (a * (1.0 - x) + (30.0 - 1.5 * a) * x)
    return np.where((x > 0.0) & (x < 1.0), y, 0.0)


@dataclass(frozen=True)
class Params:
    """Parameters of one model. Only eps_b and u_h vary within the study."""

    eps_b: float
    u_h: float
    r_b: float = 0.6
    r_h: float = 0.85
    r_c: float = 2.5
    theta_in_deg: float = 24.0
    theta_out_deg: float = 30.0
    nonreactive: bool = False  # Ub == U0: the patch is inert (ordinary LJ limit)

    # derived (filled in __post_init__)
    sigma_b: float = field(init=False)
    r_0: float = field(init=False)
    u_shift: float = field(init=False)
    u_0: float = field(init=False)
    cos_in: float = field(init=False)
    cos_out: float = field(init=False)
    alpha1: float = field(init=False)
    alpha2: float = field(init=False)

    def __post_init__(self):
        s = object.__setattr__
        s(self, "sigma_b", self.r_b / TWO_SIXTH)
        s(self, "r_0", TWO_SIXTH)
        ush = 4.0 * (self.r_c ** -12 - self.r_c ** -6)
        s(self, "u_shift", ush)
        s(self, "u_0", -1.0 - ush)
        s(self, "cos_in", math.cos(math.radians(self.theta_in_deg)))
        s(self, "cos_out", math.cos(math.radians(self.theta_out_deg)))
        l1 = self.r_h - self.r_b
        l2 = self.r_0 - self.r_h
        s(self, "alpha1", 72.0 * self.eps_b * l1 * l1 / (self.r_b ** 2 * (self.u_h + self.eps_b)))
        s(self, "alpha2", 72.0 * l2 * l2 / (self.r_0 ** 2 * (self.u_h - self.u_0)))

    def as_dict(self):
        return asdict(self)


def U0(r, p: Params):
    """Lennard-Jones, truncated and shifted at r_c (U0 = 0 for r >= r_c)."""
    r = np.asarray(r, dtype=float)
    q = r ** -6
    return np.where(r < p.r_c, 4.0 * (q * q - q) - p.u_shift, 0.0)


def dU0(r, p: Params):
    r = np.asarray(r, dtype=float)
    q = r ** -6
    return np.where(r < p.r_c, (24.0 / r) * (q - 2.0 * q * q), 0.0)


def Ub(r, p: Params):
    """The C2 double well (Eq. 2b)."""
    r = np.asarray(r, dtype=float)
    if p.nonreactive:
        return U0(r, p)
    q = (p.sigma_b / r) ** 6
    reg1 = 4.0 * p.eps_b * (q * q - q)
    l1 = p.r_h - p.r_b
    l2 = p.r_0 - p.r_h
    x = (r - p.r_b) / l1
    z = (p.r_0 - r) / l2
    reg2 = -p.eps_b + (p.u_h + p.eps_b) * f_scurve(np.clip(x, 0, 1), p.alpha1)
    reg3 = p.u_0 + (p.u_h - p.u_0) * f_scurve(np.clip(z, 0, 1), p.alpha2)
    return np.where(r <= p.r_b, reg1, np.where(r <= p.r_h, reg2, np.where(r < p.r_0, reg3, U0(r, p))))


def dUb(r, p: Params):
    r = np.asarray(r, dtype=float)
    if p.nonreactive:
        return dU0(r, p)
    q = (p.sigma_b / r) ** 6
    reg1 = (24.0 * p.eps_b / r) * (q - 2.0 * q * q)
    l1 = p.r_h - p.r_b
    l2 = p.r_0 - p.r_h
    x = (r - p.r_b) / l1
    z = (p.r_0 - r) / l2
    reg2 = (p.u_h + p.eps_b) / l1 * df_scurve(x, p.alpha1)
    reg3 = -(p.u_h - p.u_0) / l2 * df_scurve(z, p.alpha2)
    return np.where(r <= p.r_b, reg1, np.where(r <= p.r_h, reg2, np.where(r < p.r_0, reg3, dU0(r, p))))


def g_switch(xi, p: Params):
    return S((np.asarray(xi, dtype=float) - p.cos_out) / (p.cos_in - p.cos_out))


def h_switch(xi, p: Params):
    """H = 1 - g evaluated without subtraction: S((cos_in - xi)/(cos_in - cos_out))."""
    return S((p.cos_in - np.asarray(xi, dtype=float)) / (p.cos_in - p.cos_out))


def dg_switch(xi, p: Params):
    w = p.cos_in - p.cos_out
    return dS((np.asarray(xi, dtype=float) - p.cos_out) / w) / w


def energy_rxx(R, xi1, xi2, p: Params):
    """U as a function of (R, xi1, xi2), Eq. (2) with Eq. (2a)."""
    R = np.asarray(R, dtype=float)
    g1, g2 = g_switch(xi1, p), g_switch(xi2, p)
    h1, h2 = h_switch(xi1, p), h_switch(xi2, p)
    G = g1 * g2
    Q = h1 + g1 * h2
    u0 = U0(R, p)
    # Ub == U0 beyond r_0; G multiplies zero difference there, but keep the form.
    ub = Ub(R, p)
    inner = R < p.r_0
    return np.where(inner, Q * u0 + G * ub, u0)


def partials(R, xi1, xi2, p: Params):
    """U_R, U_xi1, U_xi2 of Eqs. (10)-(11)."""
    g1, g2 = g_switch(xi1, p), g_switch(xi2, p)
    h1, h2 = h_switch(xi1, p), h_switch(xi2, p)
    G = g1 * g2
    Q = h1 + g1 * h2
    u0, ub = U0(R, p), Ub(R, p)
    du0, dub = dU0(R, p), dUb(R, p)
    inner = np.asarray(R) < p.r_0
    UR = np.where(inner, Q * du0 + G * dub, du0)
    diff = np.where(inner, ub - u0, 0.0)
    Ux1 = dg_switch(xi1, p) * g2 * diff
    Ux2 = g1 * dg_switch(xi2, p) * diff
    return UR, Ux1, Ux2


def _dot(a, b):
    return np.sum(a * b, axis=-1)


def site_energy_forces(r1a, r1b, r2a, r2b, p: Params):
    """Energy and the four site forces (Eqs. 12-13). Arrays of shape (..., 3).

    r2a must already be the nearest image of r2a to r1a and each B next to its A.
    The cosines use n_k normalised by |r_kB - r_kA| (exact at the constraint),
    and the B forces carry the factor 1/|d_k| so that they are the exact
    gradient also off the constraint surface.
    """
    r1a, r1b, r2a, r2b = (np.asarray(v, dtype=float) for v in (r1a, r1b, r2a, r2b))
    Rv = r2a - r1a
    R = np.sqrt(_dot(Rv, Rv))
    e = Rv / R[..., None]
    d1 = r1b - r1a
    d2 = r2b - r2a
    l1 = np.sqrt(_dot(d1, d1))
    l2 = np.sqrt(_dot(d2, d2))
    n1 = d1 / l1[..., None]
    n2 = d2 / l2[..., None]
    xi1 = _dot(n1, e)
    xi2 = -_dot(n2, e)
    U = energy_rxx(R, xi1, xi2, p)
    UR, Ux1, Ux2 = partials(R, xi1, xi2, p)
    F = UR[..., None] * e + (Ux1[..., None] * (n1 - xi1[..., None] * e) - Ux2[..., None] * (n2 + xi2[..., None] * e)) / R[..., None]
    f1b = -Ux1[..., None] * (e - xi1[..., None] * n1) / l1[..., None]
    f2b = Ux2[..., None] * (e + xi2[..., None] * n2) / l2[..., None]
    f1a = F - f1b
    f2a = -F - f2b
    return U, f1a, f1b, f2a, f2b


def site_energy(r1a, r1b, r2a, r2b, p: Params):
    return site_energy_forces(r1a, r1b, r2a, r2b, p)[0]
