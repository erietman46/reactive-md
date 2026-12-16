"""Chapman-Enskog collision integrals of an arbitrary central potential by
direct classical scattering (no fitted tables), used for the dilute-gas
reference of the monatomic benchmark with the SAME cutoff convention as the
simulation (Lennard-Jones truncated at r_c and shifted in energy).

Definitions (Hirschfelder, Curtiss and Bird; Chapman and Cowling):
  chi(b, E) = pi - 2 b int_{r_m}^inf dr / (r^2 sqrt(1 - b^2/r^2 - phi(r)/E)),
  Q^(l)(E) = 2 pi int_0^inf (1 - cos^l chi) b db,
  Omega^(l,s)(T) = sqrt(T / (2 pi mu)) int_0^inf exp(-g^2) g^(2s+3) Q^(l)(g^2 T) dg,
with E = mu v^2/2 = g^2 T and mu the reduced mass of the pair (k_B = 1).
The reduced integrals Omega* are divided by their hard-sphere (sigma = 1) values
  Omega_HS^(l,s) = sqrt(T/(2 pi mu)) (s+1)!/2 [1 - (1 + (-1)^l)/(2(1+l))] pi.
Transport of a pure gas of particles of mass m (mu = m/2):
  eta   = 5 T / (8 Omega^(2,2)) * f_eta,      f_eta = 1 + (3/196) (8E* - 7)^2,
  lam   = 75 T / (32 m Omega^(2,2)) * f_lam,   (= 15/4 eta/m, first approximation)  f_lam = 1 + (1/42) (8E* - 7)^2,
  n D   = 3 T / (8 m Omega^(1,1)) * f_D,       f_D   = 1 + (6C* - 5)^2 / (16A* + 40),
with E* = Omega^(2,3)*/Omega^(2,2)*, A* = Omega^(2,2)*/Omega^(1,1)*,
C* = Omega^(1,2)*/Omega^(1,1)*: the second Chapman-Cowling/Kihara
approximations (hard spheres: 1.0153, 1.0238, 1.0179).
"""

from __future__ import annotations

import math

import numpy as np

from .models import gauss_legendre_01


def lj(r, rc=None, shift=True):
    r = np.asarray(r, float)
    u = 4.0 * (r ** -12 - r ** -6)
    if rc is None:
        return u
    uc = 4.0 * (rc ** -12 - rc ** -6) if shift else 0.0
    return np.where(r < rc, u - uc, 0.0)


def _turning_point(phi, b, E, r_lo=0.3, n=6000):
    """Outermost root of F(r) = 1 - b^2/r^2 - phi(r)/E. The scan starts at
    max(b, 1) and moves out until F > 0 there (for LJ forms F > 0 beyond
    max(b, 1) already; a potential repulsive further out is handled too)."""
    r_hi = max(b, 1.0)
    if b >= 1.0 and float(phi(np.array([b]))[0]) == 0.0:
        return b

    def F(r):
        return 1.0 - (b / r) ** 2 - phi(r) / E

    while float(F(np.array([r_hi]))[0]) <= 0.0:
        r_hi *= 1.5
        if r_hi > 1e3:
            raise RuntimeError("no turning point")
    r = np.linspace(r_hi, r_lo, n)
    Fr = F(r)
    neg = np.nonzero(Fr <= 0)[0]
    if len(neg) == 0:
        raise RuntimeError("no turning point")
    k = neg[0]
    a, c = r[k], r[k - 1]  # F(a) <= 0 < F(c)
    for _ in range(80):
        m = 0.5 * (a + c)
        if float(F(np.array([m]))[0]) <= 0:
            a = m
        else:
            c = m
    return c


_S, _W = gauss_legendre_01(160)


def deflection(phi, b, E):
    """chi(b, E) with the substitution y = r_m / r = sin(pi s / 2) (finite integrand at y = 1)."""
    if b == 0.0:
        return math.pi
    rm = _turning_point(phi, b, E)
    y = np.sin(0.5 * math.pi * _S)
    dy = 0.5 * math.pi * np.cos(0.5 * math.pi * _S)
    G = 1.0 - (b / rm) ** 2 * y ** 2 - phi(rm / np.maximum(y, 1e-300)) / E
    G = np.maximum(G, 1e-300)
    integral = np.sum(_W * dy / np.sqrt(G)) * (b / rm)
    return math.pi - 2.0 * integral


def cross_sections(phi, E, b_max, nb=600):
    """Q^(1), Q^(2) at energy E: int over b with a grid refined at small b
    and near b_max (where chi -> 0)."""
    t = np.linspace(0.0, 1.0, nb)
    b = b_max * (0.5 - 0.5 * np.cos(math.pi * t))
    chi = np.array([deflection(phi, x, E) for x in b])
    c = np.cos(chi)
    q1 = 2 * math.pi * np.trapezoid((1 - c) * b, b)
    q2 = 2 * math.pi * np.trapezoid((1 - c ** 2) * b, b)
    return q1, q2


def omega_integrals(phi, T=1.0, m=1.0, b_max=2.5, ng=48, gmax=6.0, nb=600):
    """Omega^(1,1), (1,2), (2,2), (2,3) and the reduced ones."""
    mu = m / 2.0
    gx, gw = gauss_legendre_01(ng)
    g = gx * gmax
    w = gw * gmax
    Q1, Q2 = [], []
    for gi in g:
        q1, q2 = cross_sections(phi, gi * gi * T, b_max, nb=nb)
        Q1.append(q1)
        Q2.append(q2)
    Q1, Q2 = np.array(Q1), np.array(Q2)
    pref = math.sqrt(T / (2 * math.pi * mu))
    om = {}
    for (l, s), Q in [((1, 1), Q1), ((1, 2), Q1), ((2, 2), Q2), ((2, 3), Q2)]:
        om[(l, s)] = pref * np.sum(w * np.exp(-g * g) * g ** (2 * s + 3) * Q)
    red = {}
    for (l, s), v in om.items():
        hs = pref * math.factorial(s + 1) / 2 * (1 - (1 + (-1) ** l) / (2 * (1 + l))) * math.pi
        red[(l, s)] = v / hs
    return om, red


def transport(phi, T=1.0, m=1.0, n=None, **kw):
    om, red = omega_integrals(phi, T, m, **kw)
    Es = red[(2, 3)] / red[(2, 2)]
    As = red[(2, 2)] / red[(1, 1)]
    Cs = red[(1, 2)] / red[(1, 1)]
    f_eta = 1 + 3 / 196 * (8 * Es - 7) ** 2
    f_lam = 1 + 1 / 42 * (8 * Es - 7) ** 2
    f_D = 1 + (6 * Cs - 5) ** 2 / (16 * As + 40)
    eta1 = 5 * T / (8 * om[(2, 2)])
    lam1 = 75 * T / (32 * m * om[(2, 2)])  # = (15/4) eta_1 / m
    out = {"Omega22*": red[(2, 2)], "Omega11*": red[(1, 1)], "E*": Es, "A*": As, "C*": Cs,
           "eta_1": eta1, "eta_2": eta1 * f_eta, "lambda_1": lam1, "lambda_2": lam1 * f_lam,
           "f_eta": f_eta, "f_lambda": f_lam, "f_D": f_D, "nD_1": 3 * T / (8 * m * om[(1, 1)])}
    out["nD_2"] = out["nD_1"] * f_D
    if n:
        out["D_1"] = out["nD_1"] / n
        out["D_2"] = out["nD_2"] / n
    return out
