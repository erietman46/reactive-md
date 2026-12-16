"""Constant-K model families of the single-bond patchy LJ potential.

A port of the numerical core of the HTML generator
(pipeline/reference/patchy_toy_model_generator.html, script "core") with
higher-order, convergence-checked quadrature and the additional
thermodynamic and kinetic quantities the research pipeline needs.

Definitions (reduced units, k_B = 1):

* PMF  w(r; T) = -T ln < exp(-U(r, xi1, xi2)/T) >, the average over two
  independent uniform patch cosines xi1, xi2 in [-1, 1] (exact for uniform
  orientations: U depends on the orientations only through the cosines).
* r_1 = the inner PMF minimum (search in [0.58, 0.64]); the actual well
  depth D_act = -w(r_1) (the HTML generator's "D").
* r_t = the PMF barrier top (search in [0.76, 0.9]).
* Association barrier dW = w(r_t) - w(r_0) = w(r_t) - u_0 (the outer PMF
  minimum is exactly r_0 = 2^(1/6), where w = U0 = u_0).
* Dissociation barrier dW_diss = w(r_t) - w(r_1).
* K = rho_D / rho_M^2 = 2 pi int_0^{r_t} r^2 exp(-w/T) dr (sigma^3).
* A family: for a reference depth D_ref, K_ref = K at (D_act = D_ref,
  dW = 7). Every member (dW) solves (eps_b, u_h) for K = K_ref and the
  requested dW; D_act then drifts slightly and is recorded.

Thermodynamic derivatives use fixed potential parameters (no refit with T).
"""

from __future__ import annotations

import json
import math
from dataclasses import dataclass
from functools import lru_cache

import numpy as np

from .potential import Params, U0, Ub, g_switch, h_switch, dUb, TWO_SIXTH

REF_BARRIER = 7.0
R_MIN_SEARCH = (0.58, 0.64)
R_TOP_SEARCH = (0.76, 0.90)
R_LOWER = 0.40  # K integrand below: < exp(-60)


@lru_cache(maxsize=None)
def gauss_legendre_01(n: int):
    x, w = np.polynomial.legendre.leggauss(n)
    return 0.5 * (x + 1.0), 0.5 * w


@lru_cache(maxsize=None)
def _orientation_nodes(p_key, n_switch: int):
    """Nodes (G, Q, weight, xi1, xi2) of the orientation average.

    Each cosine: g = 1 with probability (1 - cos_in)/2, g = 0 with probability
    (1 + cos_out)/2, and Gauss-Legendre over the switching band, weight
    dxi/2 each. The pair (0,0)... is folded into a single 'both-off' node.
    """
    p = Params(*p_key)
    t, w = gauss_legendre_01(n_switch)
    width = p.cos_in - p.cos_out
    # per-cosine nodes: index 0 = plateau (g=1), 1..n = switch, last = off (g=0)
    xi = np.concatenate([[1.0], p.cos_out + t * width, [-1.0]])
    pw = np.concatenate([[(1.0 - p.cos_in) / 2.0], w * width / 2.0, [(1.0 + p.cos_out) / 2.0]])
    g = np.concatenate([[1.0], g_switch(xi[1:-1], p), [0.0]])
    h = np.concatenate([[0.0], h_switch(xi[1:-1], p), [1.0]])
    G = np.outer(g, g).ravel()
    Q = (h[:, None] + g[:, None] * h[None, :]).ravel()
    W = np.outer(pw, pw).ravel()
    X1 = np.repeat(xi, len(xi))
    X2 = np.tile(xi, len(xi))
    return G, Q, W, X1, X2


def _pkey(p: Params):
    return (p.eps_b, p.u_h, p.r_b, p.r_h, p.r_c, p.theta_in_deg, p.theta_out_deg, p.nonreactive)


def boltzmann_average(r, p: Params, T: float = 1.0, n_switch: int = 48, extra=None):
    """<exp(-U/T)> at distance r (scalar), returned as (log value, aux dict).

    `extra` may be a function of (xi1, xi2) whose Boltzmann average is also
    returned (aux['extra']).
    """
    G, Q, W, X1, X2 = _orientation_nodes(_pkey(p), n_switch)
    u0 = float(U0(r, p))
    if r >= p.r_0:
        U = np.full_like(G, u0)
    else:
        ub = float(Ub(r, p))
        U = Q * u0 + G * ub
    m = U.min()
    b = W * np.exp(-(U - m) / T)
    z = b.sum()
    aux = {"G": float((b * G).sum() / z), "Q": float((b * Q).sum() / z),
           "U": float((b * U).sum() / z)}
    if extra is not None:
        aux["extra"] = float((b * extra(X1, X2)).sum() / z)
    return -m / T + math.log(z), aux


def pmf(r, p: Params, T: float = 1.0, n_switch: int = 48):
    r = np.atleast_1d(np.asarray(r, dtype=float))
    out = np.array([-T * boltzmann_average(x, p, T, n_switch)[0] for x in r])
    return out


def _golden(f, a, b, tol=1e-12):
    g = (math.sqrt(5.0) - 1.0) / 2.0
    c, d = b - g * (b - a), a + g * (b - a)
    fc, fd = f(c), f(d)
    while abs(b - a) > tol:
        if fc < fd:
            b, d, fd = d, c, fc
            c = b - g * (b - a)
            fc = f(c)
        else:
            a, c, fc = c, d, fd
            d = a + g * (b - a)
            fd = f(d)
    return 0.5 * (a + b)


def _integrate(f, edges, n=24):
    t, w = gauss_legendre_01(n)
    s = 0.0
    for a, b in zip(edges[:-1], edges[1:]):
        x = a + (b - a) * t
        s += (b - a) * float(np.dot(w, np.array([f(xx) for xx in x])))
    return s


def _k_edges(p, r_top):
    base = [R_LOWER, 0.5, 0.54, 0.57, p.r_b, 0.63, 0.66, 0.70, 0.76, p.r_h]
    e = sorted(set(x for x in base if x < r_top) | {r_top})
    return e


@dataclass
class Observables:
    eps_b: float
    u_h: float
    T: float
    r1: float
    rt: float
    w1: float
    wt: float
    D_act: float
    dW: float
    dW_diss: float
    K: float
    alpha1: float
    alpha2: float

    def as_dict(self):
        return dict(self.__dict__)


def observables(p: Params, T: float = 1.0, n_switch: int = 48, n_r: int = 24) -> Observables:
    f = lambda r: float(pmf(r, p, T, n_switch)[0])
    r1 = _golden(f, *R_MIN_SEARCH)
    rt = _golden(lambda r: -f(r), *R_TOP_SEARCH)
    w1, wt = f(r1), f(rt)
    edges = _k_edges(p, rt)
    K = 2.0 * math.pi * _integrate(lambda r: r * r * math.exp(-f(r) / T), edges, n_r)
    u0 = p.u_0
    return Observables(p.eps_b, p.u_h, T, r1, rt, w1, wt, -w1, wt - u0, wt - w1, K, p.alpha1, p.alpha2)


def K_at(p: Params, T: float, r_top: float | None = None, n_switch: int = 48, n_r: int = 24) -> float:
    """K at temperature T for fixed parameters. With r_top=None the bond
    boundary is the PMF barrier top at that T; otherwise fixed."""
    f = lambda r: float(pmf(r, p, T, n_switch)[0])
    if r_top is None:
        r_top = _golden(lambda r: -f(r), *R_TOP_SEARCH)
    return 2.0 * math.pi * _integrate(lambda r: r * r * math.exp(-f(r) / T), _k_edges(p, r_top), n_r)


def solve(target: str, value: float, dW: float, base: Params | None = None, T: float = 1.0,
          x0=None, tol: float = 1e-11, n_switch: int = 48, max_iter: int = 40):
    """Newton for (eps_b, u_h): barrier dW and either D_act (target='D') or K (target='K')."""
    base = base or Params(eps_b=9.0, u_h=0.0)
    if x0 is None:
        e0 = (value if target == "D" else 2.0 + math.log(value / 1.056)) + 6.2444
        x0 = [e0, dW - 7.09]
    x = np.array(x0, dtype=float)

    def mk(xx):
        return Params(eps_b=xx[0], u_h=xx[1], r_b=base.r_b, r_h=base.r_h, r_c=base.r_c,
                      theta_in_deg=base.theta_in_deg, theta_out_deg=base.theta_out_deg)

    def res(xx):
        o = observables(mk(xx), T, n_switch)
        r0 = o.D_act - value if target == "D" else math.log(o.K / value)
        return np.array([r0, o.dW - dW]), o

    F, o = res(x)
    for _ in range(max_iter):
        if np.max(np.abs(F)) < tol:
            break
        h = 1e-6
        J = np.empty((2, 2))
        for k in range(2):
            xp = x.copy(); xp[k] += h
            xm = x.copy(); xm[k] -= h
            J[:, k] = (res(xp)[0] - res(xm)[0]) / (2 * h)
        step = np.linalg.solve(J, F)
        x = x - step
        x[1] = max(x[1], base.u_0 + 0.08)
        F, o = res(x)
    converged = bool(np.max(np.abs(F)) < max(tol * 100, 1e-9))
    return mk(x), o, converged, F


# ----------------------------------------------------------------- extras

def thermo_derivatives(p: Params, T: float = 1.0, h: float = 2e-3, n_switch: int = 48):
    """d ln K / dT by Richardson-extrapolated central differences at fixed
    parameters, the reaction energy dU = T^2 dlnK/dT (van 't Hoff, K in
    concentration units), dH = dU + dn T with dn = -1, and the reaction heat
    capacity d(dU)/dT. The bond boundary r_t is kept at its T value so
    that only the Boltzmann factors change (the derivative of the moving
    boundary vanishes to first order because w'(r_t) = 0)."""
    rt = observables(p, T, n_switch).rt

    def lnK(t):
        return math.log(K_at(p, t, rt, n_switch))

    def d1(hh):
        return (lnK(T + hh) - lnK(T - hh)) / (2 * hh)

    dlnK = (4 * d1(h / 2) - d1(h)) / 3
    d2 = (lnK(T + h) - 2 * lnK(T) + lnK(T - h)) / h ** 2
    dU = T * T * dlnK
    ddU = 2 * T * dlnK + T * T * d2  # d(dU)/dT
    return {"dlnK_dT": dlnK, "dU_rxn": dU, "dH_rxn": dU - T, "dCv_rxn": ddU, "d2lnK_dT2": d2}


def second_virial(p: Params, T: float = 1.0, r_top: float | None = None, n_switch: int = 48):
    """B2 = -2 pi int r^2 (exp(-w/T) - 1) dr (total, including bound pairs)
    and its split B2 = B2_MM - K into the bound part (r < r_t) and the
    non-reactive monomer-monomer part (the excluded volume r < r_t plus
    the outer pair correlation)."""
    f = lambda r: float(pmf(r, p, T, n_switch)[0])
    if r_top is None:
        r_top = _golden(lambda r: -f(r), *R_TOP_SEARCH)
    K = K_at(p, T, r_top, n_switch)
    edges = [r_top, p.r_0, 1.3, 1.6, 2.0, p.r_c]
    outer = _integrate(lambda r: r * r * (math.exp(-f(r) / T) - 1.0), edges, 32)
    B2_MM = 2.0 * math.pi * r_top ** 3 / 3.0 - 2.0 * math.pi * outer
    return {"B2": B2_MM - K, "B2_MM": B2_MM, "K": K}


def tst_rates(p: Params, rt: float, K: float, T: float = 1.0, n_switch: int = 48, mass: float = 1.0):
    """Transition-state association rate constant k_f (dρ_D/dt = k_f ρ_M^2 - k_b ρ_D).

    Two versions:
    * 'com': the HTML generator's prefactor, relative radial speed of two
      point masses m (reduced mass m/2): k_f = 2 pi r_t^2 e^{-w(r_t)/T} sqrt(T/(pi m)) * ... ;
    * 'site': the reaction coordinate is the A-A distance. For a rigid
      two-site monomer (m/2 + m/2, bond length 1, I = m/4), the velocity of
      site A along a unit vector u at angle theta to n is Gaussian with
      variance (T/m)(1 + sin^2 theta) = (T/m)(2 - xi^2). The relative radial
      A-A speed therefore has variance (T/m)(4 - xi1^2 - xi2^2), averaged
      with the Boltzmann weight over the orientations at r_t.
    """
    s_site = lambda x1, x2: np.sqrt((4.0 - x1 * x1 - x2 * x2) * T / mass)
    lz, aux = boltzmann_average(rt, p, T, n_switch, extra=s_site)
    ew = math.exp(lz)  # exp(-w(rt)/T)
    pref = 2.0 * math.pi * rt * rt * ew / math.sqrt(2.0 * math.pi)
    kf_com = pref * math.sqrt(2.0 * T / mass)
    kf_site = pref * aux["extra"]
    return {"kf_tst_com": kf_com, "kf_tst_site": kf_site, "kb_tst_com": kf_com / K,
            "kb_tst_site": kf_site / K, "site_over_com": kf_site / kf_com}


def composition(K: float, rho: float):
    """Ideal dilute equilibrium 2M <=> D, rho = rho_M + 2 rho_D, K = rho_D/rho_M^2."""
    if rho == 0:
        return {"rho_M": 0.0, "rho_D": 0.0, "f_units_in_dimers": 0.0, "x_dimer_particles": 0.0}
    rm = (math.sqrt(1.0 + 8.0 * K * rho) - 1.0) / (4.0 * K)
    rd = (rho - rm) / 2.0
    return {"rho_M": rm, "rho_D": rd, "f_units_in_dimers": 2 * rd / rho,
            "x_dimer_particles": rd / (rm + rd)}


def shape_checks(p: Params, n: int = 20001):
    """Validity of the bond potential and the PMF shape."""
    r2 = np.linspace(p.r_b, p.r_h, n)[1:-1]
    r3 = np.linspace(p.r_h, p.r_0, n)[1:-1]
    mono2 = bool(np.all(dUb(r2, p) >= -1e-12))
    mono3 = bool(np.all(dUb(r3, p) <= 1e-12))
    return {"alpha1_ok": bool(0.0 < p.alpha1 < 20.0), "alpha2_ok": bool(0.0 < p.alpha2 < 20.0),
            "inner_branch_monotonic": mono2, "outer_branch_monotonic": mono3,
            "u_h_above_minima": bool(p.u_h > max(-p.eps_b, p.u_0)),
            "trimer_geometry_excluded": bool(p.theta_out_deg <= 30.0 + 1e-12)}


def pmf_extrema(p: Params, T: float = 1.0, n_switch: int = 48, lo=0.5, hi=None, n=1401):
    hi = hi or p.r_0
    r = np.linspace(lo, hi, n)
    w = pmf(r, p, T, n_switch)
    dw = np.diff(w)
    sgn = np.sign(dw)
    sgn[sgn == 0] = 1
    changes = np.nonzero(np.diff(sgn))[0]
    minima = [float(r[i + 1]) for i in changes if sgn[i] < 0 < sgn[i + 1]]
    maxima = [float(r[i + 1]) for i in changes if sgn[i] > 0 > sgn[i + 1]]
    return minima, maxima


def profiles(p: Params, T: float = 1.0, n_switch: int = 48):
    r = np.round(np.arange(0.52, 2.5001, 0.002), 6)
    w = pmf(r, p, T, n_switch)
    G = np.array([boltzmann_average(x, p, T, n_switch)[1]["G"] for x in r])
    xi = np.linspace(p.cos_out - 0.02, 1.0, 241)
    return {"radial": {"r": r.tolist(), "U0": U0(r, p).tolist(), "Ub": Ub(r, p).tolist(),
                       "w": w.tolist(), "mean_G1G2": G.tolist()},
            "angular": {"xi": xi.tolist(), "theta_deg": np.degrees(np.arccos(np.clip(xi, -1, 1))).tolist(),
                        "g": g_switch(xi, p).tolist()}}


def quadrature_convergence(p: Params, T: float = 1.0):
    a = observables(p, T, n_switch=48, n_r=24)
    b = observables(p, T, n_switch=96, n_r=48)
    return {"rel_dK": abs(a.K - b.K) / b.K, "abs_ddW": abs(a.dW - b.dW), "abs_dD": abs(a.D_act - b.D_act),
            "n_switch": [48, 96], "n_r": [24, 48]}
