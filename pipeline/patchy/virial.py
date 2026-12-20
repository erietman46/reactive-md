"""Second-virial theory of the associating monomer-dimer gas (reduced units,
k_B T = 1 at T = 1).

Chemical picture (Hill): a pair of monomers with A-A distance below the
barrier top r_t is one dimer; everything else is a physical interaction.
To second order in the species densities rho_M, rho_D (free energy per
volume  sum_i rho_i (ln rho_i - 1 - ln q_i) + sum_ij B_ij rho_i rho_j):

    beta P      = rho_M + rho_D + B_MM rho_M^2 + 2 B_MD rho_M rho_D + B_DD rho_D^2
    beta mu_i   = ln(rho_i / q_i) + 2 sum_j B_ij rho_j
    2 mu_M = mu_D  =>  ln(rho_D / rho_M^2) = ln K + rho_M (4 B_MM - 2 B_MD) + rho_D (4 B_MD - 2 B_DD)

with K the dilute-limit equilibrium constant of the design (the bound-pair
integral) and the B_ij the *physical* second virial coefficients:

* B_MM = (2 pi / 3) r_t^3 - 2 pi int_{r_t} r^2 (exp(-w) - 1) dr (the bound
  region is excluded: it is the dimer), from patchy.models.second_virial;
* B_MD, B_DD: -1/2 times the volume integral of the Mayer function between a
  monomer (dimer) and a dimer, averaged over monomer orientations and over the
  Boltzmann distribution of dimer conformations (bound region), computed here
  by Monte Carlo with the full site-site potential (patchy.potential).

The low-k structure factor of the unit centres follows from the pressure:
S(0) = (d beta P / d rho)^-1, rho = rho_M + 2 rho_D the unit density; the
ideal associating gas gives S(0) = (rho_M + 4 rho_D) / rho = 1 + f_units.
"""
from __future__ import annotations

import math

import numpy as np

from . import models
from .potential import Params, site_energy


def _cap(axis, cos_max, n, rng):
    """n unit vectors uniform on the cap of half-angle acos(cos_max) around axis (3,)."""
    c = rng.uniform(cos_max, 1.0, n)
    s = np.sqrt(1 - c * c)
    ph = rng.uniform(0, 2 * math.pi, n)
    v = np.stack([s * np.cos(ph), s * np.sin(ph), c], axis=-1)
    a = np.asarray(axis, float)
    if np.allclose(a, [0, 0, 1]):
        return v
    if np.allclose(a, [0, 0, -1]):
        return v * np.array([1, 1, -1])
    raise ValueError("axis must be +z or -z")


def _unit(n, rng):
    v = rng.normal(size=(n, 3))
    return v / np.linalg.norm(v, axis=1, keepdims=True)


def _rotations(n, rng):
    """n uniformly random rotation matrices (n, 3, 3) from unit quaternions."""
    q = rng.normal(size=(n, 4))
    q /= np.linalg.norm(q, axis=1, keepdims=True)
    w, x, y, z = q.T
    return np.stack([
        np.stack([1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)], -1),
        np.stack([2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)], -1),
        np.stack([2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)], -1)], 1)


def dimer_pool(p: Params, rt: float, n: int, rng, r_lo: float = 0.4):
    """Bound-pair conformations in the frame of their A-A midpoint (A sites on
    the z axis), drawn from the Boltzmann distribution exp(-U) restricted to
    R < r_t by sampling importance resampling: proposals uniform in the shell
    r_lo < R < r_t and with each patch uniform in its switch cone (outside it
    the bound pair is a repulsive core, exp(-U) < 1e-8), weighted by exp(-U).

    Returns the four site positions (n, 4, 3) [aA, aB, bA, bB], the effective
    number of proposals, and the bound-pair integral K estimated from the same
    proposals (a check of the sampling against the design K)."""
    m = 8 * n
    u = rng.uniform(r_lo ** 3, rt ** 3, m)
    R = np.cbrt(u)
    a = np.zeros((m, 3))
    a[:, 2] = -R / 2
    b = np.zeros((m, 3))
    b[:, 2] = R / 2
    na = _cap([0, 0, 1], p.cos_out, m, rng)
    nb = _cap([0, 0, -1], p.cos_out, m, rng)
    U = site_energy(a, a + na, b, b + nb, p)
    w = np.exp(-(U - U.min()))
    vol = 4 / 3 * math.pi * (rt ** 3 - r_lo ** 3)
    frac = (1 - p.cos_out) / 2
    ew = np.exp(-U)
    # K = 2 pi int_0^rt r^2 exp(-w) dr = (1/2) int exp(-w) d^3R (a pair counted once)
    K = 0.5 * vol * frac * frac * ew.mean()
    K_se = 0.5 * vol * frac * frac * ew.std(ddof=1) / math.sqrt(m)
    ess = w.sum() ** 2 / (w * w).sum()
    idx = rng.choice(m, size=n, p=w / w.sum())
    sites = np.stack([a[idx], a[idx] + na[idx], b[idx], b[idx] + nb[idx]], axis=1)
    return sites, float(ess), float(K), float(K_se)


def _mayer_mean(beta_u):
    f = np.expm1(-beta_u)
    return float(f.mean()), float(f.std(ddof=1) / math.sqrt(len(f)))


def b_mm_mc(p: Params, rt: float, n: int, rng, radius: float | None = None):
    """Physical B_MM by Monte Carlo (the bound region R < r_t counts as excluded):
    a check of the quadrature in patchy.models.second_virial."""
    radius = radius or p.r_c
    x = _unit(n, rng) * np.cbrt(rng.uniform(0, radius ** 3, n))[:, None]
    n1, n2 = _unit(n, rng), _unit(n, rng)
    zero = np.zeros((n, 3))
    U = site_energy(zero, n1, x, x + n2, p)
    f = np.where(np.linalg.norm(x, axis=1) < rt, -1.0, np.expm1(-U))
    vol = 4 / 3 * math.pi * radius ** 3
    return -0.5 * vol * f.mean(), 0.5 * vol * f.std(ddof=1) / math.sqrt(n)


def b_md_mc(p: Params, dimers, n: int, rng):
    """Physical monomer-dimer B_MD: -1/2 int <f> over the monomer position (A
    site uniform in a sphere around the dimer midpoint that holds every
    configuration within the cutoff of both A sites) and orientation."""
    radius = p.r_c + 0.5 + 0.05
    k = rng.integers(0, len(dimers), n)
    d = dimers[k]
    x = _unit(n, rng) * np.cbrt(rng.uniform(0, radius ** 3, n))[:, None]
    nm = _unit(n, rng)
    U = site_energy(d[:, 0], d[:, 1], x, x + nm, p) + site_energy(d[:, 2], d[:, 3], x, x + nm, p)
    f, se = _mayer_mean(U)
    vol = 4 / 3 * math.pi * radius ** 3
    return -0.5 * vol * f, 0.5 * vol * se


def b_dd_mc(p: Params, dimers, n: int, rng):
    """Physical dimer-dimer B_DD: the second dimer randomly rotated, its
    midpoint uniform in a sphere that holds every configuration within the
    cutoff of any A-A pair."""
    radius = p.r_c + 1.0 + 0.05
    d1 = dimers[rng.integers(0, len(dimers), n)]
    d2 = dimers[rng.integers(0, len(dimers), n)]
    rot = _rotations(n, rng)
    x = _unit(n, rng) * np.cbrt(rng.uniform(0, radius ** 3, n))[:, None]
    d2 = np.einsum("nij,nkj->nki", rot, d2) + x[:, None, :]
    U = np.zeros(n)
    for i in (0, 2):
        for j in (0, 2):
            U += site_energy(d1[:, i], d1[:, i + 1], d2[:, j], d2[:, j + 1], p)
    f, se = _mayer_mean(U)
    vol = 4 / 3 * math.pi * radius ** 3
    return -0.5 * vol * f, 0.5 * vol * se


def mixture_virials(model: dict, n: int = 2_000_000, n_dimers: int = 200_000, seed: int = 1) -> dict:
    """B_MM (quadrature and Monte Carlo), B_MD, B_DD (Monte Carlo, with
    standard errors) and the Monte Carlo check of K of one database model."""
    p = Params(eps_b=model["params"]["eps_b"], u_h=model["params"]["u_h"])
    rt = model["rt"]
    rng = np.random.default_rng(seed)
    quad = models.second_virial(p, r_top=rt)
    dimers, ess, K_mc, K_se = dimer_pool(p, rt, n_dimers, rng)
    bmm, bmm_se = b_mm_mc(p, rt, n, rng)
    bmd, bmd_se = b_md_mc(p, dimers, n, rng)
    bdd, bdd_se = b_dd_mc(p, dimers, n, rng)
    return {"model": model["id"], "K_design": model["K"], "K_quadrature": quad["K"], "K_mc": K_mc, "K_mc_se": K_se,
            "dimer_ess": ess, "B_MM": quad["B2_MM"], "B_MM_mc": bmm, "B_MM_mc_se": bmm_se,
            "B_MD": bmd, "B_MD_se": bmd_se, "B_DD": bdd, "B_DD_se": bdd_se,
            "samples": n, "dimer_samples": n_dimers, "seed": seed}


def species(K: float, B: dict, rho: float, ideal: bool = False, tol: float = 1e-14) -> dict:
    """rho_M, rho_D at unit density rho from the mass action law with the
    second-order activity coefficients (ideal=True: without them)."""
    bmm, bmd, bdd = (0.0, 0.0, 0.0) if ideal else (B["B_MM"], B["B_MD"], B["B_DD"])
    rm = rho
    for _ in range(200):
        rd = 0.0
        for _ in range(100):  # rho_D appears in its own activity correction
            new = K * rm * rm * math.exp(rm * (4 * bmm - 2 * bmd) + rd * (4 * bmd - 2 * bdd))
            if abs(new - rd) < tol * max(new, 1e-300):
                rd = new
                break
            rd = new
        g = rm + 2 * rd - rho
        if abs(g) < tol * rho:
            break
        rm -= g / (1 + 4 * rd / rm)  # Newton on rho_M (rho_D ~ rm^2)
        rm = max(rm, 1e-300)
    return {"rho_M": rm, "rho_D": rd}


def beta_p(rm: float, rd: float, B: dict) -> float:
    return rm + rd + B["B_MM"] * rm * rm + 2 * B["B_MD"] * rm * rd + B["B_DD"] * rd * rd


def associating_gas(K: float, B: dict, rho: float, h: float = 1e-6) -> dict:
    """Second-virial predictions at unit density rho: composition, apparent
    equilibrium constant K_app = rho_D / rho_M^2, compressibility factor
    Z = beta P / rho, S(0) = (d beta P / d rho)^-1, each also normalised by its
    ideal associating-gas value (same K, all B_ij = 0)."""
    s = species(K, B, rho)
    si = species(K, B, rho, ideal=True)
    rm, rd = s["rho_M"], s["rho_D"]

    def bp(r):
        q = species(K, B, r)
        return beta_p(q["rho_M"], q["rho_D"], B)

    dp = (bp(rho * (1 + h)) - bp(rho * (1 - h))) / (2 * rho * h)
    S0 = 1 / dp
    S0_ideal = (si["rho_M"] + 4 * si["rho_D"]) / rho
    Z = beta_p(rm, rd, B) / rho
    Z_ideal = (si["rho_M"] + si["rho_D"]) / rho
    return {"rho": rho, "rho_M": rm, "rho_D": rd, "f_units": 2 * rd / rho, "f_units_ideal": 2 * si["rho_D"] / rho,
            "K_app_over_K": rd / (rm * rm) / K, "Z": Z, "Z_ideal": Z_ideal, "Z_over_ideal": Z / Z_ideal,
            "S0": S0, "S0_ideal": S0_ideal, "S0_over_ideal": S0 / S0_ideal,
            "dlnKapp_drho_0": 4 * B["B_MM"] - 2 * B["B_MD"]}
