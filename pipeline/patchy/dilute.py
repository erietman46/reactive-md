"""Dilute-gas reference for the self-diffusion coefficient: an independent
check of the Chapman-Enskog (CE) baseline used in the Stage-3 report.

Three parts, all for the potentials of the production runs unchanged:

1. Collision integrals of a central potential by classical scattering, with
   a numerical method independent of patchy/collision.py (adaptive
   quadrature in the turning-point variable, explicit orbiting and cutoff
   breakpoints), validated against the Lennard-Jones (12-6) tables of
   Monchick and Mason (1961) / Hirschfelder, Curtiss and Bird as tabulated in
   Cantera (src/transport/MMCollisionInt.cpp, delta* = 0 column).

2. The first approximation of the self-diffusion coefficient of rigid
   two-site monomers (the production mechanics: m_A = m_B = 1/2, |AB| = 1,
   the LJ core acting between the A sites only, so the force centre sits
   1/2 away from the centre of mass), and of the monomer-dimer mixture, by
   Monte Carlo over binary classical trajectories. With the velocity as the
   only trial function, the first CE approximation of the tracer diffusion
   coefficient of species i is

       D_i^[1] = k T / (m_i sum_j nu_ij),
       nu_ij   = n_j < g b-integral of -(mu/m_i)^2 g . dg > / (3 k T / m_i),

   (g the relative velocity of the centres of mass before the encounter, dg
   its change, mu the reduced mass, <> over the equilibrium distribution of
   velocities, orientations and angular velocities, flux-weighted; the
   centre-of-mass velocity of the pair drops out). For spheres this is
   exactly n D^[1] = 3 T / (8 m Omega^(1,1)); the code is checked against
   part 1 in that limit.

3. Helpers to compare with MD of the same potentials without chemistry.

Reduced units throughout (sigma = epsilon = m_monomer = k_B = 1).
"""

from __future__ import annotations

import math

import numpy as np
from scipy import integrate, optimize

# ------------------------------------------------------------ potentials


def lj_full(r):
    """Untruncated LJ (scalar or array)."""
    if isinstance(r, float):
        q = r ** -6
        return 4.0 * (q * q - q)
    r = np.asarray(r, float)
    return 4.0 * (r ** -12 - r ** -6)


def lj_ts(rc=2.5):
    """LJ truncated at rc and shifted in energy (the production U0)."""
    uc = 4.0 * (rc ** -12 - rc ** -6)

    def phi(r):
        if isinstance(r, float):
            if r >= rc:
                return 0.0
            q = r ** -6
            return 4.0 * (q * q - q) - uc
        r = np.asarray(r, float)
        return np.where(r < rc, 4.0 * (r ** -12 - r ** -6) - uc, 0.0)

    phi.rc = rc
    return phi


lj_full.rc = None


def hard_sphere_omega(l, s, T, mu):
    """Omega^(l,s) of hard spheres of diameter 1 (the reduced-integral unit)."""
    return math.sqrt(T / (2 * math.pi * mu)) * math.factorial(s + 1) / 2 * (1 - (1 + (-1) ** l) / (2 * (1 + l))) * math.pi


# ------------------------------------------------------------ scattering


def _outer_turning_point(phi, b, E):
    """Outermost root of F(r) = 1 - b^2/r^2 - phi(r)/E (the classical turning
    point): scanned inward on a geometric grid from well outside the range,
    then bracketed (brentq)."""
    def F(r):
        return 1.0 - (b / r) ** 2 - phi(float(r)) / E
    r_hi = max(4.0 * max(b, 1.0), 12.0)
    grid = np.geomspace(r_hi, 0.3, 4000)
    prev = grid[0]
    for r in grid[1:]:
        if F(r) <= 0.0:
            return optimize.brentq(F, r, prev, xtol=1e-15, rtol=1e-15, maxiter=200)
        prev = r
    raise RuntimeError("no turning point")


def deflection(phi, b, E):
    """chi(b, E) = pi - 2 b int_0^{u_m} du / sqrt(1 - b^2 u^2 - phi(1/u)/E),
    u = 1/r, with u = u_m (1 - s^2) (regular integrand at the turning point)
    and a breakpoint at the cutoff of a truncated potential."""
    if b == 0.0:
        return math.pi
    rc = getattr(phi, "rc", None)
    if rc is not None and b >= rc:
        return 0.0  # the pair never comes inside the cutoff
    rm = _outer_turning_point(phi, b, E)
    um = 1.0 / rm

    def f(s):
        u = um * (1.0 - s * s)
        if u <= 0.0:
            return 0.0
        G = 1.0 - (b * u) ** 2 - phi(1.0 / u) / E
        return 2.0 * um * s / math.sqrt(max(G, 1e-300))

    pts = []
    if rc is not None and rm < rc:
        pts.append(math.sqrt(1.0 - (1.0 / rc) / um))
    val, _ = integrate.quad(f, 0.0, 1.0, points=pts or None, limit=400, epsabs=1e-11, epsrel=1e-10)
    return math.pi - 2.0 * b * val


def orbiting_b(phi, E):
    """Impact parameter of orbiting at energy E (None above the critical
    energy): the effective potential phi + E b^2/r^2 has a maximum = E."""
    def peak(b):
        r = np.geomspace(0.9, 4.0, 3000)
        v = phi(r) + E * b * b / r ** 2
        dv = np.diff(v)  # the local maximum outside the repulsive wall
        idx = np.nonzero((dv[:-1] > 0) & (dv[1:] <= 0))[0]
        if len(idx) == 0:
            return None
        k = idx[-1] + 1
        res = optimize.minimize_scalar(lambda x: -(phi(float(x)) + E * b * b / x ** 2),
                                       bracket=(r[k - 1], r[k], r[k + 1]))
        return -res.fun
    bs = np.linspace(0.8, 3.0, 400)
    vals = [peak(b) for b in bs]
    for k in range(len(bs) - 1):
        a, c = vals[k], vals[k + 1]
        if a is not None and c is not None and (a - E) * (c - E) < 0:
            return optimize.brentq(lambda b: peak(b) - E, bs[k], bs[k + 1], xtol=1e-13)
    return None


def cross_sections(phi, E, b_far=12.0):
    """Q^(1)(E), Q^(2)(E) = 2 pi int (1 - cos^l chi) b db, adaptive in b with
    breakpoints at orbiting and at the cutoff; for the untruncated potential
    to b_far (the integrand falls as b^-11)."""
    rc = getattr(phi, "rc", None)
    top = rc if rc is not None else b_far
    pts = [x for x in (orbiting_b(phi, E), 1.0, 1.5, 2.0, 2.5, 3.0) if x is not None and 0 < x < top]
    pts = sorted(set(pts))
    out = []
    for l in (1, 2):
        def f(b):
            return (1.0 - math.cos(deflection(phi, b, E)) ** l) * b
        edges = [0.0] + pts + [top]
        tot = 0.0
        for a, c in zip(edges[:-1], edges[1:]):
            v, _ = integrate.quad(f, a, c, limit=300, epsabs=1e-10, epsrel=1e-8)
            tot += v
        out.append(2 * math.pi * tot)
    return tuple(out)


def omega_integrals(phi, T=1.0, m=1.0, nx=64, x_max=40.0):
    """Omega^(l,s) for (1,1), (1,2), (1,3), (2,2), (2,3), reduced by the
    hard-sphere values; x = E/T, Omega^(l,s) = sqrt(T/(2 pi mu)) * 1/2 int
    e^-x x^(s+1) Q^(l)(x T) dx (Gauss-Legendre on sqrt(x), so that the
    low-energy orbiting region is resolved)."""
    mu = m / 2.0
    y, w = np.polynomial.legendre.leggauss(nx)
    ymax = math.sqrt(x_max)
    y = 0.5 * ymax * (y + 1.0)
    w = 0.5 * ymax * w
    x = y * y
    Q = np.array([cross_sections(phi, xi * T) for xi in x])
    pref = math.sqrt(T / (2 * math.pi * mu))
    om, red = {}, {}
    for (l, s) in [(1, 1), (1, 2), (1, 3), (2, 2), (2, 3)]:
        # dx = 2 y dy
        om[(l, s)] = pref * 0.5 * float(np.sum(w * 2 * y * np.exp(-x) * x ** (s + 1) * Q[:, l - 1]))
        red[(l, s)] = om[(l, s)] / hard_sphere_omega(l, s, T, mu)
    return om, red, {"x": x.tolist(), "Q1": Q[:, 0].tolist(), "Q2": Q[:, 1].tolist()}


def q_table(phi, E_grid, processes=1):
    """Q^(1), Q^(2) on an energy grid (independent of T: reused for every
    temperature)."""
    if processes > 1:
        from multiprocessing import Pool
        with Pool(processes) as pool:
            Q = pool.starmap(cross_sections, [(phi, float(E)) for E in E_grid])
    else:
        Q = [cross_sections(phi, float(E)) for E in E_grid]
    return np.array(Q)


def omega_from_table(E_grid, Q, T, m=1.0, n_gauss=200, x_max=60.0):
    """Omega^(l,s) at temperature T from Q(E) tabulated on E_grid: cubic
    spline of ln Q in ln E (power-law continuation below the grid, where the
    weight x^(s+1) e^-x is negligible), Gauss-Legendre in y = sqrt(x)."""
    from scipy.interpolate import CubicSpline
    lnE = np.log(E_grid)
    mu = m / 2.0
    y, w = np.polynomial.legendre.leggauss(n_gauss)
    ymax = math.sqrt(x_max)
    y = 0.5 * ymax * (y + 1.0)
    w = 0.5 * ymax * w
    x = y * y
    Ex = np.clip(x * T, E_grid[0], E_grid[-1])
    om, red = {}, {}
    for l in (1, 2):
        sp = CubicSpline(lnE, np.log(Q[:, l - 1]))
        Qx = np.exp(sp(np.log(Ex)))
        lo = x * T < E_grid[0]
        if np.any(lo):  # Q ~ E^p below the grid, p from the first two points
            p_ = (math.log(Q[1, l - 1]) - math.log(Q[0, l - 1])) / (lnE[1] - lnE[0])
            Qx[lo] = Q[0, l - 1] * (x[lo] * T / E_grid[0]) ** p_
        for s in ((1, 2, 3) if l == 1 else (2, 3)):
            om[(l, s)] = math.sqrt(T / (2 * math.pi * mu)) * 0.5 * float(np.sum(w * 2 * y * np.exp(-x) * x ** (s + 1) * Qx))
            red[(l, s)] = om[(l, s)] / hard_sphere_omega(l, s, T, mu)
    return om, red


def ce_transport(om, red, T=1.0, m=1.0):
    """CE first and (Kihara) second approximations; n D, eta, lambda_trans."""
    Es = red[(2, 3)] / red[(2, 2)]
    As = red[(2, 2)] / red[(1, 1)]
    Cs = red[(1, 2)] / red[(1, 1)]
    nD1 = 3 * T / (8 * m * om[(1, 1)])
    f_D = 1 + (6 * Cs - 5) ** 2 / (16 * As + 40)
    eta1 = 5 * T / (8 * om[(2, 2)])
    f_eta = 1 + 3 / 196 * (8 * Es - 7) ** 2
    return {"Omega11*": red[(1, 1)], "Omega12*": red[(1, 2)], "Omega13*": red[(1, 3)], "Omega22*": red[(2, 2)],
            "Omega23*": red[(2, 3)], "A*": As, "C*": Cs, "E*": Es, "nD_1": nD1, "f_D": f_D, "nD_2": nD1 * f_D,
            "eta_1": eta1, "f_eta": f_eta, "eta_2": eta1 * f_eta}


# ------------------------------------------------- rigid-body trajectories


class Body:
    """A rigid linear body: LJ centres at positions `sites` along its axis
    (relative to the centre of mass), total mass M, moment of inertia I
    about the centre of mass (perpendicular to the axis)."""

    def __init__(self, name, sites, M, I):
        self.name, self.sites, self.M, self.I = name, np.asarray(sites, float), float(M), float(I)


def monomer_body(m_a=0.5, m_b=0.5, l=1.0):
    """Production monomer: centre A carries the LJ core; B carries mass only
    (no force on B for a nonreactive pair)."""
    M = m_a + m_b
    x_a = -m_b / M * l  # A relative to the centre of mass, along n = A->B
    return Body("monomer", [x_a], M, m_a * m_b / M * l * l)


def point_body():
    return Body("point", [0.0], 1.0, 0.0)


def dimer_body(r_bond=0.6, l=1.0, m=0.5):
    """A lasting dimer as a rigid linear body: A1 at 0, A2 at r_bond on the
    axis; the patch axes point at the partner (xi = 1), so B1 = A1 + l and
    B2 = A2 - l. Sites A1, A2 carry the LJ cores; four masses m."""
    xs = np.array([0.0, r_bond, l, r_bond - l])  # A1, A2, B1, B2
    com = xs.mean()
    x = xs - com
    return Body("dimer", [x[0], x[1]], 4 * m, float(m * np.sum(x * x)))


def _random_unit(rng, n):
    v = rng.normal(size=(n, 3))
    return v / np.linalg.norm(v, axis=1)[:, None]


def _perp_omega(rng, nvec, I, T):
    """Angular velocity of a linear rotor in equilibrium: two components
    perpendicular to the axis, each N(0, T/I)."""
    if I == 0.0:
        return np.zeros_like(nvec)
    w = rng.normal(size=nvec.shape) * math.sqrt(T / I)
    return w - np.sum(w * nvec, axis=1)[:, None] * nvec


def _site_positions(R, n, body):
    """(n_traj, n_sites, 3) positions of the force centres."""
    return R[:, None, :] + n[:, None, :] * body.sites[None, :, None]


def _forces(Ra, na, A, Rb, nb, B, phi_force):
    """Total force on B's centre of mass and the torques on A and B."""
    pa = _site_positions(Ra, na, A)
    pb = _site_positions(Rb, nb, B)
    d = pb[:, None, :, :] - pa[:, :, None, :]  # (n, sa, sb, 3) from a-site to b-site
    r = np.linalg.norm(d, axis=-1)
    fmag = phi_force(r)  # -dphi/dr: positive = repulsive
    f_on_b = (fmag / r)[..., None] * d  # force on the b-site from the a-site
    Fb = f_on_b.sum(axis=(1, 2))
    fb_site = f_on_b.sum(axis=1)  # (n, sb, 3)
    fa_site = -f_on_b.sum(axis=2)  # (n, sa, 3)
    arm_a = na[:, None, :] * A.sites[None, :, None]
    arm_b = nb[:, None, :] * B.sites[None, :, None]
    tau_a = np.cross(arm_a, fa_site).sum(axis=1)
    tau_b = np.cross(arm_b, fb_site).sum(axis=1)
    return Fb, tau_a, tau_b


def _rotate(n, w, dt):
    """Free rotation of the axis n about its perpendicular angular velocity w
    for dt (scalar or per row): exact, n' = n cos(|w| dt) + (w^ x n) sin(|w| dt);
    w itself is constant in free rotation of a linear rotor."""
    om = np.linalg.norm(w, axis=1)
    th = om * dt
    k = np.where(om[:, None] > 0, w / np.where(om > 0, om, 1.0)[:, None], 0.0)
    out = n * np.cos(th)[:, None] + np.cross(k, n) * np.sin(th)[:, None]
    return out / np.linalg.norm(out, axis=1)[:, None]


def lj_ts_force(rc=2.5):
    def f(r):
        q = r ** -6
        return np.where(r < rc, 24.0 * (2 * q * q - q) / r, 0.0)
    return f


def lj_full_force(r):
    q = r ** -6
    return 24.0 * (2 * q * q - q) / r


def collision_mc(A, B, n_traj=20000, T=1.0, rng=None, phi_force=None, reach=2.5, dt=5e-4, chunk=4000,
                 t_cap=400.0):
    """Flux-weighted binary collisions of body A (tracer) with body B at
    temperature T: the Monte Carlo estimate of

        k_AB = < g int d^2b Y >_Maxwell,   Y = -(mu/M_A)^2 g . dg,

    with nu_AB = n_B k_AB / (3 T / M_A) and D_A^[1] = T / (M_A sum_B nu_AB).
    Sampling: relative speed from the flux-weighted Maxwellian (x = mu g^2/2T
    ~ Gamma(2, 1)), so that <g H>_Maxwell = <g>_Maxwell <H>_flux; impact
    parameter uniform on the disc of radius s_max = reach + the largest site
    offsets of A and B (beyond it no pair of force centres comes inside the
    cutoff, so Y = 0); isotropic orientations and Maxwellian angular
    velocities (free rotation keeps them in equilibrium until the encounter).
    Integration: velocity Verlet for the relative translation, kicks of the
    perpendicular angular velocities and exact free rotation of the axes.
    A trajectory ends once the centres are farther than the start distance
    and receding; one still bound after t_cap is counted (n_capped) and kept
    with its current dg."""
    rng = rng or np.random.default_rng(1)
    phi_force = phi_force or lj_ts_force(reach)
    mu = A.M * B.M / (A.M + B.M)
    off = float(np.max(np.abs(A.sites))) + float(np.max(np.abs(B.sites)))
    s_max = reach + off
    start = s_max + 0.05
    area = math.pi * s_max ** 2
    ys, errs, n_capped, n_done, t_sim = [], [], 0, 0, []
    while n_done < n_traj:
        n = min(chunk, n_traj - n_done)
        n_done += n
        x = rng.gamma(2.0, 1.0, size=n)
        g = np.sqrt(2 * T * x / mu)
        bb = s_max * np.sqrt(rng.random(n))
        ph = 2 * math.pi * rng.random(n)
        z0 = np.sqrt(start ** 2 - bb ** 2)
        r = np.stack([bb * np.cos(ph), bb * np.sin(ph), -z0], axis=1)  # B relative to A
        v = np.zeros((n, 3))
        v[:, 2] = g
        na, nb = _random_unit(rng, n), _random_unit(rng, n)
        wa, wb = _perp_omega(rng, na, A.I, T), _perp_omega(rng, nb, B.I, T)
        v0 = v.copy()
        E0 = _energy(v, wa, wb, A, B, mu)
        Ra = np.zeros((n, 3))
        F, ta, tb = _forces(Ra, na, A, r, nb, B, phi_force)
        t = np.zeros(n)
        idx = np.arange(n)
        h = dt
        while len(idx):
            v[idx] += 0.5 * h * F[idx] / mu
            if A.I > 0:
                wa[idx] += 0.5 * h * _perp(ta[idx], na[idx]) / A.I
            if B.I > 0:
                wb[idx] += 0.5 * h * _perp(tb[idx], nb[idx]) / B.I
            r[idx] += h * v[idx]
            if A.I > 0:
                na[idx] = _rotate(na[idx], wa[idx], h)
            if B.I > 0:
                nb[idx] = _rotate(nb[idx], wb[idx], h)
            F[idx], ta[idx], tb[idx] = _forces(Ra[idx], na[idx], A, r[idx], nb[idx], B, phi_force)
            v[idx] += 0.5 * h * F[idx] / mu
            if A.I > 0:
                wa[idx] += 0.5 * h * _perp(ta[idx], na[idx]) / A.I
            if B.I > 0:
                wb[idx] += 0.5 * h * _perp(tb[idx], nb[idx]) / B.I
            t[idx] += h
            ri, vi = r[idx], v[idx]
            fin = (np.einsum("ij,ij->i", ri, ri) > start * start) & (np.einsum("ij,ij->i", ri, vi) > 0)
            cap = t[idx] > t_cap
            n_capped += int(np.sum(cap & ~fin))
            idx = idx[~(fin | cap)]
        E1 = _energy(v, wa, wb, A, B, mu)
        dg = v - v0
        ys.append(-(mu / A.M) ** 2 * np.einsum("ij,ij->i", v0, dg) * area)
        errs.append((E1 - E0) / T)
        t_sim.append(t)
    y = np.concatenate(ys)
    err = np.concatenate(errs)
    mean_g = math.sqrt(8 * T / (math.pi * mu))
    k = mean_g * float(np.mean(y))
    k_se = mean_g * float(np.std(y, ddof=1)) / math.sqrt(len(y))
    return {"tracer": A.name, "bath": B.name, "n": int(len(y)), "k": k, "k_se": k_se, "mu": mu, "s_max": s_max,
            "dt": dt, "n_capped": n_capped, "energy_error_rms": float(np.sqrt(np.mean(err ** 2))),
            "energy_error_max": float(np.max(np.abs(err))), "t_mean": float(np.mean(np.concatenate(t_sim)))}


def first_approx_D(k, M, n_bath, T=1.0):
    """D^[1] = T / (M nu), nu = sum n_B k_AB / (3T/M): k and n_bath dicts."""
    nu = sum(n_bath[b] * k[b] for b in k) / (3 * T / M)
    return T / (M * nu)


def _perp(tau, n):
    return tau - np.sum(tau * n, axis=1)[:, None] * n


def _energy(v, wa, wb, A, B, mu):
    """Kinetic energy of relative translation and rotation (the potential is
    zero at the start and at the end: both outside the reach)."""
    return 0.5 * mu * np.sum(v * v, axis=1) + 0.5 * A.I * np.sum(wa * wa, axis=1) + 0.5 * B.I * np.sum(wb * wb, axis=1)
