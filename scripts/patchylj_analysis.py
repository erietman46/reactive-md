#!/usr/bin/env python3
"""Analyses of the single-bond PatchyLJ potential before MD (reduced units,
sigma = epsilon = k_B T = 1 unless said otherwise).

    alignment    the Boltzmann averages over the two patch orientations at
                 fixed centre distance r (the quadrature of the PMF):
                 <G_i G_j>_r, the residual core energy <(1 - w) U0>_r, the
                 residual core stiffness <(1 - w) U0''>_r against the total
                 radial stiffness <(1 - w) U0'' + w Ub''>_r, the angular
                 force dU/dtheta and curvature d2U/dtheta2 (mean, RMS and
                 upper quantiles: the rare stiff configurations), and the
                 periods of the radial and angular modes they imply.
    trimers      three monomers: the lowest energies of trimers (a third
                 molecule within r_bar of a bonded pair, random starts and
                 gradient descent over all positions and orientations,
                 symmetric and nonsymmetric) against a dimer plus a free
                 monomer, and the configurational constant K_3 = [T] / ([D]
                 [M]) of a third molecule within r_bar of a Boltzmann dimer.
    feasibility  which barriers dW can be reached at a target K with the C2
                 double well (both S-curves monotonic, alpha < 20), as a
                 function of the hump position r_h and of the patch angle;
                 the bond length, the basin and the dissociation energy of
                 every member found.

    python3 scripts/patchylj_analysis.py alignment K5 --out models/patchy_lj/analysis
    python3 scripts/patchylj_analysis.py trimers patchy:K=5,DW=7
    python3 scripts/patchylj_analysis.py feasibility --K 5 --DW 1.5 3 5 6.5 7 10

Models as in scripts/patchylj_model.py; `K5` is every member of the K5 family.
Needs numpy (matplotlib for the plots).
"""

import argparse
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import patchylj_model as plm  # noqa: E402

TW = plm.TW


def load(spec):
    """A model of scripts/patchylj_model.py, or `solve:K=..,DW=..,theta=..,
    rh=..` solved here on that geometry (r_b 0.6, dtheta 3 deg, the family
    tail)."""
    if not spec.startswith("solve:"):
        return plm.load(spec)
    want = {k.strip().upper(): float(v) for k, v in (item.split("=") for item in spec[6:].split(","))}
    geo = dict(plm.GEOMETRY, theta_max_deg=want.get("THETA", 27.0), r_h=want.get("RH", 0.85))
    p = plm.solve_k(want["K"], want["DW"], 1.0, geo, plm.FAMILY_TAIL)
    name = f"K{want['K']:g}-DW{want['DW']:g}-th{geo['theta_max_deg']:g}-rh{geo['r_h']:g}"
    return plm.model_dict(p, name, "solved by patchylj_analysis.py", tail=plm.FAMILY_TAIL)


def specs(items):
    out = []
    for item in items:
        if item.upper().startswith("K") and item[1:].replace(".", "", 1).isdigit():
            out += plm.family_specs(float(item[1:]))
        else:
            out.append(item)
    return out


# --- the orientation quadrature with derivatives ---


def switch_nodes(p, n=48):
    """The cosine nodes of one patch: c, g(c), dg/dc, d2g/dc2 and the
    probability of each (uniform cosine): the inside of the cone, the
    outside, and the Gauss-Legendre nodes of the switch."""
    c_out = math.cos(math.radians(p["theta_max_deg"] + p["dtheta_deg"]))
    c_in = math.cos(math.radians(max(0.0, p["theta_max_deg"] - p["dtheta_deg"])))
    dc = c_in - c_out
    x, w = np.polynomial.legendre.leggauss(n)
    xs = (1.0 + x) / 2.0
    c = c_out + dc * xs
    g = plm.smootherstep(xs)
    g1 = 30.0 * xs ** 2 * (1 - xs) ** 2 / dc
    g2 = 60.0 * xs * (1 - xs) * (1 - 2 * xs) / dc ** 2
    c_all = np.concatenate([[(1 + c_in) / 2, (c_out - 1) / 2], c])
    return (c_all, np.concatenate([[1.0, 0.0], g]), np.concatenate([[0.0, 0.0], g1]),
            np.concatenate([[0.0, 0.0], g2]),
            np.concatenate([[(1.0 - c_in) / 2.0, (1.0 + c_out) / 2.0], dc / 4.0 * w]))


def theta_derivatives(c, g1, g2):
    """dg/dtheta and d2g/dtheta2 from the cosine derivatives."""
    s = np.sqrt(np.maximum(0.0, 1.0 - c * c))
    return -s * g1, s * s * g2 - c * g1


def second_derivative(f, r, h=1e-4):
    return (f(r + h) - 2 * f(r) + f(r - h)) / h ** 2


def weighted_quantile(values, weights, q):
    order = np.argsort(values)
    v, w = values[order], weights[order]
    cw = np.cumsum(w)
    return float(np.interp(q * cw[-1], cw, v))


def alignment_profile(model, r, kT=1.0):
    """The orientation averages at each r (see the module)."""
    p, tail = model["patch"], plm.model_tail(model)
    c, g, g1, g2, prob = switch_nodes(p)
    dth1, dth2 = theta_derivatives(c, g1, g2)
    w = np.outer(g, g).ravel()
    pp = np.outer(prob, prob).ravel()
    # molecule i's angular derivatives (j's are the same by symmetry)
    dwi = np.outer(dth1, g).ravel()
    d2wi = np.outer(dth2, g).ravel()
    u0 = plm.core(r, tail)
    ub = np.where(r < TW, plm.bond(r, p, tail), u0)
    u0pp = second_derivative(lambda x: plm.core(x, tail), r)
    ubpp = np.where(r < TW, second_derivative(lambda x: plm.bond(x, p, tail), r), u0pp)
    out = {k: np.zeros_like(r) for k in (
        "pmf", "w", "w_1mw_u0", "res_stiff", "bond_stiff", "radial_stiff", "torque_mean", "torque_rms",
        "torque_q999", "ang_curv_mean", "ang_curv_rms", "ang_curv_q999", "p_aligned")}
    for k in range(len(r)):
        u = (1 - w) * u0[k] + w * ub[k]
        e = -u / kT
        top = e.max()
        b = pp * np.exp(e - top)
        z = b.sum()
        out["pmf"][k] = -kT * (top + math.log(z))
        b /= z
        diff = ub[k] - u0[k]
        torque = np.abs(diff * dwi)
        curv = diff * d2wi
        out["w"][k] = (b * w).sum()
        out["p_aligned"][k] = b[w > 0.999].sum()
        out["w_1mw_u0"][k] = (b * (1 - w) * u0[k]).sum()
        out["res_stiff"][k] = (b * (1 - w) * u0pp[k]).sum()
        out["bond_stiff"][k] = (b * w * ubpp[k]).sum()
        out["radial_stiff"][k] = out["res_stiff"][k] + out["bond_stiff"][k]
        out["torque_mean"][k] = (b * torque).sum()
        out["torque_rms"][k] = math.sqrt((b * torque ** 2).sum())
        out["torque_q999"][k] = weighted_quantile(torque, b, 0.999)
        out["ang_curv_mean"][k] = (b * curv).sum()
        out["ang_curv_rms"][k] = math.sqrt((b * curv ** 2).sum())
        out["ang_curv_q999"][k] = weighted_quantile(np.abs(curv), b, 0.999)
    return out


def period_fs(stiffness, inertia):
    """2 pi sqrt(inertia / |stiffness|) in fs (reduced stiffness and inertia)."""
    with np.errstate(divide="ignore"):
        return 2 * math.pi * np.sqrt(inertia / np.abs(stiffness)) * plm.tau_fs()


def alignment(args):
    rows = []
    r = np.linspace(0.5, 1.2, 701)
    profiles = {}
    for spec in specs(args.models):
        m = load(spec)
        prof = alignment_profile(m, r)
        profiles[m["name"]] = (m, prof)
        ob = m["observables"]
        for label, x in (("r_b = 0.60", 0.6), ("r_1 (well)", ob["r1"]), ("0.70", 0.70),
                         ("r_bar (barrier top)", ob["r_bar"]), ("0.95", 0.95), ("r_0", TW - 1e-6)):
            k = int(np.argmin(np.abs(r - x)))
            pr = alignment_profile(m, np.array([x]))
            rows.append((m["name"], label, x, {key: float(v[0]) for key, v in pr.items()}))
    # The visited configurations of the bonded state: the radial weight
    # r^2 e^{-w} over R < r_bar.
    print("\nThe orientation averages at fixed r (reduced units; stiffness in epsilon / sigma^2, angular in epsilon / rad^2):\n")
    head = ("model", "r", "r/sigma", "<GiGj>", "P(w=1)", "<(1-w)U0>", "<(1-w)U0''>", "<w Ub''>", "|dU/dth| rms",
            "|dU/dth| 99.9%", "d2U/dth2 rms", "|d2U/dth2| 99.9%")
    lines = ["| " + " | ".join(head) + " |", "|" + "---|" * len(head)]
    for name, label, x, v in rows:
        lines.append("| " + " | ".join([name, label, f"{x:.4f}", f"{v['w']:.6f}", f"{v['p_aligned']:.4f}",
                                        f"{v['w_1mw_u0']:.3g}", f"{v['res_stiff']:.3g}", f"{v['bond_stiff']:.4g}",
                                        f"{v['torque_rms']:.3g}", f"{v['torque_q999']:.3g}",
                                        f"{v['ang_curv_rms']:.3g}", f"{v['ang_curv_q999']:.3g}"]) + " |")
    table = "\n".join(lines)
    print(table)
    # The periods: the radial mode (mu = m/2) and the libration of one
    # molecule (I of a uniform sphere, 0.1 m sigma^2, and of the two-site
    # dumbbell of the drawing, m l^2 / 4 with l = sigma: 0.25 m sigma^2),
    # from the quantiles of the curvatures over the joint Boltzmann
    # distribution of r and the orientations in each region.
    print("\nThe curvatures of the visited configurations (joint distribution of r and the orientations, weight "
          "r^2 e^{-U/kT}) and the periods of harmonic modes with them:\n")
    per = ["| model | region | quantile | radial U'' (eps/sigma^2) | period mu=m/2 (fs) | angular d2U/dth2 (eps/rad^2) "
           "| period I=0.1 m sigma^2 (fs) | period I=0.25 m sigma^2 (fs) |", "|---|---|---|---|---|---|---|---|"]
    for name, (m, prof) in profiles.items():
        ob = m["observables"]
        for region, lo, hi in (("bonded R < r_bar", 0.45, ob["r_bar"]), ("barrier r_bar < R < r_0", ob["r_bar"], TW),
                               ("collisions R < 1.3", 0.45, 1.3)):
            rad, ang, wt = joint_curvatures(m, np.linspace(lo, hi, 400))
            for q in (0.5, 0.999, 0.99999):
                kr = weighted_quantile(np.abs(rad), wt, q)
                ka = weighted_quantile(np.abs(ang), wt, q)
                per.append(f"| {name} | {region} | {q:g} | {kr:.4g} | {period_fs(kr, 0.5):.4g} | {ka:.4g} | "
                           f"{period_fs(ka, 0.1):.4g} | {period_fs(ka, 0.25):.4g} |")
    periods = "\n".join(per)
    print(periods)
    if args.out:
        out = Path(args.out)
        out.mkdir(parents=True, exist_ok=True)
        (out / "alignment_table.md").write_text(table + "\n\n" + periods + "\n")
        for name, (m, prof) in profiles.items():
            keys = list(prof)
            data = np.column_stack([r] + [prof[k] for k in keys])
            np.savetxt(out / f"alignment_{name}.csv", data, delimiter=",", header="r," + ",".join(keys),
                       comments="", fmt="%.8g")
        plot_alignment(out, r, profiles)


def joint_curvatures(model, r, kT=1.0):
    """The radial curvature (1 - w) U0'' + w Ub'' and the angular curvature
    d2U/dtheta_i^2 = (Ub - U0) g_j d2g_i/dtheta_i^2 of every orientation
    node at every r, and their joint Boltzmann weights r^2 p e^{-U/kT}
    (normalized)."""
    p, tail = model["patch"], plm.model_tail(model)
    c, g, g1, g2, prob = switch_nodes(p)
    _, dth2 = theta_derivatives(c, g1, g2)
    w = np.outer(g, g).ravel()
    d2wi = np.outer(dth2, g).ravel()
    pp = np.outer(prob, prob).ravel()
    u0 = plm.core(r, tail)
    ub = np.where(r < TW, plm.bond(r, p, tail), u0)
    u0pp = second_derivative(lambda x: plm.core(x, tail), r)
    ubpp = np.where(r < TW, second_derivative(lambda x: plm.bond(x, p, tail), r), u0pp)
    u = (1 - w)[None, :] * u0[:, None] + w[None, :] * ub[:, None]
    wt = (r * r)[:, None] * pp[None, :] * np.exp(-(u - u.min()) / kT)
    rad = (1 - w)[None, :] * u0pp[:, None] + w[None, :] * ubpp[:, None]
    ang = (ub - u0)[:, None] * d2wi[None, :]
    return rad.ravel(), ang.ravel(), (wt / wt.sum()).ravel()


def plot_alignment(out, r, profiles):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        return
    fig, axes = plt.subplots(2, 2, figsize=(10, 7))
    for name, (m, prof) in profiles.items():
        p, tail = m["patch"], plm.model_tail(m)
        lab = f"dW = {m['observables']['dW_kT']:.3g}"
        axes[0, 0].plot(r, prof["pmf"], label=lab)
        axes[0, 1].semilogy(r, np.maximum(1 - prof["w"], 1e-16), label=lab)
        axes[1, 0].semilogy(r, np.abs(prof["res_stiff"]), label=f"<(1-w)U0''>, {lab}")
        axes[1, 1].semilogy(r, prof["ang_curv_q999"], label=lab)
    m0, _ = next(iter(profiles.values()))
    p0, t0 = m0["patch"], plm.model_tail(m0)
    axes[0, 0].plot(r, plm.core(r, t0), "k:", lw=0.8, label="U0")
    axes[0, 0].plot(r, np.where(r < TW, plm.bond(r, p0, t0), plm.core(r, t0)), "k--", lw=0.8, label="Ub (first)")
    axes[0, 0].set_ylim(-11, 12)
    axes[0, 0].set_ylabel("energy (epsilon): w(r), U0, Ub")
    axes[0, 1].set_ylabel("1 - <G_i G_j>_r")
    first = next(iter(profiles.values()))[1]
    axes[1, 0].semilogy(r, np.abs(first["bond_stiff"]), "k--", lw=0.8, label="<w Ub''> (first)")
    axes[1, 0].set_ylabel("radial stiffness (epsilon / sigma^2)")
    axes[1, 1].set_ylabel("99.9 % quantile |d2U/dtheta2| (epsilon / rad^2)")
    for ax in axes.flat:
        ax.set_xlabel("r / sigma")
        ax.axvline(0.6, color="grey", lw=0.5)
    axes[0, 0].legend(fontsize=6)
    axes[1, 0].legend(fontsize=6)
    fig.tight_layout()
    fig.savefig(out / "alignment.png", dpi=150)
    print(f"{out}/alignment.png")


# --- feasibility: the barriers reachable at a target K ---


def bonded_state(p, tail, kT=1.0):
    """The bonded state R < r_bar of the pair (p: patch parameters): the
    mean and the spread of R, the mean pair energy <U> (the dissociation
    energy at infinite dilution, where the free pair energy vanishes),
    and the fraction of it in fully aligned patches."""
    (_, _), (r_bar, _), _ = plm.extrema(p, kT, tail)
    r = np.linspace(0.45, r_bar, 1500)
    g, prob = plm.orientation_nodes(p)
    w = np.outer(g, g).ravel()
    pp = np.outer(prob, prob).ravel()
    u0 = plm.core(r, tail)
    ub = np.where(r < TW, plm.bond(r, p, tail), u0)
    u = (1 - w)[None, :] * u0[:, None] + w[None, :] * ub[:, None]
    wt = (r * r)[:, None] * pp[None, :] * np.exp(-(u - u.min()) / kT)
    wt /= wt.sum()
    rr = np.broadcast_to(r[:, None], u.shape)
    mean_r = float((wt * rr).sum())
    return {"r_bar": r_bar, "mean_R": mean_r, "sd_R": math.sqrt(float((wt * (rr - mean_r) ** 2).sum())),
            "mean_U": float((wt * u).sum()), "aligned": float(wt[:, w > 0.999].sum())}


def solve_eps_b(k_target, p, tail, kT=1.0):
    """eps_b of the association constant k_target at fixed u_h (secant on
    ln K; ln K rises by about 0.93 per epsilon)."""
    q = dict(p)

    def miss(e):
        q["eps_b"] = e
        (_, _), (r_bar, _), _ = plm.extrema(q, kT, tail)
        return math.log(plm.association_constant(q, kT, r_bar, tail) / k_target)

    a = q.get("eps_b", 10.0)
    fa = miss(a)
    b = a - fa / 0.93
    for _ in range(30):
        fb = miss(b)
        if abs(fb) < 1e-8:
            break
        a, b, fa = b, b - fb * (b - a) / (fb - fa), fb
    q["eps_b"] = b
    return q


def lowest_barrier(k_target, geometry, tail, kT=1.0):
    """The lowest PMF barrier of a geometry at K = k_target: the hump u_h
    as low as the outer S-curve allows (alpha_2 just below its limit),
    eps_b solved for K. None if the inner S-curve cannot be monotonic or
    the PMF has no barrier between the well and r_0."""
    u0 = -1.0 - plm.shift(tail)
    du2 = 72.0 * (TW - geometry["r_h"]) ** 2 / (TW ** 2 * plm.ALPHA_MAX * 0.98)
    p = dict(geometry, u_h=u0 + du2, eps_b=10.0)
    p = solve_eps_b(k_target, p, tail, kT)
    a1, a2 = plm.alphas(p, tail)
    (r1, w1), (r_bar, wb), dw = plm.extrema(p, kT, tail)
    interior = p["r_b"] + 0.06 < r_bar < TW - 0.01
    return p, a1, a2, dw, interior


def feasibility(args):
    tail = args.tail
    print(f"The lowest barrier at K = {args.K:g} sigma^3 ({tail}), r_b = {args.rb}, dtheta = 3 deg: u_h at the "
          f"outer S-curve's limit, eps_b solved for K.\n")
    lines = ["| theta_max (deg) | r_h | eps_b | u_h | alpha_1 | alpha_2 | lowest dW (kT) | note |",
             "|---|---|---|---|---|---|---|---|"]
    found = []
    for theta in args.theta:
        for rh in args.rh:
            geo = {"r_b": args.rb, "r_h": rh, "theta_max_deg": theta, "dtheta_deg": 3.0}
            p, a1, a2, dw, interior = lowest_barrier(args.K, geo, tail)
            ok = a1 < plm.ALPHA_MAX and interior
            note = "" if ok else ("alpha_1 too large" if a1 >= plm.ALPHA_MAX else "no barrier")
            lines.append(f"| {theta:g} | {rh:.3f} | {p['eps_b']:.4f} | {p['u_h']:.4f} | {a1:.2f} | {a2:.2f} | "
                         f"{dw:.3f} | {note} |")
            print(lines[-1], flush=True)
            if ok:
                found.append((theta, rh, dw))
    table = "\n".join(lines)
    out = Path(args.out) if args.out else None
    text = table + "\n"
    for theta, rh in args.geometry or []:
        geo = {"r_b": args.rb, "r_h": rh, "theta_max_deg": theta, "dtheta_deg": 3.0}
        text += family_on(args.K, [dw for dw in args.DW if dw >= 0], geo, tail)
    if out:
        out.mkdir(parents=True, exist_ok=True)
        (out / "feasibility.md").write_text(text)


def family_on(k_target, barriers, geometry, tail, kT=1.0):
    """Solve a constant-K family on one geometry and report the bonded
    state of every member (the quantities that should not change with the
    barrier)."""
    lines = [f"\nThe K = {k_target:g} family on theta_max = {geometry['theta_max_deg']:g} deg, r_h = "
             f"{geometry['r_h']:g} ({tail}):\n",
             "| dW (kT) | eps_b | u_h | alpha_1 | alpha_2 | r_1 | w_1 (kT) | r_bar | <R>_bonded | sd R | "
             "<U>_bonded (eps) | P(aligned) |", "|---|---|---|---|---|---|---|---|---|---|---|---|"]
    start = None
    for dw in barriers:
        try:
            p = plm.solve_k(k_target, dw, kT, geometry, tail, start)
        except (SystemExit, ValueError) as e:
            lines.append(f"| {dw:g} | infeasible: {e} |||||||||||")
            print(lines[-1], flush=True)
            continue
        start = (p["eps_b"], p["u_h"] + 0.0)
        a1, a2 = plm.alphas(p, tail)
        (r1, w1), (r_bar, _), _ = plm.extrema(p, kT, tail)
        b = bonded_state(p, tail, kT)
        lines.append(f"| {dw:g} | {p['eps_b']:.4f} | {p['u_h']:.4f} | {a1:.2f} | {a2:.2f} | {r1:.4f} | {w1:.3f} | "
                     f"{r_bar:.4f} | {b['mean_R']:.4f} | {b['sd_R']:.4f} | {b['mean_U']:.3f} | {b['aligned']:.4f} |")
        print(lines[-1], flush=True)
    return "\n".join(lines) + "\n"


# --- trimers: three molecules ---


def pair_energy(d, ni, nj, p, tail):
    """The weighted pair energy (1 - w) U0 + w Ub of molecules at x_i and
    x_j = x_i + d with patch vectors n_i, n_j (arrays (..., 3))."""
    r = np.maximum(np.linalg.norm(d, axis=-1), 0.3)
    rh = d / r[..., None]
    c_out = math.cos(math.radians(p["theta_max_deg"] + p["dtheta_deg"]))
    c_in = math.cos(math.radians(max(0.0, p["theta_max_deg"] - p["dtheta_deg"])))
    gi = plm.smootherstep(((ni * rh).sum(-1) - c_out) / (c_in - c_out))
    gj = plm.smootherstep((-(nj * rh).sum(-1) - c_out) / (c_in - c_out))
    w = gi * gj
    u0 = plm.core(r, tail)
    ub = np.where(r < TW, plm.bond(r, p, tail), u0)
    return (1 - w) * u0 + w * ub, w, r


def unit(angles):
    t, f = angles[..., 0], angles[..., 1]
    return np.stack([np.sin(t) * np.cos(f), np.sin(t) * np.sin(f), np.cos(t)], axis=-1)


def trimer_energy(q, p, tail):
    """E of three molecules, q = (M, 15): three positions, three (theta,
    phi); also the w and the distances of the pairs 01, 02, 12."""
    x = q[:, :9].reshape(-1, 3, 3)
    n = unit(q[:, 9:].reshape(-1, 3, 2))
    e = np.zeros(len(q))
    ws, rs = [], []
    for i, j in ((0, 1), (0, 2), (1, 2)):
        u, w, r = pair_energy(x[:, j] - x[:, i], n[:, i], n[:, j], p, tail)
        e += u
        ws.append(w)
        rs.append(r)
    return e, np.stack(ws, 1), np.stack(rs, 1)


R_MIN = 0.4


def cluster_positions(c, r_bar):
    """A connected trimer (cluster cut-off r_bar): every such cluster has a
    molecule within r_bar of both others; it is molecule 0, at the origin.
    c = (M, 12): for molecules 1 and 2 a logit of the distance in (R_MIN,
    r_bar) and two angles, then the three (theta, phi). Returns q (M, 15)."""
    q = np.zeros((len(c), 15))
    for k in (1, 2):
        s, t, f = c[:, 3 * (k - 1)], c[:, 3 * (k - 1) + 1], c[:, 3 * (k - 1) + 2]
        d = R_MIN + (r_bar - R_MIN) / (1 + np.exp(-s))
        q[:, 3 * k:3 * k + 3] = d[:, None] * unit(np.stack([t, f], -1))
    q[:, 9:] = c[:, 6:]
    return q


def cluster_coordinates(q, r_bar):
    """The inverse of cluster_positions for positions with molecule 0 at
    the origin and both others within (R_MIN, r_bar) of it."""
    c = np.zeros((len(q), 12))
    for k in (1, 2):
        v = q[:, 3 * k:3 * k + 3]
        d = np.clip(np.linalg.norm(v, axis=1), R_MIN + 1e-3, r_bar - 1e-3)
        x = (d - R_MIN) / (r_bar - R_MIN)
        c[:, 3 * (k - 1)] = np.log(x / (1 - x))
        c[:, 3 * (k - 1) + 1] = np.arccos(np.clip(v[:, 2] / np.linalg.norm(v, axis=1), -1, 1))
        c[:, 3 * (k - 1) + 2] = np.arctan2(v[:, 1], v[:, 0])
    c[:, 6:] = q[:, 9:]
    return c


def minimize(q, f, steps=6000, h=1e-6):
    """Batched descent with a per-start step (grown on success, halved on
    failure) and central-difference gradients."""
    e = f(q)
    step = np.full(len(q), 1e-4)
    for _ in range(steps):
        g = np.empty_like(q)
        for k in range(q.shape[1]):
            dq = np.zeros(q.shape[1])
            dq[k] = h
            g[:, k] = (f(q + dq) - f(q - dq)) / (2 * h)
        gn = np.linalg.norm(g, axis=1)[:, None] + 1e-300
        trial = q - step[:, None] * g / gn
        et = f(trial)
        ok = et < e
        q[ok], e[ok] = trial[ok], et[ok]
        step = np.where(ok, step * 1.2, step * 0.5)
        if (step < 1e-10).all():
            break
    return q, e


def trimer_starts(m, p, rng, r_bar):
    """Random starts: a bonded pair (molecule 0 at the origin, its patch
    along z, molecule 1 at r_b facing it) and a third molecule near either
    end with a random patch, half of them pointing at one of the two."""
    q = np.zeros((m, 15))
    q[:, 5] = p["r_b"]
    q[:, 9:11] = np.column_stack([rng.normal(0, 0.1, m), rng.uniform(0, 2 * math.pi, m)])
    q[:, 11:13] = np.column_stack([math.pi + rng.normal(0, 0.1, m), rng.uniform(0, 2 * math.pi, m)])
    anchor = np.where(rng.random(m) < 0.5, 0.0, p["r_b"])
    d = rng.normal(size=(m, 3))
    d /= np.linalg.norm(d, axis=1)[:, None]
    pos = np.column_stack([np.zeros(m), np.zeros(m), anchor]) + d * rng.uniform(0.55, 1.2, m)[:, None]
    q[:, 6:9] = pos
    to = np.column_stack([np.zeros(m), np.zeros(m), anchor]) - pos
    to /= np.linalg.norm(to, axis=1)[:, None]
    aim = rng.random(m) < 0.5
    q[:, 13] = np.where(aim, np.arccos(np.clip(to[:, 2], -1, 1)), np.arccos(rng.uniform(-1, 1, m)))
    q[:, 14] = np.where(aim, np.arctan2(to[:, 1], to[:, 0]), rng.uniform(0, 2 * math.pi, m))
    return q


def k3(p, tail, r_bar, samples, rng, kT=1.0, chunk=200000):
    """The configurational constant K_3 = [T] / ([D] [M]) (sigma^3) of a
    third molecule within r_bar of either molecule of a bonded pair
    (R < r_bar), the pair drawn from its Boltzmann distribution: self-
    normalized importance sampling (pair orientations inside the patch
    cones, the third molecule's patch half of the time inside the cone
    towards one of the two)."""
    c_out = math.cos(math.radians(p["theta_max_deg"] + p["dtheta_deg"]))
    num = den = 0.0
    contrib = []
    left = samples
    while left > 0:
        m = min(chunk, left)
        left -= m
        # the pair: 0 at the origin, 1 at R z
        R = rng.uniform(0.45, r_bar, m)
        ni = cone_vectors(np.array([0.0, 0.0, 1.0]), c_out, m, rng)
        nj = cone_vectors(np.array([0.0, 0.0, -1.0]), c_out, m, rng)
        x1 = np.column_stack([np.zeros(m), np.zeros(m), R])
        uij, _, _ = pair_energy(x1, ni, nj, p, tail)
        wd = R * R * np.exp(-uij / kT)
        # the third: uniform in the box around both, kept in the union of
        # the two balls of radius r_bar
        lo = np.array([-r_bar, -r_bar, -r_bar])
        size = np.column_stack([np.full(m, 2 * r_bar), np.full(m, 2 * r_bar), R + 2 * r_bar])
        xk = lo + rng.random((m, 3)) * size
        vol = size.prod(1)
        d0 = np.linalg.norm(xk, axis=1)
        d1 = np.linalg.norm(xk - x1, axis=1)
        inside = (d0 < r_bar) | (d1 < r_bar)
        # its patch: uniform, or inside the cone towards 0 or 1
        mode = rng.integers(0, 4, m)
        nk = rng.normal(size=(m, 3))
        nk /= np.linalg.norm(nk, axis=1)[:, None]
        for target, which in ((np.zeros((m, 3)), 1), (x1, 2)):
            sel = mode == which
            if sel.any():
                axis = target[sel] - xk[sel]
                axis /= np.linalg.norm(axis, axis=1)[:, None]
                nk[sel] = cone_vectors(axis, c_out, int(sel.sum()), rng)
        omega = 2 * math.pi * (1 - c_out)
        in0 = cos_to(nk, -xk) >= c_out
        in1 = cos_to(nk, x1 - xk) >= c_out
        q = 0.5 / (4 * math.pi) + 0.25 * in0 / omega + 0.25 * in1 / omega
        iw = (1.0 / (4 * math.pi)) / q
        uik, _, _ = pair_energy(xk, ni, nk, p, tail)
        ujk, _, _ = pair_energy(xk - x1, nj, nk, p, tail)
        fk = np.where(inside, vol * iw * np.exp(-(uik + ujk) / kT), 0.0)
        num += float((wd * fk).sum())
        den += float(wd.sum())
        contrib.append(wd * fk)
    contrib = np.concatenate(contrib)
    est = num / den
    # the error of a ratio estimator with a nearly constant denominator
    err = contrib.std() * math.sqrt(len(contrib)) / den
    return est, err


def cone_vectors(axis, c_min, m, rng):
    """m unit vectors uniform in the cone cos >= c_min around axis (one
    axis or m of them)."""
    c = rng.uniform(c_min, 1.0, m)
    f = rng.uniform(0, 2 * math.pi, m)
    s = np.sqrt(1 - c * c)
    local = np.column_stack([s * np.cos(f), s * np.sin(f), c])
    axis = np.broadcast_to(np.atleast_2d(axis), (m, 3))
    # rotate z to axis
    a = np.where(np.abs(axis[:, 2:3]) < 0.9, np.array([[0.0, 0.0, 1.0]]), np.array([[1.0, 0.0, 0.0]]))
    e1 = np.cross(a, axis)
    e1 /= np.linalg.norm(e1, axis=1)[:, None]
    e2 = np.cross(axis, e1)
    return local[:, :1] * e1 + local[:, 1:2] * e2 + local[:, 2:3] * axis


def cos_to(n, v):
    return (n * v).sum(1) / np.linalg.norm(v, axis=1)


def trimers(args):
    rng = np.random.default_rng(args.seed)
    lines = []
    for spec in specs(args.models):
        model = load(spec)
        p, tail = model["patch"], plm.model_tail(model)
        r_bar = model["observables"]["r_bar"]
        out = [f"\n### {model['name']} (theta_max = {p['theta_max_deg']:g} deg, eps_b = {p['eps_b']:.4f}, "
               f"r_bar = {r_bar:.4f})\n"]
        starts = trimer_starts(args.starts, p, rng, r_bar)
        res = {}
        q, _ = minimize(starts.copy(), lambda z: trimer_energy(z, p, tail)[0], steps=args.steps)
        e, ws, rs = trimer_energy(q, p, tail)
        res["free"] = (e, ws, rs)
        # the clusters: the third molecule within r_bar of molecule 0
        cs = starts.copy()
        far = np.linalg.norm(cs[:, 6:9], axis=1)
        cs[:, 6:9] *= (rng.uniform(0.5, r_bar - 0.01, len(cs)) / far)[:, None]
        c, _ = minimize(cluster_coordinates(cs, r_bar),
                        lambda z: trimer_energy(cluster_positions(z, r_bar), p, tail)[0], steps=args.steps)
        res["one cluster (two distances < r_bar)"] = trimer_energy(cluster_positions(c, r_bar), p, tail)
        out.append("| minima | count | lowest E (eps) | its distances (sigma) | its w_ij | E - (-eps_b) |")
        out.append("|---|---|---|---|---|---|")
        for label, (e, ws, rs) in res.items():
            bonded = (ws > 0.5).sum(1)
            shared = (ws > 0.01).sum(1)
            for cls, sel in (("all", np.ones(len(e), bool)), ("one bond, no other w > 0.01", (bonded == 1) & (shared == 1)),
                             ("two pairs with w > 0.01 (a shared patch)", shared >= 2)):
                if not sel.any():
                    out.append(f"| {label}: {cls} | 0 | | | | |")
                    continue
                k = int(np.argmin(np.where(sel, e, np.inf)))
                out.append(f"| {label}: {cls} | {int(sel.sum())} | {e[k]:.3f} | "
                           f"{', '.join(f'{v:.3f}' for v in rs[k])} | {', '.join(f'{v:.3g}' for v in ws[k])} | "
                           f"{e[k] + p['eps_b']:.3f} |")
        est, err = k3(p, tail, r_bar, args.samples, rng)
        kd = model["observables"].get("K", float("nan"))
        out.append(f"\nK_3 = [T] / ([D] [M]) = {est:.4g} +- {err:.2g} sigma^3 (a third molecule within r_bar of a "
                   f"bonded pair) against K = {kd:.4g} sigma^3 of the pair: at rho* the trimers per dimer are "
                   f"K_3 rho_M.\n")
        text = "\n".join(out)
        print(text, flush=True)
        lines.append(text)
    if args.out:
        out_dir = Path(args.out)
        out_dir.mkdir(parents=True, exist_ok=True)
        (out_dir / "trimers.md").write_text("\n".join(lines) + "\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("alignment")
    a.add_argument("models", nargs="+")
    a.add_argument("--out")
    f = sub.add_parser("feasibility")
    f.add_argument("--K", type=float, default=5.0)
    f.add_argument("--DW", type=float, nargs="+", default=[1.5, 3.0, 5.0, 7.0, 10.0])
    f.add_argument("--theta", type=float, nargs="+", default=[27.0, 35.0, 45.0])
    f.add_argument("--rh", type=float, nargs="+", default=[0.75, 0.80, 0.85, 0.90])
    f.add_argument("--rb", type=float, default=0.6)
    f.add_argument("--tail", default=plm.FAMILY_TAIL)
    f.add_argument("--geometry", type=float, nargs=2, metavar=("THETA", "RH"), action="append",
                   help="solve the family --DW on this geometry (repeatable)")
    f.add_argument("--out")
    t = sub.add_parser("trimers")
    t.add_argument("models", nargs="+")
    t.add_argument("--starts", type=int, default=400)
    t.add_argument("--steps", type=int, default=4000)
    t.add_argument("--samples", type=int, default=4000000)
    t.add_argument("--seed", type=int, default=1)
    t.add_argument("--out")
    args = ap.parse_args()
    {"alignment": alignment, "feasibility": feasibility, "trimers": trimers}[args.cmd](args)


if __name__ == "__main__":
    main()
