"""Transport coefficients from the run outputs (reduced units, k_B = 1).

Green-Kubo, with the extensive currents the engine stores (`PV` tensors,
energy current `J = sum_i e_i V_i + ...`):

* shear viscosity (all five independent traceless symmetric components,
  Daivis and Evans, J. Chem. Phys. 100, 541 (1994)):
  eta = 1/(10 V T) int sum_ab <P°_ab(0) P°_ab(t)> dt,
  sum_ab = C_xx + C_yy + C_zz + 2 (C_xy + C_xz + C_yz);
* bulk viscosity (NVE: E, V, N and the total momentum are conserved, so
  the only projection is the subtraction of the microcanonical mean; the
  chemical composition is NOT projected out):
  eta_V = 1/(V T) int <dPV(0) dPV(t)> dt, PV = tr(PV)/3;
* thermal conductivity (one conserved species and zero total momentum,
  so the heat current is the energy current):
  lambda = 1/(3 V T^2) int <J(0).J(t)> dt;
* self-diffusion of the conserved monomer units: D = lim MSD/(6t) and
  D = (1/3) int VACF.

Window selection (`select_window`): the running integral I(t) of the
replica-mean correlation, with its replica standard error s(t). The
cutoff t_c is the first lag where the correlation is zero within 2.5
standard errors and the integral stays within 2 standard errors of I(t_c)
over [t_c, 3 t_c]; if no such lag exists before t_max/3 the coefficient is
reported as unresolved. The full running integral is always returned for
inspection, with the long-time-tail estimate A t^{-3/2} fitted beyond t_c.
"""

from __future__ import annotations

import math
import os

import numpy as np

from .stats import replica_ci, t95, acf_fft


def _pair_index(res, name):
    return res["multitau"]["pairs"].index(name)


def multitau_correlation(res, names, means_subtract=None):
    """Sum of the multiple-tau correlations `names` (pair names 'a*b') of one
    run, with the product of channel means subtracted for channels listed
    in `means_subtract` (the mean-removed fluctuation correlation)."""
    mt = res["multitau"]
    lags = np.asarray(mt["lags"], float)
    vals = np.asarray(mt["values"], float)
    ch = mt["channels"]
    mean = np.asarray(mt["channel_means"], float)
    c = np.zeros(len(lags))
    for nm in names:
        k = mt["pairs"].index(nm)
        y = vals[:, k].copy()
        a, b = nm.split("*")
        if means_subtract and (a in means_subtract or b in means_subtract):
            y -= mean[ch.index(a)] * mean[ch.index(b)]
        c += y
    return lags, c


SHEAR = {
    "mol": ["Pmol_xx*Pmol_xx", "Pmol_yy*Pmol_yy", "Pmol_zz*Pmol_zz"],
    "site": ["Psite_xx*Psite_xx", "Psite_yy*Psite_yy", "Psite_zz*Psite_zz"],
}
SHEAR_OFF = {
    "mol": ["Pmol_xy*Pmol_xy", "Pmol_xz*Pmol_xz", "Pmol_yz*Pmol_yz"],
    "site": ["Psite_xy*Psite_xy", "Psite_xz*Psite_xz", "Psite_yz*Psite_yz"],
}


def shear_acf(res, form="mol"):
    lags, d = multitau_correlation(res, SHEAR[form])
    _, o = multitau_correlation(res, SHEAR_OFF[form])
    return lags, (d + 2 * o) / (10.0 * res["volume"] * res["temperature_target"])


def bulk_acf(res, form="mol"):
    nm = "dPV_mol" if form == "mol" else "dPV_site"
    lags, c = multitau_correlation(res, [f"{nm}*{nm}"], means_subtract=[nm])
    return lags, c / (res["volume"] * res["temperature_target"])


def heat_acf(res, part="J"):
    """part: 'J' (total), 'JA' (site-A localization), or a partial pair like ('Jkin','Jvir')."""
    if isinstance(part, tuple):
        a, b = part
        names = [f"{a}_{x}*{b}_{x}" for x in "xyz"]
    else:
        names = [f"{part}_{x}*{part}_{x}" for x in "xyz"]
    lags, c = multitau_correlation(res, names)
    T = res["temperature_target"]
    return lags, c / (3.0 * res["volume"] * T * T)


def nd_pressure_ccf(res):
    """<dN_D(0) dPV(t)> and <dPV(0) dN_D(t)>: the link of pressure and composition."""
    l1, a = multitau_correlation(res, ["dN_bonds*dPV_mol"], means_subtract=["dN_bonds", "dPV_mol"])
    _, b = multitau_correlation(res, ["dPV_mol*dN_bonds"], means_subtract=["dN_bonds", "dPV_mol"])
    _, n = multitau_correlation(res, ["dN_bonds*dN_bonds"], means_subtract=["dN_bonds"])
    return l1, a, b, n


def running_integral(lags, c):
    lags = np.asarray(lags, float)
    c = np.asarray(c, float)
    I = np.concatenate([[0.0], np.cumsum(0.5 * (c[1:] + c[:-1]) * np.diff(lags))])
    return I


def select_window(lags, c_reps, z_c=2.5, z_i=2.0, span=3.0):
    """Replica-based window selection. c_reps: array (replicas, lags)."""
    c_reps = np.atleast_2d(np.asarray(c_reps, float))
    nrep = c_reps.shape[0]
    lags = np.asarray(lags, float)
    I_reps = np.array([running_integral(lags, c) for c in c_reps])
    cm = c_reps.mean(0)
    Im = I_reps.mean(0)
    if nrep > 1:
        cs = c_reps.std(0, ddof=1) / math.sqrt(nrep)
        Is = I_reps.std(0, ddof=1) / math.sqrt(nrep)
    else:
        # single replica: no error estimate; use the late-lag fluctuation of c as a proxy
        cs = np.full_like(cm, np.std(cm[len(cm) // 2:]) + 1e-300)
        Is = np.abs(Im) * 0.05 + 1e-300
    tmax = lags[-1]
    tc_idx = None
    for k in range(1, len(lags)):
        if lags[k] > tmax / span:
            break
        if abs(cm[k]) > z_c * cs[k]:
            continue
        hi = np.searchsorted(lags, span * lags[k])
        seg = slice(k, min(hi, len(lags)))
        if np.all(np.abs(Im[seg] - Im[k]) <= z_i * np.maximum(Is[seg], Is[k])):
            tc_idx = k
            break
    out = {"lags": lags.tolist(), "c_mean": cm.tolist(), "c_sem": cs.tolist(), "I_mean": Im.tolist(),
           "I_sem": Is.tolist(), "replicas": nrep}
    if tc_idx is None:
        out.update({"converged": False, "value": float("nan"), "sem": float("nan"), "ci95": float("nan"),
                    "t_cut": float("nan"), "reason": "no plateau before t_max/3"})
        return out
    vals = I_reps[:, tc_idx]
    ci = replica_ci(vals)
    tail = tail_estimate(lags, cm, lags[tc_idx])
    out.update({"converged": True, "value": float(Im[tc_idx]), "sem": ci["sem"], "ci95": ci["ci95"],
                "t_cut": float(lags[tc_idx]), "per_replica": vals.tolist(), "tail": tail})
    return out


def tail_estimate(lags, c, t_cut):
    """Fit c(t) = A t^{-3/2} on [t_cut/3, t_cut]; the missing tail integral is 2 A / sqrt(t_cut)."""
    lags = np.asarray(lags)
    m = (lags >= t_cut / 3) & (lags <= t_cut) & (lags > 0)
    if m.sum() < 3:
        return {"A": float("nan"), "tail_integral": float("nan")}
    x = lags[m] ** -1.5
    A = float(np.dot(x, c[m]) / np.dot(x, x))
    return {"A": A, "tail_integral": 2 * A / math.sqrt(t_cut)}


def gk(results, kind, form="mol"):
    """Green-Kubo coefficient over replicas. kind: shear | bulk | heat | heat_A."""
    curves = []
    lags = None
    for r in results:
        if kind == "shear":
            l, c = shear_acf(r, form)
        elif kind == "bulk":
            l, c = bulk_acf(r, form)
        elif kind == "heat":
            l, c = heat_acf(r, "J")
        elif kind == "heat_A":
            l, c = heat_acf(r, "JA")
        else:
            raise ValueError(kind)
        if lags is None:
            lags = l
        n = min(len(lags), len(l))
        lags = lags[:n]
        curves = [x[:n] for x in curves] + [c[:n]]
    return select_window(lags, np.array(curves))


def heat_decomposition(results, t_cut):
    """Partial contributions lambda_ab = 1/(3VT^2) int <J_a . J_b> (a, b in kin, pot, vir), cut at t_cut.
    The partials add up to the total (cross terms counted twice through ab and ba)."""
    parts = ["Jkin", "Jpot", "Jvir"]
    out = {}
    for a in parts:
        for b in parts:
            vals = []
            for r in results:
                l, c = heat_acf(r, (a, b))
                I = running_integral(l, c)
                vals.append(float(np.interp(t_cut, l, I)))
            out[f"{a}*{b}"] = replica_ci(vals)
    return out


def bulk_viscosity_omega(results, omegas, t_cut, form="mol"):
    """Real part of the frequency-dependent bulk viscosity
    eta_V(w) = 1/(VT) int_0^{t_cut} C(t) cos(w t) dt."""
    out = []
    for w in omegas:
        vals = []
        for r in results:
            l, c = bulk_acf(r, form)
            m = l <= t_cut
            y = c[m] * np.cos(w * l[m])
            vals.append(float(np.trapezoid(y, l[m])))
        out.append({"omega": w, **replica_ci(vals)})
    return out


def diffusion_msd(res, t_min=None, t_max_frac=0.3):
    """D from the slope of the order-n MSD between t_min and t_max_frac * t_run."""
    m = res["msd"]
    lag = np.asarray(m["lag"], float)
    msd = np.asarray(m["msd"], float)
    if len(lag) < 4:
        return {"D": float("nan")}
    t_run = res["production_time"]
    t_min = t_min if t_min is not None else 5 * velocity_relaxation_time(res)
    sel = (lag >= t_min) & (lag <= t_max_frac * t_run)
    if sel.sum() < 3:
        return {"D": float("nan"), "reason": "too few lags in the diffusive window", "t_min": t_min}
    A = np.vstack([lag[sel], np.ones(sel.sum())]).T
    slope, icpt = np.linalg.lstsq(A, msd[sel], rcond=None)[0]
    axes = np.asarray(m["msd_axes"], float)[sel]
    axis_slopes = [float(np.polyfit(lag[sel], axes[:, k], 1)[0] / 2) for k in range(3)]
    return {"D": float(slope / 6), "t_min": float(t_min), "t_max": float(lag[sel][-1]), "intercept": float(icpt),
            "D_axes": axis_slopes}


def vacf_curves(res):
    v = res["vacf"]
    dt = v["dt"]
    out = {}
    for key in ["all", "free", "bonded", "free_persistent", "bonded_persistent"]:
        s = np.asarray(v[key], float)
        n = np.asarray(v[key + "_count"], float)
        with np.errstate(invalid="ignore", divide="ignore"):
            out[key] = np.where(n > 0, s / n, np.nan)
        out[key + "_count"] = n
    out["t"] = dt * np.arange(len(out["all"]))
    return out


def velocity_relaxation_time(res):
    v = vacf_curves(res)
    c = v["all"]
    t = v["t"]
    ok = np.isfinite(c)
    if ok.sum() < 3 or not c[0] > 0:
        return 1.0
    I = running_integral(t[ok], c[ok])
    return float(max(I.max() / c[0], v["t"][1] if len(t) > 1 else 1.0))


def diffusion_vacf(res):
    v = vacf_curves(res)
    out = {}
    for key in ["all", "free_persistent", "bonded_persistent", "free", "bonded"]:
        c = v[key]
        ok = np.isfinite(c)
        if ok.sum() < 3:
            out[key] = float("nan")
            continue
        I = running_integral(v["t"][ok], c[ok]) / 3.0
        out[key] = float(I[-1])
        out[key + "_running"] = I.tolist()
    # survival of the origin state (fraction of particle-origins still persistent)
    for s in ["free", "bonded"]:
        n0 = v[s + "_count"][0] if len(v[s + "_count"]) else 0
        out[s + "_survival"] = (v[s + "_persistent_count"] / n0).tolist() if n0 else []
    return out


def _msd_fft(x):
    """<(x(t0 + k) - x(t0))^2> over all origins, k = 0..n-1 (exact, by FFT)."""
    x = np.asarray(x, float)
    n = len(x)
    x2 = x * x
    s = np.concatenate([[0.0], np.cumsum(x2)])
    f = np.fft.rfft(x, 2 * n)
    ac = np.fft.irfft(f * np.conj(f))[:n]
    k = np.arange(n)
    return (s[n] - s[k] + s[n - k] - 2 * ac) / (n - k)


def helfand_moments(run_dir, kind, form="mol", max_lag_frac=0.1, skip=0):
    """Einstein-Helfand estimate from the stored running integrals G_* of
    the correlator channels (currents.bin): coefficient(t) = prefactor
    <(dG(t))^2> / (2 t) with dG the increment over t after removing the
    mean rate (the time-averaged channel value). Returns (t, coefficient(t))."""
    from . import io
    x, cols = io.series(run_dir, "currents")
    res = io.read_json(os.path.join(run_dir, "results.json"))
    if x is None or len(x) < 16:
        return None, None
    x = x[skip:]
    t = x[:, 0] - x[0, 0]
    V = res["volume"]
    T = res["temperature_target"]
    P = "Pmol" if form == "mol" else "Psite"
    if kind == "shear":
        comps = [(f"G_{P}_{a}", 1.0) for a in ("xx", "yy", "zz")] + [(f"G_{P}_{a}", 2.0) for a in ("xy", "xz", "yz")]
        pref = 1.0 / (10 * V * T)
    elif kind == "bulk":
        comps = [("G_dPV_mol" if form == "mol" else "G_dPV_site", 1.0)]
        pref = 1.0 / (V * T)
    elif kind in ("heat", "heat_A"):
        nm = "J" if kind == "heat" else "JA"
        comps = [(f"G_{nm}_{a}", 1.0) for a in "xyz"]
        pref = 1.0 / (3 * V * T * T)
    else:
        raise ValueError(kind)
    n = len(t)
    lmax = max(3, int(max_lag_frac * n))
    tot = np.zeros(lmax)
    for name, w in comps:
        g = x[:, cols.index(name)]
        rate = (g[-1] - g[0]) / (t[-1] - t[0])
        g = g - rate * t
        tot += w * _msd_fft(g)[:lmax]
    dt = float(np.median(np.diff(t)))
    lags = np.arange(1, lmax) * dt
    return lags, pref * tot[1:] / (2 * lags)


def helfand_plateau(lags, coef, t_cut):
    """The Helfand estimate at lags in [t_cut, 3 t_cut] (mean), the counterpart of the GK window."""
    if lags is None:
        return float("nan")
    m = (lags >= t_cut) & (lags <= 3 * t_cut)
    return float(np.mean(coef[m])) if m.any() else float("nan")
