"""Einstein-Helfand analysis of the shear viscosity from the stored running
integrals G(t) = int_0^t P(s) ds of the traceless molecular stress (PV)
channels in currents.bin, with integrity, offset, drift and sampling checks.

The Helfand estimate is the Green-Kubo integral in another form
(d/dt <dG(t)^2> = 2 int_0^t C). It is computed from the same trajectories,
so agreement with Green-Kubo is a check of the numerics (multiple-tau
coarse-graining, integration, restarts, mean handling), not an independent
confirmation.

Definitions (per replica, shear: weights 1 for xx, yy, zz and 2 for xy, xz,
yz, prefactor 1 / (10 V T)):

* MSD_raw(tau): time-averaged <(G(t + tau) - G(t))^2> (the true mean of the
  traceless stress of an isotropic fluid is zero, so no mean is removed:
  unbiased).
* MSD_mr(tau): the same after removing the replica's sample mean rate (the
  endpoint rate); for tau beyond the correlation time its expectation is
  MSD(tau) (1 - tau / t_run) (Brownian bridge), which is corrected for.
* coefficient(tau) = pref MSD / (2 tau), the classical Helfand form; it
  converges as 1 - tau_c / tau.
* window slope: least-squares slope of MSD over [a, b], eta = pref slope / 2
  (the intercept is free, so the short-time transient does not bias it);
  for the mean-removed form the slope is divided by 1 - (a + b) / t_run.
"""

import json
import math
import os

import numpy as np

from .transport import _msd_fft

SHEAR_COMPONENTS = (("xx", 1.0), ("yy", 1.0), ("zz", 1.0), ("xy", 2.0), ("xz", 2.0), ("yz", 2.0))
OFF_DIAGONAL = ("xy", "xz", "yz")
N_GRID = 64


def load_columns(run_dir, names):
    """Selected columns of currents.bin (memory-mapped; only these are copied)."""
    with open(os.path.join(run_dir, "currents.json")) as f:
        meta = json.load(f)
    n = meta["ncols"]
    cols = meta["columns"]
    raw = np.memmap(os.path.join(run_dir, "currents.bin"), dtype="<f8", mode="r")
    rows = len(raw) // n
    x = raw[: rows * n].reshape(rows, n)
    out = {nm: np.array(x[:, cols.index(nm)]) for nm in names}
    del raw, x
    return out


def traceless_pv(c, a):
    """Traceless symmetric component `a` of the molecular PV tensor from the stored full tensor."""
    tr3 = (c["PVmol_xx"] + c["PVmol_yy"] + c["PVmol_zz"]) / 3.0
    if a in ("xx", "yy", "zz"):
        return c[f"PVmol_{a}"] - tr3
    i, j = a
    return 0.5 * (c[f"PVmol_{i}{j}"] + c[f"PVmol_{j}{i}"])


def _slope(tau, y):
    A = np.vstack([tau, np.ones_like(tau)]).T
    return float(np.linalg.lstsq(A, y, rcond=None)[0][0])


OUTLIER_Z = 30.0


def integrity(t, G, P):
    """Time grid and running-integral checks: non-uniform steps, and the
    increments of G against the trapezoid of the stored instantaneous values.
    They differ because the engine integrates at every current sample and
    the storage is coarser: short stress spikes (collisions, bond vibration)
    between stored rows give a heavy-tailed residual, so outliers alone do
    not indicate a defect (restarts are bit-exact: Rust test
    an_md_run_stopped_and_killed_mid_production_resumes_bit_for_bit).
    Returns the tail counts and the repaired integrals (increments beyond
    OUTLIER_Z robust SD replaced by the trapezoid), whose effect on eta is
    reported by `replica`."""
    dt = np.diff(t)
    h = float(np.median(dt))
    bad_steps = int(np.sum(np.abs(dt - h) > 1e-6 * max(h, 1e-300)))
    zmax, counts, repaired, frac = 0.0, {10: 0, 20: 0, 30: 0}, {}, 0.0
    for k in G:
        inc = np.diff(G[k])
        trap = 0.5 * dt * (P[k][1:] + P[k][:-1])
        r = inc - trap
        mad = float(np.median(np.abs(r - np.median(r)))) * 1.4826
        z = np.abs(r - np.median(r)) / mad if mad > 0 else np.zeros_like(r)
        zmax = max(zmax, float(z.max()))
        for c in counts:
            counts[c] += int(np.sum(z > c))
        bad = z > OUTLIER_Z
        frac = max(frac, float(np.sum(np.abs(r[bad]))) / max(float(np.sum(np.abs(inc))), 1e-300))
        fixed = np.where(bad, trap, inc)
        repaired[k] = np.concatenate([[G[k][0]], G[k][0] + np.cumsum(fixed)])
    return ({"dt": h, "rows": int(len(t)), "non_uniform_steps": bad_steps, "increment_outlier_z_max": zmax,
             "outliers_above": {str(c): v for c, v in counts.items()}, "outlier_weight": frac}, repaired)


def replica(run_dir, windows, t_max, T_scale=1.0, blocks=4, block_windows=()):
    """Helfand curves, window slopes, offsets, drift and block slopes of one replica."""
    names = ["t", "E_tot"] + [f"PVmol_{a}{b}" for a in "xyz" for b in "xyz"] + \
        [f"G_Pmol_{a}" for a, _ in SHEAR_COMPONENTS]
    c = load_columns(run_dir, names)
    with open(os.path.join(run_dir, "results.json")) as f:
        res = json.load(f)
    with open(os.path.join(run_dir, "config.json")) as f:
        n_particles = json.load(f)["n"]
    t = c["t"] - c["t"][0]
    t_run = float(t[-1])
    V, Tt = res["volume"], res["temperature_target"]
    pref = T_scale / (10.0 * V * Tt)
    G = {a: c[f"G_Pmol_{a}"] for a, _ in SHEAR_COMPONENTS}
    P = {a: traceless_pv(c, a) for a, _ in SHEAR_COMPONENTS}
    integ, G_fix = integrity(t, G, P)
    out = {"dir": run_dir, "t_run": t_run, "integrity": integ}
    h = out["integrity"]["dt"]
    lmax = min(int(t_max / h), len(t) - 2)
    lag = np.arange(lmax + 1) * h
    msd_raw = np.zeros(lmax + 1)
    msd_mr = np.zeros(lmax + 1)
    msd_fix = np.zeros(lmax + 1)
    means, halves, d_comp = {}, {}, {}
    mid = len(t) // 2
    for a, w in SHEAR_COMPONENTS:
        g = G[a] - G[a][0]
        m = float(g[-1] / t_run)
        means[a] = m
        halves[a] = (float((g[mid] - g[0]) / (t[mid] - t[0])), float((g[-1] - g[mid]) / (t[-1] - t[mid])))
        mr = _msd_fft(g)[: lmax + 1]
        msd_raw += w * mr
        msd_mr += w * _msd_fft(g - m * t)[: lmax + 1]
        msd_fix += w * _msd_fft(G_fix[a] - G_fix[a][0])[: lmax + 1]
        sel = (lag >= windows[0][0]) & (lag <= windows[0][1])
        d_comp[a] = _slope(lag[sel], mr[sel]) / 2.0  # int_0^inf C_a, from the first window
    grid = np.unique(np.geomspace(h, lag[-1], N_GRID) // h * h)
    gi = (grid / h).round().astype(int)
    gi = gi[gi > 0]
    loc = []
    for i in gi:
        sel = (lag >= lag[i] / 1.25) & (lag <= lag[i] * 1.25)
        loc.append(pref * _slope(lag[sel], msd_raw[sel]) / 2 if sel.sum() >= 5 else float("nan"))
    out["curve"] = {"tau": lag[gi].tolist(),
                    "msd_raw": (pref * msd_raw[gi]).tolist(),
                    "local_slope_raw": loc,
                    "coef_raw": (pref * msd_raw[gi] / (2 * lag[gi])).tolist(),
                    "coef_mr": (pref * msd_mr[gi] / (2 * lag[gi]) / (1 - lag[gi] / t_run)).tolist()}
    out["windows"] = []
    for a, b in windows:
        sel = (lag >= a) & (lag <= b)
        if sel.sum() < 3:
            continue
        out["windows"].append({"window": [a, b],
                               "raw": pref * _slope(lag[sel], msd_raw[sel]) / 2,
                               "mr": pref * _slope(lag[sel], msd_mr[sel]) / 2 / (1 - (a + b) / t_run),
                               "outliers_repaired": pref * _slope(lag[sel], msd_fix[sel]) / 2})
    # offsets: sample means against their expected spread 2 int C / t_run
    out["offsets"] = {"means": means, "halves": halves, "int_C": d_comp,
                      "chi2_offdiag": float(sum(means[a] ** 2 / (2 * d_comp[a] / t_run) for a in OFF_DIAGONAL)),
                      "chi2_halves_offdiag": float(sum((halves[a][1] - halves[a][0]) ** 2 / (8 * d_comp[a] / t_run)
                                                       for a in OFF_DIAGONAL)),
                      "ratio_diag": float(sum(means[a] ** 2 for a in ("xx", "yy", "zz"))
                                          / sum(2 * d_comp[a] / t_run for a in ("xx", "yy", "zz"))),
                      "offset_term_at_1000": float(pref * sum(w * means[a] ** 2 for a, w in SHEAR_COMPONENTS)
                                                   * 1000.0)}
    # energy drift
    E = c["E_tot"]
    sl = _slope(t, E)
    out["drift"] = {"dE_dt_per_particle": sl / n_particles,
                    "dE_over_run_per_particle": sl * t_run / n_particles,
                    "E_sd_per_particle": float(np.std(E) / n_particles)}
    # blocks
    out["blocks"] = []
    if blocks > 1:
        edges = np.linspace(0, len(t) - 1, blocks + 1).astype(int)
        for k in range(blocks):
            i0, i1 = edges[k], edges[k + 1]
            tb = t[i0:i1 + 1] - t[i0]
            lb = min(lmax, len(tb) // 4)
            msd = np.zeros(lb + 1)
            for a, w in SHEAR_COMPONENTS:
                msd += w * _msd_fft(G[a][i0:i1 + 1] - G[a][i0])[: lb + 1]
            lb_ = np.arange(lb + 1) * h
            row = {}
            for a, b in block_windows:
                sel = (lb_ >= a) & (lb_ <= b)
                row[f"{a:g}-{b:g}"] = pref * _slope(lb_[sel], msd[sel]) / 2 if sel.sum() >= 3 else float("nan")
            out["blocks"].append(row)
    return out


def stats(x):
    x = np.asarray([v for v in x if v is not None and math.isfinite(v)], float)
    if len(x) < 2:
        return {"mean": float(x.mean()) if len(x) else float("nan"), "se": float("nan"), "n": int(len(x))}
    return {"mean": float(x.mean()), "se": float(x.std(ddof=1) / math.sqrt(len(x))), "n": int(len(x))}


def chi2_sf(x, k):
    """Upper tail of chi^2 with k degrees of freedom (regularized gamma; no scipy needed)."""
    try:
        from scipy.stats import chi2
        return float(chi2.sf(x, k))
    except ImportError:  # pragma: no cover
        a, s, term, n = k / 2.0, 0.0, 1.0 / (k / 2.0), 0
        xx = x / 2.0
        while term > 1e-15 * max(s, 1e-300) and n < 10000:
            s += term
            n += 1
            term *= xx / (a + n)
        return float(max(0.0, 1.0 - s * math.exp(-xx + a * math.log(xx) - math.lgamma(a))))
