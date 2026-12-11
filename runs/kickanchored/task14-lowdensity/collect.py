#!/usr/bin/env python3
"""Collect task 14 (or any run tree with the same tables): per point
(model, rho, T) the replica mean and the jackknife error of

    f_d, K = n_D / n_M^2 (sigma^3) vs the design K, k_a, k_d, K_kin = k_a / k_d,
    tau_r, p vs the ideal reacting gas, phase check,
    D_self (Einstein), D_monomer, D_dimer, eta,
    lambda_eq, lambda_J=0, lambda_R = lambda_eq - lambda_J=0,
    h_eff = L_ed / L_dd (enthalpy carried per dimer, k_B T units),
    D_12 from L_dd, and Butler-Brokaw lambda_R(BB) = k n D12 (h/kT)^2 x_D x_M / (1 + x_D)^2.

    python3 collect.py CAMPAIGN_DIR [CAMPAIGN_DIR ...] [--fit 0.2 0.6] [--csv out.csv] [--dh-kT X ...]

Einstein/Helfand slopes are fitted over lags between --fit ps (default
300-2000 ps, past the ~100-200 ps decay of the dilute-gas currents), using
lags with >= 20 time origins.
"""

import argparse
import csv
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

KB = 1.380649e-23
SIGMA = 3.727  # A
DESIGN_K = {2.0: 1.47, 4.0: 5.838, 6.0: 33.7}  # sigma^3, [D]/[M]^2


def table(path):
    with open(path) as f:
        r = csv.reader(f)
        names = next(r)
        rows = [[num(x) for x in row] for row in r]
    return names, np.array(rows) if rows else np.zeros((0, len(names)))


def num(x):
    try:
        return float(x)
    except ValueError:
        return float("nan")


def col(t, name):
    names, a = t
    return a[:, names.index(name)]


def mean_row(path):
    names, a = table(path)
    return dict(zip(names, a[0]))  # first row: the mean


def window(time, ncorr, fit):
    """Lags in [fit[0], fit[1]] ps with >= 20 correlations; for a short run
    the upper half of the lags it can resolve."""
    ok = ncorr >= 20
    m = ok & (time >= fit[0] * 1000) & (time <= fit[1] * 1000)
    if m.sum() < 3:
        tmax = time[ok].max()
        m = ok & (time >= 0.3 * tmax)
    return m


def slope(time, y, mask):
    return np.polyfit(time[mask], y[mask], 1)[0]


def run(d, fit):
    meta = json.load(open(d / "input.json"))
    r = {}
    cl = mean_row(d / "clusters.production.csv")
    av = mean_row(d / "averages.production.csv")
    r["f_d"] = cl["dimer_fraction"]
    nmol = cl["molecules"]
    r["big"] = (cl["clusters_of_3"] * 3 + cl["clusters_of_4"] * 4 + cl["clusters_of_5_or_more"] * 5) / nmol
    r["T"] = av["temperature_K"]
    r["p_bar"] = av["pressure_Pa"] / 1e5
    r["U"] = av["potential_energy_per_particle_K"]
    # events (last row: the whole run)
    if (d / "cluster_events.production.csv").exists():
        ev = table(d / "cluster_events.production.csv")
        last = {n: ev[1][-1, i] for i, n in enumerate(ev[0])}
        r["k_d"] = last["dissociation_rate_constant_per_ps"]
        r["k_a"] = last["association_rate_constant_A3_per_ps"]
        r["events"] = last["associations"] + last["dissociations"]
    else:
        r["k_d"] = r["k_a"] = r["events"] = float("nan")
    rel = mean_row(d / "cluster_relaxation.production.csv")
    r["tau_r_ps"] = rel["relaxation_time_fs"] / 1000
    # self diffusion: Einstein slope of the MSD, D = slope / 6
    df = table(d / "diffusion.production.csv")
    t, n, msd = col(df, "time_fs"), col(df, "correlations"), col(df, "msd_N_A2")
    m = window(t, n, fit)
    r["D"] = slope(t, msd, m) / 6 * 1e-5  # A^2/fs -> m^2/s * 1e-9? (A^2/fs = 1e-5 m^2/s)
    cd = table(d / "cluster_diffusion.production.csv")
    t, n = col(cd, "time_fs"), col(cd, "correlations")
    m = window(t, n, fit)
    r["D_mon"] = slope(t, col(cd, "hard_msd_monomer_A2"), m) / 6 * 1e-5
    r["D_dim"] = slope(t, col(cd, "hard_msd_dimer_A2"), m) / 6 * 1e-5
    vi = table(d / "viscosity.production.csv")
    t, n = col(vi, "time_fs"), col(vi, "correlations")
    m = window(t, n, fit)
    r["eta"] = slope(t, col(vi, "einstein_mPa_s_fs"), m)  # mPa s
    tc = table(d / "thermal_conductivity.production.csv")
    t, n = col(tc, "time_fs"), col(tc, "correlations")
    m = window(t, n, fit)
    r["s_ee"] = slope(t, col(tc, "einstein_W_per_m_K_fs"), m)  # W/m/K (already the conductivity)
    if "dimer_moment_A2" in tc[0]:
        r["s_dd"] = slope(t, col(tc, "dimer_moment_A2"), m)  # A^2/fs (per component)
        r["s_ed"] = slope(t, col(tc, "cross_moment_K_A2"), m)  # K A^2/fs
    r["volume"] = nmol / (meta_rho(meta) / SIGMA**3)
    r["n"] = nmol
    return r


def meta_rho(meta):
    import re
    return float(re.search(r"rho\* = ([0-9.eE+-]+)", meta["Description"]).group(1))


def derived(r):
    """Quantities from (replica-averaged) primary values."""
    o = dict(r)
    n = r["n"] / r["volume"]  # A^-3
    xd_frac = r["f_d"]  # fraction of molecules in dimers
    nD = n * xd_frac / 2
    nM = n * (1 - xd_frac)  # (ignoring the few in bigger clusters)
    o["K_sig3"] = nD / nM**2 / SIGMA**3
    o["K_kin_sig3"] = r["k_a"] / r["k_d"] / SIGMA**3 if r["k_d"] > 0 else float("nan")
    x_D = nD / (nD + nM)
    o["x_D"] = x_D
    o["p_ideal_bar"] = (nD + nM) * 1e30 * KB * r["T"] / 1e5
    if "s_dd" in r:
        T = r["T"]
        s_ee = r["s_ee"]
        # lambda_eq = scale * <dGe^2> slope; the same scale applied to
        # s_ed^2 / s_dd (K^2 A^2/fs) gives the reactive part.
        scale = KB / (1e-10 * 1e-15) / (2 * r["volume"] * T * T)  # (W/m/K) per (K^2 A^2 / fs) ... per fs of moment
        lam_R = scale * r["s_ed"] ** 2 / r["s_dd"]
        o["lam_eq"] = s_ee
        o["lam_R"] = lam_R
        o["lam_0"] = s_ee - lam_R
        o["h_eff_kT"] = -r["s_ed"] / r["s_dd"] / T  # enthalpy released on association, k_B T
        # Lambda = (1/3V) int <J_D J_D> = s_dd / (2 V) (A^-1 fs^-1), D12 = Lambda (1+x_D)^2 / (n_s x_D x_M)
        # with n_s = nD + nM the species (not the molecule) density; the
        # Butler-Brokaw product n_s D12 does not depend on that choice.
        Lam = r["s_dd"] / (2 * r["volume"])
        x_M = 1 - x_D
        n_s = nD + nM
        o["D12"] = Lam * (1 + x_D) ** 2 / (n_s * x_D * x_M) * 1e-5 if x_D > 0 else float("nan")  # m^2/s
        o["bb_factor"] = KB * n_s * 1e30 * x_D * x_M / (1 + x_D) ** 2  # times D12 (h/kT)^2 -> W/m/K
    return o


def jackknife(runs, fn):
    """Mean of fn over the replica average and its jackknife error per key."""
    keys = runs[0].keys()
    avg = lambda rs: {k: float(np.mean([x[k] for x in rs])) for k in keys if all(k in x for x in rs)}
    full = fn(avg(runs))
    m = len(runs)
    if m < 2:
        return full, {k: float("nan") for k in full}
    leave = [fn(avg(runs[:i] + runs[i + 1:])) for i in range(m)]
    err = {}
    for k in full:
        v = np.array([l.get(k, np.nan) for l in leave], dtype=float)
        err[k] = float(np.sqrt((m - 1) / m * np.nansum((v - np.nanmean(v)) ** 2)))
    return full, err


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("campaigns", nargs="+")
    ap.add_argument("--fit", type=float, nargs=2, default=[300.0, 2000.0], help="fit window of the Einstein slopes, ps")
    ap.add_argument("--csv")
    args = ap.parse_args()
    groups = defaultdict(list)
    outs = [(Path(c), o) for c in args.campaigns for o in sorted(Path(c).rglob("stdout.txt"))]
    for camp, out in outs:
        d = out.parent
        if "status               : completed" not in out.read_text() or not (d / "clusters.production.csv").exists():
            continue
        key = str(d.parent.relative_to(camp))
        try:
            groups[key].append(run(d, args.fit))
        except Exception as e:  # noqa: BLE001
            print(f"skip {d}: {e}", file=sys.stderr)
    cols = ["runs", "T", "f_d", "big", "K_sig3", "K_design", "K_kin_sig3", "k_a", "k_d", "events", "tau_r_ps",
            "p_bar", "p_ideal_bar", "D", "D_mon", "D_dim", "D12", "eta", "lam_eq", "lam_0", "lam_R", "lam_R_frac",
            "h_eff_kT", "lam_BB_heff", "ell_nm", "L_nm", "Da"]
    rows = []
    for key, runs in groups.items():
        if not runs:  # every run of the point skipped (above)
            continue
        def fn(r):
            o = derived(r)
            if "lam_R" in o:
                o["lam_R_frac"] = o["lam_R"] / o["lam_eq"]
                o["lam_BB_heff"] = o["bb_factor"] * o["D12"] * o["h_eff_kT"] ** 2
            o["ell_nm"] = math.sqrt(max(o["D12"] if o.get("D12", 0) == o.get("D12", 0) and "D12" in o else o["D"], 0) * o["tau_r_ps"] * 1e-12) * 1e9
            o["L_nm"] = o["volume"] ** (1 / 3) / 10
            o["Da"] = (o["L_nm"] / o["ell_nm"]) ** 2 if o["ell_nm"] > 0 else float("nan")
            return o
        val, err = jackknife(runs, fn)
        import re
        mD = re.search(r"toy-D(\d+(?:\.\d+)?)-B", key)
        val["K_design"] = DESIGN_K.get(float(mD.group(1)), float("nan")) if mD else float("nan")
        err["K_design"] = 0.0
        val["runs"], err["runs"] = len(runs), 0
        rows.append((key, val, err))
    if not rows:
        sys.exit("no run could be analysed (see the skip messages above)")
    fmt = lambda v, e: (f"{v:.4g}" if e != e or e == 0 else f"{v:.4g} ± {e:.2g}") if isinstance(v, float) else str(v)
    print("| point | " + " | ".join(cols) + " |")
    print("|---" * (len(cols) + 1) + "|")
    for key, val, err in rows:
        print(f"| {key} | " + " | ".join(fmt(val.get(c, float('nan')), err.get(c, float('nan'))) for c in cols) + " |")
    if args.csv:
        with open(args.csv, "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["point"] + [x for c in cols for x in (c, c + "_err")])
            for key, val, err in rows:
                w.writerow([key] + [x for c in cols for x in (val.get(c, ""), err.get(c, ""))])


if __name__ == "__main__":
    main()
