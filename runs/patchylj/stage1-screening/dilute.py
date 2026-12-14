#!/usr/bin/env python3
"""The dilute-gas validation of stage 1: does the measured association
constant converge to the pair (dilute-limit) K as the density falls, and
at which densities is the reacting gas dilute, homogeneous, matched
across the barriers and populated enough for the MD of stages 2 and 3?

    python3 dilute.py CAMPAIGN [CAMPAIGN ...] [--rho-max 0.05] [--results-dir DIR] [--plots]
    python3 dilute.py ... --print-validate     # the densities still to check at N = 1024 (full.sh dilute-b)

The campaigns are stage 1 campaigns (make_inputs.py): the dilute grid
and, reused, the existing points of other campaigns up to --rho-max
(stage1-grid and stage1-size at rho* = 0.05). On top of collect.py (the
replica means, the structure: S(k_min), the cell dispersion, the largest
group) every run's sample series (samples.*.csv, one sample every 10
cycles) gives, with block (Flyvbjerg-Petersen) and jackknife errors:

  K_N      V <N_D> / <N_M (N_M - 1)>: the canonical estimator, exact for an
           ideal reacting gas at any N (K_naive = V <N_D> / <N_M>^2, the
           estimator of collect.py, is biased by O(1/N): about -0.4 % at
           N = 256 and rho* = 0.005)
  Z        p V / (<N_species> kT), N_species = N - N_D (trimers are counted
           in collect.py's x_3, x_agg)
  tau      the integrated correlation time of N_D (cycles) and the
           effective number of independent samples
  equil.   z of the last quarter of the equilibration against the
           production, z of the two production halves, and the cycles the
           equilibration took to reach the production composition

per point (replicas combined by inverse variance; when they disagree, the
error is inflated by the Birge ratio) against the theory of the pair:
K_th = K_chem of the family table (the chemical criterion of the runs),
f_d^th = ideal mass action with K_th, Z_B2 = 1 + B2_nb rho_species (the
nonbonded second virial). The convergence: a weighted linear fit of
K / K_th against rho* per barrier (N = 256), whose intercept should be 1.

The deviations are classed: unresolved (|z| < 2), nonideal (resolved,
the replicas agree, equilibrated, on the fitted density trend), or
sampling (the replicas disagree, chi^2 beyond the 0.1 % level; not
equilibrated, |z| > 4; or off the trend by more than 3 errors).

The flags of a point and the selection (per series and N; every barrier
must pass):

  homogeneous   collect.py's: S(k_min) < 4, dispersion < 4, |drift| < 1.5
  dilute        |K / K_th - 1| <= --ni-tol-K (5 %) and |Z - 1| <= --ni-tol-Z
                (5 %): negligible nonideal effects; also reported with
                --ni-tol-Z-relaxed (10 %)
  agrees        |K / K_th - 1| <= --match-tol (the acceptance tolerance of
                stage 1, 10 %) with an error below half of it
  matched       the K / K_th of the barriers within --match-tol of each other
  populated     f_d >= --fd-min (0.05) and f_d <= 0.95, x_agg <= --agg-max
  events        at least --min-events-per-ns (1) estimated reaction events
                per ns in 1024 molecules (below)
  suitable      all of them, and the replicas consistent and equilibrated

The recommended density is the highest suitable one (the most reaction
events per molecule, the cheapest MD); the reference a lower density
where everything but populated and events holds (a check of the dilute
limit may hold few dimers): the highest at or below half of the
recommended one, else the highest below it. Points at N = 1024 (size series) must agree
with N = 256 within 2 errors (or 2 %).

Association and dissociation events are not available from Monte Carlo
(no dynamics). Instead, the high-pressure (transition-state) estimate of
the dissociation rate of the PMF, k_d = sqrt(kT / 2 pi mu) r_top^2
exp(-W(r_top)) / int_0^r_top r^2 exp(-W) dr, an upper bound, with the
events per ns of a box of 1024 molecules (association + dissociation,
2 N_D k_d) and the monomer collision frequency 4 sqrt(pi kT/m) rho sigma^2
(when k_d exceeds it, the reaction is collision-limited and the estimate
is too high).
"""

import argparse
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "lib"))
sys.path.insert(0, str(HERE.parents[2] / "scripts"))
import analysis as an  # noqa: E402
import collect as col  # noqa: E402
import common as c  # noqa: E402
import results  # noqa: E402

KB = col.KB
SIGMA_M = col.SIGMA_M
EPS_K = col.EPS_K
#: chi^2 (1 degree of freedom) at the 0.1 % level: two replicas disagree beyond
#: it. With about a hundred tests per campaign, the 1 % level would fail a
#: point by chance.
CHI2_1 = 10.83
#: |z| beyond which the equilibration, or the two production halves, differ.
Z_EQ = 4.0


# --- the statistics of one series ---


def block_error(x, min_blocks=16):
    """The standard error of the mean of a correlated series by blocking
    (Flyvbjerg-Petersen): the largest error of the levels with at least
    `min_blocks` blocks; and the naive error."""
    x = np.asarray(x, float)
    n = x.size
    if n < 2:
        return float("nan"), float("nan")
    naive = float(x.std(ddof=1) / math.sqrt(n))
    best = naive
    y = x.copy()
    while y.size >= 2 * min_blocks:
        y = 0.5 * (y[: y.size // 2 * 2: 2] + y[1: y.size // 2 * 2: 2])
        best = max(best, float(y.std(ddof=1) / math.sqrt(y.size)))
    return best, naive


def jackknife(fn, cols, blocks=50):
    """fn(means of cols) and its jackknife error over `blocks` contiguous
    blocks (each much longer than the correlation time)."""
    n = min(len(v) for v in cols)
    blocks = max(2, min(blocks, n // 2))
    edges = np.linspace(0, n, blocks + 1).astype(int)
    sums = np.array([[v[a:b].sum() for v in cols] for a, b in zip(edges[:-1], edges[1:])])
    lens = np.diff(edges).astype(float)
    total, count = sums.sum(axis=0), lens.sum()
    value = fn(total / count)
    loo = np.array([fn((total - s) / (count - m)) for s, m in zip(sums, lens)])
    err = math.sqrt((blocks - 1) / blocks * float(np.sum((loo - loo.mean()) ** 2)))
    return float(value), err


def z_of(a, ea, b, eb):
    d = math.hypot(ea, eb)
    return (a - b) / d if d > 0 else float("nan")


def series(run_dir, stage):
    t = an.table(Path(run_dir) / f"samples.{stage}.csv")
    if t is None or "dimer_fraction_box1" not in t or t["dimer_fraction_box1"].size < 4:
        return None
    return t


def run_series(run_dir, meta):
    """The dilute observables of one run from its sample series."""
    prod = series(run_dir, "production")
    if prod is None:
        return None
    n, rho = int(meta["n"]), float(meta["rho"])
    volume = n / rho
    t_star = float(meta["temperature_K"]) / EPS_K
    fd = prod["dimer_fraction_box1"]
    nd = fd * n / 2.0
    nm = n - 2.0 * nd
    pstar = prod["pressure_box1_Pa"] * SIGMA_M ** 3 / (EPS_K * KB)
    every = float(np.median(np.diff(prod["cycle"]))) if prod["cycle"].size > 1 else 1.0
    out = {"samples": int(fd.size), "every_cycles": every}
    out["K_N"], out["K_N_err"] = jackknife(lambda m: volume * m[0] / m[1], [nd, nm * (nm - 1.0)])
    out["K_naive"], out["K_naive_err"] = jackknife(lambda m: volume * m[0] / m[1] ** 2, [nd, nm])
    out["Z"], out["Z_err"] = jackknife(lambda m: m[0] * volume / ((n - m[1]) * t_star), [pstar, nd])
    out["f_d"] = float(fd.mean())
    out["f_d_err"], naive = block_error(fd)
    out["N_D"] = float(nd.mean())
    out["N_M"] = float(nm.mean())
    out["var_N_D"] = float(nd.var())
    tau = 0.5 * (out["f_d_err"] / naive) ** 2 if naive > 0 else float("nan")
    out["tau_cycles"] = tau * every
    out["n_eff"] = fd.size / (2.0 * tau) if tau > 0 else float("nan")
    half = fd.size // 2
    ea, eb = block_error(fd[:half])[0], block_error(fd[half:])[0]
    out["halves_z"] = z_of(float(fd[:half].mean()), ea, float(fd[half:].mean()), eb)
    eq = series(run_dir, "equilibration")
    if eq is not None:
        efd = eq["dimer_fraction_box1"]
        tail = efd[3 * efd.size // 4:]
        et, _ = block_error(tail, 8)
        out["equil_z"] = z_of(float(tail.mean()), et, out["f_d"], out["f_d_err"])
        # the relaxation: the first window (1/50 of the equilibration) whose
        # mean lies within 3 errors (or 5 %) of the production mean
        w = max(1, efd.size // 50)
        means = [efd[i:i + w].mean() for i in range(0, efd.size - w + 1, w)]
        sd_w = math.sqrt(float(fd.var()) * max(1.0, 2.0 * tau) / w)  # the error of a window mean
        tol = max(3.0 * sd_w, 0.05 * out["f_d"])
        k = next((i for i, m in enumerate(means) if abs(m - out["f_d"]) <= tol), None)
        ecyc = float(eq["cycle"][-1] - eq["cycle"][0]) if eq["cycle"].size > 1 else float("nan")
        out["relax_cycles"] = float(k * w * every) if k is not None else float("nan")
        out["equil_cycles"] = ecyc
    else:
        out.update({"equil_z": float("nan"), "relax_cycles": float("nan"), "equil_cycles": float("nan")})
    cl = col.first_row(Path(run_dir) / "clusters.production.csv")
    if cl is not None:
        out["x_3"] = 3.0 * cl.get("clusters_of_3", 0.0) / n
    return out


# --- per point ---


def combine(values, errors):
    """The inverse-variance mean, its error (inflated by the Birge ratio
    when the values scatter more than their errors) and chi^2 (n - 1 dof)."""
    v = np.array(values, float)
    e = np.array(errors, float)
    ok = np.isfinite(v) & np.isfinite(e) & (e > 0)
    if not ok.any():
        return float("nan"), float("nan"), float("nan")
    v, e = v[ok], e[ok]
    w = 1.0 / e ** 2
    m = float(np.sum(w * v) / np.sum(w))
    err = float(math.sqrt(1.0 / np.sum(w)))
    chi2 = float(np.sum(w * (v - m) ** 2)) if v.size > 1 else 0.0
    if v.size > 1 and chi2 / (v.size - 1) > 1.0:
        err *= math.sqrt(chi2 / (v.size - 1))
    return m, err, chi2


def ideal_fd(K, rho):
    x = K * rho
    return 1.0 - (math.sqrt(1.0 + 8.0 * x) - 1.0) / (4.0 * x)


_TST = {}
_trapz = getattr(np, "trapezoid", None) or np.trapz


def tst(spec):
    """The PMF transition-state dissociation rate (per tau) of a model at its T*."""
    if spec not in _TST:
        import patchylj_family as fam
        model = c.plm.load(spec)
        res = fam.analyse(model["patch"], model["T_star"], full=True)
        R, W = res["_R"], res["_W"]
        inside = R <= res["r_top"]
        integral = float(_trapz(R[inside] ** 2 * np.exp(-W[inside]), R[inside]))
        flux = math.sqrt(model["T_star"] / (2.0 * math.pi * 0.5))  # mu = m / 2, m = 1
        _TST[spec] = flux * res["r_top"] ** 2 * math.exp(-res["w_top"]) / integral
    return _TST[spec]


def analyse(campaigns, args):
    """The rows of collect.py with the dilute observables, theory and flags."""
    rows = col.collect(campaigns, args)  # only rho* <= args.rho_max
    per = defaultdict(list)
    for camp in campaigns:
        man = an.manifest(camp)
        for run, meta in man["runs"].items():
            if meta["rho"] > args.rho_max + 1e-12:
                continue
            d = Path(camp) / run
            if an.status(d) not in ("completed", "interrupted"):
                continue
            s = run_series(d, meta)
            if s is not None:
                per[col.point_key(meta)].append(s)
    tau_ns = c.tau_fs() * 1e-6
    for r in rows:
        runs = per.get((r["series"], r["group"], r["B"], r["T_star"], r["rho"], r["n"]), [])
        r["series_runs"] = len(runs)
        for name in ("K_N", "K_naive", "Z", "f_d"):
            m, e, chi2 = combine([x[name] for x in runs], [x[name + "_err"] for x in runs])
            r[name + "_ts"], r[name + "_ts_err"] = m, e
            if name == "K_N":
                r["replica_chi2"] = chi2
        for name in ("tau_cycles", "n_eff", "relax_cycles", "equil_cycles", "N_D", "N_M", "x_3"):
            vals = [x.get(name, float("nan")) for x in runs]
            r[name] = float(np.nanmean(vals)) if runs and np.isfinite(vals).any() else float("nan")
        r["equil_z_max"] = max((abs(x["equil_z"]) for x in runs if np.isfinite(x["equil_z"])), default=float("nan"))
        r["halves_z_max"] = max((abs(x["halves_z"]) for x in runs if np.isfinite(x["halves_z"])), default=float("nan"))
        model = c.plm.load(r["spec"])
        r["K_th"] = model["observables"].get("K_chem", r.get("K_pair"))
        r["K_target"] = model.get("K_target")
        r["K_rel"] = r["K_N_ts"] / r["K_th"] - 1.0
        r["K_rel_err"] = r["K_N_ts_err"] / r["K_th"]
        r["K_z"] = r["K_rel"] / r["K_rel_err"] if r["K_rel_err"] > 0 else float("nan")
        r["f_d_th"] = ideal_fd(r["K_th"], r["rho"])
        r["f_d_rel"] = r["f_d_ts"] / r["f_d_th"] - 1.0
        r["S_ideal"] = 1.0 + r["f_d_ts"]  # S(k -> 0) of an ideal monomer-dimer gas
        r["S_over_ideal"] = r.get("S_k1", float("nan")) / r["S_ideal"]
        kd = tst(r["spec"])
        r["kd_tst_per_ns"] = kd / tau_ns
        r["collisions_per_ns"] = 4.0 * math.sqrt(math.pi * r["T_star"]) * r["rho"] / tau_ns
        r["events_per_ns_N1024"] = 2.0 * r["f_d_ts"] * 1024 / 2.0 * r["kd_tst_per_ns"]
        r["md_core_hours_per_ns_N1024"] = c.md_hours(1024, 1e6 / c.production_dt(model), r["rho"])
    fits = fit(rows)
    flag(rows, args)
    return rows, fits


def fit(rows):
    """Per barrier and T* (N = 256, grid-like series): K / K_th = a0 + a1 rho*
    weighted; the residual of every point from the trend."""
    out = {}
    by = defaultdict(list)
    for r in rows:
        if r["series"] != "size" and np.isfinite(r["K_rel"]) and r["K_rel_err"] > 0:
            by[(r["group"], r["B"], r["T_star"])].append(r)
    for key, rs in by.items():
        if len(rs) < 2:
            continue
        x = np.array([r["rho"] for r in rs])
        y = np.array([1.0 + r["K_rel"] for r in rs])
        w = 1.0 / np.array([r["K_rel_err"] for r in rs]) ** 2
        A = np.vstack([np.ones_like(x), x]).T
        cov = np.linalg.inv(A.T @ (A * w[:, None]))
        a = cov @ (A.T @ (w * y))
        chi2 = float(np.sum(w * (y - A @ a) ** 2))
        dof = max(1, len(rs) - 2)
        scale = max(1.0, chi2 / dof) if len(rs) > 2 else 1.0
        err = np.sqrt(np.diag(cov) * scale)
        out[key] = {"a0": float(a[0]), "a0_err": float(err[0]), "a1": float(a[1]), "a1_err": float(err[1]),
                    "chi2_dof": chi2 / dof, "points": len(rs), "rho_max": float(x.max())}
        for r in rows:
            if (r["group"], r["B"], r["T_star"]) == key:
                pred = a[0] + a[1] * r["rho"]
                r["trend_resid_z"] = ((1.0 + r["K_rel"]) - pred) / r["K_rel_err"] if r["K_rel_err"] > 0 else float("nan")
    for r in rows:
        r.setdefault("trend_resid_z", float("nan"))
    return out


def classify(r):
    if not np.isfinite(r["K_z"]):
        return "-"
    if abs(r["K_z"]) < 2.0:
        return "unresolved"
    sampling = (r["replica_chi2"] > CHI2_1 or r["equil_z_max"] > Z_EQ or r["halves_z_max"] > Z_EQ
                or (np.isfinite(r["trend_resid_z"]) and abs(r["trend_resid_z"]) > 3.0))
    return "sampling" if sampling else "nonideal"


def flag(rows, args):
    groups = defaultdict(list)
    for r in rows:
        groups[(r["series"], r["group"], r["T_star"], r["rho"], r["n"])].append(r)
    for g in groups.values():
        rel = [1.0 + r["K_rel"] for r in g if np.isfinite(r["K_rel"])]
        errs = [r["K_rel_err"] for r in g if np.isfinite(r["K_rel"])]
        spread = (max(rel) / min(rel) - 1.0) if len(rel) > 1 else float("nan")
        m, _, chi2 = combine(rel, errs)
        for r in g:
            r["K_spread_over_B_ts"] = spread
            r["K_chi2_over_B"] = chi2 / max(1, len(rel) - 1)
            r["matched_ts"] = bool(len(rel) < 2 or spread <= args.match_tol)
    for r in rows:
        dev = r["K_rel"]
        r["deviation"] = classify(r)
        r["consistent"] = bool(r["replica_chi2"] <= CHI2_1 or r["series_runs"] < 2)
        r["equilibrated"] = bool(not (r["equil_z_max"] > Z_EQ) and not (r["halves_z_max"] > Z_EQ))
        r["agrees"] = bool(abs(dev) <= args.match_tol and r["K_rel_err"] <= args.match_tol / 2)
        zdev = abs(r["Z_ts"] - 1.0)
        r["dilute"] = bool(abs(dev) <= args.ni_tol_K and zdev <= args.ni_tol_Z)
        r["dilute_relaxed"] = bool(abs(dev) <= args.ni_tol_K and zdev <= args.ni_tol_Z_relaxed)
        r["populated"] = bool(args.fd_min <= r["f_d_ts"] <= 0.95 and r["x_agg"] <= args.agg_max)
        r["events_ok"] = bool(r["events_per_ns_N1024"] >= args.min_events_per_ns)
        base = bool(r.get("homogeneous") and r["agrees"] and r["matched_ts"] and r["x_agg"] <= args.agg_max
                    and r["consistent"] and r["equilibrated"])
        # a reference point of the dilute limit may hold fewer dimers and events
        r["reference_ok"] = bool(base and r["dilute"])
        r["reference_ok_relaxed"] = bool(base and r["dilute_relaxed"])
        r["suitable"] = bool(r["reference_ok"] and r["populated"] and r["events_ok"])
        r["suitable_relaxed"] = bool(r["reference_ok_relaxed"] and r["populated"] and r["events_ok"])
    # N = 1024 against N = 256 at the same point
    small = {(r["group"], r["B"], r["T_star"], r["rho"]): r for r in rows if r["series"] != "size"}
    for r in rows:
        if r["series"] == "size":
            s = small.get((r["group"], r["B"], r["T_star"], r["rho"]))
            if s is None:
                r["size_consistent"] = None
                continue
            d = abs(r["K_N_ts"] - s["K_N_ts"])
            r["size_consistent"] = bool(d <= max(2.0 * math.hypot(r["K_N_ts_err"], s["K_N_ts_err"]),
                                                 0.02 * s["K_N_ts"]))
        else:
            r["size_consistent"] = None


def selection(rows, key="suitable"):
    """Per series, group, T*, N: the densities where every barrier is
    `key`; the recommended (highest) and the reference: a lower density
    where every barrier passes all but the population and event criteria
    (the highest at or below half of the recommended one, else the
    highest below it)."""
    out = {}
    by = defaultdict(lambda: defaultdict(list))
    for r in rows:
        by[(r["series"], r["group"], r["T_star"], r["n"])][r["rho"]].append(r)
    for (series_, group, t_star, n), dens in sorted(by.items()):
        def passes(rs, k):
            return bool(rs and all(x[k] for x in rs)
                        and (series_ != "size" or all(x["size_consistent"] is not False for x in rs)))
        ok = sorted(rho for rho, rs in dens.items() if passes(rs, key))
        rec = ok[-1] if ok else None
        ref_key = key.replace("suitable", "reference_ok")
        below = sorted(rho for rho, rs in dens.items() if rec is not None and rho < rec - 1e-12 and passes(rs, ref_key))
        lower = [d for d in below if d <= rec / 2 + 1e-12] or below
        out[f"{series_}/{group}/T*={t_star:g}/N={n}"] = {
            "series": series_, "group": group, "T_star": t_star, "n": n, "criterion": key,
            "suitable_densities": ok, "recommended_density": rec, "reference_density": lower[-1] if lower else None}
    return out


def validate_densities(rows, sel):
    """The recommended and reference densities of the N = 256 selection
    without an N = 1024 point yet."""
    have = {(r["group"], r["T_star"], r["rho"]) for r in rows if r["series"] == "size"}
    want = []
    for s in sel.values():
        if s["series"] == "size":
            continue
        for d in (s["recommended_density"], s["reference_density"]):
            if d is not None and (s["group"], s["T_star"], d) not in have:
                want.append(d)
    return sorted(set(want))


# --- the report ---


def f(v, d=4):
    if v is None:
        return "-"
    if isinstance(v, bool):
        return "yes" if v else "no"
    if isinstance(v, str):
        return v
    return an.fmt(v, d) if np.isfinite(v) else "-"


def pm(v, e, d=3):
    return an.pm(v, e, d) if np.isfinite(v) and np.isfinite(e) else f(v)


def report(rows, fits, sel, sel_relaxed, args):
    dt_fs = c.production_dt(c.plm.load(rows[0]["spec"])) if rows else float("nan")
    rows = sorted(rows, key=lambda r: (r["series"] != "grid", r["series"], r["n"], r["B"], r["rho"]))
    L = ["### Composition and the dilute-limit K", "",
         "K = V <N_D> / <N_M (N_M - 1)> from the sample series (jackknife errors, replicas by inverse variance); "
         "K_th = K_chem of the pair (the chemical criterion of the runs); f_d^th = ideal mass action with K_th. "
         "deviation: unresolved (|z| < 2), nonideal (resolved, consistent, on the density trend) or sampling.", ""]
    hdr = ["series", "B", "rho*", "N", "reps", "f_d", "f_d^th", "N_D per box", "K", "K_th", "K/K_th - 1",
           "z", "deviation", "K_naive", "K spread over B", "matched", "x_3", "x_agg"]
    body = [[r["series"], f(r["B"]), f(r["rho"]), str(r["n"]), str(r["series_runs"]), pm(r["f_d_ts"], r["f_d_ts_err"]),
             f(r["f_d_th"], 3), f(r["N_D"], 3), pm(r["K_N_ts"], r["K_N_ts_err"]), f(r["K_th"]),
             pm(r["K_rel"], r["K_rel_err"], 2), f(r["K_z"], 2), r["deviation"], f(r["K_naive_ts"]),
             f(r["K_spread_over_B_ts"], 3), f(r["matched_ts"]), f(r["x_3"], 2), f(r["x_agg"], 2)] for r in rows]
    L += [results.md_table(hdr, body), "", "### Equation of state, homogeneity and sampling", "",
          "Z = p V / (N_species kT) against the nonbonded second virial Z_B2 = 1 + B2_nb rho_species; "
          "S(k_min) against 1 + f_d, its value for an ideal monomer-dimer gas. tau: the correlation time of "
          "N_D; n_eff the independent samples per run; equil. z: the last quarter of the equilibration against "
          "the production; halves z: the two production halves; relax: the cycles until the equilibration "
          "reached the production composition.", ""]
    hdr = ["series", "B", "rho*", "N", "Z", "Z_B2", "S(k_min)", "S/(1+f_d)", "dispersion", "largest group",
           "homogeneous", "tau (cycles)", "n_eff", "equil. z", "halves z", "relax (cycles)", "replica chi2",
           "N=1024 agrees"]
    body = [[r["series"], f(r["B"]), f(r["rho"]), str(r["n"]), pm(r["Z_ts"], r["Z_ts_err"]), f(r.get("Z_B2"), 4),
             f(r.get("S_k1"), 3), f(r["S_over_ideal"], 3), f(r.get("dispersion"), 3), f(r.get("largest_group"), 3),
             f(r.get("homogeneous")), f(r["tau_cycles"], 3), f(r["n_eff"], 3), f(r["equil_z_max"], 2),
             f(r["halves_z_max"], 2), f(r["relax_cycles"], 3), f(r["replica_chi2"], 3),
             f(r["size_consistent"])] for r in rows]
    L += [results.md_table(hdr, body), "", "### Convergence to the dilute limit", "",
          "Weighted fit K / K_th = a0 + a1 rho* over the N = 256 points of each barrier: a0 = 1 means the "
          "measured K converges to the pair K as rho* -> 0.", ""]
    hdr = ["group", "B", "T*", "points", "rho* max", "a0", "(a0 - 1) / err", "a1 (sigma^3)", "chi2/dof"]
    body = [[g, f(b), f(t), str(v["points"]), f(v["rho_max"]), pm(v["a0"], v["a0_err"], 3),
             f((v["a0"] - 1.0) / v["a0_err"], 2) if v["a0_err"] > 0 else "-", pm(v["a1"], v["a1_err"], 2),
             f(v["chi2_dof"], 3)] for (g, b, t), v in sorted(fits.items())]
    L += [results.md_table(hdr, body), "", "### Reaction events (estimates for the MD)", "",
          "Monte Carlo has no dynamics: no event counts. k_d: the transition-state dissociation rate of the PMF "
          "(high-pressure limit, an upper bound); events: association + dissociation per ns in a box of 1024 "
          "molecules at the measured f_d; collisions: per monomer and ns (hard spheres of diameter sigma). Where "
          "k_d exceeds the collision rate, the reaction is collision-limited and the estimate too high. MD cost: "
          f"core-hours per ns of 1024 molecules at the production step of the family ({dt_fs:g} fs, "
          "the cost model of runs/lib/common.py).", ""]
    hdr = ["B", "rho*", "k_d TST (1/ns)", "collisions (1/ns)", "k_d / collisions", "events per ns (N = 1024)",
           "MD core-h per ns (N = 1024)"]
    seen = set()
    body = []
    for r in rows:
        if r["series"] == "size" or (r["B"], r["rho"]) in seen:
            continue
        seen.add((r["B"], r["rho"]))
        body.append([f(r["B"]), f(r["rho"]), f(r["kd_tst_per_ns"], 3), f(r["collisions_per_ns"], 3),
                     f(r["kd_tst_per_ns"] / r["collisions_per_ns"], 3), f(r["events_per_ns_N1024"], 3),
                     f(r["md_core_hours_per_ns_N1024"], 3)])
    L += [results.md_table(hdr, body), "", "### Flags and selection", "",
          f"dilute: |K/K_th - 1| <= {args.ni_tol_K:g} and |Z - 1| <= {args.ni_tol_Z:g} (relaxed: "
          f"{args.ni_tol_Z_relaxed:g}); agrees: |K/K_th - 1| <= {args.match_tol:g}; matched: K/K_th of the barriers "
          f"within {args.match_tol:g}; populated: {args.fd_min:g} <= f_d <= 0.95, x_agg <= {args.agg_max:g}; "
          f"events: at least {args.min_events_per_ns:g} estimated events per ns in 1024 molecules; suitable: all of "
          "them, homogeneous, the replicas consistent and equilibrated. The reference density needs all but "
          "populated and events.", ""]
    hdr = ["series", "B", "rho*", "N", "homogeneous", "dilute", "dilute (relaxed)", "agrees", "matched", "populated",
           "events", "consistent", "equilibrated", "suitable", "suitable (relaxed)"]
    body = [[r["series"], f(r["B"]), f(r["rho"]), str(r["n"]), f(r.get("homogeneous")), f(r["dilute"]),
             f(r["dilute_relaxed"]), f(r["agrees"]), f(r["matched_ts"]), f(r["populated"]), f(r["events_ok"]),
             f(r["consistent"]), f(r["equilibrated"]), f(r["suitable"]), f(r["suitable_relaxed"])] for r in rows]
    L += [results.md_table(hdr, body), ""]
    for name, s in (("strict", sel), ("relaxed", sel_relaxed)):
        L.append(f"Densities at which every barrier is suitable ({name}):")
        L.append("")
        for key, v in s.items():
            L.append(f"- {key}: {v['suitable_densities'] or 'none'}; recommended rho* = {v['recommended_density']}, "
                     f"reference rho* = {v['reference_density']}")
        L.append("")
    return "\n".join(L)


def plots(rows, fits, out_dir):
    plt = an.maybe_pyplot()
    if plt is None:
        return
    out_dir.mkdir(parents=True, exist_ok=True)
    fig, axes = plt.subplots(1, 3, figsize=(14, 4))
    for b in sorted({r["B"] for r in rows}):
        for series_, mark in (("grid", "o"), ("size", "s")):
            g = sorted((r for r in rows if r["B"] == b and (r["series"] == "size") == (series_ == "size")),
                       key=lambda r: r["rho"])
            if not g:
                continue
            x = [r["rho"] for r in g]
            lab = f"B = {b:g}" + (" (N = 1024)" if series_ == "size" else "")
            line = axes[0].errorbar(x, [1 + r["K_rel"] for r in g], [r["K_rel_err"] for r in g], fmt=mark,
                                    label=lab, capsize=2, mfc="none" if series_ == "size" else None)
            fitv = next((v for (grp, bb, t), v in fits.items() if bb == b), None)
            if fitv and series_ == "grid":
                xx = np.linspace(0, max(x), 50)
                axes[0].plot(xx, fitv["a0"] + fitv["a1"] * xx, "-", color=line[0].get_color(), lw=0.8)
            axes[1].errorbar([r["rho_species"] for r in g], [r["Z_ts"] for r in g], [r["Z_ts_err"] for r in g],
                             fmt=mark, capsize=2, mfc="none" if series_ == "size" else None)
            axes[2].plot(x, [r["f_d_ts"] / r["f_d_th"] for r in g], mark + "-", mfc="none" if series_ == "size" else None)
    rs = [r for r in rows if r["series"] != "size"]
    if rs:
        xs = sorted({r["rho_species"] for r in rs})
        b2 = float(np.nanmedian([r["B2_nb"] for r in rs]))
        axes[1].plot([0] + xs, [1 + b2 * x for x in [0] + xs], "k:", label="1 + B2_nb rho_s")
        axes[1].legend(fontsize=7)
    axes[0].axhline(1, color="k", lw=0.5)
    axes[0].set_xlabel("rho*")
    axes[0].set_ylabel("K / K_th")
    axes[0].legend(fontsize=6)
    axes[1].set_xlabel("rho_species sigma^3")
    axes[1].set_ylabel("Z = p / (rho_species kT)")
    axes[2].axhline(1, color="k", lw=0.5)
    axes[2].set_xlabel("rho*")
    axes[2].set_ylabel("f_d / f_d^th")
    fig.tight_layout()
    fig.savefig(out_dir / "dilute.png", dpi=150)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("campaigns", nargs="+")
    ap.add_argument("--rho-max", type=float, default=0.05, help="the densest point used (default 0.05)")
    ap.add_argument("--ni-tol-K", type=float, default=0.05, help="negligible nonideality: |K/K_th - 1| (0.05)")
    ap.add_argument("--ni-tol-Z", type=float, default=0.05, help="negligible nonideality: |Z - 1| (0.05)")
    ap.add_argument("--ni-tol-Z-relaxed", type=float, default=0.10, help="the relaxed |Z - 1| (0.10)")
    ap.add_argument("--fd-min", type=float, default=0.05, help="the smallest dimer fraction (0.05)")
    ap.add_argument("--min-events-per-ns", type=float, default=1.0,
                    help="the fewest estimated reaction events per ns in 1024 molecules (1)")
    ap.add_argument("--no-frames", action="store_true", help="skip the trajectory analysis (fast)")
    ap.add_argument("--results-dir", help="write RESULTS.md (block dilute), dilute_database.json and plots/ here")
    ap.add_argument("--plots", action="store_true")
    ap.add_argument("--print-validate", action="store_true",
                    help="print only the densities still to check at N = 1024 (the recommended and reference "
                         "densities of the strict and the relaxed selection)")
    col.options(ap)
    args = ap.parse_args()
    camps = [Path(x) for x in args.campaigns if (Path(x) / "manifest.json").exists()]
    if not camps:
        sys.exit("no campaigns with a manifest")
    rows, fits = analyse(camps, args)
    if not rows:
        sys.exit("no finished runs")
    sel, sel_relaxed = selection(rows, "suitable"), selection(rows, "suitable_relaxed")
    if args.print_validate:
        want = set(validate_densities(rows, sel)) | set(validate_densities(rows, sel_relaxed))
        print(" ".join(f"{d:g}" for d in sorted(want)))
        return
    text = report(rows, fits, sel, sel_relaxed, args)
    print(text)
    flat = [{k: v for k, v in r.items() if not k.startswith("_")} for r in rows]
    db = {"stage": "1-dilute", "campaigns": [str(x) for x in camps],
          "criteria": {k: getattr(args, k) for k in ("rho_max", "ni_tol_K", "ni_tol_Z", "ni_tol_Z_relaxed", "fd_min",
                                                      "match_tol", "agg_max", "s_max", "dispersion_max", "drift_max")},
          "points": flat, "fits": [{"group": g, "B": b, "T_star": t, **v} for (g, b, t), v in sorted(fits.items())],
          "selection": sel, "selection_relaxed": sel_relaxed,
          "validate_at_N1024": sorted(set(validate_densities(rows, sel)) | set(validate_densities(rows, sel_relaxed)))}
    if args.results_dir:
        where = Path(args.results_dir)
        where.mkdir(parents=True, exist_ok=True)
        (where / "dilute_database.json").write_text(json.dumps(db, indent=1, default=float) + "\n")
        if (where / "RESULTS.md").exists():
            results.update(where / "RESULTS.md", "dilute", text, camps[0])
        if args.plots:
            plots(rows, fits, where / "plots")
    else:
        path = camps[0] / "dilute.json"
        path.write_text(json.dumps(db, indent=1, default=float) + "\n")
        print(f"{path}: {len(flat)} state points")


if __name__ == "__main__":
    main()
