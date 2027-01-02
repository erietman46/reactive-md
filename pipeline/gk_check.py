#!/usr/bin/env python3
"""Green-Kubo cutoff check of the Stage-3 transport (read-only; 2027-01-01).

Applies one procedure to every finished Stage-3 production state (all
models alike) and changes nothing: no run, criterion, gate or result of the
campaign. Writes results/stage3/gkcheck/{gkcheck.json, gkcheck.md} in the
repository (the trajectories themselves stay on the cluster).

Per state and quantity (eta: molecular shear stress; lambda: total heat
current), from the same per-replica correlation functions, temperature
scaling and plateau rule as `stage3.py collect` (stage3.gk_curves,
stage3.gk_window):

1. the running integral at multiples of the state's own cutoff t_cut (1, 1.5,
   2, 3, 5, 10, 20, 50 x t_cut, as far as the correlator reaches): the
   replica-paired change I(t) - I(t_cut), its standard error and z;
2. the running integral at COMMON cutoffs for all states (50 ... 5000), so
   that the barrier comparison can be repeated with the same cutoff in every
   state (a sensitivity analysis; the frozen estimator is unchanged);
3. per-replica changes at 10 t_cut and the tail test with each replica
   left out (is one replica responsible?);
4. optionally (--helfand) the Einstein-Helfand analysis of eta from the
   stored running integrals of the stress (patchy/helfand.py): mean-square
   curves, window slopes, fit-window sensitivity, replica and block
   uncertainties, and checks for stress offsets, energy drift and restart
   artefacts. It uses the same trajectories as Green-Kubo: agreement checks
   the numerics, it is not independent confirmation. The frozen estimator
   stays the primary one;
5. the recorded barrier-9 predictions (analysis.md, 2027-01-02), evaluated
   as recorded once the barrier-9 states are finished.

  python3 gk_check.py [--helfand] [--states D2_dW6.5 ...] [--out DIR]
"""

from __future__ import annotations

import argparse
import glob
import json
import math
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import stage3  # noqa: E402
from patchy import equilibrium as eq, helfand as hf, io, plan3, transport as tr, visc_cost as vc, workflow as wf  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
MULTIPLES = (1.0, 1.5, 2.0, 3.0, 5.0, 10.0, 20.0, 50.0)
COMMON = (50.0, 75.0, 100.0, 150.0, 200.0, 300.0, 500.0, 750.0, 1000.0, 1500.0, 2000.0, 3000.0, 5000.0)
QUANTITIES = ("eta", "lambda")
HELFAND_KIND = {"eta": "shear", "lambda": "heat"}


def _stats(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    if len(x) < 2:
        return {"mean": float(x.mean()) if len(x) else float("nan"), "se": float("nan"), "n": int(len(x))}
    return {"mean": float(x.mean()), "se": float(x.std(ddof=1) / math.sqrt(len(x))), "n": int(len(x))}


def state_check(dirs, helfand=False):
    reps = []
    for d in dirs:
        res = io.read_json(os.path.join(d, "results.json"))
        T = eq.thermo_summary(d)["T"]["mean"]
        reps.append({"dir": d, "res": res, "T": T, "curves": stage3.gk_curves(res, T)})
    cfg = io.read_json(os.path.join(dirs[0], "config.json"))
    t_run = float(min(r["res"]["production_time"] for r in reps))
    out = {"model": cfg["model_id"], "N": cfg["n"], "replicas": len(reps), "t_run": t_run,
           "T": [r["T"] for r in reps], "quantities": {}}
    for q in QUANTITIES:
        lags, I, w = stage3.gk_window(reps, q)
        e = {"t_cut": w.get("t_cut"), "converged": bool(w["converged"]), "lag_max": float(lags[-1])}
        if not w["converged"]:
            out["quantities"][q] = e
            continue
        tc = w["t_cut"]
        at = lambda t: np.array([np.interp(t, lags, Ii) for Ii in I])  # noqa: E731
        base = at(tc)
        e["I_cut"] = _stats(base)
        e["per_replica_cut"] = base.tolist()
        e["multiples"] = []
        for m in MULTIPLES:
            t = m * tc
            if t > lags[-1]:
                break
            dI = at(t) - base
            st = _stats(dI)
            e["multiples"].append({"m": m, "t": t, "t_over_run": t / t_run, "I": _stats(at(t)), "change": st,
                                   "relative": st["mean"] / e["I_cut"]["mean"],
                                   "z": st["mean"] / st["se"] if st["se"] > 0 else float("nan")})
        e["common"] = [{"t": t, "I": _stats(at(t)), "per_replica": at(t).tolist()} for t in COMMON if t <= lags[-1]]
        t10 = 10 * tc
        if t10 <= lags[-1]:
            d10 = at(t10) - base
            e["per_replica_change_10"] = d10.tolist()
            loo = []
            for k in range(len(d10)):
                rest = np.delete(d10, k)
                st = _stats(rest)
                loo.append(st["mean"] / st["se"] if st["se"] > 0 else float("nan"))
            e["leave_one_out_z_10"] = loo
        # the frozen tail test, for reference (same inputs as collect)
        e["frozen_tail_test"] = plan3.slow_tail(lags, I, tc, e["I_cut"]["mean"], t_run, plan3.CRITERIA3["precision"][0])
        if helfand and q == "eta":
            e["helfand_eta"] = helfand_eta(reps, e, tc, t_run)
        elif helfand:
            hv = []
            for r in reps:
                hl, hc = tr.helfand_moments(r["dir"], HELFAND_KIND[q], "mol")
                if hl is None:
                    hv = None
                    break
                hc = np.asarray(hc, float) * (r["res"]["temperature_target"] / r["T"]) ** plan3.GK_T_POWER[q]
                hv.append((np.asarray(hl, float), hc))
            if hv:
                e["helfand"] = []
                for m in MULTIPLES:
                    t = m * tc
                    vals = [np.interp(t, hl, hc) if t <= hl[-1] else float("nan") for hl, hc in hv]
                    if all(not math.isfinite(v) for v in vals):
                        break
                    e["helfand"].append({"m": m, "t": t, "value": _stats(vals)})
        out["quantities"][q] = e
    return out


def helfand_windows(tc):
    """Fit windows, fixed before the analysis (2027-01-02): the frozen plateau
    window and the tail window in units of t_cut, and common windows."""
    return [(tc, 3 * tc), (3 * tc, 10 * tc), (100.0, 300.0), (300.0, 1000.0), (1000.0, 3000.0)]


def _paired(a, b, ref):
    d = np.asarray(a, float) - np.asarray(b, float)
    st = _stats(d)
    return {**st, "relative": st["mean"] / ref, "z": st["mean"] / st["se"] if st["se"] > 0 else float("nan")}


def helfand_eta(reps, e, tc, t_run):
    """Einstein-Helfand analysis of eta for one state (see patchy/helfand.py)."""
    windows = helfand_windows(tc)
    t_max = min(0.1 * t_run, 5000.0)
    windows = [w for w in windows if w[1] <= t_max]
    if not windows:
        return {"skipped": f"the run is too short for the fit windows (0.1 t_run = {t_max:.3g} < 3 t_cut)"}
    bw = [(tc, 3 * tc), (300.0, 1000.0)]
    rr = []
    for r in reps:
        scale = (r["res"]["temperature_target"] / r["T"]) ** plan3.GK_T_POWER["eta"]
        rr.append(hf.replica(r["dir"], windows, t_max, T_scale=scale, blocks=4, block_windows=bw))
    n = len(rr)
    frozen = np.asarray(e["per_replica_cut"], float)
    ref = float(frozen.mean())
    est = {"GK frozen (t_cut)": frozen}
    for c in e["common"]:
        if c["t"] in (300.0, 1000.0):
            est[f"GK cutoff {c['t']:g}"] = np.asarray(c["per_replica"], float)
    repair = []
    for k, (a, b) in enumerate(windows):
        est[f"Helfand slope {a:g}-{b:g}"] = np.array([x["windows"][k]["raw"] for x in rr])
        est[f"Helfand slope {a:g}-{b:g}, mean removed"] = np.array([x["windows"][k]["mr"] for x in rr])
        fix = np.array([x["windows"][k].get("outliers_repaired", float("nan")) for x in rr])
        repair.append({"window": [a, b], "repaired_minus_raw": _paired(fix, est[f"Helfand slope {a:g}-{b:g}"], ref)})
    tau = np.asarray(rr[0]["curve"]["tau"])
    for t in (1000.0, 3000.0):
        if t <= tau[-1]:
            est[f"Helfand coefficient MSD/2t at {t:g}"] = np.array(
                [np.interp(t, x["curve"]["tau"], x["curve"]["coef_raw"]) for x in rr])
    table = [{"estimator": k, "value": _stats(v), "minus_frozen": _paired(v, frozen, ref),
              "per_replica": v.tolist()} for k, v in est.items()]
    # Green-Kubo running integral against the Helfand local slope (the same quantity from the exact integrals)
    lags, I, _ = stage3.gk_window(reps, "eta")
    check = []
    for t in (tc, 3 * tc, 300.0, 1000.0, 3000.0):
        if t > tau[-1] / 1.25 or t > lags[-1]:
            continue
        gk = np.array([np.interp(t, lags, Ii) for Ii in I])
        hl = np.array([np.interp(t, x["curve"]["tau"], x["curve"]["local_slope_raw"]) for x in rr])
        check.append({"t": t, "gk": _stats(gk), "helfand_local_slope": _stats(hl), "difference": _paired(hl, gk, ref)})
    curve = {"tau": tau.tolist()}
    for key in ("coef_raw", "coef_mr", "local_slope_raw", "msd_raw"):
        M = np.array([x["curve"][key] for x in rr])
        curve[key] = {"mean": M.mean(0).tolist(), "se": (M.std(0, ddof=1) / math.sqrt(n)).tolist()}
    chi2 = float(sum(x["offsets"]["chi2_offdiag"] for x in rr))
    chi2h = float(sum(x["offsets"]["chi2_halves_offdiag"] for x in rr))
    offsets = {"chi2_offdiag": chi2, "dof": 3 * n, "p": hf.chi2_sf(chi2, 3 * n),
               "chi2_halves_offdiag": chi2h, "p_halves": hf.chi2_sf(chi2h, 3 * n),
               "ratio_diag_mean": float(np.mean([x["offsets"]["ratio_diag"] for x in rr])),
               "offset_term_at_1000": _stats([x["offsets"]["offset_term_at_1000"] for x in rr])}
    drift = {"max_abs_dE_over_run_per_particle": float(max(abs(x["drift"]["dE_over_run_per_particle"]) for x in rr)),
             "max_abs_dE_dt_per_particle": float(max(abs(x["drift"]["dE_dt_per_particle"]) for x in rr)),
             "E_sd_per_particle": float(np.mean([x["drift"]["E_sd_per_particle"] for x in rr]))}
    integ = {"non_uniform_steps": int(sum(x["integrity"]["non_uniform_steps"] for x in rr)),
             "increment_outlier_z_max": float(max(x["integrity"]["increment_outlier_z_max"] for x in rr)),
             "dt": rr[0]["integrity"]["dt"], "rows": [x["integrity"]["rows"] for x in rr],
             "outliers_above": {c: int(sum(x["integrity"].get("outliers_above", {}).get(c, 0) for x in rr))
                                for c in ("10", "20", "30")},
             "outlier_weight_max": float(max(x["integrity"].get("outlier_weight", 0.0) for x in rr)),
             "repair": repair}
    blocks = {}
    for a, b in bw:
        key = f"{a:g}-{b:g}"
        B = np.array([[blk.get(key, float("nan")) for blk in x["blocks"]] for x in rr])
        if not np.isfinite(B).all():
            continue
        first, second = B[:, :2].mean(1), B[:, 2:].mean(1)
        blocks[key] = {"replica_se": _stats(B.mean(1))["se"], "block_se": float(B.std(ddof=1) / math.sqrt(B.size)),
                       "mean_of_blocks": float(B.mean()), "second_minus_first_half": _paired(second, first, ref)}
    return {"windows": windows, "t_max": t_max, "estimators": table, "gk_vs_local_slope": check, "curve": curve,
            "offsets": offsets, "drift": drift, "integrity": integ, "blocks": blocks,
            "per_replica": [{k: x[k] for k in ("dir", "t_run", "integrity", "windows", "offsets", "drift", "blocks")}
                            for x in rr]}


# Recorded 2027-01-02 in results/stage3/gkcheck/analysis.md before any barrier-9 state finished; evaluated
# as recorded, never adjusted. Operational form, fixed the same day, also before any barrier-9 data: the
# "mean over the three families" is the inverse-variance mean (the headline statistic of analysis.md;
# the plain mean is shown too), and "positive" means a positive point estimate (its z is shown).
PREDICTIONS = {
    "P1": "at 10 t_cut the eta tail change at barrier 9, averaged over the three families, is at most +3 %",
    "P2": "with phase 1 complete, I(6.5) / mean(I(7), I(8), I(9)) - 1 at t = 1000, pooled over the families, "
          "is positive",
}


def barrier9_predictions(states):
    st = {s["model"]: s for s in states if s["N"] == 1000}
    fams = ("D2", "D3", "D4")
    out = {"recorded": PREDICTIONS}
    rel, se = [], []
    for f in fams:
        e = st.get(f"{f}_dW9", {}).get("quantities", {}).get("eta", {})
        r = next((x for x in e.get("multiples", []) if x["m"] == 10.0), None)
        if r is None:
            out["P1"] = {"status": "pending", "missing": f"{f}_dW9"}
            break
        rel.append(r["relative"])
        se.append(r["change"]["se"] / e["I_cut"]["mean"])
    else:
        w = 1 / np.asarray(se) ** 2
        m = float(np.sum(w * rel) / w.sum())
        out["P1"] = {"status": "evaluated", "inverse_variance_mean": m, "se": float(1 / math.sqrt(w.sum())),
                     "plain_mean": float(np.mean(rel)), "per_family": dict(zip(fams, rel)), "holds": m <= 0.03}
    vals = []
    for f in fams:
        try:
            I = {dw: next(c for c in st[f"{f}_dW{dw}"]["quantities"]["eta"]["common"] if c["t"] == 1000.0)["I"]
                 for dw in ("6.5", "7", "8", "9")}
        except (KeyError, StopIteration):
            out["P2"] = {"status": "pending", "missing": f}
            return out
        o = (I["7"]["mean"] + I["8"]["mean"] + I["9"]["mean"]) / 3
        ose = math.sqrt(I["7"]["se"] ** 2 + I["8"]["se"] ** 2 + I["9"]["se"] ** 2) / 3
        r = I["6.5"]["mean"] / o - 1
        vals.append((f, r, (1 + r) * math.hypot(I["6.5"]["se"] / I["6.5"]["mean"], ose / o)))
    w = np.array([1 / v[2] ** 2 for v in vals])
    m = float(sum(v[1] / v[2] ** 2 for v in vals) / w.sum())
    sem = float(1 / math.sqrt(w.sum()))
    complete = all(s["replicas"] >= 8 for k, s in st.items() if k.split("_dW")[0] in fams)
    out["P2"] = {"status": "evaluated" if complete else "provisional (not all replicas finished)",
                 "pooled": m, "se": sem, "z": m / sem, "per_family": {v[0]: (v[1], v[2]) for v in vals},
                 "holds": m > 0}
    return out


def pooled(states, q, m=10.0):
    """Mean relative change at m x t_cut over states (inverse-variance and
    plain), the number of |z| > 2.576, and the number expected by chance."""
    rel, se = [], []
    nz = 0
    for s in states:
        e = s["quantities"].get(q, {})
        row = next((x for x in e.get("multiples", []) if x["m"] == m), None)
        if row is None or not (row["change"]["se"] > 0):
            continue
        rel.append(row["relative"])
        se.append(row["change"]["se"] / e["I_cut"]["mean"])
        nz += abs(row["z"]) > 2.576
    if not rel:
        return None
    rel, se = np.array(rel), np.array(se)
    w = 1 / se ** 2
    mw = float(np.sum(w * rel) / np.sum(w))
    return {"m": m, "states": len(rel), "mean_relative": float(rel.mean()), "mean_relative_se": float(math.sqrt(np.sum(se ** 2)) / len(rel)),
            "weighted_relative": mw, "weighted_relative_se": float(1 / math.sqrt(np.sum(w))),
            "n_beyond_2.576": int(nz), "expected_by_chance": 0.01 * len(rel)}


def common_cutoff_barriers(states, q):
    """Relative difference of each barrier from barrier 6.5 in its family at
    every common cutoff (Welch standard errors)."""
    out = {}
    by = {}
    for s in states:
        if s["N"] != 1000 or "_dW" not in s["model"]:
            continue
        fam, dw = s["model"].split("_dW")
        by.setdefault(fam, {})[float(dw)] = s
    for fam, st in sorted(by.items()):
        if 6.5 not in st:
            continue
        ref = {c["t"]: c for c in st[6.5]["quantities"].get(q, {}).get("common", [])}
        rows = []
        for dw, s in sorted(st.items()):
            if dw == 6.5:
                continue
            for c in s["quantities"].get(q, {}).get("common", []):
                r = ref.get(c["t"])
                if r is None:
                    continue
                a, b = c["I"], r["I"]
                rel = a["mean"] / b["mean"] - 1
                se = (a["mean"] / b["mean"]) * math.hypot(a["se"] / a["mean"], b["se"] / b["mean"])
                rows.append({"barrier": dw, "t": c["t"], "relative": rel, "se": se})
        out[fam] = rows
    return out


def grouped(doc, q):
    """Barrier 6.5 against barriers 7 and 8 (inverse-variance means of the
    changes at m x t_cut, and the count of positive changes), and, at each
    common cutoff, I(6.5) / mean(I(7), I(8)) - 1 per family and pooled.
    Groupings fixed after the interim summary (2027-01-01): see analysis.md."""
    out = {"multiples": [], "common": [], "rel_se_common": {}}
    for m in (5.0, 10.0, 20.0):
        rel, se, low = [], [], []
        for s in doc["states"]:
            e = s["quantities"].get(q, {})
            r = next((x for x in e.get("multiples", []) if x["m"] == m), None)
            if r and r["change"]["se"] > 0:
                rel.append(r["relative"])
                se.append(r["change"]["se"] / e["I_cut"]["mean"])
                low.append(s["model"].endswith("dW6.5"))
        if not rel:
            continue
        rel, se, low = np.array(rel), np.array(se), np.array(low)
        w = 1 / se ** 2

        def wm(mask):
            return float(np.sum(w[mask] * rel[mask]) / np.sum(w[mask])), float(1 / math.sqrt(np.sum(w[mask])))
        row = {"m": m, "all": wm(np.ones(len(rel), bool)), "positive": int(np.sum(rel > 0)), "n": int(len(rel))}
        if low.any() and (~low).any():
            a, b = wm(low), wm(~low)
            row.update({"barrier_6.5": a, "others": b, "z_difference": (a[0] - b[0]) / math.hypot(a[1], b[1])})
        out["multiples"].append(row)
    st = {s["model"]: s for s in doc["states"] if s["N"] == 1000}
    for t in COMMON:
        fams = []
        for fam in ("D2", "D3", "D4"):
            try:
                I = {dw: next(c for c in st[f"{fam}_dW{dw}"]["quantities"][q]["common"] if c["t"] == t)["I"]
                     for dw in ("6.5", "7", "8")}
            except (KeyError, StopIteration):
                continue
            o = (I["7"]["mean"] + I["8"]["mean"]) / 2
            ose = math.hypot(I["7"]["se"], I["8"]["se"]) / 2
            r = I["6.5"]["mean"] / o - 1
            fams.append((fam, r, (1 + r) * math.hypot(I["6.5"]["se"] / I["6.5"]["mean"], ose / o)))
        if fams:
            w = np.array([1 / x[2] ** 2 for x in fams])
            m_ = float(sum(x[1] / x[2] ** 2 for x in fams) / w.sum())
            out["common"].append({"t": t, "families": fams, "pooled": (m_, float(1 / math.sqrt(w.sum())))})
    for s in doc["states"]:
        e = s["quantities"].get(q, {})
        if e.get("converged"):
            out["rel_se_common"][f"{s['model']} N{s['N']}"] = {
                "t_cut": e["I_cut"]["se"] / e["I_cut"]["mean"],
                **{f"{c['t']:g}": c["I"]["se"] / c["I"]["mean"] for c in e["common"] if c["t"] in (300.0, 1000.0)}}
    return out


def markdown(doc):
    L = ["# Green-Kubo cutoff check (Stage 3, read-only)", "",
         f"Generated {doc['time']}, commit `{doc['git_commit']}`. One procedure for every finished state; "
         "the frozen estimator (state-specific plateau cutoff t_cut) is unchanged. Changes are replica-paired "
         "(I(t) - I(t_cut) per replica), standard errors from the replica scatter.", ""]
    for q in QUANTITIES:
        L += [f"## {q}: change of the running integral beyond the cutoff", "",
              "| state | reps | t_cut | I(t_cut) | 2 t_cut | 5 t_cut | 10 t_cut | 20 t_cut | frozen test |",
              "|---|---|---|---|---|---|---|---|---|"]
        for s in doc["states"]:
            e = s["quantities"].get(q, {})
            if not e.get("converged"):
                L.append(f"| {s['model']} N{s['N']} | {s['replicas']} | unresolved | | | | | | |")
                continue
            cells = []
            for m in (2.0, 5.0, 10.0, 20.0):
                row = next((x for x in e["multiples"] if x["m"] == m), None)
                cells.append(f"{100 * row['relative']:+.1f} % (z {row['z']:+.1f})" if row else "-")
            ft = e["frozen_tail_test"]
            ftxt = (f"{100 * ft['relative_change']:+.1f} % z {ft['z']:+.1f}" + (" FLAG" if ft["flag"] else "")) if ft.get("tested") else "not tested"
            L.append(f"| {s['model']} N{s['N']} | {s['replicas']} | {e['t_cut']:.0f} | {e['I_cut']['mean']:.4g} +- "
                     f"{e['I_cut']['se']:.2g} | " + " | ".join(cells) + f" | {ftxt} |")
        for m in (5.0, 10.0):
            p = doc["pooled"][q].get(str(m))
            if p:
                L += ["", f"Pooled over {p['states']} states at {m:g} t_cut: mean relative change "
                      f"{100 * p['mean_relative']:+.2f} +- {100 * p['mean_relative_se']:.2f} % (inverse-variance "
                      f"{100 * p['weighted_relative']:+.2f} +- {100 * p['weighted_relative_se']:.2f} %); "
                      f"|z| > 2.576 in {p['n_beyond_2.576']} (about {p['expected_by_chance']:.2f} expected by chance)."]
        L += ["", f"### {q}: per-replica changes at 10 t_cut and leave-one-out z", ""]
        for s in doc["states"]:
            e = s["quantities"].get(q, {})
            if "per_replica_change_10" in e:
                pr = ", ".join(f"{100 * v / e['I_cut']['mean']:+.1f}" for v in e["per_replica_change_10"])
                lo = ", ".join(f"{z:+.1f}" for z in e["leave_one_out_z_10"])
                L.append(f"* {s['model']} N{s['N']}: per replica (% of I(t_cut)) [{pr}]; z without each replica [{lo}]")
        L += ["", f"### {q}: difference from barrier 6.5 at common cutoffs (N = 1000)", "",
              "| family | barrier | " + " | ".join(f"t={t:g}" for t in COMMON[:10]) + " |",
              "|---|---|" + "---|" * 10]
        for fam, rows in doc["common_barriers"][q].items():
            for dw in sorted({r["barrier"] for r in rows}):
                cells = []
                for t in COMMON[:10]:
                    r = next((x for x in rows if x["barrier"] == dw and x["t"] == t), None)
                    cells.append(f"{100 * r['relative']:+.1f}+-{100 * r['se']:.1f}" if r else "-")
                L.append(f"| {fam} | {dw:g} | " + " | ".join(cells) + " |")
        g = grouped(doc, q)
        L += ["", f"### {q}: grouped (barrier 6.5 against 7 and 8)", "",
              "| m x t_cut | all states | positive | barrier 6.5 | barriers 7, 8 | z of the difference |",
              "|---|---|---|---|---|---|"]
        for r in g["multiples"]:
            L.append(f"| {r['m']:g} | {100 * r['all'][0]:+.2f} +- {100 * r['all'][1]:.2f} % | {r['positive']}/{r['n']} | "
                     + (f"{100 * r['barrier_6.5'][0]:+.2f} +- {100 * r['barrier_6.5'][1]:.2f} % | {100 * r['others'][0]:+.2f} +- "
                        f"{100 * r['others'][1]:.2f} % | {r['z_difference']:+.2f} |" if "others" in r else "- | - | - |"))
        L += ["", "I(6.5) / mean(I(7), I(8)) - 1 at common cutoffs:", "",
              "| t | D2 | D3 | D4 | pooled |", "|---|---|---|---|---|"]
        for r in g["common"]:
            cells = {f: f"{100 * x:+.1f} +- {100 * e:.1f}" for f, x, e in r["families"]}
            L.append(f"| {r['t']:g} | " + " | ".join(cells.get(f, "-") for f in ("D2", "D3", "D4"))
                     + f" | {100 * r['pooled'][0]:+.2f} +- {100 * r['pooled'][1]:.2f} (z {r['pooled'][0] / r['pooled'][1]:+.1f}) |")
        L += ["", "Relative standard error of I at the state's cutoff and at common cutoffs 300 and 1000: "
              + "; ".join(f"{k} {100 * v['t_cut']:.1f} / {100 * v.get('300', float('nan')):.1f} / "
                          f"{100 * v.get('1000', float('nan')):.1f} %" for k, v in g["rel_se_common"].items()) + "."]
        if any("helfand" in s["quantities"].get(q, {}) for s in doc["states"]):
            L += ["", f"### {q}: Einstein-Helfand estimate (no cutoff choice) relative to I(t_cut)", "",
                  "| state | " + " | ".join(f"{m:g} t_cut" for m in MULTIPLES) + " |", "|---|" + "---|" * len(MULTIPLES)]
            for s in doc["states"]:
                e = s["quantities"].get(q, {})
                if "helfand" not in e:
                    continue
                cells = []
                for m in MULTIPLES:
                    r = next((x for x in e["helfand"] if x["m"] == m), None)
                    cells.append(f"{100 * (r['value']['mean'] / e['I_cut']['mean'] - 1):+.1f}+-"
                                 f"{100 * r['value']['se'] / e['I_cut']['mean']:.1f}" if r and math.isfinite(r["value"]["mean"]) else "-")
                L.append(f"| {s['model']} N{s['N']} | " + " | ".join(cells) + " |")
        if q == "eta" and any("helfand_eta" in s["quantities"].get(q, {}) for s in doc["states"]):
            L += helfand_markdown(doc)
        L.append("")
    L += predictions_markdown(doc.get("barrier9_predictions") or barrier9_predictions(doc["states"]))
    L += cost_markdown(doc.get("viscosity_cost"))
    return "\n".join(L) + "\n"


def _pm(st, scale=1.0, f=".4f"):
    return f"{scale * st['mean']:{f}} +- {scale * st['se']:{f}}"


def helfand_markdown(doc):
    L = ["", "## eta: Einstein-Helfand analysis (--helfand)", "",
         "From the stored running integrals of the traceless molecular stress (patchy/helfand.py). Same "
         "trajectories as Green-Kubo, so agreement checks the numerics (multiple-tau correlator, integration, "
         "restarts, mean handling); it is **not** independent statistical confirmation. Differences are "
         "replica-paired. 'Slope a-b' = least-squares slope of the Helfand mean square over [a, b] "
         "(intercept free); 'mean removed' = each replica's sample mean stress removed, bridge-corrected. "
         "The frozen Green-Kubo estimator remains the primary phase-1 estimator.", ""]
    for s in doc["states"]:
        h = s["quantities"].get("eta", {}).get("helfand_eta", {})
        if "skipped" in h:
            L += [f"* {s['model']} N{s['N']}: skipped ({h['skipped']}).", ""]
    hs = [s for s in doc["states"] if "estimators" in s["quantities"].get("eta", {}).get("helfand_eta", {})]
    for s in hs:
        e = s["quantities"]["eta"]
        h = e["helfand_eta"]
        L += [f"### {s['model']} N{s['N']} ({s['replicas']} replicas, t_cut {e['t_cut']:.0f}, t_run {s['t_run']:.0f})", "",
              "| estimator | eta | minus frozen | relative | z |", "|---|---|---|---|---|"]
        for r in h["estimators"]:
            d = r["minus_frozen"]
            L.append(f"| {r['estimator']} | {_pm(r['value'])} | {_pm(d)} | {100 * d['relative']:+.1f} % | "
                     + (f"{d['z']:+.1f}" if math.isfinite(d["z"]) else "-") + " |")
        L += ["", "Green-Kubo running integral against the Helfand local slope at the same lag (the same quantity, "
              "multiple-tau correlator against exact integrals):", "",
              "| t | GK I(t) | Helfand local slope | difference |", "|---|---|---|---|"]
        for c in h["gk_vs_local_slope"]:
            L.append(f"| {c['t']:.0f} | {_pm(c['gk'])} | {_pm(c['helfand_local_slope'])} | "
                     f"{100 * c['difference']['relative']:+.2f} +- {100 * c['difference']['se'] / e['I_cut']['mean']:.2f} % |")
        cu = h["curve"]
        pick = [i for i, t in enumerate(cu["tau"]) if any(abs(t / x - 1) < 0.08 for x in (1, 3, 10, 30, 100, 300, 1000, 3000))]
        seen, idx = set(), []
        for i in pick:
            k = round(math.log10(cu["tau"][i]) * 2)
            if k not in seen:
                seen.add(k)
                idx.append(i)
        L += ["", "Helfand curves (replica mean +- SE; full curves in gkcheck.json):", "",
              "| tau | pref <dG^2> | MSD/2tau | MSD/2tau, mean removed | local slope |", "|---|---|---|---|---|"]
        for i in idx:
            L.append(f"| {cu['tau'][i]:.3g} | {cu['msd_raw']['mean'][i]:.4g} | "
                     f"{cu['coef_raw']['mean'][i]:.4f} +- {cu['coef_raw']['se'][i]:.4f} | "
                     f"{cu['coef_mr']['mean'][i]:.4f} +- {cu['coef_mr']['se'][i]:.4f} | "
                     + (f"{cu['local_slope_raw']['mean'][i]:.4f} +- {cu['local_slope_raw']['se'][i]:.4f}"
                        if math.isfinite(cu["local_slope_raw"]["mean"][i]) else "-") + " |")
        o, dr, ig = h["offsets"], h["drift"], h["integrity"]
        L += ["", "Checks:", "",
              f"* Stress offsets: sample means of the off-diagonal stresses against their expected spread "
              f"2 int C / t_run: chi^2 = {o['chi2_offdiag']:.1f} on {o['dof']} dof (p = {o['p']:.2f}); diagonal "
              f"(traceless) ratio observed/expected {o['ratio_diag_mean']:.2f}; first against second half: "
              f"chi^2 = {o['chi2_halves_offdiag']:.1f} on {o['dof']} dof (p = {o['p_halves']:.2f}). The sample-mean "
              f"term pref sum w m^2 t at t = 1000 is {_pm(o['offset_term_at_1000'])} (the size of the expected "
              f"finite-run offset, removed in the 'mean removed' rows).",
              f"* Energy drift: max |dE| over the run {dr['max_abs_dE_over_run_per_particle']:.2e} per particle "
              f"(max rate {dr['max_abs_dE_dt_per_particle']:.1e}; energy fluctuation {dr['E_sd_per_particle']:.1e} "
              f"per particle).",
              f"* Stored series: spacing {ig['dt']:.3g}, {min(ig['rows'])}-{max(ig['rows'])} rows, "
              f"{ig['non_uniform_steps']} non-uniform steps. Increments of G against the trapezoid of the "
              f"stored values (heavy-tailed: stress spikes between stored rows; restarts are bit-exact by the "
              f"Rust test): largest {ig['increment_outlier_z_max']:.1f} robust SD"
              + (f"; above 10 / 20 / 30 SD: {ig['outliers_above']['10']} / {ig['outliers_above']['20']} / "
                 f"{ig['outliers_above']['30']} (of {6 * sum(ig['rows'])} increments)" if "outliers_above" in ig else "")
              + ".",
              ]
        if ig.get("repair"):
            L.append("* Effect on eta of replacing every increment beyond 30 SD by the trapezoid: "
                     + "; ".join(f"slope {r['window'][0]:g}-{r['window'][1]:g} "
                                 f"{100 * r['repaired_minus_raw']['relative']:+.3f} %" for r in ig["repair"]) + ".")
        for k, b in h["blocks"].items():
            d = b["second_minus_first_half"]
            L.append(f"* Sampling, slope {k}: SE from replicas {b['replica_se']:.4f}, from 4 blocks per replica "
                     f"{b['block_se']:.4f}; second minus first half {100 * d['relative']:+.1f} % (z {d['z']:+.1f}).")
        L.append("")
    fam = {}
    for s in hs:
        if "_dW" not in s["model"]:
            continue
        fam.setdefault(s["model"].split("_dW")[0], {})[s["model"].split("_dW")[1]] = s
    rows = []
    for f, by in sorted(fam.items()):
        if "6.5" not in by:
            continue
        base = {r["estimator"]: np.asarray(r["per_replica"]) for r in by["6.5"]["quantities"]["eta"]["helfand_eta"]["estimators"]}
        for dw in sorted(by, key=float):
            if dw == "6.5":
                continue
            other = {r["estimator"]: np.asarray(r["per_replica"]) for r in by[dw]["quantities"]["eta"]["helfand_eta"]["estimators"]}
            for k in base:
                if k in other and "mean removed" not in k:
                    a, b = _stats(other[k]), _stats(base[k])
                    r_ = a["mean"] / b["mean"] - 1
                    rows.append((f, dw, k, r_, (1 + r_) * math.hypot(a["se"] / a["mean"], b["se"] / b["mean"])))
    if rows:
        L += ["### eta barrier comparison by estimator (I(barrier) / I(6.5) - 1)", "",
              "The same trajectories enter every row; rows are not independent evidence.", "",
              "| family | barrier | estimator | difference |", "|---|---|---|---|"]
        L += [f"| {f} | {dw} | {k} | {100 * r:+.1f} +- {100 * e:.1f} % |" for f, dw, k, r, e in rows]
        L.append("")
    return L


def predictions_markdown(p):
    L = ["## Barrier-9 predictions (recorded 2027-01-02, evaluated as recorded)", ""]
    for k in ("P1", "P2"):
        L.append(f"* {k}: {p['recorded'][k]}.")
        r = p.get(k, {})
        if r.get("status", "pending") == "pending":
            L.append(f"  Pending ({r.get('missing', 'barrier-9 states')} not finished).")
        elif k == "P1":
            L.append(f"  {r['status']}: inverse-variance mean {100 * r['inverse_variance_mean']:+.1f} +- "
                     f"{100 * r['se']:.1f} % (plain mean {100 * r['plain_mean']:+.1f} %): "
                     f"{'holds' if r['holds'] else 'FAILS'}.")
        else:
            L.append(f"  {r['status']}: pooled {100 * r['pooled']:+.1f} +- {100 * r['se']:.1f} % (z {r['z']:+.1f}): "
                     f"{'holds' if r['holds'] else 'FAILS'}.")
    return L + [""]


def cost_section(doc, summary):
    """Cost of converged eta at longer windows and the observable-specific
    requirements (patchy/visc_cost.py), for the phase-1 review."""
    by = {(e["model"], e["N"]): e for e in summary["states"]}
    targets = [plan3.CRITERIA3["precision"][1], round(plan3.barrier_se_needed(plan3.CRITERIA3["barrier_margin"]), 4)]
    costs = [vc.state_costs(s, by[(s["model"], s["N"])], targets) for s in doc["states"] if (s["model"], s["N"]) in by]
    return {"summary_time": summary.get("time"), "summary_states": len(summary["states"]),
            "summary_unfinished": summary.get("unfinished", []), "targets": targets, "states": costs,
            "scenarios": {f"{t:.4f}": vc.scenarios(costs, t) for t in targets}}


def cost_markdown(c):
    if not c:
        return []
    t1, t2 = c["targets"]
    L = ["## Cost of converged viscosity at longer windows (for the phase-1 review)", "",
         f"From the summary of {c['summary_time']} ({c['summary_states']} states"
         + (f"; unfinished: {', '.join(c['summary_unfinished'])}" if c["summary_unfinished"] else "") + "). "
         "Model (patchy/visc_cost.py): the relative SE at a fixed lag or window falls as 1/sqrt(total production); "
         "required production = present x (r/s)^2; the 80 % upper bound allows for the uncertainty of an 8-replica "
         "SE; D, lambda and the frozen eta include the slow composition part of the variance (plan3.time_for); "
         "kinetics scale as counting. Core-hours from each state's measured cost per step. "
         f"Targets: {100 * t1:.2f} % (approved phase-2 precision) and {100 * t2:.2f} % (80 % power of the +-5 % "
         "barrier test). Nothing here is proposed to run; the frozen estimator stays primary.", ""]
    for s in c["states"]:
        L += [f"### {s['model']} N{s['N']} ({s['replicas']} replicas x {s['t_per_replica']:,.0f}; "
              f"{s['core_hours_per_1000_per_replica']:.2f} core-hours per 1000 time units per replica)", "",
              f"| observable | rel. SE now | x time for {100 * t1:.2f} % | extra core-hours | x time for {100 * t2:.2f} % "
              "| extra core-hours | 80 % upper (x time) | wall-hours per replica | rounds |",
              "|---|---|---|---|---|---|---|---|---|"]
        for r in s["rows"]:
            a, b = r["per_target"][f"{t1:.4f}"], r["per_target"][f"{t2:.4f}"]

            def f(x, fmt):
                return fmt.format(x) if plan3._fin(x) else "-"
            flag = "" if b["within_extension_rules"] else " (beyond the frozen extension rules)"
            L.append(f"| {r['observable']} | {f(100 * r['rel_se'], '{:.2f} %')} | {f(a['factor'], '{:.2f}')} | "
                     f"{f(a['extra_core_hours'], '{:,.0f}')} | {f(b['factor'], '{:.2f}')}{flag} | "
                     f"{f(b['extra_core_hours'], '{:,.0f}')} | {f(b['t_upper80'] / s['t_per_replica'], '{:.2f}')} | "
                     f"{f(b.get('wall_hours_per_replica', float('nan')), '{:,.0f}')} | {b.get('rounds', '-')} |")
        L.append("")
    for t, scs in c["scenarios"].items():
        L += [f"### Totals at {100 * float(t):.2f} %", "",
              "| scenario | observable-specific core-hours | uniform core-hours (every state x the largest factor) | "
              "largest factor | drivers |", "|---|---|---|---|---|"]
        for k, v in scs.items():
            drv = {}
            for x in v["states"]:
                drv[x["driver"]] = drv.get(x["driver"], 0) + 1
            L.append(f"| {v['description']}{'' if v['complete'] else ' (incomplete: estimator missing for some states)'} | "
                     f"{v['observable_specific_core_hours']:,.0f} | {v['uniform_core_hours']:,.0f} | "
                     f"{v['uniform_factor']:.2f} | " + "; ".join(f"{n} ({m})" for n, m in drv.items()) + " |")
        L.append("")
    L += ["Extension rules of the frozen plan (unchanged): at most x4 per round, at most 4 rounds per phase, at most "
          "600 core-hours per replica. Wall-hours per replica assume one core per replica (the runs restart from "
          "checkpoints across job limits); more replicas instead of longer ones would cut the wall time at the cost of "
          "new equilibrations. The factors rest on 8-replica SEs and are uncertain by about +-50 % (the 80 % upper "
          "column). Requirements beyond the rules need a decision at the review, not a silent change.", ""]
    return L


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--helfand", action="store_true", help="also the Einstein-Helfand estimate (reads currents.bin)")
    p.add_argument("--states", nargs="*", default=None, help="model ids (default: all finished states)")
    p.add_argument("--out", default=os.path.join(HERE, "results", "stage3", "gkcheck"))
    p.add_argument("--production", default=None, help="production directory (default: the campaign's)")
    p.add_argument("--from-json", default=None, help="re-render gkcheck.md from an existing gkcheck.json (no trajectories)")
    p.add_argument("--summary", default=None,
                   help="Stage-3 summary.json for the cost section (default: the campaign's, else results/stage3/latest)")
    a = p.parse_args(argv)
    summary_path = a.summary
    if summary_path is None:
        for cand in (stage3.sdir("summary.json"), os.path.join(HERE, "results", "stage3", "latest", "summary.json")):
            if os.path.exists(cand):
                summary_path = cand
                break
    if a.from_json:
        doc = json.load(open(a.from_json))
        if a.summary:
            doc["viscosity_cost"] = cost_section(doc, io.read_json(a.summary))
            with open(a.from_json, "w") as f:
                json.dump(doc, f, indent=1, default=float)
        with open(os.path.join(os.path.dirname(os.path.abspath(a.from_json)), "gkcheck.md"), "w") as f:
            f.write(markdown(doc))
        return 0
    root = a.production or stage3.pdir()
    by = {}
    for d in sorted(glob.glob(os.path.join(root, "*"))):
        if not os.path.exists(os.path.join(d, "config.json")):
            continue
        cfg = io.read_json(os.path.join(d, "config.json"))
        by.setdefault((cfg["model_id"], cfg["n"]), []).append(d)
    states, skipped = [], []
    for key, dirs in sorted(by.items()):
        if a.states and key[0] not in a.states:
            continue
        if any(io.status(d).get("state") != "completed" for d in dirs):
            skipped.append(f"{key[0]} N{key[1]}")
            continue
        t0 = time.time()
        states.append(state_check(dirs, a.helfand))
        print(f"{key[0]} N{key[1]}: {time.time() - t0:.0f} s", file=sys.stderr)
    doc = {"time": time.strftime("%Y-%m-%dT%H:%M:%S"), "git_commit": wf.git_commit(), "skipped_unfinished": skipped,
           "states": states,
           "pooled": {q: {str(m): pooled(states, q, m) for m in (5.0, 10.0)} for q in QUANTITIES},
           "common_barriers": {q: common_cutoff_barriers(states, q) for q in QUANTITIES},
           "barrier9_predictions": barrier9_predictions(states)}
    if summary_path and os.path.exists(summary_path):
        doc["viscosity_cost"] = cost_section(doc, io.read_json(summary_path))
        doc["viscosity_cost"]["summary_path"] = summary_path
    os.makedirs(a.out, exist_ok=True)
    with open(os.path.join(a.out, "gkcheck.json"), "w") as f:
        json.dump(doc, f, indent=1, default=float)
    with open(os.path.join(a.out, "gkcheck.md"), "w") as f:
        f.write(markdown(doc))
    print(f"-> {a.out}/gkcheck.md (unfinished, not analysed: {', '.join(skipped) or 'none'})", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
