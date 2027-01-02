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
4. optionally (--helfand) the Einstein-Helfand estimate from the stored
   integrated currents at the same lags (an independent estimator of the
   same coefficient, without a cutoff choice).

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
from patchy import equilibrium as eq, io, plan3, transport as tr, workflow as wf  # noqa: E402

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
        if helfand:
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
        if s["N"] != 1000:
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
        L.append("")
    return "\n".join(L) + "\n"


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--helfand", action="store_true", help="also the Einstein-Helfand estimate (reads currents.bin)")
    p.add_argument("--states", nargs="*", default=None, help="model ids (default: all finished states)")
    p.add_argument("--out", default=os.path.join(HERE, "results", "stage3", "gkcheck"))
    p.add_argument("--production", default=None, help="production directory (default: the campaign's)")
    p.add_argument("--from-json", default=None, help="re-render gkcheck.md from an existing gkcheck.json (no trajectories)")
    a = p.parse_args(argv)
    if a.from_json:
        doc = json.load(open(a.from_json))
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
           "common_barriers": {q: common_cutoff_barriers(states, q) for q in QUANTITIES}}
    os.makedirs(a.out, exist_ok=True)
    with open(os.path.join(a.out, "gkcheck.json"), "w") as f:
        json.dump(doc, f, indent=1, default=float)
    with open(os.path.join(a.out, "gkcheck.md"), "w") as f:
        f.write(markdown(doc))
    print(f"-> {a.out}/gkcheck.md (unfinished, not analysed: {', '.join(skipped) or 'none'})", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
