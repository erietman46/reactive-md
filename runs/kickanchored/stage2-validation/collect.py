#!/usr/bin/env python3
"""Collect stage 2: the eight checks of the MD validation and the settings
of the production (validation.json).

    python3 collect.py $RUNS_ROOT/stage2-md --states $RUNS_ROOT/stage2-states \\
        --nvt $RUNS_ROOT/stage2-nvt --dt $RUNS_ROOT/stage2-dt --size $RUNS_ROOT/stage2-size \\
        [--mc-long $RUNS_ROOT/stage2-mclong --starts $RUNS_ROOT/stage2-starts --relax $RUNS_ROOT/stage2-relax] \\
        [--fit LO HI] [--production-replicas 5] [--f-d-target 0.03] [--max-dt FS] [--tag NAME] \\
        [--update-results] [--plots]

The checklist (each PASS, FAIL or n/a with its numbers):

 1 phase homogeneity throughout the MD   S(k_min), the cell dispersion and
                                         their drift over the 200 frames of
                                         every md run (runs/lib/structure.py)
 2 energy conservation and temperature   dt series: the drift of the conserved
                                         energy (k_B T per molecule per ns)
                                         below --drift-tol; md runs: the mean,
                                         translational and rotational
                                         temperatures within 2 % of the target
 3 MC and MD equilibrium composition     f_d of the MC states, NVE and NVT
                                         agree within 3 combined standard
                                         errors or 3 %; with --relax also
                                         MD from both sides (MC at T* = 1.5
                                         and a gas of dimers): each side
                                         converged, the two sides together
                                         and with MC (f_d(t) from the
                                         potential energy every ps)
 4 detailed balance and recrossings      associations = dissociations (|z| <
                                         3), K_kin = K_committed within 5 % (or
                                         3 standard errors), from at least
                                         --min-events associations;
                                         reported: K_committed / K_hard (the
                                         state definition) and the
                                         recrossing factor
 5 Einstein and VACF diffusion           D_E / D_VACF within 5 % and the VACF
                                         decayed below 2 % of C(0)
 6 viscosity and heat-current integrals  the Einstein slope of the second half
                                         of the window within 15 % of the
                                         first
 7 required simulation duration          per observable, the ns per replica
                                         for the target relative error with
                                         --production-replicas replicas, and
                                         at least 20 tau_r
 8 finite-size effects                   f_d, k_d, D_YH, eta, lambda of the
                                         size series against the largest N
                                         (within 3 standard errors or 5 %);
                                         runs that are not homogeneous are
                                         left out; MC f_d at the same N

validation.json: the checks, the per-point numbers, the composition
verdicts and the recommended time step (the largest that conserves the
energy, at most the task 7 step of config.sh), N, replicas, production
length and fit window for stage 3 (with --update-results also
runs/kickanchored/stage2-validation/validation.json; with --tag NAME
validation-NAME.json and the RESULTS.md block validation-NAME instead).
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
import common  # noqa: E402
import reacting  # noqa: E402
import results  # noqa: E402
import structure  # noqa: E402

def dh_diss(meta):
    return reacting.pair_prediction(reacting.spec_of(meta), meta.get("T_star", 1.0)).get("dH_diss_kT")


def runs_of(campaign, fn):
    """{point key: [values of every finished run]} of a campaign."""
    out = defaultdict(list)
    if campaign is None:
        return out
    man = an.manifest(campaign)
    for run, meta in man["runs"].items():
        d = Path(campaign) / run
        if an.status(d) not in ("completed", "interrupted"):
            continue
        v = fn(d, meta)
        if v:
            out[key_of(meta)].append({**v, "_meta": meta, "_dir": d})
    return out


def key_of(meta):
    return (meta["D"] if "D" in meta and meta["D"] is not None else meta.get("model"), meta.get("B"),
            meta["rho"], round(meta.get("T_star", 1.0), 6), meta["n"])


def label(key):
    return f"D={key[0]:g} B={key[1]:g} rho*={key[2]:g} T*={key[3]:g} N={key[4]}"


def stats(runs, name):
    return reacting.replica_stats([r.get(name) for r in runs])


def md_values(fit):
    def fn(d, meta):
        v = reacting.md_run(d, meta, fit, dh_diss(meta))
        frames = structure.production_frames(d)
        if frames:
            h, _ = structure.homogeneity(frames)
            v.update({"S_k1": h["S_k1"], "S_k1_max": h["S_k1_max"], "S_k1_drift": h["S_k1_drift"],
                      "dispersion": h["dispersion"], "homogeneous": structure.is_homogeneous(h)})
        return v
    return fn


def mc_values(d, meta):
    cl = reacting.first_row(d / "clusters.production.csv")
    return {"f_d": cl["dimer_fraction"]} if cl else None


def verdict(ok):
    return {True: "PASS", False: "FAIL", None: "n/a"}[ok]


def check_homogeneity(md):
    rows, ok = [], True
    for key, runs in md.items():
        flags = [r.get("homogeneous") for r in runs if r.get("homogeneous") is not None]
        if not flags:
            continue
        ok &= all(flags)
        rows.append([label(key), *[an.pm(*stats(runs, k)[:2]) for k in ("S_k1", "S_k1_max", "S_k1_drift",
                                                                         "dispersion")],
                     f"{sum(flags)}/{len(flags)}"])
    return (ok if rows else None), results.md_table(
        ["point", "S(k_min)", "max S(k_min)", "drift", "dispersion", "homogeneous runs"], rows)


def check_energy(dt_runs, md, args):
    rows, best = [], {}
    for key, runs in dt_runs.items():
        for r in runs:
            dt = r.get("dt_fs")
            ok = abs(r.get("drift_kT_per_ns", np.inf)) < args.drift_tol
            rows.append([label(key), dt, r.get("drift_kT_per_ns"), r.get("energy_rms_kT"),
                         r.get("T_trans_K", np.nan) / r.get("T_target_K", np.nan),
                         r.get("T_rot_K", np.nan) / r.get("T_target_K", np.nan), "yes" if ok else "no"])
            best.setdefault(key, []).append((dt, ok))
    # The largest time step that conserves the energy at every point.
    dts = sorted({dt for v in best.values() for dt, _ in v})
    good = [dt for dt in dts if all(ok for v in best.values() for d, ok in v if d == dt)]
    temps = []
    for key, runs in md.items():
        for name in ("T_mean_K", "T_trans_K", "T_rot_K"):
            m, _, _ = stats(runs, name)
            if np.isfinite(m):
                temps.append(abs(m / runs[0]["T_target_K"] - 1.0))
    t_ok = max(temps) < 0.02 if temps else None
    ok = (bool(good) and t_ok is not False) if rows else t_ok
    table = results.md_table(["point", "dt fs", "drift kT/ns", "rms kT", "T_trans/T", "T_rot/T", "conserves"], rows)
    table += f"\n\nLargest temperature deviation of the md runs: {max(temps) if temps else float('nan'):.3g}"
    return ok, table, (max(good) if good else None)


def check_composition(md, nvt, states):
    rows, ok = [], True
    for key, runs in md.items():
        fd = stats(runs, "f_d")
        others = {"MC": stats(states.get(key, []), "f_d"), "NVT": stats(nvt.get(key, []), "f_d")}
        cells = [an.pm(*fd[:2])]
        for name, o in others.items():
            if o[2] == 0:
                cells.append("-")
                continue
            diff = fd[0] - o[0]
            err = math.hypot(fd[1] if np.isfinite(fd[1]) else 0.0, o[1] if np.isfinite(o[1]) else 0.0)
            good = abs(diff) <= max(3 * err, 0.03 * o[0])
            ok &= good
            cells.append(f"{an.pm(o[0], o[1])} ({'ok' if good else 'differs'})")
        rows.append([label(key), *cells])
    return (ok if rows else None), results.md_table(["point", "f_d NVE", "f_d MC", "f_d NVT"], rows)


def relax_trace(r, slope_k):
    """The composition against time of a relax run, from its potential
    energy every ps (the SVR equilibration and the production): f_d(t) =
    f_d + (U(t) - U) / slope_k, anchored at the production means f_d and U
    of the run (the cluster count and the averages), with slope_k = dU/df_d
    (K per molecule). Returns (t in ns, f_d(t)) in 40 bins over the run, or None."""
    d = r["_dir"]
    inp = json.loads((d / "input.json").read_text())
    dt = inp["MolecularDynamics"]["TimeStep"]
    equil_ns = inp.get("NumberOfEquilibrationCycles", 0) * dt * 1e-6
    col = "potential_energy_per_particle_box1_K"
    ts, us = [], []
    for stage, offset in (("equilibration", 0.0), ("production", equil_ns)):
        s = an.table(d / f"samples.{stage}.csv")
        if s is not None and col in s and len(s["cycle"]):
            ts.append(offset + s["cycle"] * dt * 1e-6)
            us.append(s[col])
    if not ts or not np.isfinite(r.get("u_eps", np.nan)) or not slope_k:
        return None
    t, u = np.concatenate(ts), np.concatenate(us)
    prod = t >= equil_ns
    u_mean = float(np.mean(u[prod])) if prod.any() else r["u_eps"] * an.EPSILON_K
    f = r["f_d"] + (u - u_mean) / slope_k
    idx = np.minimum((40 * (t - t[0]) / max(t[-1] - t[0], 1e-12)).astype(int), 39)
    tb = np.array([t[idx == k].mean() for k in range(40) if (idx == k).any()])
    fb = np.array([f[idx == k].mean() for k in range(40) if (idx == k).any()])
    return tb, fb


def trace_summary(tb, fb):
    """f_d at the start (first bin) and at the end (last fifth, with the
    standard error of its bins, which are correlated: a lower bound),
    the drift (last quarter minus the quarter before) and the half time
    (first bin halfway from the start to the end value), ns."""
    n = len(fb)
    if n < 8:
        return None
    end = fb[-max(2, n // 5):]
    f_end, e_end = float(end.mean()), float(end.std(ddof=1) / math.sqrt(len(end)))
    q = max(2, n // 4)
    drift = float(fb[-q:].mean() - fb[-2 * q:-q].mean())
    f0 = float(fb[0])
    half = 0.5 * (f0 + f_end)
    crossed = np.nonzero((fb - half) * np.sign(f0 - half) <= 0)[0]
    t_half = float(tb[crossed[0]]) if crossed.size else float("nan")
    return {"f_first_bin": f0, "f_end": f_end, "f_end_err": e_end, "drift": drift, "t_half_ns": t_half,
            "length_ns": float(tb[-1])}


def energy_slope(key, groups, model_spec):
    """dU/df_d (K per molecule) of a point: the line through the run means
    (f_d, U) of its md, nvt and relax runs when they span a range of f_d,
    else half the on-axis bond energy of the model."""
    pts = [(r["f_d"], r["u_eps"] * an.EPSILON_K) for g in groups for r in g.get(key, [])
           if np.isfinite(r.get("f_d", np.nan)) and np.isfinite(r.get("u_eps", np.nan))]
    if len(pts) >= 3 and np.ptp([p[0] for p in pts]) > 0.05:
        return float(np.polyfit([p[0] for p in pts], [p[1] for p in pts], 1)[0]), "fit"
    try:
        import kickanchored_model as km
        e_min = float(km.load(model_spec)["axis_minimum"][1])
    except Exception:  # noqa: BLE001
        return None, "none"
    return 0.5 * e_min * an.EPSILON_K, "bond"


def composition_convergence(md, nvt, states, mclong, starts, relax):
    """Check 3 in depth: the MC composition of the states against the four
    times longer mclong runs, and NVT MD from both sides (relax): from MC
    states at a higher T* (few dimers) and from a gas of dimers (f_d = 1).
    Each relax run's f_d(t) follows from its potential energy (relax_trace);
    a side has converged when its last quarter is within 0.01 (or 5 %) of
    the quarter before. Verdict per point: 'MD = MC' when both sides have
    converged, agree with each other (3 standard errors or 5 %) and with
    the MC f_d (3 standard errors or 3 %). Returns (ok or None, text,
    per-point summaries)."""
    if not (mclong or relax):
        return None, "", {}
    start_fd = {}
    for key, runs in starts.items():
        for r in runs:
            m = r["_meta"]
            target = (key[0], key[1], key[2], round(m.get("target_T_star", 1.0), 6), key[4])
            start_fd[(target, f"T*={m['T_star']:g}", m.get("seed", 1))] = r["f_d"]
    rows, ok, summary, traces = [], None, {}, {}
    for key in sorted(set(md) | set(mclong) | set(relax), key=str):
        mc = stats(states.get(key, []), "f_d")
        cells = [label(key)]
        for src in (states, mclong, md, nvt):
            m = stats(src.get(key, []), "f_d")
            cells.append(an.pm(m[0], m[1]) if m[2] else "-")
        sides = defaultdict(list)
        runs = relax.get(key, [])
        slope, how = energy_slope(key, (md, nvt, relax), reacting.spec_of(runs[0]["_meta"])) if runs else (None, "")
        for r in runs:
            m = r["_meta"]
            side = m.get("start") or f"T*={m.get('start_T_star', float('nan')):g}"
            tr = relax_trace(r, slope)
            s = trace_summary(*tr) if tr else None
            if s is None:
                continue
            rep = m.get("replica", m.get("seed", 1))
            s["f_start"] = m.get("start_f_d", start_fd.get((key, side, rep),
                                                           start_fd.get((key, side, 1), float("nan"))))
            s["homogeneous"] = r.get("homogeneous")
            sides[side].append(s)
            traces.setdefault(key, []).append((side, rep, tr))
        side_cells, ends, verdict_txt = [], {}, "-"
        for side in sorted(sides):
            ss = sides[side]
            fe = np.array([s["f_end"] for s in ss])
            err = float(fe.std(ddof=1) / math.sqrt(len(fe))) if len(fe) > 1 else ss[0]["f_end_err"]
            err = max(err, max(s["f_end_err"] for s in ss))
            conv = all(abs(s["drift"]) <= max(0.01, 0.05 * abs(s["f_end"])) for s in ss)
            hom = all(s["homogeneous"] is not False for s in ss)
            ends[side] = (float(fe.mean()), err, conv, hom)
            side_cells.append(
                f"{side}: {np.nanmean([s['f_start'] for s in ss]):.3g} -> {fe.mean():.3g} +- {err:.2g} "
                f"(t1/2 {np.nanmean([s['t_half_ns'] for s in ss]):.3g} ns, last-quarter drift "
                f"{np.mean([s['drift'] for s in ss]):+.3f}{'' if hom else ', NOT homogeneous'})")
        if len(ends) >= 2:
            vals = list(ends.values())
            if not all(v[3] for v in vals):
                verdict_txt, good = "not homogeneous", False
            elif not all(v[2] for v in vals):
                verdict_txt, good = "not converged", False
            else:
                lo, hi = min(vals, key=lambda v: v[0]), max(vals, key=lambda v: v[0])
                same = hi[0] - lo[0] <= max(3 * math.hypot(lo[1], hi[1]), 0.05 * np.mean([lo[0], hi[0]]))
                f_md = float(np.mean([v[0] for v in vals]))
                e_md = float(np.hypot(*[v[1] for v in vals[:2]]) / 2)
                agrees = mc[2] > 0 and abs(f_md - mc[0]) <= max(
                    3 * math.hypot(e_md, mc[1] if np.isfinite(mc[1]) else 0.0), 0.03 * mc[0])
                good = bool(same and agrees)
                verdict_txt = "MD = MC" if good else ("MD sides differ" if not same else "MD != MC")
            ok = good if ok is None else ok and good
            summary[label(key)] = {"verdict": verdict_txt, "dU_df_K": slope, "slope_from": how,
                                   "sides": {s: dict(zip(("f_end", "err", "converged", "homogeneous"), v))
                                             for s, v in ends.items()}}
        while len(side_cells) < 2:
            side_cells.append("-")
        rows.append(cells + side_cells[:2] + [verdict_txt])
    text = ("\n\n#### Composition from independent MC and from MD starts on both sides\n\n"
            "f_d of the MD starts against time from the potential energy every ps (dU/df_d from the run means); "
            "the end value is the mean of the last fifth.\n\n"
            + results.md_table(["point", "f_d MC states", "f_d MC long", "f_d NVE", "f_d NVT",
                                "MD side 1: start -> end", "MD side 2: start -> end", "verdict"], rows))
    return ok, text, {"points": summary, "traces": traces}


def check_kinetics(md, args):
    rows, ok = [], None
    for key, runs in md.items():
        z = [r.get("balance_z") for r in runs if np.isfinite(r.get("balance_z", np.nan))]
        ratio = stats(runs, "K_kin_over_K_committed")
        events = sum(r.get("associations", 0.0) for r in runs)
        if events < args.min_events:  # too few events to test anything
            rows.append([label(key), an.pm(*stats(runs, "associations")[:2]), "-", an.pm(*ratio[:2]), "-", "-", "-",
                         "-", "-", f"n/a ({events:.0f} events)"])
            continue
        err = ratio[1] if np.isfinite(ratio[1]) else 0.0
        good = bool(z) and max(abs(x) for x in z) < 3 and np.isfinite(ratio[0]) and \
            abs(ratio[0] - 1) < max(0.05, 3 * err)
        ok = good if ok is None else ok and good
        rows.append([label(key), an.pm(*stats(runs, "associations")[:2]), max((abs(x) for x in z), default=np.nan),
                     an.pm(*ratio[:2]), an.pm(*stats(runs, "K_committed_over_K_hard")[:2]),
                     an.pm(*stats(runs, "K_kin_over_K_hard")[:2]), an.pm(*stats(runs, "recrossing")[:2]),
                     an.pm(*stats(runs, "tau_r_ps")[:2]), an.pm(*stats(runs, "k_d_per_ps")[:2]),
                     "ok" if good else "check"])
    return ok, results.md_table(
        ["point", "associations", "max |z(a-d)|", "K_kin/K_committed", "K_committed/K_hard", "K_kin/K_hard",
         "recrossing", "tau_r ps", "k_d 1/ps", "verdict"], rows)


def check_diffusion(md):
    rows, ok = [], True
    for key, runs in md.items():
        ratio = stats(runs, "D_E_over_D_VACF")
        tail = stats(runs, "vacf_end_over_start")
        good = np.isfinite(ratio[0]) and abs(ratio[0] - 1) < 0.05 and tail[0] < 0.02
        ok &= bool(good)
        rows.append([label(key), an.pm(*stats(runs, "D_E")[:2]), an.pm(*stats(runs, "D_VACF")[:2]),
                     an.pm(*ratio[:2]), an.pm(*tail[:2]), an.pm(*stats(runs, "local_slope_vs_vacf_max")[:2]),
                     an.pm(*stats(runs, "tau_v_ps")[:2]), an.pm(*stats(runs, "vacf_range_ps")[:2]),
                     "ok" if good else "check"])
    return (ok if rows else None), results.md_table(
        ["point", "D_E m2/s", "D_VACF m2/s", "D_E/D_VACF", "VACF end/C(0)", "max |local slope/VACF - 1|",
         "tau_v ps", "VACF range ps", "verdict"], rows)


def check_integrals(md):
    rows, ok = [], True
    for key, runs in md.items():
        eta, lam = stats(runs, "eta_halves_ratio"), stats(runs, "lambda_halves_ratio")
        good = all(np.isfinite(x[0]) and abs(x[0] - 1) < 0.15 for x in (eta, lam))
        ok &= bool(good)
        rows.append([label(key), an.pm(*stats(runs, "eta_mPa_s")[:2]), an.pm(*eta[:2]),
                     an.pm(*stats(runs, "lambda_W_m_K")[:2]), an.pm(*lam[:2]),
                     an.pm(*stats(runs, "lambda_R_fraction")[:2]), "ok" if good else "check"])
    return (ok if rows else None), results.md_table(
        ["point", "eta mPa s", "eta slope 2nd/1st half", "lambda W/m/K", "lambda slope 2nd/1st half",
         "lambda_R/lambda", "verdict"], rows)


def check_duration(md, args):
    rows, need = [], []
    for key, runs in md.items():
        ns = float(np.mean([r["_meta"].get("ns", np.nan) for r in runs]))
        cells = []
        for name, target in reacting.TARGETS.items():
            m, e, k = stats(runs, name)
            req = reacting.required_ns(m, e, k, ns, target, args.production_replicas)
            cells.append(req)
            if np.isfinite(req):
                need.append(req)
        tau = stats(runs, "tau_r_ps")[0]
        floor = 20 * tau / 1000.0 if np.isfinite(tau) else float("nan")
        if np.isfinite(floor):
            need.append(floor)
        rows.append([label(key), ns, len(runs), *cells, floor])
    header = ["point", "ns run", "replicas"] + [f"{k} ({100 * v:g}%)" for k, v in reacting.TARGETS.items()] + \
        ["20 tau_r"]
    rec = float(max(need)) if need else None
    text = results.md_table(header, rows)
    text += (f"\n\nRequired production per replica ({args.production_replicas} replicas): "
             f"{rec:.3g} ns (the largest of the columns)" if rec else "\n\nNo estimate (fewer than 2 replicas).")
    return (rec is not None) or None, text, rec


def check_size(size, states=None):
    """The size series against the largest N. A run that is not homogeneous
    (a condensed start, a droplet) is left out and counted in the table:
    it measures another phase, not a finite-size effect."""
    by_n, left_out = defaultdict(list), {}
    for key, runs in size.items():
        good = [r for r in runs if r.get("homogeneous") is not False]
        left_out[key] = len(runs) - len(good)
        if good:
            by_n[key[:4]].append((key[4], good))
    rows, ok, chosen = [], None, None
    names = ("f_d", "k_d_per_ps", "D_YH", "eta_mPa_s", "lambda_W_m_K")
    for point, items in by_n.items():
        items.sort()
        ref = {nm: stats(items[-1][1], nm) for nm in names}
        smallest_ok = None
        for n, runs in items:
            cells, good_all = [], True
            for nm in names:
                m, e, _ = stats(runs, nm)
                r0, e0, _ = ref[nm]
                err = math.hypot(e if np.isfinite(e) else 0, e0 if np.isfinite(e0) else 0)
                good = np.isfinite(m) and np.isfinite(r0) and (abs(m - r0) <= max(3 * err, 0.05 * abs(r0)))
                good_all &= bool(good) or not np.isfinite(r0)
                cells.append(an.pm(m, e))
            if good_all and smallest_ok is None:
                smallest_ok = n
            gone = left_out.get((*point, n), 0)
            mc = stats((states or {}).get((*point, n), []), "f_d")
            cells.append(an.pm(mc[0], mc[1]) if mc[2] else "-")
            rows.append([f"D={point[0]:g} B={point[1]:g} rho*={point[2]:g}", n, f"{len(runs)}" +
                         (f" ({gone} not homogeneous, left out)" if gone else ""), *cells,
                         "ok" if good_all else "differs"])
        if len(items) < 2:
            continue  # one size: nothing to compare
        # PASS: the smallest N already agrees with the largest; else the
        # recommended N is the smallest that does.
        good = smallest_ok == items[0][0]
        ok = good if ok is None else ok and good
        chosen = max(chosen or 0, smallest_ok or items[-1][0])
    return ok, results.md_table(["point", "N", "runs", *names, "f_d MC (same N)", "against the largest N"], rows), chosen


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("md")
    ap.add_argument("--states")
    ap.add_argument("--nvt")
    ap.add_argument("--dt")
    ap.add_argument("--size")
    ap.add_argument("--mc-long", help="the mclong campaign: longer MC with independent seeds")
    ap.add_argument("--starts", help="the starts campaign: MC states at other T* (start compositions)")
    ap.add_argument("--relax", help="the relax campaign: NVT MD from the starts states")
    ap.add_argument("--fit", type=float, nargs=2, help="fit window of the Einstein slopes in ps (default 5-50 tau_v)")
    ap.add_argument("--drift-tol", type=float, default=0.01, help="largest |drift|, k_B T per molecule per ns")
    ap.add_argument("--production-replicas", type=int, default=5)
    ap.add_argument("--min-events", type=float, default=200,
                    help="fewest associations (all replicas) for the detailed-balance check")
    ap.add_argument("--max-dt", type=float, help="cap of the recommended time step, fs (default: the task 7 step, "
                    "TOY_TIME_STEP_FS / NO2_TIME_STEP_FS of config.sh)")
    ap.add_argument("--f-d-target", type=float, default=0.03,
                    help="relative standard error of f_d for the duration estimate (default 0.03: the check 3 tolerance)")
    ap.add_argument("--tag", help="write validation-TAG.json and the RESULTS.md block validation-TAG (another "
                    "set of points than the production one; validation.json stays)")
    ap.add_argument("--update-results", action="store_true")
    ap.add_argument("--plots", action="store_true")
    args = ap.parse_args()
    reacting.TARGETS["f_d"] = args.f_d_target
    fit = tuple(args.fit) if args.fit else None
    md = runs_of(args.md, md_values(fit))
    if not md:
        sys.exit(f"{args.md}: no finished runs")
    nvt = runs_of(args.nvt, md_values(fit))
    states = runs_of(args.states, mc_values)
    dt_runs = runs_of(args.dt, lambda d, m: reacting.energy_conservation(d, m["temperature_K"]))
    size = runs_of(args.size, md_values(fit))
    mclong = runs_of(args.mc_long, mc_values)
    starts = runs_of(args.starts, mc_values)
    relax = runs_of(args.relax, md_values(fit))
    checks, sections = {}, []
    c1 = check_homogeneity(md)
    c2 = check_energy(dt_runs, md, args)
    c3 = check_composition(md, nvt, states)
    conv_ok, conv_text, conv = composition_convergence(md, nvt, states, mclong, starts, relax)
    c3 = (c3[0] if conv_ok is None or c3[0] is None else c3[0] and conv_ok, c3[1] + conv_text)
    c4 = check_kinetics(md, args)
    c5 = check_diffusion(md)
    c6 = check_integrals(md)
    c7 = check_duration(md, args)
    c8 = check_size(size, states)
    titles = ["1 Phase homogeneity throughout MD", "2 Energy conservation and temperature",
              "3 MC and MD equilibrium composition", "4 Detailed balance and recrossings",
              "5 Einstein and VACF diffusion", "6 Viscosity and heat-current integrals",
              "7 Required simulation duration", "8 Finite-size effects"]
    for title, c in zip(titles, [c1, c2, c3, c4, c5, c6, c7, c8]):
        checks[title] = verdict(c[0])
        sections.append(f"### {title}: {verdict(c[0])}\n\n{c[1]}")
    summary = results.md_table(["check", "verdict"], [[k, v] for k, v in checks.items()])
    text = summary + "\n\n" + "\n\n".join(sections)
    print(text)
    md_meta = next(iter(md.values()))[0]["_meta"]
    windows = [r.get("fit_lo_ps") for rs in md.values() for r in rs if r.get("fit_lo_ps")]
    windows_hi = [r.get("fit_hi_ps") for rs in md.values() for r in rs if r.get("fit_hi_ps")]
    dt_cap = args.max_dt or common.production_dt(common.load_model(reacting.spec_of(md_meta)))
    dt_rec = min(x for x in (c2[2], dt_cap, None) if x) if (c2[2] or dt_cap) else md_meta.get("dt_fs")
    rec = {"dt_fs": dt_rec, "dt_conserving_fs": c2[2], "dt_task7_fs": dt_cap, "n": c8[2] or md_meta["n"],
           "replicas": args.production_replicas, "ns": c7[2],
           "fit_ps": [float(np.median(windows)), float(np.median(windows_hi))] if windows else None,
           "bond_energy_eps": md_meta.get("bond_energy_eps")}
    points = {label(k): {n: reacting.replica_stats([r.get(n) for r in rs])[:2]
                         for n in sorted({x for r in rs for x in r if not x.startswith("_")})
                         if all(isinstance(r.get(n, 0.0), (int, float, np.floating)) for r in rs)}
              for k, rs in md.items()}
    out = {"stage": 2, "campaigns": {"md": args.md, "states": args.states, "nvt": args.nvt, "dt": args.dt,
                                     "size": args.size, "mclong": args.mc_long, "starts": args.starts,
                                     "relax": args.relax},
           "checks": checks, "recommended": rec, "points": points, "composition": conv.get("points", {})}
    name = f"validation-{args.tag}.json" if args.tag else "validation.json"
    path = Path(args.md) / name
    path.write_text(json.dumps(out, indent=1, default=float) + "\n")
    print(f"\n{path}\nrecommended for stage 3: {json.dumps(rec)}")
    if args.plots:
        plots(md, Path(args.md) / "plots")
        trace_plots(conv.get("traces", {}), states, Path(args.md) / "plots")
    if args.update_results:
        pilot = Path(args.md).name.endswith("-pilot")
        name = name if args.tag else ("validation-pilot.json" if pilot else "validation.json")
        (HERE / name).write_text(json.dumps(out, indent=1, default=float) + "\n")
        block = f"validation-{args.tag}" if args.tag else "validation"
        results.update(HERE / "RESULTS.md", block, text + f"\n\nRecommended for stage 3: `{json.dumps(rec)}`",
                       args.md)


def plots(md, out_dir):
    """Per point: the running VACF integral against the local MSD slope, and
    the running Einstein slopes of eta and lambda (convergence)."""
    plt = an.maybe_pyplot()
    if plt is None:
        print("matplotlib missing: no plots", file=sys.stderr)
        return
    out_dir.mkdir(parents=True, exist_ok=True)
    for key, runs in md.items():
        fig, axes = plt.subplots(1, 3, figsize=(13, 3.8))
        for r in runs:
            run_dir = r["_dir"]
            va = an.table(run_dir / "velocity_autocorrelation.production.csv")
            df = an.table(run_dir / "diffusion.production.csv")
            if va is not None:
                axes[0].plot(va["time_fs"] / 1000, va["diffusion_N_A2_per_fs"] * 1e-5, lw=0.8)
            if df is not None and len(df["time_fs"]) > 2:
                axes[0].plot(df["time_fs"] / 1000, np.gradient(df["msd_N_A2"], df["time_fs"]) / 6 * 1e-5, "k:", lw=0.8)
            for ax, name, col in ((axes[1], "viscosity", "einstein_mPa_s_fs"),
                                  (axes[2], "thermal_conductivity", "einstein_W_per_m_K_fs")):
                t = an.table(run_dir / f"{name}.production.csv")
                if t is not None and len(t["time_fs"]) > 2:
                    ax.plot(t["time_fs"] / 1000, np.gradient(t[col], t["time_fs"]), lw=0.8)
        for ax, yl in zip(axes, ["D(t): VACF integral (lines), MSD slope (dots)", "d/dt Helfand eta (mPa s)",
                                 "d/dt Helfand lambda (W/m/K)"]):
            ax.set_xscale("log")
            ax.set_xlabel("t / ps")
            ax.set_ylabel(yl, fontsize=8)
        fig.suptitle(label(key), fontsize=9)
        fig.tight_layout()
        fig.savefig(out_dir / f"convergence-{label(key).replace(' ', '_').replace('*', '')}.png", dpi=130)
        plt.close(fig)


def trace_plots(traces, states, out_dir):
    """Per point: f_d(t) of every relax run (both sides) with the MC f_d."""
    plt = an.maybe_pyplot()
    if plt is None or not traces:
        return
    out_dir.mkdir(parents=True, exist_ok=True)
    for key, items in traces.items():
        fig, ax = plt.subplots(figsize=(6, 3.6))
        for side, seed, (tb, fb) in items:
            ax.plot(tb, fb, lw=1, label=f"from {side}, s{seed}")
        mc = stats(states.get(key, []), "f_d")
        if mc[2]:
            ax.axhline(mc[0], color="k", ls="--", lw=1, label="MC")
        ax.set_xlabel("t / ns")
        ax.set_ylabel("f_d (from the potential energy)")
        ax.set_title(label(key), fontsize=9)
        ax.legend(fontsize=7)
        fig.tight_layout()
        fig.savefig(out_dir / f"relax-{label(key).replace(' ', '_').replace('*', '')}.png", dpi=130)
        plt.close(fig)


if __name__ == "__main__":
    main()
