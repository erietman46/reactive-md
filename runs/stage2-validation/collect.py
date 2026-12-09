#!/usr/bin/env python3
"""Collect stage 2: the eight checks of the MD validation and the settings
of the production (validation.json).

    python3 collect.py $RUNS_ROOT/stage2-md --states $RUNS_ROOT/stage2-states \\
        --nvt $RUNS_ROOT/stage2-nvt --dt $RUNS_ROOT/stage2-dt --size $RUNS_ROOT/stage2-size \\
        [--mc-long $RUNS_ROOT/stage2-mclong --starts $RUNS_ROOT/stage2-starts --relax $RUNS_ROOT/stage2-relax] \\
        [--fit LO HI] [--production-replicas 5] [--update-results] [--plots]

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
                                         errors and 3 %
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
                                         (within 3 standard errors or 5 %)

validation.json: the checks, the per-point numbers and the recommended
time step, N, replicas, production length and fit window for stage 3
(with --update-results also runs/stage2-validation/validation.json).
"""

import argparse
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "lib"))
sys.path.insert(0, str(HERE.parents[1] / "scripts"))
import analysis as an  # noqa: E402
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


def composition_convergence(md, nvt, states, mclong, starts, relax):
    """Check 3 in depth: the MC composition of the states against the four
    times longer mclong runs; MD (NVT) from starts away from equilibrium
    (the starts states at other T*) on both sides. Two relax runs that
    reach the same f_d (within 5 %) bound the MD equilibrium; MC that agrees
    with them is the same equilibrium."""
    if not (mclong or relax):
        return ""
    start_fd = {}
    for key, runs in starts.items():
        for r in runs:
            m = r["_meta"]
            target = (key[0], key[1], key[2], round(m.get("target_T_star", 1.0), 6), key[4])
            start_fd[(target, round(m["T_star"], 6))] = r["f_d"]
    rows = []
    for key in sorted(set(md) | set(mclong) | set(relax), key=str):
        cells = [label(key)]
        for src in (states, mclong, md, nvt):
            m = stats(src.get(key, []), "f_d")
            cells.append(an.pm(m[0], m[1]) if m[2] else "-")
        ends = []
        for r in sorted(relax.get(key, []), key=lambda r: r["_meta"]["start_T_star"]):
            t = r["_meta"]["start_T_star"]
            f0 = start_fd.get((key, round(t, 6)), float("nan"))
            ends.append(r["f_d"])
            cells.append(f"T*={t:g}: {f0:.3g} -> {r['f_d']:.3g}")
        while len(cells) < 7:
            cells.append("-")
        if len(ends) >= 2:
            same = (max(ends) - min(ends)) <= 0.05 * float(np.mean(ends))
            cells.append("one MD equilibrium" if same else "MD starts differ")
        else:
            cells.append("-")
        rows.append(cells)
    return ("\n\n#### Composition from independent MC and from MD starts on both sides\n\n"
            + results.md_table(["point", "f_d MC states", "f_d MC long", "f_d NVE", "f_d NVT",
                                "MD from start 1 (f_d start -> MD)", "MD from start 2", "MD starts"], rows))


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


def check_size(size):
    by_n = defaultdict(list)
    for key, runs in size.items():
        by_n[key[:4]].append((key[4], runs))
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
            rows.append([f"D={point[0]:g} B={point[1]:g} rho*={point[2]:g}", n, *cells,
                         "ok" if good_all else "differs"])
        if len(items) < 2:
            continue  # one size: nothing to compare
        # PASS: the smallest N already agrees with the largest; else the
        # recommended N is the smallest that does.
        good = smallest_ok == items[0][0]
        ok = good if ok is None else ok and good
        chosen = max(chosen or 0, smallest_ok or items[-1][0])
    return ok, results.md_table(["point", "N", *names, "against the largest N"], rows), chosen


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
    ap.add_argument("--update-results", action="store_true")
    ap.add_argument("--plots", action="store_true")
    args = ap.parse_args()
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
    c3 = (c3[0], c3[1] + composition_convergence(md, nvt, states, mclong, starts, relax))
    c4 = check_kinetics(md, args)
    c5 = check_diffusion(md)
    c6 = check_integrals(md)
    c7 = check_duration(md, args)
    c8 = check_size(size)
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
    rec = {"dt_fs": c2[2] if c2[2] else md_meta.get("dt_fs"), "n": c8[2] or md_meta["n"],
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
           "checks": checks, "recommended": rec, "points": points}
    path = Path(args.md) / "validation.json"
    path.write_text(json.dumps(out, indent=1, default=float) + "\n")
    print(f"\n{path}\nrecommended for stage 3: {json.dumps(rec)}")
    if args.plots:
        plots(md, Path(args.md) / "plots")
    if args.update_results:
        pilot = Path(args.md).name.endswith("-pilot")
        (HERE / ("validation-pilot.json" if pilot else "validation.json")).write_text(
            json.dumps(out, indent=1, default=float) + "\n")
        results.update(HERE / "RESULTS.md", "validation", text + f"\n\nRecommended for stage 3: `{json.dumps(rec)}`",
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


if __name__ == "__main__":
    main()
