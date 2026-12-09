#!/usr/bin/env python3
"""Task 11: the pressure and the shear viscosity.

    python3 collect.py $RUNS_ROOT/task11-viscosity [--window 2000 6000]
                       [--helfand 2000 20000] [--update-results] [--plots]

Per run:
  pressure   the mean molecular pressure (samples) in bar and p* = p sigma^3/eps,
             with its block error;
  Green-Kubo eta = V/(k_B T) int_0^t <dP_ab(0) dP_ab(t)> dt' from the site
             pressure tensor (kinetic + core + patch + constraint), for xy, xz,
             yz (symmetrised) and the normal differences (xx-yy)/2, (yy-zz)/2;
             the plateau is the mean of the running integral over --window
             (fs), and eta_GK the mean of the three shear components;
  Helfand    eta = slope of V <(G(t) - G(0))^2> / (2 k_B T) over --helfand (fs)
             (the on-the-fly molecular tensor; the same integral).
Per point, mean +- standard error over the replicas, in mPa s and eta* =
eta sigma^2 / sqrt(m eps). The argon benchmark takes the Helfand slope and
compares with eta* = 3.24 (full LJ potential at T* = 0.722, rho* = 0.8442).
"""

import argparse
import math
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "lib"))
import analysis as a  # noqa: E402
import results  # noqa: E402

import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent
ARGON_ETA_STAR = 3.24


def eta_star_per_mpa_s(meta):
    if meta["model"] == "argon":
        sigma, eps, mass = 3.405e-10, 119.8 * a.KB, 39.948 * a.AMU
        return 1e-3 * sigma ** 2 / math.sqrt(mass * eps)
    return 1e-3 * a.ETA_STAR_PER_PA_S


def p_star_per_bar(meta):
    if meta["model"] == "argon":
        return 1e5 * (3.405e-10) ** 3 / (119.8 * a.KB)
    return 1e5 * a.P_STAR_PER_PA


def one(run_dir, meta, args):
    out = {}
    s = a.table(run_dir / "samples.production.csv")
    if s is None or len(s["cycle"]) < 2:
        return None
    out["p_bar"], out["p_err"] = (x / 1e5 for x in a.block_average(s["pressure_box1_Pa"], 10))
    temperature = float(np.mean(s["temperature_box1_K"]))
    volume = meta["n"] / meta["rho"] * (3.405 if meta["model"] == "argon" else a.SIGMA_A) ** 3
    h = a.table(run_dir / "viscosity.production.csv")
    if h is not None and len(h["time_fs"]) > 2:
        slope, _ = a.linear_fit(h["time_fs"], h["einstein_mPa_s_fs"], *args.helfand)
        out["eta_helfand"] = slope
    st = a.table(run_dir / "stress_tensor.production.csv")
    if st is not None and len(st["time_fs"]) > 100:
        dt_s = float(st["time_fs"][1] - st["time_fs"][0])
        max_lag = min(args.window[1] * 2, dt_s * len(st["time_fs"]) / 4)
        comps, lags, eta = a.green_kubo_viscosity(a.stress_series(st), dt_s, volume, temperature,
                                                  max_lag, args.window)
        out["eta_gk"] = eta * 1e3  # mPa s
        out["gk"] = {k: v["plateau"] * 1e3 for k, v in comps.items()}
        out["gk_running"] = (lags, np.mean([comps[k]["running"] for k in a.SHEAR], axis=0) * 1e3)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("campaign")
    ap.add_argument("--window", type=float, nargs=2, default=[2000.0, 6000.0])
    ap.add_argument("--helfand", type=float, nargs=2, default=[2000.0, 20000.0])
    ap.add_argument("--update-results", action="store_true")
    ap.add_argument("--plots", action="store_true")
    args = ap.parse_args()
    camp = Path(args.campaign)
    groups = defaultdict(list)
    for run, meta in a.manifest(camp)["runs"].items():
        r = one(camp / run, meta, args)
        if r is not None:
            groups[(meta["series"], meta["model"], meta["rho"], meta["n"], meta["dt_fs"])].append((meta, r))
    rows = []
    for key, items in sorted(groups.items()):
        series, model, rho, n, dt = key
        meta = items[0][0]
        conv = eta_star_per_mpa_s(meta)
        p = a.mean_sem([r["p_bar"] for _, r in items])
        gk = a.mean_sem([r.get("eta_gk", float("nan")) for _, r in items])
        hf = a.mean_sem([r.get("eta_helfand", float("nan")) for _, r in items])
        comps = {k: a.mean_sem([r["gk"][k] for _, r in items if "gk" in r])[0] for k in ("xy", "xz", "yz", "xx-yy", "yy-zz")}
        ref = f"{ARGON_ETA_STAR}" if model == "argon" else ""
        rows.append([series, model, rho, n, dt, len(items), a.pm(*p, 4), a.pm(p[0] * p_star_per_bar(meta), p[1] * p_star_per_bar(meta), 4),
                     a.pm(*gk, 3), a.pm(gk[0] * conv, gk[1] * conv, 3), a.pm(*hf, 3), a.pm(hf[0] * conv, hf[1] * conv, 3),
                     " / ".join(a.fmt(comps[k], 3) for k in ("xy", "xz", "yz")),
                     " / ".join(a.fmt(comps[k], 3) for k in ("xx-yy", "yy-zz")), ref])
    header = ["series", "model", "rho*", "N", "dt (fs)", "runs", "P (bar)", "p*", "eta GK (mPa s)", "eta* GK",
              "eta Helfand (mPa s)", "eta* Helfand", "GK xy / xz / yz (mPa s)", "GK normal diffs (mPa s)",
              "eta* reference"]
    a.write_csv(camp / "task11_viscosity.csv", header, rows)
    print(results.md_table(header, rows))
    if args.plots:
        plot(camp, groups)
    if args.update_results:
        results.update(HERE / "RESULTS.md", "viscosity", results.md_table(header, rows)
                       + f"\n\nGreen-Kubo plateau over {args.window[0]:g}-{args.window[1]:g} fs; "
                         f"Helfand slope over {args.helfand[0]:g}-{args.helfand[1]:g} fs.", camp)


def plot(camp, groups):
    plt = a.maybe_pyplot()
    if plt is None:
        print("no matplotlib: no plots")
        return
    out = camp / "plots"
    out.mkdir(exist_ok=True)
    fig, ax = plt.subplots(figsize=(7, 5))
    for (series, model, rho, n, dt), items in sorted(groups.items()):
        runs = [r["gk_running"] for _, r in items if "gk_running" in r]
        if runs and series in ("main", "short"):
            lags = runs[0][0][: min(len(x[1]) for x in runs)]
            mean = np.mean([x[1][: len(lags)] for x in runs], axis=0)
            ax.plot(lags / 1000, mean, label=f"{series} {model} rho*={rho:g}")
    ax.set_xlabel("t (ps)")
    ax.set_ylabel("running Green-Kubo eta (mPa s)")
    ax.legend(fontsize=6)
    fig.tight_layout()
    fig.savefig(out / "green_kubo.png", dpi=130)
    print(f"plots in {out}")


if __name__ == "__main__":
    main()
