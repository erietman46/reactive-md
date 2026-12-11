#!/usr/bin/env python3
"""PatchyLJ task 7: the NVE validation report from the sweep campaign
(the analysis of runs/kickanchored/task07-nve-validation/collect.py).

    python3 collect.py $RUNS_ROOT/patchylj/task07-sweep [--update-results] [--plots]

Per model, system and time step (one run each):

    e_E(t) = (E(t) - E(0)) / (N epsilon)   from the total energy per molecule
    max |e_E|, rms e_E, drift (linear fit, per ns), the largest |P| over the
    thermal momentum scale sqrt(N m kT), the change of the angular momentum
    over its thermal scale (two-molecule systems), the largest rod-length and
    rod-velocity residuals, and whether the run blew up.

A time step passes a system when the run completed, rms e_E <= --rms-tol
(1e-3), |drift| <= --drift-tol (1e-3 per ns), |P| / sqrt(N m kT) <= 1e-8 and
the rod residuals <= 1e-8 (relative; A/fs). The justified step of a model is
the largest dt that passes every system, with the convergence order of rms
e_E from its halvings (2 for velocity Verlet / RATTLE). Writes
task07_sweep.csv and task07_timesteps.csv to the campaign directory, plots
(with matplotlib) to <campaign>/plots/, and with --update-results the tables
of RESULTS.md next to this script.
"""

import argparse
import math
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
import analysis as a  # noqa: E402
import results  # noqa: E402
from common import EPSILON_K, KB_AMU, MASS_AMU, SIGMA_A, km, tau_fs  # noqa: E402

TAU_FS = tau_fs()

HALF_LENGTH_SIGMA = km.HALF_LENGTH_SIGMA

import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent


def one(run_dir, meta, args):
    row = {"status": a.status(run_dir)}
    s = a.table(run_dir / "samples.production.csv")
    if s is None or len(s["cycle"]) < 2:
        return row
    dt = meta["dt_fs"]
    t = s["cycle"] * dt
    e = s["total_energy_per_particle_box1_K"] / EPSILON_K
    ok = np.isfinite(e)
    t, e = t[ok], e[ok]
    k = s["kinetic_energy_per_particle_box1_K"][ok] / EPSILON_K
    u = s["potential_energy_per_particle_box1_K"][ok] / EPSILON_K
    err = e - e[0]
    slope, _ = a.linear_fit(t, err, t[0], t[-1])
    row.update(max_err=float(np.max(np.abs(err))), rms_err=float(np.sqrt(np.mean(err ** 2))),
               drift_per_ns=slope * 1e6, t=t, err=err, kinetic=k, potential=u, total=e)
    c = a.table(run_dir / "conservation.production.csv")
    if c is not None and len(c["time_fs"]):
        n = max(int(meta["n"]), 2)
        scale = math.sqrt(n * MASS_AMU * KB_AMU * meta["temperature_K"])
        p = np.sqrt(sum(c[f"momentum_{x}_amu_A_per_fs"] ** 2 for x in "xyz"))
        lvec = np.stack([c[f"angular_momentum_{x}_amu_A2_per_fs"] for x in "xyz"], axis=1)
        dl = np.sqrt(np.sum((lvec - lvec[0]) ** 2, axis=1))
        # The thermal angular momentum of a rod: sqrt(I kT), I = m l^2.
        l_scale = math.sqrt(MASS_AMU * (HALF_LENGTH_SIGMA * SIGMA_A) ** 2 * KB_AMU * meta["temperature_K"])
        row.update(max_momentum=float(np.max(p) / scale), max_dL=float(np.max(dl) / l_scale),
                   rod_length=float(np.max(c["rod_length_residual_max"])),
                   rod_velocity=float(np.max(c["rod_velocity_residual_max_A_per_fs"])),
                   tc=c["time_fs"], p=p / scale, dl=dl / l_scale,
                   res_len=c["rod_length_residual_max"], res_vel=c["rod_velocity_residual_max_A_per_fs"])
    return row


def passes(row, args):
    return (row["status"] == "completed" and row.get("rms_err", math.inf) <= args.rms_tol
            and abs(row.get("drift_per_ns", math.inf)) <= args.drift_tol
            and row.get("max_momentum", math.inf) <= 1e-8
            and row.get("rod_length", math.inf) <= 1e-8 and row.get("rod_velocity", math.inf) <= 1e-8)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("campaign")
    ap.add_argument("--rms-tol", type=float, default=1e-3)
    ap.add_argument("--drift-tol", type=float, default=1e-3)
    ap.add_argument("--update-results", action="store_true")
    ap.add_argument("--plots", action="store_true")
    args = ap.parse_args()
    camp = Path(args.campaign)
    m = a.manifest(camp)
    rows = {}
    for run, meta in m["runs"].items():
        rows[run] = (meta, one(camp / run, meta, args))

    header = ["model", "system", "dt_star", "dt_fs", "status", "max_abs_eE", "rms_eE", "drift_eE_per_ns",
              "max_P_rel", "max_dL_rel", "rod_length_res", "rod_velocity_res", "pass"]
    table = []
    for run, (meta, r) in rows.items():
        table.append([meta["model"], meta["system"], meta["dt_star"], meta["dt_fs"], r["status"],
                      r.get("max_err"), r.get("rms_err"), r.get("drift_per_ns"), r.get("max_momentum"),
                      r.get("max_dL") if meta["system"] in ("free", "pair", "dimer", "encounter") else None,
                      r.get("rod_length"), r.get("rod_velocity"), "yes" if passes(r, args) else "no"])
    a.write_csv(camp / "task07_sweep.csv", header, table)

    # The justified step per model: the largest dt passing every system,
    # and the convergence order of rms e_E between halvings.
    by_model = defaultdict(lambda: defaultdict(dict))
    for meta, r in rows.values():
        by_model[meta["model"]][meta["dt_star"]][meta["system"]] = r
    steps = []
    for model, by_dt in by_model.items():
        dts = sorted(by_dt)
        good = [dt for dt in dts if all(passes(r, args) for r in by_dt[dt].values())]
        # All smaller steps must pass too (no lucky large step).
        chosen = None
        for dt in sorted(good, reverse=True):
            if all(d in good for d in dts if d <= dt):
                chosen = dt
                break
        orders = []
        for system in ("small", "dense"):
            pairs = [(dt, by_dt[dt].get(system, {}).get("rms_err")) for dt in dts]
            pairs = [(dt, e) for dt, e in pairs if e and e > 0]
            for (d1, e1), (d2, e2) in zip(pairs, pairs[1:]):
                if d2 / d1 > 1.5:
                    orders.append(math.log(e2 / e1) / math.log(d2 / d1))
        order = float(np.median(orders)) if orders else float("nan")
        steps.append([model, chosen, chosen * TAU_FS if chosen else None, order,
                      " ".join(f"{dt:g}" for dt in good)])
    a.write_csv(camp / "task07_timesteps.csv", ["model", "dt_star", "dt_fs", "rms_order", "passing_dt_star"], steps)
    print(results.md_table(["model", "dt*", "dt (fs)", "order", "passing dt*"], steps))

    if args.plots:
        plot(camp, rows, steps)
    if args.update_results:
        md = HERE / "RESULTS.md"
        results.update(md, "timesteps", results.md_table(
            ["model", "justified dt*", "dt (fs)", "convergence order of rms e_E", "passing dt*"], steps), camp)
        results.update(md, "sweep", results.md_table(header, table), camp)


def plot(camp, rows, steps):
    plt = a.maybe_pyplot()
    if plt is None:
        print("no matplotlib: no plots (the CSV files hold the numbers)")
        return
    out = camp / "plots"
    out.mkdir(exist_ok=True)
    chosen = {s[0]: s[1] for s in steps}
    for run, (meta, r) in rows.items():
        if "t" not in r or meta["dt_star"] != chosen.get(meta["model"]):
            continue
        fig, ax = plt.subplots(3, 1, figsize=(7, 8), sharex=True)
        t = r["t"] / 1000
        ax[0].plot(t, r["kinetic"], label="kinetic")
        ax[0].plot(t, r["potential"], label="potential")
        ax[0].plot(t, r["total"], label="total")
        ax[0].set_ylabel("energy / (N epsilon)")
        ax[0].legend()
        ax[1].plot(t, r["err"])
        ax[1].set_ylabel("e_E")
        if "tc" in r:
            tc = r["tc"] / 1000
            ax[2].semilogy(tc, np.maximum(r["p"], 1e-18), label="|P| / sqrt(NmkT)")
            ax[2].semilogy(tc, np.maximum(r["res_len"], 1e-18), label="rod length")
            ax[2].semilogy(tc, np.maximum(r["res_vel"], 1e-18), label="rod velocity (A/fs)")
            if meta["system"] in ("free", "pair", "dimer", "encounter"):
                ax[2].semilogy(tc, np.maximum(r["dl"], 1e-18), label="|L - L0| / sqrt(IkT)")
            ax[2].legend(fontsize=7)
        ax[2].set_xlabel("t (ps)")
        fig.suptitle(f"{meta['model']} {meta['system']} dt* = {meta['dt_star']:g}")
        fig.tight_layout()
        fig.savefig(out / f"{run.replace('/', '_')}.png", dpi=120)
        plt.close(fig)
    # rms e_E against dt per model and system.
    by = defaultdict(list)
    for meta, r in rows.values():
        if r.get("rms_err"):
            by[(meta["model"], meta["system"])].append((meta["dt_star"], r["rms_err"]))
    for model in {k[0] for k in by}:
        fig, ax = plt.subplots(figsize=(6, 4.5))
        for (mm, system), pts in sorted(by.items()):
            if mm == model:
                pts.sort()
                ax.loglog([p[0] for p in pts], [p[1] for p in pts], "o-", label=system)
        ax.set_xlabel("dt*")
        ax.set_ylabel("rms e_E")
        ax.set_title(model)
        ax.legend()
        fig.tight_layout()
        fig.savefig(out / f"rms_vs_dt_{model}.png", dpi=120)
        plt.close(fig)
    print(f"plots in {out}")


if __name__ == "__main__":
    main()
