#!/usr/bin/env python3
"""Collect Stage 2 (Tasks 2.3-2.5) from the campaigns of make_inputs.py.

    nve       per model, core tail and integrator: the NVE energy drift
              (k_B T per molecule per ns) and the RMS of the conserved
              energy about its fit at every dt, the RMS ratio per doubling
              of dt (4 for a second-order integrator), the translational and
              rotational temperatures; the dilute-gas stability run.
    compare   MD (NVT) against the Stage 1 MC of the same model and density
              (`--stage1`, the stage1_equilibrium.csv that the Stage 1
              collect.py writes into its campaign): f_d, K_n, the mean bond
              length, the bond-length distributions (the largest CDF
              difference, KS), the mean and the spread of the potential
              energy (the canonical energy distribution), Z and the clusters
              of three or more.
    kinetics  runs/lib/reacting.py per run, the replica means: the committed
              and the reactive association and dissociation events, k_d,
              k_a, the mean dimer lifetime, K_kin against K_hard, the
              chemical relaxation time, the recrossings and the transmission
              coefficient against the PMF transition state; and the
              transport pilot (D, eta, lambda) for the sizes of Stage 3.

    python3 collect.py RUNS_ROOT/patchylj/stage2-{nve,compare,kinetics} \\
        --stage1 RUNS_ROOT/patchylj/stage1-equilibrium [--update-results] [--plots]
"""

import argparse
import csv
import math
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "lib"))
import analysis as an  # noqa: E402
import common as c  # noqa: E402
import reacting  # noqa: E402
import results  # noqa: E402
import structure as st  # noqa: E402

KB = 1.380649e-23


def completed(camp):
    man = an.manifest(camp)
    done = {r: m for r, m in man["runs"].items() if an.status(camp / r) == "completed"}
    if len(done) < len(man["runs"]):
        failed = [r for r in man["runs"] if r not in done]
        print(f"{camp.name}: {len(failed)} of {len(man['runs'])} runs not completed: {' '.join(failed[:8])}")
    return man, done


# --- Task 2.3: NVE validation ---

def nve(camp, out_tables):
    man, done = completed(camp)
    rows, dilute = [], []
    series = defaultdict(dict)
    for run, meta in man["runs"].items():
        if meta.get("check") == "dilute":
            e = reacting.energy_conservation(camp / run, meta["temperature_K"]) if run in done else {}
            cl = an.text_table(camp / run / "clusters.production.csv")
            f = float(cl[0]["dimer_fraction"]) if cl and run in done else float("nan")
            dilute.append([meta["model"], f"{meta['rho']:g}", an.fmt(meta["dt_fs"], 3), an.fmt(meta["ns"], 3),
                           "completed" if run in done else an.status(camp / run),
                           an.fmt(e.get("drift_kT_per_ns", float("nan")), 3),
                           an.fmt(e.get("energy_rms_kT", float("nan")), 3), an.fmt(e.get("T_trans_K"), 5),
                           an.fmt(e.get("T_rot_K"), 5), an.fmt(f, 4)])
            continue
        key = (meta["model"], meta["integrator"])
        e = reacting.energy_conservation(camp / run, meta["temperature_K"]) if run in done else None
        series[key][meta["dt_fs"]] = e
    for (model, integrator), by_dt in sorted(series.items()):
        prev = None
        for dt in sorted(by_dt):
            e = by_dt[dt]
            if e is None or not e:
                rows.append([model, integrator, an.fmt(dt, 3), "failed", "", "", "", ""])
                prev = None
                continue
            rms = e["energy_rms_kT"]
            ratio = rms / prev if prev else float("nan")
            rows.append([model, integrator, an.fmt(dt, 3), an.fmt(e["drift_kT_per_ns"], 3), an.fmt(rms, 3),
                         an.fmt(ratio, 3), an.fmt(e["T_trans_K"], 5), an.fmt(e["T_rot_K"], 5)])
            prev = rms
    header = ["model", "integrator", "dt (fs)", "drift (kT/molecule/ns)", "RMS (kT/molecule)",
              "RMS / RMS(dt/2)", "T_trans (K)", "T_rot (K)"]
    dheader = ["model", "rho*", "dt (fs)", "ns", "status", "drift (kT/molecule/ns)", "RMS (kT/molecule)",
               "T_trans (K)", "T_rot (K)", "f_d"]
    out_tables["nve"] = results.md_table(header, rows)
    out_tables["nve-dilute"] = results.md_table(dheader, dilute)
    return series


# --- Task 2.4: MD against MC ---

def stage1_table(stage1):
    path = Path(stage1) / "stage1_equilibrium.csv"
    if not path.exists():
        sys.exit(f"{path} is missing: python3 ../stage1-equilibrium/collect.py {stage1}")
    with open(path) as f:
        return {(r["model"], float(r["rho"])): r for r in csv.DictReader(f)}


def stage1_runs(stage1, model, rho):
    """The per-run MC numbers the table does not keep: the energy spread
    and the bond-length histograms of every replica of Stage 1."""
    spreads, counts, r = [], None, None
    for d in sorted((Path(stage1) / model / f"rho{rho:g}").glob("s*")):
        s = an.table(d / "samples.production.csv")
        bl = an.table(d / "cluster_bond_lengths.production.csv")
        if s is not None:
            spreads.append(float(np.std(s["potential_energy_per_particle_box1_K"])))
        if bl is not None:
            r = bl["r_A"]
            counts = bl["bonds"] if counts is None else counts + bl["bonds"]
    return spreads, r, counts


def ks(a, b):
    """The largest difference of the CDFs of two histograms on the same bins."""
    if a is None or b is None or a.sum() == 0 or b.sum() == 0 or len(a) != len(b):
        return float("nan")
    return float(np.max(np.abs(np.cumsum(a) / a.sum() - np.cumsum(b) / b.sum())))


def frame_fraction_error(run_dir, cutoff_a):
    """The standard error of the dimer fraction from the trajectory frames
    (block averages; the MD samples carry no dimer fraction): the bonded
    pairs R < R_c of each frame, two molecules each."""
    frames = st.production_frames(run_dir)
    if len(frames) < 10:
        return float("nan")
    f = [2.0 * np.count_nonzero(st.pair_distances(box, x)[0] < cutoff_a) / len(x) for box, x in frames]
    return an.block_average(f)[1]


def compare(camp, stage1, out_tables):
    man, done = completed(camp)
    mc = stage1_table(stage1)
    groups = defaultdict(list)
    for run, meta in done.items():
        d = camp / run
        s = an.table(d / "samples.production.csv")
        if s is None or len(s["cycle"]) < 2:
            continue
        rho, t, n = meta["rho"], meta["temperature_K"], meta["n"]
        f = float(an.text_table(d / "clusters.production.csv")[0]["dimer_fraction"])
        f_e = frame_fraction_error(d, meta["bond_cutoff_A"])
        u = s["potential_energy_per_particle_box1_K"]
        rho_si = rho / (c.SIGMA_A * 1e-10) ** 3
        z = an.block_average(s["pressure_box1_Pa"] / (rho_si * KB * t))[0]
        cl = an.text_table(d / "clusters.production.csv")[0]
        big = 3 * float(cl["clusters_of_3"]) + 4 * float(cl["clusters_of_4"]) + 5 * float(cl["clusters_of_5_or_more"])
        bl = an.table(d / "cluster_bond_lengths.production.csv")
        groups[(meta["model"], rho)].append({
            "f": f, "f_err": f_e, "U": float(u.mean() / t), "U_std": float(u.std() / t), "Z": z,
            "R": float(cl["mean_bond_length_A"]) / c.SIGMA_A, "big": 1000.0 * big / n,
            "bonds": None if bl is None else bl["bonds"], "T": float(np.mean(s.get("temperature_box1_K", [t])))})
    rows = []
    for (model, rho), outs in sorted(groups.items()):
        ref = mc.get((model, rho))
        f, f_e = an.mean_sem([o["f"] for o in outs])
        if len(outs) == 1:
            f_e = outs[0]["f_err"]
        k = f / (2 * rho * (1 - f) ** 2)
        k_e = f_e * (1 + f) / (2 * rho * (1 - f) ** 3)
        spreads, _, mc_counts = stage1_runs(stage1, model, rho)
        md_counts = sum(o["bonds"] for o in outs if o["bonds"] is not None) if outs[0]["bonds"] is not None else None
        mc_f = float(ref["f_d"]) if ref else float("nan")
        mc_fe = float(ref["f_d_err"]) if ref else float("nan")
        z_f = (f - mc_f) / math.hypot(f_e, mc_fe) if ref and np.isfinite(f_e) and np.isfinite(mc_fe) else float("nan")
        rows.append([model, f"{rho:g}", str(len(outs)), an.pm(f, f_e), an.pm(mc_f, mc_fe), an.fmt(z_f, 2),
                     an.pm(k, k_e), an.fmt(float(ref["K_n"]) if ref else float("nan"), 4),
                     an.fmt(np.mean([o["R"] for o in outs]), 4), an.fmt(float(ref["R_mean_sigma"]) if ref else float("nan"), 4),
                     an.fmt(ks(md_counts, mc_counts), 3),
                     an.fmt(np.mean([o["U"] for o in outs]), 4),
                     an.fmt(np.mean([o["U_std"] for o in outs]), 3),
                     an.fmt(np.mean(spreads) / outs[0].get("T", 262.17) if spreads else float("nan"), 3),
                     an.fmt(np.mean([o["Z"] for o in outs]), 4), an.fmt(float(ref["Z"]) if ref else float("nan"), 4),
                     an.fmt(np.mean([o["big"] for o in outs]), 3)])
    header = ["model", "rho*", "replicas", "f_d MD", "f_d MC", "(MD - MC) / error", "K_n MD", "K_n MC",
              "<R>/sigma MD", "<R> MC", "bond lengths KS", "U/kT MD", "std U/kT MD", "std U/kT MC", "Z MD", "Z MC",
              "in clusters >= 3 per 1000 (MD)"]
    out_tables["compare"] = results.md_table(header, rows)
    return groups


# --- Task 2.5: kinetics pilots ---

KIN = [("events", "events", 0), ("reactive_dissociations", "reactive dissociations", 0),
       ("k_d_per_ns", "k_d (1/ns)", 3), ("k_d_cross_per_ns", "k_d all crossings (1/ns)", 3),
       ("k_a_sigma3_per_ns", "k_a (sigma^3/ns)", 3), ("dimer_lifetime_ns", "mean dimer lifetime (ns)", 3),
       ("K_kin_over_K_hard", "K_kin / K_hard", 3), ("tau_rate_ns", "tau_chem (ns)", 3),
       ("tau_r_ns", "tau_r of f_d (ns)", 3), ("recrossing", "recrossings", 3), ("kappa", "kappa vs TST", 3),
       ("transient_fraction", "transient fraction", 3)]
TRANSPORT = [("D_E", "D (m^2/s)", 3), ("eta_mPa_s", "eta (mPa s)", 3), ("eta_V_mPa_s", "eta_V (mPa s)", 3),
             ("lambda_W_m_K", "lambda (W/m K)", 3), ("lambda_R_fraction", "lambda_R / lambda", 3),
             ("drift_kT_per_ns", "drift (kT/ns)", 2), ("wall_s", "wall (s)", 3)]


def kinetics(camp, out_tables):
    man, done = completed(camp)
    tau_ps = c.tau_fs() / 1000.0
    groups = defaultdict(list)
    for run, meta in done.items():
        out = reacting.md_run(camp / run, meta, tst_per_ns=reacting.tst_per_ns(meta["spec"], tau_ps))
        out["ns"] = meta["ns"]
        groups[(meta["model"], meta["rho"])].append(out)
    rows, trows, db = [], [], []
    for (model, rho), outs in sorted(groups.items()):
        ns = sum(o["ns"] for o in outs)
        row, trow = [model, f"{rho:g}", an.fmt(ns, 3)], [model, f"{rho:g}"]
        rec = {"model": model, "rho": rho, "ns": ns, "replicas": len(outs)}
        kin_keys = {k for k, _, _ in KIN}
        for key, _label, digits in KIN + TRANSPORT:
            vals = [o.get(key, float("nan")) for o in outs]
            if key in ("events", "reactive_dissociations", "wall_s"):
                total = float(np.nansum(vals))
                cell = an.fmt(int(total), 1) if key != "wall_s" else an.fmt(total, 3)
                rec[key] = total
            else:
                m, e, _count = reacting.replica_stats(vals)
                cell = an.pm(m, e, digits)
                rec[key], rec[key + "_err"] = m, e
            (row if key in kin_keys else trow).append(cell)
        ce = reacting.chapman_enskog(1.0, rho, c.MASS_AMU, c.SIGMA_A, c.EPSILON_K)
        trow += [an.fmt(ce["D_CE_m2_s"], 3), an.fmt(ce["eta_CE_mPa_s"], 3), an.fmt(ce["lambda_CE_eucken_W_m_K"], 3)]
        rows.append(row)
        trows.append(trow)
        db.append(rec)
    out_tables["kinetics"] = results.md_table(["model", "rho*", "ns"] + [k[1] for k in KIN], rows)
    out_tables["transport-pilot"] = results.md_table(
        ["model", "rho*"] + [k[1] for k in TRANSPORT] + ["D CE", "eta CE", "lambda CE (Eucken)"], trows)
    if db:
        keys = list(db[0])
        an.write_csv(camp / "stage2_kinetics.csv", keys, [[r.get(k, "") for k in keys] for r in db])
    return groups


def plot_nve(camp, series):
    plt = an.maybe_pyplot()
    if plt is None or not series:
        return
    fig, ax = plt.subplots(figsize=(6, 4))
    for (model, integrator), by_dt in sorted(series.items()):
        pts = sorted((dt, e["energy_rms_kT"]) for dt, e in by_dt.items() if e)
        if pts:
            x, y = zip(*pts)
            ax.loglog(x, y, "o-" if integrator == "Lincs" else "s--", label=f"{model}, {integrator}")
    x = np.array([0.1, 0.8])
    ax.loglog(x, 1e-4 * (x / 0.1) ** 2, "k:", lw=0.8, label="dt^2")
    ax.set_xlabel("dt (fs)")
    ax.set_ylabel("RMS of the conserved energy (kT / molecule)")
    ax.legend(fontsize=6)
    fig.tight_layout()
    fig.savefig(camp / "nve_rms.png", dpi=150)
    print(f"{camp}/nve_rms.png")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("campaigns", nargs="+")
    ap.add_argument("--stage1", help="the Stage 1 campaign (compare)")
    ap.add_argument("--update-results", action="store_true")
    ap.add_argument("--plots", action="store_true")
    args = ap.parse_args()
    for camp in map(Path, args.campaigns):
        series = an.manifest(camp).get("series")
        tables = {}
        if series == "nve":
            s = nve(camp, tables)
            if args.plots:
                plot_nve(camp, s)
        elif series == "compare":
            if not args.stage1:
                sys.exit("compare needs --stage1")
            compare(camp, args.stage1, tables)
        elif series == "kinetics":
            kinetics(camp, tables)
        else:
            sys.exit(f"{camp}: unknown series {series!r}")
        for name, text in tables.items():
            print(f"\n### {name}\n\n{text}")
            if args.update_results:
                results.update(HERE / "RESULTS.md", name, text, camp)


if __name__ == "__main__":
    main()
