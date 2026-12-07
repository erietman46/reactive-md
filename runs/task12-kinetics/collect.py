#!/usr/bin/env python3
"""Task 12: reaction events, timescales and the matched-equilibrium families.

    python3 collect.py $RUNS_ROOT/task12-kinetics [--update-results] [--plots]

Per run, from the production tables of the clusters sampler (bond
indicator h_ij = 1[R_ij < R_c]; committed events by the stable states,
DimerCutoff = R_c and MonomerCutoff = 1.2 R_c, so rapid recrossings do not
count):

  f_d                 the mean dimer fraction (clusters);
  associations, dissociations and the rate constants k_d (1/ps) and k_a
                      (A^3/ps, L/mol/s), the mean committed dimer lifetime
                      and monomer wait (cluster_events);
  tau_r               int C_f(t) dt of the normalised dimer-fraction
                      autocorrelation (cluster_relaxation), whether C_f
                      decayed, and the run length in units of tau_r (>= 20
                      needed; the runs below are counted in the last column).

Per family member (model, density): mean +- standard error over the
replicas, and per family the spread of f_d (the matching) against the
spread of tau_r (the kinetics). For NO2 the Arrhenius fit of k_d over the
temperature series and its extrapolation to 300 K.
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


def last_row(path):
    rows = a.text_table(path)
    return rows[-1] if rows else None


def num(row, key):
    try:
        return float(row[key])
    except (KeyError, TypeError, ValueError):
        return float("nan")


def one(run_dir):
    ev = last_row(run_dir / "cluster_events.production.csv")
    if ev is None:
        return None
    rel = last_row(run_dir / "cluster_relaxation.production.csv") or {}
    cl = next((r for r in a.text_table(run_dir / "clusters.production.csv") if r.get("statistic") == "mean"), {})
    return {
        "fd": num(cl, "dimer_fraction"),
        "assoc": num(ev, "associations"), "dissoc": num(ev, "dissociations"),
        "kd": num(ev, "dissociation_rate_constant_per_ps"),
        "ka": num(ev, "association_rate_constant_A3_per_ps"),
        "ka_molar": num(ev, "association_rate_constant_L_per_mol_s"),
        "lifetime": num(ev, "mean_completed_lifetime_fs"), "wait": num(ev, "mean_monomer_wait_fs"),
        "tau_r": num(rel, "relaxation_time_fs"), "decayed": num(rel, "decayed"),
        "over": num(rel, "stage_over_relaxation_time"), "status": a.status(run_dir),
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("campaign")
    ap.add_argument("--update-results", action="store_true")
    ap.add_argument("--plots", action="store_true")
    args = ap.parse_args()
    camp = Path(args.campaign)
    groups = defaultdict(list)
    for run, meta in a.manifest(camp)["runs"].items():
        r = one(camp / run)
        if r is not None:
            groups[(meta["series"], meta["family"], meta["model"], meta["rho"], meta["temperature_K"])].append((meta, r))

    def ms(items, k, digits=3):
        return a.pm(*a.mean_sem([r[k] for _, r in items]), digits)

    rows = []
    family = defaultdict(list)
    for key, items in sorted(groups.items()):
        series, fam, model, rho, temp = key
        meta = items[0][0]
        short = sum(1 for _, r in items if not (r["over"] >= 20))
        rows.append([series, fam, model, meta.get("B_target") or "", rho, temp, len(items), ms(items, "fd", 4),
                     f"{sum(r['assoc'] for _, r in items):.0f} / {sum(r['dissoc'] for _, r in items):.0f}",
                     ms(items, "kd"), ms(items, "ka"), ms(items, "lifetime"), ms(items, "wait"), ms(items, "tau_r"),
                     a.fmt(min(r["over"] for _, r in items), 3), f"{short}" if short else ""])
        if series == "family":
            family[(fam, rho)].append((meta.get("B_target"), a.mean_sem([r["fd"] for _, r in items]),
                                       a.mean_sem([r["tau_r"] for _, r in items])))
    header = ["series", "family", "model", "B", "rho*", "T (K)", "runs", "f_d", "assoc / dissoc", "k_d (1/ps)",
              "k_a (A^3/ps)", "dimer lifetime (fs)", "monomer wait (fs)", "tau_r (fs)", "min run / tau_r",
              "runs < 20 tau_r"]
    a.write_csv(camp / "task12_kinetics.csv", header, rows)
    print(results.md_table(header, rows))

    fam_rows = []
    for (fam, rho), members in sorted(family.items()):
        fds = [m[1][0] for m in members if math.isfinite(m[1][0])]
        taus = [m[2][0] for m in members if math.isfinite(m[2][0]) and m[2][0] > 0]
        fam_rows.append([fam, rho, len(members), " / ".join(str(m[0]) for m in members),
                         " / ".join(a.fmt(m[1][0], 3) for m in members),
                         a.fmt(max(fds) - min(fds), 3) if fds else "n/a",
                         " / ".join(a.fmt(m[2][0], 3) for m in members),
                         a.fmt(max(taus) / min(taus), 3) if len(taus) > 1 else "n/a"])
    fam_header = ["family", "rho*", "members", "B", "f_d", "f_d spread", "tau_r (fs)", "tau_r max/min"]
    a.write_csv(camp / "task12_families.csv", fam_header, fam_rows)
    print("\n" + results.md_table(fam_header, fam_rows))

    # NO2: Arrhenius fit of k_d.
    arr_rows = []
    pts = [(k[4], a.mean_sem([r["kd"] for _, r in items])[0]) for k, items in groups.items() if k[0] == "no2-temperature"]
    pts = [(t, kd) for t, kd in sorted(pts) if kd > 0 and math.isfinite(kd)]
    if len(pts) >= 2:
        x = np.array([1 / t for t, _ in pts])
        y = np.log([kd for _, kd in pts])
        slope, intercept = np.polyfit(x, y, 1)
        ea = -slope * 8.314462618 / 1000
        kd300 = math.exp(intercept + slope / 300.0)
        arr_rows.append([len(pts), f"{ea:.2f}", f"{kd300:.3e}", f"{1 / kd300 / 1000:.3e}" if kd300 > 0 else "n/a"])
    arr_header = ["temperatures", "E_a of k_d (kJ/mol)", "k_d(300 K) (1/ps)", "dimer lifetime at 300 K (ns)"]
    print("\n" + results.md_table(arr_header, arr_rows))

    if args.plots:
        plot(camp, groups)
    if args.update_results:
        md = HERE / "RESULTS.md"
        results.update(md, "kinetics", results.md_table(header, rows), camp)
        results.update(md, "families", results.md_table(fam_header, fam_rows), camp)
        results.update(md, "arrhenius", results.md_table(arr_header, arr_rows) if arr_rows
                       else "Not enough NO2 temperatures with dissociations.", camp)


def plot(camp, groups):
    plt = a.maybe_pyplot()
    if plt is None:
        print("no matplotlib: no plots")
        return
    out = camp / "plots"
    out.mkdir(exist_ok=True)
    fig, ax = plt.subplots(figsize=(7, 5))
    for (series, fam, model, rho, temp), items in sorted(groups.items()):
        if series != "family":
            continue
        run = items[0][0]
        manifest = a.manifest(camp)["runs"]
        name = next(k for k, v in manifest.items() if v["model"] == model and v["rho"] == rho and v["seed"] == run["seed"])
        t = a.table(camp / name / "cluster_fraction_correlation.production.csv")
        if t is not None and len(t["time_fs"]):
            ax.semilogx(t["time_fs"], t["dimer_fraction_correlation"], label=f"{model} rho*={rho:g}")
    ax.set_xlabel("t (fs)")
    ax.set_ylabel("C_f(t)")
    ax.legend(fontsize=6)
    fig.tight_layout()
    fig.savefig(out / "dimer_fraction_correlation.png", dpi=130)
    print(f"plots in {out}")


if __name__ == "__main__":
    main()
