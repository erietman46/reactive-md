#!/usr/bin/env python3
"""Task 8: the equilibrium constant, the cluster populations and trimers.

    python3 collect.py $RUNS_ROOT/task08-equilibrium [--update-results] [--plots]

From the production `clusters` table of every run (the mean counts of
clusters of 1, 2, 3, 4, 5+ molecules with R < R_c):

    f_d = 2 <N_D> / N,  K_n = <N_D> V / <N_M>^2 (sigma^3, the ratio of the
    mean concentrations), K_p = K_n p0 / (k_B T) with p0 = 1 bar,

averaged over the seeds (mean +- standard error). The van 't Hoff enthalpy
Delta H = k_B T^2 d ln K_p / dT (a quadratic fit of ln K_p in 1/T, per mole),
Delta C_p from its derivative. NO2 is compared with JANAF and with the MC
table of the model description (reference.json); a toy with the K of the
generator (toy_observables.json, at its design temperature T* = 1; the
toy-table series does this for every toy of the table). Trimers: the clusters of 3 or more and, from the patch
contacts, how many of their bonds are chemical (anchors in the bonded
basin). Writes task08_*.csv to the campaign directory.
"""

import argparse
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "lib"))
import analysis as a  # noqa: E402
import results  # noqa: E402
from common import SIGMA_A  # noqa: E402

import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent
P0 = 1e5
R_GAS = 8.314462618


def ln_kp(kn_sigma3, temperature):
    return math.log(kn_sigma3 * (SIGMA_A * 1e-10) ** 3 * P0 / (a.KB * temperature)) if kn_sigma3 > 0 else float("nan")


def clusters(run_dir, meta):
    rows = a.text_table(run_dir / "clusters.production.csv")
    mean = next((r for r in rows if r.get("statistic") == "mean"), None)
    if mean is None:
        return None
    f = {k: float(v) for k, v in mean.items() if k not in ("statistic",)}
    n = meta["n"]
    volume = n / meta["rho"]  # sigma^3
    nm, nd = f["clusters_of_1"], f["clusters_of_2"]
    big = sum(v for k, v in f.items() if k.startswith("clusters_of_") and k not in ("clusters_of_1", "clusters_of_2"))
    kn = nd * volume / nm ** 2 if nm > 0 else float("nan")
    out = {"fd": 2 * nd / n, "nm": nm, "nd": nd, "n3": f.get("clusters_of_3", float("nan")), "n3plus": big, "kn": kn,
           "lnkp": ln_kp(kn, meta["temperature_K"]) if math.isfinite(kn) else float("nan"),
           "bond_A": f.get("mean_bond_length_A", float("nan"))}
    chem = a.text_table(run_dir / "cluster_chemical_bonds.production.csv")
    if chem:
        out["chemical"] = chem
    return out


def combine(values):
    return a.mean_sem([v for v in values if v is not None and math.isfinite(v)])


def vant_hoff(temps, lnk):
    """Delta H (kJ/mol) and Delta Cp (J/mol/K) at each T from a quadratic
    fit of ln K_p in 1/T: d ln K / d(1/T) = -Delta H / R."""
    x = 1.0 / np.asarray(temps)
    y = np.asarray(lnk)
    ok = np.isfinite(y)
    if np.count_nonzero(ok) < 3:
        return [float("nan")] * len(temps), [float("nan")] * len(temps)
    p = np.polyfit(x[ok], y[ok], 2)
    dh = -R_GAS * (2 * p[0] * x + p[1])  # J/mol
    # dDeltaH/dT = -R * 2 p0 * dx/dT = 2 R p0 / T^2
    dcp = 2 * R_GAS * p[0] * x ** 2
    return list(dh / 1000.0), list(dcp)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("campaign")
    ap.add_argument("--update-results", action="store_true")
    ap.add_argument("--plots", action="store_true")
    args = ap.parse_args()
    camp = Path(args.campaign)
    m = a.manifest(camp)
    sibling_name = "task08-md-from-mc" + ("-pilot" if camp.name.endswith("-pilot") else "")
    sibling = camp.parent / sibling_name
    if (sibling / "manifest.json").exists():
        for run, meta in a.manifest(sibling)["runs"].items():
            m["runs"][f"../{sibling_name}/{run}"] = meta
    ref = json.loads((HERE / "reference.json").read_text())
    groups = defaultdict(list)
    missing = 0
    for run, meta in m["runs"].items():
        meta = dict(meta, run=run)
        r = clusters(camp / run, meta)
        if r is None:
            missing += 1
            continue
        key = (meta["series"], meta["model"], meta.get("method", "mc"), meta["rho"], meta["temperature_K"],
               meta.get("rc_sigma"))
        groups[key].append((meta, r))
    if missing:
        print(f"{missing} runs without a clusters table (not run, or not finished)")

    def agg(items, k):
        return combine([r[k] for _, r in items])

    # 1. Dilute: K_n, ln K_p, Delta H against the references.
    janaf = {row[0]: row for row in ref["no2_janaf"]["rows"]}
    mcref = {row[0]: row for row in ref["no2_mc"]["rows"]}
    dilute_rows, by_model = [], defaultdict(list)
    for key, items in sorted(groups.items()):
        series, model, _, rho, temp, _ = key
        if series != "dilute":
            continue
        lnkp, lnkp_e = agg(items, "lnkp")
        kn, kn_e = agg(items, "kn")
        by_model[model].append((temp, lnkp, lnkp_e, kn, kn_e, items))
    for model, pts in by_model.items():
        pts.sort()
        dh, dcp = vant_hoff([p[0] for p in pts], [p[1] for p in pts])
        for (temp, lnkp, lnkp_e, kn, kn_e, items), h, cp in zip(pts, dh, dcp):
            meta0 = items[0][0]
            fd, fd_e = agg(items, "fd")
            nm, _ = agg(items, "nm")
            nd, _ = agg(items, "nd")
            n3, _ = agg(items, "n3plus")
            bond, _ = agg(items, "bond_A")
            if model == "no2":
                j = janaf.get(temp)
                mc = mcref.get(temp)
                refs = (f"{j[1]:.3f}" if j else "", f"{mc[3]:.3f}" if mc else "", f"{j[4]:.2f}" if j else "")
            else:
                obs = meta0.get("observables", {})
                design = abs(temp - 262.17) < 1e-6
                refs = (f"K = {obs.get('K', float('nan')):.4g} (generator)" if design else "", "", "")
            dilute_rows.append([model, temp, len(items), a.pm(nm, None), a.pm(nd, None), a.pm(fd, fd_e),
                                a.pm(kn, kn_e, 4), a.pm(lnkp, lnkp_e, 4), refs[0], refs[1], f"{h:.2f}", refs[2],
                                f"{cp:.1f}", a.pm(n3, None), f"{bond:.4f}"])
    dilute_header = ["model", "T (K)", "seeds", "<N_M>", "<N_D>", "f_d", "K_n (sigma^3)", "ln K_p",
                     "ln K_p JANAF / toy ref", "ln K_p MC (note)", "dH (kJ/mol)", "dH model (note)",
                     "dCp (J/mol/K)", "clusters >= 3", "<R>_b (A)"]
    a.write_csv(camp / "task08_dilute.csv", dilute_header, dilute_rows)

    # 2. Finite densities: MC against MD.
    dens = defaultdict(dict)
    for key, items in groups.items():
        series, model, method, rho, temp, _ = key
        if series == "density":
            dens[(model, rho, temp)][method] = items
    density_rows = []
    for (model, rho, temp), by_method in sorted(dens.items()):
        line = [model, rho, temp]
        vals = {}
        for method in ("mc", "md", "md-from-mc"):
            items = by_method.get(method, [])
            fd, fd_e = agg(items, "fd") if items else (float("nan"), float("nan"))
            n3, n3_e = agg(items, "n3plus") if items else (float("nan"), float("nan"))
            vals[method] = (fd, fd_e)
            line += [a.pm(fd, fd_e), a.pm(n3, n3_e)]
        (f1, e1), (f2, e2) = vals["mc"], vals["md-from-mc"]
        z = (f1 - f2) / math.hypot(e1, e2) if all(map(math.isfinite, (f1, f2, e1, e2))) and math.hypot(e1, e2) > 0 else float("nan")
        bond = combine([r["bond_A"] for items in by_method.values() for _, r in items])[0]
        line += [f"{z:.2f}", f"{bond:.4f}"]
        density_rows.append(line)
    density_header = ["model", "rho*", "T (K)", "f_d MC", "clusters>=3 MC", "f_d MD", "clusters>=3 MD",
                      "f_d MD from MC", "clusters>=3 MD from MC", "z (MC - MD from MC)", "<R>_b (A)"]
    a.write_csv(camp / "task08_density.csv", density_header, density_rows)

    # 3. Trimers: chemical bonds per cluster of 3+ (patch contacts).
    trimer_rows = []
    for key, items in sorted(groups.items()):
        series, model, method, rho, temp, rc = key
        tot = defaultdict(float)
        for _, r in items:
            for row in r.get("chemical", []):
                if row.get("cluster_size") in ("3", "3.000000"):
                    for k, v in row.items():
                        if k != "cluster_size":
                            tot[k] += float(v)
        if tot:
            trimer_rows.append([series, model, method, rho, temp] + [f"{tot[k]:.0f}" for k in sorted(tot)])
            trimer_header_tail = sorted(tot)
    if trimer_rows:
        a.write_csv(camp / "task08_trimers.csv", ["series", "model", "method", "rho*", "T (K)"] + trimer_header_tail,
                    trimer_rows)

    # 4. Every toy of the table against the generator's K.
    toy_rows = []
    for key, items in sorted(groups.items(), key=lambda kv: (kv[1][0][0].get("D") or 0, kv[1][0][0].get("B") or 0)):
        series, model, _, rho, temp, _ = key
        if series != "toy-table":
            continue
        meta0 = items[0][0]
        kn, kn_e = agg(items, "kn")
        fd, fd_e = agg(items, "fd")
        want = float(meta0.get("observables", {}).get("K", float("nan")))
        z = (kn - want) / kn_e if kn_e and math.isfinite(kn_e) and kn_e > 0 else float("nan")
        toy_rows.append([model, meta0.get("D"), meta0.get("B"), len(items), a.pm(fd, fd_e), a.pm(kn, kn_e, 4),
                         f"{want:.4g}", f"{z:.2f}"])
    toy_header = ["model", "D", "B", "seeds", "f_d", "K_n MC (sigma^3)", "K generator", "z"]
    if toy_rows:
        a.write_csv(camp / "task08_toy_table.csv", toy_header, toy_rows)

    # 5. The bond criterion.
    rc_rows = []
    for key, items in sorted(groups.items()):
        series, model, _, rho, temp, rc = key
        if series == "rc":
            fd, fd_e = agg(items, "fd")
            lnkp, lnkp_e = agg(items, "lnkp")
            rc_rows.append([model, rc, temp, a.pm(fd, fd_e), a.pm(lnkp, lnkp_e, 4)])
    rc_header = ["model", "R_c (sigma)", "T (K)", "f_d", "ln K_p"]
    a.write_csv(camp / "task08_rc.csv", rc_header, rc_rows)

    for title, header, rows in (("dilute", dilute_header, dilute_rows), ("density", density_header, density_rows),
                                ("toy table", toy_header, toy_rows), ("rc", rc_header, rc_rows)):
        print(f"\n## {title}\n" + results.md_table(header, rows))
    if args.plots:
        plot(camp, groups)
    if args.update_results:
        md = HERE / "RESULTS.md"
        results.update(md, "dilute", results.md_table(dilute_header, dilute_rows), camp)
        results.update(md, "density", results.md_table(density_header, density_rows), camp)
        trimer_text = (results.md_table(["series", "model", "method", "rho*", "T (K)"] + trimer_header_tail, trimer_rows)
                       if trimer_rows else "No cluster of 3 or more molecules was sampled.")
        results.update(md, "trimers", trimer_text, camp)
        results.update(md, "rc", results.md_table(rc_header, rc_rows), camp)
        if toy_rows:
            results.update(md, "toy-table", results.md_table(toy_header, toy_rows), camp)


def plot(camp, groups):
    plt = a.maybe_pyplot()
    if plt is None:
        print("no matplotlib: no plots")
        return
    out = camp / "plots"
    out.mkdir(exist_ok=True)
    # The bond-length distributions of the first seed of every group.
    fig, ax = plt.subplots(figsize=(7, 5))
    for key, items in sorted(groups.items()):
        meta = items[0][0]
        series, model, method, rho, temp, rc = key
        if series == "rc":
            continue
        run_dir = camp / meta["run"]
        t = a.table(run_dir / "cluster_bond_lengths.production.csv")
        if t is not None and len(t["r_A"]):
            ax.plot(t["r_A"], t["probability_density_per_A"], label=f"{model} {method} rho*={rho:g} T={temp:g}")
    ax.set_xlabel("R (A)")
    ax.set_ylabel("p(R) of the bonds (1/A)")
    ax.legend(fontsize=5)
    fig.tight_layout()
    fig.savefig(out / "bond_lengths.png", dpi=130)
    print(f"plots in {out}")


if __name__ == "__main__":
    main()
