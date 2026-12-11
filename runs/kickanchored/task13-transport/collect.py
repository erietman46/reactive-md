#!/usr/bin/env python3
"""Task 13: diffusion, thermal conductivity and viscosity.

    python3 collect.py $RUNS_ROOT/task13-transport [--msd 20000 200000]
    python3 collect.py $RUNS_ROOT/task13-toys ...     (the toy-table map)
        [--vacf 5000 20000] [--helfand 2000 20000] [--heat 2000 20000]
        [--species 1000 10000] [--update-results] [--plots]

Per run (windows in fs; look at the plots before trusting them):

  D_E       slope / 6 of the MSD of the unwrapped centres of mass over --msd
  D_GK      plateau of the running VACF integral over --vacf
  Onsager   slope / 6 of the single-component Onsager MSD (the COM
            displacement) over --msd: zero within noise (momentum conserved)
  eta       Einstein-Helfand slope of the molecular pressure tensor over --helfand
  lambda    Einstein-Helfand slope of the molecular heat current over --heat
  D_mono, D_dimer
            the stable-state gated monomer and dimer MSD slopes / 6 over
            --species (the tail is biased towards long-lived members)
  f_d, tau_r, T, p   from clusters, cluster_relaxation and the samples.

Per point, mean +- standard error over the replicas; reduced units with
sigma = 3.727 A, epsilon/k_B = 262.17 K, m = 46.0055 u. The size series
adds the Yeh-Hummer correction D_inf = D + 2.837297 k_B T / (6 pi eta L)
and the extrapolation of D against 1/L. The toys series gives the
transport map of the toy table (task13_toys.csv: D, B, rho*, f_d, tau_r*,
D*, eta*, lambda* in reduced units; --plots draws them over D and B).
"""

import argparse
import math
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
import analysis as a  # noqa: E402
import results  # noqa: E402

import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent
XI = 2.837297
A2_PER_FS = 1e-5  # m^2/s


def first(t, prefix):
    return next((k for k in t if k.startswith(prefix)), None) if t is not None else None


def one(run_dir, args):
    s = a.table(run_dir / "samples.production.csv")
    if s is None or len(s["cycle"]) < 2:
        return None
    out = {"T": float(np.mean(s["temperature_box1_K"])), "p_bar": float(np.mean(s["pressure_box1_Pa"])) / 1e5}
    d = a.table(run_dir / "diffusion.production.csv")
    if d is not None and len(d["time_fs"]) > 2:
        out["D_E"] = a.linear_fit(d["time_fs"], d[first(d, "msd_")], *args.msd)[0] / 6 * A2_PER_FS
        out["onsager"] = a.linear_fit(d["time_fs"], d[first(d, "onsager_")], *args.msd)[0] / 6 * A2_PER_FS
        out["msd"] = (d["time_fs"], d[first(d, "msd_")])
    v = a.table(run_dir / "velocity_autocorrelation.production.csv")
    if v is not None and len(v["time_fs"]) > 2:
        col = first(v, "diffusion_")
        out["D_GK"] = a.plateau(v[col], v["time_fs"], *args.vacf) * A2_PER_FS
        out["vacf"] = (v["time_fs"], v[col] * A2_PER_FS)
    h = a.table(run_dir / "viscosity.production.csv")
    if h is not None and len(h["time_fs"]) > 2:
        out["eta"] = a.linear_fit(h["time_fs"], h["einstein_mPa_s_fs"], *args.helfand)[0] * 1e-3  # Pa s
    q = a.table(run_dir / "thermal_conductivity.production.csv")
    if q is not None and len(q["time_fs"]) > 2:
        out["lambda"] = a.linear_fit(q["time_fs"], q["einstein_W_per_m_K_fs"], *args.heat)[0]
    cd = a.table(run_dir / "cluster_diffusion.production.csv")
    if cd is not None and len(cd["time_fs"]) > 2:
        for sp in ("monomer", "dimer"):
            out[f"D_{sp}"] = a.linear_fit(cd["time_fs"], cd[f"stable_msd_{sp}_A2"], *args.species)[0] / 6 * A2_PER_FS
    cl = next((r for r in a.text_table(run_dir / "clusters.production.csv") if r.get("statistic") == "mean"), {})
    out["fd"] = float(cl.get("dimer_fraction", "nan"))
    rel = a.text_table(run_dir / "cluster_relaxation.production.csv")
    out["tau_r"] = float(rel[-1]["relaxation_time_fs"]) if rel else float("nan")
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("campaign")
    ap.add_argument("--msd", type=float, nargs=2, default=[20000.0, 200000.0])
    ap.add_argument("--vacf", type=float, nargs=2, default=[5000.0, 20000.0])
    ap.add_argument("--helfand", type=float, nargs=2, default=[2000.0, 20000.0])
    ap.add_argument("--heat", type=float, nargs=2, default=[2000.0, 20000.0])
    ap.add_argument("--species", type=float, nargs=2, default=[1000.0, 10000.0])
    ap.add_argument("--update-results", action="store_true")
    ap.add_argument("--plots", action="store_true")
    args = ap.parse_args()
    camp = Path(args.campaign)
    toy_map = camp.name.startswith("task13-toys")
    groups = defaultdict(list)
    for run, meta in a.manifest(camp)["runs"].items():
        r = one(camp / run, args)
        if r is not None:
            groups[(meta["series"], meta["model"], meta["rho"], meta["n"], meta["temperature_K"])].append((meta, r))

    def ms(items, k, scale=1.0):
        m, e = a.mean_sem([r.get(k, float("nan")) for _, r in items])
        return m * scale, e * scale

    rows, fam_rows, sp_rows, toy_rows, size_pts = [], [], [], [], defaultdict(list)
    for key, items in sorted(groups.items()):
        series, model, rho, n, temp = key
        meta = items[0][0]
        de, dgk, eta, lam = ms(items, "D_E"), ms(items, "D_GK"), ms(items, "eta"), ms(items, "lambda")
        rows.append([series, model, rho, n, temp, len(items), a.pm(*ms(items, "T"), 4), a.pm(*ms(items, "p_bar"), 4),
                     a.pm(*ms(items, "fd"), 3), a.pm(*ms(items, "tau_r"), 3),
                     a.pm(*ms(items, "D_E", 1e9), 4), a.pm(*ms(items, "D_GK", 1e9), 4),
                     a.fmt(ms(items, "onsager")[0] / de[0], 2) if de[0] else "n/a",
                     a.pm(*ms(items, "eta", 1e3), 4), a.pm(*ms(items, "lambda", 1e3), 4)])
        if series == "family":
            fam_rows.append([model, meta.get("B_target") or "", rho, len(items), a.pm(*ms(items, "fd"), 3),
                             a.pm(*ms(items, "tau_r", 1 / a.tau_fs()), 3),
                             a.pm(*ms(items, "D_E", a.D_STAR_PER_M2_S), 3),
                             a.pm(*ms(items, "eta", a.ETA_STAR_PER_PA_S), 3),
                             a.pm(*ms(items, "lambda", a.LAMBDA_STAR_PER_W_M_K), 3)])
        if series == "toys":
            toy_rows.append([meta.get("D"), meta.get("B"), rho, len(items), a.pm(*ms(items, "fd"), 3),
                             a.pm(*ms(items, "tau_r", 1 / a.tau_fs()), 3),
                             a.pm(*ms(items, "D_E", a.D_STAR_PER_M2_S), 3),
                             a.pm(*ms(items, "eta", a.ETA_STAR_PER_PA_S), 3),
                             a.pm(*ms(items, "lambda", a.LAMBDA_STAR_PER_W_M_K), 3)])
        sp_rows.append([series, model, rho, n, temp, a.pm(*ms(items, "D_monomer", 1e9), 4),
                        a.pm(*ms(items, "D_dimer", 1e9), 4), a.pm(*ms(items, "D_E", 1e9), 4)])
        if series in ("size", "density") and rho == 0.4:
            edge = (n / rho) ** (1 / 3) * a.SIGMA_A * 1e-10
            yh = XI * a.KB * temp / (6 * math.pi * eta[0] * edge) if eta[0] > 0 else float("nan")
            size_pts[(model, temp)].append((n, edge, de, eta, yh))

    header = ["series", "model", "rho*", "N", "T set (K)", "runs", "T (K)", "p (bar)", "f_d", "tau_r (fs)",
              "D Einstein (1e-9 m^2/s)", "D VACF (1e-9 m^2/s)", "Onsager / D", "eta (mPa s)", "lambda (mW/m/K)"]
    fam_header = ["model", "B", "rho*", "runs", "f_d", "tau_r*", "D*", "eta*", "lambda*"]
    toy_header = ["D", "B", "rho*", "runs", "f_d", "tau_r*", "D*", "eta*", "lambda*"]
    toy_rows.sort(key=lambda r: (r[2], r[0] or 0, r[1] or 0))
    sp_header = ["series", "model", "rho*", "N", "T set (K)", "D monomer (1e-9 m^2/s)", "D dimer (1e-9 m^2/s)",
                 "D all (1e-9 m^2/s)"]
    size_rows = []
    for (model, temp), pts in sorted(size_pts.items()):
        pts.sort()
        for n, edge, de, eta, yh in pts:
            size_rows.append([model, temp, n, f"{edge * 1e10:.2f}", a.pm(de[0] * 1e9, de[1] * 1e9, 4),
                              a.fmt(yh * 1e9, 4), a.fmt((de[0] + yh) * 1e9, 4), ""])
        good = [(1 / e, d[0]) for _, e, d, _, _ in pts if math.isfinite(d[0])]
        if len(good) >= 2:
            slope, icept = np.polyfit([x for x, _ in good], [y for _, y in good], 1)
            size_rows.append([model, temp, "inf (fit in 1/L)", "", "", "", "", a.fmt(icept * 1e9, 4)])
    size_header = ["model", "T (K)", "N", "L (A)", "D (1e-9 m^2/s)", "Yeh-Hummer term", "D + YH",
                   "D extrapolated"]

    for name, h, r in (("transport", header, rows), ("family", fam_header, fam_rows),
                       ("species", sp_header, sp_rows), ("size", size_header, size_rows),
                       ("toys", toy_header, toy_rows)):
        if name == "toys" and not r:
            continue
        a.write_csv(camp / f"task13_{name}.csv", h, r)
        print(f"\n## {name}\n" + results.md_table(h, r))
        # The toy-table campaign writes its map only.
        if args.update_results and (name == "toys" or not toy_map):
            results.update(HERE / "RESULTS.md", name, results.md_table(h, r), camp)
    if args.update_results and not toy_map:
        results.update(HERE / "RESULTS.md", "windows",
                       f"MSD {args.msd[0]:g}-{args.msd[1]:g} fs, VACF plateau {args.vacf[0]:g}-{args.vacf[1]:g} fs, "
                       f"Helfand eta {args.helfand[0]:g}-{args.helfand[1]:g} fs, lambda {args.heat[0]:g}-{args.heat[1]:g} fs, "
                       f"species {args.species[0]:g}-{args.species[1]:g} fs.", camp)
    if args.plots:
        plot(camp, groups)
        if toy_rows:
            plot_toys(camp, groups)


def plot_toys(camp, groups):
    """The transport coefficients of the toys over the (D, B) table, one
    panel per coefficient and density."""
    plt = a.maybe_pyplot()
    if plt is None:
        return
    out = camp / "plots"
    out.mkdir(exist_ok=True)
    scales = {"D_E": a.D_STAR_PER_M2_S, "eta": a.ETA_STAR_PER_PA_S, "lambda": a.LAMBDA_STAR_PER_W_M_K,
              "tau_r": 1 / a.tau_fs()}
    densities = sorted({k[2] for k in groups if k[0] == "toys"})
    for rho in densities:
        fig, axes = plt.subplots(1, len(scales), figsize=(4.5 * len(scales), 4))
        for ax, (key, scale) in zip(axes, scales.items()):
            pts = [(items[0][0]["D"], items[0][0]["B"],
                    a.mean_sem([r.get(key, float("nan")) for _, r in items])[0] * scale)
                   for k, items in groups.items() if k[0] == "toys" and k[2] == rho]
            if not pts:
                continue
            sc = ax.scatter([p[0] for p in pts], [p[1] for p in pts], c=[p[2] for p in pts], s=60, marker="s")
            fig.colorbar(sc, ax=ax)
            ax.set_xlabel("D (k_B T*)")
            ax.set_ylabel("B (k_B T*)")
            ax.set_title(f"{key}* at rho* = {rho:g}")
        fig.tight_layout()
        fig.savefig(out / f"toys_rho{rho:g}.png", dpi=130)
    print(f"toy maps in {out}")


def plot(camp, groups):
    plt = a.maybe_pyplot()
    if plt is None:
        print("no matplotlib: no plots")
        return
    out = camp / "plots"
    out.mkdir(exist_ok=True)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))
    for (series, model, rho, n, temp), items in sorted(groups.items()):
        if series not in ("family", "density"):
            continue
        r = items[0][1]
        label = f"{model} rho*={rho:g}"
        if "msd" in r:
            t, msd = r["msd"]
            ok = t > 0
            ax1.loglog(t[ok], msd[ok] / (6 * t[ok]) * A2_PER_FS, label=label)
        if "vacf" in r:
            ax2.semilogx(r["vacf"][0][1:], r["vacf"][1][1:], label=label)
    ax1.set_xlabel("t (fs)")
    ax1.set_ylabel("MSD / 6t (m^2/s)")
    ax2.set_xlabel("t (fs)")
    ax2.set_ylabel("running VACF integral D(t) (m^2/s)")
    ax2.legend(fontsize=5)
    fig.tight_layout()
    fig.savefig(out / "diffusion.png", dpi=130)
    print(f"plots in {out}")


if __name__ == "__main__":
    main()
