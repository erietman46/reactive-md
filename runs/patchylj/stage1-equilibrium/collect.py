#!/usr/bin/env python3
"""Collect Stage 1 (Tasks 1.3 and 1.4): the equilibrium of the constant-K
family from the Monte Carlo runs of make_inputs.py.

Per run: the dimer fraction f_d (block averages of the samples), K_n =
f_d / (2 rho (1 - f_d)^2), the compressibility factor Z = P / (rho k_B T),
the potential energy, the clusters of three or more (and how many of their
bonds are patch bonds), the mean bond length, the bond-length distribution
(the PMF of the bonded well), g(R) and the homogeneity test of the
trajectory frames. Per model and density: the replica means and standard
errors, against

- K of the model (the PMF quadrature of scripts/patchylj_model.py) and
  f_d of the ideal associating gas with that K;
- Z = 1 - f_d / 2 of the ideal associating gas;
- <R> and the PMF w(R) of the quadrature in the bonded well.

K_n(rho) is fitted by K_0 + K_1 rho per model: K_0 is the sampled K of the
model, which must agree with the quadrature (Task 1.3); K_1 is the
non-ideality of the dilute gas (Task 1.4).

    python3 collect.py RUNS_ROOT/patchylj/stage1-equilibrium [--update-results] [--plots]
"""

import argparse
import math
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "lib"))
import analysis as an  # noqa: E402
import common as c  # noqa: E402
import results  # noqa: E402
import structure as st  # noqa: E402

plm = c.plm
KB = 1.380649e-23


def ideal_fraction(k, rho):
    """f_d of the ideal associating gas: f / (1 - f)^2 = 2 K rho."""
    a = 2.0 * k * rho
    return (2.0 * a + 1.0 - math.sqrt(4.0 * a + 1.0)) / (2.0 * a) if a > 0 else 0.0


def k_n(f, rho):
    return f / (2.0 * rho * (1.0 - f) ** 2)


def quadrature(model):
    """The PMF of the model on the bonded well: R / sigma, w / kT, and the
    normalized density of R (R^2 e^-w on R < r_bar)."""
    p, tail = model["patch"], plm.model_tail(model)
    r_bar = model["observables"]["r_bar"]
    r = np.linspace(0.45, r_bar, 2001)
    w = plm.pmf(r, p, 1.0, tail)
    dens = r * r * np.exp(-(w - w.min()))
    dens /= np.trapezoid(dens, r)
    return r, w, dens


def b2_rest(model):
    """The second virial coefficient of the pairs that are not dimers (sigma^3):
    B_2 = -K + B_rest, with B_rest = 2 pi r_bar^3 / 3 - 2 pi int_{r_bar}^{r_c}
    (e^{-w/kT} - 1) r^2 dr from the PMF; to first order in rho, Z = 1 - f_d / 2
    + B_rest rho_species of the ideal associating gas with this correction."""
    p, tail, ob = model["patch"], plm.model_tail(model), model["observables"]
    r = np.linspace(ob["r_bar"], plm.CUTOFF_SIGMA, 20001)
    w = plm.pmf(r, p, 1.0, tail)
    return 2 * math.pi * ob["r_bar"] ** 3 / 3 - 2 * math.pi * float(np.trapezoid((np.exp(-w) - 1) * r * r, r))


def run_numbers(run_dir, meta):
    """The numbers of one completed run, or None."""
    s = an.table(run_dir / "samples.production.csv")
    if s is None or len(s["cycle"]) < 10:
        return None
    rho, n, t = meta["rho"], meta["n"], meta["temperature_K"]
    f, f_err = an.block_average(s["dimer_fraction_box1"])
    rho_si = rho / (c.SIGMA_A * 1e-10) ** 3
    z, z_err = an.block_average(s["pressure_box1_Pa"] / (rho_si * KB * t))
    u, _ = an.block_average(s["potential_energy_per_particle_box1_K"] / t)
    cl = {row["statistic"]: row for row in an.text_table(run_dir / "clusters.production.csv")}["mean"]
    big = 3 * float(cl["clusters_of_3"]) + 4 * float(cl["clusters_of_4"])
    big_bonds = sum(int(row["bonds"]) for row in an.text_table(run_dir / "cluster_contacts.production.csv")
                    if int(row["cluster_size"]) >= 3)
    chemical_big = sum(int(row["bonds"]) for row in an.text_table(run_dir / "cluster_contacts.production.csv")
                       if int(row["cluster_size"]) >= 3 and row["contact"] == "chemical")
    bl = an.table(run_dir / "cluster_bond_lengths.production.csv")
    frames = st.production_frames(run_dir)
    h, _ = st.homogeneity(frames) if frames else ({}, [])
    g = st.g_of_r(frames) if frames else None
    return {
        "f": f, "f_err": f_err, "K": k_n(f, rho), "Z": z, "Z_err": z_err, "U": u,
        # molecules in clusters of 3 or more per 1000 (5 or more counted as 5)
        "big_per_1000": 1000.0 * (big + 5 * float(cl["clusters_of_5_or_more"])) / n,
        "overbonded": float(cl["overbonded_molecules"]) / n,
        "big_bonds": big_bonds, "big_chemical": chemical_big,
        "R": float(cl["mean_bond_length_A"]) / c.SIGMA_A,
        "bond_r": None if bl is None else bl["r_A"] / c.SIGMA_A,
        "bond_count": None if bl is None else bl["bonds"],
        "S_k1": h.get("S_k1", float("nan")), "dispersion": h.get("dispersion", float("nan")),
        "largest_group": h.get("largest_group", float("nan")),
        "homogeneous": st.is_homogeneous(h), "g": g,
    }


def fit_k(rhos, ks, errs):
    """K_n = K_0 + K_1 rho by weighted least squares: (K_0, its error, K_1)."""
    rhos, ks = np.asarray(rhos), np.asarray(ks)
    errs = np.asarray([e if np.isfinite(e) and e > 0 else np.nan for e in errs])
    w = 1.0 / np.where(np.isfinite(errs), errs, np.nanmax(errs) if np.isfinite(errs).any() else 1.0) ** 2
    if len(rhos) < 2:
        return float(ks[0]), float("nan"), float("nan")
    a = np.vstack([np.ones_like(rhos), rhos]).T
    cov = np.linalg.inv(a.T @ (w[:, None] * a))
    k0, k1 = cov @ (a.T @ (w * ks))
    return float(k0), float(math.sqrt(cov[0, 0])), float(k1)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("campaign")
    ap.add_argument("--update-results", action="store_true", help="write the tables into RESULTS.md")
    ap.add_argument("--plots", action="store_true", help="K_n(rho), bond-length PMFs and g(R) into the campaign")
    args = ap.parse_args()
    camp = Path(args.campaign)
    man = an.manifest(camp)
    groups = defaultdict(list)
    models = {}
    missing = 0
    for run, meta in man["runs"].items():
        if an.status(camp / run) != "completed":
            missing += 1
            continue
        out = run_numbers(camp / run, meta)
        if out is None:
            missing += 1
            continue
        groups[(meta["model"], meta["rho"])].append(out)
        if meta["model"] not in models:
            models[meta["model"]] = c.load_model(meta.get("spec", meta["model"]))
    if missing:
        print(f"{missing} of {len(man['runs'])} runs not completed: left out")

    rows, csv_rows, fits = [], [], []
    by_model = defaultdict(list)
    for (name, rho), outs in sorted(groups.items(), key=lambda kv: (kv[0][0], kv[0][1])):
        model = models[name]
        k_quad = model["observables"]["K"]
        f, f_e = an.mean_sem([o["f"] for o in outs])
        if len(outs) == 1:
            f_e = outs[0]["f_err"]
        k, k_e = k_n(f, rho), f_e * (1 + f) / (2 * rho * (1 - f) ** 3)
        z, z_e = an.mean_sem([o["Z"] for o in outs])
        f_id = ideal_fraction(k_quad, rho)
        z_b2 = 1 - f_id / 2 + b2_rest(model) * rho * (1 - f_id / 2)
        r_quad, _, dens = quadrature(model)
        r_mean_quad = float(np.trapezoid(r_quad * dens, r_quad))
        r_mc = an.mean_sem([o["R"] for o in outs])[0]
        big = an.mean_sem([o["big_per_1000"] for o in outs])[0]
        chem = sum(o["big_chemical"] for o in outs)
        bonds = sum(o["big_bonds"] for o in outs)
        s_k1 = an.mean_sem([o["S_k1"] for o in outs])[0]
        disp = an.mean_sem([o["dispersion"] for o in outs])[0]
        hom = [o["homogeneous"] for o in outs]
        hom_text = "yes" if all(hom) else ("no" if not any(h for h in hom if h is not None) else "mixed")
        by_model[name].append((rho, k, k_e))
        rows.append([name, f"{rho:g}", str(len(outs)), an.pm(f, f_e), an.fmt(f_id, 4), an.pm(k, k_e),
                     an.fmt(k / k_quad, 4), an.pm(z, z_e), an.fmt(1 - f_id / 2, 4), an.fmt(z_b2, 4), an.fmt(r_mc, 4),
                     an.fmt(r_mean_quad, 4), an.fmt(big, 3), f"{chem}/{bonds}", an.fmt(s_k1, 3), an.fmt(disp, 3),
                     hom_text])
        csv_rows.append([name, model["DW"], rho, len(outs), f, f_e, f_id, k, k_e, k_quad, z, z_e, 1 - f_id / 2, z_b2, r_mc,
                         r_mean_quad, big, chem, bonds, s_k1, disp, hom_text])
    header = ["model", "rho*", "replicas", "f_d", "f_d ideal", "K_n (sigma^3)", "K_n / K", "Z", "Z ideal", "Z ideal + B_rest",
              "<R>/sigma", "<R> quad", "in clusters >= 3 per 1000", "patch bonds in them", "S(k_min)",
              "cell dispersion", "homogeneous"]
    for name, pts in sorted(by_model.items()):
        k0, k0_e, k1 = fit_k(*zip(*pts))
        kq = models[name]["observables"]["K"]
        fits.append([name, an.fmt(models[name]["DW"], 3), an.fmt(kq, 5), an.pm(k0, k0_e), an.fmt((k0 - kq) / k0_e, 2)
                     if np.isfinite(k0_e) and k0_e > 0 else "-", an.fmt(k1, 4)])
    fit_header = ["model", "dW/kT", "K quadrature", "K_0 (rho -> 0)", "(K_0 - K) / error", "K_1 (sigma^6)"]

    print(results.md_table(header, rows))
    print()
    print(results.md_table(fit_header, fits))
    an.write_csv(camp / "stage1_equilibrium.csv",
                 ["model", "DW", "rho", "replicas", "f_d", "f_d_err", "f_d_ideal", "K_n", "K_n_err", "K_quadrature",
                  "Z", "Z_err", "Z_ideal", "Z_ideal_B2", "R_mean_sigma", "R_mean_quadrature", "clusters3_per_1000",
                  "patch_bonds_in_clusters3", "bonds_in_clusters3", "S_kmin", "dispersion", "homogeneous"],
                 csv_rows)
    if args.update_results:
        target = HERE / "RESULTS.md"
        results.update(target, "equilibrium", results.md_table(header, rows), camp)
        results.update(target, "k-limit", results.md_table(fit_header, fits), camp)
    if args.plots:
        plots(camp, groups, models, by_model)


def plots(camp, groups, models, by_model):
    plt = an.maybe_pyplot()
    if plt is None or not groups:
        return
    names = sorted(models, key=lambda m: models[m]["DW"])
    # K_n(rho) per model with the quadrature K.
    fig, ax = plt.subplots(figsize=(6, 4))
    for name in names:
        pts = sorted(by_model[name])
        rho, k, e = zip(*pts)
        line = ax.errorbar(rho, k, yerr=e, marker="o", capsize=3, label=f"dW = {models[name]['DW']:g} kT")
        ax.axhline(models[name]["observables"]["K"], color=line[0].get_color(), lw=0.6, ls=":")
    ax.set_xlabel("rho*")
    ax.set_ylabel("K_n = f_d / (2 rho (1 - f_d)^2)  (sigma^3)")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(camp / "k_of_rho.png", dpi=150)
    # The bonded-well PMF: the bond-length histogram against the quadrature
    # at the lowest density.
    fig, ax = plt.subplots(figsize=(6, 4))
    for name in names:
        rho = min(r for (m, r) in groups if m == name)
        outs = groups[(name, rho)]
        r = outs[0]["bond_r"]
        if r is None:
            continue
        count = sum(o["bond_count"] for o in outs)
        keep = count > 20
        if keep.sum() < 3:
            continue
        w_mc = -np.log(count[keep] / r[keep] ** 2)
        r_q, w_q, _ = quadrature(models[name])
        line = ax.plot(r_q, w_q - w_q.min(), lw=1)[0]
        ax.plot(r[keep], w_mc - w_mc.min(), ".", ms=3, color=line.get_color(),
                label=f"dW = {models[name]['DW']:g} kT, rho* = {rho:g}")
    ax.set_xlim(0.5, 0.8)
    ax.set_ylim(-0.2, 6)
    ax.set_xlabel("R / sigma")
    ax.set_ylabel("w(R) - w_1  (kT): MC (points), quadrature (lines)")
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(camp / "bonded_pmf.png", dpi=150)
    # g(R) at every density of the highest barrier.
    fig, ax = plt.subplots(figsize=(6, 4))
    name = names[-1]
    for (m, rho), outs in sorted(groups.items()):
        if m != name or outs[0]["g"] is None:
            continue
        x = outs[0]["g"][0]
        g = np.mean([o["g"][1][: len(x)] for o in outs], axis=0)
        ax.semilogy(x, np.where(g > 0, g, np.nan), lw=0.8, label=f"rho* = {rho:g}")
    ax.set_xlim(0.4, 4)
    ax.set_xlabel("R / sigma")
    ax.set_ylabel("g(R)")
    ax.set_title(f"{name}")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(camp / "g_of_r.png", dpi=150)
    print(f"{camp}: k_of_rho.png, bonded_pmf.png, g_of_r.png")


if __name__ == "__main__":
    main()
