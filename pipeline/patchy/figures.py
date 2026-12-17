"""Publication figures 1-16 of the research plan, drawn from the summary
tables of the stage drivers. Every figure is written as PDF and PNG with
the plotted numbers beside it as CSV (machine-readable), so a figure never
holds data that the CSV does not.

Conventions used in every figure:
* well-depth family D = 1..6 -> fixed categorical colour slots 1..6 (the same
  family has the same colour in every figure, whatever subset is plotted);
* barrier height is the abscissa where it is the control variable; when
  barriers are series, a single-hue sequential ramp (light = low barrier);
* density -> marker shape;
* error bars are 95 % confidence intervals (replica t intervals or as
  stated in the CSV); unresolved coefficients are never drawn as points:
  they are listed in the CSV with resolved = False.
"""

from __future__ import annotations

import csv
import math
import os

import numpy as np

FAMILY = {1: "#257de0", 2: "#f47230", 3: "#00b894", 4: "#f2a600", 5: "#ee7fac", 6: "#008a17"}
BARRIER_RAMP = ["#9ecbf5", "#5fa3ea", "#257de0", "#16529b"]  # light -> dark, single hue
BARRIERS = [6.5, 7.0, 8.0, 9.0]  # the ramp step of each barrier, fixed (never by rank)
MARKERS = {0.005: "o", 0.01: "s", 0.02: "^", 0.05: "D"}
INK = "#191919"
INK2 = "#666666"
GRID = "#e6e6e6"


def _plt():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({
        "font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9, "legend.fontsize": 8,
        "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
        "text.color": INK, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
        "axes.spines.top": False, "axes.spines.right": False, "lines.linewidth": 2.0,
        "lines.markersize": 5, "figure.dpi": 150, "savefig.bbox": "tight", "legend.frameon": False,
    })
    return plt


def _save(fig, outdir, name, rows, columns=None):
    os.makedirs(outdir, exist_ok=True)
    fig.savefig(os.path.join(outdir, name + ".pdf"))
    fig.savefig(os.path.join(outdir, name + ".png"), dpi=200)
    if rows:
        cols = columns or list(rows[0].keys())
        with open(os.path.join(outdir, name + ".csv"), "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=cols, extrasaction="ignore")
            w.writeheader()
            for r in rows:
                w.writerow(r)
    import matplotlib.pyplot as plt
    plt.close(fig)
    return os.path.join(outdir, name + ".pdf")


def _fam(m):
    return int(round(m["family_D"]))


# --------------------------------------------------------------- figure 1

def fig1_pmf(db, profiles_dir, outdir, families=None):
    plt = _plt()
    fams = families or sorted({_fam(m) for m in db["models"]})
    ncol = min(3, len(fams))
    nrow = math.ceil(len(fams) / ncol)
    fig, axes = plt.subplots(nrow, ncol, figsize=(2.6 * ncol, 2.2 * nrow), squeeze=False, sharex=True)
    rows = []
    for k, D in enumerate(fams):
        ax = axes[k // ncol][k % ncol]
        ms = sorted([m for m in db["models"] if _fam(m) == D], key=lambda m: m["dW_target"])
        for j, m in enumerate(ms):
            import json
            with open(os.path.join(profiles_dir, m["id"] + ".json")) as f:
                p = json.load(f)["radial"]
            r = np.asarray(p["r"])
            w = np.asarray(p["w"])
            sel = r <= 1.6
            ax.plot(r[sel], w[sel], color=BARRIER_RAMP[j % 4], lw=1.6, label=f"ΔW={m['dW_target']:g}")
            for x, y in zip(r[sel][::5], w[sel][::5]):
                rows.append({"model": m["id"], "D": D, "dW": m["dW_target"], "r": x, "w": y})
        ax.axhline(0, color=INK2, lw=0.6)
        ax.set_ylim(-D - 1.5, 9)
        ax.set_title(f"D = {D}  (K = {ms[0]['K']:.4g})")
        if k % ncol == 0:
            ax.set_ylabel("w(r) / k_BT")
        if k // ncol == nrow - 1:
            ax.set_xlabel("r_AA / σ0")
    axes[0][0].legend(loc="upper right")
    for k in range(len(fams), nrow * ncol):
        axes[k // ncol][k % ncol].axis("off")
    fig.suptitle("Fig. 1  PMF of the constant-K families", x=0.01, ha="left")
    return _save(fig, outdir, "fig01_pmf", rows)


# --------------------------------------------------------------- figure 2

def fig2_k_vs_barrier(db, outdir):
    plt = _plt()
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7, 2.8))
    rows = []
    for D in sorted({_fam(m) for m in db["models"]}):
        ms = sorted([m for m in db["models"] if _fam(m) == D], key=lambda m: m["dW_target"])
        x = [m["dW_assoc"] for m in ms]
        K = [m["K"] for m in ms]
        Kt = ms[0]["K_target"]
        a1.plot(x, K, "-o", color=FAMILY[D], label=f"D={D}")
        a2.plot(x, [abs(k / Kt - 1) + 1e-17 for k in K], "-o", color=FAMILY[D])
        for m in ms:
            rows.append({"model": m["id"], "D": D, "dW": m["dW_assoc"], "K": m["K"], "K_target": m["K_target"],
                         "rel_error": m["K"] / m["K_target"] - 1, "D_act": m["D_act"], "dU_rxn": m["thermo"]["dU_rxn"],
                         "B2": m["virial"]["B2"]})
    a1.set_yscale("log")
    a1.set_xlabel("association barrier ΔW / k_BT")
    a1.set_ylabel("K / σ0³")
    a1.legend(ncol=2)
    a2.set_yscale("log")
    a2.axhline(1e-6, color=INK2, lw=0.8, ls="--")
    a2.text(a2.get_xlim()[0], 1.4e-6, " required 1e-6", color=INK2, fontsize=7)
    a2.set_xlabel("ΔW / k_BT")
    a2.set_ylabel("|K/K_target - 1|")
    fig.suptitle("Fig. 2  K versus barrier height (constant within each family)", x=0.01, ha="left")
    return _save(fig, outdir, "fig02_K_vs_barrier", rows)


# ------------------------------------------------------- figures 3 and 4

def fig3_fd_vs_density(eq_rows, db, outdir, theory):
    """eq_rows: dicts with D, dW, rho, f_units, f_units_ci, source."""
    plt = _plt()
    fig, ax = plt.subplots(figsize=(4, 3))
    rows = []
    rr = np.linspace(0.002, 0.06, 100)
    fams = sorted({int(r["D"]) for r in eq_rows}) or sorted({_fam(m) for m in db["models"]})
    for D in fams:
        K = db["families"][f"D{D}"]["K"]
        ax.plot(rr, [theory.composition(K, x)["f_units_in_dimers"] for x in rr], color=FAMILY[D], lw=1.4,
                label=f"D={D} ideal")
        pts = [r for r in eq_rows if int(r["D"]) == D]
        for r in pts:
            ax.errorbar(r["rho"], r["f_units"], yerr=r.get("f_units_ci", 0), fmt="o", ms=4, color=FAMILY[D],
                        mec="white", mew=0.8, elinewidth=1)
            rows.append(r)
    ax.set_xlabel("ρ* (monomer units)")
    ax.set_ylabel("fraction of units in dimers")
    ax.legend(fontsize=7)
    ax.set_title("Fig. 3  Dimer fraction vs density: ideal (lines), MC/MD (points)", loc="left")
    return _save(fig, outdir, "fig03_fD_vs_density", rows)


def fig4_composition_vs_barrier(eq_rows, outdir):
    plt = _plt()
    dens = sorted({r["rho"] for r in eq_rows})
    fig, axes = plt.subplots(1, max(1, len(dens)), figsize=(2.4 * max(1, len(dens)), 2.6), squeeze=False)
    for k, rho in enumerate(dens):
        ax = axes[0][k]
        for D in sorted({int(r["D"]) for r in eq_rows}):
            pts = sorted([r for r in eq_rows if int(r["D"]) == D and r["rho"] == rho], key=lambda r: r["dW"])
            if not pts:
                continue
            ax.errorbar([p["dW"] for p in pts], [p["f_units"] / p["f_units_ideal"] for p in pts],
                        yerr=[p.get("f_units_ci", 0) / p["f_units_ideal"] for p in pts], fmt="-o",
                        color=FAMILY[D], ms=4, lw=1.2, label=f"D={D}")
        ax.axhline(1, color=INK2, lw=0.8)
        ax.set_title(f"ρ* = {rho:g}")
        ax.set_xlabel("ΔW / k_BT")
        if k == 0:
            ax.set_ylabel("f_D (simulation) / f_D (ideal, same K)")
    axes[0][0].legend(fontsize=7)
    fig.suptitle("Fig. 4  Equilibrium composition vs barrier at constant K", x=0.01, ha="left")
    return _save(fig, outdir, "fig04_composition_vs_barrier", eq_rows)


# ------------------------------------------------------- figures 5 - 7

def _vs_barrier(rows, keys, ylabels, title, name, outdir, logy=True, ref=None):
    """rows: dicts with D, dW, rho and value/ci95 columns named by keys."""
    plt = _plt()
    dens = sorted({r["rho"] for r in rows})
    fig, axes = plt.subplots(len(keys), max(1, len(dens)), figsize=(max(4.0, 2.4 * len(dens)), 2.0 * len(keys) + 0.6),
                             squeeze=False, sharex=True)
    for i, key in enumerate(keys):
        for k, rho in enumerate(dens):
            ax = axes[i][k]
            for D in sorted({int(r["D"]) for r in rows}):
                pts = sorted([r for r in rows if int(r["D"]) == D and r["rho"] == rho
                              and r.get(key + "_resolved", True) and np.isfinite(r.get(key, np.nan))],
                             key=lambda r: r["dW"])
                if not pts:
                    continue
                ax.errorbar([p["dW"] for p in pts], [p[key] for p in pts],
                            yerr=[p.get(key + "_ci95", 0) or 0 for p in pts], fmt="-o", color=FAMILY[D],
                            ms=4, lw=1.2, label=f"D={D}")
                if ref and ref.get(key):
                    rk = ref[key]
                    rp = [p for p in pts if np.isfinite(p.get(rk, np.nan))]
                    ax.plot([p["dW"] for p in rp], [p[rk] for p in rp], ls="--", marker="o", mfc="none", ms=4,
                            color=FAMILY[D], lw=1)
            if logy:
                ax.set_yscale("log")
            if i == 0:
                ax.set_title(f"ρ* = {rho:g}")
            if k == 0:
                ax.set_ylabel(ylabels[i])
            if i == len(keys) - 1:
                ax.set_xlabel("ΔW / k_BT")
    axes[0][0].legend(fontsize=7)
    import textwrap
    fig.suptitle("\n".join(textwrap.wrap(title, 70)), x=0.01, ha="left", fontsize=9)
    fig.tight_layout()
    return _save(fig, outdir, name, rows)


def fig5_rates(kin_rows, outdir):
    return _vs_barrier(kin_rows, ["kf", "kb", "kf_stable", "kb_stable"],
                       ["k_f, all events", "k_b, all events", "k_f, stable bonds", "k_b, stable bonds"],
                       "Fig. 5  Rates (σ0³/τ and 1/τ; pooled Poisson 95 % CI). Rows 1-2: every committed event "
                       "(open/dashed: TST, A-site coordinate); rows 3-4: bonds surviving the plateau lag",
                       "fig05_rates_vs_barrier", outdir, ref={"kf": "kf_tst", "kb": "kb_tst"})


def fig5b_rates_vs_lag(kin_rows, outdir):
    """k_f(L) and k_b(L) of bonds that survive at least L: the fast decay is
    the collision-complex population, the plateau the stable bonds."""
    plt = _plt()
    fig, axes = plt.subplots(1, 2, figsize=(6.4, 2.6), squeeze=False)
    out = []
    for r in kin_rows:
        rows = (r.get("kinetics", {}).get("stable") or {}).get("rows", [])
        pts = [q for q in rows if q["lag"] > 0]
        if not pts:
            continue
        D = int(r["D"])
        col = BARRIER_RAMP[BARRIERS.index(r["dW"])] if r["dW"] in BARRIERS else FAMILY[D]
        for ax, k in zip(axes[0], ("kf", "kb")):
            x = [q["lag"] for q in pts if q[k] > 0]
            y = [q[k] for q in pts if q[k] > 0]
            e = [1.96 * q[k] * q[k + "_rel"] for q in pts if q[k] > 0]
            ax.errorbar(x, y, yerr=e, fmt=MARKERS.get(r["rho"], "o") + "-", color=col, ms=4, lw=1.2,
                        label=f"{r['model']} ρ={r['rho']:g}")
            if r.get("stable_lag"):
                ax.axvline(r["stable_lag"], color=col, lw=0.8, ls=":")
        for q in pts:
            out.append({"model": r["model"], "rho": r["rho"], **{k: q[k] for k in ("lag", "nf", "nd", "kf", "kb")}})
    for ax, lab in zip(axes[0], ("k_f(L) / σ0³ τ⁻¹", "k_b(L) / τ⁻¹")):
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel("minimum bond lifetime L / τ")
        ax.set_ylabel(lab)
    axes[0][0].legend(fontsize=6)
    fig.suptitle("Fig. 5b  Lag-filtered rates (dotted: plateau lag)", x=0.01, ha="left")
    return _save(fig, outdir, "fig05b_rates_vs_lag", out)


def fig6_lifetime(kin_rows, outdir):
    return _vs_barrier(kin_rows, ["lifetime_stable"], ["stable-dimer lifetime 1/k_b / τ"],
                       "Fig. 6  Lifetime of stable dimers", "fig06_lifetime_vs_barrier", outdir)


def fig7_tau_chem(kin_rows, outdir):
    return _vs_barrier(kin_rows, ["tau_chem_stable"], ["τ_chem / τ"],
                       "Fig. 7  Chemical relaxation 1/(k_b + 4 k_f ρ_M), stable bonds "
                       "(open/dashed: database TST estimate)",
                       "fig07_tau_chem_vs_barrier", outdir, ref={"tau_chem_stable": "tau_chem_estimate"})


# ------------------------------------------------------- figures 8 - 11

COEF = {"lambda": "λ (thermal conductivity)", "eta": "η (shear viscosity)", "eta_V": "η_V (bulk viscosity)",
        "D": "D (self-diffusion of units)"}


def fig_transport_vs_barrier(tr_rows, coef, number, outdir):
    rows = [r for r in tr_rows if r["coef"] == coef]
    for r in rows:
        r[coef] = r["value"]
        r[coef + "_ci95"] = r["ci95"]
        r[coef + "_resolved"] = r["converged"]
        r[coef + "_theory"] = r.get("theory", np.nan)
    return _vs_barrier(rows, [coef], [COEF[coef]], f"Fig. {number}  {COEF[coef]} vs barrier at constant K "
                       "(dashed: dilute-gas baseline)", f"fig{number:02d}_{coef}_vs_barrier", outdir, logy=False,
                       ref={coef: coef + "_theory"})


# ------------------------------------------------------- figures 12 - 13

def _vs_x(tr_rows, xkey, xlabel, number, name, title, outdir, logx=False):
    plt = _plt()
    coefs = [c for c in COEF if any(r["coef"] == c for r in tr_rows)]
    fig, axes = plt.subplots(1, max(1, len(coefs)), figsize=(2.6 * max(1, len(coefs)), 2.6), squeeze=False)
    out = []
    for k, c in enumerate(coefs):
        ax = axes[0][k]
        for D in sorted({int(r["D"]) for r in tr_rows}):
            for rho in sorted({r["rho"] for r in tr_rows}):
                pts = [r for r in tr_rows if r["coef"] == c and int(r["D"]) == D and r["rho"] == rho
                       and r["converged"] and np.isfinite(r.get(xkey, np.nan))]
                if not pts:
                    continue
                y0 = pts[0].get("baseline") or 1.0
                ax.errorbar([p[xkey] for p in pts], [p["value"] / y0 for p in pts],
                            yerr=[p["ci95"] / y0 for p in pts], fmt=MARKERS.get(rho, "o"), color=FAMILY[D], ms=4,
                            ls="none", label=f"D={D}, ρ={rho:g}")
                out += pts
        if logx:
            ax.set_xscale("log")
        ax.set_xlabel(xlabel)
        ax.set_title(COEF[c])
        if k == 0:
            ax.set_ylabel("coefficient / dilute-gas baseline")
    if coefs:
        axes[0][0].legend(fontsize=6)
    fig.suptitle(f"Fig. {number}  {title}", x=0.01, ha="left")
    return _save(fig, outdir, name, out)


def fig12_vs_tau(tr_rows, outdir):
    return _vs_x(tr_rows, "tau_chem_over_tau_coll", "τ_chem / τ_coll", 12, "fig12_transport_vs_tau_chem",
                 "Transport vs chemical relaxation time", outdir, logx=True)


def fig13_vs_fd(tr_rows, outdir):
    return _vs_x(tr_rows, "f_units", "fraction of units in dimers", 13, "fig13_transport_vs_dimer_fraction",
                 "Transport vs equilibrium dimer fraction", outdir)


# ------------------------------------------------------- figures 14 - 16

def fig14_density(tr_rows, outdir):
    for r in tr_rows:
        r["dev"] = r["value"] / r["theory"] - 1 if r.get("theory") else np.nan
    plt = _plt()
    coefs = [c for c in COEF if any(r["coef"] == c for r in tr_rows)]
    fig, axes = plt.subplots(1, max(1, len(coefs)), figsize=(2.6 * max(1, len(coefs)), 2.6), squeeze=False)
    out = []
    for k, c in enumerate(coefs):
        ax = axes[0][k]
        for D in sorted({int(r["D"]) for r in tr_rows}):
            for dW in sorted({r["dW"] for r in tr_rows}):
                pts = sorted([r for r in tr_rows if r["coef"] == c and int(r["D"]) == D and r["dW"] == dW
                              and r["converged"] and np.isfinite(r["dev"])], key=lambda r: r["rho"])
                if not pts:
                    continue
                ax.errorbar([p["rho"] for p in pts], [p["dev"] for p in pts],
                            yerr=[p["ci95"] / p["theory"] for p in pts], fmt="-o", color=FAMILY[D], ms=3, lw=1)
                out += pts
        ax.axhline(0, color=INK2, lw=0.8)
        ax.set_xlabel("ρ*")
        ax.set_title(COEF[c])
        if k == 0:
            ax.set_ylabel("MD / dilute-gas theory - 1")
    fig.suptitle("Fig. 14  Density dependence of the deviations from dilute-gas theory", x=0.01, ha="left")
    return _save(fig, outdir, "fig14_density_deviation", out)


def fig15_md_vs_theory(tr_rows, outdir):
    plt = _plt()
    fig, ax = plt.subplots(figsize=(3.4, 3.2))
    pts = [r for r in tr_rows if r["converged"] and r.get("theory")]
    for r in pts:
        ax.errorbar(r["theory"], r["value"], yerr=r["ci95"], fmt=MARKERS.get(r["rho"], "o"),
                    color=FAMILY[int(r["D"])], ms=4)
    if pts:
        lo = min(min(r["theory"], r["value"]) for r in pts) * 0.8
        hi = max(max(r["theory"], r["value"]) for r in pts) * 1.2
        ax.plot([lo, hi], [lo, hi], color=INK2, lw=0.8)
        ax.set_xscale("log")
        ax.set_yscale("log")
    ax.set_xlabel("theory")
    ax.set_ylabel("MD")
    ax.set_title("Fig. 15  MD vs theory (all coefficients)", loc="left")
    return _save(fig, outdir, "fig15_md_vs_theory", pts)


def fig16_convergence(conv, outdir):
    """conv: {'running': [{label, t, I, I_sem, t_cut, value}], 'dt': [{coef, dt, value, ci95}],
    'N': [{coef, N, value, ci95}], 'window': [...]}"""
    plt = _plt()
    fig, axes = plt.subplots(1, 3, figsize=(9, 2.8))
    rows = []
    for k, c in enumerate(conv.get("running", [])[:6]):
        t = np.asarray(c["t"])
        I = np.asarray(c["I"])
        s = np.asarray(c["I_sem"])
        col = list(FAMILY.values())[k % 6]
        axes[0].plot(t, I / (c["value"] or 1), color=col, lw=1.2, label=c["label"])
        axes[0].fill_between(t, (I - 2 * s) / (c["value"] or 1), (I + 2 * s) / (c["value"] or 1), color=col,
                             alpha=0.15, lw=0)
        if np.isfinite(c["t_cut"]):
            axes[0].axvline(c["t_cut"], color=col, lw=0.8, ls=":")
    axes[0].set_xscale("log")
    axes[0].set_xlabel("t / τ")
    axes[0].set_ylabel("running GK integral / selected value")
    axes[0].legend(fontsize=6)
    for key, ax, xl in [("dt", axes[1], "Δt*"), ("N", axes[2], "N")]:
        for k, coef in enumerate(sorted({r["coef"] for r in conv.get(key, [])})):
            pts = sorted([r for r in conv[key] if r["coef"] == coef], key=lambda r: r[key])
            if not pts:
                continue
            v0 = pts[-1]["value"] if key == "N" else pts[0]["value"]
            ax.errorbar([p[key] for p in pts], [p["value"] / v0 for p in pts], yerr=[p["ci95"] / v0 for p in pts],
                        fmt="-o", ms=4, color=list(FAMILY.values())[k % 6], label=coef)
            rows += [dict(p, axis=key) for p in pts]
        ax.axhline(1, color=INK2, lw=0.8)
        ax.set_xlabel(xl)
        ax.set_ylabel("relative to reference")
        ax.legend(fontsize=6)
    fig.suptitle("Fig. 16  Statistical and numerical convergence", x=0.01, ha="left")
    return _save(fig, outdir, "fig16_convergence", rows)


def fig_timestep(analyses, outdir):
    """Stage-1 time-step figure: worst energy error per scenario vs dt."""
    plt = _plt()
    fig, axes = plt.subplots(1, 2, figsize=(7, 2.8))
    rows = []
    scen = ["monomer", "dimer", "monomer_monomer", "monomer_dimer", "dimer_dimer", "fluid"]
    cols = list(FAMILY.values())
    for a in analyses:
        for k, sc in enumerate(scen):
            pts = [(float(dt), v["scenarios"][sc]) for dt, v in a["per_dt"].items() if sc in v["scenarios"]]
            if not pts:
                continue
            pts.sort()
            x = [p[0] for p in pts]
            if sc == "fluid":
                axes[1].plot(x, [p[1]["drift_per_particle"] + 1e-16 for p in pts], "-o", color=cols[k], ms=3, lw=1)
            else:
                axes[0].plot(x, [p[1]["max_abs_de"] + 1e-16 for p in pts], "-o", color=cols[k], ms=3, lw=1,
                             label=sc if a is analyses[0] else None)
            for dt, s in pts:
                rows.append({"model": a["model_id"], "scenario": sc, "dt": dt, **{k2: s[k2] for k2 in
                             ["max_abs_de", "drift_per_particle", "rms_per_particle", "constraint", "formations",
                              "dissociations", "formations_ref", "dissociations_ref", "mean_T"]}})
    from matplotlib.ticker import NullFormatter, NullLocator
    dts = sorted({r["dt"] for r in rows})
    for ax in axes:
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel("Δt*")
        ax.xaxis.set_minor_locator(NullLocator())
        ax.xaxis.set_minor_formatter(NullFormatter())
        ax.set_xticks(dts)
        ax.set_xticklabels([f"{d:g}" for d in dts], rotation=45, fontsize=7)
    axes[0].set_ylabel("max |E - E0| / k_BT (few-body)")
    axes[1].set_ylabel("|drift| / N  (k_BT/τ, fluid)")
    if analyses:
        c = analyses[0]["criteria"]
        axes[0].axhline(c["fewbody_max_de"], color=INK2, ls="--", lw=0.8)
        axes[1].axhline(c["fluid_drift_per_particle"], color=INK2, ls="--", lw=0.8)
    axes[0].legend(fontsize=6, loc="upper left", bbox_to_anchor=(0.0, -0.32), ncol=3)
    fig.suptitle("Time-step validation (dashed: acceptance thresholds)", x=0.01, ha="left")
    return _save(fig, outdir, "stage1_timestep", rows)


# Without matplotlib (a cluster module set with numpy only) the collectors
# still write every summary, report and gate: each figure is skipped with
# one warning instead of stopping the collection.
def _optional(fn):
    import functools

    @functools.wraps(fn)
    def wrapper(*args, **kwargs):
        try:
            return fn(*args, **kwargs)
        except ModuleNotFoundError as e:
            if not (e.name or "").startswith("matplotlib"):
                raise
            if not _optional.warned:
                print("figures: matplotlib is not available, figures skipped "
                      "(python3 -m pip install --user matplotlib)")
                _optional.warned = True
            return None
    return wrapper


_optional.warned = False
for _name in [n for n in list(globals()) if n.startswith("fig") and callable(globals()[n])]:
    globals()[_name] = _optional(globals()[_name])
