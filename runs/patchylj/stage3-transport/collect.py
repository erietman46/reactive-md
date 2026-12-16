#!/usr/bin/env python3
"""Collect Stage 3 (Tasks 3.2 and 3.3): transport against the barrier.

Along the constant-K family only dW changes at fixed T, rho, K, r_b, I and
U0. Two parts:

    basin      the residual changes of the bonded basin along the family
               (the PMF quadrature, no runs needed): eps_b, u_h, the well
               depth w_1 and position r_1, its curvature w''(r_1) (and the
               bond vibration period), the width and the mean of the bond
               length in the basin, the barrier top r_bar and the
               transition-state k_d. A transport difference between two
               members that these cannot explain is the barrier's.
    transport  per density and member (runs/lib/reacting.py, replica means
               and standard errors): f_d, K_hard, k_a, k_d, the mean dimer
               lifetime, the chemical relaxation time, the recrossings, D
               (and Yeh-Hummer), eta, eta_V, lambda and its reactive part;
               against the first-order Chapman-Enskog values of the
               Lennard-Jones monomer gas (lambda with the Eucken term of
               the rotations); and per density the slope dX/d(dW) of D,
               eta and lambda (a weighted fit over the members) with its
               significance.

    python3 collect.py --basin-only                           # the basin table
    python3 collect.py RUNS_ROOT/patchylj/stage3-md [--update-results] [--plots]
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
import reacting  # noqa: E402
import results  # noqa: E402

plm = c.plm
#: The quantities of the transport table: (key of reacting.md_run, label).
QUANTITIES = [("f_d", "f_d"), ("K_hard", "K_hard (sigma^3)"), ("k_a_sigma3_per_ns", "k_a (sigma^3/ns)"),
              ("k_d_per_ns", "k_d (1/ns)"), ("dimer_lifetime_ns", "dimer lifetime (ns)"),
              ("tau_rate_ns", "tau_chem (ns)"), ("recrossing", "recrossings"), ("D_YH", "D_YH (m^2/s)"),
              ("eta_mPa_s", "eta (mPa s)"), ("eta_V_mPa_s", "eta_V (mPa s)"), ("lambda_W_m_K", "lambda (W/m K)"),
              ("lambda_R_fraction", "lambda_R / lambda")]
#: The transport coefficients fitted against dW and compared with
#: Chapman-Enskog: (key, label, Chapman-Enskog key).
TRANSPORT = [("D_YH", "D", "D_CE_m2_s"), ("eta_mPa_s", "eta", "eta_CE_mPa_s"),
             ("lambda_W_m_K", "lambda", "lambda_CE_eucken_W_m_K")]


def basin(model):
    """The bonded basin of a member: its PMF on the well."""
    p, tail, ob = model["patch"], plm.model_tail(model), model["observables"]
    r = np.linspace(0.45, ob["r_bar"], 8001)
    w = plm.pmf(r, p, 1.0, tail)
    i = int(np.argmin(w))
    h = r[1] - r[0]
    curv = (w[i + 1] - 2 * w[i] + w[i - 1]) / h ** 2           # kT / sigma^2
    weight = r * r * np.exp(-(w - w[i]))
    weight /= np.trapezoid(weight, r)
    mean = float(np.trapezoid(r * weight, r))
    width = float(math.sqrt(np.trapezoid((r - mean) ** 2 * weight, r)))
    period_fs = 2 * math.pi / math.sqrt(curv / 0.5) * c.tau_fs()  # mu = m / 2
    return {"eps_b": p["eps_b"], "u_h": p["u_h"], "w1": float(w[i]), "r1": float(r[i]), "curvature": float(curv),
            "period_fs": period_fs, "R_mean": mean, "R_width": width, "r_bar": ob["r_bar"], "dW": ob["dW_kT"],
            "K": ob["K"], "k_TST_per_ns": reacting.tst_per_ns(model["name"], c.tau_fs() / 1000.0)}


def basin_table(specs):
    rows = []
    ref = None
    for spec in specs:
        m = c.load_model(spec)
        b = basin(m)
        ref = ref or b
        rows.append([m["name"], an.fmt(b["dW"], 4), an.fmt(b["K"], 5), an.fmt(b["eps_b"], 6), an.fmt(b["u_h"], 5),
                     an.fmt(b["w1"], 5), an.fmt(b["r1"], 5), an.fmt(b["curvature"], 5),
                     an.fmt(b["period_fs"], 4), an.fmt(b["R_mean"], 5), an.fmt(b["R_width"], 4),
                     an.fmt(b["r_bar"], 5), an.fmt(b["k_TST_per_ns"], 3),
                     an.fmt(100 * (b["curvature"] / ref["curvature"] - 1), 3)])
    header = ["model", "dW/kT", "K (sigma^3)", "eps_b/eps", "u_h/eps", "w_1/kT", "r_1/sigma", "w''(r_1) (kT/sigma^2)",
              "bond period (fs)", "<R>/sigma basin", "std R/sigma basin", "r_bar/sigma", "k_d TST (1/ns)",
              "curvature change (%)"]
    return results.md_table(header, rows)


def weighted_slope(x, y, e):
    """The slope of y(x) by weighted least squares and its error."""
    x, y, e = map(np.asarray, (x, y, e))
    ok = np.isfinite(y) & np.isfinite(e) & (e > 0)
    if ok.sum() < 3:
        return float("nan"), float("nan")
    w = 1.0 / e[ok] ** 2
    a = np.vstack([np.ones(ok.sum()), x[ok]]).T
    cov = np.linalg.inv(a.T @ (w[:, None] * a))
    coef = cov @ (a.T @ (w * y[ok]))
    return float(coef[1]), float(math.sqrt(cov[1, 1]))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("campaign", nargs="?")
    ap.add_argument("--models", nargs="+", default=["K5"], help="the family of the basin table")
    ap.add_argument("--basin-only", action="store_true")
    ap.add_argument("--update-results", action="store_true")
    ap.add_argument("--plots", action="store_true")
    args = ap.parse_args()
    target = HERE / "RESULTS.md"
    text = basin_table(c.model_specs(args.models))
    print("### basin\n\n" + text)
    if args.update_results:
        results.update(target, "basin", text)
    if args.basin_only or not args.campaign:
        return
    camp = Path(args.campaign)
    man = an.manifest(camp)
    tau_ps = c.tau_fs() / 1000.0
    groups = defaultdict(list)
    dws = {}
    for run, meta in man["runs"].items():
        if an.status(camp / run) != "completed":
            continue
        out = reacting.md_run(camp / run, meta, tst_per_ns=reacting.tst_per_ns(meta["spec"], tau_ps))
        groups[(meta["rho"], meta["model"])].append(out)
        dws[meta["model"]] = meta["DW"]
    print(f"{sum(len(v) for v in groups.values())} of {len(man['runs'])} runs completed")
    by_rho = defaultdict(list)
    for (rho, model), outs in sorted(groups.items(), key=lambda kv: (kv[0][0], dws[kv[0][1]])):
        stats = {key: reacting.replica_stats([o.get(key, float("nan")) for o in outs]) for key, _ in QUANTITIES}
        by_rho[rho].append((model, dws[model], len(outs), stats))
    tables = {}
    fits = []
    for rho, members in sorted(by_rho.items()):
        ce = reacting.chapman_enskog(1.0, rho, c.MASS_AMU, c.SIGMA_A, c.EPSILON_K)
        rows = []
        for model, dw, n, stats in members:
            row = [model, an.fmt(dw, 3), str(n)] + [an.pm(stats[k][0], stats[k][1]) for k, _ in QUANTITIES]
            row += [an.fmt(stats[k][0] / ce[ck], 3) for k, _, ck in TRANSPORT]
            rows.append(row)
        header = (["model", "dW/kT", "replicas"] + [label for _, label in QUANTITIES]
                  + [f"{label} / CE" for _, label, _ in TRANSPORT])
        tables[f"transport-rho{rho:g}"] = results.md_table(header, rows)
        for key, label, ck in TRANSPORT:
            x = [m[1] for m in members]
            y = [m[3][key][0] for m in members]
            e = [m[3][key][1] for m in members]
            mean = np.nanmean(y) if np.isfinite(y).any() else float("nan")
            s, se = weighted_slope(x, y, e)
            fits.append([f"{rho:g}", label, an.fmt(mean, 4), an.fmt(ce[ck], 4), an.fmt(s / mean * 100, 3),
                         an.fmt(se / abs(mean) * 100, 3), an.fmt(s / se, 2) if np.isfinite(se) and se else "-"])
    tables["transport-vs-barrier"] = results.md_table(
        ["rho*", "coefficient", "family mean", "Chapman-Enskog", "slope (% per kT of dW)", "error (%/kT)",
         "slope / error"], fits)
    for name, text in tables.items():
        print(f"\n### {name}\n\n{text}")
        if args.update_results:
            results.update(target, name, text, camp)
    if args.plots:
        plots(camp, by_rho)


def plots(camp, by_rho):
    plt = an.maybe_pyplot()
    if plt is None or not by_rho:
        return
    fig, axes = plt.subplots(1, 3, figsize=(12, 3.6))
    for ax, (key, label, ck) in zip(axes, TRANSPORT):
        for rho, members in sorted(by_rho.items()):
            ce = reacting.chapman_enskog(1.0, rho, c.MASS_AMU, c.SIGMA_A, c.EPSILON_K)[ck]
            x = [m[1] for m in members]
            y = np.array([m[3][key][0] for m in members]) / ce
            e = np.array([m[3][key][1] for m in members]) / ce
            ax.errorbar(x, y, yerr=e, marker="o", capsize=3, label=f"rho* = {rho:g}")
        ax.set_xlabel("dW (kT)")
        ax.set_ylabel(f"{label} / Chapman-Enskog")
    axes[0].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(camp / "transport_vs_barrier.png", dpi=150)
    print(f"{camp}/transport_vs_barrier.png")


if __name__ == "__main__":
    main()
