#!/usr/bin/env python3
"""Collect stage 3: reactive transport over the barrier B.

    python3 collect.py $RUNS_ROOT/stage3-md --frozen $RUNS_ROOT/stage3-frozen --size $RUNS_ROOT/stage3-size \\
        [--fit LO HI] [--update-results] [--plots]

Per point (D, B, rho*, T*, N; mean and standard error over the replicas),
from runs/lib/reacting.py:

  composition  f_d, x_D, x_agg, K (and K / K_pair, the dilute two-body K)
  kinetics     k_a (sigma^3/ps), k_d (1/ps), tau_r (the dimer-fraction
               relaxation), the recrossing factor, K_kin / K_committed
  diffusion    D_E (Einstein, N), D_YH (Yeh-Hummer, infinite N), D_VACF, the
               stable-state monomer and dimer diffusion, the mutual
               (Maxwell-Stefan) D_MS
  viscosity    eta (Einstein-Helfand)
  conductivity lambda, its split lambda = lambda_0 + lambda_R (the dimer
               current: lambda_R = (k/2VT^2) s_ed^2 / s_dd) and the
               Butler-Brokaw lambda_BB with the thermodynamic dH_diss of the
               pair integrals; the Damkohler number (L / ell)^2
  structure    g(R) of the centres (g_of_r/), the homogeneity, the
               compressibility Z = p / (rho_species k T) against the
               nonbonded second virial 1 + B2_nb rho_species

The frozen reference (B = 10, same D, density and K) gives eta, D and
lambda without reactions: the tables give X / X_frozen per D. The size
series gives D_YH and lambda at N = 1024 against N = 256.

Outputs in the md campaign: production.csv, production.json, g_of_r/*.csv,
plots/ (every observable vs B and vs tau_r, the frozen reference dashed);
with --update-results the RESULTS.md block `production` and
runs/kickanchored/stage3-production/production.json.
"""

import argparse
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "lib"))
import analysis as an  # noqa: E402
import reacting  # noqa: E402
import results  # noqa: E402
import structure  # noqa: E402

VALIDATION = HERE.parent / "stage2-validation" / "validation.json"

#: (name, label, unit scale) of the observables of the tables and plots.
OBSERVABLES = [
    ("f_d", "f_d", 1.0), ("K_hard", "K (sigma^3)", 1.0), ("K_over_K_pair", "K / K_pair", 1.0),
    ("k_d_per_ps", "k_d (1/ps)", 1.0), ("k_a_sigma3_per_ps", "k_a (sigma^3/ps)", 1.0),
    ("tau_r_ps", "tau_r (ps)", 1.0), ("recrossing", "recrossing", 1.0),
    ("D_E", "D_E (1e-9 m^2/s)", 1e9), ("D_YH", "D_YH (1e-9 m^2/s)", 1e9), ("D_monomer", "D_M (1e-9 m^2/s)", 1e9),
    ("D_dimer", "D_D (1e-9 m^2/s)", 1e9), ("D_MS", "D_MS (1e-9 m^2/s)", 1e9),
    ("eta_mPa_s", "eta (uPa s)", 1e3), ("lambda_W_m_K", "lambda (mW/m/K)", 1e3),
    ("lambda_0", "lambda_0 (mW/m/K)", 1e3), ("lambda_R", "lambda_R (mW/m/K)", 1e3),
    ("lambda_BB", "lambda_BB (mW/m/K)", 1e3), ("lambda_R_over_BB", "lambda_R / lambda_BB", 1.0),
    ("Damkohler", "Da = (L/ell)^2", 1.0), ("Z_species", "Z", 1.0), ("Z_B2", "1 + B2_nb rho", 1.0),
]
#: Observables compared with the frozen reference.
FROZEN_RATIOS = ["D_E", "D_YH", "eta_mPa_s", "lambda_W_m_K", "lambda_0"]


def key_of(meta):
    return (meta["D"], meta["B"], meta["rho"], round(meta.get("T_star", 1.0), 6), meta["n"])


def label(key):
    return f"D={key[0]:g} B={key[1]:g} rho*={key[2]:g} T*={key[3]:g} N={key[4]}"


def one_run(d, meta, fit, frames=True):
    spec = reacting.spec_of(meta)
    pair = reacting.pair_prediction(spec, meta.get("T_star", 1.0))
    v = reacting.md_run(d, meta, fit, pair.get("dH_diss_kT"))
    if not v or "f_d" not in v:
        return None
    rho_species = v["n_species"] / (v["volume_A3"] / an.SIGMA_A ** 3) if v.get("n_species") else float("nan")
    t_star = v["T_K"] / an.EPSILON_K
    v["rho_species"] = rho_species
    v["Z_species"] = v["p_star"] / (rho_species * t_star) if rho_species else float("nan")
    v["B2_nb"] = pair.get("B2_nb", float("nan"))
    v["Z_B2"] = 1.0 + v["B2_nb"] * rho_species
    v["K_pair"] = pair.get("K", float("nan"))
    v["K_over_K_pair"] = v["K_hard"] / v["K_pair"] if v.get("K_pair") else float("nan")
    if frames:
        fr = structure.production_frames(d)
        if fr:
            h, _ = structure.homogeneity(fr)
            v.update({"S_k1": h["S_k1"], "dispersion": h["dispersion"], "S_k1_drift": h["S_k1_drift"],
                      "homogeneous": float(structure.is_homogeneous(h))})
            v["_g"] = structure.g_of_r(fr)
    return v


def collect(campaign, fit, frames=True):
    """{point: aggregated row} of a campaign."""
    if campaign is None:
        return {}
    man = an.manifest(campaign)
    per = defaultdict(list)
    for run, meta in man["runs"].items():
        d = Path(campaign) / run
        if an.status(d) not in ("completed", "interrupted"):
            continue
        v = one_run(d, meta, fit, frames)
        if v:
            per[key_of(meta)].append(v)
    rows = {}
    for key, runs in sorted(per.items()):
        row = {"D": key[0], "B": key[1], "rho": key[2], "T_star": key[3], "n": key[4], "replicas": len(runs)}
        names = sorted({k for r in runs for k, x in r.items() if not k.startswith("_")
                        and isinstance(x, (int, float, np.floating))})
        for name in names:
            m, e, _ = reacting.replica_stats([r.get(name) for r in runs])
            row[name], row[name + "_err"] = m, e
        gs = [r["_g"] for r in runs if "_g" in r]
        if gs:
            row["_g"] = (gs[0][0], np.mean([g[1] for g in gs], axis=0))
        rows[key] = row
    return rows


def ratio(a, ea, b, eb):
    if not (np.isfinite(a) and np.isfinite(b)) or b == 0:
        return float("nan"), float("nan")
    r = a / b
    rel = math.hypot(ea / a if np.isfinite(ea) and a else 0.0, eb / b if np.isfinite(eb) and b else 0.0)
    return r, abs(r) * rel


def add_frozen(rows, frozen):
    """X / X_frozen of the frozen reference of the same D, rho, T*, N."""
    ref = {(k[0], k[2], k[3], k[4]): r for k, r in frozen.items()}
    for key, row in rows.items():
        f = ref.get((key[0], key[2], key[3], key[4]))
        if not f:
            continue
        for name in FROZEN_RATIOS:
            m, e = ratio(row.get(name, np.nan), row.get(name + "_err", np.nan), f.get(name, np.nan),
                         f.get(name + "_err", np.nan))
            row[f"{name}_over_frozen"], row[f"{name}_over_frozen_err"] = m, e


def size_table(rows, size):
    out = []
    for key, big in size.items():
        small = rows.get((key[0], key[1], key[2], key[3], next(iter(rows))[4])) if rows else None
        if not small:
            continue
        cells = [label(key[:4] + (small["n"],)).rsplit(" N=", 1)[0], small["n"], key[4]]
        for name in ("f_d", "k_d_per_ps", "D_E", "D_YH", "eta_mPa_s", "lambda_W_m_K", "lambda_R"):
            m, e = ratio(big.get(name, np.nan), big.get(name + "_err", np.nan), small.get(name, np.nan),
                         small.get(name + "_err", np.nan))
            cells.append(an.pm(m, e))
        out.append(cells)
    return results.md_table(["point", "N", "N large", "f_d", "k_d", "D_E", "D_YH", "eta", "lambda", "lambda_R"],
                            out) if out else "No size series."


def cell(row, name, scale=1.0):
    m, e = row.get(name, np.nan), row.get(name + "_err", np.nan)
    return an.pm(m * scale, e * scale if np.isfinite(e) else e)


def tables(rows, frozen, size):
    head = ["point", "reps"] + [lab for _, lab, _ in OBSERVABLES]
    body = [[label(k), r["replicas"]] + [cell(r, n, s) for n, _, s in OBSERVABLES] for k, r in rows.items()]
    text = "### Reactive production\n\n" + results.md_table(head, body)
    if frozen:
        fb = [[label(k), r["replicas"]] + [cell(r, n, s) for n, _, s in OBSERVABLES] for k, r in frozen.items()]
        text += "\n\n### Frozen-reaction reference\n\n" + results.md_table(head, fb)
        rh = ["point"] + [f"{n} / frozen" for n in FROZEN_RATIOS]
        rb = [[label(k)] + [cell(r, f"{n}_over_frozen") for n in FROZEN_RATIOS] for k, r in rows.items()]
        text += "\n\n### Reactive / frozen\n\n" + results.md_table(rh, rb)
    checks = [[label(k), cell(r, "S_k1"), cell(r, "dispersion"), cell(r, "homogeneous"),
               cell(r, "K_kin_over_K_committed"), cell(r, "balance_z"), cell(r, "D_E_over_D_VACF"),
               cell(r, "run_over_tau_r"), cell(r, "fit_window_short")] for k, r in rows.items()]
    text += "\n\n### Checks of the production\n\n" + results.md_table(
        ["point", "S(k_min)", "dispersion", "homogeneous", "K_kin/K_committed", "z(a-d)", "D_E/D_VACF",
         "run / tau_r", "fit window short"], checks)
    text += "\n\n### Finite size: N large / N\n\n" + size_table(rows, size)
    return text


def write_outputs(rows, frozen, out_dir):
    names = ["D", "B", "rho", "T_star", "n", "replicas"]
    obs = sorted({k for r in list(rows.values()) + list(frozen.values()) for k in r
                  if not k.startswith("_") and k not in names})
    allrows = [("reactive", r) for r in rows.values()] + [("frozen", r) for r in frozen.values()]
    an.write_csv(out_dir / "production.csv", ["kind"] + names + obs,
                 [[kind] + [r.get(n) for n in names] + [r.get(o, float("nan")) for o in obs] for kind, r in allrows])
    gdir = out_dir / "g_of_r"
    gdir.mkdir(parents=True, exist_ok=True)
    for kind, r in allrows:
        if "_g" in r:
            nm = f"{kind}-D{r['D']:g}-B{r['B']:g}-T{r['T_star']:g}-rho{r['rho']:g}-n{r['n']}.csv"
            an.write_csv(gdir / nm, ["R_sigma", "g"], list(zip(*r["_g"])))
    data = {"reactive": [{k: v for k, v in r.items() if not k.startswith("_")} for r in rows.values()],
            "frozen": [{k: v for k, v in r.items() if not k.startswith("_")} for r in frozen.values()]}
    (out_dir / "production.json").write_text(json.dumps(data, indent=1, default=float) + "\n")
    return data


def plots(rows, frozen, out_dir):
    plt = an.maybe_pyplot()
    if plt is None:
        print("matplotlib missing: no plots", file=sys.stderr)
        return
    out_dir.mkdir(parents=True, exist_ok=True)
    by_d = defaultdict(list)
    for k, r in rows.items():
        by_d[(k[0], k[2], k[3], k[4])].append(r)
    ref = {(k[0], k[2], k[3], k[4]): r for k, r in frozen.items()}
    for xname, xlabel, log in (("B", "barrier B (k_B T*)", False), ("tau_r_ps", "tau_r (ps)", True)):
        n = len(OBSERVABLES)
        cols = 5
        fig, axes = plt.subplots(math.ceil(n / cols), cols, figsize=(3.2 * cols, 2.6 * math.ceil(n / cols)))
        for ax, (name, lab, scale) in zip(axes.flat, OBSERVABLES):
            for i, (group, rs) in enumerate(sorted(by_d.items())):
                rs = sorted(rs, key=lambda r: r.get(xname, np.nan))
                x = np.array([r.get(xname, np.nan) for r in rs])
                y = np.array([r.get(name, np.nan) for r in rs]) * scale
                e = np.array([r.get(name + "_err", np.nan) for r in rs]) * scale
                colour = f"C{i}"
                ax.errorbar(x, y, yerr=np.where(np.isfinite(e), e, 0), fmt="o-", ms=3, color=colour,
                            label=f"D={group[0]:g} rho*={group[1]:g}")
                f = ref.get(group)
                if f is not None and np.isfinite(f.get(name, np.nan)):
                    ax.axhline(f[name] * scale, color=colour, ls="--", lw=0.8)
            ax.set_title(lab, fontsize=8)
            ax.tick_params(labelsize=7)
            if log:
                ax.set_xscale("log")
        for ax in list(axes.flat)[n:]:
            ax.axis("off")
        axes.flat[0].legend(fontsize=6)
        fig.supxlabel(xlabel + "; dashed: the frozen reference (B = 10)", fontsize=9)
        fig.tight_layout()
        fig.savefig(out_dir / f"production-vs-{'B' if xname == 'B' else 'tau_r'}.png", dpi=130)
        plt.close(fig)
    fig, ax = plt.subplots(figsize=(5, 3.6))
    for k, r in list(rows.items()) + [(k, r) for k, r in frozen.items()]:
        if "_g" in r:
            ax.plot(*r["_g"], lw=0.8, ls="--" if k in frozen else "-", label=label(k)[:-6])
    ax.set_xlabel("R / sigma")
    ax.set_ylabel("g(R)")
    ax.set_xlim(0, 3)
    ax.legend(fontsize=5)
    fig.tight_layout()
    fig.savefig(out_dir / "g_of_r.png", dpi=130)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("md")
    ap.add_argument("--frozen")
    ap.add_argument("--size")
    ap.add_argument("--fit", type=float, nargs=2,
                    help="fit window of the Einstein slopes, ps (default: stage 2 validation.json, else 5-50 tau_v)")
    ap.add_argument("--validation", help=f"(default {VALIDATION})")
    ap.add_argument("--no-frames", action="store_true", help="skip the trajectory analysis")
    ap.add_argument("--update-results", action="store_true")
    ap.add_argument("--plots", action="store_true")
    args = ap.parse_args()
    fit = tuple(args.fit) if args.fit else None
    vpath = Path(args.validation) if args.validation else VALIDATION
    if fit is None and vpath.exists():
        fit = json.loads(vpath.read_text()).get("recommended", {}).get("fit_ps")
        fit = tuple(fit) if fit else None
    if fit:
        print(f"fit window {fit[0]:g}-{fit[1]:g} ps", file=sys.stderr)
    rows = collect(args.md, fit, not args.no_frames)
    if not rows:
        sys.exit(f"{args.md}: no finished runs")
    frozen = collect(args.frozen, fit, not args.no_frames)
    size = collect(args.size, fit, False)
    add_frozen(rows, frozen)
    text = tables(rows, frozen, size)
    print(text)
    out_dir = Path(args.md)
    data = write_outputs(rows, frozen, out_dir)
    if args.plots:
        plots(rows, frozen, out_dir / "plots")
    if args.update_results:
        pilot = out_dir.name.endswith("-pilot")
        (HERE / ("production-pilot.json" if pilot else "production.json")).write_text(
            json.dumps(data, indent=1, default=float) + "\n")
        results.update(HERE / "RESULTS.md", "production", text, args.md)


if __name__ == "__main__":
    main()
