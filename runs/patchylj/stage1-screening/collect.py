#!/usr/bin/env python3
"""Collect the PatchyLJ stage 1: the screening database of homogeneous,
matched-equilibrium PatchyLJ toy state points.

    python3 collect.py $RUNS_ROOT/patchylj/stage1-grid [$RUNS_ROOT/patchylj/stage1-size ...] \\
        [--database screening.json] [--update-results] [--plots]

Per state point (series, D, B, T*, rho*, N; replicas averaged, standard
error over replicas) from the production of every run:

  composition  f_d (molecules in dimers), x_M, x_D (species fractions),
               x_agg (molecules in clusters of 3 or more), K = [D]/[M]^2
               (sigma^3) and K / K_pair, the dilute two-body K of the same
               potential (scripts/pair_integrals.py, shifted-force tail):
               the non-ideality of the composition
  structure    g(R) of the centres (written per point to g_of_r/), the
               structure factor S(k_min), the cell dispersion index, the
               largest linked group, their drift over the production
  state        p* = p sigma^3 / eps, Z = p V / (N_species k T) against the
               nonbonded second virial 1 + B2_nb rho_species, u per molecule
  bonds        the distance series: the fraction of R < R_c "bonds" whose
               pair energy lies above the chemical threshold (shelf
               contacts) from the bond-energy histograms

and the flags

  homogeneous  S(k_min) < 4, dispersion < 4, |drift of S(k_min)| < 1.5
               (--s-max, --dispersion-max, --drift-max)
  matched      K within --match-tol (default 10 %) of the median K of the
               barriers of the same D, T*, rho*, N
  useful       0.1 <= f_d <= 0.9 and x_agg <= 0.05 (--fd-range, --agg-max)
  suitable     all three: the state points stage 2 and 3 may use

The database (--database, default <first campaign>/screening.json; with
--update-results also runs/patchylj/stage1-screening/screening_database.json) holds
every point and, per D and T*, the densities at which every barrier is
suitable, with the recommended one (the densest: the most reaction
events per molecule). K_pair is the
two-body K of the PatchyLJ toy (scripts/pair_integrals.py, the
shifted-force tail on the core).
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
sys.path.insert(0, str(HERE.parents[2] / "scripts"))
import analysis as an  # noqa: E402
import results  # noqa: E402
import structure  # noqa: E402

KB = 1.380649e-23
SIGMA_M = an.SIGMA_A * 1e-10
EPS_K = an.EPSILON_K
_PAIR = {}


def pair_prediction(spec, t_star):
    """K, B2_nb, dH_diss of the two-body problem at T* (shifted-force)."""
    key = (spec, round(t_star, 6))
    if key not in _PAIR:
        try:
            import pair_integrals as pi
            _PAIR[key] = pi.describe(spec, t_star, "shifted-force")
        except (ImportError, SystemExit, ValueError, KeyError) as e:  # a missing knots file, no numpy
            print(f"pair integrals of {spec}: {e}", file=sys.stderr)
            _PAIR[key] = {}
    return _PAIR[key]


def first_row(path):
    t = an.table(path)
    if t is None:
        return None
    return {k: float(v[0]) for k, v in t.items()}


def loose_fraction(run_dir, threshold_k):
    """Of the R < R_c bonds of a distance-criterion run, the fraction with a
    pair energy above `threshold_k` (the bond-energy histograms)."""
    t = an.table(Path(run_dir) / "cluster_bond_energies.production.csv")
    if t is None or "energy_K" not in t:
        return float("nan")
    e = t["energy_K"]
    bonds = t["dimer_bonds"] + t["cluster_bonds"]
    total = bonds.sum()
    return float(bonds[e > threshold_k].sum() / total) if total > 0 else float("nan")


def run_values(run_dir, meta, args):
    cl = first_row(run_dir / "clusters.production.csv")
    av = first_row(run_dir / "averages.production.csv")
    if cl is None or av is None:
        return None
    n = cl["molecules"]
    sizes = {k: cl[f"clusters_of_{k}"] for k in range(1, 6)}
    sizes[6] = cl.get("clusters_of_6_or_more", 0.0)
    species = sum(sizes.values())
    volume = n / meta["rho"]  # sigma^3
    agg = sum(k * v for k, v in sizes.items() if k >= 3) / n  # (6 counts as 6: a lower bound)
    nm, nd = sizes[1] / volume, sizes[2] / volume
    t = meta["temperature_K"]
    p_star = av["pressure_Pa"] * SIGMA_M ** 3 / (EPS_K * KB)
    rho_species = species / volume
    out = {
        "f_d": cl["dimer_fraction"],
        "x_M": sizes[1] / species, "x_D": sizes[2] / species, "x_agg": agg,
        "K": nd / nm ** 2 if nm > 0 else float("nan"),
        "p_star": p_star,
        "Z_species": p_star / (rho_species * t / EPS_K),
        "u_per_molecule_eps": av["potential_energy_per_particle_K"] / EPS_K,
        "mean_bond_length_sigma": cl["mean_bond_length_A"] / an.SIGMA_A,
        "rho_species": rho_species,
    }
    if meta.get("criterion") == "distance":
        out["loose_bond_fraction"] = loose_fraction(run_dir, args.bond_energy_eps * EPS_K)
    frames = structure.production_frames(run_dir) if not args.no_frames else []
    if frames:
        h, _ = structure.homogeneity(frames)
        out.update({k: v for k, v in h.items() if not k.endswith("_max") or k in ("S_k1_max", "dispersion_max")})
        out["_g"] = structure.g_of_r(frames)
    return out


def label(m):
    """The model group of a run or row: the constant-K family (K5) or the
    depth label of the toys (D=4)."""
    return m.get("family") or f"D={m['D']:g}"


def point_key(m):
    return (m["series"], label(m), m["B"], round(m["T_star"], 6), m["rho"], m["n"])


def mean_err(values):
    v = np.array([x for x in values if x is not None and np.isfinite(x)], float)
    if v.size == 0:
        return float("nan"), float("nan")
    return float(v.mean()), (float(v.std(ddof=1) / math.sqrt(v.size)) if v.size > 1 else float("nan"))


def collect(campaigns, args):
    points = defaultdict(list)
    meta_of = {}
    for camp in campaigns:
        man = an.manifest(camp)
        for run, meta in man["runs"].items():
            if meta["rho"] > getattr(args, "rho_max", math.inf) + 1e-12:  # dilute.py: the dilute points only
                continue
            d = Path(camp) / run
            if an.status(d) not in ("completed", "interrupted"):
                continue
            vals = run_values(d, meta, args)
            if vals is None:
                continue
            key = point_key(meta)
            points[key].append(vals)
            meta_of[key] = meta
    rows = []
    for key, runs in sorted(points.items()):
        meta = meta_of[key]
        row = {"series": key[0], "group": key[1], "D": meta.get("D"), "family": meta.get("family"), "B": key[2],
               "T_star": key[3], "rho": key[4], "n": key[5],
               "replicas": len(runs), "model": meta["model"], "spec": meta.get("spec")}
        for name in runs[0]:
            if name.startswith("_"):
                continue
            row[name], row[name + "_err"] = mean_err([r.get(name) for r in runs])
        pair = pair_prediction(meta.get("spec") or f"patchy:D={meta['D']:g},B={key[2]:g}", key[3])
        row["K_pair"] = pair.get("K", float("nan"))
        row["K_over_K_pair"] = row["K"] / row["K_pair"] if row["K_pair"] else float("nan")
        row["B2_nb"] = pair.get("B2_nb", float("nan"))
        row["Z_B2"] = 1.0 + row["B2_nb"] * row["rho_species"]
        row["dH_diss_kT"] = pair.get("dH_diss_kT", float("nan"))
        gs = [r["_g"] for r in runs if "_g" in r]
        if gs:
            row["_g"] = (gs[0][0], np.mean([g[1] for g in gs if len(g[1]) == len(gs[0][1])], axis=0))
        rows.append(row)
    flag(rows, args)
    return rows


def flag(rows, args):
    # The minimum barriers are matched against the grid barriers of their D.
    groups = defaultdict(list)
    for r in rows:
        series = "grid" if r["series"] == "minimum" else r["series"]
        groups[(series, r["group"], r["T_star"], r["rho"], r["n"])].append(r)
    for group in groups.values():
        ks = [r["K"] for r in group if np.isfinite(r["K"])]
        median = float(np.median(ks)) if ks else float("nan")
        for r in group:
            r["K_spread_over_B"] = (max(ks) / min(ks) - 1.0) if len(ks) > 1 and min(ks) > 0 else float("nan")
            r["matched"] = bool(abs(r["K"] / median - 1.0) <= args.match_tol) if ks else False
    th = {"S_k1": args.s_max, "dispersion": args.dispersion_max, "S_k1_drift": args.drift_max}
    for r in rows:
        r["homogeneous"] = structure.is_homogeneous(
            {k: r.get(k) for k in ("S_k1", "dispersion", "S_k1_drift")}, th) if "S_k1" in r else None
        r["useful"] = bool(args.fd_range[0] <= r["f_d"] <= args.fd_range[1] and r["x_agg"] <= args.agg_max)
        r["suitable"] = bool(r["homogeneous"] and r["matched"] and r["useful"])


def selection(rows):
    """Per D and T* (grid-like series): the densities where every barrier is
    suitable, and the recommended (densest) one."""
    out = {}
    by = defaultdict(lambda: defaultdict(list))
    for r in rows:
        if r["series"] in ("distance",):
            continue
        by[(r["series"], r["group"], r["T_star"], r["n"])][r["rho"]].append(r)
    for (series, group, t_star, n), dens in sorted(by.items()):
        ok = sorted(rho for rho, rs in dens.items() if rs and all(x["suitable"] for x in rs))
        first = next(iter(dens.values()))[0]
        out[f"{series}/{group}/T*={t_star:g}/N={n}"] = {
            "series": series, "group": group, "D": first.get("D"), "family": first.get("family"), "T_star": t_star,
            "n": n, "suitable_densities": ok,
            "recommended_density": ok[-1] if ok else None,
            "barriers": sorted({x["B"] for rs in dens.values() for x in rs}),
        }
    return out


COLUMNS = ["series", "D", "B", "T_star", "rho", "n", "replicas", "f_d", "x_agg", "K", "K_over_K_pair",
           "K_spread_over_B", "S_k1", "dispersion", "S_k1_drift", "largest_group", "Z_species", "Z_B2",
           "loose_bond_fraction", "homogeneous", "matched", "useful", "suitable"]


def cell(r, name):
    v = r.get(name)
    if isinstance(v, bool) or v is None:
        return {True: "yes", False: "no", None: "-"}[v]
    if isinstance(v, str):
        return v
    e = r.get(name + "_err")
    return an.pm(v, e) if e is not None and np.isfinite(e) else an.fmt(v, 4)


def report(rows, sel):
    cols = [("group" if c == "D" else c) for c in COLUMNS] if any(r.get("family") for r in rows) else COLUMNS
    lines = [results.md_table(cols, [[cell(r, c) for c in cols] for r in rows])]
    lines.append("")
    lines.append("Densities at which every barrier is suitable (homogeneous, matched, useful):")
    lines.append("")
    for key, s in sel.items():
        lines.append(f"- {key}: {s['suitable_densities'] or 'none'}; recommended rho* = {s['recommended_density']}")
    return "\n".join(lines)


def plots(rows, out_dir):
    plt = an.maybe_pyplot()
    if plt is None:
        print("matplotlib missing: no plots", file=sys.stderr)
        return
    out_dir.mkdir(parents=True, exist_ok=True)
    grid = [r for r in rows if r["series"] in ("grid", "size", "hot")]
    for series in sorted({r["series"] for r in grid}):
        rs = [r for r in grid if r["series"] == series]
        fig, axes = plt.subplots(1, 3, figsize=(13, 4))
        for (grp, t_star), group in sorted(_by(rs, ("group", "T_star")).items()):
            for b, g in sorted(_by(group, ("B",)).items()):
                g = sorted(g, key=lambda r: r["rho"])
                rho = [r["rho"] for r in g]
                lab = f"{grp} B={b[0]:g} T*={t_star:g}"
                axes[0].plot(rho, [r["f_d"] for r in g], "o-", label=lab)
                axes[1].plot(rho, [r["K_over_K_pair"] for r in g], "o-", label=lab)
                axes[2].plot(rho, [r.get("S_k1", np.nan) for r in g], "o-", label=lab)
        for ax, yl in zip(axes, ["dimer fraction f_d", "K / K_pair", "S(k_min)"]):
            ax.set_xscale("log")
            ax.set_xlabel("rho*")
            ax.set_ylabel(yl)
        axes[2].axhline(structure.THRESHOLDS["S_k1"], color="k", ls=":")
        axes[0].legend(fontsize=6)
        fig.tight_layout()
        fig.savefig(out_dir / f"screening-{series}.png", dpi=150)
        plt.close(fig)
    for r in rows:
        if "_g" in r:
            fig, ax = plt.subplots(figsize=(5, 3.5))
            ax.plot(*r["_g"])
            ax.set_xlabel("R / sigma")
            ax.set_ylabel("g(R)")
            ax.set_yscale("log")
            ax.set_title(f"{r['series']} {r['group']} B={r['B']:g} rho*={r['rho']:g} N={r['n']}")
            fig.tight_layout()
            fig.savefig(out_dir / f"g-{r['series']}-{tag(r)}-B{r['B']:g}-T{r['T_star']:g}-rho{r['rho']:g}-n{r['n']}.png",
                        dpi=120)
            plt.close(fig)


def _by(rows, keys):
    """The rows grouped by the tuple of their `keys`."""
    out = defaultdict(list)
    for r in rows:
        out[tuple(r[k] for k in keys)].append(r)
    return out


def tag(r):
    """The group in a file name: K5, or D4 for the toys."""
    return r["group"].replace("=", "")


def write_g(rows, out_dir):
    out_dir.mkdir(parents=True, exist_ok=True)
    for r in rows:
        if "_g" in r:
            name = f"{r['series']}-{tag(r)}-B{r['B']:g}-T{r['T_star']:g}-rho{r['rho']:g}-n{r['n']}.csv"
            an.write_csv(out_dir / name, ["R_sigma", "g"], list(zip(*r["_g"])))


def options(ap):
    """The screening criteria and the trajectory switch (shared with dilute.py)."""
    ap.add_argument("--match-tol", type=float, default=0.10)
    ap.add_argument("--fd-range", type=float, nargs=2, default=[0.1, 0.9])
    ap.add_argument("--agg-max", type=float, default=0.05)
    ap.add_argument("--s-max", type=float, default=structure.THRESHOLDS["S_k1"])
    ap.add_argument("--dispersion-max", type=float, default=structure.THRESHOLDS["dispersion"])
    ap.add_argument("--drift-max", type=float, default=structure.THRESHOLDS["S_k1_drift"])
    ap.add_argument("--bond-energy-eps", type=float, default=-3.0,
                    help="the chemical threshold the distance series is judged by (epsilon)")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("campaigns", nargs="+")
    ap.add_argument("--database", help="the database JSON (default <first campaign>/screening.json)")
    ap.add_argument("--update-results", action="store_true",
                    help="write RESULTS.md and runs/patchylj/stage1-screening/screening_database.json")
    ap.add_argument("--plots", action="store_true")
    ap.add_argument("--no-frames", action="store_true", help="skip the trajectory analysis (fast)")
    options(ap)
    ap.add_argument("--results-dir", help="where --update-results writes RESULTS.md and the database "
                                          "(default: next to this script)")
    args = ap.parse_args()
    camps = [Path(c) for c in args.campaigns]
    rows = collect(camps, args)
    if not rows:
        sys.exit("no finished runs")
    sel = selection(rows)
    text = report(rows, sel)
    print(text)
    first = camps[0]
    write_g(rows, first / "g_of_r")
    flat = [{k: v for k, v in r.items() if not k.startswith("_")} for r in rows]
    database = {"stage": 1, "campaigns": [str(c) for c in camps],
                "criteria": {"match_tol": args.match_tol, "fd_range": args.fd_range, "agg_max": args.agg_max,
                             "S_k1_max": args.s_max, "dispersion_max": args.dispersion_max,
                             "S_k1_drift_max": args.drift_max},
                "points": flat, "selection": sel}
    path = Path(args.database) if args.database else first / "screening.json"
    path.write_text(json.dumps(database, indent=1, default=float) + "\n")
    print(f"{path}: {len(flat)} state points")
    an.write_csv(first / "screening.csv", list(flat[0].keys()), [[r.get(k) for k in flat[0]] for r in flat])
    if args.plots:
        plots(rows, first / "plots")
    if args.update_results:
        pilot = first.name.endswith("-pilot")
        name = "screening_database-pilot.json" if pilot else "screening_database.json"
        where = Path(args.results_dir) if args.results_dir else HERE
        (where / name).write_text(json.dumps(database, indent=1, default=float) + "\n")
        results.update(where / "RESULTS.md", "screening", text, first)


if __name__ == "__main__":
    main()
