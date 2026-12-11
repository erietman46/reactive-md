#!/usr/bin/env python3
"""Task 10: the checks of the stress tensor.

    python3 collect.py $RUNS_ROOT/task10-stress [--update-results]

fluid (per model and density, over the seeds):
    the trace identity  tr(kinetic + core + patch + constraint) =
                        tr(kinetic_com + molecular_virial), worst relative
                        deviation over all samples;
    symmetry            the largest |P_ab - P_ba| of the site terms over the
                        largest |P_ab| (central forces: rounding);
    isotropy            the mean of the off-diagonal site components over
                        their block error (|z| <~ 2) and the mean normal
                        components (equal within errors);
    the terms           the mean pressure of each term, in bar and p*;
    the pressures       the mean site pressure from the tensor against the
                        molecular pressure of the samples.
ideal: P_mol V / (k_B T_trans) against N - 1 (the momentum is zero).
lj: the pressure of argon by NVE MD and by NVT MC (p*).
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
TERMS = ["kinetic", "kinetic_com", "core", "patch", "constraint", "molecular_virial"]
SITE = ["kinetic", "core", "patch", "constraint"]


def trace(t, term):
    return t[f"{term}_xx_Pa"] + t[f"{term}_yy_Pa"] + t[f"{term}_zz_Pa"]


def fluid(run_dir):
    t = a.table(run_dir / "stress_tensor.production.csv")
    if t is None or len(t["time_fs"]) < 20:
        return None
    site = sum(trace(t, x) for x in SITE)
    mol = trace(t, "kinetic_com") + trace(t, "molecular_virial")
    out = {"trace_dev": float(np.max(np.abs(site - mol)) / np.max(np.abs(site)))}
    asym = 0.0
    for term in ["kinetic", "core", "patch", "constraint"]:
        scale = max(np.max(np.abs(t[f"{term}_{c}_Pa"])) for c in ("xy", "xz", "yz", "xx")) or 1.0
        for ab in ("xy", "xz", "yz"):
            d = np.max(np.abs(t[f"{term}_{ab}_Pa"] - t[f"{term}_{ab[::-1]}_Pa"]))
            asym = max(asym, d / scale)
    out["asym"] = asym
    p = a.stress_series(t)
    zs = []
    for ab in ("xy", "xz", "yz"):
        m, e = a.block_average(p[ab], 10)
        zs.append(m / e if e > 0 else float("nan"))
    out["z_off"] = float(np.nanmax(np.abs(zs)))
    normals = [a.block_average(p[c], 10) for c in ("xx", "yy", "zz")]
    spread = max(n[0] for n in normals) - min(n[0] for n in normals)
    out["z_normal"] = spread / max(math.hypot(normals[0][1], normals[1][1]), 1e-300)
    out["terms_bar"] = {x: float(np.mean(trace(t, x)) / 3 / 1e5) for x in TERMS}
    out["p_site_bar"] = float(np.mean(site) / 3 / 1e5)
    s = a.table(run_dir / "samples.production.csv")
    out["p_mol_samples_bar"] = float(np.mean(s["pressure_box1_Pa"]) / 1e5) if s is not None else float("nan")
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("campaign")
    ap.add_argument("--update-results", action="store_true")
    args = ap.parse_args()
    camp = Path(args.campaign)
    groups = defaultdict(list)
    for run, meta in a.manifest(camp)["runs"].items():
        groups[(meta["series"], meta["model"], meta.get("method"), meta["rho"])].append((run, meta))

    fluid_rows, term_rows = [], []
    for (series, model, _, rho), items in sorted(groups.items()):
        if series != "fluid":
            continue
        rs = [r for r in (fluid(camp / run) for run, _ in items) if r]
        if not rs:
            continue
        fluid_rows.append([model, rho, len(rs), max(r["trace_dev"] for r in rs), max(r["asym"] for r in rs),
                           max(r["z_off"] for r in rs), max(r["z_normal"] for r in rs),
                           a.pm(*a.mean_sem([r["p_site_bar"] for r in rs]), 4),
                           a.pm(*a.mean_sem([r["p_mol_samples_bar"] for r in rs]), 4)])
        term_rows.append([model, rho] + [a.pm(*a.mean_sem([r["terms_bar"][x] for r in rs]), 4) for x in TERMS])
    fluid_header = ["model", "rho*", "seeds", "max trace deviation (rel)", "max asymmetry (rel)",
                    "max |z| off-diagonal mean", "max z normal spread", "P site (bar)", "P mol samples (bar)"]
    term_header = ["model", "rho*"] + [f"{x} (bar)" for x in TERMS]

    ideal_rows = []
    for (series, model, _, rho), items in groups.items():
        if series != "ideal":
            continue
        for run, meta in items:
            s = a.table(camp / run / "samples.production.csv")
            if s is None:
                continue
            n = meta["n"]
            volume = (n / rho) * (a.SIGMA_A * 1e-10) ** 3
            pv = np.mean(s["pressure_box1_Pa"]) * volume / (a.KB * np.mean(s["translational_temperature_box1_K"]))
            ideal_rows.append([run, n, f"{pv:.4f}", n - 1, f"{(pv - (n - 1)) / (n - 1):.2e}"])
    ideal_header = ["run", "N", "P_mol V / (k_B T_trans)", "N - 1", "relative deviation"]

    lj_rows = []
    pstar = 1.0 / (119.8 * a.KB / (3.405e-10) ** 3)
    for method in ("md", "mc"):
        vals = []
        for (series, model, m, rho), items in groups.items():
            if series == "lj" and m == method:
                for run, _ in items:
                    av = a.text_table(camp / run / "averages.production.csv")
                    mean = next((r for r in av if r.get("statistic") == "mean"), None)
                    if mean:
                        vals.append(float(mean["pressure_Pa"]) * pstar)
        if vals:
            lj_rows.append([method, len(vals), a.pm(*a.mean_sem(vals), 4)])
    lj_header = ["method", "seeds", "p* = p sigma^3 / epsilon"]

    for name, h, r in (("fluid", fluid_header, fluid_rows), ("terms", term_header, term_rows),
                       ("ideal", ideal_header, ideal_rows), ("lj", lj_header, lj_rows)):
        a.write_csv(camp / f"task10_{name}.csv", h, r)
        print(f"\n## {name}\n" + results.md_table(h, r))
        if args.update_results:
            results.update(HERE / "RESULTS.md", name, results.md_table(h, r), camp)


if __name__ == "__main__":
    main()
