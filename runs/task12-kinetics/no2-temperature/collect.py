#!/usr/bin/env python3
"""Reduce the NO2 high-temperature kinetics (make_inputs.py) to Arrhenius lines.

    python3 collect.py OUT_DIR

Per completed run of OUT_DIR/md/ the numbers of the task 12 campaign
(../collect.py: run_row; the rate constants of cluster_events, whose
definitions are in docs/cluster-sampling.md), plus the drift of the
conserved energy of the NVE production in kT per molecule per ns.

Per state point (T, rho*) the mean +- standard error over the replicas of
ln k_d (k_d in 1/ps) and ln k_a (k_a in A^3/ps), each replica's own
logarithm, and of f_d, the event counts, the lifetimes, the waiting
times and tau_r. A replica without a dissociation (or an association)
has no logarithm: it is counted, and its state is flagged.

Per density, the Arrhenius fit ln k = ln A - E_a / (R T) of the state
means, weighted by their standard errors (unweighted when a state has
fewer than two replicas): E_a in kJ/mol and in kT at 300 K, ln A, and
their standard errors; then ln k at 300 K with its error from the
covariance of the fit. That is an EXTRAPOLATION beyond the temperatures
measured: it holds only if the mechanism and the barrier do not change
between 300 K and the lowest temperature run.

For the pilot (make_inputs.py --pilot): the dissociations per replica it
saw and those to expect in the 20 ns of the full runs.

Writes OUT_DIR/runs.csv, OUT_DIR/states.csv and OUT_DIR/arrhenius.csv.
"""

import csv
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True  # no __pycache__ in runs/
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from collect import COLUMNS, mean_sem, read_table, run_row  # noqa: E402  (../collect.py)

R_KJ_PER_MOL_K = 8.314462618e-3
T_EXTRAPOLATE_K = 300.0
FULL_PRODUCTION_NS = 20.0  # make_inputs.py, the full runs
RATES = {"k_d": "k_d_per_ps", "k_a": "k_a_A3_per_ps"}


def state_of(name):
    """(T, rho*) of a run name T<T>_rho<rho>_r<k>."""
    t, rho, _ = name.split("_")
    return float(t[1:]), float(rho[3:])


def energy_drift(run, t):
    """The drift of the conserved energy of the production, kT per molecule per ns."""
    s = read_table(run / "samples.production.csv")
    time_ns = s["cycle"] * read_dt_fs(run) * 1e-6
    if len(time_ns) < 3:
        return math.nan
    slope = np.polyfit(time_ns, s["conserved_energy_per_particle_box1_K"], 1)[0]
    return slope / t


def read_dt_fs(run):
    return json.loads((run / "input.json").read_text())["MolecularDynamics"]["TimeStep"]


def production_ns(run):
    d = json.loads((run / "input.json").read_text())
    return d["NumberOfCycles"] * d["MolecularDynamics"]["TimeStep"] * 1e-6


def arrhenius(points):
    """The weighted fit of ln k = ln A - (E_a / R) (1 / T) to points (T, ln k,
    sem): E_a (kJ/mol), ln A, their standard errors and the extrapolation
    to T_EXTRAPOLATE_K, or None with fewer than two temperatures."""
    points = [(t, y, s) for t, y, s in points if math.isfinite(y)]
    if len(points) < 2:
        return None
    x = np.array([1.0 / t for t, _, _ in points])
    y = np.array([y for _, y, _ in points])
    sems = np.array([s for _, _, s in points])
    weighted = bool(np.all(np.isfinite(sems)) and np.all(sems > 0))
    w = 1.0 / sems**2 if weighted else np.ones_like(x)
    a = np.vstack([np.ones_like(x), x]).T
    cov = np.linalg.inv(a.T @ (w[:, None] * a))
    intercept, slope = cov @ (a.T @ (w * y))
    if not weighted:
        # unknown errors: scale by the scatter about the line
        dof = len(x) - 2
        cov = cov * (np.sum((y - intercept - slope * x) ** 2) / dof if dof > 0 else math.nan)
    x0 = 1.0 / T_EXTRAPOLATE_K
    y0 = intercept + slope * x0
    y0_var = cov[0, 0] + 2 * x0 * cov[0, 1] + x0**2 * cov[1, 1]
    return {
        "temperatures": len(points),
        "weighted": int(weighted),
        "E_a_kJ_per_mol": -slope * R_KJ_PER_MOL_K,
        "E_a_kJ_per_mol_sem": math.sqrt(cov[1, 1]) * R_KJ_PER_MOL_K,
        "E_a_kT300": -slope / T_EXTRAPOLATE_K,
        "E_a_kT300_sem": math.sqrt(cov[1, 1]) / T_EXTRAPOLATE_K,
        "ln_A": intercept,
        "ln_A_sem": math.sqrt(cov[0, 0]),
        "ln_k_300K_extrapolated": y0,
        "ln_k_300K_extrapolated_sem": math.sqrt(y0_var),
    }


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    root = Path(sys.argv[1])
    runs = []
    for name in (root / "tasks_md.txt").read_text().split():
        run = root / "md" / name
        t, rho = state_of(name)
        row = {"name": name, "T_target_K": t, "rho": rho, **run_row(run)}
        if row["status"] == "completed":
            row["drift_kT_per_ns"] = energy_drift(run, t)
            row["production_ns"] = production_ns(run)
            for k, column in RATES.items():
                row[f"ln_{k}"] = math.log(row[column]) if row[column] > 0 else math.nan
        runs.append(row)
    done = [r for r in runs if r["status"] == "completed"]
    for r in runs:
        if r["status"] != "completed":
            print(f"md/{r['name']}: {r['status']}, skipped")
    if not done:
        sys.exit("collect.py: no completed runs")

    extra = ["drift_kT_per_ns", "production_ns", "ln_k_d", "ln_k_a"]
    keys = ["name", "T_target_K", "rho", "status", "short", *COLUMNS, *extra]
    with open(root / "runs.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys, extrasaction="ignore", restval="")
        w.writeheader()
        w.writerows(runs)

    states = defaultdict(list)
    for r in done:
        states[(r["T_target_K"], r["rho"])].append(r)
    quantities = [
        "ln_k_d",
        "ln_k_a",
        "f_d",
        "assoc",
        "dissoc",
        "lifetime_fs",
        "wait_fs",
        "tau_r_fs",
        "runs_over_tau_r",
        "T_K",
        "drift_kT_per_ns",
    ]
    summary = []
    for (t, rho), rows in sorted(states.items()):
        s = {"T_target_K": t, "rho": rho, "replicas": len(rows), "short": sum(r["short"] for r in rows)}
        s["no_dissociation"] = sum(1 for r in rows if not math.isfinite(r["ln_k_d"]))
        s["no_association"] = sum(1 for r in rows if not math.isfinite(r["ln_k_a"]))
        for q in quantities:
            s[q], s[f"{q}_sem"] = mean_sem([r[q] for r in rows])
        s["dissoc_per_ns"] = s["dissoc"] / np.mean([r["production_ns"] for r in rows])
        summary.append(s)
    columns = ["T_target_K", "rho", "replicas", "short", "no_dissociation", "no_association", "dissoc_per_ns"]
    columns += [c for q in quantities for c in (q, f"{q}_sem")]
    with open(root / "states.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=columns)
        w.writeheader()
        w.writerows(summary)

    def pm(m, s, digits=3):
        return f"{m:.{digits}g} +- {s:.2g}" if math.isfinite(s) else f"{m:.{digits}g}"

    print(f"{root}: {len(done)} of {len(runs)} runs completed\n")
    print(
        "   T K   rho*  n  f_d            dissoc/run  per ns   ln k_d (1/ps)    ln k_a (A^3/ps)  "
        "tau_r/run  drift kT/ns  flags"
    )
    for s in summary:
        flags = []
        if s["short"]:
            flags.append(f"{s['short']} short")
        if s["no_dissociation"] or s["no_association"]:
            flags.append(f"{s['no_dissociation']}/{s['no_association']} without dissociation/association")
        print(
            f"{s['T_target_K']:6g} {s['rho']:6g} {s['replicas']:2d}  {pm(s['f_d'], s['f_d_sem']):13}  "
            f"{s['dissoc']:10.4g}  {s['dissoc_per_ns']:6.3g}   {pm(s['ln_k_d'], s['ln_k_d_sem']):15}  "
            f"{pm(s['ln_k_a'], s['ln_k_a_sem']):15}  {s['runs_over_tau_r']:9.3g}  "
            f"{s['drift_kT_per_ns']:11.2e}  {'; '.join(flags)}"
        )
    print(
        f"\nexpected dissociations per replica in the {FULL_PRODUCTION_NS:g} ns of the full runs: "
        + ", ".join(
            f"{s['T_target_K']:g} K rho* {s['rho']:g}: {s['dissoc_per_ns'] * FULL_PRODUCTION_NS:.0f}" for s in summary
        )
        + " (some hundred per replica give ln k_d to a few per cent)"
    )

    fits = []
    for rho in sorted({s["rho"] for s in summary}):
        for k in RATES:
            points = [(s["T_target_K"], s[f"ln_{k}"], s[f"ln_{k}_sem"]) for s in summary if s["rho"] == rho]
            fit = arrhenius(points)
            if fit is None:
                print(f"\nrho* {rho:g}, {k}: fewer than two temperatures, no Arrhenius fit")
                continue
            fits.append({"rho": rho, "rate": k, **fit})
            unit = "1/ps" if k == "k_d" else "A^3/ps"
            print(
                f"\nrho* {rho:g}, {k} ({unit}), {fit['temperatures']} temperatures"
                f"{'' if fit['weighted'] else ' (unweighted)'}: "
                f"E_a = {pm(fit['E_a_kJ_per_mol'], fit['E_a_kJ_per_mol_sem'])} kJ/mol "
                f"= {pm(fit['E_a_kT300'], fit['E_a_kT300_sem'])} kT(300 K), "
                f"ln A = {pm(fit['ln_A'], fit['ln_A_sem'], 4)}"
            )
            y0, e0 = fit["ln_k_300K_extrapolated"], fit["ln_k_300K_extrapolated_sem"]
            print(
                f"  EXTRAPOLATED to {T_EXTRAPOLATE_K:g} K (not measured): ln {k} = {pm(y0, e0, 4)}, "
                f"{k} = {math.exp(y0):.3g} {unit} (one standard error: {math.exp(y0 - e0):.3g} to "
                f"{math.exp(y0 + e0):.3g})" + (f"; lifetime 1/k_d = {1e-12 / math.exp(y0):.3g} s" if k == "k_d" else "")
            )
    if fits:
        with open(root / "arrhenius.csv", "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(fits[0]))
            w.writeheader()
            w.writerows(fits)
    print(f"\nwrote {root / 'runs.csv'}, {root / 'states.csv'}" + (f", {root / 'arrhenius.csv'}" if fits else ""))


if __name__ == "__main__":
    main()
