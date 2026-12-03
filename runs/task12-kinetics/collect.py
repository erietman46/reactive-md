#!/usr/bin/env python3
"""Gather the replicas of task 12 into per-model kinetics (means and standard errors).

    python3 collect.py /scratch/$USER/no2-runs/task12-kinetics

Reads every run directory <root>/<model>/r<NN>/ that make_inputs.py wrote
(its stdout.txt and production CSV tables) and <root>/<model>/model.json,
reduces each run to one row, and per model prints the mean +- standard
error over the completed replicas (std / sqrt(n)). Writes

  <root>/runs.csv              one row per run
  <root>/summary.csv           one row per model: <column>_mean, <column>_sem,
                               the replicas and the model's targets
  <root>/waiting_times/<model>.csv
                               the dimer lifetimes and monomer waiting times of
                               all completed replicas pooled: lower_fs, upper_fs,
                               per kind the count, density per fs and survival

Per run (production stage; reduced units sigma, epsilon, tau = sigma
sqrt(m / epsilon); the rates are those of cluster_events, whose
definitions are in docs/cluster-sampling.md):
  T_K               mean temperature
  f_d               dimer fraction 2 N_2 / N (hard cut-off)
  assoc, dissoc     committed association and dissociation events
  assoc_per_mol_ps  associations per molecule per ps
  k_d_per_ps        dissociation rate constant: dissociations per pair time
  k_a_A3_per_ps     association rate constant of d[D]/dt = k_a [M]^2 - k_d [D]
  k_d_red, k_a_red  the same in units of 1 / tau and sigma^3 / tau
  K_kin_red         k_a / k_d in sigma^3: the kinetic equilibrium constant,
                    to compare with the model's K_n (its dilute association
                    constant; the two differ by the finite density and the
                    different bond criteria)
  lifetime_fs       mean committed-dimer lifetime 1 / k_d (pair time per dissociation)
  lifetime_whole_fs mean of the lifetimes seen whole (biased short when runs
                    are not much longer than the lifetimes)
  wait_fs           mean monomer waiting time (seen whole)
  tau_r_fs          integrated relaxation time of the dimer fraction, to the
                    first zero of C_f (cluster_relaxation)
  tau_r_red         the same in tau
  tau_rate_fs       1 / (k_d + 4 k_a [M]), the relaxation the rates predict
  runs_over_tau_r   production length / tau_r: below 20 (or C_f not decayed,
                    counted in `short`) the run is too short for the
                    reaction, and its rates and f_d are not converged
"""

import csv
import json
import math
import re
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True  # no __pycache__ in runs/
from model import SIGMA_A, tau_fs  # noqa: E402

MIN_RUNS_OVER_TAU = 20.0  # as the code's cluster_relaxation check
COLUMNS = [
    "T_K",
    "f_d",
    "assoc",
    "dissoc",
    "assoc_per_mol_ps",
    "k_d_per_ps",
    "k_a_A3_per_ps",
    "k_d_red",
    "k_a_red",
    "K_kin_red",
    "lifetime_fs",
    "lifetime_whole_fs",
    "wait_fs",
    "tau_r_fs",
    "tau_r_red",
    "tau_rate_fs",
    "runs_over_tau_r",
]
PRINTED = ["f_d", "assoc", "k_d_red", "k_a_red", "K_kin_red", "lifetime_fs", "wait_fs", "tau_r_red", "runs_over_tau_r"]
TARGETS = ["D", "B", "K_n", "R_h", "temperature_K"]


def read_table(path):
    """A CSV table as a dict of float arrays, one per column."""
    with open(path, newline="") as f:
        reader = csv.reader(f)
        names = next(reader)
        rows = list(reader)
    return {k: np.array([float(r[i]) for r in rows]) for i, k in enumerate(names)}


def mean_row(path):
    """The `mean` row of a block-averaged table, box 1."""
    with open(path, newline="") as f:
        for r in csv.DictReader(f):
            if r["statistic"] == "mean" and r["box"] == "1":
                return {k: float(v) for k, v in r.items() if k != "statistic"}
    raise ValueError(f"{path}: no mean row")


def run_row(d):
    """One run directory reduced to its numbers (NaN where missing)."""
    row = dict.fromkeys(COLUMNS, math.nan)
    stdout = (d / "stdout.txt").read_text() if (d / "stdout.txt").exists() else ""
    m = re.search(r"^status\s*:\s*(\w+)", stdout, re.MULTILINE)
    row["status"] = m.group(1) if m else "missing"
    row["short"] = 0
    if row["status"] == "missing":
        return row
    tau_ps = tau_fs() / 1000
    row["T_K"] = mean_row(d / "averages.production.csv")["temperature_K"]
    row["f_d"] = mean_row(d / "clusters.production.csv")["dimer_fraction"]
    ev = {k: v[0] for k, v in read_table(d / "cluster_events.production.csv").items()}
    row["assoc"], row["dissoc"] = ev["associations"], ev["dissociations"]
    row["assoc_per_mol_ps"] = ev["association_rate_per_molecule_per_ps"]
    row["k_d_per_ps"] = ev["dissociation_rate_constant_per_ps"]
    row["k_a_A3_per_ps"] = ev["association_rate_constant_A3_per_ps"]
    row["k_d_red"] = row["k_d_per_ps"] * tau_ps
    row["k_a_red"] = row["k_a_A3_per_ps"] * tau_ps / SIGMA_A**3
    row["K_kin_red"] = ev["kinetic_equilibrium_constant_A3"] / SIGMA_A**3
    row["lifetime_fs"] = ev["dimer_lifetime_fs"]
    row["lifetime_whole_fs"] = ev["mean_completed_lifetime_fs"]
    row["wait_fs"] = ev["mean_monomer_wait_fs"]
    row["tau_rate_fs"] = ev["rate_relaxation_time_fs"]
    relaxation = {k: v[0] for k, v in read_table(d / "cluster_relaxation.production.csv").items()}
    row["tau_r_fs"] = relaxation["relaxation_time_fs"]
    row["tau_r_red"] = row["tau_r_fs"] / tau_fs()
    row["runs_over_tau_r"] = relaxation["stage_over_relaxation_time"]
    decayed = relaxation["decayed"] == 1
    row["short"] = int(not decayed or not row["runs_over_tau_r"] >= MIN_RUNS_OVER_TAU)
    return row


def mean_sem(values):
    v = np.asarray(values, dtype=float)
    v = v[np.isfinite(v)]
    mean = v.mean() if len(v) else math.nan
    sem = v.std(ddof=1) / math.sqrt(len(v)) if len(v) > 1 else math.nan
    return mean, sem


def fmt(mean, sem):
    if not np.isfinite(mean):
        return "-"
    if not np.isfinite(sem) or sem == 0:
        return f"{mean:.3g}"
    return f"{mean:.3g} +- {sem:.2g}"


def pooled_waiting_times(dirs):
    """The waiting-time tables of `dirs` summed bin by bin (the bins are the
    same geometric sequence in every run of one time step and frequency):
    rows (lower_fs, upper_fs, lifetimes, lifetime density, survival, waits,
    wait density, survival)."""
    counts = {}
    for d in dirs:
        t = read_table(d / "cluster_waiting_times.production.csv")
        for lo, hi, n_life, n_wait in zip(t["lower_fs"], t["upper_fs"], t["dimer_lifetimes"], t["monomer_waits"]):
            c = counts.setdefault((lo, hi), [0.0, 0.0])
            c[0] += n_life
            c[1] += n_wait
    bins = sorted(counts)
    rows = []
    totals = [sum(counts[b][k] for b in bins) for k in range(2)]
    remaining = list(totals)
    for lo, hi in bins:
        row = [lo, hi]
        for k in range(2):
            n = counts[(lo, hi)][k]
            density = n / (totals[k] * (hi - lo)) if totals[k] else math.nan
            survival = remaining[k] / totals[k] if totals[k] else math.nan
            row += [n, density, survival]
            remaining[k] -= n
        rows.append(row)
    return rows


def print_table(summary):
    head = ["model", "done", "short", *PRINTED]
    lines = [head]
    for s in summary:
        lines.append(
            [s["model"], f"{s['completed']}/{s['runs']}", str(s["short"])]
            + [fmt(s[f"{c}_mean"], s[f"{c}_sem"]) for c in PRINTED]
        )
    widths = [max(len(line[i]) for line in lines) for i in range(len(head))]
    for line in lines:
        print("  ".join(x.rjust(w) for x, w in zip(line, widths)))


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    root = Path(sys.argv[1])
    runs = []
    for d in sorted(root.glob("*/r*/")):
        if not re.fullmatch(r"r\d+", d.name) or not (d / "input.json").exists():
            continue
        row = {"model": d.parent.name, "replica": int(d.name[1:]), "dir": d}
        try:
            row.update(run_row(d))
        except (OSError, ValueError, KeyError, IndexError, StopIteration) as err:
            row.update(dict.fromkeys(COLUMNS, math.nan), status=f"unreadable ({err})", short=0)
        runs.append(row)
    if not runs:
        sys.exit(f"collect.py: no run directories under {root}")

    keys = ["model", "replica", "status", "short", *COLUMNS]
    with open(root / "runs.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys, extrasaction="ignore")
        w.writeheader()
        w.writerows(runs)

    summary = []
    (root / "waiting_times").mkdir(exist_ok=True)
    for name in sorted({r["model"] for r in runs}):
        rs = [r for r in runs if r["model"] == name]
        done = [r for r in rs if r["status"] == "completed"]
        s = {"model": name, "runs": len(rs), "completed": len(done), "short": sum(r["short"] for r in done)}
        model_file = root / name / "model.json"
        model = json.loads(model_file.read_text()) if model_file.exists() else {}
        s.update({f"target_{k}": model.get(k, math.nan) for k in TARGETS})
        for c in COLUMNS:
            s[f"{c}_mean"], s[f"{c}_sem"] = mean_sem([r[c] for r in done])
        summary.append(s)
        if done:
            rows = pooled_waiting_times([r["dir"] for r in done])
            with open(root / "waiting_times" / f"{name}.csv", "w", newline="") as f:
                w = csv.writer(f)
                w.writerow(
                    [
                        "lower_fs",
                        "upper_fs",
                        "dimer_lifetimes",
                        "dimer_lifetime_density_per_fs",
                        "dimer_survival",
                        "monomer_waits",
                        "monomer_wait_density_per_fs",
                        "monomer_survival",
                    ]
                )
                w.writerows([f"{x:.6g}" for x in row] for row in rows)

    with open(root / "summary.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(summary[0]))
        w.writeheader()
        w.writerows(summary)

    print(f"{root}: {len(runs)} runs, {sum(s['completed'] for s in summary)} completed\n")
    print_table(summary)
    print(
        f"\nshort: completed replicas shorter than {MIN_RUNS_OVER_TAU:g} tau_r (or whose C_f never decayed): "
        "lengthen them (make_inputs.py --production-tau MODEL=TAU) before using their rates"
    )
    print("targets (K_n in sigma^3, B and D in kT at T* = 1) and all columns: summary.csv; per run: runs.csv")


if __name__ == "__main__":
    main()
