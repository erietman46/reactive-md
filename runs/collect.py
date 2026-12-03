#!/usr/bin/env python3
"""Gather the replicas of a campaign into one summary table.

    python3 collect.py /scratch/$USER/no2-runs/campaign-A

Reads every run directory <root>/N<size>/<ensemble>_dt<dt>_r<replica>/
(its input.json, stdout.txt and production CSV tables), reduces each run
to one row of numbers, groups the runs by (size, ensemble, time step)
and prints the mean and the standard error over the completed replicas
(std / sqrt(n)). Writes

  <root>/runs.csv      one row per run
  <root>/summary.csv   one row per group: <column>_mean, <column>_sem
  <root>/energy/energy_N<size>_dt<dt>.dat
                       the conserved energy against time, for plotting
                       (plot_energy.gp): time_ps, then per ensemble the
                       replica mean and standard error of
                       E_conserved(t) - E_conserved(0), K per molecule

Per run (energies per molecule, in K):
  drift_K_per_ns   slope of the conserved energy against time, a
                   least-squares line through samples.production
  at_ratio         Allen and Tildesley's check of the integrator:
                   rms(E_conserved) / rms(E_kinetic), both fluctuations
                   about a fitted line (so a drift or a slow heating does
                   not count as fluctuation); NVE: E_conserved = E_total.
                   Allen and Tildesley accept up to about 0.01-0.05; it
                   grows as dt^2.
  T_K, P_bar       production averages
  dimer_fraction   2 N_dimers / N by the hard cut-off (clusters)
  bond_A           mean core-core bond length, from the bond-length
                   histogram (cluster_bond_lengths)
  assoc, dissoc    association and dissociation events (stable states,
                   cluster_events)
  assoc_per_ps     association rate in the box
  tau_events_fs    time in committed pairs per dissociation (1 / k_d)
  tau_hard_fs      integral of the continuous hard-cut-off lifetime
                   correlation, up to where it first falls below 0.01
  tau_stable_fs    the same for the stable-states correlation
  tau_relax_fs     relaxation time of the dimer fraction: the running
                   integral of C_f where C_f first reaches zero
"""

import csv
import json
import re
import sys
from pathlib import Path

import numpy as np

COLUMNS = [
    "drift_K_per_ns",
    "at_ratio",
    "T_K",
    "P_bar",
    "dimer_fraction",
    "bond_A",
    "assoc",
    "dissoc",
    "assoc_per_ps",
    "tau_events_fs",
    "tau_hard_fs",
    "tau_stable_fs",
    "tau_relax_fs",
]
# The columns of the printed table (all of them go to summary.csv).
PRINTED = [
    "drift_K_per_ns",
    "at_ratio",
    "T_K",
    "dimer_fraction",
    "bond_A",
    "assoc",
    "tau_events_fs",
    "tau_relax_fs",
]


def read_table(path):
    """A CSV table as a dict of float arrays, one per column."""
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f))
    return {k: np.array([float(r[k]) for r in rows]) for k in rows[0]}


def mean_row(path):
    """The `mean` row of a block-averaged table, box 1."""
    with open(path, newline="") as f:
        for r in csv.DictReader(f):
            if r["statistic"] == "mean" and r["box"] == "1":
                return {k: float(v) for k, v in r.items() if k != "statistic"}
    raise ValueError(f"{path}: no mean row")


def integral_until(t, c, threshold):
    """Trapezoidal integral of c(t) from t = 0 (c = 1) to where c first drops below threshold."""
    t = np.concatenate([[0.0], t])
    c = np.concatenate([[1.0], c])
    below = np.nonzero(c < threshold)[0]
    end = below[0] + 1 if len(below) else len(c)
    t, c = t[:end], c[:end]
    return float(np.sum((c[1:] + c[:-1]) / 2 * np.diff(t)))


def rms_about_line(t, y):
    """The rms deviation of y(t) from its least-squares line."""
    return float(np.std(y - np.polyval(np.polyfit(t, y, 1), t)))


def run_row(d):
    """One run directory reduced to its numbers (NaN where a table is
    missing), and its conserved energy against time (ps, K)."""
    row = dict.fromkeys(COLUMNS, float("nan"))
    stdout = (d / "stdout.txt").read_text() if (d / "stdout.txt").exists() else ""
    m = re.search(r"^status\s*:\s*(\w+)", stdout, re.MULTILINE)
    row["status"] = m.group(1) if m else "missing"
    if row["status"] == "missing":
        return row, None
    dt = json.loads((d / "input.json").read_text())["MolecularDynamics"]["TimeStep"]

    s = read_table(d / "samples.production.csv")
    t_ps = s["cycle"] * dt * 1e-3
    e_cons = s["conserved_energy_per_particle_box1_K"]
    if len(t_ps) > 2:
        row["drift_K_per_ns"] = np.polyfit(t_ps * 1e-3, e_cons, 1)[0]
        e_kin = s["kinetic_energy_per_particle_box1_K"]
        row["at_ratio"] = rms_about_line(t_ps, e_cons) / rms_about_line(t_ps, e_kin)

    a = mean_row(d / "averages.production.csv")
    row["T_K"] = a["temperature_K"]
    row["P_bar"] = a["pressure_Pa"] / 1e5

    row["dimer_fraction"] = mean_row(d / "clusters.production.csv")["dimer_fraction"]
    h = read_table(d / "cluster_bond_lengths.production.csv")
    if h["bonds"].sum() > 0:
        row["bond_A"] = float((h["r_A"] * h["bonds"]).sum() / h["bonds"].sum())

    e = read_table(d / "cluster_events.production.csv")
    row["assoc"] = e["associations"][0]
    row["dissoc"] = e["dissociations"][0]
    row["assoc_per_ps"] = e["association_rate_per_ps"][0]
    row["tau_events_fs"] = e["dimer_lifetime_fs"][0]

    lt = read_table(d / "cluster_lifetime.production.csv")
    row["tau_hard_fs"] = integral_until(lt["time_fs"], lt["hard_continuous"], 0.01)
    row["tau_stable_fs"] = integral_until(lt["time_fs"], lt["stable_states"], 0.01)

    fc = read_table(d / "cluster_fraction_correlation.production.csv")
    zero = np.nonzero(fc["dimer_fraction_correlation"] <= 0.0)[0]
    row["tau_relax_fs"] = fc["relaxation_time_fs"][zero[0] if len(zero) else -1]
    return row, (t_ps, e_cons - e_cons[0])


def mean_sem(values):
    v = np.asarray(values, dtype=float)
    v = v[np.isfinite(v)]
    mean = v.mean() if len(v) else float("nan")
    sem = v.std(ddof=1) / np.sqrt(len(v)) if len(v) > 1 else float("nan")
    return mean, sem


def fmt(mean, sem):
    if not np.isfinite(mean):
        return "-"
    if not np.isfinite(sem) or sem == 0:
        return f"{mean:.4g}"
    return f"{mean:.4g} +- {sem:.2g}"


def write_energy_files(root, series):
    """energy/energy_N<n>_dt<dt>.dat: per ensemble the replica mean and
    standard error of the conserved energy change, on the common times."""
    out = root / "energy"
    out.mkdir(exist_ok=True)
    for n, dt in sorted({(k[0], k[2]) for k in series}):
        ensembles = sorted(e for (nn, e, dd) in series if (nn, dd) == (n, dt))
        length = min(len(t) for e in ensembles for t, _ in series[(n, e, dt)])
        time = series[(n, ensembles[0], dt)][0][0][:length]
        cols, head = [time], ["time_ps"]
        for e in ensembles:
            y = np.array([de[:length] for _, de in series[(n, e, dt)]])
            sem = y.std(axis=0, ddof=1) / np.sqrt(len(y)) if len(y) > 1 else np.zeros(length)
            cols += [y.mean(axis=0), sem]
            head += [f"{e}_dE_K", f"{e}_sem_K"]
        header = f"N = {n}, dt = {dt} fs: E_conserved(t) - E_conserved(0) per molecule, mean over replicas\n" + " ".join(head)
        np.savetxt(out / f"energy_N{n}_dt{dt}.dat", np.column_stack(cols), fmt="%.6g", header=header)


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    root = Path(sys.argv[1])
    pattern = re.compile(r"(\w+)_dt([\d.]+)_r(\d+)")

    runs, series = [], {}
    for d in sorted(root.glob("N*/*/")):
        m = pattern.fullmatch(d.name)
        if not m or not (d / "input.json").exists():
            continue
        key = (int(d.parent.name[1:]), m.group(1).upper(), float(m.group(2)))
        row = {"N": key[0], "ensemble": key[1], "dt_fs": key[2], "replica": int(m.group(3))}
        try:
            numbers, energy = run_row(d)
            row.update(numbers)
            if row["status"] == "completed":
                series.setdefault(key, []).append(energy)
        except (OSError, ValueError, KeyError, IndexError) as err:
            row.update(dict.fromkeys(COLUMNS, float("nan")), status=f"unreadable ({err})")
        runs.append(row)
    if not runs:
        sys.exit(f"collect.py: no run directories under {root}")

    keys = ["N", "ensemble", "dt_fs", "replica", "status", *COLUMNS]
    with open(root / "runs.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(runs)

    # Groups: the completed replicas of each (N, ensemble, dt).
    groups = {}
    for r in runs:
        groups.setdefault((r["N"], r["ensemble"], r["dt_fs"]), []).append(r)
    summary = []
    for (n, ens, dt), rs in sorted(groups.items()):
        done = [r for r in rs if r["status"] == "completed"]
        out = {"N": n, "ensemble": ens, "dt_fs": dt, "completed": len(done), "runs": len(rs)}
        for col in COLUMNS:
            out[f"{col}_mean"], out[f"{col}_sem"] = mean_sem([r[col] for r in done])
        summary.append(out)
    with open(root / "summary.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(summary[0]))
        w.writeheader()
        w.writerows(summary)
    if series:
        write_energy_files(root, series)

    # The printed table: mean +- standard error over the completed replicas.
    head = ["N", "ens", "dt_fs", "done", *PRINTED]
    lines = [head]
    for s in summary:
        lines.append(
            [str(s["N"]), s["ensemble"], str(s["dt_fs"]), f"{s['completed']}/{s['runs']}"]
            + [fmt(s[f"{c}_mean"], s[f"{c}_sem"]) for c in PRINTED]
        )
    widths = [max(len(line[i]) for line in lines) for i in range(len(head))]
    for line in lines:
        print("  ".join(x.rjust(w) for x, w in zip(line, widths)))
    print(f"\nwritten: {root / 'runs.csv'}, {root / 'summary.csv'}, {root / 'energy'}/")
    for r in runs:
        if r["status"] != "completed":
            name = f"N{r['N']}/{r['ensemble'].lower()}_dt{r['dt_fs']}_r{r['replica']:02d}"
            print(f"not completed: {name}: {r['status']}")


if __name__ == "__main__":
    main()
