#!/usr/bin/env python3
"""Gather the replicas of an MD campaign (roadmap task 8) into summary tables.

    python3 collect.py /scratch/$USER/no2-runs/task08-nvt-clusters

Reads every run directory <root>/N<size>/<ensemble>_r<replica>/
(input.json, stdout.txt, the production CSV tables, traject.xyz and
coordnew.xyz), reduces each run to one row of numbers, groups the runs
by (size, ensemble, time step) and prints the mean and the standard
error over the completed replicas (std / sqrt(n)): one table for the
integration checks, one for the clusters. A run that blew up (status
"failed": the conserved energy left its start by more than kT per
molecule) counts as unstable, with the time it reached. Writes

  <root>/runs.csv      one row per run
  <root>/summary.csv   one row per group: <column>_mean, <column>_sem
  <root>/energy/energy_N<size>_dt<dt>fs.dat
                       e_E against time: time_ps, time_tau, then per
                       ensemble the replica mean and standard error

Per run, the integration (reduced units: epsilon, tau, m, v0 = sigma / tau):
  t_tau            production time reached, in tau
  eE_max, eE_rms   e_E(t) = (E(t) - E(0)) / (N epsilon) over the production
                   samples, E the conserved energy (NVT: the total energy
                   plus what the thermostat removed): max |e_E| and its rms
  drift            least-squares slope of e_E(t), per tau
  at_ratio         Allen and Tildesley's ratio rms(E) / rms(E_kinetic), both
                   fluctuations about a fitted line
  momentum         |P| of the final state / (N m v0)
  pos_res          max | |r_patch - r_core| / a - 1 | over the trajectory
                   frames and the final state
The clusters:
  T_K, P_bar       production averages
  dimer_fraction   2 N_dimers / N by the hard cut-off (clusters)
  bond_A           mean core-core bond length, from the bond-length histogram
  assoc, dissoc    association and dissociation events (stable states)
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
import math
import re
import sys
from pathlib import Path

import numpy as np

INTEGRATION = ["t_tau", "eE_max", "eE_rms", "drift", "at_ratio", "momentum", "pos_res"]
CLUSTERS = [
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
COLUMNS = INTEGRATION + CLUSTERS
PRINTED_CLUSTERS = ["T_K", "P_bar", "dimer_fraction", "bond_A", "assoc", "tau_events_fs", "tau_relax_fs"]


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


def xyz_frames(path):
    """The frames of an extended XYZ file: (box lengths, positions, velocities or None)."""
    with open(path) as f:
        lines = f.read().splitlines()
    i = 0
    while i < len(lines) and lines[i].strip():
        n = int(lines[i])
        lattice = re.search(r'Lattice="([^"]+)"', lines[i + 1]).group(1).split()
        box = np.array([float(lattice[0]), float(lattice[4]), float(lattice[8])])
        a = np.loadtxt(lines[i + 2 : i + 2 + n], usecols=range(1, 7 if "velocities" in lines[i + 1] else 4), ndmin=2)
        yield box, a[:, :3], (a[:, 3:] if a.shape[1] == 6 else None)
        i += n + 2


def units(inp):
    """(sigma A, epsilon K, m amu, core mass, patch mass, a A, tau fs) of an input."""
    comp = inp["Components"][0]
    p = comp["ForceField"]["Parameters"]
    m = comp["Mass"]
    mp = comp["Sites"].get("PatchMass", m - comp["Sites"].get("CoreMass", m / 2))
    tau = p["Sigma"] * 1e-10 * math.sqrt(m * 1.66053906660e-27 / (p["Epsilon"] * 1.380649e-23)) * 1e15
    return p["Sigma"], p["Epsilon"], m, m - mp, mp, comp["Sites"]["CorePatchDistance"], tau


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


def bond_residual(box, r, a):
    """max | |r_patch - r_core| / a - 1 |: the first half of the sites are the cores."""
    n = len(r) // 2
    d = r[n:] - r[:n]
    d -= box * np.round(d / box)
    return float(np.abs(np.linalg.norm(d, axis=1) / a - 1).max())


def run_row(d):
    """One run directory reduced to its numbers (NaN where an output is
    missing), and e_E against time (ps)."""
    row = dict.fromkeys(COLUMNS, float("nan"))
    stdout = (d / "stdout.txt").read_text() if (d / "stdout.txt").exists() else ""
    m = re.search(r"^status\s*:\s*(\w+)", stdout, re.MULTILINE)
    row["status"] = m.group(1) if m else "missing"
    if row["status"] == "missing":
        return row, None
    inp = json.loads((d / "input.json").read_text())
    sigma, eps, mass, mc, mp, a, tau = units(inp)
    dt = inp["MolecularDynamics"]["TimeStep"]
    m = re.search(r"^production_cycles\s*:\s*(\d+)", stdout, re.MULTILINE)
    if m:
        row["t_tau"] = int(m.group(1)) * dt / tau

    s = read_table(d / "samples.production.csv")
    t_ps = s["cycle"] * dt * 1e-3
    e = s["conserved_energy_per_particle_box1_K"]
    e_rel = (e - e[0]) / eps
    row["eE_max"] = float(np.abs(e_rel).max())
    row["eE_rms"] = float(np.sqrt(np.mean(e_rel**2)))
    if len(t_ps) > 2:
        row["drift"] = np.polyfit(t_ps * 1e3 / tau, e_rel, 1)[0]
        row["at_ratio"] = rms_about_line(t_ps, e) / rms_about_line(t_ps, s["kinetic_energy_per_particle_box1_K"])

    residuals = []
    final = d / inp["Output"].get("FinalCoordinateFile", "coordnew.xyz")
    if final.exists():
        box, r, v = next(xyz_frames(final))
        residuals.append(bond_residual(box, r, a))
        if v is not None:
            n = len(r) // 2
            p = mc * v[:n].sum(0) + mp * v[n:].sum(0)
            row["momentum"] = float(np.linalg.norm(p)) / (n * mass * sigma / tau)
    trajectory = d / inp["Output"].get("Trajectory", {}).get("File", "traject.xyz")
    if trajectory.exists():
        residuals += [bond_residual(box, r, a) for box, r, _ in xyz_frames(trajectory)]
    if residuals:
        row["pos_res"] = max(residuals)

    av = mean_row(d / "averages.production.csv")
    row["T_K"] = av["temperature_K"]
    row["P_bar"] = av["pressure_Pa"] / 1e5
    if (d / "clusters.production.csv").exists():
        row["dimer_fraction"] = mean_row(d / "clusters.production.csv")["dimer_fraction"]
        h = read_table(d / "cluster_bond_lengths.production.csv")
        if h["bonds"].sum() > 0:
            row["bond_A"] = float((h["r_A"] * h["bonds"]).sum() / h["bonds"].sum())
        ev = read_table(d / "cluster_events.production.csv")
        row["assoc"] = ev["associations"][0]
        row["dissoc"] = ev["dissociations"][0]
        row["assoc_per_ps"] = ev["association_rate_per_ps"][0]
        row["tau_events_fs"] = ev["dimer_lifetime_fs"][0]
        lt = read_table(d / "cluster_lifetime.production.csv")
        row["tau_hard_fs"] = integral_until(lt["time_fs"], lt["hard_continuous"], 0.01)
        row["tau_stable_fs"] = integral_until(lt["time_fs"], lt["stable_states"], 0.01)
        fc = read_table(d / "cluster_fraction_correlation.production.csv")
        zero = np.nonzero(fc["dimer_fraction_correlation"] <= 0.0)[0]
        row["tau_relax_fs"] = fc["relaxation_time_fs"][zero[0] if len(zero) else -1]
    return row, (t_ps, t_ps * 1e3 / tau, e_rel)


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
        return f"{mean:.3g}"
    return f"{mean:.3g} +- {sem:.2g}"


def write_energy_files(root, series):
    """energy/energy_N<n>_dt<dt>fs.dat: per ensemble the replica mean and
    standard error of e_E, on the times all completed replicas share."""
    out = root / "energy"
    out.mkdir(exist_ok=True)
    for n, dt in sorted({(k[0], k[2]) for k in series}):
        ensembles = sorted(e for (nn, e, dd) in series if (nn, dd) == (n, dt))
        length = min(len(c[0]) for e in ensembles for c in series[(n, e, dt)])
        first = series[(n, ensembles[0], dt)][0]
        cols, head = [first[0][:length], first[1][:length]], ["time_ps", "time_tau"]
        for e in ensembles:
            y = np.array([c[2][:length] for c in series[(n, e, dt)]])
            sem = y.std(axis=0, ddof=1) / np.sqrt(len(y)) if len(y) > 1 else np.zeros(length)
            cols += [y.mean(axis=0), sem]
            head += [f"{e}_eE", f"{e}_eE_sem"]
        header = f"N = {n}, dt = {dt} fs: e_E = (E(t) - E(0)) / (N epsilon), mean over the completed replicas\n" + " ".join(head)
        np.savetxt(out / f"energy_N{n}_dt{dt}fs.dat", np.column_stack(cols), fmt="%.6g", header=header)


def print_table(summary, columns):
    head = ["N", "ens", "dt_fs", "dt*", "done", *columns]
    lines = [head]
    for s in summary:
        done = f"{s['completed']}/{s['runs']}"
        if s["unstable"]:
            done += f", {s['unstable']} unstable (t* {s['unstable_t_tau']:.3g})"
        lines.append(
            [str(s["N"]), s["ensemble"], f"{s['dt_fs']:g}", f"{s['dt_star']:.3g}", done]
            + [fmt(s[f"{c}_mean"], s[f"{c}_sem"]) for c in columns]
        )
    widths = [max(len(line[i]) for line in lines) for i in range(len(head))]
    for line in lines:
        print("  ".join(x.rjust(w) for x, w in zip(line, widths)))


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    root = Path(sys.argv[1])
    pattern = re.compile(r"(nve|nvt)\w*_r(\d+)")

    runs, series = [], {}
    for d in sorted(root.glob("N*/*/")):
        m = pattern.fullmatch(d.name)
        if not m or not (d / "input.json").exists():
            continue
        inp = json.loads((d / "input.json").read_text())
        dt = inp["MolecularDynamics"]["TimeStep"]
        key = (int(d.parent.name[1:]), m.group(1).upper(), dt)
        row = {"N": key[0], "ensemble": key[1], "dt_fs": dt, "dt_star": dt / units(inp)[-1], "replica": int(m.group(2))}
        try:
            numbers, energy = run_row(d)
            row.update(numbers)
            if row["status"] == "completed":
                series.setdefault(key, []).append(energy)
        except (OSError, ValueError, KeyError, IndexError, StopIteration) as err:
            row.update(dict.fromkeys(COLUMNS, float("nan")), status=f"unreadable ({err})")
        runs.append(row)
    if not runs:
        sys.exit(f"collect.py: no run directories under {root}")

    keys = ["N", "ensemble", "dt_fs", "dt_star", "replica", "status", *COLUMNS]
    with open(root / "runs.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(runs)

    # Groups: the completed replicas; the failed ones are unstable.
    groups = {}
    for r in runs:
        groups.setdefault((r["N"], r["ensemble"], r["dt_fs"]), []).append(r)
    summary = []
    for (n, ens, dt), rs in sorted(groups.items()):
        done = [r for r in rs if r["status"] == "completed"]
        failed = [r for r in rs if r["status"] == "failed"]
        out = {"N": n, "ensemble": ens, "dt_fs": dt, "dt_star": rs[0]["dt_star"]}
        out.update(completed=len(done), runs=len(rs), unstable=len(failed))
        out["unstable_t_tau"] = float(np.mean([r["t_tau"] for r in failed])) if failed else float("nan")
        for col in COLUMNS:
            out[f"{col}_mean"], out[f"{col}_sem"] = mean_sem([r[col] for r in done])
        summary.append(out)
    with open(root / "summary.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(summary[0]))
        w.writeheader()
        w.writerows(summary)
    if series:
        write_energy_files(root, series)

    print("Integration; mean +- standard error over the completed replicas")
    print_table(summary, INTEGRATION[1:])
    print("\nClusters")
    print_table(summary, PRINTED_CLUSTERS)
    print(f"\nwritten: {root / 'runs.csv'}, {root / 'summary.csv'}, {root / 'energy'}/")
    for r in runs:
        if r["status"] not in ("completed", "failed"):
            print(f"not finished: N{r['N']}/{r['ensemble'].lower()}_r{r['replica']:02d}: {r['status']}")


if __name__ == "__main__":
    main()
