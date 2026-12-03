#!/usr/bin/env python3
"""Gather the replicas of campaign B (make_inputs.py) into summary tables.

    python3 collect.py /scratch/$USER/no2-runs/campaign-B

Reads every run directory <root>/N<size>/<series>_r<replica>/
(input.json, stdout.txt, the production CSV tables, traject.xyz and
coordnew.xyz; the Monte Carlo starts in <root>/mc/ are not read),
reduces each run to one row of numbers, groups the runs
by (size, series, time step) and prints the mean and the standard
error over the completed replicas (std / sqrt(n)): one table for the
integration checks, one for the clusters. The series are mainA (NVE,
the production step) and control (NVE, half the step, the same start
and seed); a time-step control table per size compares control with
mainA, the same window. A run that blew up (status
"failed": the conserved energy left its start by more than kT per
molecule) counts as unstable, with the time it reached. Writes

  <root>/runs.csv      one row per run
  <root>/summary.csv   one row per group: <column>_mean, <column>_sem
  <root>/control.csv  the time-step control, one row per (size, observable)
  <root>/energy/energy_N<size>_<series>.dat
                       e_E against time: time_ps, time_tau, the replica
                       mean and its standard error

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
  D_mono, D_dimer  centre-of-mass self-diffusion coefficients (1e-9 m^2/s)
                   of the monomers and of the dimers, from the
                   state-gated mean squared displacements (stable states,
                   cluster_diffusion): slope / 6 of a straight-line fit
                   from 2 ps to the last lag that still has 10 time
                   origins and half the molecules of the first lag (a
                   molecule counts at a lag while it stays in its state;
                   the order-n self-diffusion sampler does not run rigid
                   molecules)

The time-step control (per size, control against mainA): per observable
the two means and standard errors, the difference d = control - mainA and
z = d / sqrt(sem_A^2 + sem_control^2); they agree when |z| <= 2. The
bond-length histogram enters as its largest absolute difference over
the bins (each replica's probability density, averaged over the
replicas), with z at that bin, and the number of bins over 2 combined
standard errors among the bins either series populates.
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
    "D_mono",
    "D_dimer",
]
COLUMNS = INTEGRATION + CLUSTERS
PRINTED_CLUSTERS = ["T_K", "P_bar", "dimer_fraction", "bond_A", "assoc", "tau_events_fs", "tau_relax_fs", "D_mono", "D_dimer"]
# The observables of the time-step control, and the series it compares.
CONTROL = ["dimer_fraction", "bond_A", "tau_relax_fs", "D_mono", "D_dimer"]
CONTROL_PAIR = ("mainA", "control")
DIFFUSION_FIT_FROM_FS = 2000.0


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


def diffusion_coefficient(t, msd, origins, molecules):
    """D in 1e-9 m^2/s from the slope of msd(t) (A^2), fitted from
    DIFFUSION_FIT_FROM_FS to the last lag with at least 10 origins and
    half the molecules of the first lag; NaN if fewer than 3 lags."""
    ok = np.isfinite(msd) & (origins >= 10) & (molecules >= 0.5 * molecules[0])
    last = np.nonzero(~ok)[0]
    end = last[0] if len(last) else len(t)
    use = np.arange(end)[t[:end] >= DIFFUSION_FIT_FROM_FS]
    if len(use) < 3:
        return float("nan")
    slope = np.polyfit(t[use], msd[use], 1)[0]  # A^2 / fs = 1e-5 m^2/s
    return float(slope / 6 * 1e4)


def bond_residual(box, r, a):
    """max | |r_patch - r_core| / a - 1 |: the first half of the sites are the cores."""
    n = len(r) // 2
    d = r[n:] - r[:n]
    d -= box * np.round(d / box)
    return float(np.abs(np.linalg.norm(d, axis=1) / a - 1).max())


def run_row(d):
    """One run directory reduced to its numbers (NaN where an output is
    missing; the bond-length histogram as (r_A, density) under "histogram"),
    and e_E against time (ps)."""
    row = dict.fromkeys(COLUMNS, float("nan"))
    row["histogram"] = None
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
            row["histogram"] = (h["r_A"], h["probability_density_per_A"])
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
        if (d / "cluster_diffusion.production.csv").exists():
            df = read_table(d / "cluster_diffusion.production.csv")
            for col, state in (("D_mono", "monomer"), ("D_dimer", "dimer")):
                row[col] = diffusion_coefficient(
                    df["time_fs"], df[f"stable_msd_{state}_A2"], df["correlations"], df[f"stable_{state}s"]
                )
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
    """energy/energy_N<n>_<series>.dat: the replica mean and standard error
    of e_E, on the times all completed replicas of the series share."""
    out = root / "energy"
    out.mkdir(exist_ok=True)
    for (n, name, dt), curves in sorted(series.items()):
        length = min(len(c[0]) for c in curves)
        y = np.array([c[2][:length] for c in curves])
        sem = y.std(axis=0, ddof=1) / np.sqrt(len(y)) if len(y) > 1 else np.zeros(length)
        cols = [curves[0][0][:length], curves[0][1][:length], y.mean(axis=0), sem]
        header = (
            f"N = {n}, {name}, dt = {dt} fs: e_E = (E(t) - E(0)) / (N epsilon), mean over the "
            f"{len(curves)} completed replicas\ntime_ps time_tau eE eE_sem"
        )
        np.savetxt(out / f"energy_N{n}_{name}.dat", np.column_stack(cols), fmt="%.6g", header=header)


def print_table(summary, columns):
    head = ["N", "series", "dt_fs", "dt*", "done", *columns]
    lines = [head]
    for s in summary:
        done = f"{s['completed']}/{s['runs']}"
        if s["unstable"]:
            done += f", {s['unstable']} unstable (t* {s['unstable_t_tau']:.3g})"
        lines.append(
            [str(s["N"]), s["series"], f"{s['dt_fs']:.6g}", f"{s['dt_star']:.3g}", done]
            + [fmt(s[f"{c}_mean"], s[f"{c}_sem"]) for c in columns]
        )
    widths = [max(len(line[i]) for line in lines) for i in range(len(head))]
    for line in lines:
        print("  ".join(x.rjust(w) for x, w in zip(line, widths)))


def compare(n, name, a, sa, c, sc, note=""):
    """One row of the time-step control: mainA (a +- sa) against control (c +- sc)."""
    d = c - a
    se = math.sqrt(sa**2 + sc**2) if np.isfinite(sa) and np.isfinite(sc) else float("nan")
    z = d / se if se > 0 else float("nan")
    agree = ("yes" if abs(z) <= 2 else "no") if np.isfinite(z) else "-"
    return {
        "N": n,
        "observable": name,
        "main": a,
        "main_sem": sa,
        "control": c,
        "control_sem": sc,
        "difference": d,
        "combined_sem": se,
        "z": z,
        "agree": agree,
        "note": note,
    }


def histogram_stats(rows):
    """Bins, and per bin the replica mean and standard error of the bond-length density."""
    hs = [r["histogram"] for r in rows if r["histogram"] is not None]
    if not hs:
        return None
    y = np.array([h[1] for h in hs])
    sem = y.std(axis=0, ddof=1) / np.sqrt(len(y)) if len(y) > 1 else np.full(y.shape[1], np.nan)
    return hs[0][0], y.mean(axis=0), sem


def control_table(runs):
    """The time-step control per size: the completed control runs against
    the completed mainA runs, the same window of production."""
    out = []
    main_series, control_series = CONTROL_PAIR
    for n in sorted({r["N"] for r in runs}):
        done = {s: [r for r in runs if r["N"] == n and r["series"] == s and r["status"] == "completed"] for s in CONTROL_PAIR}
        if not done[main_series] or not done[control_series]:
            continue
        for col in CONTROL:
            (a, sa), (c, sc) = (mean_sem([r[col] for r in done[s]]) for s in CONTROL_PAIR)
            out.append(compare(n, col, a, sa, c, sc))
        ha, hc = histogram_stats(done[main_series]), histogram_stats(done[control_series])
        if ha is not None and hc is not None and len(ha[0]) == len(hc[0]):
            r, (ma, sa), (mc, sc) = ha[0], ha[1:], hc[1:]
            diff = np.abs(mc - ma)
            se = np.sqrt(sa**2 + sc**2)
            k = int(np.argmax(diff))
            populated = (ma > 0) | (mc > 0)
            over = int(np.sum(populated & (diff > 2 * se)))
            note = f"density (1/A) at r = {r[k]:.3f} A; {over} of {int(populated.sum())} populated bins over 2 combined SE"
            row = compare(n, "bond_histogram_max_abs_diff", ma[k], sa[k], mc[k], sc[k], note)
            row["difference"], row["z"] = abs(row["difference"]), abs(row["z"])
            out.append(row)
    return out


def print_control(rows):
    print(
        "\nTime-step control: control (half the step) against mainA, the same production window;"
        " z = difference / combined standard error, agree = |z| <= 2"
    )
    head = ["N", "observable", "mainA", "control", "difference", "z", "agree", "note"]
    lines = [head]
    for r in rows:
        z = f"{r['z']:.2f}" if np.isfinite(r["z"]) else "-"
        lines.append(
            [
                str(r["N"]),
                r["observable"],
                fmt(r["main"], r["main_sem"]),
                fmt(r["control"], r["control_sem"]),
                fmt(r["difference"], r["combined_sem"]),
                z,
                r["agree"],
                r["note"],
            ]
        )
    widths = [max(len(line[i]) for line in lines) for i in range(len(head))]
    for line in lines:
        print("  ".join(x.rjust(w) for x, w in zip(line, widths)).rstrip())


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    root = Path(sys.argv[1])
    pattern = re.compile(r"(\w+?)_r(\d+)")

    runs, series = [], {}
    for d in sorted(root.glob("N*/*/")):
        m = pattern.fullmatch(d.name)
        if not m or not (d / "input.json").exists():
            continue
        inp = json.loads((d / "input.json").read_text())
        dt = inp["MolecularDynamics"]["TimeStep"]
        key = (int(d.parent.name[1:]), m.group(1), dt)
        row = {"N": key[0], "series": key[1], "dt_fs": dt, "dt_star": dt / units(inp)[-1], "replica": int(m.group(2))}
        try:
            numbers, energy = run_row(d)
            row.update(numbers)
            if row["status"] == "completed":
                series.setdefault(key, []).append(energy)
        except (OSError, ValueError, KeyError, IndexError, StopIteration) as err:
            row.update(dict.fromkeys(COLUMNS, float("nan")), histogram=None, status=f"unreadable ({err})")
        runs.append(row)
    if not runs:
        sys.exit(f"collect.py: no run directories under {root}")

    keys = ["N", "series", "dt_fs", "dt_star", "replica", "status", *COLUMNS]
    with open(root / "runs.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys, extrasaction="ignore")
        w.writeheader()
        w.writerows(runs)

    # Groups: the completed replicas; the failed ones are unstable.
    groups = {}
    for r in runs:
        groups.setdefault((r["N"], r["series"], r["dt_fs"]), []).append(r)
    summary = []
    for (n, ens, dt), rs in sorted(groups.items()):
        done = [r for r in rs if r["status"] == "completed"]
        failed = [r for r in rs if r["status"] == "failed"]
        out = {"N": n, "series": ens, "dt_fs": dt, "dt_star": rs[0]["dt_star"]}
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
    control = control_table(runs)
    if control:
        with open(root / "control.csv", "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(control[0]))
            w.writeheader()
            w.writerows(control)
        print_control(control)
    written = f"{root / 'runs.csv'}, {root / 'summary.csv'}, {root / 'energy'}/"
    print("\nwritten: " + written + (f", {root / 'control.csv'}" if control else ""))
    for r in runs:
        if r["status"] not in ("completed", "failed"):
            print(f"not finished: N{r['N']}/{r['series']}_r{r['replica']:02d}: {r['status']}")


if __name__ == "__main__":
    main()
