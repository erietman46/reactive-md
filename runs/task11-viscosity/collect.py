#!/usr/bin/env python3
"""Reduce the transport runs of task 11 (make_inputs.py) to one table.

    python3 collect.py OUT_DIR [--window LO HI] [--argon-window LO HI]

Per completed run of md/ and argon/ (production tables):

  eta        the slope of viscosity.einstein_mPa_s_fs over the fit window
             (mPa s), a least-squares line through its lags in the window
  lambda     the slope of thermal_conductivity.einstein_W_per_m_K_fs
             (W/(m K))
  D_msd      the slope of the centre-of-mass MSD over 6 (diffusion.csv,
             A^2/fs; 1 A^2/fs = 1e-5 m^2/s)
  D_vacf     the Green-Kubo integral of the VACF at its last lag
  f_dimer    (md only) the fraction of the molecules in dimers, from
             clusters.production.csv
  T_mean     the mean temperature of the production (K)
  drift      the drift of the conserved energy of the NVE production,
             kT per molecule per ns: it must stay well below the energy
             scale of what is measured (the temperature moves by about
             two thirds of it in K per kT, or one third with rotations)

The phase-separation check (phase/, the frames of traject.xyz, the
molecules by their cores): the structure factor at the three smallest
wave vectors of the box, S(k_min) = |sum_j exp(i k.r_j)|^2 / N, averaged
over them and over the first and the last quarter of the frames, and the
local densities in cubic cells of about 2 sigma: the share of the
molecules in cells below half the mean density, and var(n) / mean(n) of
the cell counts (1 for an ideal gas). A homogeneous fluid keeps S(k_min)
of order 1 (larger, but steady, near a critical point); a separating one
grows it with time towards a good fraction of N as its domains coarsen.
collect.py flags S(k_min) above PHASE_FLAG or growing by more than half:
then look at the frames (traject.xyz) before trusting any transport
number of that state. Writes OUT_DIR/task11_phase.csv.

The fit windows are in ps: NO2 1 to 20 (--window), argon 1 to 20
(--argon-window). A window with fewer than three lags (a --test run)
falls back to the second half of the lags. Check the linear regime on the
running values (viscosity_mPa_s against time_fs) before trusting a
window: the slope must not depend on it.

Writes OUT_DIR/task11_runs.csv (one row per run) and OUT_DIR/task11.csv
(per state: the mean over the replicas and its standard error), and
prints the argon point in reduced units against eta* = 3.24 (Ferrario,
Ciccotti, Holian and Ryckaert, Phys. Rev. A 44, 6936 (1991)) and
lambda* = 7.1 (Evans, Phys. Rev. A 34, 1449 (1986)).
"""

import csv
import json
import math
import re
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

K_B = 1.380649e-23
AMU = 1.66053906660e-27
ETA_STAR_REFERENCE = 3.24
LAMBDA_STAR_REFERENCE = 7.1
PHASE_FLAG = 10.0  # S(k_min) above this: look at the frames
CELL_SIGMA = 2.0  # the edge of the local-density cells, in sigma


def read_table(path):
    """{column: [values]} of a CSV table, the label column as text."""
    with open(path) as f:
        rows = list(csv.reader(f))
    columns = defaultdict(list)
    for row in rows[1:]:
        for name, value in zip(rows[0], row):
            try:
                columns[name].append(float(value))
            except ValueError:
                columns[name].append(value)
    return columns


def slope(t, y, window_fs):
    """The least-squares slope of y(t) over the window (or the second half)."""
    lo, hi = window_fs
    points = [(a, b) for a, b in zip(t, y) if lo <= a <= hi and math.isfinite(b)]
    if len(points) < 3:
        points = [(a, b) for a, b in zip(t, y) if math.isfinite(b)][len(t) // 2 :]
    if len(points) < 2:
        return math.nan
    n = len(points)
    ta = sum(a for a, _ in points) / n
    ya = sum(b for _, b in points) / n
    den = sum((a - ta) ** 2 for a, _ in points)
    return sum((a - ta) * (b - ya) for a, b in points) / den if den > 0 else math.nan


def completed(run):
    stdout = run / "stdout.txt"
    return stdout.exists() and "completed" in stdout.read_text().split("Status")[-1]


def reduce_run(run, window_fs):
    d = json.loads((run / "input.json").read_text())
    comp = d["Components"][0]
    row = {"T_K": d["ExternalTemperature"], "N": comp["CreateNumberOfMolecules"]}
    averages = read_table(run / "averages.production.csv")
    row["T_mean_K"] = averages["temperature_K"][averages["statistic"].index("mean")]
    samples = read_table(run / "samples.production.csv")
    time_ns = [c * d["MolecularDynamics"]["TimeStep"] * 1e-6 for c in samples["cycle"]]
    energy = [e / row["T_K"] for e in samples["conserved_energy_per_particle_box1_K"]]
    row["drift_kT_per_ns"] = slope(time_ns, energy, (-math.inf, math.inf))
    v = read_table(run / "viscosity.production.csv")
    row["eta_mPa_s"] = slope(v["time_fs"], v["einstein_mPa_s_fs"], window_fs)
    k = read_table(run / "thermal_conductivity.production.csv")
    row["lambda_W_per_m_K"] = slope(k["time_fs"], k["einstein_W_per_m_K_fs"], window_fs)
    msd = read_table(run / "diffusion.production.csv")
    row["D_msd_A2_per_fs"] = slope(msd["time_fs"], msd[f"msd_{comp['Name']}_A2"], window_fs) / 6.0
    vacf = read_table(run / "velocity_autocorrelation.production.csv")
    row["D_vacf_A2_per_fs"] = vacf[f"diffusion_{comp['Name']}_A2_per_fs"][-1]
    clusters = run / "clusters.production.csv"
    if clusters.exists():
        c = read_table(clusters)
        mean = c["statistic"].index("mean")
        row["f_dimer"] = 2 * c["clusters_of_2"][mean] / row["N"]
    return row


def core_frames(path, name):
    """The frames of an extended XYZ trajectory: (box edges, positions of
    the sites labelled `name`, the molecular cores)."""
    with open(path) as f:
        while header := f.readline():
            if not header.strip():
                break
            n = int(header)
            lattice = re.search(r'Lattice="([^"]+)"', f.readline()).group(1).split()
            box = np.array([float(lattice[0]), float(lattice[4]), float(lattice[8])])
            sites = [f.readline().split() for _ in range(n)]
            yield box, np.array([[float(x) for x in site[1:4]] for site in sites if site[0] == name])


def structure_factor_kmin(box, r):
    """S(k) averaged over the three smallest wave vectors 2 pi / L_a."""
    values = []
    for a in range(3):
        phase = 2.0 * math.pi * r[:, a] / box[a]
        values.append((np.cos(phase).sum() ** 2 + np.sin(phase).sum() ** 2) / len(r))
    return sum(values) / 3.0


def cell_counts(box, r, sigma):
    """The molecules in each of the cubic cells of about CELL_SIGMA sigma."""
    cells = np.maximum(1, (box / (CELL_SIGMA * sigma)).astype(int))
    index = np.floor(np.mod(r, box) / box * cells).astype(int) % cells
    flat = (index[:, 0] * cells[1] + index[:, 1]) * cells[2] + index[:, 2]
    return np.bincount(flat, minlength=int(np.prod(cells)))


def phase_check(run):
    """S(k_min) early and late, and the local densities of the late frames."""
    d = json.loads((run / "input.json").read_text())
    comp = d["Components"][0]
    sigma = comp["ForceField"]["Parameters"]["Sigma"]
    frames = list(core_frames(run / "traject.xyz", comp["Name"]))
    quarter = max(1, len(frames) // 4)
    early = [structure_factor_kmin(box, r) for box, r in frames[:quarter]]
    late = [structure_factor_kmin(box, r) for box, r in frames[-quarter:]]
    counts = [cell_counts(box, r, sigma) for box, r in frames[-quarter:]]
    mean = np.mean([c.mean() for c in counts])
    dilute = np.mean([c[c < 0.5 * mean].sum() / c.sum() for c in counts])
    return {
        "N": comp["CreateNumberOfMolecules"],
        "frames": len(frames),
        "S_kmin_early": float(np.mean(early)),
        "S_kmin_late": float(np.mean(late)),
        "dilute_share": float(dilute),
        "cell_var_over_mean": float(np.mean([c.var() / c.mean() for c in counts])),
    }


def mean_sem(values):
    values = [x for x in values if math.isfinite(x)]
    if not values:
        return math.nan, math.nan
    m = sum(values) / len(values)
    if len(values) < 2:
        return m, math.nan
    return m, math.sqrt(sum((x - m) ** 2 for x in values) / (len(values) - 1) / len(values))


def lj_units(root):
    """sigma (m), epsilon (J) and m (kg) of the argon runs."""
    d = json.loads(next((root / "argon").glob("*/input.json")).read_text())
    comp = d["Components"][0]
    p = comp["ForceField"]["Parameters"]
    return p["Sigma"] * 1e-10, p["Epsilon"] * K_B, comp["Mass"] * AMU


def window(args, flag, default):
    if flag in args:
        i = args.index(flag)
        return float(args[i + 1]) * 1000.0, float(args[i + 2]) * 1000.0
    return default


def main():
    args = sys.argv[1:]
    if not args or args[0].startswith("--"):
        sys.exit(__doc__)
    root = Path(args[0])
    windows = {
        "md": window(args, "--window", (1000.0, 20000.0)),
        "argon": window(args, "--argon-window", (1000.0, 20000.0)),
    }
    runs, states = [], defaultdict(list)
    for series in ["md", "argon"]:
        tasks = root / f"tasks_{series}.txt"
        if not tasks.exists():
            continue
        for name in tasks.read_text().split():
            run = root / series / name
            if not completed(run):
                print(f"{series}/{name}: not completed, skipped")
                continue
            row = {"series": series, "name": name, **reduce_run(run, windows[series])}
            row["state"] = f"{series}/{name.rsplit('_r', 1)[0]}" if series == "md" else "argon"
            runs.append(row)
            states[row["state"]].append(row)
    phase = []
    if (root / "tasks_phase.txt").exists():
        for name in (root / "tasks_phase.txt").read_text().split():
            run = root / "phase" / name
            if not completed(run):
                print(f"phase/{name}: not completed, skipped")
                continue
            phase.append({"state": f"phase/{name}", **phase_check(run)})
    if phase:
        with open(root / "task11_phase.csv", "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(phase[0]))
            w.writeheader()
            w.writerows(phase)
        print("phase separation: S(k_min) early -> late, share of the molecules in dilute cells, var/mean of the cells")
        for p in phase:
            flag = p["S_kmin_late"] > PHASE_FLAG or p["S_kmin_late"] > 1.5 * p["S_kmin_early"]
            print(
                f"{p['state']:>14} (N {p['N']}, {p['frames']} frames): S(k_min) {p['S_kmin_early']:.3g} -> "
                f"{p['S_kmin_late']:.3g}, dilute cells {p['dilute_share']:.3f}, var/mean {p['cell_var_over_mean']:.3g}"
                + ("   <-- LOOK AT traject.xyz: separating?" if flag else "")
            )
        print(f"wrote {root / 'task11_phase.csv'}\n")
    if not runs:
        sys.exit("no completed transport runs")
    quantities = [
        "eta_mPa_s",
        "lambda_W_per_m_K",
        "D_msd_A2_per_fs",
        "D_vacf_A2_per_fs",
        "f_dimer",
        "T_mean_K",
        "drift_kT_per_ns",
    ]
    columns = ["series", "name", "state", "T_K", "N"] + quantities
    with open(root / "task11_runs.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=columns, restval="")
        w.writeheader()
        w.writerows(runs)
    summary = []
    for state, rows in states.items():
        out = {"state": state, "replicas": len(rows)}
        for q in quantities:
            out[q], out[f"{q}_sem"] = mean_sem([r[q] for r in rows if q in r])
        summary.append(out)
    columns = ["state", "replicas"] + [c for q in quantities for c in (q, f"{q}_sem")]
    with open(root / "task11.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=columns, restval="")
        w.writeheader()
        w.writerows(summary)
    for s in summary:
        print(
            f"{s['state']:>14} ({s['replicas']}): eta = {s['eta_mPa_s']:.4g} +- {s['eta_mPa_s_sem']:.2g} mPa s, "
            f"lambda = {s['lambda_W_per_m_K']:.4g} +- {s['lambda_W_per_m_K_sem']:.2g} W/(m K), "
            f"D = {s['D_msd_A2_per_fs'] * 1e-5:.4g} (VACF {s['D_vacf_A2_per_fs'] * 1e-5:.4g}) m^2/s, "
            f"T = {s['T_mean_K']:.4g} K, drift {s['drift_kT_per_ns']:.2g} kT/ns"
        )
        if s["state"] == "argon":
            sigma, eps, m = lj_units(root)
            eta_star = s["eta_mPa_s"] * 1e-3 * sigma**2 / math.sqrt(m * eps)
            lambda_star = s["lambda_W_per_m_K"] * sigma**2 / K_B * math.sqrt(m / eps)
            print(
                f"{'':>14}  eta* = {eta_star:.3f} (reference {ETA_STAR_REFERENCE}), "
                f"lambda* = {lambda_star:.3f} (reference {LAMBDA_STAR_REFERENCE})"
            )
    print(f"wrote {root / 'task11_runs.csv'} and {root / 'task11.csv'}")


if __name__ == "__main__":
    main()
