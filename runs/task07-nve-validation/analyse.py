#!/usr/bin/env python3
"""The NVE validation of roadmap task 7: metrics, pass/fail, convergence.

    python3 analyse.py /scratch/$USER/no2-runs/task07-nve-validation

For the toy models, run it once per model: <root>/toys/<model>.

Reads every <root>/<test>/dt<dt*>/ (input.json, its RestartFile, stdout.txt,
samples.production.csv, traject.xyz, coordnew.xyz), prints one table per
test and writes <root>/task07_summary.csv and, per test,
<root>/energy/<test>.dat (e_E against t/tau, one column per step) for
plot_task07.gp.

Per run (reduced units: sigma, epsilon, m, tau, v0 = sigma / tau):
  status      completed, or failed (the run's own guard stopped it: the
              energy left its start by more than kT per molecule)
  t_tau       the time reached
  eE_max      max |e_E(t)|, e_E = (E(t) - E(0)) / (N epsilon), E the total
              energy (no thermostat), over the samples
  eE_rms      the rms of e_E
  drift       the least-squares slope of e_E(t), per tau
  momentum    |P(end) - P(start)| / (N m v0)
  angular     two-molecule tests: |L(end) - L(start)| / (N m sigma v0),
              L about the centre of mass
  pos_res     max | |r_patch - r_core| / a - 1 | over start, frames and end
  vel_res     max |(r_patch - r_core) . (v_patch - v_core)| / (a v0), start and end
  p           the observed order of eE_max against the next smaller step:
              ln(eE_max(dt) / eE_max(dt')) / ln(dt / dt')
  pass        every tolerance met (TOLERANCES; see runs/README.md)
Per test: the largest step that passes, with every smaller tested step
passing too.
"""

import csv
import json
import math
import re
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True  # no __pycache__ in runs/
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "campaign-B-mc-then-md"))
from collect import read_table, xyz_frames  # noqa: E402  (../campaign-B-mc-then-md/collect.py)

# The pass tolerances (runs/README.md gives the reason for each).
TOLERANCES = {
    "eE_max": 1e-3,
    "drift": 1e-4,
    "momentum": 1e-10,
    "angular": 1e-10,
    "pos_res": 1e-10,
    "vel_res": 1e-10,
}
COLUMNS = ["t_tau", "eE_max", "eE_rms", "drift", "momentum", "angular", "pos_res", "vel_res"]


def sites(path):
    """(box, core positions, patch positions, core velocities, patch velocities) of an XYZ."""
    box, r, v = next(xyz_frames(path))
    n = len(r) // 2
    return box, r[:n], r[n:], v[:n], v[n:]


def bonds(box, rc, rp):
    d = rp - rc
    return d - box * np.round(d / box)


def run_metrics(d):
    inp = json.loads((d / "input.json").read_text())
    comp = inp["Components"][0]
    params = comp["ForceField"]["Parameters"]
    sigma, eps, mass = params["Sigma"], params["Epsilon"], comp["Mass"]
    a = comp["Sites"]["CorePatchDistance"]
    mp = comp["Sites"].get("PatchMass", mass - comp["Sites"].get("CoreMass", mass / 2))
    mc = mass - mp
    tau = sigma * 1e-10 * math.sqrt(mass * 1.66053906660e-27 / (eps * 1.380649e-23)) * 1e15
    v0 = sigma / tau
    dt = inp["MolecularDynamics"]["TimeStep"]

    row = dict.fromkeys(COLUMNS, float("nan"))
    stdout = (d / "stdout.txt").read_text() if (d / "stdout.txt").exists() else ""
    m = re.search(r"^status\s*:\s*(\w+)", stdout, re.MULTILINE)
    row["status"] = m.group(1) if m else "missing"
    if row["status"] == "missing":
        return row, None
    m = re.search(r"^production_cycles\s*:\s*(\d+)", stdout, re.MULTILINE)
    row["t_tau"] = int(m.group(1)) * dt / tau if m else float("nan")

    s = read_table(d / "samples.production.csv")
    t = s["cycle"] * dt / tau
    e = (s["total_energy_per_particle_box1_K"] - s["total_energy_per_particle_box1_K"][0]) / eps
    row["eE_max"] = float(np.abs(e).max())
    row["eE_rms"] = float(np.sqrt(np.mean(e**2)))
    row["drift"] = float(np.polyfit(t, e, 1)[0]) if len(t) > 2 else float("nan")

    # The start state: the input's RestartFile (start.xyz, or for --linked
    # fluids the final state of the preparation).
    start, end = sites(d / inp.get("RestartFile", "start.xyz")), sites(d / "coordnew.xyz")
    n = len(start[1])
    momentum = [mc * vc.sum(0) + mp * vp.sum(0) for _, _, _, vc, vp in (start, end)]
    row["momentum"] = float(np.linalg.norm(momentum[1] - momentum[0])) / (n * mass * v0)
    if n == 2:
        angular = []
        for box, rc, rp, vc, vp in (start, end):
            # Whole molecules near molecule 1 (minimum images), then L about the COM.
            rp = rc + bonds(box, rc, rp)
            shift = rc[1] - rc[0]
            shift = shift - box * np.round(shift / box) - shift
            rc, rp = rc.copy(), rp.copy()
            rc[1] += shift
            rp[1] += shift
            r = np.vstack([rc, rp])
            v = np.vstack([vc, vp])
            w = np.array([mc] * n + [mp] * n)[:, None]
            com, vcom = (w * r).sum(0) / w.sum(), (w * v).sum(0) / w.sum()
            angular.append((w * np.cross(r - com, v - vcom)).sum(0))
        row["angular"] = float(np.linalg.norm(angular[1] - angular[0])) / (n * mass * sigma * v0)

    pos = []
    for box, rc, rp, *_ in [start, end]:
        pos.append(np.abs(np.linalg.norm(bonds(box, rc, rp), axis=1) / a - 1).max())
    frames = d / inp["Output"]["Trajectory"].get("File", "traject.xyz")
    if frames.exists():
        for box, r, _ in xyz_frames(frames):
            pos.append(np.abs(np.linalg.norm(bonds(box, r[:n], r[n:]), axis=1) / a - 1).max())
    row["pos_res"] = float(max(pos))
    row["vel_res"] = float(
        max(np.abs((bonds(box, rc, rp) * (vp - vc)).sum(1)).max() for box, rc, rp, vc, vp in (start, end)) / (a * v0)
    )
    return row, (t, e)


def passes(row):
    if row["status"] != "completed":
        return False
    return all(not (abs(row[k]) > tol) for k, tol in TOLERANCES.items())  # NaN (not measured) passes


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    root = Path(sys.argv[1])
    rows, curves = [], {}
    for d in sorted(root.glob("*/dt*/")):
        if not (d / "input.json").exists():
            continue
        test, dt_star = d.parent.name, float(d.name[2:])
        row = {"test": test, "dt_star": dt_star}
        try:
            metrics, curve = run_metrics(d)
        except (OSError, ValueError, KeyError, IndexError, StopIteration) as err:
            metrics, curve = dict.fromkeys(COLUMNS, float("nan")), None
            metrics["status"] = f"unreadable ({err})"
        row.update(metrics)
        rows.append(row)
        if curve is not None:
            curves.setdefault(test, {})[dt_star] = curve
    if not rows:
        sys.exit(f"analyse.py: no runs under {root}")

    tests = list(dict.fromkeys(r["test"] for r in rows))
    out_rows = []
    for test in tests:
        group = sorted((r for r in rows if r["test"] == test), key=lambda r: -r["dt_star"])
        for big, small in zip(group, group[1:] + [None]):
            big["pass"] = passes(big)
            big["p"] = float("nan")
            if small and big["status"] == small["status"] == "completed" and small["eE_max"] > 0:
                big["p"] = math.log(big["eE_max"] / small["eE_max"]) / math.log(big["dt_star"] / small["dt_star"])
        # The largest step that passes with every smaller step passing.
        largest = None
        for r in reversed(group):
            if not r["pass"]:
                break
            largest = r["dt_star"]
        print(f"\n{test}: largest passing dt* = {largest if largest else 'none'}")
        head = ["dt*", "status", "t_tau", "eE_max", "eE_rms", "drift", "p", "momentum", "angular", "pos_res", "vel_res", "pass"]
        lines = [head]
        for r in group:
            lines.append(
                [f"{r['dt_star']:.7f}".rstrip("0"), r["status"]]
                + [f"{r[k]:.3g}" if np.isfinite(r[k]) else "-" for k in head[2:-1]]
                + ["yes" if r["pass"] else "NO"]
            )
            out_rows.append({**r, "largest_passing_dt_star": largest})
        widths = [max(len(line[i]) for line in lines) for i in range(len(head))]
        for line in lines:
            print("  ".join(x.rjust(w) for x, w in zip(line, widths)))

    keys = ["test", "dt_star", "status", *COLUMNS, "p", "pass", "largest_passing_dt_star"]
    with open(root / "task07_summary.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys, extrasaction="ignore")
        w.writeheader()
        w.writerows(out_rows)
    (root / "energy").mkdir(exist_ok=True)
    for test, by_dt in curves.items():
        # The steps share the sample times; a step that stopped early is padded with NaN.
        length = max(len(t) for t, _ in by_dt.values())
        time = next(t for t, _ in by_dt.values() if len(t) == length)
        cols, head = [time], ["t_tau"]
        # One column per step of the test, largest first (all NaN for a run without samples).
        for dt_star in sorted({r["dt_star"] for r in rows if r["test"] == test}, reverse=True):
            e = by_dt.get(dt_star, (None, np.array([])))[1]
            cols.append(np.concatenate([e, np.full(length - len(e), np.nan)]))
            head.append(f"eE_dt{dt_star:.7f}".rstrip("0"))
        np.savetxt(root / "energy" / f"{test}.dat", np.column_stack(cols), fmt="%.6g", header=" ".join(head))
    print(f"\nwritten: {root / 'task07_summary.csv'}, {root / 'energy'}/<test>.dat")
    print("tolerances: " + ", ".join(f"{k} <= {v:g}" for k, v in TOLERANCES.items()))


if __name__ == "__main__":
    main()
