#!/usr/bin/env python3
"""Reduce the liquid sweep (make_inputs.py) and set it against the experiment.

    python3 collect.py OUT_DIR [--window LO HI]

The per-run reduction is task 11's (../task11-viscosity/collect.py: eta
and lambda from the Einstein-Helfand slopes over the window, 1 to 20 ps
by default, D from the MSD and the VACF, the dimer fraction, T and the
drift). Per temperature: the mean over the replicas and its standard
error, and the measured viscosity and thermal conductivity of the
saturated liquid (experiment.py). Writes OUT_DIR/task14_runs.csv and
OUT_DIR/task14.csv.
"""

import csv
import importlib.util
import sys
from collections import defaultdict
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import experiment  # noqa: E402

spec = importlib.util.spec_from_file_location("collect11", HERE.parent / "task11-viscosity" / "collect.py")
c11 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(c11)

QUANTITIES = ["eta_mPa_s", "lambda_W_per_m_K", "D_msd_A2_per_fs", "D_vacf_A2_per_fs", "f_dimer", "T_mean_K",
              "drift_kT_per_ns"]


def reduce(root, window_fs):
    """The completed md/ runs, one row each, grouped by temperature."""
    states = defaultdict(list)
    for name in (root / "tasks_md.txt").read_text().split():
        run = root / "md" / name
        if not c11.completed(run):
            print(f"md/{name}: not completed, skipped")
            continue
        row = {"name": name, **c11.reduce_run(run, window_fs)}
        states[row["T_K"]].append(row)
    return states


def main():
    args = sys.argv[1:]
    if not args or args[0].startswith("--"):
        sys.exit(__doc__)
    root = Path(args[0])
    states = reduce(root, c11.window(args, "--window", (1000.0, 20000.0)))
    if not states:
        sys.exit("no completed runs")
    runs = [r for rows in states.values() for r in rows]
    with open(root / "task14_runs.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["name", "T_K", "N"] + QUANTITIES, restval="")
        w.writeheader()
        w.writerows(runs)
    summary = []
    for t in sorted(states):
        out = {"T_K": t, "replicas": len(states[t])}
        for q in QUANTITIES:
            out[q], out[f"{q}_sem"] = c11.mean_sem([r[q] for r in states[t] if q in r])
        out["eta_exp_mPa_s"] = experiment.viscosity_mPa_s(t)
        out["lambda_exp_W_per_m_K"] = experiment.conductivity_W_per_m_K(t)
        summary.append(out)
    with open(root / "task14.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(summary[0]))
        w.writeheader()
        w.writerows(summary)
    print(f"{'T/K':>5} {'eta model':>16} {'eta exp':>8}  {'lambda model':>17} {'lambda exp':>10}  "
          f"{'D/1e-9 m2/s':>11} {'f_dimer':>7} {'T_mean':>7} {'drift kT/ns':>11}")
    for s in summary:
        print(f"{s['T_K']:5g} {s['eta_mPa_s']:9.3f}+-{s['eta_mPa_s_sem']:<5.2g} {s['eta_exp_mPa_s']:8.3f}  "
              f"{s['lambda_W_per_m_K']:10.4f}+-{s['lambda_W_per_m_K_sem']:<5.2g} {s['lambda_exp_W_per_m_K']:10.4f}  "
              f"{s['D_msd_A2_per_fs'] * 1e4:11.3f} {s['f_dimer']:7.4f} {s['T_mean_K']:7.2f} {s['drift_kT_per_ns']:11.2g}")
    print("eta in mPa s, lambda in W/(m K); exp: Larrain and Bonilla (1974), the saturated liquid")
    print(f"wrote {root / 'task14_runs.csv'} and {root / 'task14.csv'}")


if __name__ == "__main__":
    main()
