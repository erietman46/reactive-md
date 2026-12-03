#!/usr/bin/env python3
"""Compare the hybrid and the local Monte Carlo of task 9.

    python3 collect.py OUT_DIR

Per completed run of local/ and hybrid/ (production tables):

  U_K          the mean potential energy per molecule (averages, K)
  P_bar        the mean pressure (averages)
  f_dimer      2 N_dimers / N (clusters)
  tau_U        the integrated autocorrelation time of the potential
               energy (samples.production.csv), in cycles: 1 + 2 sum of
               the normalised autocorrelation up to the first lag where
               it falls below zero (at most a third of the samples and
               MAX_LAG lags)
  seconds      the wall time of the run (stdout)
  cost_U       seconds per independent sample of U: seconds / production
               cycles * tau_U

Per (series, rho*) the mean over the replicas and its standard error;
then per rho* the hybrid against the local series: the averages must
agree (|z| <= 2, z the difference over its combined standard error),
and cost_U(local) / cost_U(hybrid) is the speed-up of the hybrid move.
Writes OUT_DIR/task09_runs.csv and OUT_DIR/task09.csv.
"""

import csv
import math
import re
import sys
from collections import defaultdict
from pathlib import Path

MAX_LAG = 2000
QUANTITIES = ["U_K", "P_bar", "f_dimer", "tau_U", "seconds", "cost_U"]


def read_table(path):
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


def mean_row(table, column):
    return table[column][table["statistic"].index("mean")]


def integrated_time(x):
    n = len(x)
    if n < 4:
        return math.nan
    m = sum(x) / n
    var = sum((a - m) ** 2 for a in x) / n
    if var == 0:
        return math.nan
    tau = 1.0
    for lag in range(1, min(n // 3, MAX_LAG)):
        c = sum((x[i] - m) * (x[i + lag] - m) for i in range(n - lag)) / ((n - lag) * var)
        if c < 0:
            break
        tau += 2 * c
    return tau


def reduce_run(run):
    stdout = (run / "stdout.txt").read_text()
    row = {}
    av = read_table(run / "averages.production.csv")
    row["U_K"] = mean_row(av, "potential_energy_per_particle_K")
    row["P_bar"] = mean_row(av, "pressure_Pa") / 1e5
    cl = read_table(run / "clusters.production.csv")
    row["f_dimer"] = 2 * mean_row(cl, "clusters_of_2") / mean_row(cl, "molecules")
    s = read_table(run / "samples.production.csv")
    cycles = s["cycle"]
    every = cycles[1] - cycles[0] if len(cycles) > 1 else 1
    row["tau_U"] = integrated_time(s["potential_energy_per_particle_box1_K"]) * every
    m = re.search(r"^production_cycles\s*:\s*(\d+)", stdout, re.MULTILINE)
    # the last report is the production's
    w = re.findall(r"^wall_time_s\s*:\s*([\d.eE+-]+)", stdout, re.MULTILINE)
    row["seconds"] = float(w[-1]) if w else math.nan
    production = int(m.group(1)) if m else len(cycles) * every
    row["cost_U"] = row["seconds"] / production * row["tau_U"]
    h = re.findall(r"^hybrid_mc\s+\d+\s+\d+\s+\d+\s+([\d.]+)", stdout, re.MULTILINE)
    row["hybrid_acceptance"] = float(h[-1]) if h else ""
    return row


def mean_sem(values):
    values = [x for x in values if isinstance(x, float) and math.isfinite(x)]
    if not values:
        return math.nan, math.nan
    m = sum(values) / len(values)
    if len(values) < 2:
        return m, math.nan
    return m, math.sqrt(sum((x - m) ** 2 for x in values) / (len(values) - 1) / len(values))


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    root = Path(sys.argv[1])
    runs, groups = [], defaultdict(list)
    for series in ["local", "hybrid"]:
        tasks = root / f"tasks_{series}.txt"
        if not tasks.exists():
            continue
        for name in tasks.read_text().split():
            run = root / series / name
            stdout = run / "stdout.txt"
            if not stdout.exists() or "completed" not in stdout.read_text().split("Status")[-1]:
                print(f"{series}/{name}: not completed, skipped")
                continue
            rho = name.rsplit("_r", 1)[0]
            row = {"series": series, "name": name, "state": rho, **reduce_run(run)}
            runs.append(row)
            groups[(series, rho)].append(row)
    if not runs:
        sys.exit("no completed runs")
    with open(root / "task09_runs.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["series", "name", "state", *QUANTITIES, "hybrid_acceptance"])
        w.writeheader()
        w.writerows(runs)
    summary = {}
    for key, rows in groups.items():
        summary[key] = {q: mean_sem([r[q] for r in rows]) for q in QUANTITIES}
        summary[key]["replicas"] = len(rows)
    out = []
    for (series, rho), s in sorted(summary.items()):
        row = {"series": series, "state": rho, "replicas": s["replicas"]}
        for q in QUANTITIES:
            row[q], row[f"{q}_sem"] = s[q]
        out.append(row)
    with open(root / "task09.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)
    for rho in sorted({k[1] for k in summary}):
        a, b = summary.get(("local", rho)), summary.get(("hybrid", rho))
        if not a or not b:
            continue
        print(f"{rho}: hybrid against local ({b['replicas']} and {a['replicas']} replicas)")
        for q in ["U_K", "P_bar", "f_dimer"]:
            (ma, sa), (mb, sb) = a[q], b[q]
            z = (mb - ma) / math.hypot(sa, sb) if math.hypot(sa, sb) > 0 else math.nan
            print(f"  {q:>8}: local {ma:.5g} +- {sa:.2g}, hybrid {mb:.5g} +- {sb:.2g}, z = {z:.2f}")
        print(f"  speed-up per independent U sample: {a['cost_U'][0] / b['cost_U'][0]:.3g}")
    print(f"wrote {root / 'task09_runs.csv'} and {root / 'task09.csv'}")


if __name__ == "__main__":
    main()
