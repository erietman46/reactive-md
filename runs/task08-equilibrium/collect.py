#!/usr/bin/env python3
"""Gather the task 8 equilibrium campaign into tables: mean +- standard error.

    python3 collect.py ROOT          # ROOT: the OUT_DIR of make_inputs.py

Reads every completed run ROOT/<series>/<run>/ (input.json, the
production tables clusters, averages, cluster_contacts,
cluster_chemical_bonds and samples), reduces each to one row, groups the
replicas of a state point (series, T, rho*) and gives per quantity the
mean over the replicas and its standard error (std / sqrt(n); with a
single replica the run's own block error). Prints the tables and writes

  ROOT/runs.csv       one row per run
  ROOT/summary.csv    one row per (series, T, rho*): <q>_mean, <q>_sem
  ROOT/contacts.csv   the false-positive table: per state point, cluster
                      size and contact class the bonds per sample, mean R,
                      s and pair energy (replica means)
  ROOT/dilute.csv     the dilute check (series dilute)

Per run (production; fractions of the molecules N):
  x_monomer    N_1 / N, the monomers
  f_dimer      2 N_2 / N (roadmap 9.1), the dimer fraction
  f_trimer     3 N_3 / N, the molecules in trimers
  f_larger     the molecules in clusters of 4 or more (1 - the others)
  bond_A       the mean core-core bond length
  fp_bonds     the bonds of clusters of 3 or more without a chemical patch
               contact (s >= z_hi), per bond of those clusters: the
               false-positive share of the radial criterion
  trimer_2chem the trimers with two chemical bonds (doubly bonded
               units), per trimer
  dimer_chem   the dimer bonds with a chemical contact, per dimer bond
  U_kJmol      the potential energy per molecule, kJ/mol
  P_bar        the pressure (N kT / V + the molecular virial), bar
  avbmc_accepted
               the accepted AVBMC moves of the production (in and out):
               each makes or breaks a bond (or moves one), so in a liquid,
               where they are rare, they count the independent changes of
               the composition (NaN for MD)
  drift_fd     the dimer fraction of AVBMC (a molecule with a neighbor
               within the bonded radius, the samples table) in the last
               fifth of the production less the first fifth: an
               equilibrated run scatters about 0
  Kn_A3        fd / (2 rho (1 - fd)^2), roadmap eq. (19); the
               thermodynamic K_n only in the dilute limit

The dilute check (dilute.csv), per temperature: the sampled f_d and
K_n (eq. 19, replicas), the exact K_n of kn_exact.py, the f_d an ideal
monomer-dimer mixture of the same N and V has in the canonical ensemble
with the exact K_n (exact for any N: P(N_d + 1) / P(N_d) = (K_n / V)
N_m (N_m - 1) / (N_d + 1)), z = (sampled - ideal) / sem, ln K_p of the
sample, of the model and of JANAF (p0 = 1 bar), and the trimer fraction.

The start check: grid (all-monomer start) against dimers (all-dimer
start) at the same state point; the MD check: md against grid at 300 K
and rho* 0.4. Each as the two means, the difference and z; they agree
when |z| <= 2.
"""

import csv
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True  # no __pycache__ in runs/
from kn_exact import Model, janaf, kn, ln_kp  # noqa: E402  (this directory)

KB = 1.380649e-23
AVOGADRO = 6.02214076e23
QUANTITIES = [
    "x_monomer",
    "f_dimer",
    "f_trimer",
    "f_larger",
    "bond_A",
    "fp_bonds",
    "trimer_2chem",
    "dimer_chem",
    "U_kJmol",
    "P_bar",
    "drift_fd",
    "avbmc_accepted",
    "Kn_A3",
]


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


def mean_row(table, column):
    """The `mean` row of a block-averages table, and its `std` (block error)."""
    stats = table["statistic"]
    return table[column][stats.index("mean")], table[column][stats.index("std")]


def ratio(num, den):
    return num / den if den > 0 else math.nan


def reduce_run(run):
    """One row of numbers per completed run, None otherwise."""
    stdout = run / "stdout.txt"
    if not stdout.exists() or "completed" not in stdout.read_text().split("Status")[-1]:
        return None
    d = json.loads((run / "input.json").read_text())
    n = d["Components"][0]["CreateNumberOfMolecules"]
    volume = math.prod(d["Systems"][0]["BoxLengths"])  # A^3
    t = d["ExternalTemperature"]
    clusters = read_table(run / "clusters.production.csv")
    averages = read_table(run / "averages.production.csv")
    row = {"T": t, "N": n, "volume_A3": volume}
    counts = [mean_row(clusters, f"clusters_of_{k}")[0] for k in (1, 2, 3)]
    row["x_monomer"] = counts[0] / n
    row["f_dimer"] = 2 * counts[1] / n
    row["f_trimer"] = 3 * counts[2] / n
    row["f_larger"] = 1 - row["x_monomer"] - row["f_dimer"] - row["f_trimer"]
    row["f_dimer_block_err"] = 2 * mean_row(clusters, "clusters_of_2")[1] / n
    row["bond_A"] = mean_row(clusters, "mean_bond_length_A")[0]

    contacts = read_table(run / "cluster_contacts.production.csv")
    bonds = defaultdict(float)
    for label, size, count in zip(contacts["contact"], contacts["cluster_size"], contacts["bonds"]):
        bonds[(int(size) == 2, label)] += count
    larger = sum(v for (dimer, _), v in bonds.items() if not dimer)
    row["fp_bonds"] = ratio(larger - bonds[(False, "chemical")], larger)
    dimers = sum(v for (dimer, _), v in bonds.items() if dimer)
    row["dimer_chem"] = ratio(bonds[(True, "chemical")], dimers)
    chemical = read_table(run / "cluster_chemical_bonds.production.csv")
    k = chemical["cluster_size"].index(3.0)
    row["trimer_2chem"] = ratio(chemical["chemical_bonds_2"][k], chemical["clusters"][k])

    u = mean_row(averages, "potential_energy_per_particle_K")[0]
    row["U_kJmol"] = u * KB * AVOGADRO / 1000
    row["P_bar"] = mean_row(averages, "pressure_Pa")[0] / 1e5
    samples = read_table(run / "samples.production.csv")["dimer_fraction_box1"]
    fifth = max(1, len(samples) // 5)
    row["drift_fd"] = float(np.mean(samples[-fifth:]) - np.mean(samples[:fifth]))
    row["avbmc_accepted"] = avbmc_accepted(stdout.read_text())
    rho = n / volume
    fd = row["f_dimer"]
    row["Kn_A3"] = ratio(fd, 2 * rho * (1 - fd) ** 2)
    row["contacts"] = contacts
    return row


def avbmc_accepted(stdout):
    """The accepted AVBMC moves of the last (production) move table."""
    moves = stdout.split("= Moves =")
    if len(moves) < 2:
        return math.nan
    accepted = 0
    for line in moves[-1].splitlines():
        cells = line.split()
        if cells and cells[0] in ("avbmc_in", "avbmc_out"):
            accepted += int(cells[3])
    return accepted


def state_of(series, name):
    """(T, rho*) of a run directory name T<T>_rho<rho>_r<k> or T<T>_r<k>."""
    parts = name.split("_")
    t = float(parts[0][1:])
    rho = float(parts[1][3:]) if parts[1].startswith("rho") else math.nan
    return t, rho


def mean_sem(values, own_errors=None):
    values = np.array([v for v in values if not math.isnan(v)])
    if len(values) == 0:
        return math.nan, math.nan
    if len(values) == 1:
        return values[0], own_errors[0] if own_errors else math.nan
    return values.mean(), values.std(ddof=1) / math.sqrt(len(values))


def canonical_dimer_fraction(k_a3, volume, n):
    """<2 N_d / N> of an ideal monomer-dimer mixture of n molecules in volume."""
    log_w = [0.0]
    for nd in range(n // 2):
        nm = n - 2 * nd
        log_w.append(log_w[-1] + math.log(k_a3 / volume * nm * (nm - 1) / (nd + 1)))
    log_w = np.array(log_w)
    w = np.exp(log_w - log_w.max())
    return float(2 * (np.arange(len(w)) * w).sum() / w.sum() / n)


def z_score(a, b):
    (ma, sa), (mb, sb) = a, b
    return (mb - ma) / math.hypot(sa, sb) if math.hypot(sa, sb) > 0 else math.nan


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    root = Path(sys.argv[1])
    runs = []
    for series_dir in sorted(p for p in root.iterdir() if p.is_dir()):
        if series_dir.name == "prepare":
            continue
        for run in sorted(p for p in series_dir.iterdir() if p.is_dir()):
            row = reduce_run(run)
            if row is None:
                print(f"incomplete: {run}", file=sys.stderr)
                continue
            t, rho = state_of(series_dir.name, run.name)
            row.update(series=series_dir.name, run=run.name, rho_star=rho)
            runs.append(row)
    if not runs:
        sys.exit(f"collect.py: no completed run under {root}")

    columns = ["series", "run", "T", "rho_star", "N", *QUANTITIES]
    with open(root / "runs.csv", "w") as f:
        out = csv.writer(f)
        out.writerow(columns)
        for r in runs:
            out.writerow([r[c] for c in columns])

    groups = defaultdict(list)
    for r in runs:
        groups[(r["series"], r["T"], r["N"], r["volume_A3"])].append(r)
    summary = {}
    for key, members in sorted(groups.items()):
        stats = {}
        for q in QUANTITIES:
            own = [m["f_dimer_block_err"] for m in members] if q == "f_dimer" else None
            stats[q] = mean_sem([m[q] for m in members], own)
        stats["replicas"] = len(members)
        stats["rho_star"] = members[0]["rho_star"]
        summary[key] = stats

    model = Model()
    sigma3 = model.sigma**3
    with open(root / "summary.csv", "w") as f:
        out = csv.writer(f)
        out.writerow(
            ["series", "T", "N", "rho_star", "replicas"] + [f"{q}_{s}" for q in QUANTITIES for s in ("mean", "sem")]
        )
        for (series, t, n, volume), s in summary.items():
            rho = n / volume * sigma3
            out.writerow([series, t, n, f"{rho:.6g}", s["replicas"]] + [v for q in QUANTITIES for v in s[q]])

    print("Equilibrium composition, mean +- sem over the replicas (production)")
    header = f"{'series':8} {'T_K':>7} {'rho*':>8} {'n':>2}"
    for q in ["x_monomer", "f_dimer", "f_trimer", "f_larger", "bond_A", "fp_bonds", "trimer_2chem", "U_kJmol", "P_bar", "drift_fd", "avbmc_accepted"]:
        header += f" {q:>21}"
    print(header)
    for (series, t, n, volume), s in summary.items():
        line = f"{series:8} {t:7.2f} {n / volume * sigma3:8.3g} {s['replicas']:2d}"
        for q in ["x_monomer", "f_dimer", "f_trimer", "f_larger", "bond_A", "fp_bonds", "trimer_2chem", "U_kJmol", "P_bar", "drift_fd", "avbmc_accepted"]:
            m, e = s[q]
            line += f" {m:10.4g} +- {e:8.2g}"
        print(line)

    # The false-positive table: replica means of the contacts rows.
    with open(root / "contacts.csv", "w") as f:
        out = csv.writer(f)
        out.writerow(["series", "T", "rho_star", "cluster_size", "contact", "bonds_per_sample", "mean_r_A", "mean_s_A", "mean_energy_K"])
        for (series, t, n, volume), members in sorted(groups.items()):
            table = members[0]["contacts"]
            for k, (label, size) in enumerate(zip(table["contact"], table["cluster_size"])):
                per_sample = np.mean([m["contacts"]["bonds_per_sample"][k] for m in members])
                weights = np.array([m["contacts"]["bonds"][k] for m in members])
                means = []
                for col in ["mean_r_A", "mean_s_A", "mean_energy_K"]:
                    values = np.array([m["contacts"][col][k] for m in members], dtype=float)
                    ok = weights > 0
                    means.append(np.average(values[ok], weights=weights[ok]) if ok.any() else math.nan)
                out.writerow([series, t, f"{n / volume * sigma3:.6g}", int(size), label, per_sample, *means])

    dilute = {key: s for key, s in summary.items() if key[0] == "dilute"}
    if dilute:
        reference = janaf()
        print("\nDilute check: sampled against the exact orientational integral (K_n in A^3)")
        print(
            f"{'T_K':>7} {'rho*':>9} {'f_d sampled':>20} {'f_d ideal':>9} {'z':>6} "
            f"{'Kn sampled':>22} {'Kn exact':>11} {'lnKp samp':>10} {'lnKp model':>10} {'lnKp JANAF':>10} {'f_trimer':>18}"
        )
        with open(root / "dilute.csv", "w") as f:
            out = csv.writer(f)
            out.writerow(
                ["T", "N", "rho_star", "f_dimer", "f_dimer_sem", "f_dimer_ideal", "z", "Kn_sampled_A3",
                 "Kn_sampled_sem_A3", "Kn_exact_A3", "lnKp_sampled", "lnKp_model", "lnKp_janaf", "f_trimer", "f_trimer_sem"]
            )
            for (_, t, n, volume), s in sorted(dilute.items()):
                k_exact = kn(t, model)[0]
                ideal = canonical_dimer_fraction(k_exact, volume, n)
                fd, fd_sem = s["f_dimer"]
                k_mean, k_sem = s["Kn_A3"]
                z = (fd - ideal) / fd_sem if fd_sem > 0 else math.nan
                ln_s = ln_kp(k_mean, t) if k_mean > 0 else math.nan
                row = [t, n, n / volume * sigma3, fd, fd_sem, ideal, z, k_mean, k_sem, k_exact,
                       ln_s, ln_kp(k_exact, t), reference.get(t, math.nan), *s["f_trimer"]]
                out.writerow(row)
                print(
                    f"{t:7.2f} {n / volume * sigma3:9.3g} {fd:9.5f} +- {fd_sem:7.5f} {ideal:9.5f} {z:6.2f} "
                    f"{k_mean:10.4g} +- {k_sem:8.2g} {k_exact:11.4g} {ln_s:10.4f} {ln_kp(k_exact, t):10.4f} "
                    f"{reference.get(t, math.nan):10.4f} {s['f_trimer'][0]:8.2g} +- {s['f_trimer'][1]:7.2g}"
                )

    print("\nChecks: z = (second - first) / combined sem; |z| <= 2 agrees")
    for (series, t, n, volume), s in summary.items():
        partner = {"dimers": "grid", "md": "grid"}.get(series)
        key = (partner, t, n, volume)
        if partner is None or key not in summary:
            continue
        for q in ["f_dimer", "f_trimer", "x_monomer", "U_kJmol"]:
            a, b = summary[key][q], s[q]
            print(
                f"{partner} -> {series} T {t:g} rho* {n / volume * sigma3:.3g} {q:9}: "
                f"{a[0]:.5g} +- {a[1]:.2g} vs {b[0]:.5g} +- {b[1]:.2g}, z = {z_score(a, b):.2f}"
            )


if __name__ == "__main__":
    main()
