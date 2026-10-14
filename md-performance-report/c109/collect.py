"""Collects the production steps/s (median over the repeats) of the c109
benchmark runs: python collect.py <work dir>/runs

mc: `timesteps_per_second` of the production stage. LAMMPS: `Performance`
of the last run (the production). RASPA3: the production steps over its
`Total Simulation Time` of the production. Also prints the time shares the
codes report themselves.
"""

import re
import statistics
import sys
from pathlib import Path

PROD = 5000


def mc(log):
    rates = re.findall(r"timesteps_per_second\s*:\s*([0-9.]+)", log)
    return float(rates[-1]), {}


def lammps(log):
    rate = float(re.findall(r"Performance:.*?([0-9.]+) timesteps/s", log)[-1])
    loop = float(re.findall(r"Loop time of ([0-9.]+)", log)[-1])
    shares = {}
    for sec in ("Pair", "Neigh", "Comm", "Modify", "Other"):
        found = re.findall(rf"^{sec}\s*\|.*\|\s*([0-9.]+)\s*$", log, re.M)
        if found:
            shares[sec] = float(found[-1])
    shares["loop_s"] = loop
    return rate, shares


def raspa3(run):
    text = next((run / "output").glob("*.txt")).read_text()
    part = text.split("Production run CPU timings of the MD simulation")[-1]

    def get(label):
        return float(re.search(rf"{label}:?\s+([0-9.]+) \[s\]", part).group(1))

    total = get("Total Simulation Time")
    shares = {
        "gradients_s": get("Update Gradients"),
        "property_sampling_s": get("Property sampling"),
        "energy_pressure_s": get("Energy/pressure sampling"),
        "no_squish_s": get("No Squish Free Rotor Order Two"),
        "total_s": total,
    }
    return PROD / total, shares


def main():
    root = Path(sys.argv[1])
    rows = {}
    for run in sorted(root.glob("*/*/rep*")):
        variant, n = run.parent.parent.name, int(run.parent.name)
        log = (run / "log").read_text(errors="replace")
        try:
            if variant.startswith("mc"):
                rate, shares = mc(log)
            elif variant == "lammps":
                rate, shares = lammps(log)
            else:
                rate, shares = raspa3(run)
        except (IndexError, AttributeError, StopIteration):
            print(f"incomplete: {run}", file=sys.stderr)
            continue
        rows.setdefault((variant, n), []).append((rate, shares))
    sizes = sorted({n for _, n in rows})
    variants = sorted({v for v, _ in rows})
    print("| variant | " + " | ".join(f"N={n}" for n in sizes) + " |")
    print("|---|" + "---|" * len(sizes))
    for v in variants:
        cells = []
        for n in sizes:
            rates = [r for r, _ in rows.get((v, n), [])]
            if rates:
                spread = (max(rates) - min(rates)) / statistics.median(rates) * 100
                cells.append(f"{statistics.median(rates):.0f} (±{spread / 2:.0f}%, {len(rates)})")
            else:
                cells.append("-")
        print(f"| {v} | " + " | ".join(cells) + " |")
    print()
    for (v, n), runs in sorted(rows.items()):
        if runs[0][1]:
            keys = runs[0][1].keys()
            med = {k: statistics.median(s[k] for _, s in runs) for k in keys}
            print(v, n, " ".join(f"{k}={x:.3f}" for k, x in med.items()))


if __name__ == "__main__":
    main()
