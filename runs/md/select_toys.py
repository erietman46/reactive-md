#!/usr/bin/env python3
"""Pick the representative toy models of task 7 from the toy-model table.

    git show origin/fit7-optimization:fits/quintic-fit/toy_models.tsv > toy_models.tsv
    python3 select_toys.py toy_models.tsv        # writes toy_models.json here

The table (branch fit7-optimization, fits/quintic-fit/toy_models.tsv)
lists anchor-potential parameter sets in reduced units (sigma = epsilon =
1, a = 0.2 sigma) by their switching (independent or shared size and
depth switches) and targets D_target, B_target, with the D and B each
set reaches and the fit that produced it (source). Several rows can
share a target; we take the row whose (D, B) is closest to the target
(largest relative deviation; deviations within 1e-6 of the smallest,
fit round-off, count as equal) and, among equals, the first in the file. The chosen
row's line number (the header is line 1) and source are recorded.
"""

import csv
import json
import sys
from pathlib import Path

# (name, switching, D_target, B_target)
TARGETS = [
    ("ind_D1_B10", "independent", 1.0, 10.0),
    ("ind_D4_B10", "independent", 4.0, 10.0),
    ("ind_D7_B10", "independent", 7.0, 10.0),
    ("ind_D4_B20", "independent", 4.0, 20.0),
    ("sh_D4_B15", "shared", 4.0, 15.0),
]
PARAMETERS = ["k0", "delta", "s_lo", "s_hi", "z_lo", "z_hi"]
ROUND_OFF = 1e-6


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    with open(sys.argv[1], newline="") as f:
        rows = [(i + 2, r) for i, r in enumerate(csv.DictReader(f, delimiter="\t"))]
    models = {}
    for name, switching, d_target, b_target in TARGETS:
        match = [
            (line, r)
            for line, r in rows
            if r["switching"] == switching and float(r["D_target"]) == d_target and float(r["B_target"]) == b_target
        ]
        if not match:
            sys.exit(f"select_toys.py: no row for {name}")

        def deviation(lr):
            r = lr[1]
            return max(abs(float(r["D"]) / d_target - 1), abs(float(r["B"]) / b_target - 1))

        best = min(deviation(lr) for lr in match)
        line, r = next(lr for lr in match if deviation(lr) <= best + ROUND_OFF)
        models[name] = {
            "switching": switching,
            "D_target": d_target,
            "B_target": b_target,
            **{p: float(r[p]) for p in PARAMETERS},
            "D": float(r["D"]),
            "B": float(r["B"]),
            "source": r["source"],
            "table_line": line,
            "rows_matching_target": len(match),
        }
        print(f"{name}: line {line} ({r['source']}) of {len(match)} rows, D = {float(r['D']):.6g}, B = {float(r['B']):.6g}")
    out = Path(__file__).resolve().parent / "toy_models.json"
    note = (
        "Selected by select_toys.py from fits/quintic-fit/toy_models.tsv (branch fit7-optimization); "
        "reduced units, sigma = epsilon = 1, a = 0.2 sigma"
    )
    out.write_text(json.dumps({"note": note, "a": 0.2, "models": models}, indent=2) + "\n")
    print(f"written: {out}")


if __name__ == "__main__":
    main()
