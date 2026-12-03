#!/usr/bin/env python3
"""Gather the s_hi barrier sweep of task 12 into one table.

    python3 collect.py OUT_DIR

Per OUT_DIR/shi_<s_hi>/: the refitted parameters (fit_parameters.dat:
Delta, s_lo = z_lo, z_hi, k0 and the objective E), the RMS errors of
ln K_p and Delta H against JANAF (Kp_fit.dat) and the radial PMF at
298.15 K (radial_pmf.dat, column 4 W/kT): the well W_min (its minimum
below 0.75 sigma), the barrier top W_top (the maximum of W between the
well and 1.5 sigma) with its position R_top, and the barrier from the
outer (Lennard-Jones) minimum beyond it, B = W_top - W_outer. Writes
OUT_DIR/shi_sweep.csv and prints it.
"""

import csv
import math
import sys
from pathlib import Path


def params(path):
    out = {}
    for line in path.read_text().split("\n"):
        parts = line.split()
        if len(parts) == 2:
            out[parts[0]] = float(parts[1])
    return out


def pmf(path):
    rows = []
    for line in path.read_text().split("\n"):
        if line.startswith("#") or not line.strip():
            continue
        r, _, _, w, _ = (float(x) for x in line.split())
        if math.isfinite(w):
            rows.append((r, w))
    return rows


def barrier(rows):
    well = [(w, r) for r, w in rows if r < 0.75]
    if not well:
        return {}
    w_min, r_min = min(well)
    top = [(w, r) for r, w in rows if r_min < r < 1.5]
    if not top:
        return {"W_min": w_min, "R_min": r_min}
    w_top, r_top = max(top)
    outer = [w for r, w in rows if r_top < r < 2.0]
    w_outer = min(outer) if outer else float("nan")
    return {"W_min": w_min, "R_min": r_min, "W_top": w_top, "R_top": r_top, "W_outer": w_outer, "B": w_top - w_outer}


def rms_errors(path):
    k, h = [], []
    for line in path.read_text().split("\n"):
        if line.startswith("#") or not line.strip():
            continue
        _, lnk_j, lnk_m, dh_j, dh_m = (float(x) for x in line.split())
        k.append((lnk_m - lnk_j) ** 2)
        h.append((dh_m - dh_j) ** 2)
    return {"rms_lnK": math.sqrt(sum(k) / len(k)), "rms_dH_kJ": math.sqrt(sum(h) / len(h))} if k else {}


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    root = Path(sys.argv[1])
    columns = [
        "s_hi",
        "status",
        "Delta",
        "s_lo",
        "z_hi",
        "k0",
        "E",
        "rms_lnK",
        "rms_dH_kJ",
        "W_min",
        "R_min",
        "W_top",
        "R_top",
        "W_outer",
        "B",
    ]
    rows = []
    for d in sorted(root.glob("shi_*/")):
        row = {"s_hi": float(d.name.split("_")[1]), "status": "missing"}
        if (d / "fit_parameters.dat").exists() and (d / "Kp_fit.dat").exists():
            row["status"] = "done"
            p = params(d / "fit_parameters.dat")
            row.update({k: p.get(k, float("nan")) for k in ["Delta", "s_lo", "z_hi", "k0", "E"]})
            row.update(rms_errors(d / "Kp_fit.dat"))
        if (d / "radial_pmf.dat").exists():
            row.update(barrier(pmf(d / "radial_pmf.dat")))
        rows.append(row)
    with open(root / "shi_sweep.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=columns, restval="")
        w.writeheader()
        w.writerows(rows)
    print("  ".join(f"{c:>9}" for c in columns))
    for row in rows:
        cells = []
        for c in columns:
            v = row.get(c, "")
            cells.append(f"{v:>9.4g}" if isinstance(v, float) else f"{v:>9}")
        print("  ".join(cells))
    print(f"wrote {root / 'shi_sweep.csv'}")


if __name__ == "__main__":
    main()
