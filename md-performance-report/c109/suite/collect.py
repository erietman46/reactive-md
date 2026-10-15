"""Summarizes the runs of one suite label.

Usage: python collect.py <work dir> <label> [--baseline <label>]

Prints a markdown table of the production rates: the median over the
repeats, with half the spread between them in percent. MD and LAMMPS rates
are time steps per second, MC rates thousands of moves per second. With
--baseline, it adds the speed-up against that label and checks that the
`*.production.csv` files of every repeat are byte-identical to the
baseline's repeat 1 (the seeds are fixed, so an unchanged result gives
identical files). A run that did not complete is reported, not counted.
"""

import argparse
import re
import statistics
from pathlib import Path

MD_SIZES = [1000, 2000, 5000, 10000]
MC_SIZES = [250, 500, 1500, 2000]
CASES = {
    "md": ("MD, RDF + MSD every 10 steps", "steps/s", MD_SIZES),
    "md_nosample": ("MD, no sampling", "steps/s", MD_SIZES),
    "mc": ("MC translations, list (full scan at N=250: no list)", "k moves/s", MC_SIZES),
    "mc_grid": ("MC translations, MaxWalkLevel Grid (grid from N=1500, full scan below)", "k moves/s", MC_SIZES),
    "mc_fullscan": ("MC translations, MaxWalkLevel FullScan", "k moves/s", MC_SIZES),
    "mc_sample": ("MC translations, Widom + RDF every cycle", "k moves/s", MC_SIZES),
    "lammps_csvr": ("LAMMPS CSVR, RDF + MSD every 10 steps", "steps/s", MD_SIZES),
    "lammps_csvr_nosample": ("LAMMPS CSVR, no sampling", "steps/s", MD_SIZES),
}


def rate(case, log):
    if case.startswith("lammps"):
        if "Total wall time" not in log:
            return None
        return float(re.findall(r"Performance:.*?([0-9.]+) timesteps/s", log)[-1])
    if not re.search(r"status\s*:\s*completed", log):
        return None
    if case.startswith("md"):
        return float(re.findall(r"timesteps_per_second\s*:\s*([0-9.]+)", log)[-1])
    return float(re.findall(r"moves_per_second\s*:\s*([0-9.]+)", log)[-1]) / 1000.0


def rates(root, label, case, n):
    found, failed = [], []
    for rep in sorted((root / label / case / str(n)).glob("rep*")):
        log = (rep / "log").read_text(errors="replace") if (rep / "log").exists() else ""
        r = rate(case, log)
        if r is None:
            failed.append(rep.name)
        else:
            found.append(r)
    return found, failed


def identical(root, label, baseline, case, n):
    base = root / baseline / case / str(n) / "rep1"
    files = sorted(p.name for p in base.glob("*.production.csv"))
    if not files:
        return None
    differ = []
    for rep in sorted((root / label / case / str(n)).glob("rep*")):
        for f in files:
            mine = rep / f
            if not mine.exists() or mine.read_bytes() != (base / f).read_bytes():
                differ.append(f"{rep.name}/{f}")
    return differ


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("work")
    ap.add_argument("label")
    ap.add_argument("--baseline")
    args = ap.parse_args()
    root = Path(args.work) / "runs"
    cases = [c for c in CASES if (root / args.label / c).exists()]
    for case in cases:
        title, unit, sizes = CASES[case]
        print(f"\n**{title}** ({unit}, label `{args.label}`)\n")
        print("| | " + " | ".join(f"N={n}" for n in sizes) + " |")
        print("|---|" + "---|" * len(sizes))
        cells, speedups, checks = [], [], []
        for n in sizes:
            found, failed = rates(root, args.label, case, n)
            if found:
                med = statistics.median(found)
                spread = (max(found) - min(found)) / med * 50
                cell = f"{med:.1f}" if unit == "k moves/s" else f"{med:.0f}"
                cell += f" (±{spread:.0f}%)"
            else:
                med, cell = None, "–"
            if failed:
                cell += f" **failed: {', '.join(failed)}**"
            cells.append(cell)
            if args.baseline:
                bfound, _ = rates(root, args.baseline, case, n)
                speedups.append(f"×{med / statistics.median(bfound):.2f}" if med and bfound else "–")
                differ = identical(root, args.label, args.baseline, case, n)
                if differ is None:
                    checks.append("no files")
                else:
                    checks.append("identical" if not differ else "**differs**: " + ", ".join(differ))
        print("| rate | " + " | ".join(cells) + " |")
        if args.baseline:
            print(f"| vs `{args.baseline}` | " + " | ".join(speedups) + " |")
            print("| output | " + " | ".join(checks) + " |")


if __name__ == "__main__":
    main()
