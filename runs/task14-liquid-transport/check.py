#!/usr/bin/env python3
"""The test before the sweep: is it a liquid, and how long must the runs be?

    python3 check.py OUT_DIR [--window LO HI] [--target PERCENT] [--replicas R]

Reads the --check runs (make_inputs.py OUT_DIR --check: 2 replicas of
1 ns per temperature) and answers two questions per temperature.

1. Liquid or solid. The measured densities (rho* 0.98 to 1.03) lie about
   where the Lennard-Jones fluid freezes. A liquid's centre-of-mass MSD
   grows linearly without bound; a solid's levels off below about
   0.1 sigma^2 (the Lindemann vibration). check.py takes the MSD at the
   last lag of diffusion.production.csv, in sigma^2, and the ratio of its
   slope over the last half of the lags to that over the first half
   (about 1 for a liquid, near 0 for a solid), and flags SOLID? when the
   MSD stays under 1 sigma^2 or the ratio under 0.5. A 256-molecule box
   that has not frozen in 1 ns may still be a supercooled liquid: that
   is still the liquid the experiment measures, so its transport counts.

2. The run length. From the scatter of eta and lambda over the replicas
   (relative standard deviation s of one run of t ns), the length each
   of R replicas (--replicas, default 4) needs for a relative standard
   error of the mean of TARGET percent (--target, default 5):
   t_needed = t s^2 / (R target^2), the error falling as 1/sqrt(t).
   With only two replicas s is itself uncertain by some 70%: read the
   answer as a factor-of-two guide, and take the larger of eta and lambda.
"""

import importlib.util
import math
import sys
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("collect14", HERE / "collect.py")
c14 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(c14)
c11 = c14.c11

LIQUID_MSD_SIGMA2 = 1.0
LIQUID_RATIO = 0.5


def msd_check(run, sigma):
    """The MSD at the last lag (sigma^2) and the late/early slope ratio."""
    d = c11.json.loads((run / "input.json").read_text())
    name = d["Components"][0]["Name"]
    msd = c11.read_table(run / "diffusion.production.csv")
    t, y = msd["time_fs"], msd[f"msd_{name}_A2"]
    half = t[len(t) // 2]
    early = c11.slope(t, y, (t[1] if len(t) > 1 else 0.0, half))
    late = c11.slope(t, y, (half, t[-1]))
    return y[-1] / sigma**2, late / early if early > 0 else math.nan


def option(args, flag, default):
    return float(args[args.index(flag) + 1]) if flag in args else default


def main():
    args = sys.argv[1:]
    if not args or args[0].startswith("--"):
        sys.exit(__doc__)
    root = Path(args[0])
    target = option(args, "--target", 5.0) / 100.0
    replicas = int(option(args, "--replicas", 4))
    states = c14.reduce(root, c11.window(args, "--window", (1000.0, 20000.0)))
    if not states:
        sys.exit("no completed runs")
    print("1. liquid or solid: the centre-of-mass MSD at the last lag, and its late/early slope ratio")
    longest = 0.0
    lengths = {}
    for t in sorted(states):
        verdicts = []
        for row in states[t]:
            run = root / "md" / row["name"]
            d = c11.json.loads((run / "input.json").read_text())
            sigma = d["Components"][0]["ForceField"]["Parameters"]["Sigma"]
            msd, ratio = msd_check(run, sigma)
            solid = msd < LIQUID_MSD_SIGMA2 or not ratio > LIQUID_RATIO
            verdicts.append(solid)
            print(f"  {row['name']:>12}: MSD {msd:8.3g} sigma^2, slope ratio {ratio:5.2f}, "
                  f"D {row['D_msd_A2_per_fs'] * 1e4:.3g}e-9 m^2/s (VACF {row['D_vacf_A2_per_fs'] * 1e4:.3g}), "
                  f"f_dimer {row.get('f_dimer', math.nan):.4f}, drift {row['drift_kT_per_ns']:.2g} kT/ns"
                  + ("   <-- SOLID?" if solid else ""))
            production_ns = d["NumberOfCycles"] * d["MolecularDynamics"]["TimeStep"] * 1e-6
            lengths[t] = production_ns
        print(f"  T = {t:g} K: " + ("frozen in some replica: move this point or check the frames"
                                     if any(verdicts) else "liquid"))
    print(f"\n2. the run length for a {target:.0%} standard error with {replicas} replicas")
    for t in sorted(states):
        rows, needs = states[t], []
        for q in ["eta_mPa_s", "lambda_W_per_m_K"]:
            values = [r[q] for r in rows if math.isfinite(r[q])]
            if len(values) < 2:
                print(f"  T = {t:g} K {q}: fewer than two replicas")
                continue
            m = sum(values) / len(values)
            s = math.sqrt(sum((x - m) ** 2 for x in values) / (len(values) - 1)) / abs(m)
            need = lengths[t] * s**2 / (replicas * target**2)
            needs.append(need)
            print(f"  T = {t:g} K {q:>17}: mean {m:.4g}, scatter {s:.0%} per {lengths[t]:g} ns run "
                  f"-> {need:.2g} ns per replica")
        longest = max([longest] + needs)
    print(f"\nthe sweep needs about {longest:.2g} ns per replica (make_inputs.py: LENGTHS['production']"
          f"['production_ps'], now {c14_production_ps():g} ps)")


def c14_production_ps():
    spec = importlib.util.spec_from_file_location("make14", HERE / "make_inputs.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m.LENGTHS["production"]["production_ps"]


if __name__ == "__main__":
    main()
