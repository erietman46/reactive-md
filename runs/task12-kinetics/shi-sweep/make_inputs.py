#!/usr/bin/env python3
"""Write the s_hi barrier sweep of task 12 (roadmap 13 intro).

    python3 make_inputs.py OUT_DIR            # the sweep, 1e8 samples per R
    python3 make_inputs.py OUT_DIR --test     # a small histogram, to check the chain

The barrier of the NO2 radial PMF is set by s_hi, the upper end of the
size switch: as s_hi goes from 0.25 to 1.0 sigma the barrier falls from
about 17.5 to 2.5 kT. Every s_hi gets its own thermodynamic refit
(fits/quintic-fit/fit_radial.cpp, unchanged: Delta, s_lo = z_lo and z_hi
against JANAF, k0 against the dimer separation 2.4136 A), so the family
keeps the equilibrium while the barrier changes.

fit_radial samples the patch-distance histogram of the geometry (a =
0.325 sigma, 1160 radial points, 1e8 samples each: a 117 MB file, about
70 minutes on 4 cores) before it fits, and loads it instead when the file
is in its working directory. The histogram does not depend on the
potential, so it is built once, by a separate job, and every s_hi
directory links to it:

  OUT_DIR/histogram/              the histogram job: fit_radial with
                                  Rb = 0 (the histogram and a PMF, no fit)
  OUT_DIR/shi_<s_hi>/             one fit per s_hi, with args.txt (the
                                  arguments of fit_radial) and a symlink
                                  to ../histogram/<histogram file>
  OUT_DIR/tasks.txt               the shi_* directories, line k for Slurm
                                  array index k (fit.slurm)

fit_radial's arguments are `Delta T Rb samples s_hi k0 s_lo z_hi`; the
start values are the roadmap Table 1 quintic NO2 model (fits/quintic-fit/
README.md). Every fit writes fit_parameters.dat, Kp_fit.dat,
radial_pmf.dat and the rest into its directory; collect.py reads them.
"""

import sys
from pathlib import Path

S_HI = [0.25, 0.30, 0.35, 0.40, 0.45, 0.50, 0.55, 0.60, 0.70, 0.80, 0.90, 1.00]  # sigma
DELTA, T, RB = 26.9750, 298.15, 0.70  # the start Delta (epsilon), T (K), the bond criterion (sigma)
K0, S_LO, Z_HI = 0.5906, 0.005397, 0.072561  # start values, roadmap Table 1
SAMPLES = {"production": 100000000, "test": 2000}
# The file name histogram.hpp gives the histogram of this geometry.
ANCHOR, R_STEP, NR, S_BIN = 0.325, 0.005, 1160, 0.0001


def histogram_name(samples):
    return f"histogram_a{ANCHOR:g}_dr{R_STEP:g}_nr{NR}_ds{S_BIN:g}_n{samples}.bin"


def main():
    args = [a for a in sys.argv[1:] if a != "--test"]
    if len(args) != 1:
        sys.exit(__doc__)
    root = Path(args[0])
    samples = SAMPLES["test" if "--test" in sys.argv else "production"]
    hist = histogram_name(samples)

    (root / "histogram").mkdir(parents=True, exist_ok=True)
    (root / "histogram" / "args.txt").write_text(f"{DELTA} {T} 0 {samples}\n")
    names = []
    for s_hi in S_HI:
        name = f"shi_{s_hi:.2f}"
        run = root / name
        run.mkdir(parents=True, exist_ok=True)
        (run / "args.txt").write_text(f"{DELTA} {T} {RB} {samples} {s_hi} {K0} {S_LO} {Z_HI}\n")
        link = run / hist
        if not link.is_symlink():
            link.symlink_to(Path("..") / "histogram" / hist)
        names.append(name)
    (root / "tasks.txt").write_text("\n".join(names) + "\n")
    print(f"{root}: the histogram job ({samples} samples per R, {hist}) and {len(names)} fits (tasks.txt)")


if __name__ == "__main__":
    main()
