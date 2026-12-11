# Stage 1 (PatchyLJ): Monte Carlo phase and equilibrium screening

The screening of `runs/kickanchored/stage1-screening`, rerun with the
PatchyLJ toys (`runs/patchylj/README.md`). It asks two questions before
any MD:
- At which state points is each toy **one homogeneous fluid** with a
  useful dimer fraction?
- Do the barriers of one D keep **the same equilibrium composition**?

Cheap NVT Monte Carlo with AVBMC answers both. The result is the
database `screening_database.json` of homogeneous, matched-equilibrium
state points.

**Expect f_d ≈ 1 everywhere.** The PatchyLJ table has K = 10⁶ … 10⁹ σ³
(D = 4: 1.7 × 10⁷ σ³, the K of an isotropic reading of the KickAnchored
axis profile; `runs/patchylj/README.md`). So at every density below,
nearly every molecule is in a dimer: a short `--test` run gave
f_d = 0.96. No point is then "useful" (0.1 ≤ f_d ≤ 0.9). The other
results still hold:
- homogeneity: S(k_min), dispersion, drift;
- the composition matching over B;
- the equation of state Z against 1 + B2_nb ρ;
- the size check.

To find useful points, solve the table again for a smaller K.

## Series

One campaign each, `stage1-<series>` under `$RUNS_ROOT/patchylj`:

| series | runs |
|---|---|
| grid | D = 4, 6 × B = 3, 4, 5, 6, 7, 10 × rho* = 0.005, 0.0075, 0.01, 0.0125, 0.015, 0.02, 0.05 at T* = 1, N = 256, 2 replicas (84 points; the points of the full KickAnchored stage 1 with its extra densities); chemical bond criterion |
| size | the same points at N = 1024, 1 replica |
| distance | the same points with the distance-only criterion R < r_top, 1 replica |
| minimum | B = 2 at every D and density |

The KickAnchored "hot" series (toys refitted to a higher temperature)
has no PatchyLJ counterpart: its refit acts on the KickAnchored axis
knots.

Each run has 50 000 equilibration and 200 000 production cycles, with 100
trajectory frames. The moves are translations, rotations,
reorientations and AVBMC.

The bond criteria:
- **Distance (BondCutoff):** R < R_c = r_top.
- **Chemical:** also a pair energy below −3ε (BondEnergy).

A non-bonded pair inside r_top feels the repulsive core (U > 0). A
bonded one lies near −ε_b (−24 … −31 ε).

The patch contacts (`PatchContacts`) are classified by the bond weight
φ = g_i g_j B:
- chemical: φ ≥ 1/2;
- outer: 0 < φ < 1/2;
- apart: φ = 0.

## What collect.py measures

These are as in the KickAnchored stage 1:
- composition: f_d, x_M, x_D, x_agg, K, and K / K_pair (the dilute
  two-body K of the PatchyLJ toy with the shifted-force tail,
  `scripts/pair_integrals.py`);
- structure: g(R) and S(k_min);
- homogeneity: dispersion and its drift;
- state: p*, Z, and the energy.

A point is:
- **homogeneous:** S(k_min) < 4, dispersion < 4 and |drift| < 1.5;
- **matched:** K within 10 % of the median over the barriers;
- **useful:** 0.1 ≤ f_d ≤ 0.9 and x_agg ≤ 0.05;
- **suitable:** all three.

## Run

From `runs/patchylj`: `./full.sh submit` (with task 7), and
`./full.sh submit-s1x` for the distance and minimum series. Or by hand:

```bash
cd runs/patchylj/stage1-screening
python3 make_inputs.py --pilot && ../../submit.sh $RUNS_ROOT/patchylj/stage1-grid-pilot
python3 make_inputs.py --series grid size
for s in grid size; do ../../submit.sh $RUNS_ROOT/patchylj/stage1-$s; done
python3 collect.py $RUNS_ROOT/patchylj/stage1-grid $RUNS_ROOT/patchylj/stage1-size --update-results --plots
git add RESULTS.md screening_database.json && git commit -m "PatchyLJ stage 1 results"
```

Other points: `--depths`, `--barriers`, `--densities`, `--n`, `--size-n`,
`--cycles`.
