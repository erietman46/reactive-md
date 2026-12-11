# Stage 1: Monte Carlo phase and equilibrium screening

Before any MD: at which state points is each toy model **one homogeneous
fluid** with a useful dimer fraction, and do the barriers of one well
depth D keep **the same equilibrium composition** there? Cheap NVT Monte
Carlo with AVBMC answers both. The result is a database of homogeneous,
matched-equilibrium state points that stages 2 and 3 read.

## Why

The DelftBlue campaigns (tasks 13 and 14) showed that at the same D and
density the low-barrier toys condense while the high-barrier ones stay
gaseous. The pair integrals of the potential (`scripts/pair_integrals.py`)
explain the trend. K is the same for every B of one D (within 0.05 %),
but the nonbonded second virial coefficient is not. The shelf that a low
barrier leaves at R ≈ R_c adds attraction between molecules that are not
bonded:

| B | 3 | 4 | 5 | 6 | 7 | 10 |
|---|---|---|---|---|---|---|
| B2_nb / sigma^3 (every D) | -3.75 | -3.55 | -3.42 | -3.33 | -3.26 | -3.12 |

So the barrier series is not one at fixed nonbonded interactions. The
screening finds the densities where this does not yet cause clustering,
or a phase split.

Two further effects of the potential:
- The shifted-force tail of the simulations lowers K about 9 % below the
  generator's plain-LJ value. Compare K against `K_pair` (the same tail),
  not against the generator.
- With a distance-only bond criterion, loose contacts on the shelf
  (pair energy above about −2.5 ε) are counted as bonds. The chemical
  criterion `Clusters.BondEnergy` (default −3 ε; the wells lie below −6 ε)
  counts only true chemical bonds.

## Series

One campaign each, `stage1-<series>` under `$RUNS_ROOT`:

| series | runs |
|---|---|
| grid | D = 2, 4, 6 × B = 3, 5, 7 × rho* = 0.005, 0.01, 0.02, 0.05 at T* = 1, N = 256, 2 replicas (36 points); chemical bond criterion |
| size | the same points at N = 1024, 1 replica: the larger-system check |
| distance | the same points with the distance-only criterion: how many "bonds" were shelf contacts |
| hot | every (D, B) refitted to T* = 1.25 and 1.5, with K and the PMF barrier kept (`pair_integrals.py rescale`): the higher-temperature fallback |
| minimum | B = 2 at every D and density: the lowest admissible barrier (B = 1 is left out) |

Each run has 50 000 equilibration and 200 000 production cycles, with 100
trajectory frames.

## What collect.py measures

Per point (mean and standard error over the replicas):

- **Composition:** f_d, x_M, x_D, x_agg, K, and K / K_pair.
- **Structure:** g(R) and S(k_min).
- **Homogeneity:**
  - the cell dispersion index
  - the largest linked group
  - the drift of these over the production
- **State:**
  - the pressure p*
  - Z = p / (rho_species kT), compared with 1 + B2_nb rho_species
  - the energy
- **Bonds:** the loose-bond fraction (distance series).

A point is **suitable** when it is:
- **homogeneous:** S(k_min) < 4, dispersion < 4 and |drift| < 1.5;
- **matched:** K within 10 % of the median over the barriers of the same
  D, density and N;
- **useful:** 0.1 ≤ f_d ≤ 0.9 and x_agg ≤ 0.05.

For each D, the recommended density is the densest one at which every
barrier is suitable.

## Run

```bash
cd runs/kickanchored/stage1-screening
python3 make_inputs.py --pilot && ../../submit.sh $RUNS_ROOT/stage1-grid-pilot
python3 collect.py $RUNS_ROOT/stage1-grid-pilot --update-results --plots
python3 make_inputs.py && ../../submit.sh $RUNS_ROOT/stage1-grid
python3 make_inputs.py --series size distance hot minimum
for s in size distance hot minimum; do ../../submit.sh $RUNS_ROOT/stage1-$s; done
python3 collect.py $RUNS_ROOT/stage1-grid $RUNS_ROOT/stage1-size $RUNS_ROOT/stage1-distance \
    $RUNS_ROOT/stage1-hot $RUNS_ROOT/stage1-minimum --update-results --plots
git add RESULTS.md screening_database.json && git commit -m "Stage 1 results"
```

The commit puts `screening_database.json` where stages 2 and 3 read it.
If no density is suitable for some D, there are two options:
- give the stage 2 and 3 generators `--points` or `--densities` by hand;
- use the hot series (the refitted toys) and `--t-star` in stage 3.

## The pair integrals

`scripts/pair_integrals.py` computes the exact two-body quantities of a
model. These are:
- K and B2, and the bonded/nonbonded split of B2;
- the dissociation enthalpy;
- the PMF depth and barrier.

The orientation average is taken over the rod geometry. It also refits a
toy to another temperature:

```bash
python3 ../../../scripts/pair_integrals.py table --toys D=4 --csv toys.csv
python3 ../../../scripts/pair_integrals.py check            # all 190 toys against the generator's K
python3 ../../../scripts/pair_integrals.py rescale toy:D=4,B=3 --T-star 1.5 --match-K --match-B --out D4B3_T1.5.csv
```
