# Runs: the PatchyLJ family of constant K = 5 σ³

The aim of the reactive transport study is to isolate the effect of the
reaction barrier on transport at (nearly) the same equilibrium
thermodynamics. Stage 1 of the old toys (`runs/patchylj`) showed that
their association constants (K ≈ 10⁷ σ³) bind nearly every monomer at
every density. This folder holds the reruns of task 7 and stage 1
(full production, and a small pilot) for the new family, before stage 2
or 3.

## The family

`models/patchy_lj/K5` (made by `scripts/patchylj_family.py solve`; see its
`REPORT.md` for every number and the plots). Each monomer is one
Lennard-Jones bead with one angular patch (the patch is the switch
g(cos θ), not a site). Every member has:

- the same core: σ = ε = 1, shifted force at 2.5 σ;
- the same dimer geometry as the old toys: r_b = 0.85 σ,
  θ_max = 25°, Δθ = 8°;
- K = 5 σ³ at T* = 1 (with the potential as simulated).

Only ε_b (≈ 9.7 … 10.4 ε) and w_b (0.36 … 0.054 σ) change, to set the
barrier ΔW = W(r_top) − W(r_out):

| member | ΔW (kT) | ε_b (ε) | w_b (σ) | W_1 (kT) | R_c = r_top (σ) |
|---|---|---|---|---|---|
| `patchy:K=5,B=1.5` | 1.5 | 9.669 | 0.3592 | −2.63 | 0.964 |
| `patchy:K=5,B=3` | 3 | 9.910 | 0.2042 | −2.87 | 0.940 |
| `patchy:K=5,B=5` | 5 | 10.113 | 0.1306 | −3.07 | 0.917 |
| `patchy:K=5,B=7` | 7 | 10.255 | 0.0909 | −3.21 | 0.901 |
| `patchy:K=5,B=10` | 10 | 10.408 | 0.0539 | −3.36 | 0.883 |

All five are feasible. The trade-offs (REPORT.md, section 7):

- **Well depth.** It cannot be held exactly at fixed K and geometry: a
  narrower switch also trims the outer side of the bonded well (its
  1 kT width falls from 0.087 to 0.045 σ). The well therefore deepens,
  by 0.73 kT across the family, to keep K.
- **B = 1.5 switch range.** Its switch ends at 1.21 σ, beyond the outer
  Lennard-Jones contact (1.12 σ), so facing pairs at contact feel a
  little of the bond. The orientation-averaged contact minimum moves by
  only 0.001 kT.

Ideal mass action gives f_d = 0.38, 0.50, 0.61 and 0.67 at ρ* = 0.1,
0.2, 0.4 and 0.6. Bifurcated trimers (two partners on one patch) are
sterically excluded (S < 10⁻¹⁰).

## Campaigns

`full.sh` drives the generators and collectors of `runs/patchylj/` with
the family's options. The campaigns go to `$RUNS_ROOT/patchylj-k5`, so
the old campaigns and results stay as they are.

| campaign | what |
|---|---|
| `task07-prepare` | the SVR start states of the task 7 fluids, every member |
| `task07-sweep` | NVE at dt* = 0.005 … 0.000125 (8.56 … 0.214 fs), six systems per member (below) |
| `stage1-grid` | NVT Monte Carlo with AVBMC, the five members × ρ* = 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, N = 256, 2 replicas, 50 000 + 200 000 cycles (70 runs) |
| `stage1-size` | the same points at N = 1024, 1 replica (35 runs) |
| `stage1-grid-pilot` | optional: ρ* = 0.1, 0.2, 0.4, 0.6, N = 128, 2 replicas, 5 000 + 20 000 cycles |
| `stage1-grid-dilute` | the dilute screening: the five members × ρ* = 0.005, 0.01, 0.02, 0.03, 0.04, N = 256, 2 replicas, 100 000 + 1 000 000 cycles (50 runs); ρ* = 0.05 is reused from `stage1-grid` |
| `stage1-size-dilute` | N = 1024, 1 replica, at the densities the dilute analysis selects (recommended and reference) that `stage1-size` does not already hold |

The task 7 systems per member:
- free, pair, encounter: 20 ps;
- the isolated dimer: **200 ps**, long enough to separate a secular
  drift from bounded energy oscillations;
- the fluids small (64 monomers, ρ* = 0.4) and dense (256, ρ* = 0.6):
  100 ps.

`collect.py` gives the drift with its standard error from 20 block means.
It marks a drift "secular" when it exceeds three errors and the
detrended rms, and "bounded" otherwise. The pass criteria are those of
task 7 (`runs/patchylj/task07-nve-validation/README.md`).

The stage 1 pilot answers one question: are there meaningful monomer and
dimer populations? The production grid and size series then give the
screening database (homogeneous, matched, useful; the criteria of
`runs/patchylj/stage1-screening`).

## Results so far and the decisions

- **Task 7** (`task07/RESULTS.md`): every member passes at 0.428 fs
  (dt* = 2.5 × 10⁻⁴). That is the family's production step,
  `PATCHY_K5_TIME_STEP_FS` in `runs/config.sh`. The 200 ps dimers show
  bounded oscillations, not secular drift.
- **Stage 1** (`stage1/RESULTS.md`): K is matched across the barriers
  at every density. At ρ* = 0.05 it is within 5–8 % of the pair K, but
  at T* = 1 the fluid phase-separates for ρ* = 0.1 … 0.5.
- **The decisions.** The study is of dilute reactive gases, so the K5
  family stays as it is: K = 5 σ³ at T* = 1, B = 1.5, 3, 5, 7 and 10 kT.
  No dense-liquid screening, no repulsive core, no higher temperature.
  The dilute screening below ρ* = 0.05 picks the state points. Stages 2
  and 3 wait for it.
- **Dilute stage 1** (`stage1-dilute/RESULTS.md`): K converges to the
  pair K (intercept 0.997–1.000) and is matched across the barriers
  within 1 %. The deviations at finite density are genuine non-ideality
  (K +1.2–1.8 % at ρ* = 0.01), not sampling. Recommended: ρ* = 0.01 for
  stages 2 and 3, with ρ* = 0.005 as the reference; ρ* = 0.02 under the
  relaxed criterion. Task 7 and stage 1 are complete.
- **K(T)** (pair quadrature at T* = 0.95 … 1.05, no refit):
  `models/patchy_lj/K5/temperature/` and the family README. K is
  matched at T* = 1; the association energies differ by 0.9 ε across
  the barriers; K changes by about 9 % per 1 % of T.

## The dilute screening

`./full.sh submit-dilute` sends two jobs:

1. **dilute-a.** `stage1-grid-dilute`: 50 runs of a few minutes each.
   Afterwards the collect writes `stage1-dilute/` (RESULTS.md,
   dilute_database.json, plots/dilute.png).
2. **dilute-b**, after the first. It reads the selection, then runs
   `stage1-size-dilute`: N = 1024 at the recommended and reference
   densities of the strict and relaxed selections, unless `stage1-size`
   already has them. At most 20 runs, about half an hour each. Then it
   collects again.

A dilute campaign that exists is never generated again: the same submit
only finishes its missing runs.

The analysis, `runs/patchylj/stage1-screening/dilute.py`, builds on
stage 1's collect.py. Per state point it reports:
- f_d and K against the pair theory;
- the canonical estimator K = V⟨N_D⟩/⟨N_M(N_M−1)⟩ (the ratio of means
  is biased by O(1/N));
- block and jackknife errors and the correlation time;
- the replica χ², the equilibration and production-half tests, and the
  class of each deviation (unresolved, nonideal or sampling);
- Z = pV/(N_species kT) against 1 + B₂,nb ρ_species;
- S(k_min) against 1 + f_d, trimers and aggregates;
- a linear extrapolation of K/K_th to ρ* → 0;
- transition-state estimates of the MD reaction events.

Monte Carlo has no event counts.

Its selection takes the highest density where every barrier is
homogeneous, dilute (|K/K_th − 1| ≤ 5 % and |Z − 1| ≤ 5 %; relaxed
10 %), within the 10 % acceptance of K, matched, populated (f_d ≥ 0.05),
with enough estimated events, consistent and equilibrated. It also
keeps a lower reference density. Every tolerance is a command-line
option of dilute.py.

## Stage 2: kinetics and transport

The pilot of the reaction kinetics (2A) and the transport (2B) at
T* = 1, rho* = 0.01 and 0.005, all five barriers, dt = 0.428 fs. The
generator and collector are in `runs/patchylj/stage2-kinetics-transport/`
(its README has the audit, every series, the checks and the adaptive
extension); the results go to `stage2/RESULTS.md` (status: prepared, not
run). Rounds:

1. **s2-a** (2 h): `stage2-states` (independent MC configurations at
   T* = 1, the stage 1 protocol) and `stage2-starts` (MC at T* = 0.9 and
   1.15 for the relaxation runs).
2. **s2-b** (24 h), after s2-a: `stage2-md` (N = 1024, SVR preparation
   with a separate rotation thermostat, then NVE; per replica B = 1.5:
   4 x 5 ns, B = 3: 4 x 10 ns, B = 5: 4 x 25 ns, B = 7 and 10:
   8 x 25 ns), `stage2-size` (N = 256 and 4096) and `stage2-relax` (NVT
   relaxation from off-equilibrium compositions, B = 1.5 and 3, 2 replicas per side). Then
   `collect-s2`. About 310 core-hours by the cost model, 125–190 measured.

The local checks found the dilute gas in the low-pressure regime: almost
every barrier crossing is a transient that leaves again within ps, and a
stabilized dimer lives about 3 ns at B = 1.5. The analysis therefore
counts reactions (transients shorter than t_c = 100 ps dropped), and the
durations follow the reactions (`stage2/RESULTS.md`, section 3).
3. **s2-ext** (only on request): new independent replicas of the points
   the collector flags, in new campaigns with a suffix, e.g.
   `S2_EXT="--only B=10,rho=0.01 --suffix ext1 --seed-offset 100" ./full.sh submit-s2-ext`.
   The collector pools them with the pilot.

Stage 3 is not generated until stage 2 has enough events and converged
transport.

## Run

On DelftBlue or HAL, from `runs/patchylj-k5` (after `git pull` and
`../setup.sh`):

```bash
./full.sh submit        # round a (task07-prepare, stage1-grid, stage1-size), then round b (task07-sweep)
./full.sh status
./full.sh collect       # again by hand
./full.sh submit-pilot  # optional: the stage 1 pilot alone
./full.sh submit-dilute # the dilute screening (dilute-a, then dilute-b)
./full.sh collect-dilute
./full.sh submit-s2     # stage 2 pilot (s2-a, then s2-b)
./full.sh collect-s2
```

Round a is about 18 core-hours (one 24-core job, about an hour on
DelftBlue, limit 4 h); round b a few core-hours. Without a cluster:
`LOCAL=4 ./full.sh local` runs the pilot and task 7 here, with
`$RUNS_ROOT/bin/mc` (`cargo build --release`, then copy
`target/release/mc` there).

The results go here:
- `task07/RESULTS.md`;
- `stage1/RESULTS.md` and `stage1/screening_database.json`;
- the pilot: `stage1-pilot/RESULTS.md` and `stage1-pilot/screening_database-pilot.json`;
- the dilute screening: `stage1-dilute/RESULTS.md`, `stage1-dilute/dilute_database.json` and
  `stage1-dilute/plots/`;
- stage 2: `stage2/RESULTS.md`, `stage2/kinetics_database.json`,
  `stage2/kinetics.csv`, `stage2/transport.csv`,
  `stage2/stage3_recommendation.json` and `stage2/plots/`.
