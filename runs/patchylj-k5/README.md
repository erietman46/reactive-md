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

## Run

On DelftBlue or HAL, from `runs/patchylj-k5` (after `git pull` and
`../setup.sh`):

```bash
./full.sh submit        # round a (task07-prepare, stage1-grid, stage1-size), then round b (task07-sweep)
./full.sh status
./full.sh collect       # again by hand
./full.sh submit-pilot  # optional: the stage 1 pilot alone
```

Round a is about 18 core-hours (one 24-core job, about an hour on
DelftBlue, limit 4 h); round b a few core-hours. Without a cluster:
`LOCAL=4 ./full.sh local` runs the pilot and task 7 here, with
`$RUNS_ROOT/bin/mc` (`cargo build --release`, then copy
`target/release/mc` there).

The results go here:
- `task07/RESULTS.md`;
- `stage1/RESULTS.md` and `stage1/screening_database.json`;
- the pilot: `stage1-pilot/RESULTS.md` and `stage1-pilot/screening_database-pilot.json`.
