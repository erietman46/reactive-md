# Runs: the PatchyLJ monomers

The reruns of **task 7** (the NVE validation and the production time
step) and **stage 1** (the Monte Carlo phase and equilibrium screening)
with the PatchyLJ pair potential. They use the shared cluster scripts of
`runs/` (`config.sh`, `setup.sh`, `submit.sh`, `pack.slurm`,
`run_one.sh`, `run_local.sh`, `lib/`).

| folder | does |
|---|---|
| `task07-nve-validation/` | NVE runs of 2 monomers and of fluids at 6 time steps: the conservation checks and the justified time step |
| `stage1-screening/` | NVT Monte Carlo with AVBMC on the D × B × ρ* grid: homogeneity, composition, the screening database; `dilute.py`, the dilute-gas validation (K against the pair K, Z, sampling, selection) |
| `stage2-kinetics-transport/` | stage 2 of the K5 family: MD from MC states, reaction events, rates, lifetimes, relaxation, MD vs MC, transport (D, η, η_V, λ) and finite size; `make_inputs.py`, `collect.py` |
| `full.sh`, `full.slurm` | both in two rounds on DelftBlue or HAL |

Every campaign goes to `$RUNS_ROOT/patchylj/<campaign>`.

## The model

`models/patchy_lj/` holds the table of 190 toys (D = 1, 1.5, ... 10;
B = 1, ... 10) and the page that solved it. A monomer is one
Lennard-Jones sphere with one angular patch: a centre and a unit
orientation n (the patch direction); the patch is no site of its own.
The pair energy of two monomers with centre distance r and patch cosines
c_i = cos θ_i = n_i·R̂, c_j = cos θ_j = −n_j·R̂ is

U = U0(r) + g(c_i) g(c_j) B(r) [Ub(r) − U0(r)],

where:
- U0 is the Lennard-Jones core (σ, ε), with the tail of the input.
- Ub is the bond Lennard-Jones, with its minimum −ε_b at r_b = 0.85σ.
- B(r) switches the bond off between r_b and r_b + w_b.
- g(c) switches the patch off between θ_max − Δθ = 17° and θ_max + Δθ = 33°.

ε_b and w_b set K and the barrier ΔW of each toy. The bond criterion is
R < R_c = r_top, the PMF barrier top, at 0.885–0.997σ. The input is
`"Potential": "PatchyLJ", "PatchModel": "D=4,B=3"`
(docs/molecules.md). The scripts name the models `patchy:D=4,B=3`
(`scripts/patchylj_model.py`):

```bash
python3 ../scripts/patchylj_model.py show patchy:D=4,B=3
python3 ../scripts/pair_integrals.py show patchy:D=4,B=3     # K, B2, B2_nb, PMF with the tail of the runs
python3 ../scripts/pair_integrals.py check                   # all 190 toys against the table K
```

### The K of the table is large

The table matches the PatchyLJ K to its `KA_lnK` column, the design
target of each depth D. For D = 4, B = 3: ln K = 16.65, K = 1.7 × 10⁷ σ³
(the table, and `pair_integrals.py`). At every stage 1 density
(ρ* ≥ 0.005), K ρ ≫ 1 and f_d is close to 1, so stage 1 may find no
"useful" point (0.1 ≤ f_d ≤ 0.9).

That is a property of the table, not of the code. The Rust kernel and
`pair_integrals.py` both reproduce the table K: |Δ ln K| ≤ 2 × 10⁻⁴ for
all 190 toys with the plain LJ core, and ≈ −8 % with the shifted-force
tail of the runs. Stage 1 confirmed it (f_d = 0.998 at every density).
The table's K came from the anchored-site model (its `KA_lnK`), whose
bonded wells were 18 to 25 kT deep, hence eps_b = 24 ... 31 eps.

The constant-K family **K = 5 sigma³** (`models/patchy_lj/K5`,
`scripts/patchylj_family.py`, its REPORT.md) replaces these targets for
the barrier study: the same geometry and core, eps_b ≈ 10 eps, the
barriers 1.5, 3, 5, 7 and 10 kT at the same K. Its campaigns are in
`runs/patchylj-k5/`. The toys and their results here stay as they are.

## Run on HAL (or DelftBlue)

Once per cluster (`runs/README.md`): on HAL, set
`export CLUSTER=hal` in `~/.bashrc`, then `cd runs && ./setup.sh`.
Then:

```bash
cd runs/patchylj
./full.sh submit          # round a (task07-prepare, stage1-grid, stage1-size), then round b (task07-sweep)
./full.sh status
./full.sh submit-s1x      # optional: the stage 1 distance and minimum series
```

Each round runs in one allocation of `full.slurm`:
- HAL: one 28-core `parallel-28` node, with time limits three times
  DelftBlue's.
- DelftBlue: 24 cores of `compute-p1`.

The jobs collect at their end:
- task 7: `task07-nve-validation/RESULTS.md`;
- stage 1: `stage1-screening/RESULTS.md` and
  `stage1-screening/screening_database.json`.

`./full.sh collect` collects again by hand.

Or campaign by campaign, as job arrays. On HAL these run one run per core
of the `serial` queue:

```bash
cd runs/patchylj/task07-nve-validation
python3 make_inputs.py prepare && ../../submit.sh $RUNS_ROOT/patchylj/task07-prepare
python3 make_inputs.py sweep   && ../../submit.sh $RUNS_ROOT/patchylj/task07-sweep     # after prepare
python3 collect.py $RUNS_ROOT/patchylj/task07-sweep --update-results --plots
cd ../stage1-screening
python3 make_inputs.py --series grid size && for s in grid size; do ../../submit.sh $RUNS_ROOT/patchylj/stage1-$s; done
python3 collect.py $RUNS_ROOT/patchylj/stage1-grid $RUNS_ROOT/patchylj/stage1-size --update-results --plots
```

Every generator takes `--pilot`: N ≤ 128 and a tenth of the length,
written to `<campaign>-pilot`. `--test` gives tiny runs, a check of the
inputs only.

Task 7 fixed `PATCHY_TIME_STEP_FS` in `runs/config.sh` at 0.214 fs
(dt* = 1.25e-4), the justified step of all three tested toys. The
constant-K family K = 5 σ³ has its own step, `PATCHY_K5_TIME_STEP_FS` =
0.428 fs (dt* = 2.5e-4, runs/patchylj-k5/task07/RESULTS.md);
`common.production_dt(model)` picks the step of the model's group.

## Check without the cluster

```bash
T=/tmp/$USER-patchy; MC=../../../target/release/mc; export RUNS_ROOT=$T
cd task07-nve-validation
python3 make_inputs.py prepare --test && ../../run_local.sh $MC 4 $T/patchylj/task07-prepare
python3 make_inputs.py sweep --test && ../../run_local.sh $MC 4 $T/patchylj/task07-sweep
python3 collect.py $T/patchylj/task07-sweep                      # numbers meaningless
cd ../stage1-screening
python3 make_inputs.py --test --depths 4 --barriers 3 7 --densities 0.01 0.05
../../run_local.sh $MC 4 $T/patchylj/stage1-grid && python3 collect.py $T/patchylj/stage1-grid
```
