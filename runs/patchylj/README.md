# Runs: the PatchyLJ rods

The reruns of **task 7** (the NVE validation and the production time
step) and **stage 1** (the Monte Carlo phase and equilibrium screening)
with the PatchyLJ pair potential in place of KickAnchored. The
KickAnchored campaigns are in `runs/kickanchored/`; both use the shared
cluster scripts of `runs/` (`config.sh`, `setup.sh`, `submit.sh`,
`pack.slurm`, `run_one.sh`, `run_local.sh`, `lib/`).

| folder | does |
|---|---|
| `task07-nve-validation/` | NVE runs of 2 rods and of fluids at 6 time steps: the conservation checks and the justified time step |
| `stage1-screening/` | NVT Monte Carlo with AVBMC on the D × B × ρ* grid: homogeneity, composition, the screening database |
| `full.sh`, `full.slurm` | both in two rounds on DelftBlue or HAL |

Every PatchyLJ campaign goes to `$RUNS_ROOT/patchylj/<campaign>` (the
KickAnchored ones stay in `$RUNS_ROOT`), so the two never mix.

## The model

`models/patchy_lj/` holds the table of 190 toys (D = 1, 1.5, ... 10;
B = 1, ... 10) and the page that solved it. The pair energy of two rods
with centre distance r and patch cosines c_i = e_i·R̂, c_j = −e_j·R̂ is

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
(`scripts/patchylj_model.py`, the same interface as
`scripts/kickanchored_model.py`):

```bash
python3 ../scripts/patchylj_model.py show patchy:D=4,B=3
python3 ../scripts/pair_integrals.py show patchy:D=4,B=3     # K, B2, B2_nb, PMF with the tail of the runs
python3 ../scripts/pair_integrals.py check --patchy          # all 190 toys against the table K
```

### K is not the KickAnchored K

The table matches the PatchyLJ K to its `KA_lnK` column. That column is
the K of the KickAnchored axis profile read as an *isotropic* potential.
It is not the K of the KickAnchored rods, whose anchors lock the
orientations. For D = 4, B = 3:

| | ln K | K (σ³) |
|---|---|---|
| PatchyLJ toy (the table, and `pair_integrals.py`) | 16.65 | 1.7 × 10⁷ |
| `KA_lnK` of the table | 16.65 | 1.7 × 10⁷ |
| the KickAnchored rods (`pair_integrals.py show toy:D=4,B=3`) | 1.67 | 5.3 |

So the PatchyLJ toys associate about 10⁶ times more strongly than the
KickAnchored toys of the same D. At every stage 1 density
(ρ* ≥ 0.005), K ρ ≫ 1 and f_d is close to 1. Stage 1 will then find no
"useful" point (0.1 ≤ f_d ≤ 0.9).

That is a property of the table, not of the code. The Rust kernel and
`pair_integrals.py` both reproduce the table K: |Δ ln K| ≤ 2 × 10⁻⁴ for
all 190 toys with the plain LJ core, and ≈ −8 % with the shifted-force
tail of the runs. For a K comparable to KickAnchored's, solve the table
again (`patchy_K_barrier.html`) for the K of
`pair_integrals.py table --toys D=4`.

## Run on HAL (or DelftBlue)

Once per cluster, as for KickAnchored (`runs/README.md`): on HAL, set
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

After task 7, set `PATCHY_TIME_STEP_FS` in `runs/config.sh` to the
justified step. Until then it is 0.5 fs.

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
