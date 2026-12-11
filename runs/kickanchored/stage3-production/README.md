# Stage 3: reactive transport production

The transport coefficients of the reactive fluid as functions of the
barrier B, and so of the reaction time tau_r. The well depth D, the
equilibrium constant K, the density and the temperature are held fixed.

| setting | value | source |
|---|---|---|
| models | toys D = 2, 4, 6 × B = 3, 4, 5, 6, 7 | `--depths`, `--barriers` |
| density | the recommended rho* of each D | stage 1 database, or `--densities 2=0.01 4=0.01 6=0.02` |
| temperature | T* = 1 (262.17 K) | `--t-star` |
| time step | 0.5 fs | `--dt` |
| N | stage 2, else 256 | `--n` |
| length per replica | stage 2, else 50 ns | `--ns` |
| replicas | 5 | `--replicas` |
| fit window | stage 2 | `collect.py --fit` |

B = 1 is excluded: its shelf contacts are not chemical bonds. B = 2 is
left for later (stage 1 `minimum` series).

## Series

| series | runs |
|---|---|
| states | AVBMC start states with the chemical bond criterion, for every run below |
| md | 200 ps SVR, then NVE, with the samplers of stage 2 (`runs/lib/reactive_md.py`) |
| frozen | the frozen-reaction reference: B = 10 at the same D, density and K (`--frozen-barrier`) |
| size | every (D, B) at N = 1024 (`--size-n`), 2 replicas, 20 ns: the finite-size correction of D and the Knudsen and Damköhler numbers of lambda |

**The frozen reference.** At B = 10, bonds barely form or break during the
run, while K, and so the composition of the MC start state, stays the
same. Its eta, D and lambda are therefore the values without reactions.
The thermal-conductivity sampler also gives a frozen lambda for every
reactive run, but the B = 10 runs are the measured counterpart. Note:
B2_nb of B = 10 (−3.12 sigma^3) is less attractive than that of B = 3
(−3.75). The reference is therefore exact for D and K, not for the
nonbonded attraction. The B2 column of the tables shows the difference.

**The higher-temperature fallback.** If stage 1 finds no homogeneous
density at T* = 1, use `--t-star 1.5`. It refits every toy to T* = 1.5
with K and the barrier kept (`scripts/pair_integrals.py rescale`;
B2_nb of D = 4, B = 3 goes from −3.75 to −1.66). It writes the campaigns
`stage3-<series>-T1.5`.

## Outputs

From `collect.py`, per point (mean and standard error over the replicas):

| group | quantities |
|---|---|
| composition | f_d, K, K / K_pair |
| kinetics | k_a, k_d, tau_r, recrossing |
| self-diffusion | D_E, D_YH (Yeh–Hummer), the monomer and dimer D |
| mutual diffusion | D_MS |
| viscosity | eta |
| conductivity | lambda = lambda_0 + lambda_R, and lambda_R / lambda_BB (Butler–Brokaw with the thermodynamic dH_diss) |
| state | Z against 1 + B2_nb rho; g(R) |

It also writes:
- the ratios to the frozen reference;
- the N = 1024 / N ratios;
- the production checks: homogeneity, K_kin / K_committed, D_E / D_VACF,
  run / tau_r.

Output files:
- `production.csv` and `production.json`;
- `g_of_r/`;
- `plots/production-vs-B.png`, `plots/production-vs-tau_r.png`;
- `plots/g_of_r.png`.

## Run

```bash
cd runs/kickanchored/stage3-production
python3 make_inputs.py states --pilot && ../../submit.sh $RUNS_ROOT/stage3-states-pilot
python3 make_inputs.py md frozen size --pilot
for s in md frozen size; do ../../submit.sh $RUNS_ROOT/stage3-$s-pilot; done
python3 collect.py $RUNS_ROOT/stage3-md-pilot --frozen $RUNS_ROOT/stage3-frozen-pilot \
    --size $RUNS_ROOT/stage3-size-pilot --plots
# the production (after stages 1 and 2 are committed):
python3 make_inputs.py states && ../../submit.sh $RUNS_ROOT/stage3-states
python3 make_inputs.py md frozen size
for s in md frozen size; do ../../submit.sh $RUNS_ROOT/stage3-$s; done
python3 collect.py $RUNS_ROOT/stage3-md --frozen $RUNS_ROOT/stage3-frozen --size $RUNS_ROOT/stage3-size \
    --update-results --plots
```

Cost at 50 ns, N = 256, 0.5 fs:

| series | runs | core-hours |
|---|---|---|
| md | 75 | about 135 |
| frozen | 15 | about 27 |
| size | 30 | about 86 |
| states | 120 | about 12 |

The generators print the totals for the settings in use.
