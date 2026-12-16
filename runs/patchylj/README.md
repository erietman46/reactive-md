# The PatchyLJ reacting gas: three stages

The research goal: at fixed $T^* = 1$, density, association constant $K$,
bond length $r_b$, moment of inertia $I$ and core $U_0$, change only the
barrier $\Delta W$ of the bond and measure what the reaction kinetics does
to the transport coefficients $D$, $\eta$, $\eta_V$ and $\lambda$ of the
dilute gas, against dilute-gas theory.

The models are the constant-K family K5 ([models/patchy_lj/K5](../../models/patchy_lj/K5/README.md)):
$K = 5\,\sigma^3$, $\Delta W$ = 6.5, 7, 8, 9, 10 $k_BT$, the ShiftedForce
core. All code is Rust (`mc`) and Python; no Fortran.

| folder | stage, tasks | does |
|---|---|---|
| [stage1-equilibrium](stage1-equilibrium) | 1.3, 1.4 | Monte Carlo (AVBMC) of every member at rho* = 0.001, 0.0025, 0.005, 0.01, 0.02, 0.025, 0.05: K_n against the quadrature, the bonded-well PMF, Z, trimers, g(R), homogeneity |
| [stage2-md](stage2-md) | 2.3, 2.4, 2.5 | MD of the two-site (LINCS) monomers: the NVE validation (dt, rotor against LINCS, the two core tails, the dilute gas), MD against MC, the kinetics and transport pilots |
| [stage3-transport](stage3-transport) | 3.1, 3.2, 3.3 | the production matrix (4 densities x 5 barriers x 5 replicas) on Snellius; transport against dW and Chapman-Enskog; the residual change of the bonded basin |

Each folder has `make_inputs.py` (the campaigns, under
`$RUNS_ROOT/patchylj`; `--pilot`, `--test`), `collect.py` (the tables,
`--update-results` into its `RESULTS.md`, `--plots`) and `RESULTS.md`. The
shared code: `runs/lib` (`common.py` the models and inputs,
`reactive_md.py` the MC start states and the MD production protocol,
`reacting.py` the kinetics and transport of one MD run, `structure.py`
g(R) and homogeneity), `runs/config.sh` (the clusters: DelftBlue, HAL,
Snellius).

## Order

```bash
cd runs/patchylj
python3 stage1-equilibrium/make_inputs.py                      # 5 x 4 x 4 MC runs
../submit.sh $RUNS_ROOT/patchylj/stage1-equilibrium            # or ../run_local.sh MC JOBS DIR
python3 stage1-equilibrium/collect.py $RUNS_ROOT/patchylj/stage1-equilibrium --update-results --plots

python3 stage2-md/make_inputs.py nve compare kinetics          # restart from the Stage 1 states
../submit.sh $RUNS_ROOT/patchylj/stage2-nve                    # and stage2-compare, stage2-kinetics
python3 stage2-md/collect.py $RUNS_ROOT/patchylj/stage2-{nve,compare,kinetics} \
    --stage1 $RUNS_ROOT/patchylj/stage1-equilibrium --update-results --plots

# set DURATION_NS and --n of stage3-transport/make_inputs.py from the Stage 2 pilots, then on Snellius:
python3 stage3-transport/make_inputs.py states && ../submit.sh $RUNS_ROOT/patchylj/stage3-states
python3 stage3-transport/make_inputs.py md && ../submit.sh $RUNS_ROOT/patchylj/stage3-md
python3 stage3-transport/collect.py $RUNS_ROOT/patchylj/stage3-md --update-results --plots
```

## Status

| task | what | status |
|---|---|---|
| 1.1 | generator of $(\epsilon_b, u_h)$ for a target $K$ and $\Delta W$ | done: `scripts/patchylj_model.py solve --K 5 --DW 7`, `family` |
| 1.2 | the K5 family at $\Delta W$ = 6.5, 7, 8, 9, 10 | done: `models/patchy_lj/K5` (both tails), checked by a Rust test |
| 1.3 | MC equilibrium: PMF, K_n, f_d, g(R), bond lengths, trimers, pressure, K sampled against the quadrature | local campaign: [stage1-equilibrium/RESULTS.md](stage1-equilibrium/RESULTS.md) |
| 1.4 | densities 0.001-0.05, K_n = f_d / (2 rho (1 - f_d)^2), homogeneity | local campaign: same |
| 2.1 | analytical forces against finite differences | done: Rust tests (`src/potentials/patchy_lj/tests.rs`: the forces and torques of every tail; `src/md/integrator/two_site_tests.rs`: the site forces) |
| 2.2 | two mass points with LINCS, $I = m\ell^2/4$ fixed across the family | done: `"Integrator": "Lincs"` with `"Monomer": {"Sites": "CoreAndDummy"}` (decided 2026-12-16): the LJ centre on site $A$, the dummy $B$ at $A + \sigma\mathbf n$, both $m/2$, $I = 0.25\,m\sigma^2$ ([docs/molecules.md](../../docs/molecules.md#the-monomer)); every MD input of `runs/lib/reactive_md.py` |
| 2.3 | MD validation checklist | unit checks done (Rust tests: forces, NVE second order, momentum, angular momentum, constraint to 1e-15, rotor against LINCS, isolated dimer, the exact association probability of two monomers, the dilute periodic gas); production-size checks: [stage2-md/RESULTS.md](stage2-md/RESULTS.md); the core tail (Shifted against ShiftedForce) to be agreed with Thijs |
| 2.4 | MD against MC | local pilot: stage2-md |
| 2.5 | kinetics pilots (rates, lifetimes, events, relaxation, recrossings) | local pilot: stage2-md |
| 3.1 | the production matrix on Snellius | generator ready (`stage3-transport`); the Snellius profile of `runs/config.sh` is not verified on Snellius yet |
| 3.2 | transport: K, f_d, k_a, k_d, relaxation, D, eta, eta_V, lambda | collector ready |
| 3.3 | transport against dW at fixed T, rho, K, r_b, I, U0; the residual basin change; dilute-gas theory | basin table done (below 0.5 % in the curvature, [K5 README](../../models/patchy_lj/K5/README.md)); transport collector with Chapman-Enskog ready |

**Paused (December 2026 corrections).** Production MD (Stages 2 and 3)
waits until the potential, the barrier family and the mechanical
representation are final. Done since:

- the weighted form $(1 - w)U_0 + wU_b$ in the kernel;
- the alignment, stiffness, trimer and barrier-feasibility analyses of
  [models/patchy_lj/analysis](../../models/patchy_lj/analysis/README.md);
- the four A/B site forces (`PatchyLj::site_forces`) and the A/B
  (core-and-dummy) monomer in both integrators;
- the Stage 1 densities 0.001-0.05.

Stage 1 MC is unaffected by the mechanical representation and can run.

## Decisions to agree with Thijs

- **The core tail.** ShiftedForce (continuous force at $r_c$; the family's
  default) or Shifted (a force step of $0.039\,\epsilon/\sigma$ at $r_c$).
  The family exists for both; Stage 2 `nve` measures the energy
  conservation of both.
- **The two-site geometry: decided (2026-12-16).** A and B each $m/2$:
  the LJ centre on site $A$, the dummy site $B$ at $l = \sigma$ along
  the patch, so the centre of mass lies $\sigma/2$ off the core and $I =
  0.25\,m\sigma^2$ (`"Monomer": {"Sites": "CoreAndDummy"}`, both
  integrators). It changes the dynamics and the transport, not the
  equilibrium; the momenta, the virial and the heat current refer to the
  centres of mass ([docs/molecules.md](../../docs/molecules.md#the-monomer)).
  The Stage 1 Monte Carlo keeps `"Monomer": {}`.
- **The barrier range: decided (2026-12-16).** The family stays the K5
  family at $\theta_\max = 27^\circ$, $\Delta W$ = 6.5, 7, 8, 9, 10 kT
  (`models/patchy_lj/K5`). 1.5 and 3 kT are infeasible at $K = 5$ with this
  $U_b$. 5 kT would need patches of about 40 degrees, where one patch
  binds two partners ($K_3 \approx 50\,\sigma^3$). At 27 degrees the
  single-bond floor is 6.3 kT and no trimers form
  ([analysis](../../models/patchy_lj/analysis/README.md#3-barriers-at-k--5-what-is-feasible)).
- **$\rho^* = 0.05$: decided (2026-12-16).** It condenses in Stage 1 MC
  at $T^* = 1$ ([stage1-equilibrium/RESULTS.md](stage1-equilibrium/RESULTS.md)).
  Stages 2 and 3 use $\rho^*$ = 0.005, 0.01, 0.02, 0.025 instead.
  Stage 1 keeps 0.05 to map the edge of the gas, and holds 0.02 and 0.025
  for the Stage 2 starts. Whether 0.025 is homogeneous is shown by Stage 1
  at the new densities.
- **Monte Carlo.** The equilibrium reference is the Rust Monte Carlo with
  AVBMC (Thijs's Fortran MC stays out of the repository); its dilute limit
  was checked against the quadrature K (Stage 1).
