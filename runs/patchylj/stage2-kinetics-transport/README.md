# Stage 2: reaction kinetics, MD equilibrium validation and transport pilots

Stage 2 of the reacting PatchyLJ gas, run for the constant-K family K5
(`models/patchy_lj/K5`; K = 5 sigma^3, B = 1.5, 3, 5, 7 and 10 kT). It is
run at the densities the dilute stage 1 selected: rho* = 0.01 (primary)
and 0.005 (reference), at T* = 1 and dt = 0.428 fs.

Stage 2 measures two things before any stage 3 production:
- the reaction kinetics, and whether MD keeps the Monte Carlo
  equilibrium;
- the transport methodology, and what stage 3 needs (N, replicas, length
  and cost per barrier).

The results go to `runs/patchylj-k5/stage2/`:
- `RESULTS.md`;
- `kinetics_database.json`, `kinetics.csv` and `transport.csv`;
- `stage3_recommendation.json`;
- `plots/`.

## The audit: what existed, what changed

**Already implemented and reused as they are**
- **Restarts.** MD restarts from an MC `output.h5` and draws both the centre
  and the angular velocities from Maxwell-Boltzmann at T
  (`MoleculeStore::draw_velocities`; docs/molecules.md, Restarts).
- **Kinetics.** `Clusters` with `BondEnergy` (the chemical criterion
  R < r_top and U < -3 eps, the same as stage 1) gives:
  - the lifetime functions (hard intermittent, hard continuous, stable
    states);
  - the committed association and dissociation events between stable
    states (`DimerCutoff`, `MonomerCutoff`). Rapid recrossings of the
    barrier top are excluded from these counts; the transient complexes
    are not (see "Crossings and reactions" below);
  - `k_a` and `k_d` by the rate law d[D]/dt = k_a [M]^2 - k_d [D], with
    number densities, so k_a / k_d is K of stage 1;
  - the waiting-time and survival distributions;
  - the state-gated diffusion of monomers and dimers;
  - the dimer-fraction autocorrelation C_f (docs/cluster-sampling.md).
- **Transport** (order-n correlators):
  - `Diffusion` (MSD) and `VelocityAutocorrelation`.
  - `Viscosity`: the five symmetric traceless shear components of the
    molecular pressure tensor. The patch virial is not symmetric; its
    antisymmetric part is the rotational viscosity and is left out.
  - `ThermalConductivity`: the molecular heat current with the
    rotational kinetic energy and the torque power term t_i . n_i_dot.
    Its energy-conservation test is in `src/md/heat_current.rs`. With
    `Clusters` it also gives the dimer current, for the Onsager split
    lambda = lambda_0 + lambda_R.
- **Stress.** `StressTensor` writes every term of the stress per sample.
  It is too large for stage 2 lengths and is not used.

**New for stage 2**
- **Bulk viscosity** (`src/sampling/emd/viscosity.rs`,
  `helfand::CenteredMoment`).
  - The `Viscosity` table adds `bulk_einstein_mPa_s_fs` and
    `bulk_viscosity_mPa_s`: the Helfand moment of the scalar pressure
    about its mean, which is subtracted at the end of the stage.
  - It is checked on an Ornstein-Uhlenbeck pressure with a large mean,
    and on a constant pressure.
  - It is valid in NVE.
  - In this gas it collects the slow rotational and chemical relaxation,
    so the collector fits it from 5 max(tau_rot, tau_chem) on (eta_V), and
    separately from 5 tau_rot (eta_V fast, without the chemical part).
    With tau_chem of 3 ns and more, the chemical part needs replicas of
    tens of tau_chem: in the pilot only eta_V fast is expected to
    converge, and the chemical part is a stage 3 question (B = 1.5 at
    most).
- **The split thermostat** (`Thermostat.SeparateRotation`).
  - The problem: the LJ core is isotropic, so only collisions with facing
    patches turn the monomers (a few in a thousand at 25 degree patches).
    One SVR thermostat on the total kinetic energy therefore leaves the
    translation/rotation split as drawn. In the first local test T_rot
    was 5 % below T_trans after 250 ps of SVR.
  - `SeparateRotation` gives each a thermostat. The joint distribution is
    still canonical (`MoleculeStore::svr_step_separate`; tested).
  - Every stage 2 MD run uses it.
- **The NVE hand-over** (`MolecularDynamics.RescaleAtProduction`).
  - The problem: NVE starts at the thermostat's last kinetic energy,
    which fluctuates by 2 % of T at N = 1024. In the local 5 ns runs the
    two replicas ran at 1.5 % and 2.6 % below the target in total
    energy (mean T 258 K against 262 K). With K changing 9 % per 1 % of
    T, and k_d by E_a/kT = 10–30 % per 1 %, that is a large replica
    scatter.
  - At the end of the equilibration the translation and the rotations
    are scaled to exactly their equipartition energies; the change
    counts as thermostat work (tested; a 50 + 20 ps check starts the
    production at 262.17 K in both parts and averages 261.8 K, against
    254.2 K without it).
  - Every stage 2 NVE run uses it.
- **Stable states inside the well.**
  - The default `DimerCutoff` (= `BondCutoff` = r_top) is the transition
    state itself, so recrossings over the barrier top counted as events
    (completed lifetimes of about 1 ps in the first local test).
  - `DimerCutoff` is now the outer edge of the bonded well 1 kT above
    its minimum (`well_right_1kT`: 0.900 sigma for B = 1.5 down to 0.859
    for B = 10). `MonomerCutoff` is the outer contact minimum
    r_out = 1.123 sigma.
- **Reactions, not crossings** (`runs/lib/reacting.py`, analysis only;
  see "Crossings and reactions").
- **Scripts.**
  - `runs/lib/reactive_md.py`: the run protocol.
  - `runs/lib/reacting.py`: the per-run analysis, ported from the toy
    stage 2 of the anchored model (removed in 0e0004e). New in the port:
    the transient filter and the t_c scan, bulk viscosity, Poisson
    bounds, the stable-state survival k_d, the relaxation fit, TST,
    tau_rot, Chapman-Enskog references and the PMF barriers.
  - `make_inputs.py`, `collect.py`, and the `full.sh` rounds.

## Series

The campaigns are `stage2-<series>` under `$RUNS_ROOT/patchylj-k5`. Every
MD run restarts from its own MC state.

| series | runs | what for |
|---|---|---|
| states | MC with the stage 1 protocol (AVBMC, chemical criterion, frames), 100 000 + 200 000 cycles, seeds 2000 + s (stage 1 used 1000 + s): one per MD replica and N | independent equilibrated starts; the MC composition at the same N |
| starts | the same at T* = 0.9 and 1.15, rho* = 0.01, B = 1.5 and 3 (f_d about 0.19 and 0.03, against 0.085 at T* = 1; homogeneous gases) | the two sides of the composition check |
| md | 250 ps SVR (tau = 1 ps, translation and rotation apart), then NVE with every sampler, N = 1024; per replica B = 1.5: 4 x 5 ns, B = 3: 4 x 10 ns, B = 5: 4 x 25 ns, B = 7 and 10: 8 x 25 ns | the pilot: kinetics, MD vs MC, transport, durations |
| size | N = 256 (4 x 10 ns) and 4096 (2 x 10 ns) at B = 1.5 and 5 (rho* = 0.01) and B = 5 (0.005) | finite size; L / mean free path = 1.3, 2.1, 3.3 at rho* = 0.01 |
| relax | NVT at T* = 1 from the starts, 2 replicas per side: 20 ps thermal equilibration, then 6 estimated tau_chem (B = 1.5: 24 ns, B = 3: 80 ns, the cap) | MD reaches the MC composition from both sides; f_d(t) against the rate law integrated with the NVE k_a and k_d, and tau_relax against tau_chem |

### Sampling

| what | every | why |
|---|---|---|
| clusters, MSD | 10 fs | the bond vibrates with a 200–245 fs period; a recrossing lasts about 100 fs |
| shear and bulk stress, heat current | 4 fs | their collisional parts last about 100 fs |
| VACF | 50 fs, out to 1 ns | tau_v is about 25 ps at rho* = 0.01 and 50 ps at 0.005 |
| energy, pressure, T, T_trans, T_rot | 1 ps | |
| trajectory frames | 200 per run | homogeneity |

The order-n correlators (8 blocks of 10) reach every lag of the run.

### Crossings and reactions

The committed events of the stable states are mostly not reactions. The
local test (B = 1.5, rho* = 0.01, 2 x 0.4 ns) counted 344 dissociations,
but:
- 70 % of the completed lifetimes are 0.18–0.4 ps, one bond vibration
  (245 fs): a direct collision crosses the barrier, reaches the bottom of
  the well, bounces off the inner wall and leaves;
- most of the rest are energized complexes that redissociate within a few
  to a hundred ps, before a collision (one per ~25 ps at rho* = 0.01)
  takes their excess energy;
- the 44 stabilized dimers present at the start broke only 9 times in the
  0.8 ns, and the stable-state survival correlation is still 0.975 at
  100 ps: a stabilized dimer lives about 3–4 ns.

This is the low-pressure (Lindemann) regime: activation and
deactivation of the bond need collisions, and the transients redissociate
faster than they are stabilized. Each transient adds one association and
one dissociation and almost no pair time. It therefore raises k_a and
k_d together and leaves K_kin unchanged. It also turns
1 / (k_d + 4 k_a [M]) into 0.09 ns, where the composition really relaxes
in about 3 ns.

The analysis therefore separates them (`reacting.reactive_rates`):
- the pairs formed and broken within t_c are dropped, pair by pair, from
  the completed-lifetime histogram (`cluster_waiting_times`), from both
  counts and from the pair time, so detailed balance holds at every t_c;
- the scan t_c = 1, 10, 100, 1000 ps shows the plateau (B = 1.5:
  k_d = 9.8, 1.6, 0.60, 0.29, 0.26 per ns for t_c = 0 … 1000 ps);
- the reactive rate constants use t_c = 100 ps: several collision times,
  and k_d t_c < 0.1 is checked;
- an independent k_d is the long-lag slope of the stable-state survival
  correlation;
- tau_chem = 1 / (k_d + 4 k_a [M]) with the reactive constants, compared
  with tau_relax of the relax series. Without a reaction it is a lower
  bound from the Poisson upper limit of k_d.

kappa = k_d / k_TST is then about 1e-3 at B = 1.5 (0.04 with every
crossing): the falloff ratio k_0 [M] / k_inf.

### Durations

The reactions, not the crossings, set the durations.
- **Rates.** B = 1.5 (local, 2 x 5 ns): k_d = 0.20 per ns (89
  reactions; 0.22 from the stable-state survival), tau_chem = 4.1 ns,
  about 9 reactions per ns at N = 1024, rho* = 0.01.
- **The other barriers** are estimated with the low-pressure rate,
  exp(-E_0/kT) (E_0/kT)^(s-1) over the dissociation barriers
  (3.2 … 12.4 kT), s = 2 … 3:
  - tau_chem ≈ 15, 75, 450 and 7500 ns for B = 3, 5, 7 and 10
    (`make_inputs.TAU_R_NS`);
  - about twice that at rho* = 0.005.
  The pilot measures them.

Per barrier (N = 1024, both densities):

| B | replicas x ns | reactions expected (rho* = 0.01) | role |
|---|---|---|---|
| 1.5 | 4 x 5 | ~180 | rates, tau_chem, transport |
| 3 | 4 x 10 | ~100 | rates, transport |
| 5 | 4 x 25 | ~50 (20–150) | rates (or bounds), transport |
| 7 | 8 x 25 | ~15 (5–50) | bounds or first values, transport at frozen composition |
| 10 | 8 x 25 | ~1 | Poisson bound, transport at frozen composition |

Every replica starts in equilibrium from its own MC state, so the
replica mean samples the composition even when a replica is far shorter
than tau_chem. More replicas count as more events, exactly like longer
replicas. collect.py prices the extension from the measured rates.

**Cost.**
- About 310 core-hours by the cost model (`reactive_md.MD_SECONDS` =
  2.5e-7 s per molecule and step, 2.5 times the 1.0e-7 measured locally
  with every sampler): MD 186, size 46, relax 70, MC 9.
- About 125–190 at the measured local speeds (0.067 core-h per ns at
  N = 1024 alone, 0.10 with four jobs sharing the cores).
- The longest run (relax, B = 3, 80 ns) is about 13 h by the model.

## The checks (collect.py)

| check | criterion |
|---|---|
| energy | drift of the conserved energy below 1e-3 kT per molecule per ns |
| temperatures | T, T_trans and T_rot within 1 % of the target, or within 3 errors: the canonical fluctuation (2/f)^(1/2) of a replica over sqrt(replicas), since a replica keeps its split for tau_rot |
| homogeneity | S(k_min) < 4, cell dispersion < 4, drift < 1.5 over the frames; x_agg < 0.01 |
| MD vs MC | f_d of NVE MD against MC at the same N: z < 3 or a relative difference below 2 % |
| relax | f_d(t) of both sides relaxes to the MC f_d; the largest deviation from the integrated rate law (NVE k_a, k_d) over the initial excess; tau_relax (exponential fit with f_eq = MC) against tau_chem of the events |
| reactions | the transient fraction; the plateau k_d(10 t_c) / k_d(t_c) within max(10 %, 3 errors); k_d t_c < 0.1 |
| detailed balance | associations = dissociations (z < 3); K_kin = k_a / k_d against K_committed within max(5 %, 3 errors) |
| recrossings | tau_stable / tau_hard,continuous |
| kappa | k_d / k_TST |
| replica scatter | chi^2/dof of the per-replica dissociations against the pooled k_d: above 3, the replicas really differ (the T_trans of each replica; d ln k_d / d ln T = 10.6–30.4 for B = 1.5–10) |
| statistics | fewer than 100 reactive dissociations: k_d is reported as a Poisson 95 % interval, not a value |
| transport | D_E / D_VACF within 5 %; the Helfand slope of the second half of the window within 15 % of the first (eta, lambda, eta_V) |
| durations | the total ns for k_d 2 % and 5 % (reactions), f_d 1 %, D 2 %, eta and lambda 5 %, lambda_R and eta_V 10 % |

The fit window is 5–50 tau_v (tau_v = D m / kT), within a tenth of the
run.

The f_d error of MD is the larger of two:
- the replica standard error;
- the canonical fluctuation 2 sqrt(N_D) / N per configuration, over the
  independent stretches of the replicas (one per 2 tau_chem).

A replica shorter than tau_chem holds the composition it started with.

### Conventions

- **Rates.** k_a and k_d are those of the reactions: committed transitions
  between the stable states, without the transients shorter than
  t_c = 100 ps. The rate law is d[D]/dt = k_a [M]^2 - k_d [D] with number
  densities, so k_a / k_d = [D]/[M]^2 = K (sigma^3), and
  1 / tau_chem = k_d + 4 k_a [M]. The values with every crossing are
  reported as `_cross`.
- **K_kin and K_committed.** By detailed balance K_kin equals K_committed,
  the [D]/[M]^2 of the same states.
- **K_hard.** K_hard is the [D]/[M]^2 of the hard clusters, the K of MC.
  K_committed / K_hard is the effect of the state definition, not a
  failure of detailed balance.
- **Barriers.** The PMF association barrier is W_top - W_out (the design
  B) and W_top - W(inf). The dissociation barrier is W_top - W_1 (the
  family table, `break_barrier`).
- **Transport.** lambda_R = (k_B / 2 V T^2) s_ed^2 / s_dd is the reactive
  part. lambda_BB is Butler-Brokaw with the dissociation enthalpy of the
  pair. Their ratio is the real test, since lambda_R is algebraically
  Butler-Brokaw with h_eff = -s_ed / s_dd.

## Run

On DelftBlue, from `runs/patchylj-k5/`:

```bash
./full.sh submit-s2        # s2-a (MC states, ~1 h), then s2-b (the MD, <= 24 h), then collect-s2
./full.sh status
./full.sh collect-s2       # again, any time
```

A run still going at the time limit stops cleanly; `./full.sh submit-s2`
again finishes what is left.

### Adaptive extension

When `RESULTS.md` asks for more events or replicas at a point, submit
an extension. New seeds give new MC states first, then new MD replicas,
in new campaigns; nothing is rewritten.

```bash
S2_EXT="--only B=10,rho=0.01 B=10,rho=0.005 --replicas 16 --suffix ext1 --seed-offset 100" ./full.sh submit-s2-ext
```

collect-s2 pools every `stage2-md*` campaign per point.

### By hand

From this directory:

```bash
python3 make_inputs.py states starts --root $RUNS_ROOT/patchylj-k5
python3 make_inputs.py md size relax --root $RUNS_ROOT/patchylj-k5
python3 make_inputs.py md --dry-run --root /tmp/s2   # the inputs and costs without the states
python3 collect.py $RUNS_ROOT/patchylj-k5/stage2-{md,size,relax} \
    --states $RUNS_ROOT/patchylj-k5/stage2-{states,starts} --results-dir ../../patchylj-k5/stage2 --plots
```

`--test` makes every run a few hundred steps, as a check of the inputs.
