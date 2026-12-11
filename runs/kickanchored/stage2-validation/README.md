# Stage 2: MD validation of kinetics and transport

The checks of the reaction kinetics and the transport methodology, at the
stage 1 points with B = 5 and 7, before any production. `collect.py`
evaluates eight checks and writes `validation.json`. That file holds the
time step, N, replicas, production length and fit window that stage 3
takes.

## Series

Campaigns `stage2-<series>`; `states` first:

| series | runs |
|---|---|
| states | AVBMC Monte Carlo start states with the chemical bond criterion; the MC composition the MD must reproduce |
| md | 200 ps SVR, then 50 ns NVE (`--ns`), 3 replicas, N = 256 (details below) |
| nvt | the same production with the SVR thermostat (tau = 1 ps), 2 replicas |
| dt | NVE at dt = 0.25, 0.5, 0.85 (task 7's step) and 1.0 fs, 200 ps each |
| size | the first point at N = 256, 1024 and 4096, 20 ns, 2 replicas |
| mclong | AVBMC four times as long as `states` (400 000 + 400 000 cycles), 3 independent seeds: is the MC composition converged? |
| starts | AVBMC start states at T* = 1.5 (few dimers; `--start-temperatures`), 2 seeds (`--relax-replicas`), of every point (`--relax-barriers` to restrict) |
| relax | NVT MD at T* = 1 from both sides: from the `starts` states, and from a homogeneous gas of dimers (f_d = 1, `lib/states.py` `dimer_gas`); 2 replicas per side, 0.2 ns SVR, then 100 ns NVT (`--relax-ns`) |

What the md series samples:
- the clusters every 10 fs: lifetimes, association and dissociation
  events, stable states, the dimer-fraction relaxation and the
  stable-state diffusion;
- the MSD (order-n) every 10 fs;
- the VACF every 50 fs, out to **1 ns**;
- the viscosity and the thermal conductivity with the dimer current,
  every 4 fs;
- 200 trajectory frames.

The points come from `../stage1-screening/screening_database.json`: for
each D, the recommended density, at B = 5 and 7. Without the database,
give them by hand with `--points D=4,B=5,rho=0.01 D=4,B=7,rho=0.01`.
After the full stage 1 (December 2026) the database gives **D = 4 at
rho* = 0.015 and D = 6 at rho* = 0.0075** (T* = 1). The first full stage 2
run (`full.sh`, December 2026) used the pilot points instead (D = 4 at
0.02, D = 6 at 0.01); its RESULTS.md and validation.json are from those.

## The eight checks

| # | check | criterion |
|---|---|---|
| 1 | phase homogeneity during the MD | S(k_min) < 4, dispersion < 4, drift < 1.5 over the 200 frames of every run |
| 2 | energy conservation and temperature | drift of the conserved energy below `--drift-tol` (0.01 k_B T per molecule per ns); T, T_trans and T_rot within 2 % of the target |
| 3 | MC and MD composition | f_d of MC, NVE and NVT agree within 3 standard errors or 3 %; with the relax series also: MD from both sides converges (last quarter within 0.01 or 5 % of the quarter before), to one f_d (3 standard errors or 5 %) equal to MC (3 standard errors or 3 %) |
| 4 | detailed balance, recrossings | associations = dissociations (z < 3); K_kin = K_committed within 5 % (needs at least 200 events); reports K_committed / K_hard and the recrossing factor |
| 5 | Einstein and VACF diffusion | D_E / D_VACF within 5 %, and the VACF decayed below 2 % of C(0) |
| 6 | viscosity and heat-current integrals | the Einstein slope over the second half of the fit window within 15 % of the first half |
| 7 | duration | the ns per replica for each target, with 5 production replicas: D 2 %, eta and lambda 5 %, lambda_R 10 %, D_MS 5 %, k_d 5 %, f_d 3 % (`--f-d-target`; 1 % until December 2026, which asked for microseconds); also at least 20 tau_r |
| 8 | finite size | f_d, k_d, D_YH, eta and lambda against the largest N; runs that are not homogeneous are left out (a condensed start measures another phase); MC f_d at the same N alongside |

The recommended time step is the largest of the dt series that conserves
the energy, at most the task 7 step of `config.sh` (`--max-dt`).

### Conventions

The detailed-balance check of item 4 needs one definition throughout.
- `k_a` and `k_d` count committed transitions between stable states. By
  detailed balance, their ratio K_kin equals K_committed, the equilibrium
  constant over the same stable states.
- K_hard counts every pair inside R_c that is below the bond energy.
- K_committed / K_hard is the effect of the state definition, not a
  failure of detailed balance.
- The recrossing factor is the stable-state lifetime divided by the
  continuous lifetime inside R_c.

### The Einstein/VACF gap

The task 14 runs gave a 10–70 % gap between the two diffusion estimates.
Its probable cause is a VACF MaxLag of 80 ps. At rho* = 0.01, the velocity
relaxation time is tau_v ≈ 36 ps, so the integral needs about 1 ns. The
md series samples the VACF out to 1 ns, and the MSD is fitted over 5–50
tau_v. Check 5 tests that this closes the gap.

### lambda split and Butler–Brokaw

The heat-current sampler also integrates the dimer current. Its slopes
give the reactive part:

lambda_R = (k / 2 V T^2) s_ed^2 / s_dd

and lambda_0 = lambda − lambda_R.
- lambda_R is algebraically the Butler–Brokaw formula, with the effective
  enthalpy h_eff = −s_ed / s_dd.
- The real test is therefore lambda_R / lambda_BB, where lambda_BB uses
  the thermodynamic dissociation enthalpy of the pair integrals.
- The Damköhler number (L / ell)^2, with ell = sqrt(D_MS tau_r), tells
  whether the box is large enough for the reaction to keep local
  equilibrium. At k = 0 the Green–Kubo lambda depends on the reaction rate
  only through it.

### Check 3 in depth: one equilibrium composition?

The pilot MD left the MC composition within a few ns (D = 6, B = 5: f_d
0.20 in NVE and NVT against 0.31 in MC), although it started from the MC
state. The mclong, starts and relax series separate the explanations.

The MD output has no f_d time series, but the potential energy per
molecule, every ps, follows the composition closely (a bond is about
−20 ε for D = 4; nonbonded terms are small at these densities). collect.py
turns it into f_d(t) = f_d + (U(t) − U) / (dU/df_d) for every relax run,
anchored at the run's own production means and with the slope from the
line through the run means of the point. With `--plots` it draws f_d(t)
of both sides against the MC value (`plots/relax-*.png`).

- MC long agrees with the states, and the two relax runs reach one f_d
  equal to it: the 50 ns md runs had not relaxed.
- The relax runs reach one f_d, but MC (states and long) another: MC and
  MD sample different equilibria. Look for the cause in AVBMC (detailed
  balance), the bond criterion, or the potential of the two samplers.
- The relax runs end apart: the MD composition relaxes slower than the
  run. collect.py then says "not converged" (a side still drifts) or "MD
  sides differ".

The December 2026 run started the dimer-rich side from MC at T* = 0.9; it
condensed into a droplet (f_d 0.88 and 0.92), so that side measured a
droplet dissolving, not the composition. The gas of dimers replaces it: a
lattice of n/2 bound dimers cannot condense in the first ns, and its
dimers dissociate at k_d.

collect.py prints the table below check 3 with `--mc-long`, `--starts`
and `--relax`.

## Run

### The follow-up (December 2026): `../full.sh submit-s2`

After the full run at the four points of the stage 1 pilot (D = 4 at
rho* = 0.02, D = 6 at 0.01, B = 5 and 7), `full.sh` rounds s2a (Monte
Carlo) and s2b (MD) run what that left open; see RESULTS.md, Conclusions.

| root | campaigns | what for |
|---|---|---|
| `$RUNS_ROOT/stage2-composition` | starts, relax at the four December points | the composition from both sides, 2 x 2 x 100 ns per point; collected with the December md, states, nvt, dt, size and mclong as `--tag composition` |
| `$RUNS_ROOT/stage2-final` | every series at the stage 1 selection (D = 4 at rho* = 0.015, D = 6 at 0.0075; B = 5, 7), md with 5 replicas x 60 ns | the settings of stage 3, at its state points: `validation.json` |

About 12 core-hours of Monte Carlo and 205 of MD on compute-p1 (the
N = 4096 size runs take about 11.5 h each); one 24-core job per round.
`full.slurm` collects at the end of s2b (`./full.sh collect-s2`).

### By hand

```bash
cd runs/kickanchored/stage2-validation
python3 make_inputs.py states --pilot && ../../submit.sh $RUNS_ROOT/stage2-states-pilot
python3 make_inputs.py md nvt dt size --pilot
for s in md nvt dt size; do ../../submit.sh $RUNS_ROOT/stage2-$s-pilot; done
python3 collect.py $RUNS_ROOT/stage2-md-pilot --states $RUNS_ROOT/stage2-states-pilot \
    --nvt $RUNS_ROOT/stage2-nvt-pilot --dt $RUNS_ROOT/stage2-dt-pilot --size $RUNS_ROOT/stage2-size-pilot --plots
# then the same without --pilot, and with --update-results:
python3 collect.py $RUNS_ROOT/stage2-md --states $RUNS_ROOT/stage2-states --nvt $RUNS_ROOT/stage2-nvt \
    --dt $RUNS_ROOT/stage2-dt --size $RUNS_ROOT/stage2-size --update-results --plots
git add RESULTS.md validation.json && git commit -m "Stage 2 results"
```

Cost for two D at the defaults (B = 5 and 7, 50 ns, N = 256, 0.5 fs),
from the generators' estimates:

| series | runs | core-hours |
|---|---|---|
| md | 12 | about 21 (about 1.8 per run) |
| nvt | 8 | about 14 |
| size | 6 | about 30 (about 11.5 per run at N = 4096) |
| dt and states | | a few |
| total | | about 70 |

`--plots` writes the running VACF integral against the local MSD slope,
and the running Einstein slopes of eta and lambda, for each point. Use
them to set `--fit LO HI` (ps) when the automatic window (5–50 tau_v) is
wrong.
