# Stage 2, kinetics and transport (PatchyLJ, constant-K family K = 5 sigma^3): results

**Status: pilot campaign prepared, not run on the cluster.** Nothing in
this file is a production result yet. The block between the `auto:stage2`
markers is filled in by `./full.sh collect-s2`; the conclusions and the
Stage 3 recommendation are written after it. Stage 3 is not launched
until this stage has shown enough reaction events and converged
transport.

The state: the five members of models/patchy_lj/K5 (B = 1.5, 3, 5, 7,
10 kT, K = 5 sigma^3 at T* = 1), T* = 1, rho* = 0.01 (primary) and 0.005
(reference), dt = 0.428 fs, N = 1024 with N = 256 and 4096 checks. The
generator, the analysis and the run instructions are in
`runs/patchylj/stage2-kinetics-transport/` (README.md there explains
every series and check).

## 1. Audit of the existing implementation

What already existed in the Rust MD code and is reused unchanged:

| need | implementation |
|---|---|
| MD from an MC configuration | restart from an MC `output.h5`; centre-of-mass and angular velocities drawn from Maxwell–Boltzmann (`draw_velocities`) |
| thermostatted preparation, NVE production | `EquilibrationThermostat` (SVR) for the preparation, NVE velocity Verlet afterwards |
| one bond definition | `Clusters` with `BondEnergy` (U < −3 eps) and the patch geometry, the same criterion as stage 1 |
| reaction events without recrossings | committed events between stable states (`DimerCutoff`, `MonomerCutoff`): an association counts when the pair reaches the bottom of the well, a dissociation when it reaches r_out; flicker across r_top is not an event (the transient complexes still are: point 3 below) |
| lifetimes, survival | hard and stable lifetimes, waiting times, survival functions (`Lifetime`) |
| chemical relaxation | the fraction correlation C_f(t) (`FractionCorrelation`) |
| self-diffusion | molecular MSD (`Diffusion`), VACF, and state-gated MSD of monomers and dimers |
| shear viscosity | order-n Einstein–Helfand moments of the symmetric traceless molecular pressure tensor (`Viscosity`) |
| thermal conductivity | order-n moments of the molecular heat current J = d/dt Σ x_i e_i with e_i the translational and rotational kinetic energy plus half the pair energies: the convective term, the work of the centre forces and the torque term (the power t_i · dn_i/dt of the generalized orientation forces); the dimer flux for the Onsager split and a frozen-composition column (`ThermalConductivity`, derivation in `src/md/heat_current.rs`) |

The stress and heat-current expressions were checked against the
orientation-dependent potential. The pressure tensor is the molecular one
(centre-to-centre separations times the full pair force, patch force
included). With torques its virial is not symmetric: the symmetric
traceless part gives the shear viscosity, the antisymmetric part belongs
to the rotational viscosity and is left out, as it should be. The heat
current carries the rotational kinetic energy and the torque-mediated
energy transfer. Its tests: the current equals the numerical rate of
Σ x_i e_i along a trajectory, the torque term is present for PatchyLJ,
and both reduce to the textbook Lennard-Jones current in the limit
without patches (`src/md/heat_current.rs`).

What was missing or wrong, and was changed for stage 2:

1. **Bulk viscosity.** Added to the `Viscosity` sampler: an order-n
   Einstein moment of the trace/3 of the pressure tensor around its
   running mean (`CenteredMoment`, which removes the ⟨p⟩²t² term without
   knowing ⟨p⟩ in advance). New columns `bulk_einstein_mPa_s_fs` and
   `bulk_viscosity_mPa_s`; an Ornstein–Uhlenbeck test checks the value.
2. **Separate rotation thermostat** (`"SeparateRotation": true`). In the
   dilute gas only the patch torques couple rotation to translation, so
   rotational and translational temperatures relax towards each other on
   a nanosecond scale. With one SVR on the total kinetic energy, the
   250 ps preparation left T_rot about 5 % away from T_trans. Two SVR
   thermostats (3N − 3 and 2N degrees of freedom) now prepare both.
3. **Reactions, not crossings.** Even between stable states inside the
   well, almost every committed event of the dilute gas is a transient
   (section 3). The analysis now drops, pair by pair, the pairs formed
   and broken within t_c, with a scan over t_c = 1 … 1000 ps. The
   reactive rate constants and τ_chem use t_c = 100 ps; the stable-state
   survival slope and the relax series are independent checks.
4. **The NVE hand-over** (`"RescaleAtProduction": true`). NVE started
   at the thermostat's last kinetic energy, 2 % of T at N = 1024: the
   local 5 ns replicas ran at 258 K against 262 K. With K changing 9 %
   per 1 % of T, that is a large scatter between replicas. At the end
   of the equilibration the translation and the rotations are now scaled
   to exactly the target; the change counts as thermostat work.
5. **Stable-state cutoffs.** With `DimerCutoff = r_top` most "completed
   lifetimes" were about 1 ps: barrier recrossings. The dimer stable
   state is now the bottom of the well (the right edge of the 1 kT well,
   `well_right_1kT`, 0.86–0.90 sigma), the monomer stable state r_out =
   1.123 sigma. Both are read from the family table.
6. **Starting compositions.** Starting from a pure dimer gas or from
   random monomers takes several chemical relaxation times (500 ns for
   B = 10). The relaxation series starts instead from MC states at
   T* = 0.9 (f_d ≈ 0.18) and T* = 1.15 (f_d ≈ 0.03), both homogeneous
   (S(k_min) 1.1–1.3, no trimers), and runs NVT at T* = 1. A 20 ps
   thermal equilibration, then about 6 τ_chem of production; τ_relax
   comes from the f_d(t) trace.
7. **Python.** `runs/lib/reactive_md.py` (inputs), `runs/lib/reacting.py`
   (per-run analysis: events, rates, lifetimes, relaxation, transport,
   Chapman–Enskog references), the stage 2 generator and collector.

## 2. The pilot campaign

| series | what | runs | estimated core-h |
|---|---|---|---|
| states | stage 1 protocol MC at T* = 1, one independent configuration per replica | 74 | 8.5 |
| starts | MC at T* = 0.9 and 1.15 for the relaxation runs (B = 1.5, 3; 2 per side) | 8 | 0.8 |
| md | N = 1024 at rho* 0.01 and 0.005; per replica B = 1.5: 4 x 5 ns, B = 3: 4 x 10 ns, B = 5: 4 x 25 ns, B = 7 and 10: 8 x 25 ns | 56 | 186 |
| size | N = 256 (4 replicas) and 4096 (2 replicas), 10 ns, for B = 1.5 and 5 at 0.01 and B = 5 at 0.005 | 18 | 46 |
| relax | NVT at T* = 1 from the T* = 0.9 and 1.15 states, 2 replicas per side, B = 1.5 (24 ns) and 3 (80 ns) | 8 | 70 |

The estimates use 2.5 × 10⁻⁷ s per molecule-step (about 310 core-h in
total). The measured local speed is 1.0–1.5 × 10⁻⁷, so the real cost
should be 125–190 core-h. The longest run is about 13 h. The durations differ per barrier: the
reactions (not the crossings, section 3) set them. B = 1.5 gets about
240 reactions; B = 3 and 5 get tens to a hundred or more; B = 7 and 10
get Poisson bounds or first values (8 replicas each). Every replica
starts in equilibrium from its own MC state, so more replicas count as
much as longer ones. The collector derives the required duration per
barrier from the measured rates (`durations` and `required_ns`), and
`./full.sh submit-s2-ext` adds replicas only at the points that miss a
target (the README in the generator directory, "Adaptive extension").

## 3. Local checks of the pipeline (not results)

Short runs on the development machine (N = 1024, 2 replicas,
0.4 ns; B = 1.5 and 5 at rho* = 0.01, B = 5 at 0.005; N = 256 size
runs; relaxation runs of 0.3 ns) to test the inputs, the analysis and
the fixes. They are too short to quote; they decided the design:

- **Crossings are not reactions.** At B = 1.5 the stable states
  counted 344 dissociations in 0.8 ns (k_d = 9.8 per ns), but:
  - 70 % of the completed lifetimes lasted 0.18–0.4 ps, one bond
    vibration: direct collisions that cross the barrier, bounce off the
    inner wall and leave;
  - most of the rest were energized complexes that redissociate within
    ps, before a collision (one per ~25 ps) can stabilize them;
  - the stabilized dimers present at the start broke 9 times in total,
    and the stable-state survival is still 0.975 at 100 ps.

  Dropping the pairs formed and broken within t_c gives k_d = 1.6, 0.60,
  0.29 and 0.26 per ns for t_c = 1, 10, 100 and 1000 ps: a plateau at
  about 0.3 per ns (10 reactions; the transient fraction is 97 %). So
  τ_chem ≈ 3 ns, against 0.09 ns from all the crossings. At B = 5 none
  of the 25 events was a reaction (τ_chem > 6 ns).

  This is the low-pressure (Lindemann) regime of a unimolecular
  reaction in a dilute gas. The phenomenological rate is that of
  collisional activation and deactivation: k_d ≈ 1.3 × 10⁻³ k_TST at
  B = 1.5, while the crossings alone give 0.045 k_TST. It also means
  k_d ∝ ρ, which the rho* = 0.005 runs test.
- **Relaxation.** NVT from the T* = 0.9 (f_d 0.21) and 1.15 (f_d 0.025)
  states barely moved in 0.3 ns (0.20 and 0.04, against 0.085), as
  τ_chem ≈ 3 ns predicts. The relax series now runs about 6 τ_chem.
- **Transport at 0.4 ns** was not converged: D_E / D_VACF = 1.09–1.3
  and the halves of η and λ differed by 15–25 %.
- **Equilibrium.** f_d of MD agrees with MC once the error includes the
  canonical composition fluctuation over the finite trajectory
  (2 √N_D / N, reduced by the number of chemical relaxation times
  covered). A plain replica error with two replicas gave a spurious
  z = 13.
- **Temperatures.** With the split thermostat, T_trans and T_rot of the
  NVE runs agree within their errors (B = 1.5: 256 ± 5 and 260 ± 3 K,
  target 262 K).

**The validation at the corrected scale** (B = 1.5, rho* = 0.01,
N = 1024, 2 x 5 ns NVE; relaxation runs of 9 ns NVT from both sides;
still local and short, so a check rather than a result):

| quantity | value |
|---|---|
| crossings (assoc. / dissoc.) | 4056 / 4052 (k_d all crossings 9.1 per ns) |
| k_d at t_c = 1, 10, 100, 1000 ps (reactions) | 1.34 (593), 0.44 (193), 0.204 (89), 0.164 (71) per ns |
| k_d, stable-state survival slope | 0.221 ± 0.015 per ns |
| reactive k_d [95 %] | 0.204 [0.163, 0.250] per ns; transient fraction 97.8 % |
| k_a | 1.09 σ³/ns (all crossings: 49) |
| K_kin / K_committed | 5.36 / 5.19 = 1.03 (detailed balance) |
| τ_chem = 1/(k_d + 4 k_a [M]) | 4.1 ± 0.4 ns (all crossings: 0.09 ns) |
| τ_stable (integral of the stable-state survival) | 3.1 ns |
| κ = k_d / k_TST | 9.4 × 10⁻⁴ (all crossings 0.042) |
| f_d MD vs MC | 0.0857 ± 0.009 vs 0.095 ± 0.03 (z = −0.3); stage 1 N = 1024: 0.0842 |
| τ_rot | 0.20 ± 0.08 ns |
| D_E, D_E / D_VACF | 0.118 × 10⁻⁵ m²/s, 0.985 (D_CE 0.119) |
| η | 12.7 ± 0.8 µPa s (CE 13.2), halves 1.00 |
| λ, λ_0, λ_R | 14.1 ± 2, 7.5, 6.6 ± 0.5 mW/m/K (CE + Eucken 12.2), halves 0.86; λ_R / λ_BB = 1.26 |
| η_V | 16 ± 7 µPa s, not converged (its chemical part needs many τ_chem) |
| durations for the targets (total ns) | k_d 2 %: 280; D 2 %: 1.3; η 5 %: 14; λ 5 %: 78; λ_R 10 %: 5.4 |

**Relaxation (NVT, one replica per side, 9 ns).** From T* = 0.9 (f_d 0.204)
the energy-based f_d(t) follows the rate law integrated with the NVE
reactive k_a and k_d: 0.194, 0.175, 0.139 and 0.104 at 1, 2, 4 and 8 ns,
against 0.181, 0.161, 0.133 and 0.106. The largest deviation is 14 % of
the initial excess, and the exponential fit gives τ_relax = 3.1–3.5 ns
(by the choice of f_eq), against τ_chem = 4.1 ns. From T* = 1.15
(f_d 0.024) the gas associated faster than the rate law (0.081 against
0.049 at 2 ns; 54 % of the excess). One replica's f_d wanders by about
2 √N_D / N = 0.013, correlated over τ_chem, so this is about 2σ. The
pilot runs 2 replicas per side, and the collector reports the
rate-law deviation next to the fit.

Both sides approach the equilibrium composition within about 2 τ_chem (0.104 and 0.082 at 8 ns, against 0.084–0.089). The relaxation
time of the composition is that of the reactions, not of the crossings
(0.09 ns): the crossings do not relax the composition.

The three independent estimates of the stabilized-dimer lifetime agree:
the plateau of the event counts, the stable-state survival slope and
its integral. Detailed balance holds for the reactions. At 5 ns the
transport converges: D agrees with Chapman–Enskog and between MSD and
VACF, and η is within 4 % of CE. λ is the slowest of the transport
coefficients (78 ns for 5 %), and its reactive part is about half of it
at B = 1.5.

Before the fix of point 4 (section 1), the two replicas ran at 258 K in
NVE, against 262 K.

## 4. Thermodynamic differences across the family

The family matches K at T* = 1; it does not match anything else. From
models/patchy_lj/K5 (family table and temperature/K_of_T.csv, T* = 1):

| B (kT) | eps_b (eps) | w_b | W at the bond (kT) | 1 kT well width (sigma) | stiffness (eps/sigma²) | vibration period (fs) | dU (eps) | dH (eps) | dS (k) | dCv (k) | dissociation barrier (kT) | activation energy of dissociation (eps) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1.5 | 9.669 | 0.359 | −2.63 | 0.087 | 965 | 245 | −8.76 | −9.76 | −7.15 | 1.49 | 3.20 | 10.6 |
| 3 | 9.910 | 0.204 | −2.87 | 0.071 | 994 | 241 | −9.13 | −10.13 | −7.52 | 0.94 | 4.94 | 14.3 |
| 5 | 10.114 | 0.131 | −3.07 | 0.059 | 1033 | 237 | −9.40 | −10.40 | −7.79 | 0.74 | 7.14 | 19.0 |
| 7 | 10.255 | 0.091 | −3.21 | 0.052 | 1095 | 230 | −9.56 | −10.56 | −7.95 | 0.67 | 9.28 | 23.6 |
| 10 | 10.408 | 0.054 | −3.36 | 0.045 | 1391 | 204 | −9.73 | −10.73 | −8.12 | 0.63 | 12.43 | 30.4 |

(dU from the van 't Hoff slope, equal to U_bond; dH = dU − kT;
dS = (dU − dA)/T; activation energy = the energy part of the
dissociation free-energy barrier, break_energy.) The association
barrier is B by construction; its energy part is 0.46 … 18.8 eps.

What this means for the interpretation (no refit is made now):

1. **Reactive thermal conductivity.** The Butler–Brokaw contribution is
   λ_R ∝ D_MS x_M x_D ΔH² / (k T²). At matched K (equal x) the ΔH² factor
   alone grows by (10.73/9.76)² = 1.21 from B = 1.5 to 10, so a 21 %
   increase of λ_R across the family is thermodynamic, not kinetic. The
   collector reports λ_R / λ_BB (measured over the local-equilibrium
   value), which removes ΔH² and D_MS; the kinetic effect of the barrier
   is the departure of that ratio from 1 (the reaction too slow to
   equilibrate over the gradient length, Damköhler number < 1). With
   τ_chem ≈ 3 ns at B = 1.5 the reaction-diffusion length
   ℓ = (D τ_chem)^(1/2) is already about 50 nm (~150 σ), and about 2 µm
   for B = 10 if τ_chem ≈ 5 µs. The Green–Kubo λ_R is the
   long-wavelength limit, which needs gradients longer than ℓ: in any
   finite system or NEMD of stage 3, the high barriers carry heat as a
   frozen mixture. That, more than the 21 % ΔH² spread, is the barrier
   effect on the thermal conductivity.
2. **Frozen thermal conductivity.** The dimer's internal heat capacity
   differs (ΔCv = 1.49 k at B = 1.5, 0.63 k at B = 10, mostly the
   anharmonic wide well). At f_d ≈ 0.08 this changes the Eucken internal
   contribution by a few per cent: small but of the size of the
   statistical error of λ. Compare λ_0 against CE + Eucken with each
   member's own Cv, not against one number.
3. **Temperature sensitivity.** K changes by about 9 % per 1 % of T and
   the activation energies differ by a factor of 3. An NVE run whose
   mean temperature is off by 0.2 % has a K off by 2 % and a k_d off by
   0.2 % × E_a/kT ≈ 2–6 %, more for the high barriers. The collector
   therefore flags the temperature against the canonical fluctuation,
   and the replica scatter of k_d is expected to grow with B.
4. **Well width and stiffness.** The narrower, stiffer wells of the high
   barriers (vibration period 245 → 204 fs, 1 kT width halved) change
   the bond's density of states near the dissociation threshold and how
   much energy a collision exchanges with it. In the low-pressure regime
   that section 3 found, k_d = k_0 [M] depends on exactly these two
   quantities (the Hinshelwood–Lindemann prefactor), not only on the
   barrier. Rates versus B therefore mix the barrier with the well shape,
   and κ = k_d / k_TST is a falloff ratio, not a recrossing factor. The
   density dependence (k_d ∝ ρ expected at rho* 0.005 vs 0.01) confirms
   the regime; the well-shape part cannot be separated without a refit.
5. **Bulk viscosity.** The chemical part is η_V,chem ∝ (∂p/∂ξ)² τ_chem,
   with ∂p/∂ξ set by the change of particle number and by the energy
   released (dU). τ_chem spans about three decades across the family,
   dU only 11 %, so η_V is a strong barrier probe, but with the slowest
   members it is not measurable from equilibrium fluctuations in
   affordable runs (its integral needs many τ_chem).
6. **Shear viscosity and diffusion** depend on the composition and the
   collision cross sections, which are matched by K and dominated by the
   LJ core; the family differences are expected below the statistical
   error at rho* = 0.01.

## 5. Pilot results

<!-- auto:stage2:begin -->
_Not collected yet: run `./full.sh submit-s2` on the cluster, then `./full.sh collect-s2`._
<!-- auto:stage2:end -->

## 6. Stage 3 recommendation and cost

The recommendation proper comes from the collected pilot (the "Stage 3"
table of the block above and `stage3_recommendation.json`). Until then,
this is a **provisional projection, not a result**. It takes the local
B = 1.5 rate (2 x 5 ns: k_d = 0.20 per ns, 8.9 reactions per ns at
N = 1024, rho* = 0.01) and scales the other barriers by the low-pressure
rate over the dissociation barriers (`make_inputs.TAU_R_NS`, uncertain
by a factor of about 3 for B ≥ 5). It assumes k_d ∝ rho, so a quarter of
the reactions at rho* = 0.005. The cost uses 0.10 core-h per ns at
N = 1024 (the local runs, 4 jobs sharing the cores) and the cost model's
0.17.

| B | rho* | reactions per ns (est.) | k_d target | total ns | replicas x ns | core-h (measured speed) | core-h (cost model) |
|---|---|---|---|---|---|---|---|
| 1.5 | 0.01 | 8.9 (measured) | 2 % | 280 | 8 x 35 | 28 | 46 |
| 1.5 | 0.005 | 2.2 | 2 % | 1140 | 16 x 72 | 114 | 189 |
| 3 | 0.01 | 2.5 | 2 % | 1000 | 16 x 63 | 100 | 166 |
| 3 | 0.005 | 0.63 | 5 % | 630 | 16 x 40 | 63 | 105 |
| 5 | 0.01 | 0.5 | 5 % | 800 | 16 x 50 | 80 | 133 |
| 5 | 0.005 | 0.12 | 5 % | 3300 | 32 x 100 | 330 | 548 |
| 7 | 0.01 | 0.08 | 10 % | 1250 | 16 x 80 | 125 | 208 |
| 7 | 0.005 | 0.02 | 10 % | 5000 | 64 x 80 | 500 | 830 |
| 10 | 0.01 | 0.005 | 20 % (25 reactions) | 5000 | 64 x 80 | 500 | 830 |
| 10 | 0.005 | 0.0012 | 20 % (25 reactions) | 21000 | 210 x 100 | 2100 | 3490 |

Total: about 3900 core-h at the measured speed (6500 by the cost model).
B = 10 at rho* = 0.005 is more than half of that; without it the total is
about 1800 (3100). The transport targets are met on the way: in the
local 2 x 5 ns, D needed 1.3 ns in total for 2 %, η 14 ns for 5 % and
λ 78 ns for 5 %. The kinetics dominate everything.

What this means before stage 3:
- B ≤ 5 at both densities and B = 7 at 0.01 are affordable by plain
  MD with many independent replicas.
- B = 7 at 0.005 and B = 10 are expensive by brute force. The options,
  to decide after the pilot:
  - accept the Poisson bounds at B = 10 (it is effectively a frozen
    mixture on every transport time scale);
  - run B = 10 at rho* = 0.01 only;
  - or measure its rate with a rare-event method on the energy of the
    bond (the reaction coordinate of the low-pressure regime). That is
    new code and not part of stage 2.
- N = 1024 is enough for the kinetics. Events scale with N × t, so
  larger boxes buy nothing; the size series decides for transport.

Stage 3 is not launched until the pilot has replaced this projection.
