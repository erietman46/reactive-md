# Dilute-gas check of the self-diffusion reference (Stage 3)

Generated 2027-01-01 from results/dilute_check/*.json and the interim phase-1 summary (results/stage3/latest/summary.json). No potential, criterion, gate or production run was changed; the local MD baselines ran on the development machine with the production engine.

## Summary

| step | D at T* = 1, rho* = 0.005 | relative to the report's reference |
|---|---|---|
| CE, untruncated LJ sphere (tables) | 29.388 | -0.9 % |
| CE, truncated-shifted LJ sphere (the report's reference) | 29.669 | +0.0 % |
| MD, truncated-shifted LJ point particles | 29.577 +- 0.159 | -0.3 % +- 0.5 % |
| first approximation, two-site monomer (trajectory Monte Carlo) | 35.165 +- 0.319 | +18.5 % +- 1.1 % |
| MD, nonreactive two-site monomer (production mechanics, no chemistry) | 35.458 +- 0.202 | +19.5 % +- 0.7 % |
| production D2 (barriers 6.5, 7, 8; mean) | 35.334 +- 0.091 | +19.1 % +- 0.3 % |
| production D3 (barriers 6.5, 7, 8; mean) | 35.016 +- 0.067 | +18.0 % +- 0.2 % |
| production D4 (barriers 6.5, 7, 8; mean) | 34.650 +- 0.074 | +16.8 % +- 0.3 % |

## 1. Conventions checked

* Potential between monomers (unchanged): Lennard-Jones between the A sites, **truncated at r_c = 2.5 and shifted in energy** (U0 = U_LJ - U_LJ(r_c) for r < r_c; the force is not shifted, so this is not a shifted-force potential); the patch double well replaces it only for r < r_0 = 2^(1/6) with both patches inside their cones.
* Mechanics of a monomer: two sites A and B, m_A = m_B = 1/2 (total mass 1), rigid |AB| = 1; only A carries the core. The force centre is therefore **1/2 away from the centre of mass**, moment of inertia I = m_A m_B / (m_A + m_B) |AB|^2 = 1/4, two rotational degrees of freedom.
* Density: rho* = N_units / V = 0.005 (N = 1000 units, L = 58.48); units in dimers are counted as units.
* MD estimator: D = slope / 6 of the order-n MSD of the centres of mass of **all** units (bonded or not) between 5 velocity-relaxation times and 0.3 t_run (transport.diffusion_msd), at T = 1 by the temperature control variate. The VACF integral agrees within the noise. The hydrodynamic finite-size correction 2.837 T / (6 pi eta L) = 0.02 (0.07 %) is negligible.
* CE formulas (reduced units, k_B = 1, mu = m/2): n D = 3 T / (8 m Omega^(1,1)) f_D with Omega^(1,1) = Omega11* sqrt(T / (2 pi mu)) pi; the report used m = 1 and n = rho* = 0.005 (all units as monomers). Both are the right conventions for spheres of the monomer mass; they are confirmed by the point-particle MD below. What the reference leaves out is the mechanics of the monomer (and the dimers).

## 2. Collision integrals (independent calculation)

Classical scattering with adaptive quadrature (patchy/dilute.py), Q(E) on 161 energies 1e-3 ... 300, spline in ln E, Gauss-Legendre in sqrt(E/T). Reference: Lennard-Jones (12-6) tables of Monchick and Mason / Hirschfelder, Curtiss and Bird as given in Cantera (MMCollisionInt.cpp, delta* = 0; Omega11* = Omega22* / A*).

| T* | Omega11* | table | diff | Omega22* | table | diff | C* | table |
|---|---|---|---|---|---|---|---|---|
| 0.5 | 2.06639 | 2.06614 | +0.012 % | 2.28531 | 2.28370 | +0.070 % | 0.8262 | 0.8263 |
| 1 | 1.43983 | 1.43984 | -0.001 % | 1.59318 | 1.59290 | +0.018 % | 0.8363 | 0.8363 |
| 1.2 | 1.32046 | 1.32042 | +0.003 % | 1.45530 | 1.45510 | +0.014 % | 0.8476 | 0.8476 |
| 2 | 1.07541 | 1.07527 | +0.013 % | 1.17579 | 1.17570 | +0.008 % | 0.8848 | 0.8848 |
| 5 | 0.84281 | 0.84274 | +0.009 % | 0.92681 | 0.92676 | +0.005 % | 0.9313 | 0.9314 |

At T* = 1:

| potential | Omega11* | Omega22* | f_D (Kihara) | D at rho* = 0.005 | earlier module (lj_reference.json) |
|---|---|---|---|---|---|
| untruncated LJ | 1.43983 | 1.59318 | 1.000006 | 29.388 | Omega11* 1.44173, D 29.350 |
| truncated-shifted, r_c = 2.5 | 1.42623 | 1.58032 | 1.000026 | 29.669 | Omega11* 1.42674, D 29.659 |

The cutoff lowers Omega11* by 0.94 % and so raises the CE D by 0.96 %. The report already used the truncated-shifted value (29.659; new calculation 29.669, -0.04 %). The earlier module's untruncated Omega11* is +0.13 % off the tables; it was not used for any Stage-3 number. **The cutoff explains about 1 % and is already in the reference; it is not the cause of the 17-20 % gap.** The second-approximation factors are negligible (f_D - 1 < 1e-4).

## 3. MD without chemistry (local, production engine)

N = 1000, Langevin 50 + NVE 100 then NVE production; point particles (m_A = 1, m_B = 0) at dt = 0.005 and two-site monomers (production mechanics) at dt = 0.002, both with the nonreactive model (the patch inert: U = U0 for every orientation). Energy drift below 3e-8 per particle per time unit. D moved to T = 1 with d ln D / d ln T = 0.980 (CE at fixed density).

| system | rho* | runs | t_run | D(T = 1) | rho D | eta | lambda |
|---|---|---|---|---|---|---|---|
| LJ_dumbbell | 0.005 | 4 | 20000 | 35.458 +- 0.202 | 0.1773 | 0.1138 +- 0.0033 | 0.5515 +- 0.0185 |
| LJ_dumbbell | 0.01 | 2 | 10000 | 17.383 +- 0.243 | 0.1738 | 0.1139 +- 0.0072 | 0.7060 +- 0.0098 |
| LJ_point | 0.005 | 4 | 40000 | 29.577 +- 0.159 | 0.1479 | 0.1125 +- 0.0017 | 0.4480 +- 0.0191 |
| LJ_point | 0.01 | 2 | 20000 | 14.906 +- 0.077 | 0.1491 | 0.1087 +- 0.0041 | 0.4307 +- 0.0008 |

Linear extrapolation of rho D to rho* -> 0 (two densities): point: 0.1467 +- 0.0018 (D at 0.005: 29.34 +- 0.35); two-site: 0.1808 +- 0.0032 (D at 0.005: 36.15 +- 0.63). CE for point particles: 0.1483.

**The point-particle MD reproduces the CE value** (-0.3 +- 0.5 % at rho* = 0.005): the prefactors, units, mass, density definition and the MSD estimator are consistent. **The two-site monomer without chemistry already gives D = 35.46**, +19.5 % above the sphere value, i.e. the whole gap. The viscosity of the point particles agrees with CE (0.1125 vs 0.1116).

## 4. First approximation for the two-site monomer (trajectory Monte Carlo)

With the velocity as the only trial function the first CE approximation of the tracer diffusion coefficient is D^[1] = T / (M nu), nu = n < g int d^2b (-(mu/M)^2 g . dg) > / (3T/M), averaged over the equilibrium distribution of relative velocities, orientations and angular velocities (flux-weighted encounters, classical trajectories with the production core; patchy/dilute.py). For spheres it is exactly the CE result, which checks the code:

| pair | trajectories | k | exact | D^[1] at rho* = 0.005 | max energy error |
|---|---|---|---|---|---|
| point-point | 64000 | 20.298 +- 0.204 | 20.223 (8 T Omega11 / m) | 29.56 +- 0.30 | 1.8e-04 |
| monomer-monomer | 128000 | 17.062 +- 0.155 | - | 35.16 +- 0.32 | 3.1e-04 |

Time step (same initial conditions, 8000 trajectories): k = 16.4841 at dt = 1e-3 and 16.4845 at dt = 5e-4 (+0.00 %).

**The rigid two-site mechanics raises the first-approximation D by 18.5 +- 1.1 %** over spheres of the same core and mass. The MD value is +0.8 +- 1.1 % above the first approximation (higher approximations and the finite density together). A plausible picture, not a derivation: an impulse at the off-centre core also turns the monomer, so the core recoils more easily and less centre-of-mass momentum is exchanged per encounter.

## 5. Mixture with dimers and the production states

Dimers as rigid linear bodies (cores A1, A2 at 0.6 = r_b on the axis, patch axes along it, mass 2, I = 0.58): k(monomer in dimers) = 30.381 +- 0.354, k(dimer in dimers) = 14.258 +- 0.161. Unit-averaged D_units = (1 - x) D_M + x D_D with x the MC fraction of units in dimers; the mixture factor D_units / D_M(x = 0) is applied to the nonreactive MD value (assumes the same higher-order factor for both species).

| family | x (MC) | mixture factor (first approx.) | predicted D | production D (mean of barriers) | production / predicted |
|---|---|---|---|---|---|
| D2 | 0.0106 | 0.9965 | 35.33 +- 0.20 | 35.33 +- 0.09 | 1.0000 +- 0.0063 |
| D3 | 0.0261 | 0.9914 | 35.15 +- 0.20 | 35.02 +- 0.07 | 0.9961 +- 0.0060 |
| D4 | 0.0620 | 0.9794 | 34.73 +- 0.20 | 34.65 +- 0.07 | 0.9978 +- 0.0062 |

Of the 64000 dimer trajectories, 3 were still bound at the time cap (400) and enter with their dg at that moment; their energy is measured without the potential, which is why the largest energy errors of these pairs are of order 1 T (the rms over the finished trajectories is of the size of the monomer pairs). Their weight in k is < 1e-4.

The remaining chemical effects (the patch replaces the core only for aligned, close pairs; transient bonds) are inside the production/predicted ratio.

## 5b. Viscosity and thermal conductivity without chemistry

For eta and lambda the sphere references agree with the nonreactive two-site MD within its precision: eta 0.1138 +- 0.0033 vs CE 0.1116 (+2.0 +- 3.0 %); lambda 0.5515 +- 0.0185 vs CE + Eucken rotational term 0.5667 (-2.7 +- 3.3 %). The offset core matters much less for the momentum and energy fluxes than for the self-diffusion of a tagged unit at this precision. The local baselines (4 replicas x 20,000) are too short to serve as references for the chemical effect on eta and lambda at the Stage-3 precision.

## 6. Assumptions and limitations

* Classical mechanics, T* = 1; the nonreactive model changes only the patch (U = U0 everywhere); masses, |AB|, core and cutoff as in production.
* The first approximation uses only the velocity as trial function; for spheres its error is < 1e-4 (f_D), for the two-site monomer the MD comparison bounds it together with the density effect.
* The local MD baselines have 2-4 replicas of 10,000-40,000 time units (D to 0.5-1.4 %; eta and lambda to 2-5 %, not precise enough to use as references for them).
* The dimer is approximated as rigid and straight (in the production it vibrates in the bond well and the patch axes fluctuate inside the cones); it enters only through x <= 6 %.
* Nothing here changes the frozen criteria or the production estimators; the 'theory' column of the Stage-3 report still shows the sphere reference.

## 7. Consequences

* The 17-20 % excess of D over 'CE' is not a discrepancy of the simulation: it is the difference between a sphere and the actual two-site monomer (18.5 % at the first approximation, 19.5 % in MD). With that and the dimer fraction the production D of all three families is reproduced: production/predicted = 1.000 +- 0.006 (D2), 0.996 +- 0.006 (D3), 0.998 +- 0.006 (D4).
* The sphere reference is the wrong baseline for D. The appropriate chemistry-free reference is the nonreactive two-site model with the production mechanics: it isolates the effect of the chemistry (dimers and patches) on each coefficient.
* Proposal, not applied (needs approval): nonreactive two-site baselines on the cluster with 8 replicas, long enough for eta and lambda at about 1.5 % (from the local scatter about 8 x 40,000-50,000 time units at dt = 0.002, roughly 10 core-hours in all), and the D column of the report relabelled or referred to this baseline. The frozen criteria do not use the theory column and would not change.
* None of this bears on the barrier comparison, which compares production states with one another.

# Part B. Green-Kubo cutoff (eta of D2_dW6.5), from the interim summary

The frozen tail test compares the per-replica running integral at the state's plateau cutoff t_cut with its value at t_long = max(10 t_cut, 1000) (at most 5 % of the run); flag when |z| > 2.576 and the change exceeds half the precision target.

| eta: state | t_cut | t_long | change | z |
|---|---|---|---|---|
| D2_dW6.5 | 108 | 1075 | +7.3 +- 2.8 % | +2.61 (flag) |
| D2_dW7 | 148 | 1485 | -2.6 +- 4.9 % | -0.54 |
| D2_dW8 | 143 | 1434 | +4.6 +- 4.4 % | +1.03 |
| D3_dW6.5 | 118 | 1178 | +8.4 +- 4.6 % | +1.81 |
| D3_dW7 | 123 | 1229 | -4.1 +- 5.8 % | -0.70 |
| D3_dW8 | 108 | 1075 | +0.5 +- 5.3 % | +0.09 |
| D4_dW6.5 | 128 | 1280 | +5.5 +- 4.7 % | +1.16 |
| D4_dW7 | 108 | 1075 | +0.3 +- 3.8 % | +0.09 |
| D4_dW8 | 138 | 1382 | +0.1 +- 4.4 % | +0.01 |

Pooled over 9 states: weighted mean change +3.25 +- 1.42 %; sum of z^2 = 13.3 on 9 dof (p = 0.15).

Split by barrier (chosen after seeing the table, so the nominal significance overstates it): barrier 6.5 +7.2 +- 2.1 %, barriers 7 and 8 +0.2 +- 1.9 %, difference +7.0 +- 2.9 % (z 2.5).

| lambda: state | t_cut | t_long | change | z |
|---|---|---|---|---|
| D2_dW6.5 | 159 | 1587 | +12.7 +- 8.8 % | +1.45 |
| D2_dW7 | 184 | 1843 | -3.2 +- 5.8 % | -0.54 |
| D2_dW8 | 154 | 1536 | +1.9 +- 5.1 % | +0.36 |
| D3_dW6.5 | 184 | 1843 | +8.0 +- 9.6 % | +0.84 |
| D3_dW7 | 154 | 1536 | -4.8 +- 4.9 % | -0.98 |
| D3_dW8 | 148 | 1485 | -9.3 +- 6.9 % | -1.35 |
| D4_dW6.5 | 154 | 1536 | -1.0 +- 4.7 % | -0.22 |
| D4_dW7 | 184 | 1843 | -0.7 +- 5.5 % | -0.13 |
| D4_dW8 | 205 | 2048 | -5.9 +- 4.9 % | -1.19 |

Pooled over 9 states: weighted mean change -1.74 +- 1.92 %; sum of z^2 = 7.5 on 9 dof (p = 0.59).

Chemistry-free baselines (local MD, same estimator and test):

* LJ_dumbbell rho 0.005 (4 runs): eta -5.8 % (z -1.1); lambda -10.7 % (z -0.6)
* LJ_dumbbell rho 0.01 (2 runs): eta +7.8 % (z +0.5); lambda +17.1 % (z +1.0)
* LJ_point rho 0.005 (4 runs): eta +12.6 % (z +2.2); lambda +9.9 % (z +1.1)
* LJ_point rho 0.01 (2 runs): eta +2.0 % (z +0.3); lambda -27.7 % (z -2.8)

Reading, with the limits of 8 replicas and of this table:

* One flag among 18 tests is what chance gives about 1 time in 6 (1 - 0.99^18 = 0.17), and the sum of z^2 is not significant. The flag alone does not show a cutoff problem.
* Against that, the pooled eta change is positive, and it is largest at barrier 6.5 in all three families. If that is real, the plateau rule cuts off a slow eta contribution that depends on the barrier, which would bias the barrier comparison of eta (the D2 'eta 7 vs 6.5 +6 %' is of that size). A candidate mechanism is the stress carried by transient, rotating bonded pairs (more frequent at the lower barrier: the all-bond formation rate is 4.5x higher at 6.5 than at 8); it is a hypothesis, not shown.
* A shear-stress tail cannot come from the composition itself: a scalar relaxation does not couple to the traceless stress at zero wave vector (Curie principle), so tau_chem is not the time scale to expect for eta.
* The point-particle gas (no rotation, no chemistry) also shows a positive eta change (z about 2), the two-site gas a negative one: at this noise level the test cannot tell a general bias of the plateau rule from chance.

The decisive check needs the stored correlation functions: `gk_check.py` (read-only) repeats, for every finished state with one procedure, the integral at multiples of t_cut, at common cutoffs for all states (so the barrier comparison can be redone with one cutoff), per replica and leave-one-out, and the Einstein-Helfand estimate, which needs no cutoff choice.

