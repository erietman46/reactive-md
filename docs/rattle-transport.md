# Microscopic currents of the constrained single-bond patchy monomers

This note derives the pressure tensor, the energy (heat) current and the
Green–Kubo / Einstein–Helfand expressions used by `src/rattle` and
`pipeline/patchy/transport.py`. Reduced units: σ0 = ε0 = m = k_B = 1.

## 1. System

Each monomer *i* consists of two sites: A at **a**_i (the Lennard-Jones centre)
and B at **b**_i = **a**_i + **d**_i, |**d**_i| = l = 1, masses m_A = m_B = 1/2
(configurable; `m_B = 0` gives point particles for the monatomic benchmark).
The centre of mass is **X**_i = **a**_i + c **d**_i with c = m_B/M, M = m_A + m_B.

The pair energy depends on the four site positions only through
r = |**a**_j − **a**_i| and the two cosines ξ_1 = **n**_i·**e**, ξ_2 = −**n**_j·**e**
(**e** = (**a**_j − **a**_i)/r, **n** = **d**/|**d**|):

U_ij = (1 − G1 G2) U0(r) + G1 G2 Ub(r),

evaluated with the complement 1 − G1G2 = H1 + G1 H2 (no cancellation).
It is a *molecular* pair potential (one value per pair of monomers) but a
*four-site* interaction: the force on each of the four sites is
**f**_s = −∂U_ij/∂**r**_s (Tasks 3 and 4, Eqs. 12–13). Translation invariance
gives Σ_s **f**_s = 0 per pair; rotation invariance gives zero total torque.
The site forces are tested against finite differences, the generator's
Fortran routine, its JavaScript core and the numpy reference
(`pipeline/tests/test_potential.py`, `src/rattle/potential/tests.rs`).

The bond constraint is imposed with RATTLE: positions by the exact root of
the SHAKE quadratic (one constraint per monomer), velocities by projection
with the mass-weighted corrections δ**v**_A = +μ/m_A k **d**, δ**v**_B = −μ/m_B k **d**
(μ = m_A m_B / M). The instantaneous constraint force on B (minus it on A)
follows from d²|**d**|²/dt² = 0:

**G**_B = −μ [ |**u**|² + **d**·(**f**_B/m_B − **f**_A/m_A) ] **d** / |**d**|²,  **u** = **v**_B − **v**_A.

## 2. Periodic images

The neighbour (cell + Verlet) lists run over A sites with the list radius
r_c + skin. The interaction of a pair uses the minimum image of the A–A
separation **r**_ij; each B is placed relative to its own A (**d** is never
wrapped). Every quantity that involves two monomers — the virials, the
centre-of-mass separation **X**_ij = **r**_ij + c(**d**_j − **d**_i) and the
energy-current pair terms — is computed from this one image, so the
virial and the current are consistent with the forces. With r_c = 2.5 and
the box ≥ 2(r_c + skin) (checked at start) at most one image interacts.

## 3. Pressure tensor

**Site form.** Treating the 2N sites as particles subject to interaction
and constraint forces, the virial theorem gives

P V = Σ_s m_s **v**_s ⊗ **v**_s + Σ_pairs Σ_{s∈pair} **r**_s ⊗ **f**_s + Σ_i **d**_i ⊗ **G**_iB.

The pair virial is evaluated relative to site A of the first monomer,
d_1⊗f_1B + r_ij⊗f_2A + (r_ij + d_2)⊗f_2B, which is origin independent
because the four forces sum to zero. The constraint term is required in
this form: without it the site form is wrong.

**Molecular form.** Summing the equations of motion of the two sites of a
rigid monomer removes the constraint forces (they are internal):

P V = Σ_i M **V**_i ⊗ **V**_i + Σ_pairs **X**_ij ⊗ (**f**_jA + **f**_jB).

**Relation.** With Θ = Σ_s m_s (**r**_s − **X**_i) ⊗ (**v**_s − **V**_i)
(bounded),

P V_site − P V_mol = dΘ/dt  (exactly).

For a rigid linear monomer tr Θ = M c(1−c) d/dt(|**d**|²)/2 = 0, so the two
scalar pressures are identical at every instant; the traceless parts
differ by a total time derivative of a bounded quantity and therefore have
the same Green–Kubo integral. Both forms are computed; equality of their
GK integrals is checked for every state (`stage3.py collect`), and the
identity is verified along trajectories by
`site_and_molecular_pressure_differ_by_a_time_derivative` (Rust test).

## 4. Energy current

Assign to each monomer the energy e_i = K_i + ½ Σ_j u_ij, with
K_i = ½ m_A v_A² + ½ m_B v_B² its full (translational + rotational) kinetic
energy, located at **X**_i. The power delivered to monomer *i* by pair
(ij) is P_{i←j} = **v**_iA·**f**_iA + **v**_iB·**f**_iB; the constraint forces do
no net work on a rigid body (**G**_B·(**v**_B − **v**_A) = 0 by the velocity
constraint). Then

de_i/dt = Σ_j P_{i←j} − ½ Σ_j (P_{i←j} + P_{j←i}) = ½ Σ_j (P_{i←j} − P_{j←i}),

and the energy current is the time derivative of the energy moment:

**J** = d/dt Σ_i **X**_i e_i = Σ_i e_i **V**_i + ½ Σ_{i<j} **X**_ij (P_{j←i} − P_{i←j}).

Implementation split: **J**_kin = Σ K_i **V**_i, **J**_pot = Σ ½u_i **V**_i, and
**J**_vir = the pair term. The identity **J** = d/dt Σ **X**_i e_i is verified
by central differences along trajectories with close patch encounters
(`the_energy_current_is_the_rate_of_the_energy_moment`).

*Reaction energy.* Bond formation lowers u_ij continuously through the
double well; the bonded pair carries less e_i. No energy is added or
removed when a bond forms or breaks; the "heat of reaction" is transported
only through these terms.

*Localization.* Placing e_i on site A instead of **X**_i gives
**J**_A = Σ e_i **v**_iA + ½ Σ **r**_ij (P_{j←i} − P_{i←j}). The two currents differ by
d/dt Σ e_i (**a**_i − **X**_i), a bounded quantity, so they have the same GK
integral (checked per state).

*Heat current.* There is one conserved particle species (the monomer
units; monomer/dimer identities are not conserved) and the total momentum
is zero, so the mass current vanishes identically and the heat current
equals the energy current, **J**_q = **J** (no enthalpy subtraction needed in
the barycentric frame). The total energy is conserved in NVE, so ⟨**J**⟩ = 0.

## 5. Transport coefficients

With V the volume and T the temperature (k_B = 1):

* Shear viscosity, averaging the five independent traceless components:
  η = 1/(10 V T) ∫ Σ_ab ⟨P°_ab(0) P°_ab(t)⟩ dt, Σ_ab = C_xx + C_yy + C_zz + 2(C_xy + C_xz + C_yz),
  with (PV)°= PV − tr(PV)/3 (Daivis & Evans 1994).
* Bulk viscosity: η_V = 1/(V T) ∫ ⟨δ(PV)(0) δ(PV)(t)⟩ dt, PV = tr(PV)/3. In NVE
  (E, V, N and **P** conserved) the projection onto the conserved variables
  reduces to subtracting the run mean. The composition (number of bonds)
  is *not* a conserved variable and is not projected out: its slow
  relaxation is the chemical contribution to η_V. The cross-correlations
  ⟨δN_D(0) δ(PV)(t)⟩ are accumulated to relate the slow pressure decay to
  the dimer population. The frequency-dependent η_V(ω) = 1/(VT)∫ C(t)cos ωt dt
  separates chemically equilibrated (ω τ_chem ≪ 1) and frozen (ω τ_chem ≫ 1)
  response.
* Thermal conductivity: λ = 1/(3 V T²) ∫ ⟨**J**(0)·**J**(t)⟩ dt; the partial
  contributions λ_ab (a, b ∈ kin, pot, vir) including the cross terms add
  up to λ.
* Self-diffusion of the conserved units (centres of mass of monomer units,
  unwrapped): D = lim MSD/6t (order-n multiple-window MSD) and
  D = ⅓ ∫ VACF. The tagged-unit D is the physical long-time coefficient.
  Conditional mobilities are accumulated separately: the VACF of units
  that start free (or bonded), both over all subsequent times and
  restricted to units still in their initial state (persistent), with the
  persistence (survival) counts, so that a "monomer" or "dimer" mobility is
  never estimated from the survivor-biased subset without its survival
  weight.

Einstein–Helfand: the engine stores the running time integral G(t) of
every correlator channel (trapezoid at the current sampling interval) in
`currents.bin`. For a channel with GK integrand C(s),

⟨(G(t) − G(0))²⟩ / (2t) = ∫_0^t (1 − s/t) C(s) ds,

which `stage3.py` compares, at the same t, with the same weighted integral
of the multiple-tau correlation: two independent code paths (correlator vs
stored moments) that must agree.

## 6. Statistics

* Multiple-tau correlators (p = 32, m = 4) on 30 channels (all pressure
  components of both forms, dPV of both forms, J, J_kin, J_pot, J_vir, J_A,
  δN_D) accumulate during the run and are checkpointed with the state, so
  restarts neither duplicate nor drop samples.
* Window selection (`transport.select_window`) uses the replica standard
  error of the mean correlation: the cutoff is the first lag where the
  correlation is zero within 2.5 SE *and* the running integral stays within
  2 SE over [t_c, 3t_c]; otherwise the coefficient is *unresolved*. The
  full running integral, the window and a t^{−3/2} long-time-tail estimate
  are stored for inspection.
* Every coefficient is reported with its replica 95 % t interval, the
  window, the production duration per replica and the replica count.

## 7. What is validated where

| Item | Where | Status |
|---|---|---|
| site forces = −∇U (FD), invariances, Task 3/4 values | Rust `potential::tests`, pytest | local, passing |
| four implementations agree (numpy/JS/Fortran/Rust) | `pipeline/tests/test_potential.py` | local, passing |
| RATTLE: constraints, energy order, reversibility, momenta | Rust `rattle::tests` | local, passing |
| J = d/dt Σ X e; P_site − P_mol = dΘ/dt | Rust `rattle::tests` | local, passing |
| GK pipeline vs dilute LJ (Chapman–Enskog, same cutoff) | `stage3.py prepare-validation` (LJ point particles) | see `pipeline/README.md` |
| GK vs Helfand, mol vs site, J vs J_A, isotropy | `stage3.py collect` per state | per run |
