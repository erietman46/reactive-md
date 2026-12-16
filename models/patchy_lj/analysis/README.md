# The single-bond PatchyLJ before molecular dynamics

These analyses answer the December 2026 corrections:

1. the weighted form of the potential and ⟨GᵢGⱼ⟩_r;
2. the residual stiffness of the core;
3. trimer suppression;
4. a constant-K family with barriers of 1.5–10 kT.

They need neither MD nor MC. Reduced units: σ = ε = k_BT = 1 and T* = 1.
The models are the K5 family (`ShiftedForce` core) and Table 2's
W1 = −3, ΔW = 7 (`Shifted` core).

```bash
python3 scripts/patchylj_analysis.py alignment patchy:K=5,DW=6.5 patchy:K=5,DW=10 patchy:W1=-3,DW=7 --out models/patchy_lj/analysis
```

```bash
python3 scripts/patchylj_analysis.py feasibility --theta 27 30 35 40 45 55 65 --rh 0.7 0.75 0.8 0.85 0.9 --DW 1.5 3 5 5.5 6.5 7 10 --geometry 27 0.85 --geometry 35 0.85 --geometry 40 0.85 --geometry 45 0.85 --out models/patchy_lj/analysis
```

```bash
python3 scripts/patchylj_analysis.py trimers patchy:K=5,DW=7 --starts 200 --steps 3000
```

A model `solve:K=5,DW=5,theta=40,rh=0.85` is solved on that geometry by
the script itself.

| file | content |
|---|---|
| [alignment_table.md](alignment_table.md) | The orientation averages at fixed r, and the curvature quantiles with their periods |
| `alignment_<model>.csv`, [alignment.png](alignment.png) | The same averages as functions of r |
| [feasibility.md](feasibility.md) | The lowest barrier at K = 5 for each (θ_max, r_h), and the families on four geometries |
| [trimers.md](trimers.md) | Three-molecule minima and K₃ for θ_max = 27, 35, 40, 45 and 65° |

## 1. The weighted form and ⟨GᵢGⱼ⟩_r

The potential is now evaluated as

U = (1 − w) U₀ + w U_b, with w = GᵢGⱼ.

1 − w is computed as qᵢ + Gᵢqⱼ, where q = S(1 − t). This form is used in
the Rust kernel (`energy`, `pair`, the PMF), in `scripts/patchylj_model.py`
and in the generator page. It is the same function as U₀ + w(U_b − U₀):
K and ΔW of every model are unchanged, and all kernel tests pass. The
form removes the subtraction of two large numbers in the energy. The
angular forces still carry U_b − U₀.

| | r_b = 0.6 | r̄ ≈ 0.837 | 0.95 |
|---|---|---|---|
| ⟨GᵢGⱼ⟩_r | 0.999993 | 0.996–0.997 | 0.035 (ΔW 6.5), 0.003 (ΔW 10) |
| P(w = 1) | 0.9996 | 0.88–0.89 | |
| ⟨(1 − w)U₀⟩_r | 0.013 ε | 0.06–0.08 ε | |
| ⟨(1 − w)U₀''⟩_r (ε/σ²) | 5.7 | 18–24 | |
| ⟨wU_b''⟩_r (ε/σ²) | ≈ 2000 | −160 to −256 | |

**Radial stiffness.** Inside the barrier the core is suppressed. The
residual core stiffness is 0.3 % of the bond's at r_b, and about 10 % at
the barrier top, where U_b'' is negative. The radial mode is the bond:

- median curvature over the bonded state: 1800 ε/σ², a period of 180 fs
  (μ = m/2);
- 99.9 % quantile: 9200 ε/σ², 79 fs;
- 99.999 % quantile: 1.4·10⁴ ε/σ², 65 fs.

The professor is right: U₀ does not limit the radial motion.

**Angular stiffness.** The stiff mode is angular. A patch at the edge of
its 3° switch feels the curvature (U_b − U₀) ∂²w/∂θ², and U₀ − U_b is
about 1750 ε at r_b. In the bonded state (joint Boltzmann distribution
of r and both angles):

| quantile | ∂²U/∂θ² (ε/rad²) | period, I = 0.1 mσ² (sphere) | period, I = 0.25 mσ² (A/B, l = σ) |
|---|---|---|---|
| 99.9 % | 3.1·10⁵ | 6.1 fs | 9.6 fs |
| 99.999 % | 6.1·10⁵ | 4.4 fs | 6.9 fs |

These configurations are rare: 0.04 % of the bonded pairs have a patch
in the switch. They fix the time step, with dt of about 0.3–0.5 fs at
I = 0.1. This matches:

- the energy errors of the isolated dimer in `docs/molecules.md`;
- the generator page's two-site MD, where bonds break from 0.0006 τ
  (1.0 fs) at I = 0.25, whatever form of U is used.

The page's test, continuing U₀ linearly below 0.8 σ, attacks exactly
this term: it lowers U₀ − U_b where the switch acts.

## 2. Trimers

**θ_max = 27° (the model).** Trimers are impossible.

- *Minimization* (random starts, gradient descent over all 15 coordinates
  of three molecules):
  - Free minimization finds a dimer with a third molecule in LJ contact,
    −ε_b − 1.79 ε.
  - Constraining the three to one cluster (two distances below r̄, the
    Stage 1 bond criterion), the lowest energy is +21.5 ε above
    dimer + monomer. There the third molecule is pinned at r̄ by the core.
  - No local minimum shares a patch.
- *K₃ = [T]/([D][M])*: a third molecule within r̄ of a Boltzmann dimer,
  by importance sampling. K₃ = 9.0·10⁻¹² σ³, against K = 5 σ³. At ρ = 0.05
  that is one trimer per 10¹² dimers.
- *Stage 1 MC* saw no cluster of three in any run.

**Wider patches.**

| θ_max | K₃ (σ³) | best one-cluster trimer, relative to dimer + monomer |
|---|---|---|
| 35° | 7·10⁻⁹ (± 100 %) | +21 ε |
| 40° | 47 ± 21 | +21 ε (from the starts) |
| 45° | 59 ± 17 | +2.9 ε: one patch faces two partners at 0.62 and 0.76 σ |
| 65° | 84 | −11.9 ε: a triangle of three bonds |

At 40° the minimization did not find the shared-patch trimer that the
sampling finds. Single bonding breaks between 35° and 40°: two partners
at r_b inside a cone of θ_out reach each other within 1.2 sin θ_out σ.
That is 0.74 σ at 35° (a core energy of about 120 ε) and 0.82 σ at 40°
(about 30 ε).

## 3. Barriers at K = 5: what is feasible

The PMF barrier cannot be lowered at will. Its floor is the cost of
aligning two patches,

−2 ln p, with p = (1 − cos θ_max)/2

(about 5.8 kT at 27°), plus the smallest u_h − u₀ for which the outer
S-curve is monotonic (α₂ < 20). U_b meets U₀ at r₀ = 2^{1/6}σ with U₀'s
positive curvature, so u_h cannot drop below u₀ without a second hump.

Lowest ΔW at K = 5 (r_b = 0.6, Δθ = 3°, ShiftedForce; [feasibility.md](feasibility.md)):

| θ_max | r_h = 0.70 | 0.80 | 0.85 | 0.90 | trimers |
|---|---|---|---|---|---|
| 27° | 6.75 | 6.47 | **6.34** | 6.23 | none |
| 30° | 6.29 | 6.02 | 5.89 | 5.79 | none |
| 35° | 5.64 | 5.38 | 5.26 | 5.15 | none (K₃ ≈ 10⁻⁸) |
| 40° | 5.08 | 4.83 | 4.71 | (α₁ > 20) | K₃ ≈ 50 σ³ |
| 45° | 4.60 | 4.35 | 4.24 | (α₁ > 20) | K₃ ≈ 60 σ³ |
| 65° | 3.17 | 2.93 | 2.82 | (α₁ > 20) | triangles |

r_h > 0.9 fails the inner S-curve (α₁ ≥ 20); r_b < 0.6 makes α₁
larger still.

- **1.5 and 3 kT** cannot be reached at K = 5 with this functional form,
  for any patch up to 65°.
- **5 kT** needs θ_max ≈ 38–40°, where single bonding fails.
- With one bond per patch, the lowest barrier is about 5.2 kT at 35°,
  and 6.3 kT at 27° (the generator page finds the same 6.32 for the
  `Shifted` core).

**Within one geometry the family is as constant as asked.** On θ = 27°,
r_h = 0.85, from ΔW 6.5 to 10:

| property | ΔW 6.5 | ΔW 10 | change |
|---|---|---|---|
| ε_b | 9.973 | 10.011 | |
| r₁ | | | 0.6001 at both |
| ⟨R⟩_bonded | 0.6087 | 0.6070 | −0.3 % |
| sd R | 0.0244 | 0.0223 | |
| ⟨U⟩_bonded (the dissociation energy) | −9.33 ε | −9.40 ε | +0.8 % |
| P(aligned) | 0.9985 | 0.9987 | |

The 35° and 40° families behave the same (feasibility.md). Moving to
another geometry changes ε_b and ⟨U⟩_bonded (−7.5 ε at 40°), so a family
spanning 1.5–10 kT could not keep the reaction enthalpy fixed even where
it exists.

**Decision (2026-12-16): keep θ = 27°, ΔW = 6.5–10 kT**, the K5 family
of `models/patchy_lj/K5` as it is. It is single-bond (K₃ ≈ 10⁻¹¹ σ³), and
its bond length, bonded-state distribution and dissociation energy
change by less than 1 % across the barriers. The options not taken:

- θ = 35°, ΔW = 5.5–10: still single-bond, at a smaller ε_b;
- change the outer branch of U_b, e.g. join U₀ beyond r₀ so u_h can lie
  below u₀. The barrier then becomes partly energetic, and ⟨R⟩ and the
  bonded-state distribution change with it.

## 4. Cross-check with the toy-model generator page

The page (Shifted core, K fixed at ΔW = 7 for each depth) and
`scripts/patchylj_model.py` agree on every model checked, for example
D = 4, ΔW = 7:

- ε_b = 10.24442, u_h = −0.08953;
- depth 4.000000, ΔW 7.000000;
- K = 6.916203 here against 6.916204 on the page.

The page's `Patchforce` (A/B sites, l = σ) uses the same site forces as
`PatchyLj::site_forces` ([docs/molecules.md](../../../docs/molecules.md)).
