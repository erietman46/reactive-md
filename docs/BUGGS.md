# Scientific, Algorithmic, and Kick Implementation Issues (`BUGGS.md`)

This document records the open scientific, statistical-mechanical, and Kick-specific implementation issues that require manual scientific review or design decisions before changing the physics or output conventions.

## Summary Table (Ranked by Severity)

| ID | Severity | Subsystem & Location | Summary |
|---|---|---|---|
| **1.2** | **High** | Kick `StableStates` Dimer Lifetime & Commitment<br>`src/sampling/kick/mod.rs:207-215`<br>`src/sampling/kick/lifetime.rs:81-90`<br>`src/sampling/kick/diffusion.rs:82` | Third-body buffer overlaps make the `NEITHER` transition zone asymmetric between separating partners $(i, p)$. `lifetime.rs` checks only `since[i] <= t0` (ignoring `since[p] <= t0`), and `kick/mod.rs` leaves `committed[i] == p` stale when $p$ commits to `MONOMER` while $i$ is buffered in `NEITHER`, missing re-bonding transitions. |
| **1.3** | **Medium-High** | Kick + Reverse NEMD (`MullerPlathe` / `MullerPlatheThermal`)<br>`src/sampling/nemd/muller_plathe.rs:204-235` | `curvature_change` computes the Velocity-Verlet shadow-energy jump $\Delta H_{\text{swap}} = \frac{\Delta t^2}{24}\Delta Q$ from the two-body pair Hessian only, omitting the Hessian of the three-body Kick coordination penalty $E_c = \lambda \sum_k [P(n_k) - P(0)]$. |
| **2.1** | **Medium** | Widom Chemical Potential in `NPT` & `Gibbs`<br>`src/sampling/widom.rs:13-21, 59-103` | Uses the Brick-CFCMC factored estimator $\mu_{\text{id}} = k_\text{B}T\ln\langle N_s/V\rangle$, $\mu_{\text{ex}} = -k_\text{B}T\ln\langle e^{-\beta\Delta U^+}\rangle$, which omits the ensemble covariance between volume $V$, particle count $N_s$, and insertion factor $e^{-\beta\Delta U^+}$. |
| **2.2** | **Medium** | `HybridMC` Center-of-Mass Momentum Projection<br>`src/moves/hybrid_mc.rs:102`<br>`src/simulation/init.rs:142-165` | `hybrid_mc` initializes trial velocities via `init_velocity_box`, which subtracts the box center-of-mass velocity $\mathbf{v}_{\text{COM}}$ and restricts HMC displacements to the $(3N-3)$-dimensional zero-momentum hyperplane $\sum_i m_i \Delta\mathbf{r}_i = \mathbf{0}$. |
| **2.3** | **Medium** | Checkpoint Rollback vs. Streaming Outputs on Cycle Failure<br>`src/simulation/mod.rs:748-819, 944-975` | When a cycle panics mid-stage, `checkpoint.restore()` rewinds `final_state` to the last trajectory checkpoint cycle, while `samples`, `BlockAverages`, and `stage_samplers` retain samples recorded between the checkpoint and the failed cycle. |
| **1.4** | **Low-Medium** | Kick Coordination Virial `vcoord` in Monte Carlo<br>`src/coordination/mod.rs`<br>`src/simulation/mod.rs:777, 868` | In MC runs, `sys.etotal` and per-particle coordination counts are maintained incrementally on every accepted trial, whereas `sys.vcoord` is refreshed lazily only on observed cycles (`refresh_coordination_virials`) and at stage close. |
| **2.4** | **Low-Medium** | Mixture Radial Distribution Function $g(r)$<br>`src/sampling/radial.rs:72-99` | `Radial` and `RadialLong` accumulate a single number-weighted total $g(r)$ across all pairs rather than species-resolved partial $g_{\alpha\beta}(r)$ tables. |

---

## 1. Kick Implementation & Sampling Issues

### 1.1 How the `Kick` Potential and Coordination Penalty Work in Code

A `Kick` fluid (`KickMorse`, `KickWF`, `KickQuintic`) is a single-component reactive model with total potential energy

$$U(\mathbf{r}^N) = \sum_{i < j} u_{\text{pair}}(r_{ij}) + E_c(\mathbf{r}^N), \qquad E_c(\mathbf{r}^N) = \lambda \sum_{i=1}^N \bigl[P(n_i) - P(0)\bigr], \qquad n_i = \sum_{j \neq i} S(r_{ij})$$

1. **Two-body pair potential (`src/potentials/kick.rs`):**
   - `KickMorse` and `KickWF` splice a short-range covalent bond well (Morse or Wang–Frenkel around $r_b$, depth $\epsilon_b$) to a long-range Wang–Frenkel dispersion well (minimum at $r_f$, depth $\epsilon$, cutoff $r_c$) over an activation barrier at $(r_h, E_h)$ using two $C^2$ quintic Hermite polynomial segments in $r$ on $[r_b, r_h]$ and $[r_h, r_f]$.
   - `KickQuintic` uses a repulsive core $u_{\text{core}}(r) = -\epsilon_b + C_{12}(r^{-2} - r_b^{-2})^2 r^{-8}$ for $r \le r_b$ and two $C^2$ quintic Hermite segments in $s = r^2$ on $[r_b^2, r_h^2]$ and $[r_h^2, r_f^2]$. Because $u$, $\mathrm{d}u/\mathrm{d}(r^2)$, and the Wang–Frenkel tail ($\mu = \nu = 1$) depend only on $r^2$, `KickQuintic` coupled with `SwitchVariable: R2` evaluates both energies and forces without any `sqrt` inside the pair loops.

2. **Three-body coordination switch and gate (`src/coordination/mod.rs`):**
   - Each pair within `SwitchCutoff` ($r_{cs} = r_0 + d$) contributes a smooth $C^2$ switch $S(r_{ij}) \in [0, 1]$ (`SwitchVariable::R` or `SwitchVariable::R2`), equal to $1$ for $r_{ij} \le r_0$ (`SwitchOnset`) and $0$ for $r_{ij} \ge r_{cs}$.
   - Each particle's coordination number $n_i = \sum_{j \neq i} S(r_{ij})$ feeds a penalty gate $P(n_i)$ (`Tanh`, `Smoothstep`, or `CubicHinge`) that is flat ($P(n) \approx P(0), P'(n) \approx 0$) for $n \le 1$ (so monomers and isolated dimers experience zero three-body penalty) and rises with unit slope ($P'(n) = 1$) above the gate window $1 + \delta$, penalizing trimers and higher clusters by $\lambda$ per excess bond.
   - A dedicated short-range Verlet list and cell grid (`System::verlet_coord`, cutoff $r_{cs}$) are maintained alongside the full pair list (`System::verlet`, cutoff $r_c$) so coordination walks only visit neighbors within $r_{cs}$.

3. **How MC vs. MD maintain Kick state:**
   - **Monte Carlo (`src/coordination/mod.rs`, `docs/kick/coordination.md`):** Every particle stores `(cn_old, cn_new)` in `ParticleStore::coordination`. Each trial move (`translation`, `regrow`, `gibbs_swap`) walks `verlet_coord` around the moved particle, updates the trial coordination numbers `cn_new` of affected neighbors (pushing their indices into `System::coord_touched`), and returns $\Delta E_c$ for the Metropolis acceptance test; `coordination_finish(accepted)` then either commits `cn_old = cn_new` or reverts `cn_new = cn_old` over `coord_touched`. Isotropic volume trials (`volume_change`, `gibbs_volume_change`) recount $n_i$ at the scaled box edge and copy `cn_trial` into the store on acceptance.
   - **Molecular Dynamics (`System::coordination_forces` in `src/coordination/mod.rs:206-254`):** During `System::compute_forces`, the first pair pass accumulates two-body forces, energy, and virial. Then `coordination_forces` runs two passes over the half-list `verlet_coord`:
     1. Pass 1 zeros and accumulates $n_i = \sum_{j \neq i} S(r_{ij})$ for all particles and adds $E_c = \lambda \sum_i [P(n_i) - P(0)]$ to `sys.etotal`.
     2. Pass 2 evaluates $P'(n_i)$ for every particle, then walks each pair $(i, j)$ within $r_{cs}$ to add the three-body force
        $$\mathbf{F}_{ij}^{(c)} = -\lambda \bigl[P'(n_i) + P'(n_j)\bigr] \frac{1}{r_{ij}}\frac{\mathrm{d}S(r_{ij})}{\mathrm{d}r_{ij}} \mathbf{r}_{ij}$$
        and accumulates the exact coordination virial $W_c = -\lambda \sum_{i<j} [P'(n_i) + P'(n_j)] r_{ij} S'(r_{ij})$ into `sys.vcoord`.

---

### 1.2 [High] `StableStates` Dimer Lifetime and Partner Commitment Asymmetry

- **Locations:**
  - `src/sampling/kick/states.rs:78-174` (`classify`)
  - `src/sampling/kick/mod.rs:207-215` (`KickStates::sample`)
  - `src/sampling/kick/lifetime.rs:81-90` (`lifetime::accumulate`)
  - `src/sampling/kick/diffusion.rs:75-86` (`diffusion::accumulate`)

- **How `StableStates` is currently implemented:**
  1. On each sampled step, `states::classify` (`src/sampling/kick/states.rs:124-137`) classifies particle $i$ for `KickMethod::StableStates`:
     - Mutual nearest neighbors $(i, j)$ with $r_{ij} < r_{\text{dimer}}$ (`DimerCutoff`) receive `labels[i] = j` and `labels[j] = i`.
     - Otherwise, if particle $i$'s nearest neighbor is at distance $r_{\min}(i) \ge r_{\text{monomer}}$ (`MonomerCutoff`), it receives `labels[i] = MONOMER`.
     - Otherwise ($r_{\text{dimer}} \le r_{\min}(i) < r_{\text{monomer}}$, or $r_{\min}(i) < r_{\text{dimer}}$ when the nearest neighbor is bonded to an even closer third particle), it receives `labels[i] = NEITHER`.
  2. In `KickStates::sample` (`src/sampling/kick/mod.rs:207-215`), each particle's committed label and residence timestamp are updated independently:
     ```rust
     for (k, &m) in d.methods.iter().enumerate() {
         if m == KickMethod::StableStates {
             for i in 0..n {
                 let l = d.now.labels[k][i];
                 if l != NEITHER && l != d.committed[k][i] {
                     d.committed[k][i] = l;
                     d.now.since[k][i] = d.step;
                 }
             }
             d.now.labels[k].clone_from(&d.committed[k]);
         }
     }
     ```
  3. In `lifetime::accumulate` (`src/sampling/kick/lifetime.rs:81-90`), continuous dimer survival at lag $t = s - s_0$ is accumulated as:
     ```rust
     KickMethod::StableStates => {
         for i in 0..n {
             let p = origin.labels[k][i];
             if p < n && i < p {
                 n0 += 1;
                 c_cont += u64::from(now.since[k][i] <= t0);
                 c_int += u64::from(now.labels[k][i] == p);
             }
         }
     }
     ```
     Compare this with `diffusion::accumulate` (`src/sampling/kick/diffusion.rs:81-82`), which checks **both** partners:
     ```rust
     KickMethod::StableStates => {
         now.since[k][i] <= t0 && now.since[k][p] <= t0
     }
     ```

- **The two bugs caused by third-body buffer overlaps:**
  In a two-particle vacuum, $r_{\min}(i) = r_{\min}(p) = r_{ip}$, so $i$ and $p$ always enter and leave `NEITHER` on the exact same step. In a many-particle fluid, however, a third particle $q$ can lie in the transition shell of $i$ ($r_{\text{dimer}} \le r_{iq} < r_{\text{monomer}}$) while dimer $(i, p)$ dissociates ($r_{ip} \ge r_{\text{monomer}}$):
  1. **Bug A (`lifetime.rs` counts a dissociated dimer as still intact):**
     When $r_{ip} \ge r_{\text{monomer}}$, particle $p$ has no neighbor within $r_{\text{monomer}}$, so `d.now.labels[k][p] == MONOMER`; $p$ commits to `MONOMER` and sets `since[k][p] = step > t0`. Meanwhile, particle $i$ has $r_{\text{dimer}} \le r_{iq} < r_{\text{monomer}}$, so `d.now.labels[k][i] == NEITHER`; `committed[k][i]` remains `p` and `since[k][i]` remains $\le t_0$.
     - If $i < p$, `lifetime.rs` checks only `now.since[k][i] <= t0` (which is still `true`!) and counts dimer $(i, p)$ as **continuously intact** at lag $t$, even though $p$ has already reached the `MONOMER` product state (or even formed a new dimer with a fourth particle $r$!).
     - Furthermore, for `c_int` (intermittent correlation), `now.labels[k][i]` was overwritten by `d.committed[k][i]` (still `p`), so `now.labels[k][i] == p` is `true` while `now.labels[k][p] == MONOMER`! Thus both `c_cont` and `c_int` depend on whether the arbitrary particle index satisfies $i < p$ or $p < i$.
  2. **Bug B (Re-bonding with the same partner while buffered in `NEITHER` fails to update `since[i]`):**
     Suppose $(i, p)$ dissociates at step $s_1 > t_0$ with $p$ committing to `MONOMER` (`committed[p] = MONOMER`, `since[p] = s_1`) while $i$ stays in `NEITHER` because of neighbor $q$ (`committed[i]` stays `p`, `since[i]` stays $\le t_0$). At a later step $s_2 > s_1$, $(i, p)$ re-associates ($r_{ip} < r_{\text{dimer}}$):
     - For $p$: `l = i != committed[p] (MONOMER)`, so `committed[p] = i` and `since[p] = s_2`.
     - For $i$: `l = p == committed[i] (p)`, so the condition `l != d.committed[k][i]` is **false**! `since[k][i]` is never updated to $s_2$, remaining at its pre-dissociation value $\le t_0$.
     - If $p$ had instead been the one buffered in `NEITHER` at $s_1$ while $i$ committed to `MONOMER` and then another neighbor buffered $i$ while $p$ re-bonded, or for origins $t_0 \in [s_1, s_2]$, `since[i]` carries a stale timestamp across a full bond-breaking and re-forming cycle.

- **Options to check manually:**
  - **Option 1 (Pair-symmetric commitment):** A dimer commitment `committed[k][i] == p` ($p < n$) represents a **pair** state $\{i, p\}$. Whenever either partner commits to `MONOMER` or to a different partner $r$ (so `committed[k][p] != i`), the dimer $(i, p)$ has reached an absorbing product state as a pair; if the other partner is currently in `NEITHER`, its commitment to the broken pair should also be cleared (or transitioned so re-bonding at $s_2$ always records `since = s_2`), and `lifetime.rs` should check `now.since[k][i] <= t0 && now.since[k][p] <= t0 && now.labels[k][p] == i`.
  - **Option 2 (Keep single-particle commitment in `kick/mod.rs`, check both partners in `lifetime.rs`):** In `lifetime.rs:83`, require `now.since[k][i] <= t0 && now.since[k][p] <= t0` for `c_cont` and `now.labels[k][i] == p && now.labels[k][p] == i` for `c_int`, and in `kick/mod.rs:211` also update `since[k][i] = d.step` when `l < n && d.committed[k][l] != i` (so re-bonding after the partner left always resets `since`).

---

### 1.3 [Medium-High] Müller-Plathe Reverse NEMD Ignores the `Kick` Coordination Penalty in `curvature_change`

- **Locations:**
  - `src/sampling/nemd/muller_plathe.rs:19-40, 204-235` (`curvature_change`)
  - `src/potentials/mod.rs:220-258` (`PairKernel::hessian`)
  - `src/coordination/mod.rs:206-254` (`System::coordination_forces`)
  - `src/simulation/mod.rs:506-525` (`Dynamics::check`)

- **Problem:**
  For Velocity-Verlet integration, a Müller-Plathe velocity swap (either `MullerPlathe` momentum exchange or `MullerPlatheThermal` kinetic-energy exchange) between particles $i$ and $j$ conserves the exact Hamiltonian $H = K + U$, but jumps the second-order shadow Hamiltonian

  $$\tilde{H} = H + \frac{\Delta t^2}{24}\left(\sum_{a < b} \mathbf{v}_{ab} \cdot \nabla_{\mathbf{r}_{ab}}^2 U \cdot \mathbf{v}_{ab} - \frac{1}{2}\sum_a \frac{|\mathbf{F}_a|^2}{m_a}\right) + \mathcal{O}(\Delta t^4)$$

  by $\Delta H_{\text{swap}} = \frac{\Delta t^2}{24} \Delta Q$, because the velocities $\mathbf{v}_i, \mathbf{v}_j$ change while all positions and forces remain fixed.
  In `src/sampling/nemd/muller_plathe.rs:204-235`, `curvature_change` computes $\Delta Q$ using **only** the two-body pair Hessian `kernel.hessian(r2, dr)`:
  ```rust
  let w = sys.pair_kernels[species_a * ncomp + species_b].hessian(r2, dr);
  q += quad(w, dv_new) - quad(w, dv_old);
  ```
  When the force field is a `Kick` potential (`KickMorse`, `KickWF`, `KickQuintic`), `PairKernel::Kick` (`src/potentials/mod.rs:236`) returns only the two-body bond+barrier+dispersion Hessian $\nabla^2 u_{\text{pair}}(r_{ab})$ and completely omits the Hessian of the many-body coordination penalty $E_c = \lambda \sum_k [P(n_k) - P(0)]$:

  $$\frac{\partial^2 E_c}{\partial \mathbf{r}_a \partial \mathbf{r}_b} = \sum_k \lambda P''(n_k) \nabla_{\mathbf{r}_a} n_k \otimes \nabla_{\mathbf{r}_b} n_k + \sum_k \lambda P'(n_k) \frac{\partial^2 n_k}{\partial \mathbf{r}_a \partial \mathbf{r}_b}$$

  Because $n_k = \sum_{m \neq k} S(r_{km})$, this adds:
  1. A two-body coordination-hessian term on every pair $(a, b)$ within $r_{cs}$:
     $$\mathbf{W}_{ab}^{(c,1)} = \lambda \bigl[P'(n_a) + P'(n_b)\bigr] \nabla_{\mathbf{r}_{ab}}^2 S(r_{ab})$$
  2. A three-body cross-pair term coupling the velocities of $a$ and $b$ whenever they share a coordination neighbor $k$ (or for $k = a, b$):
     $$\mathbf{W}_{ab}^{(c,2)} = \lambda \sum_k P''(n_k) \frac{\partial n_k}{\partial \mathbf{r}_a} \otimes \frac{\partial n_k}{\partial \mathbf{r}_b}$$

- **Impact:**
  - In a `Kick` run with `MullerPlathe` or `MullerPlatheThermal`:
    - The logged column `swap_shadow_energy_change_K_per_particle` in `nemd.production.csv` omits the coordination-penalty curvature change.
    - If `ShadowEnergyCorrection: true` is enabled, the velocity rescaling factor does not cancel the coordination part of the shadow-energy drift.
    - In `Dynamics::check` (`src/simulation/mod.rs:509-524`), the blow-up check subtracts `Nemd::swap_drift()` from the conserved energy drift, which will be inaccurate by the unlogged coordination shadow-energy change.

- **Options to check manually:**
  - **Option 1:** Implement the coordination Hessian terms $\mathbf{W}^{(c,1)}$ and $\mathbf{W}^{(c,2)}$ inside `curvature_change` when `sys.coordination.is_some()`.
  - **Option 2:** If `ShadowEnergyCorrection` is only intended for two-body potentials, reject `ShadowEnergyCorrection: true` with `Kick` potentials during input validation (`src/input/mod.rs`).

---

### 1.4 [Low-Medium] Lazy Coordination Virial `vcoord` Between Observed MC Cycles

- **Locations:**
  - `src/system/mod.rs:106, 172-174` (`System::vcoord`, `System::virial`)
  - `src/simulation/mod.rs:777, 868` (`Ensemble::refresh_coordination_virials`)
  - `src/moves/hybrid_mc.rs:84-115`

- **How it works:**
  In Monte Carlo runs with a `Kick` potential, accepted moves (`translation`, `regrow`, `volume_change`, `gibbs_volume_change`, `gibbs_swap`) update `sys.etotal` and the per-particle coordination counts `cn_old`/`cn_new` incrementally on every move, because Metropolis acceptance depends only on $\Delta U = \Delta U_{\text{pair}} + \Delta E_c$. The coordination virial `sys.vcoord` is **not** updated per trial move; instead, `Ensemble::refresh_coordination_virials()` recomputes `sys.vcoord` once at the end of each `observed` cycle (`src/simulation/mod.rs:777`) and when closing the run (`src/simulation/mod.rs:868`), and `hybrid_mc` refreshes it via `compute_forces()`.
- **Note for future extensions:**
  Every current sampler (`Averages`, `samples.production.csv`, `BlockAverages`, `Final State`, `Energy Check`) runs only on `observed` cycles or at stage close, so all reported virials and pressures are exact. However, if any future MC move (such as a virial-biased move) or non-observed callback calls `sys.virial()` or `sys.pressure()` mid-cycle, `sys.vcoord` will hold the value from the last observed cycle unless `sys.coordination_virial()` is called first.

---

## 2. Other High/Medium Scientific & Statistical-Mechanical Issues

### 2.1 [Medium] Widom Chemical Potential Covariance in `NPT` and `Gibbs` Ensembles

- **Locations:**
  - `src/sampling/widom.rs:13-21, 59-103`
  - `docs/input-reference.md` (the `Widom` paragraph under Sampling)

- **Current implementation:**
  `Widom` uses the Brick-CFCMC convention in all ensembles (`NVT`, `NPT`, and `Gibbs`):

  $$\mu_{s,\text{ideal}} = k_\text{B}T \ln\left\langle \frac{N_s}{V}\right\rangle, \qquad \mu_{s,\text{excess}} = -k_\text{B}T \ln\left\langle e^{-\beta \Delta U^+}\right\rangle, \qquad \mu_s = \mu_{s,\text{ideal}} + \mu_{s,\text{excess}}$$

- **Statistical-mechanical comparison:**
  - In the **canonical (`NVT`)** ensemble, $N_s$ and $V$ are constant, so the exact Widom identity is $\mu_s = k_\text{B}T \ln\frac{N_s + 1}{V} - k_\text{B}T \ln\langle e^{-\beta\Delta U^+}\rangle$, which differs from the Brick split only by the deterministic finite-size shift $k_\text{B}T \ln\frac{N_s + 1}{N_s} \approx \frac{k_\text{B}T}{N_s}$ in the ideal term.
  - In the **isothermal-isobaric (`NPT`)** ensemble ($V$ fluctuates, $N_s$ constant), the exact chemical potential and excess chemical potential (Frenkel & Smit, *Understanding Molecular Simulation*, Sec. 7.2.1, Eq. 7.2.5) are:

    $$\mu_s = -k_\text{B}T \ln\left\langle \frac{V}{N_s + 1} e^{-\beta \Delta U^+}\right\rangle, \qquad \mu_{s,\text{ex}}^{\text{NPT}} = -k_\text{B}T \ln \frac{\langle V e^{-\beta \Delta U^+}\rangle}{\langle V\rangle}$$

  - In the **Gibbs (`Gibbs`)** ensemble (both $V$ and $N_s$ fluctuate in each box), the exact total chemical potential in box $b$ (Frenkel & Smit, Sec. 8.3, Eq. 8.3.1) is:

    $$\mu_{s,b} = -k_\text{B}T \ln\left\langle \frac{V_b}{N_{s,b} + 1} e^{-\beta \Delta U_b^+}\right\rangle$$

  Because steric overlaps are much less probable when a box fluctuates to a larger instantaneous volume $V$ or lower instantaneous particle count $N_s$, the random variables $\frac{V}{N_s + 1}$ and $e^{-\beta \Delta U^+}$ are positively correlated ($\text{Cov}(\frac{V}{N_s+1}, e^{-\beta \Delta U^+}) > 0$). Factoring the expectation of the product into $\langle e^{-\beta\Delta U^+}\rangle / \langle N_s/V\rangle$ omits the covariance term:

  $$\ln\left\langle \frac{V}{N_s + 1} e^{-\beta \Delta U^+}\right\rangle \neq \ln\left\langle \frac{V}{N_s + 1}\right\rangle + \ln\left\langle e^{-\beta \Delta U^+}\right\rangle$$

  This covariance bias is small in large, stiff liquid boxes far from criticality, but becomes significant in small or highly compressible `NPT` boxes and in `Gibbs` boxes near the critical point or with small vapor particle counts.

---

### 2.2 [Medium] `HybridMC` Center-of-Mass Momentum Projection

- **Locations:**
  - `src/moves/hybrid_mc.rs:102`
  - `src/simulation/init.rs:142-165` (`Ensemble::init_velocity_box`)

- **Issue:**
  At the start of each `HybridMC` trial trajectory, `Ensemble::hybrid_mc` calls `self.init_velocity_box(isys)`. That method draws independent Maxwell–Boltzmann velocities $\mathbf{v}_i \sim \mathcal{N}(\mathbf{0}, \frac{k_\text{B}T}{m_i}\mathbf{I})$ and then subtracts the box center-of-mass velocity $\mathbf{v}_{\text{COM}} = \frac{\sum_i m_i \mathbf{v}_i}{\sum_i m_i}$ from every particle.
  - Because internal pair and three-body forces sum to zero ($\sum_i \mathbf{F}_i = \mathbf{0}$), the zero-momentum condition $\sum_i m_i \mathbf{v}_i(t) = \mathbf{0}$ is preserved throughout the Velocity-Verlet trajectory, and the quadratic form $\frac{1}{2}\sum_i m_i |\mathbf{v}_i|^2$ remains an exact Gaussian on the $(3N-3)$-dimensional zero-momentum subspace, so detailed balance within fixed-COM configurations holds.
  - However, projecting out $\mathbf{v}_{\text{COM}}$ means a pure `HybridMC` run (`Translation: null`, `Regrow: null`) **never displaces the center of mass of the box** ($\sum_i m_i \Delta\mathbf{r}_i = \mathbf{0}$). While potential energy is translationally invariant in periodic boundary conditions, single-particle displacements in lab coordinates acquire a $-\frac{1}{N}$ correlation across particles unless `Translation` or `Regrow` moves are also active, or unless `HybridMC` draws unprojected $3N$-DOF Maxwell–Boltzmann velocities.

---

### 2.3 [Medium] Checkpoint Rollback vs. Streaming Outputs on Mid-Stage Failure

- **Locations:**
  - `src/simulation/mod.rs:603-647` (`Checkpoint`)
  - `src/simulation/mod.rs:748-819` (`Cycles::cycle`)
  - `src/simulation/mod.rs:944-975` (`run` loop and `catch_unwind`)

- **Issue:**
  During a run with `Output.Trajectory` enabled (default `Frequency: 100`), `Cycles::cycle` returns `true` (updating the in-memory `Checkpoint`) only on cycles that write a trajectory frame (`stage_cycle.is_multiple_of(t.frequency)`). Meanwhile:
  - `stage_samplers.sample(ens, stage_cycle)` (default `Averages.Frequency: 1`),
  - `self.output.row(samples_path, ...)` (default `ProductionSamples.Frequency: 1`, which streams directly to `samples.production.csv` and batches to `output.h5`), and
  - `self.block.add(ens)`
  all execute on every observed cycle between trajectory frames.
  If a cycle panics at cycle $c$ between trajectory frames (for example, at cycle 95 when `Trajectory.Frequency` is 100, or inside `self.output.trajectory_frame` at line 789 after `stage_samplers.sample` and `self.output.row` already ran at lines 780–784), `catch_unwind` calls `checkpoint.restore(&mut run.ens)` (`src/simulation/mod.rs:956`):
  - `final_state` and `final_state_cycle` in `output.h5` (and `coordnew.xyz`) are rolled back to the last trajectory checkpoint (e.g., cycle 0),
  - whereas `production_cycles_completed`, `samples.production.csv`, `production/samples` in `output.h5`, and `averages.production.csv` contain all data up to cycle 94 (or cycle 95 if the panic occurred inside `trajectory_frame`).

---

### 2.4 [Low-Medium] Mixture Partial Radial Distribution Functions $g_{\alpha\beta}(r)$

- **Locations:**
  - `src/sampling/radial.rs:72-99`
  - `docs/development.md` (TODO)

- **Issue:**
  In a multi-component mixture (`Components.len() > 1`), `Radial` and `RadialLong` bin all pair distances $r_{ij}$ into a single histogram `counts[bin]` regardless of species $(\alpha, \beta)$ and normalize by $\sum_t \frac{N_t(N_t - 1)}{V_t}$. This yields the number-weighted total pair distribution function $g_{\text{tot}}(r)$, rather than the partial radial distribution functions $g_{\alpha\beta}(r)$ normalized by $\frac{N_\alpha (N_\beta - \delta_{\alpha\beta})}{V}$.
