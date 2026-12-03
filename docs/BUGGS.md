# Scientific and Algorithmic Issues (`BUGGS.md`)

This document records the open scientific and statistical-mechanical issues that require manual scientific review or design decisions before changing the physics or output conventions.

## Summary Table (Ranked by Severity)

| ID | Severity | Subsystem & Location | Summary |
|---|---|---|---|
| **2.1** | **Medium** | Widom Chemical Potential in `NPT` & `Gibbs`<br>`src/sampling/widom.rs:13-21, 59-103` | Uses the Brick-CFCMC factored estimator $\mu_{\text{id}} = k_\text{B}T\ln\langle N_s/V\rangle$, $\mu_{\text{ex}} = -k_\text{B}T\ln\langle e^{-\beta\Delta U^+}\rangle$, which omits the ensemble covariance between volume $V$, particle count $N_s$, and insertion factor $e^{-\beta\Delta U^+}$. |
| **2.2** | **Medium** | `HybridMC` Center-of-Mass Momentum Projection<br>`src/moves/hybrid_mc.rs:102`<br>`src/simulation/init.rs:142-165` | `hybrid_mc` initializes trial velocities via `init_velocity_box`, which subtracts the box center-of-mass velocity $\mathbf{v}_{\text{COM}}$ and restricts HMC displacements to the $(3N-3)$-dimensional zero-momentum hyperplane $\sum_i m_i \Delta\mathbf{r}_i = \mathbf{0}$. |
| **2.3** | **Medium** | Checkpoint Rollback vs. Streaming Outputs on Cycle Failure<br>`src/simulation/mod.rs:748-819, 944-975` | When a cycle panics mid-stage, `checkpoint.restore()` rewinds `final_state` to the last trajectory checkpoint cycle, while `samples`, `BlockAverages`, and `stage_samplers` retain samples recorded between the checkpoint and the failed cycle. |
| **2.4** | **Low-Medium** | Mixture Radial Distribution Function $g(r)$<br>`src/sampling/radial.rs:72-99` | `Radial` and `RadialLong` accumulate a single number-weighted total $g(r)$ across all pairs rather than species-resolved partial $g_{\alpha\beta}(r)$ tables. |

---

## 2. Scientific & Statistical-Mechanical Issues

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
