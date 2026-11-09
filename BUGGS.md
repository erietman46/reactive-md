# Audit of Monte Carlo (MC) and Molecular Dynamics (MD) Code

This document summarizes the implementation bugs, numerical/consistency errors, and conceptual mistakes in statistical mechanics and molecular dynamics found in the Rust codebase.

## Status (2026-11-04)

Every item was checked against the code (`d97574e`); each fix is its own commit with its tests.

| Item | Outcome | Commit |
|---|---|---|
| 1.1 | Fixed: the net drift measures every particle (a missed pair reproduced in a test) | `7b086cb` |
| 1.2 | Fixed: Radial and Widom ensure `list_delta()` (extra rebuilds only) | `a122cf1` |
| 1.3 | Fixed: no list when its radius passes half the shortest edge (a rebuild per accepted move; energies were exact) | `3b1c2d4` |
| 1.4 | Fixed: a rejection keeps the exact coordination virial; no velocities left after a trial | `f67306c` |
| 1.5 | Kept out of the run's Energy Check (its totals are what a run needs); checked in the test helper for molecular dynamics | `c85f8d7` |
| 2.1 | Fixed: no `1e-10` floor, acceptance `min(1, factor)` | `804359f` |
| 2.2 | Not a bug: `hybrid_drift` only sets the list radius; every walk level finds the same pairs, so the forces differ by summation order (rounding) only. No change | - |
| 2.3 | Not changed (initialisation only) | - |
| 2.4 a-c | Fixed: `mu_ideal = -kT ln <V/(N+1)>`, `mu_excess = mu - mu_ideal` (zero for an ideal gas, finite in an empty box) | `887d273` |
| 2.4 d | A component without a particle stops the run at its start | `d7f5cd4` |
| 3.1 a, c | Fixed: an observed eHEX cycle recounts the energy of the corrected positions; the closing force pass ensures the lists | `acb834c` |
| 3.1 b | **Not applicable: the code it describes does not exist** (see the note under 3.1) | - |
| 3.1 d | A source or sink slab of fewer than 2 particles stops with a clear error, at the start and at every exchange | `e59d7a9` |
| 3.2 | Explained, not changed: the slab temperature keeps the flow as LAMMPS `fix ave/chunk temp` does; it only biases the Muller-Plathe temperature profile (a diagnostic) by `m u_x^2 / (3 kB)`; NVT with NEMD is already refused | - |
| 3.3 | Explained, not changed: `(2K + W) / (3V)` is the mechanical pressure LAMMPS reports too; its `kT / V` difference to Monte Carlo is the O(1/N) difference of a momentum-conserving ensemble | - |
| 4.1 | Fixed: the final coordinate file of a molecular dynamics run carries the velocities (`output.h5` already did) | `0685fc2` |
| 4.1 (drift) | Restarted velocities keep their drift; a drift above 1e-8 of the kinetic energy is warned about on stdout | `80b1188` |
| 4.2 | A restart file without a particle stops at once; so does an input creating none | `ca4a5c8` |

`b01bc1c` made two tests independent of the random stream; `28cd202` updated the README.

---

## 1. Neighbor List, Cell Grid & Energy/Virial Consistency Bugs

### 1.1 Early return in `VerletList::note_net_drift` underestimates `displacement_max`, allowing stale neighbor lists/grids to be used
- **Locations**: `src/neighbors/maintenance.rs:223-243`, `src/moves/hybrid_mc.rs:116`
- **Bug**:
  ```rust
  for (&q, &r) in lattice.points.iter().zip(&self.rebuild_positions) {
      let d2 = fixed_distance2(q, r, lattice.spacing);
      max2 = max2.max(d2);
      if d2 > threshold2 {
          self.displacement_max = d2.sqrt();
          if !self.is_fresh() {
              return;
          }
      }
  }
  ```
  As soon as the *first* particle in index order exceeds `threshold` and triggers `!self.is_fresh()`, `note_net_drift` sets `self.displacement_max = d2.sqrt()` and returns without checking the remaining particles.
- **Impact**: `VerletList::skin_budget` (`src/neighbors/mod.rs:152-154`) and `VerletList::covers` (`src/neighbors/mod.rs:172-174`) require `self.displacement_max` to be the true maximum displacement across *all* particles (`scale * (s * radius - 2 * displacement_max) >= cutoff`). When `Ensemble::hybrid_mc` (`src/moves/hybrid_mc.rs:104-117`) rejects a trajectory, it restores the old positions and calls `sys.note_net_drift()` (`src/moves/hybrid_mc.rs:116`) *without* rebuilding. If an early particle $i$ has $d_i$ just over `threshold` while a later particle $j > i$ has a much larger displacement $d_j > d_i$, `displacement_max` is underestimated as $d_i$. A subsequent `volume_trial` (`src/moves/volume_change.rs:30-39`), `gibbs_volume_change` (`src/moves/gibbs_volume_change.rs:48-62`), `etot` (`src/energy/etot.rs:31-55`), or `coordination_virial` (`src/coordination/mod.rs:121-150`) (none of which call `ensure_neighbor_list`) queries `list.covers(scale, cutoff)` with the overestimated `skin_budget()` and can walk a stale list or cell grid that misses pairs within the cutoff.

### 1.2 `Radial::sample` and `Widom::sample` pass `translation.max_step` instead of `System::list_delta()`
- **Locations**: `src/sampling/radial.rs:77-78`, `src/sampling/widom.rs:63-64`, `src/neighbors/maintenance.rs:45-53`
- **Bug**: Both samplers call `ens.systems[b].ensure_neighbor_list(ens.systems[b].translation.max_step)` instead of using `ens.systems[b].list_delta()`.
- **Impact**:
  - When `HybridMC` is active (`hybrid_drift > translation.max_step`) or when `translation.weight == 0.0` (e.g., pure `Regrow` or pure `HybridMC`, where `list_delta()` uses `0.0` for translation), `Radial::sample` and `Widom::sample` pass a different `delta` to `VerletList::ensure` (`src/neighbors/maintenance.rs:180-198`).
  - Because `VerletList::ensure` (`src/neighbors/maintenance.rs:185-194`) rebuilds whenever `(self.radius - radius).abs() > 1e-12`, this triggers two unnecessary full neighbor-list rebuilds on every sampling cycle (one during sampling, one on the next MC move).
  - Worse, if `NeighborList.Skin` is set or the half-box cap keeps `radius` unchanged while `threshold` differs, line 190 (`self.threshold = threshold;`) silently overwrites the list's rebuild threshold with the wrong value.

### 1.3 `VerletList::policy` violates its half-box radius cap in elongated (non-cubic) boxes
- **Location**: `src/neighbors/maintenance.rs:142-150`
- **Bug**: The docstring states that the list radius $r_{\text{cut}} + 2\cdot\text{threshold} + \sqrt{3}\delta$ is capped to stay within half the shortest box edge (`0.5 * shortest`). However:
  ```rust
  let cap = ((0.5 * shortest - rcut - tmax) / 2.0).max(0.0);
  ...
  let threshold = wanted.min(cap);
  (rcut + 2.0 * threshold + tmax, threshold)
  ```
  When $0.5 L_{\min} \ge r_{\text{cut}}$ (a valid box) but $r_{\text{cut}} + \sqrt{3}\delta > 0.5 L_{\min}$, `cap` clamps `threshold` to `0.0`, returning `radius = rcut + tmax > 0.5 * shortest`.
- **Impact**: In a cubic box, `MAX_LIST_FRACTION = 0.51` accidentally masks this because $\frac{4}{3}\pi (0.5 L)^3 / L^3 = \pi/6 \approx 0.5236 > 0.51$. In an elongated rectangular box ($L_x = L_y \ll L_z$), the sphere occupies a small fraction of $L_x L_y L_z$, so the list and cell stencil are built with `radius > 0.5 * L_x` and `threshold = 0.0`.

### 1.4 `Ensemble::hybrid_mc` saves and restores a stale coordination virial `sys.vcoord` on rejection
- **Location**: `src/moves/hybrid_mc.rs:84-115`
- **Bug**: In MC runs with a `Kick` coordination penalty, `System::vcoord` (`src/system/mod.rs:106`) is not maintained incrementally by `translation`, `regrow`, `volume_change`, `gibbs_volume_change`, or `gibbs_swap`; it is only refreshed on observed cycles via `Ensemble::refresh_coordination_virials` (`src/simulation/mod.rs:597`). At the start of `hybrid_mc`:
  1. Line 84 saves `let vcoord = self.systems[isys].vcoord;` (which is stale if any other MC move was accepted since the last observed cycle).
  2. Line 92 calls `sys.compute_forces()`, which computes the *exact* `sys.vcoord` for the pre-trajectory configuration.
  3. If the HMC trial is rejected, line 112 (`sys.vcoord = vcoord;`) overwrites the exact value of the restored configuration with the stale pre-HMC value.
- Additionally, when an HMC move is *accepted*, `sys.particles` is left with non-zero MD velocities (unlike rejected moves, which call `sys.particles.zero_velocities()` at line 106).

### 1.5 `System::energy_full_scan` and `print_energy_check` do not verify the coordination virial `vcoord`
- **Locations**: `src/energy/etot.rs:20-24`, `src/simulation/report.rs:415-465`
- **Bug**: `energy_full_scan` includes `self.coordination_energy(&counts)` in the full-scan energy, but returns only the two-body pair virial `v` from `etot(1.0, WalkMode::FullScan)` without `self.coordination_virial()`. `print_energy_check` (`src/simulation/report.rs:426`) compares `s.vtotal` against `v`, completely omitting `s.vcoord` from the end-of-run drift check even though `System::virial()` (`src/system/mod.rs:172-174`) reports `self.vtotal + self.vcoord`.

---

## 2. Monte Carlo Conceptual & Statistical-Mechanical Mistakes

### 2.1 Hardcoded `1.0e-10` floor in `accept` violates detailed balance for high-barrier / rare moves
- **Location**: `src/moves/accept.rs:19-26`
- **Conceptual Error**:
  ```rust
  if factor > 1.0 {
      true
  } else if factor < 1.0e-10 {
      false
  } else {
      rng.random::<f64>() < factor
  }
  ```
  In legacy FORTRAN (`accept.f`), a cutoff on $\beta \Delta U$ was applied *before* `EXP(-\beta \Delta U)` to prevent single-precision underflow. Here, `boltzmann_factor` (`src/moves/accept.rs:33-39`) already computes `.exp()` in `f64` (which represents down to $\sim 10^{-308}$).
- **Impact**: Any trial move with $\beta \Delta E > \ln(10^{10}) \approx 23.026$ (such as single-step bond dissociation or particle deletion/regrowth out of a deep covalent `Kick` well where `BondDepth` + `BarrierHeight` exceeds $23\,k_B T$) is rejected with probability **strictly 0** ($P_{i \to j} = 0$), whereas its reverse move has `factor > 1.0` and is accepted with probability **1** ($P_{j \to i} = 1$). This breaks microscopic reversibility.

### 2.2 `System::nve_verlet_step` mutates `self.hybrid_drift` during production `hybrid_mc` trajectories, breaking strict time-reversibility
- **Locations**: `src/md/nve_verlet.rs:26-29`, `src/moves/hybrid_mc.rs:94-96`
- **Conceptual Error**: Inside `nve_verlet_step`:
  ```rust
  if self.md_skin.is_none() {
      self.hybrid_drift = self.hybrid_drift.max(step);
  }
  self.ensure_neighbor_list(self.list_delta());
  ```
  `self.hybrid_drift` is a history-dependent high-water mark that continues to mutate during production (even when `AdjustMoveSizes` is `false`) and is not rolled back when an HMC trial is rejected.
- **Impact**: When a step in an HMC trajectory encounters a velocity spike with `step > self.hybrid_drift`, `self.list_delta()` increases mid-trajectory. This changes the `(radius, threshold)` policy and triggers an immediate mid-trajectory neighbor-list rebuild (or switches walk levels if `MAX_LIST_FRACTION` is crossed), changing the pair summation order of the forces. The time-reversed trajectory starting from the final state with negated velocities starts with the already-increased `self.hybrid_drift` and does not rebuild at the symmetric step.

### 2.3 `Ensemble::init` overlap-removal MC uses a hardcoded reduced-unit $\beta = 0.5\text{ K}^{-1}$ ($T = 2\text{ K}$) and omits `coordination_trial_move`
- **Location**: `src/simulation/init.rs:98-124`
- **Conceptual Error**:
  - Line 114 accepts initial overlap-removal moves with `(-0.5 * (u_new - u_old)).exp()`. The factor `0.5` was ported directly from reduced Lennard-Jones units ($T^* = 2.0 \implies \beta^* = 0.5$ in `init.f`), whereas energies in this codebase are in **Kelvin** (e.g., Argon $\epsilon/k_B = 119.8\text{ K}$). Using $\beta = 0.5\text{ K}^{-1}$ quenches the system at a cryogenic $T = 2\text{ K}$ ($T^* \approx 0.017$) instead of `self.beta`.
  - Furthermore, the relaxation loop only computes two-body `epart_old_new` and ignores the 3-body `CoordinationPenalty` (`src/coordination/mod.rs:241`). For reactive `Kick` potentials initialized via `init_kick`, 50 cycles of quenching at $T = 2\text{ K}$ without the coordination penalty allows unpenalized trimer/cluster formation before `reset_energy()` is called.

### 2.4 `Widom` chemical potential calculation has statistical-mechanical errors and produces `±inf` / `NaN` when a species count is zero
- **Location**: `src/sampling/widom.rs:42-85`
- **Conceptual & Numerical Bugs**:
  In `Widom::sample` (`src/sampling/widom.rs:65-83`) and `Widom::table` (`src/sampling/widom.rs:42-53`):
  ```rust
  weights += sys.box_.volume() / (in_box + 1) as f64 * (-ens.beta * (u + dcoord + tail)).exp();
  ...
  let mu = -kt * (weights / insertions).ln();
  let ideal = kt * (npart / volume).ln();
  [mu, mu - ideal, ideal]
  ```
  1. **$\mathcal{O}(1/N_s)$ bias in $\mu_{\text{excess}}$ in $NVT$**: Because `weights` divides by $N_s + 1$ while `ideal` uses $N_s / V$, their difference in $NVT$ is:
     $$\mu_{\text{excess}} = -k_B T \ln\left\langle e^{-\beta \Delta U}\right\rangle + k_B T \ln\frac{N_s + 1}{N_s}$$
     This includes a spurious ideal-gas finite-size term $k_B T \ln\frac{N_s + 1}{N_s}$ inside the reported *excess* chemical potential (so even for an ideal gas with $\Delta U = 0$, `mu_excess` is non-zero).
  2. **Invalid ideal/excess separation in $NPT$ and Gibbs ensembles**: In the $NPT$ ensemble, $\mu^{\text{ex}} = -k_B T \ln\left\langle \frac{V}{\langle V \rangle} e^{-\beta \Delta U}\right\rangle$. When $V$ and/or $N_s$ fluctuate, computing `ideal` as $k_B T \ln(\langle N_s \rangle / \langle V \rangle)$ and subtracting it from $-k_B T \ln\left\langle \frac{V}{N_s+1} e^{-\beta \Delta U}\right\rangle$ does not yield the excess chemical potential $\mu^{\text{ex}}$.
  3. **`±inf` when `npart == 0` in a box**: In a Gibbs ensemble run where one box is temporarily depleted of species $s$ (`npart == 0.0`), `mu` is finite (since `in_box + 1 == 1`), but `ideal = kt * (0.0 / volume).ln()` evaluates to `-inf` and `mu_excess = mu - ideal` evaluates to `+inf`.
  4. **`NaN` when `CreateNumberOfMolecules == 0`**: If a component has 0 total molecules (`inserts == 0`), `weights / insertions` evaluates to `0.0 / 0.0 = NaN`.

---

## 3. Molecular Dynamics & NEMD Bugs

### 3.1 eHEX (`ehex::exchange` and `Nemd::step`) leaves `sys.etotal` and `sys.vtotal` stale during sampling, duplicates force evaluations, and divides by zero for 1-particle slabs
- **Locations**: `src/sampling/nemd/ehex.rs:45-80`, `src/sampling/nemd/mod.rs:140-168`, `src/simulation/mod.rs:367-382`
- **Bugs**:
  1. **Stale `etotal` and `vtotal` at the end of every cycle**: In `Dynamics::cycle` (`src/simulation/mod.rs:367-382`), `nemd.step` runs *after* `nve_verlet_step`. When `ehex::exchange` (`src/sampling/nemd/ehex.rs:73-79`) executes on the final step of a cycle, it shifts particle positions by $-\Delta t_{\text{ex}}^3 \boldsymbol{\epsilon}_i$ and rescales velocities, setting `self.pending_forces = true` without updating `sys.etotal`, `sys.vtotal`, or `sys.vcoord`. Immediately afterward in `Cycles::cycle` (`src/simulation/mod.rs:590-615`), the energy-conservation check `dynamics.check`, `Averages::sample`, and `samples.production.csv` read `sys.etotal` and `sys.vtotal` from *before* the eHEX coordinate shift combined with `sys.kinetic_energy()` from *after* the eHEX velocity scaling. (The whole purpose of the eHEX position shift $-\Delta t_{\text{ex}}^3 \boldsymbol{\epsilon}_i$ in Wirnsberger et al. is that its potential energy change $\Delta U$ cancels the $\mathcal{O}(\Delta t^3)$ truncation error in total energy; leaving `sys.etotal` unrefreshed omits $\Delta U$ from every sampled energy and pressure during the run.)
  2. **Redundant $O(N)$ force evaluation on every subsequent eHEX step**: In `Nemd::step` (`src/sampling/nemd/mod.rs:145-147`):
     ```rust
     if self.pending_forces {
         sys.compute_forces();
     }
     ```
     Because `self.pending_forces` is never cleared when `nve_verlet_step` calls `sys.compute_forces()`, on every eHEX step after the first, `nemd.step` calls `sys.compute_forces()` a *second* time right after `nve_verlet_step` already computed the forces at the exact same positions.

     > **Note (2026-11-04): not applicable, nothing to remove.** No `pending_forces` exists: `git log --all -S pending_forces` finds only the commit that added this file, and no source tree on hal holds it. `Nemd::step` never computes forces (eHEX scales the velocities and moves the positions by `-dt^3 eps`); the only force passes of a molecular dynamics run are one per step in `nve_verlet_step`, one at the start (`Dynamics::new`) and one at the end (`Nemd::finish`). The correction is absorbed by the next step's pass, as LAMMPS `fix ehex` does. The line numbers of 3.1 do not match the code either (`Dynamics::cycle` is at `simulation/mod.rs:315-324`, not 367-382), unlike those of 1.1: this item describes code that was never committed. The c109 timings on hal agree: eHEX costs 1-3% over Muller-Plathe per step, not the 2x of a second force pass.
     >
     > **Note (2026-11-09): the cost of the 3.1 a fix.** The 1-3% above held for runs that observe few cycles. The recount of `acb834c` (3.1 a) is a second pair pass on every observed cycle, and the averages sampler makes every cycle observed by default (`Sampling.Averages.Frequency` 1): in the 10 ns LJ runs on hal (`runs/NEMD_10ns`, 8000 atoms, c109) eHEX took 64-70% longer per step than Muller-Plathe. With the averages every 10000 steps (`runs/NEMD_10ns_sampling`) the difference is 4-6%. The README (NEMD notes) says to sample the averages as rarely as the output needs.
  3. **Missing `ensure_neighbor_list` before `compute_forces()`**: `ehex::exchange` calls `sys.note_accepted_move(i)` (line 78), which increments `displacement_max`. Neither `Nemd::step` (line 146) nor `Nemd::finish` (line 165) calls `sys.ensure_neighbor_list(sys.list_delta())` before calling `sys.compute_forces()`.
  4. **Single-particle slab division by zero**: `ehex::exchange` (`src/sampling/nemd/ehex.rs:45-58`) only asserts `mass > 0.0` (which passes when `members.len() == 1`). For a slab containing 1 particle, `vcm` equals the particle's velocity, so `kinetic_rel = kinetic - 0.5 * mass * norm2(vcm)` is `0.0` (or $\sim \pm 10^{-19}$ rounding noise), causing `escale = 1.0 + rate * dt / kinetic_rel` and `eps` (which divides by `kinetic_rel * kinetic_rel`) to divide by zero or explode. A slab needs at least 2 particles ($3N_{\text{slab}} - 3 > 0$) to thermostat relative to its center of mass.

### 3.2 `Nemd::profile` and `System::svr_step` do not subtract the macroscopic streaming velocity in Müller-Plathe shear flow
- **Locations**: `src/sampling/nemd/mod.rs:194-197`, `src/md/nvt_svr.rs:39-55`, `src/md/kinetic.rs:42-51`
- **Conceptual Error**:
  - In `Nemd::profile` (`src/sampling/nemd/mod.rs:196`), slab temperature is computed from the unshifted lab-frame kinetic energy:
    ```rust
    let temperature = 2.0 * self.kinetic[s] / (3.0 * self.count[s]);
    ```
    In Müller-Plathe shear viscosity runs, each slab has a non-zero streaming velocity $u_x(z_s)$. Including the convective kinetic energy $\frac{1}{2} m_i u_x(z_s)^2$ in the temperature definition (rather than computing peculiar velocities $\mathbf{v}_i - \mathbf{u}(z_s)$ with $3N_{\text{slab}} - 3$ DOFs) produces an artificial parabolic/W-shaped temperature profile across the box.
  - Furthermore, `SimulationInput::validate` (`src/input/mod.rs:748-775`) permits combining `ThermostatTimeConstant` (NVT SVR thermostat) with `MullerPlathe`. In that combination, `System::svr_step` (`src/md/nvt_svr.rs:39-55`) includes the macroscopic shear-flow kinetic energy in `self.kinetic_energy()` and scales all lab-frame velocities by $\alpha$, which both damps the shear velocity profile and thermostats the wrong temperature.

### 3.3 `System::md_pressure` has a $(N-1)/N$ finite-size mismatch with `System::temperature` and `System::pressure`
- **Location**: `src/md/kinetic.rs:35-51`
- **Conceptual Error**: Because total linear momentum $\mathbf{P} = \mathbf{0}$ is conserved, `System::temperature()` and `System::svr_step()` use $N_f = 3N - 3$ degrees of freedom, so $\langle 2 E_{\text{kin}} \rangle = 3(N - 1) k_B T$. However, `md_pressure` computes the ideal-gas pressure term as $\frac{2 E_{\text{kin}}}{3 V}$, whose ensemble average is $\frac{N - 1}{V} k_B T$ instead of $\frac{N}{V} k_B T$ (as used in MC `System::pressure` at `src/system/mod.rs:178-180`).

---

## 4. I/O & Restart Bugs

### 4.1 `write_final_coordinates` omits velocities when writing `FinalCoordinateFile` in MD runs, and restarting from `.extxyz` with velocities does not zero center-of-mass momentum
- **Locations**: `src/io/output.rs:629-637`, `src/io/coords.rs:168-175`, `src/simulation/mod.rs:176-184`
- **Bugs**:
  - Although `read_box` (`src/io/coords.rs:142-153`) reads the `velocities:R:3` column from extended XYZ files, `write_final_coordinates` only writes positions. Restarting an MD run from `FinalCoordinateFile` (`coordnew.xyz` / `coordnew.extxyz`) instead of `output.h5` silently drops the final velocities and draws fresh random velocities.
  - Conversely, when an MD run is restarted from an `.extxyz` file that *does* contain velocities (`has_velocities == true`), `initial_ensemble` (`src/simulation/mod.rs:178-184`) accepts the velocities as-is without removing net center-of-mass momentum $\mathbf{P}_{\text{cm}}$, even though `System::kinetic_dof` (`src/md/kinetic.rs:35-37`) and `System::svr_step` (`src/md/nvt_svr.rs:40`) unconditionally assume $\mathbf{P}_{\text{cm}} = \mathbf{0}$ ($N_f = 3N - 3$).

### 4.2 `read_restart` does not check that the restart file contains at least one particle
- **Location**: `src/simulation/mod.rs:95-153`
- **Bug**: `SimulationInput::validate` (`src/input/mod.rs:484-488`) only validates `CreateNumberOfMolecules > 0`, which is ignored when `RestartFile` is used. If `RestartFile` contains 0 particles (which `coords::read_box` accepts and tests at `src/io/coords.rs:274-278`), `read_restart` succeeds with an empty system, causing division-by-zero (`NaN`) in `Radial::table`, `Widom::table`, and panics in `ehex::exchange`.
