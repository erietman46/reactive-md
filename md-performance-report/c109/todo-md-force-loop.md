# TODO: particle store and specialized MD force loop

This plan does four things:

- **Part 0:** six small, local changes that come first. They are
  measured below, each gives bit-identical results, and together they
  make MD 1.2–2.5× and MC 2.3–3.9× faster on the benchmark systems;
- **Part A:** moves the per-particle data into one contiguous array per
  property, owned privately by a particle store inside `System`;
- **Part B:** gives the MD force pass a loop specialized to one kernel
  type over those arrays;
- **Part C:** turns the integrator into bulk loops over the same arrays.

The rest of the code keeps working with particles as objects. It calls
`sys.particles.get(i).position()` and never sees the arrays it reads
from.

Measured on c109 ([README.md](README.md)):

- the contiguous layout with the specialized loop: +15–19% at every N
  (`MCEXP=1`);
- no bounds checks: +7–17% (`MCEXP=8` vs `7`);
- the integrator, the drift check and the kinetic-energy passes: a few
  percent of an MD run, more at small N.

MC gains from Part A too, because every energy walk reads positions and
species.

## Part 0: quick wins before the refactor

These changes need neither the particle store nor a new force loop. Each
is a few lines in one or two files.

How they were measured:

- Each change was applied by
  [simple-experiments/apply.py](simple-experiments/apply.py) and
  [apply2.py](simple-experiments/apply2.py) to a copy of the tree, built
  with `target-cpu=native` and run on c109, one pinned core per run, 2
  repeats.
- MD is the NVT argon benchmark of [README.md](README.md) without
  sampling, except where marked.
- MC is NVT argon at the same density with translations only; rates are
  production moves per second.
- Every variant was checked against the unchanged code: the averages,
  RDF and MSD files are byte-identical.

| # | Change | Where | MD N=1000 | MD N=5000 | MD N=10000 | MC N=1000 | MC N=5000 |
|---|---|---|---|---|---|---|---|
| 0.1 | Kernels stored per table, dispatched once per walk (LAMMPS style) | `potentials/mod.rs`, `forces.rs`, `etot.rs`, `epart.rs` | +14% | +8% | +9% | +2% alone, **+9%** with 0.4 | +12% with 0.4 |
| 0.2 | Cut-off test before the force update | `forces.rs` | +12% | +12% | +13% | – | – |
| 0.3 | Minimum image with selects instead of branches | `simulation_box.rs` | **+41–56%** (noisy repeats) | +4% | +4% | **+82%** | +2% |
| 0.4 | MC list rebuilt on the net displacement, not the summed path length | `neighbors/maintenance.rs`, `translation.rs`, `init.rs` | – | – | – | **×2.5** | **×2.1** |
| 0.5 | Box wrap skips coordinates already inside the box | `simulation_box.rs` | +1% | +1% | +1% | 0 | 0 |
| 0.6 | RDF tests r² before the `sqrt` | `sampling/radial.rs` | – | +2% (with sampling) | – | – | – |
| | **All of 0.1–0.6** | | **+153%** (1268 → 3212 steps/s) | **+19%** (226 → 268) | **+20%** (110 → 132) | **×3.9** (65k → 255k moves/s) | **×2.3** (111k → 256k) |

After Part 0, the gap to LAMMPS without sampling (5462, 385 and 192
steps/s) shrinks from 4.3×, 1.7× and 1.75× to 1.7×, 1.44× and 1.46×.
The MC profile (N=1000) moves from 65% rebuild and 26% energy probes to
18% rebuild and 67% energy probes.

### 0.1 Kernels stored per table (the LAMMPS storage)

- **Why it is safe.** `ForceField::combine` panics on mixed potential
  types, so every `PairTable` already holds one kernel type. That is the
  LAMMPS situation: one pair style per run, with per-type-pair parameter
  arrays (`lj1[itype][jtype]`, `cutsq[itype][jtype]`) and a row taken
  once per i.
- **The cost today.** `PairTable` stores `Vec<PairPotential>`, an enum
  in every entry. So every pair or candidate loads both species (8 B
  each, inside the 96 B `Particle`), computes `i * n + j` with a bounds
  check, and matches on the enum.
- **The change.** The enum moves from the entry to the table:

  ```rust
  pub struct PairTable { nspecies: usize, kernels: Kernels }
  pub enum Kernels {
      LennardJones(Vec<LjKernel>), WangFrenkel(Vec<WfKernel>),
      Morse(Vec<MorseKernel>), Kick(Vec<KickKernel>),
  }
  pub trait Kernel { fn virial_energy(&self, r2: f64) -> (f64, f64);
                     fn forces_virial_energy(&self, r2: f64) -> (f64, f64, f64); }
  ```

- **The hot walks.** `compute_forces`, `etot` and `epart_wholes` take
  `match` once, through a small macro, for example
  `dispatch_kernels!(table, |kernel_of| { walk… kernel_of(si, sj)… })`.
  It expands the walk once per kernel type. With one species,
  `kernel_of` ignores the species, so the species loads disappear
  entirely. With several species, the probe or particle i takes its row
  once and indexes it by `sj` (as `epart` already does).
- **The cold paths** (`pair(i, j)`, `iter()`, cut-offs, tails, the CFC
  soft core, reactions) keep the same method names on a borrowed
  `PairRef<'_>` enum, so their call sites hardly change.
- **The experiment** covered only the single-species LJ path. With
  several species the species loads remain, so the gain will be smaller.
- **Complexity** 2–3 (the table type, a trait for 4 kernels, 3 hot
  walks). **MC compatibility:** high, MC gains as much as MD.

### 0.2 Cut-off test before the force update

- The MD list reaches cut-off + skin = 10.5 Å, so 1 − (8.5/10.5)³ = 47%
  of its pairs lie beyond the cut-off.
- The kernel returns `(0, 0, 0)` for them, but `compute_forces` still
  multiplies and adds them into `forces[i]` and `forces[j]` (6
  read-modify-writes). The compiler cannot drop this, because adding
  `0.0 * r` is not provably a no-op in floating point. LAMMPS skips them
  with `if (rsq < cutsqi[jtype])`.
- The change: `if r2 < max_rcut2 { kernel; update }`, with `max_rcut2`
  the largest kernel `rcut2` taken from the table (no `sqrt`/square round
  trip, so no pair the kernel counts is ever skipped).
- **Complexity** 1. **MC compatibility:** high (MC never calls it; the
  hybrid move gains too).

### 0.3 Minimum image with selects

- **The problem.** `displacement` branches twice per axis on
  `|d| > L/2`. These branches are unpredictable whenever many pairs
  cross a box face:
  - small boxes, where the fraction of crossing pairs scales as
    r_list/L;
  - every full O(N²) scan, where half the pairs cross on each axis. MC
    at N=1000 rebuilds its list this way.
- **The change**, bit-identical to the branches in every case (also for
  ±0):

  ```rust
  let x = a[k] - b[k];
  let lo = if x > half { bl[k] } else { 0.0 };
  let hi = if x < -half { bl[k] } else { 0.0 };
  d[k] = x - (lo - hi);
  ```

- **Avoid the int→float form**
  (`x - L * (f64::from(u8::from(x > half)) - …)`). It gains less and
  loses 5–8% at large N. The select form does not lose anywhere.
- Check once that the hot loops compile to compare/and (or blend)
  instructions, not branches (`cargo asm` or `objdump`).
- **Complexity** 1. **MC compatibility:** high (shared by all walks).

### 0.4 MC list freshness from the net displacement

- **The cause.** For MC, `note_accepted_move` adds every accepted step
  length to the particle's counter, and the list rebuilds as soon as one
  particle's path exceeds the threshold (3 full-size moves). A path grows
  linearly with the number of moves; the maximum over N particles gets
  there within a few cycles. At N=1000 the rebuild is also O(N²): the
  14.6 Å list radius makes the cell stencil wrap the 36.8 Å box. Result:
  65% of the MC time in rebuilds.
- **The change.** Use the net displacement since the rebuild, as MD and
  LAMMPS do: `d_i = |r_i − s·r0_i|` (minimum image), with `r0` the list's
  `rebuild_positions` and `s` its `volume_scale_since_rebuild`. Keep the
  running maximum (monotone, so always a valid bound). The net
  displacement grows like √k, so rebuilds become rare.
- **Bookkeeping a real implementation needs.** The experiment was NVT
  with translations only.
  - The callers report after the position update: `translation.rs` and
    `init.rs` report before it today.
  - `rebuild_positions` stays aligned with the particles:
    - `note_inserted` pushes the new position;
    - `note_removed` swap-removes its 3 entries;
    - `note_relocated` (regrow) resets the reference to the new position
      and the particle's counter to 0, because its grid cell changed
      with it.
  - A reference written after volume moves is stored as `r / s`, so
    `s·r0` stays the reference after later volume moves.
  - The hybrid MC step already reports after the drift; per particle it
    becomes the same O(N) check as MD's `note_net_drift`.
- **Tests.** The list audits in `neighbors/tests.rs` (every walk level
  against the full scan) should run after random sequences of
  translations, insertions, removals, regrows and volume moves.
- **Results.** The benchmark gave byte-identical averages, because only
  zero contributions change order. In general the rebuild timing can
  change the summation order of the energies, so expect statistically
  identical results, not always bitwise identical.
- **The skin** (`SKIN_MOVES = 3`, i.e. a skin of 7√3 × the maximum
  displacement) stays: with 0.4 the rates for 1.5, 2, 3, 4 and 6 were
  143/95, 243/181, 255/257, 262/268 and 233/245 k moves/s (N =
  1000/5000). The best value, 4, gains only 2–4%.
- **Complexity** 2 (about 30 lines plus the tests above). **MC
  compatibility:** this is an MC change; MD keeps `note_net_drift`.

### 0.5 Box wrap early exit

`wrap_into_box` runs `rem_euclid` (an `fmod` call), a division and a
`round` on every coordinate every MD step. A coordinate already inside
`[0, L)` needs none of them: `if *x >= 0.0 && *x < bl { continue; }`.
This is bit-identical. Complexity 1.

### 0.6 RDF r² prefilter

The RDF sampler takes a `sqrt` for every list pair, also the 47% beyond
its range. Test `r2 < rmax² · (1 + 1e-9)` first and keep the exact
`r < rmax` test after the `sqrt`, which is bit-identical. Complexity 1.

### Not worth it

- **Grid-only MC** (`"NeighborList": {"MaxWalkLevel": "Grid"}`) is
  slower than the list at both sizes, even before 0.4: 28k vs 65k and
  59k vs 111k moves/s.
- **Changing `SKIN_MOVES`**: see 0.4.

### Order

0.2, 0.3, 0.5 and 0.6 are one-line changes with bit-identical results:
one commit each. Then 0.1, then 0.4 with its tests. Benchmark once after
all of them with `bench.sbatch` and the MC inputs. Part B then needs only
the parts 0.1 and 0.2 do not cover: the i-force in registers, the
contiguous slices of Part A and the bounds checks.

## Principles

1. **One store, private arrays.** A new module `src/system/particles.rs`
   holds `pub struct Particles`. Its fields (one `Vec` per property) are
   private. Rust privacy is per module, so no code outside
   `particles.rs` can index an array directly.
2. **Objects at the surface.** Other modules see:
   - `ParticleRef<'_>`: read accessors such as `position()` and
     `velocity()`;
   - `ParticleMut<'_>`: setters that keep the per-particle invariants;
   - the owned value type `Particle`: for moving a particle in or out of
     a box.

   Code reads like it works on particle objects.
3. **Bulk access only where it pays, and read-only by default.** The hot
   loops (force pass, energy walks, list rebuild, samplers) borrow
   read-only slices such as `positions()` and `species()`; reading cannot
   break an invariant. Writes to whole arrays happen only inside
   `particles.rs` (integrator steps, scaling, restore), plus the one
   documented exception for the forces (A3).
4. **The layout is the module's business.** All other code goes through
   the API, so the storage can change (AoS ↔ SoA, sorting, padding) by
   editing `particles.rs` alone.

## Part A: the particle store

### A1. What the store holds (all of length N, always aligned)

| Array (private) | From | Type | Notes |
|---|---|---|---|
| `positions` | `Particle.position` | `Vec<[f64; 3]>` | Read by every walk. 24 B per atom. |
| `velocities` | `Particle.velocity` | `Vec<[f64; 3]>` | MD and hybrid MC. Zeros in MC. |
| `images` | `Particle.image` | `Vec<[i32; 3]>` | Box crossings, for the MSD and the unwrapped output. |
| `species` | `Particle.species` | `Vec<u32>` | Read per pair to choose the kernel; `species()` returns `usize`. |
| `masses` | `Particle.mass` | `Vec<f64>` | Kept per particle: the store has no access to the components. It gives the integrator a flat array (C2). |
| `forces` | `System.force` | `Vec<[f64; 3]>` | Moves in from `System`, so insertion, removal and sorting keep it aligned. |
| `cn_old`, `cn_new` | `Particle.cn_*` | `Vec<f64>` | Kick only. They stay so the API matches; `cn_new` could later become per-move scratch next to `cn_touched`. |

`[f64; 3]` per atom (the LAMMPS `dbl3_t` layout) beats three separate
x/y/z arrays here. A neighbor read gathers one atom's coordinates from
one cache line, not three. A whole-array loop (C1, C2) can still treat
the data as one flat `&[f64]` of length 3N (`as_flattened()`), which
vectorizes.

Not in the store:

- the neighbor-structure arrays (`displacement_since_rebuild`, the cell
  chains, `rebuild_positions`): derived, already separate arrays, kept
  aligned by the `note_*` calls;
- `fractional` (CFC): a few particles, kept as `Vec<FracParticle>` of
  owned `Particle`s;
- `cn_touched` (per move) and `etotal`/`vtotal`/`vcoord` (per box).

### A2. API

```rust
// src/system/particles.rs
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Particles { positions: Vec<[f64; 3]>, velocities: Vec<[f64; 3]>,
    images: Vec<[i32; 3]>, species: Vec<u32>, masses: Vec<f64>,
    forces: Vec<[f64; 3]>, cn_old: Vec<f64>, cn_new: Vec<f64> }

#[derive(Clone, Copy)] pub struct ParticleRef<'a> { store: &'a Particles, i: usize }
pub struct ParticleMut<'a> { store: &'a mut Particles, i: usize }
```

| Group | Methods |
|---|---|
| `ParticleRef` (read) | `index()`, `position()`, `velocity()`, `image()`, `mass()`, `species()`, `force()`, `cn_old()`, `cn_new()`, `unwrapped(bl)`, `to_owned() -> Particle` |
| `ParticleMut` (write) | `set_position(p)`; `move_to(p, bl)` (wraps into the box and updates the image counts together, replacing the `wrap_into_box(&mut p.position, &mut p.image, bl)` pairs); `set_velocity(v)`, `velocity_mut()`; `set_image(i)`; `set_cn_old(x)`, `set_cn_new(x)`; plus `as_ref()` for reads |
| Store: per particle | `len()`, `is_empty()`, `get(i)`, `get_mut(i)`, `iter()` (yields `ParticleRef`), `iter_mut_each(f)` (a closure per `ParticleMut`, because a mutable view borrows the whole store) |
| Store: whole particles | `push(Particle)`, `swap_remove(i) -> Particle`, `clear()`, `truncate(n)` (tests), `From<Vec<Particle>>`, `to_vec() -> Vec<Particle>` (output, restart). `Clone` and `clone_from` copy each array once, which makes the per-cycle checkpoint cheap. |
| Store: read-only slices | `positions()`, `velocities()`, `images()`, `species_ids()` (`&[u32]`), `masses()`, `forces()` |
| Store: bulk writes (in-module) | listed in A3 and C1 |

`Index`/`[i]` cannot return a view, so the syntax is `get(i)`.
`System` keeps `pub particles: Particles`: the store is public, its
arrays are not.

### A3. Bulk operations that move into the store

These loops change whole arrays and sit inside `particles.rs`, so they
keep the arrays consistent:

- `scale_positions(s)` and `save_positions() -> Vec<[f64; 3]>` /
  `restore_positions(v)`: the volume move's `rescale`/`restore`
  (`system/mod.rs`). Each becomes one array copy.
- `save_state()` / `restore_state(..)` of positions and images, and
  `zero_velocities()`: the hybrid MC rejection (`hybrid_mc.rs`
  lines 110–114 today).
- `scale_velocities(f)` and `kinetic_energy()`: SVR and `md/kinetic.rs`.
- `set_cn_old_all(&[f64])`: the coordination recount
  (`coordination/mod.rs:131`).
- `force_view(&mut self) -> (&[[f64; 3]], &[u32], &mut [[f64; 3]])`:
  the one exception. It returns the positions and species read-only next
  to the forces as a writable slice, as disjoint borrows. Writing forces
  cannot break any invariant: they are derived and overwritten every pass.
- The integrator steps (C1).

### A4. Call sites

There are 238 uses of `.particles` in 30 files. The change at each is
mechanical:

| Today | After |
|---|---|
| `sys.particles[i].position` | `sys.particles.get(i).position()` |
| `sys.particles[i].position = p` | `sys.particles.get_mut(i).set_position(p)` |
| `wrap_into_box(&mut p.position, &mut p.image, bl)` | `sys.particles.get_mut(i).move_to(p, bl)` |
| `for p in &sys.particles { p.species … }` | `for p in sys.particles.iter() { p.species() … }` |
| `sys.particles.iter_mut()` loops | a bulk method (A3/C1) or `iter_mut_each` |
| `sys.force` | `sys.particles.forces()` / `force_view()` |
| `Configuration.boxes: Vec<([f64; 3], Vec<Particle>)>` | `Vec<([f64; 3], Particles)>` |
| `&[Particle]` parameters in `neighbors/maintenance.rs` | `&[[f64; 3]]` (`positions()`) |

Heavy files:

- `coordination/mod.rs` (28 uses), `simulation/init.rs` (21),
  `neighbors/tests.rs` (20), `nemd/muller_plathe.rs` (16, velocity
  swaps), `system/mod.rs` (15), `moves/translation.rs` (14),
  `energy/epart.rs` (13), `energy/etot.rs` (11);
- the walk macros in `neighbors/walk.rs`. They hand `pi`/`pj` as
  `ParticleRef` instead of `&Particle`, so the kernel closures change
  only from `.position` to `.position()`. A `ParticleRef` is a pointer
  plus an index and inlines to a direct array read.

Borrowing: a view borrows only the field `sys.particles`, so it coexists
with borrows of other `System` fields. A `ParticleRef` cannot be held
across a `&mut self` call on `System`; copy the values out first (the
code mostly does this already).

### A5. Phases (each one commit or a few, results checked against the previous one)

1. **API with unchanged storage.** `Particles` wraps the existing
   `Vec<Particle>` plus the forces. Add the views and A3 methods, and
   migrate every call site. Arithmetic and order are unchanged, so every
   output must be **bit-identical** to before. Check with the e2e test
   outputs, the unit tests, and one MD and one MC example compared
   byte-wise (CSV and `output.h5`).
2. **Storage to one array per property.** Change only `particles.rs`.
   This must also be **bit-identical**: the layout does not change any
   arithmetic. Benchmark c109 MD (all N) and one MC input
   (`examples/nvt.json` scaled to 1000 and 5000 atoms) against
   `native`. Expected: a part of the `MCEXP=1` gain for MD, a gain
   for MC from the 24 B position reads.
3. **Neighbor maintenance on the slices.** `rebuild`, `note_net_drift`
   and `ensure` take `positions()`. Bit-identical.

Tests for the store (`particles.rs`):

- `push` / `swap_remove` keep every array aligned, including with an
  index other than the last;
- the round trips `to_owned` / `push` and `From<Vec<Particle>>` /
  `to_vec` are exact;
- `move_to` gives the same position and image as `wrap_into_box`;
- `clone_from` equals `clone`;
- `force_view` lengths match.

## Part B: specialized MD force loop

Item #2 and #3 of the scored list. Changes are in `src/energy/forces.rs`
only. With Part A the positions are already contiguous, so the per-step
copy of the experiment disappears.

1. **One level.** Used only when the walk would use the list anyway:
   `pair_level(ListKind::Pair, 1.0) == WalkLevel::List`. The grid, the
   full scan, Kick and mixed kernel types keep the current
   `walk_pairs!` body.
2. **Slices once per pass.**
   `let (pos, spc, forces) = self.particles.force_view();`. Zero the
   forces, then read only through these slices.
3. **Dispatch outside the loop.** This comes from 0.1: the typed
   `Kernels` table and the `Kernel` trait. `list_forces::<K, HALF>` is
   instantiated per kernel type from the same `dispatch_kernels!` match.
   With one species the kernel is fetched once; with several, `row_i` is
   taken once per i and indexed by `spc[j]`. Mixed types cannot occur
   (`ForceField::combine` rejects them).
4. **The i-force in registers.** Per i, accumulate `fi` locally and add
   it to `forces[i]` once after the neighbors. Only `forces[j]` is
   written per pair. Energy and virial are local sums, as now.
5. **Half and full lists.** A const generic `HALF: bool`:
   - `true`: MD with `md_skin`; the list holds `j > i` only, so there is
     no test;
   - `false`: the full list of the hybrid MC move, which keeps the
     `j > i` test and gets the speed-up too.
6. **No bounds checks in the hot loop.** First `assert_eq!` the slice
   lengths against `n` and `debug_assert!` the list's CSR offsets. Then
   one small `unsafe` block with `get_unchecked` and a `SAFETY:` comment:
   `VerletList::rebuild` pushes only `j < n`. If `unsafe` is unwanted,
   pre-slicing (`&pos[..n]`) removes part of the checks; measure both.
7. **Minimum image unchanged for now.** Keep the same
   `displacement(pi, pj, bl)`. Write the loop so the per-entry periodic
   shift (scored item #6) can later replace this one line.

The pass returns the same state as now: the forces in the store, and
`etotal`/`vtotal` with the tail corrections. The order of the i-force
sum changes, so the results are **not bit-identical**. Test against the
full scan with a tolerance:

- the new path against `WalkLevel::FullScan` for LJ, Wang-Frenkel and
  Morse, one species and the argon-xenon mixture, on a half list
  (`md_skin`) and a full list: forces and energy within 1e-9 relative;
- the forces sum to zero;
- `every_walk_level_matches_the_full_scan` and the `nve_verlet` energy
  tests still pass;
- run the e2e MD and hybrid tests (`tests/`) once; check any reference
  that is compared bit-exactly.

## Part C: integrator and per-step passes as bulk loops

With the arrays private to the store, the time step becomes a few
store methods over flat arrays:

1. **`kick_drift(dt, bl) -> max_axis_step`.** One pass over
   `velocities`, `positions`, `forces` and `masses`:
   - `v += 0.5 dt a`, then `x += v dt`;
   - the wrap: a conditional `± L` with the image update, instead of
     `rem_euclid` (an `fmod` call). An atom moves far less than L per
     step, so one subtraction suffices. It is exact (Sterbenz), so the
     result is bit-identical to `rem_euclid`.

   `kick(dt)` is the second half kick.
2. **SIMD.**
   - With `forces`, `velocities` and `masses` contiguous, the kick is a
     flat loop over 3N values with a per-atom factor
     `0.5 dt / m` (`units::acceleration` folded into one
     multiplication). LLVM vectorizes it with `target-cpu=native`
     (AVX-512: 8 doubles).
   - One species: the factor is a constant and the loop is a plain
     `axpy`.
   - The drift and the branch-free wrap (compare masks and selects)
     vectorize as well.
   - Check the generated code once (`cargo asm` or `objdump`) for
     `zmm` instructions, rather than assuming it.
3. **`note_net_drift` on slices.** It compares squared distances against
   the squared half-skin, with no `sqrt`, and leaves the loop at the
   first atom past it, as LAMMPS' `check_distance` does. The list keeps
   `rebuild_positions`, so this is a loop over two flat arrays.
4. **One kinetic-energy pass per step.** `kick` returns the KE it can
   accumulate on the fly. SVR, the blow-up check and the samples reuse
   it instead of recomputing.

Expected gain: the whole of C is the O(N) part of a step. That is
~3–5% of an MD run at N ≥ 5000 and more at N = 1000, where the pair
loop is short.

- **Not bit-identical:** C4, if the KE summation order changes. Test the
  energy conservation tests and SVR within tolerance.
- **Bit-identical:** C1–C3.

## Order and benchmarking

| Step | Result check | Benchmark on c109 |
|---|---|---|
| A5.1 API, unchanged storage | bit-identical | – (expect ±0) |
| A5.2 storage as separate arrays | bit-identical | MD all N + MC 1000/5000 |
| A5.3 lists on slices | bit-identical | – |
| B specialized force loop | tolerance tests | MD all N |
| C1–C3 bulk integrator | bit-identical | MD all N |
| C4 single KE pass | tolerance | MD 1000 |

Each step is its own branch commit with its tests. Benchmarks use
`make_inputs.py`, `bench.sbatch` (`mc-native`, `mcnosample-native`) and
`collect.py`, with one N=5000 profile (`--features profiling`) after B.

Out of scope here (see the scored list): energy only on sample steps
(#5, later an `EFLAG` const generic on `list_forces`), the periodic shift
per list entry (#6, it plugs into B7), the RDF in the force pass (#4),
and the spatial sort (#9). With Part A in place, the sort becomes a
permutation inside `particles.rs` followed by a list rebuild.
