# TODO: particle store and specialized MD force loop

This plan does three things:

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
3. **Dispatch outside the loop.** A trait,
   `trait ForceKernel: Copy { fn forces_virial_energy(&self, r2: f64) -> (f64, f64, f64); }`,
   is implemented for `LjKernel`, `WfKernel` and `MorseKernel`; they
   already have the method.
   - One species: `match` on `pair(0, 0)` once and call
     `list_forces::<LjKernel, HALF>(k, ...)`. The kernel is inlined and
     its constants stay in registers.
   - Several species with one kernel type: extract a dense `Vec<K>`
     (nspecies² entries), take `row_i` once per i, then
     `row_i[spc[j]]` per pair.
   - Mixed types: the fallback.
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
