# TODO: specialized MD force loop

Item #2 (with #3) of the scored list in [README.md](README.md). It is
worth +15–19% (`MCEXP=1`), plus 7–17% without bounds checks (`MCEXP=8`
vs `7`), at every N on c109. The change stays inside
`src/energy/forces.rs`. The MC walks, the grid and full-scan levels and
the Kick potentials keep their current code.

## How it works

`System::compute_forces` today walks `walk_pairs!`. That macro is
generic over the level (list, grid, full scan), so every pair:

- loads two 96 B `Particle`s;
- runs the minimum image;
- looks up `pair_potentials.pair(si, sj)` and dispatches its enum;
- adds the force to `forces[i]` and `forces[j]` in memory;
- tests `j > i` again, although the MD half list only holds `j > i`;
- checks bounds on `particles[j]`, `forces[i]` and `forces[j]`.

The specialized loop does the same physics with less work per pair:

1. **One level.** It is used only when the walk would use the list
   anyway: `pair_level(ListKind::Pair, 1.0) == WalkLevel::List`. Every
   other case falls back to the current `walk_pairs!` body, unchanged.
2. **Contiguous positions.** Once per call, copy the positions into a
   reused scratch `Vec<[f64; 3]>` on `System`, 24 B per atom with no
   allocation per step. For mixtures, also fill a `Vec<u32>` of species.
   The copy is O(N), against ~48·N pairs.
3. **Dispatch outside the loop.** A small trait,
   `trait ForceKernel: Copy { fn forces_virial_energy(&self, r2: f64) -> (f64, f64, f64); }`,
   is implemented for `LjKernel`, `WfKernel` and `MorseKernel`; they
   already have this method. Then:
   - one species: `match` on `pair(0, 0)` once and call
     `list_forces::<LjKernel, HALF>(k, ...)`, so the kernel is inlined
     and its constants stay in registers;
   - several species with the same kernel type: extract a dense
     `Vec<K>` of concrete kernels, and in the loop take the row of
     species i once per i, then `row_i[species[j]]` per pair;
   - mixed kernel types or Kick: the fallback.
4. **The i-force in registers.** Per i, accumulate `fi` in a local
   `[f64; 3]` and add it to `forces[i]` once after the neighbors. Only
   `forces[j]` is written per pair. The potential energy and the virial
   stay local sums, as now.
5. **Half and full lists.** A const generic `HALF: bool`:
   - `true`: MD with `md_skin`, the list holds `j > i` only, no test;
   - `false`: the full list of the hybrid MC move, which also calls
     `compute_forces`; it keeps the `j > i` test, so the hybrid move
     gets the speed-up as well.
6. **No bounds checks in the hot loop.** Before the loop:
   - `assert_eq!` the lengths of positions, forces and the species
     array against `n`;
   - `debug_assert!` that the list's offsets end at `neighbors.len()`.

   Then use `get_unchecked` in one small `unsafe` block, with a `SAFETY:`
   comment saying the list holds indices `< n` (`VerletList::rebuild`
   pushes only `j < n`). If the `unsafe` is unwanted, pre-slicing
   (`let pos = &pos[..n]`) removes part of the checks; measure it.
7. **The minimum image stays.** It is the same `displacement(pi, pj,
   bl)` call. Write the loop so the per-entry periodic shift of item #6
   can later replace this one line (`d = pi - pj - shift[e]`), with the
   entry index `e` from the CSR offsets.

The returned state is the same as now: `self.force`, `self.etotal`,
`self.vtotal`, with the tail corrections added as before.

## Checklist

- [ ] Add the `ForceKernel` trait (in `potentials/mod.rs`, or local to
      `forces.rs`) for LJ, Wang-Frenkel and Morse.
- [ ] Add a scratch `positions: Vec<[f64; 3]>` (and `species: Vec<u32>`)
      to `System`, as derived state that is never serialized or
      compared. Or keep them in a thread-local if `System` should not
      grow.
- [ ] Write `fn list_forces<K: ForceKernel, const HALF: bool>(...)`:
      steps 2, 4, 5 and 6.
- [ ] Dispatch in `compute_forces`: the list level and one kernel type
      take the new path, everything else the current body. Keep the
      Kick `unimplemented!` and the fractional `debug_assert!`.
- [ ] Mixtures: build the dense per-species kernel table once per call
      (nspecies² entries), or cache it next to `pair_potentials`.
- [ ] Tests in `forces.rs`:
  - [ ] the new path against `WalkLevel::FullScan` for LJ, Wang-Frenkel
        and Morse, one species and the argon-xenon mixture, on a half
        list (`md_skin` set) and a full list. Forces and energy within
        1e-9 relative: the i-force sum order changes, so the results
        are not bit-identical;
  - [ ] the forces sum to zero on the new path;
  - [ ] the existing `every_walk_level_matches_the_full_scan` and the
        `nve_verlet` energy tests still pass.
- [ ] Run the e2e MD and hybrid tests (`tests/`) once. Any reference
      compared bit-exactly must be checked for the reordered sums.
- [ ] Benchmark: `make_inputs.py`, then the `mc-native` and
      `mcnosample-native` cases of `bench.sbatch` on c109. Expect about
      1250 / 600 / 240 / 115 steps/s (N = 1000 / 2000 / 5000 / 10000)
      with sampling, up from 1112 / 526 / 206 / 100.
- [ ] Profile one N=5000 run (`--features profiling`) to confirm that
      `compute_forces` shrank and nothing else grew.

## Out of scope here (see the scored list)

- #5, energy only on sample steps: a later `EFLAG` const generic on
  `list_forces`.
- #6, the periodic shift per list entry: it plugs into step 7.
- #4, the RDF in the force pass: it would pass a histogram into
  `list_forces` on sample steps.
