# Plan: MD and MC performance (checklist)

> **STATUS: Part G done. STOP: the plan ends here; report Part G.**
> Last completed: G2 (fused old/new probe walk, `pG.1`), 2026-10-15.
> Update these two lines whenever a task is ticked.

This file is the plan and the progress record. The rules come first;
then the benchmark suite, the tasks (checklists, in execution order), the
work left out on purpose, and last the design notes the tasks refer to.

## Rules (read before every task, also after a context reset)

1. **Do only the next unchecked task**, in the order listed. Each task
   names the files it may change. Do not change any other file, except:
   - a test added to the module of a listed file;
   - `README.md` where the task says so;
   - this plan and `suite/results.md` (ticks, numbers).
2. **STOP markers are hard stops.** At a `STOP`, report to the user and
   wait for an explicit go. Never start the next Part on your own.
3. **Out of scope unless a task says otherwise:**
   - changes to physics, input keys, output files or columns, defaults
     and tuning constants (`MD_SKIN`, `SKIN_MOVES`, `MAX_LIST_FRACTION`,
     `MAX_STENCIL_FRACTION`);
   - new dependencies;
   - refactors or fixes not listed;
   - loosening a test or its tolerance to make it pass;
   - anything from "Not in this plan" below.

   Something found on the way goes under "Found during the work" at the
   end of this file, and the user hears about it.
4. **Git:**
   - One branch per Part, named in the Part.
   - One commit per task (or per listed sub-step), with a message that
     describes the change and has no attribution trailer (AGENTS.md §2).
   - No push, no merge into `main`, no rebase or rewrite of existing
     branches.
   - Unrelated uncommitted changes of the user in the working tree are
     never staged, committed, stashed, restored or deleted. (The
     `.gitignore` edit and the `OCTP/` deletion of 2026-10-14 the user
     committed on this branch as ef8a985.)
   - The pre-commit hook runs `cargo fmt && git add -u`, which would
     stage those changes. So, for every commit:
     1. run `cargo fmt`;
     2. run `cargo clippy-all -- -D warnings`;
     3. check `git status` and `git diff`;
     4. `git commit --no-verify -m "…" -- <the task's files>`;
     5. check `git show --stat HEAD`.
5. **Tests (AGENTS.md §4).** Run only the tests the task names:
   - `cargo test -- <filter> <filter>…` for unit tests;
   - `cargo test --test e2e <filter>` for end-to-end tests;
   - plus the suite (task step "suite").

   No full test runs, benches or other benchmarks unless a task says so.
6. **Benchmarks run on c109 only, through the suite** (next section), with
   the label the task gives. Paste the output of `collect.py <label>
   --baseline <baseline label>` into `suite/results.md`, below a line
   naming the label, date and commit.
7. **Correctness gates.**
   - *identical*: `collect.py --baseline` must print `identical` for
     every case. Otherwise STOP and report; do not commit the task.
   - *statistical*: the named tests pass and the suite's averages agree
     with the baseline within their `std`. Byte-identical output is
     allowed.
   - Any case slower than its baseline by more than 3%, or any failed
     run: STOP and report.
8. **Code comments** describe the current code (AGENTS.md §3).
9. **Ticking.** Tick `[x]` only when every check of the task passed, and
   add the commit hash and the suite label. Never delete a task. Mark a
   dropped task `[-]`, with the reason and the user's decision.

## Benchmark suite

The suite lives in `suite/`. Work directory (git-ignored):
`larger_tests/md_bench_c109/suite-v2/`, the suite with the MC series per
walk level (since 2026-10-15, task D5). It holds `runs/<label>` of
`baseline`, `part0`, `partA`, `partB`, `partC` and `lammps`. The runs of
the first suite (MC at N = 250, 500, 1000, 2000, all on the automatic
level; every label up to `partC`) stay in
`larger_tests/md_bench_c109/suite/`, with the saved binaries
`bin/<label>/mc`. Keep both.

```bash
# Inputs (once per work directory)
python md-performance-report/c109/suite/make_inputs.py larger_tests/md_bench_c109/suite-v2/inputs
# Build the checked-out code on c109 (target-cpu=native comes from .cargo/config.toml).
# `cargo clean -p mc` first: c109 can see a stale modification time of a file
# edited on the login node (NFS attribute cache), and cargo then keeps the old
# binary. Compare the printed checksum with the previous label's bin/<label>/mc.
srun -p highmem -w c109 -n1 -c 64 --time=20:00 bash -c \
  'cd <repo> && export CARGO_TARGET_DIR=larger_tests/md_bench_c109/suite/target-part0 &&
   cargo clean -p mc --release && cargo build --release -j 64 && md5sum $CARGO_TARGET_DIR/release/mc'
# Run all cases at once on the reserved node (~2 minutes)
srun -p highmem -w c109 -n1 -c 256 --exclusive --time=01:00:00 \
  md-performance-report/c109/suite/run_suite.sh larger_tests/md_bench_c109/suite-v2 <label> \
  larger_tests/md_bench_c109/suite/target-part0/release/mc
# Tables, speed-up and the byte-identity check
python md-performance-report/c109/suite/collect.py larger_tests/md_bench_c109/suite-v2 <label> --baseline baseline
```

- **Cases:**
  - MD at N = 1000, 2000, 5000 and 10000, with RDF + MSD every 10 steps
    and without sampling;
  - MC at N = 250, 500, 1500 and 2000, translations only on the
    automatic walk level (`mc`: the list, the full scan at N=250), capped
    at the grid (`mc_grid`: the grid from N=1500, the full scan below)
    and capped at the full scan (`mc_fullscan`), and with Widom + RDF
    every cycle on the automatic level (`mc_sample`); the levels per case
    are in the docstring of `suite/make_inputs.py`;
  - LAMMPS (`fix nve` + `fix temp/csvr`, `-sf omp -pk omp 1`) for the MD
    cases, under the label `lammps`. It runs only once: add `lammps` as
    the fourth argument of `run_suite.sh`.
- **Repeats:** 3 per case, one core per run.
- **Baselines:** results and labels are in
  [suite/results.md](suite/results.md). `baseline` is `main` 716b39f with
  `target-cpu=native`. If `main` has moved when a Part starts, build a new
  baseline from it (label `baseline-<hash>`) and compare against that.

## Tasks

### Done

- [x] **D1** Analysis: MD timings against LAMMPS and RASPA3, the profile,
      the force-loop experiments and the scored list ([README.md](README.md)).
      Commits 5769859, 8d95f8d.
- [x] **D2** `target-cpu=native` for every build (`.cargo/config.toml`,
      with a README note), and the hook scripts made executable. Commits
      9c80665, 56ba449.
- [x] **D3** Part 0 experiments: each quick win measured on a copy of the
      tree (`simple-experiments/`). Commits 17ce9de, a04533d, 3406d4a.
- [x] **D4** Benchmark suite (`suite/`), its `baseline` and the LAMMPS
      CSVR runs, the Widom experiment (0.7), and this checklist. Branch
      `perf-benchmark-suite`.
- [x] **D5** Suite v2 (user request, 2026-10-15): the MC series per walk
      level (`mc_grid`, `mc_fullscan` by `MaxWalkLevel`), N=1500 in place
      of 1000 (the stencil edge), the levels measured per case, and every
      state (`baseline`, `part0`, `partA`, `partB`, `partC`, `lammps`) run
      again on it (`results.md`, "Suite v2"). Every MC output identical
      across the states. Branch `perf-suite-levels`, commit 1477f14.

### Part 0: quick wins (branch `perf-part0`)

Design and measurements: "Design notes, Part 0". The expected gains are
from the experiments on the older `main`; the suite measures them again.

**STOP: start only after the user's go.**

- [x] **P0.0 Branch.** Done: merge commit 3f6a778; `main` was still 716b39f, so `baseline` stays the reference.
  - `git switch -c perf-part0 main`, then
    `git merge --no-ff --no-verify perf-benchmark-suite`. The dry run on
    2026-10-14 (`git merge-tree --write-tree main perf-benchmark-suite`)
    merged without conflicts. If it conflicts now: STOP.
  - The user's uncommitted changes (`.gitignore`, `OCTP/`) are not touched
    by the merge and stay uncommitted; check `git status` afterwards.
  - If `main` is no longer 716b39f: build and run a new baseline from it
    (label `baseline-<hash>`) and use that label below.
- [x] **P0.2 Cut-off test before the force update.** *identical.* Done: commit 1c7c32b, suite `p0.2`. MD ×1.09–1.11, MC ×1.00; every case identical.
  - Files: `src/energy/forces.rs`.
  - Change: skip the kernel call and the force update for
    `r2 >= rc2_skip`, with `rc2_skip = max_cutoff()² · (1 + 1e-9)`.
    The margin keeps every pair a kernel counts.
  - Tests: `cargo test -- energy::forces md::`.
  - Suite label `p0.2`. Expected: MD +12–13%, MC unchanged.
- [x] **P0.3 Minimum image with selects.** *identical.* Done: commit 0314653, suite `p0.3`. Against `baseline`: MD ×2.09 (N=1000), ×1.24 (2000), ×1.13 (≥5000) without sampling; MC ×1.5–1.8 where the rebuild or probes scan all pairs, ×1.02–1.06 on the grid. Against `p0.2`: MD ×1.88 at N=1000, ×1.02–1.03 at N≥5000. Every case identical.
  - Files: `src/system/simulation_box.rs` (`displacement`).
  - Change: the select form of design note 0.3, not the int→float form.
  - Tests: `cargo test -- system::simulation_box neighbors::`.
  - Suite label `p0.3`. Expected: MD N=1000 +40–55%, MD N≥5000 +4%, MC
    in the O(N²) rebuild regime (N=500, 1000) +50–80%.
  - If MD N≥5000 gets slower, inspect the generated code for branches
    and STOP.
- [x] **P0.5 Box wrap early exit.** *identical.* Done: commit 663b4db, suite `p0.5`. Against `p0.3`: MD ×1.02–1.05, MC ×0.99–1.02 (noise). Every case identical; MD N=1000 with sampling had one outlying repeat (±10%).
  - Files: `src/system/simulation_box.rs` (`wrap_into_box`).
  - Tests: `cargo test -- system::simulation_box md::nve_verlet moves::translation`.
  - Suite label `p0.5`. Expected: about +1%.
- [x] **P0.6 RDF r² prefilter.** *identical.* Done: commit 45d4645, suite `p0.6`. Against `p0.5`: MD with sampling ×1.02–1.05; the rest unchanged. Every case identical. MD N=1000 without sampling shows ×0.86 here (two slow repeats of three); an A/B run of the p0.5 and p0.6 binaries (5 repeats each) gave the same speed, 2743–2793 steps/s, with sporadic slow repeats of both. The first p0.6 run used a stale binary (see Found during the work) and was repeated.
  - Files: `src/sampling/radial.rs`.
  - Tests: `cargo test -- sampling::radial`.
  - Suite label `p0.6`. Expected: about +2% on `md` (with sampling).
- [x] **P0.7 Widom species count outside the insertion loop.** *identical.* Done: commit 7309e59, suite `p0.7`. Against `p0.6`: MC with Widom ×0.99, ×1.04, ×1.06 and ×1.10 (N = 250 to 2000); the rest unchanged. Every case identical.
  - Files: `src/sampling/widom.rs`.
  - Tests: `cargo test -- sampling::widom`.
  - Suite label `p0.7`. Expected: `mc_sample` +2–9% (measured as `w1`).
- [x] **P0.1a Kernels stored per table.** *identical.* No speed change expected. Done: commit 47777f7, suite `p0.1a`. Every case identical. Against `p0.7`: MC ×0.89–0.97 without and ×0.92–1.01 with sampling, MD ×0.97–1.08: the MC probe looks up `pair(probe, species)` per candidate instead of indexing a row; P0.1b replaces that path. Files: also `src/system/mod.rs` (`max_cutoff`); `fractional.rs`, `cfc/mod.rs`, `reaction.rs` and `input/tests.rs` compile unchanged. The `Kernel` trait is not added: the macro of P0.1b needs none (it moves to B1).
  - Files:
    - `src/potentials/mod.rs`: the `Kernels` enum of typed `Vec`s, the
      `Kernel` trait for the 4 kernel types, and `pair()`/`iter()`
      returning a borrowed `PairRef<'_>` with the methods of today's
      `PairPotential`;
    - the cold call sites: `src/energy/etot.rs`, `src/energy/epart.rs`,
      `src/energy/fractional.rs`, `src/moves/cfc/mod.rs`,
      `src/moves/reaction.rs`, `src/system/mod.rs`;
    - the tests that read the table: those in `src/potentials/mod.rs` and
      `src/input/tests.rs` (line ~975). `src/neighbors/tests.rs` only
      calls `.cutoff()`, which `PairRef` keeps.
  - Tests: `cargo test -- potentials energy:: moves::cfc moves::reaction`.
  - Suite label `p0.1a`.
- [x] **P0.1b Dispatch once per walk.** *identical.* Done: commit 48bfc31, suite `p0.1b`. Every case identical. Against `p0.7`: MC ×1.09–1.31, MC with Widom ×1.11–1.16, MD ×1.07–1.08 at N=1000 and ×0.99–1.01 elsewhere. **The force pass does not use the dispatch:** with it (A/B, 3–4 repeats), MD was +2.5% at N=1000 but −6% at N=2000; returning a kernel copy instead of a reference gave −19% to −24% at N=1000. `compute_forces` keeps the per-pair `pair()` lookup of P0.1a; the force-pass kernel handling moves to B1. Files: `potentials/mod.rs`, `etot.rs`, `epart.rs`.
  - Files: `src/potentials/mod.rs` (the `dispatch_kernels!` macro),
    `src/energy/forces.rs`, `src/energy/etot.rs`, `src/energy/epart.rs`
    (`epart_wholes`).
  - With one species, the closure ignores the species, so no species is
    loaded per pair.
  - Tests: `cargo test -- energy:: md:: moves::translation`.
  - Suite label `p0.1b`. Expected: MD +4–14%, MC +9–12%.
- [x] **P0.4 MC list freshness from the net displacement.** *statistical* (the experiment was byte-identical). Done: commit 3d9b6e3, suite `p0.4`. Against `p0.1b`: MC ×1.01 (N=250, no list), ×1.79–2.16 (N≥500); MC with Widom ×1.33–1.41 (N≥500); MD ×0.99–1.00. Every MC output identical; MD outputs differ only in the last digit (pressure, 15th significant digit) and in the noise-level Onsager column of one component (~1e-29 Å²): the initial MC relaxation of an MD run rebuilds its lists at other moments, which changes the summation order of a few energies, and MD amplifies that. Every average agrees with `baseline` to all printed digits (0.00σ): statistical gate met. Tests: `neighbors:: moves:: simulation::init` (82, with the new `counters_hold_the_net_displacement_and_rebuild_resets`, `references_follow_insertions_removals_relocations_and_rescales`, `hybrid_moves_and_regrows_keep_the_lists_exact`, `a_restore_without_notice_keeps_the_largest_counter_a_bound`), `md:: sampling::nemd`, `--test e2e mc::`. Files beyond the list: `src/neighbors/mod.rs` (the docs of the counters) and the call sites `src/md/nve_verlet.rs` and `src/sampling/nemd/ehex.rs` (`note_accepted_move` lost its distance argument). A volume move scales the largest counter instead of recomputing it from the counters: a rejected hybrid move restores positions without telling the lists. Nine shortened example inputs (Gibbs, reaction Gibbs, CFC, NPT, NVT, hybrid, Kick) ran at the speed of `p0.1b` within ±2%, `kick-morse` +39%.
  - Files: `src/neighbors/maintenance.rs`, `src/moves/translation.rs`
    and `src/simulation/init.rs` (report after the position update),
    `src/neighbors/tests.rs`, and `README.md` (the `Skin` row: the
    rebuild follows the net displacement, not three summed moves).
  - Bookkeeping: as listed in design note 0.4, covering `note_inserted`,
    `note_removed`, `note_relocated` and volume moves.
  - Tests:
    - new list audits in `neighbors/tests.rs`: after random sequences of
      translations, insertions, removals, regrows and volume moves,
      every walk level matches the full scan;
    - `cargo test -- neighbors:: moves:: simulation::init`;
    - `cargo test --test e2e mc::`.
  - Suite label `p0.4`. Expected: `mc` ×2–2.5; the N=1000 edge (see
    `suite/results.md`) no longer matters.
- [x] **P0.8 Part 0 summary.** Done: suite `part0` (commit 3d9b6e3). Against `baseline`: MD ×2.18/1.21/1.14/1.15 with sampling and ×2.34/1.27/1.14/1.15 without (N = 1000/2000/5000/10000); MC translations ×2.3–4.2, with Widom ×1.7–2.8. LAMMPS CSVR is now 1.03–1.39× faster with sampling (was 1.53–2.24×) and 1.51–1.86× without (was 1.72–4.35×).
  - Run the suite as label `part0`, with `--baseline baseline`.
  - Add the table to `suite/results.md`, with the ratio to `lammps`.
  - Update the STATUS lines.

**STOP: report Part 0 to the user. Part A starts only after the go.**

### Part A: particle store (branch `perf-part-a`, from `perf-part0`)

Design: "Design notes, Part A".

- [x] **A1 The `Particles` store, storage unchanged.** *identical.* Done: commit dccc7e9, suite `pA.1` (identity against `part0`). MD ×1.00–1.01, MC ×0.99–1.07, every case identical. 32 files (`particles.rs`, 30 migrated source files, `benches/mc.rs`). Notes: the forces stay empty until the first force pass, as `System.force` did; slices (`positions()` …) and `force_view()` need the per-property storage and come with A2; a force pass takes and returns the forces (`take_forces`/`put_forces`); the hybrid test compares the particles without forces (`to_vec()`), as the trial computes forces; `ParticleRef` holds its particle (a lookup per read cost 26% at MC N=250).
  - New module `src/system/particles.rs`, with the API of design note A2
    and the bulk methods of A3, over the existing `Vec<Particle>`. The
    forces move in from `System`.
  - Migrate every call site (design note A4; 30 files). This is one
    mechanical commit, because the field's type change breaks all call
    sites at once.
  - Tests: the store tests of design note A5; `cargo test --lib`, because
    the refactor touches nearly every module's code.
  - Suite label `pA.1`.
- [x] **A2 One array per property.** *identical.* Done: commit 3adf247, suite `pA.2`. Against `pA.1`: MD ×0.99–1.02, MC ×1.01–1.05 at N≥500 and ×0.91–0.92 at N=250 (×0.98 against `part0`); every case identical. Two other view designs were slower (see `results.md`). Added the read-only slices (`positions()`, `velocities()`, `images()`, `masses()`, `species_ids()`); `force_view()` comes with B1, which uses it.
  - Files: `src/system/particles.rs` only.
  - Tests: `cargo test -- system::`.
  - Suite label `pA.2`. Expected: MD a part of the `MCEXP=1` gain
    (up to +15%), and MC gains from the 24 B position reads.
- [x] **A3 Neighbor maintenance on slices.** *identical.* Done: commit bf7cd6f, suite `pA.3`. Against `pA.2` ×0.98–1.03 (MC with Widom N=500 ×0.95, a noisy case); every case identical. `ensure`, `rebuild`, `note_net_drift` and `note_inserted` take `positions()`; the rebuild copies its reference positions from the flat slice.
  - Files: `src/neighbors/maintenance.rs` (`rebuild`, `ensure`,
    `note_net_drift` take `positions()`).
  - Tests: `cargo test -- neighbors::`.
  - Suite label `pA.3`.
- [x] **A4 Part A summary.** Suite label `partA`, `results.md`, STATUS. Done: suite `partA` (commit bf7cd6f). Against `part0`: ×0.99–1.03 (MD +1–3%), every output identical. Against `baseline`: MD ×2.24/1.23/1.16/1.18 with sampling, MC ×2.3–4.3 and ×1.8–2.8 with Widom. LAMMPS CSVR is 1.00–1.35× faster with sampling and 1.48–1.81× without.

**STOP: report Part A. Part B starts only after the go.**

### Part B: specialized MD force loop (branch `perf-part-b`, from `perf-part-a`)

Design: "Design notes, Part B".

- [x] **B1 `list_forces::<K, HALF>`.** *statistical*: the i-force sum
      order changes. Done: commit ac9a2ce, suite `pB.1`. Against `partA`: MD ×1.04–1.06 at N=1000, 5000 and 10000, ×0.99–1.00 at N=2000; MC ×0.99–1.01, identical; every MD average within 0.00σ. The kernel is handed out as a copy (×1.01–1.06 at N=1000/2000), not by reference (×0.98–1.05): the copy keeps its constants in registers. The trait is `ForceKernel` (in `forces.rs`, Lennard-Jones, Wang-Frenkel, Morse; Kick runs the shared walk, which panics). No `force_view()`: `take_forces()` already hands out the forces as a local `Vec`, beside `positions()` and `species_ids()`, so only `forces.rs` changed. New test `the_list_pass_matches_the_full_scan`.
  - Files: `src/energy/forces.rs`.
  - The list level only, over the store's `force_view()` slices, with the
    i-force in registers.
  - Tests:
    - new tests in `energy::forces`: the new path against
      `WalkLevel::FullScan` for LJ, Wang-Frenkel and Morse, one species
      and the argon-xenon mixture, half and full lists, within 1e-9
      relative;
    - `cargo test -- energy::forces md:: moves::hybrid_mc`;
    - `cargo test --test e2e md::`.
  - Suite label `pB.1`.
- [x] **B2 No bounds checks in the loop.** Done: commit 24d4dac, suite `pB.2`. Against `pB.1`: MD ×1.01–1.04, MC ×0.99–1.01, every case identical. Kept: the safe form, `assert_eq!` of the slice lengths once per pass, one bounds check (`j < n`) per list entry. `get_unchecked` gained only 0–4% over the pre-sliced form (`&mut forces[..n]`), below the 5%, so no `unsafe`; the pre-sliced form was 1–2% slower than `pB.1`, the assert 2–5% faster (A/B in `results.md`).
  - Files: `src/energy/forces.rs`.
  - Measure both the `get_unchecked` form and the pre-sliced form. Keep
    the `unsafe` form only if it gains ≥ 5% over the pre-sliced one on
    `md_nosample`, and say so in the commit.
  - Tests: as B1.
  - Suite label `pB.2`.
- [x] **B3 Part B summary.** Done: suite `partB` (commit 24d4dac), profile of MD N=5000. Against `partA`: MD ×1.06/1.02/1.04/1.05 with sampling and ×1.08/1.03/1.05/1.06 without, every average within 0.00σ; MC ×1.00, identical. Against `baseline`: MD ×2.37/1.25/1.21/1.24 with sampling, ×2.59/1.33/1.21/1.24 without. LAMMPS CSVR is 0.94–1.28× as fast with sampling and 1.42–1.68× without. Profile: `compute_forces` 77.6%, RDF 7.4%, `Ensemble::init` 4.8%, rebuilds 3.2%, `Checkpoint::update` 3.1%.
  - Suite label `partB`, `results.md`, STATUS.
  - One profile of MD N=5000 (`--features profiling`), with its shares in
    `results.md`.

**STOP: report Part B. Part C starts only after the go.**

### Part C: bulk integrator (branch `perf-part-c`, from `perf-part-b`)

Design: "Design notes, Part C".

- [x] **C1 `kick_drift` / `kick` in the store, wrap by ±L.** *identical.* Done: commit 5de687e, suite `pC.1`. Against `partB`: MD ×1.00–1.01, MC ×0.99–1.00, every case identical. `kick_drift(dt, bl)` returns the largest per-axis drift (the hybrid move needs it); the ±L wrap is the private `wrap_drift`, which leaves coordinates one edge or more outside (and NaN) to `wrap_into_box`. New tests `the_drift_wrap_matches_wrap_into_box_bit_for_bit`, `kick_drift_and_kick_are_the_per_particle_verlet_steps`.
  - Files: `src/system/particles.rs`, `src/md/nve_verlet.rs`.
  - Tests: `cargo test -- md:: moves::hybrid_mc sampling::nemd`.
  - Suite label `pC.1`.
- [x] **C2 `note_net_drift` on squared distances, leaving at the first
      atom past the threshold.** *identical*: the rebuild decisions are
      unchanged. Done: commit 7ee280c, suite `pC.2`. Against `pC.1`: MD ×0.99–1.00, MC ×0.99–1.01 (noise: MC does not call it), every case identical. The pass sets only the largest counter (the square root of the largest squared displacement, the same value); a displacement past `threshold^2` is checked with `is_fresh`, and the pass stops when that alone leaves the list stale, so the decisions are those of the full pass. The per-particle counters are not read anywhere, so an MD run no longer sets them. Beyond the file list: the two docs of the counters in `src/neighbors/mod.rs`, which described every counter as set by the MD step. New test `the_net_drift_is_the_largest_displacement_until_one_spends_the_skin`.
  - Files: `src/neighbors/maintenance.rs`.
  - Tests: `cargo test -- neighbors:: md::`.
  - Suite label `pC.2`.
- [x] **C3 Check the vectorization.** Done (no code, recorded in `results.md`): `kick` is vectorized with AVX-512 (`zmm`, 8 particles per iteration, `vdivpd`); `kick_drift` is scalar, because of the wrap's branches (and its `wrap_into_box` call) and the running maximum of the drift. Both keep the per-component division of the byte-identical arithmetic. Inspect the generated code of
      `kick_drift`/`kick` for AVX-512 (`zmm`) instructions. Record the
      finding in `results.md`. No code change in this task.
- [x] **C4 One kinetic-energy pass per step.** *statistical.* Done: commit ff4e9c9, suite `pC.4`. Against `pC.2`: ×1.00, every case identical. `md_step` computes the kinetic energy once; the new `System::svr_rescale(kinetic, …)` scales the velocities and returns `alpha2`, which also scales the kinetic energy of the blow-up check (`svr_step` keeps its interface on top of it). Shared by the thermostat and the blow-up check only: the samples keep their own passes, see "Found during the work". `kinetic.rs` and `nve_verlet.rs` unchanged. New test `the_rescale_factor_is_the_ratio_of_the_kinetic_energies`.
  - Files: `src/md/kinetic.rs`, `src/md/nvt_svr.rs`, `src/md/nve_verlet.rs`,
    `src/simulation/mod.rs` (`md_step`).
  - Tests: `cargo test -- md::`; `cargo test --test e2e md::`.
  - Suite label `pC.4`.
- [x] **C5 Part C summary.** Suite label `partC`, `results.md`, STATUS. Done: suite `partC` (commit ff4e9c9). Against `partB`: every case identical, ×0.99–1.00: the O(N) part was 1.7% of the step at N=5000 and Part C did not move it measurably. Against `baseline`: MD ×2.36/1.25/1.21/1.24 with sampling, ×2.58/1.32/1.21/1.24 without; MC ×2.33–4.27, with Widom ×1.79–2.84. LAMMPS CSVR is 0.95–1.29× as fast with sampling and 1.42–1.68× without.

**STOP: report Part C. Part D starts only after the go.**

### Part D: rename the store (branch `perf-part-d`, from `perf-part-c`)

Added 2026-10-15 at the user's request: `Particle` (one particle, a
value) and `Particles` (the store of a box) differ by one letter, and so
do their files `particle.rs` and `particles.rs`.

- [x] **D1 `Particles` → `ParticleStore`.** *identical*: a rename, no
      behaviour changes. Done: commit 2a3529e, suite `pD.1` (suite v2). Against `partC`: ×0.99–1.01, every case identical. 20 uses in the store's file, 7 in `system/mod.rs`, `system/ensemble.rs` and `nemd/muller_plathe.rs`; no other file named the type. `cargo test --lib`: 252 passed. The branch starts from `perf-suite-levels` (`perf-part-c` plus suite v2), so that `pD.1` runs on suite v2.
  - The type `Particles` becomes `ParticleStore`. Its file
    `src/system/particles.rs` becomes `src/system/particle_store.rs`
    (`git mv`; module `system::particle_store`).
  - Unchanged: the field `System::particles`, the views
    `ParticleRef`/`ParticleMut`, the value type `Particle`, and every
    method name.
  - Files: `src/system/particles.rs` (moved), `src/system/mod.rs`,
    `src/system/ensemble.rs`, `src/sampling/nemd/muller_plathe.rs`, and
    any further file the compiler names (27 uses of the type in 4 files on
    2026-10-15; Parts B and C may add some). Docs and comments that name
    the type change with it. In this plan, only the design notes of
    unfinished work change; the records of finished tasks and
    `results.md` keep the old name.
  - Tests: `cargo test --lib`.
  - Suite label `pD.1`: every output identical to `partC`, the speed
    unchanged within noise.

**STOP: report Part D. Part E starts only after the go.**

### Part E: fixed-point positions (branch `perf-part-e`, from `perf-part-d`)

Added 2026-10-15 at the user's request. Design: "Design notes, Part E".
Every position becomes a fixed-point fractional coordinate per axis, an
unsigned integer of `B` bits (`B = 32`: `u32`; `B = 64`: `u64`, which is
`usize` here), and every image an `isize`. The periodic wrap is then the
overflow of the integer addition, with the carry going to the image,
and the minimum image is the wrapping difference read as signed: no
compare, select or branch.

**Every trajectory changes** (the positions sit on a lattice of
`L / 2^B`), MC included: from E1 on, every gate is *statistical* (the
averages of `statcmp.py` within their std against `pD.1`), also for MC.
A test that places particles at exact coordinates and compares with
`==` may be adapted to the lattice, only where the quantization explains
the difference, with the reason in the commit; physics tolerances are
never loosened.

**STOP: start only after the user's go** (given 2026-10-15 with the
request, for E0).

- [x] **E0 Experiment: integer minimum image, `B = 32` and `B = 64`.** Done (no code; `results.md`, "Part E runs"): the integer minimum image gains ×1.05–1.15 in MD (without sampling) and ×1.04–1.07 in MC on the list, with either width and an O(N) conversion per force pass still paid; `B = 64` as fast as `B = 32` within the noise. The minimum image: 13 instructions in `f64`, 8 (`B = 32`), 7 (`B = 64`). NVE argon N=1000, 100 000 steps at 1 and 5 fs: every variant drifts below 0.04 K per atom per ns, no measurable cost of the `B = 32` lattice. `B = 32` breaks three tests that place particles off its lattice; `B = 64` none.
      No change to `src/`: a copy of the tree in
      `larger_tests/md_bench_c109/suite-v2/` (git-ignored), as in D3.
  - Variants, each against `pD.1` on c109 (A/B, 5 repeats, variants
    interleaved over the cores):
    - MD: the list force loop on a fixed-point copy of the positions,
      made once per force pass (that O(N) conversion is a cost the full
      design does not have);
    - MC: the list-level probe of the translations on a fixed-point
      copy of the positions kept by the store;
    - for both `B = 32` and `B = 64`.
  - Cases: `md_nosample` and `md` at all sizes, `mc` at N = 500, 1500
    and 2000, `mc_fullscan` at N = 2000 (the probe on the full scan).
  - Precision: an NVE run of argon N=1000 at dt 1 fs and 5 fs, 100 000
    steps, with the drift positions rounded to the lattice of `B = 32`
    and `B = 64` (emulated in f64), against f64: the drift of the
    conserved energy.
  - Record the numbers and the generated code of the loop (instructions
    of the minimum image) in `results.md`.
- **STOP after E0** (passed 2026-10-15): the user chose `B = 64` as
  `usize` ("for now": one type alias switches the width) and gave the go
  for E1–E4. The focus: **branchless particle-particle distances and
  branchless position wrapping**. Reference: MINT32 (design note 12).
- [x] **E1 The store holds `usize` positions and `isize` images; the
      wrap is branchless.** *statistical.* Done: commit 6ff2fad, suite `pE.1`. Against `pD.1`: MD ×1.05–1.15, MC ×0.55–0.82 (the walks convert every candidate until E2); every average within 0.00σ. Deviations: `output.h5` already wrote and read the images as 64-bit integers, so no format change; the cells stay on Cartesian positions until E2 moves the walks (the grid and its probes must agree); `from_lattice` clamps with a `min` to the largest `f64` below the edge (the last 2^11 lattice points round to `L` in `f64`), and `to_lattice` takes the remainder `x - k L` (exact for the first boxes, as `rem_euclid`). `wrap_positions`, `scale_positions`, `save_positions`/`restore_positions`, `position_mut` and `SimulationBox::scale` went (a volume move keeps the lattice points); `move_to` and `kick_drift` lost their box argument. New tests: `lattice_points_split_off_the_whole_boxes`, `the_lattice_drift_wraps_by_overflow_and_reverses_exactly`, `the_fixed_minimum_image_matches_the_nearest_image`, `writes_outside_the_box_wrap_into_the_images`, `a_new_box_scales_every_position`.
  - In the store's file: `type Fixed = usize` (`BITS = usize::BITS`,
    64 here), its signed partner `isize`; positions `Vec<[Fixed; 3]>`,
    images `Vec<[isize; 3]>`, the spacing `s = L / 2^BITS` and its
    inverse per axis.
  - Every write without a branch (design note 13): a Cartesian position
    becomes a lattice point with its whole boxes in the image; a drift
    `dx` adds `round(dx / s)` in `i128`, the low bits are the position
    and the high bits move the image. `kick_drift`, `move_to`,
    `set_position` and `wrap_positions` use it; `wrap_drift` goes.
  - Reads: `position()` and the other views give Cartesian `f64`
    (`q * s`, in `[0, L)`); the slice `fixed_positions()` and
    `spacing()` serve the loops.
  - The minimum image without a branch (design note 3):
    `fixed_displacement(qa, qb, s)`. The two readers of the position
    slice switch to it: the list force loop and the neighbor
    maintenance (the rebuild's distances, the cells `(q * nc) >> BITS`
    without a clamp, the net drift, the reference positions as fixed
    point).
  - The box: `System` changes its edges only through one method that
    also sets the store's spacing (`rescale`, `restore`, the restart
    read, the checkpoint restore); the setters of `SimulationBox` are
    not reachable outside `system`. A volume move changes only the box:
    the fractional positions stay, and `Snapshot` keeps no positions
    of whole particles.
  - `Particle::image` and every image become `[isize; 3]`; `output.h5`
    writes the images as 64-bit integers and still reads 32-bit ones
    (`README.md`: the dataset type).
  - Files: `system/particle_store.rs`, `system/particle.rs`,
    `system/mod.rs`, `system/simulation_box.rs`, `energy/forces.rs`,
    `neighbors/maintenance.rs`, `neighbors/mod.rs`, `io/coords.rs`,
    `io/h5.rs`, `moves/translation.rs`, `simulation/mod.rs`,
    `README.md`, and the further image or box users the compiler names.
  - Tests: `cargo test --lib`; `cargo test --test e2e`.
  - Suite label `pE.1`. The walks still read Cartesian positions,
    converted per candidate, until E2: E1 may be slower in MC, so the 3%
    speed rule (rule 7) holds E1 against `pD.1` at `pE.2`, not at `pE.1`.
- [x] **E2 Every particle-particle distance on integers.**
      *statistical.* Done: commit 8c2f119, suite `pE.2`. Against `pD.1`: MD ×1.04–1.17, MC ×1.03–1.18 on every level; against `pE.1` MC ×1.30–1.92; every average within 0.00σ. The view `ParticleRef` carries the lattice point (`fixed()`; `position()` converts); `epart` quantizes its probe once and `epart_at` takes a lattice point; the cells are `(q nc) >> BITS`; `for_each_candidate` and the walk macros take the probe as a lattice point. The probes of existing particles in the reaction move use their own lattice points; the translation still probes the Cartesian `old` until E3. `widom.rs` needed no change (its insertions go through `epart`). The `f64` `displacement`/`distance`/`distance2` remain for the tests only.
  - The walks, `epart`, `etot`, `probe_wholes`, the RDF, Widom, the
    coordination (Kick), the fractional terms (CFC), the reaction move
    and the overlap checks of the initialization take the fixed-point
    positions and `fixed_displacement`. A probe at a Cartesian position
    (a trial, an insertion, a fractional molecule) is turned into a
    lattice point once per probe, without a branch.
  - `displacement`, `distance` and `distance2` on `f64` positions leave
    the production code; the cell stencil's `rem_euclid` on cell indices
    is not a position wrap and stays.
  - Files: `neighbors/walk.rs`, `energy/epart.rs`, `energy/etot.rs`,
    `energy/fractional.rs`, `sampling/radial.rs`, `sampling/widom.rs`,
    `coordination/mod.rs`, `moves/cfc/mod.rs`, `moves/reaction.rs`,
    `simulation/init.rs`, `system/simulation_box.rs`,
    `system/particle_store.rs`, and the tests the compiler names.
  - Tests: `cargo test --lib`; `cargo test --test e2e`.
  - Suite label `pE.2`.
- [x] **E3 The moves on the lattice.** *statistical.* Done: commit e16cd24, suite `pE.3`. Against `pD.1`: MD ×1.05–1.17, MC ×1.06–1.24 on every level; every average within 0.00σ. The translation, the CFC fractional translation and the initial relaxation step take `ParticleStore::displaced` (the branchless drift, crossings from the carry) and probe their lattice points (`epart_at`); `coordination_trial_move` takes lattice points (`coordination/mod.rs`, beyond the list); `random_displacement` lost its unused squared step. Insertions keep their uniform Cartesian draw: the probe (`lattice_point`) and the store (`push`) take the same position to the same lattice point, so an inserted particle sits exactly where it was probed; a draw of lattice points would differ only at the 2^-53 level and needs a second insertion path, so `random.rs`, `widom.rs`, `gibbs_swap.rs` and `reaction.rs` did not change. `wrap_into_box` remains for the tests only; the `rem_euclid` of the Kick dimer placement at the initialization and of the stencil's cell indices are no per-step position wraps.
  - Translation: the trial is `q + round(u delta / s)` per axis, the
    crossings from the carry (`random_displacement` returns the lattice
    trial). Insertions (Widom, Gibbs swap, reaction, the initialization):
    a uniform random lattice point.
  - Files: `moves/translation.rs`, `moves/cfc/mod.rs`,
    `moves/gibbs_swap.rs`, `moves/reaction.rs`, `random.rs`,
    `sampling/widom.rs`, `simulation/init.rs`,
    `system/particle_store.rs`.
  - Tests: `cargo test --lib`; `cargo test --test e2e`.
  - Suite label `pE.3`.
- [x] **E4 Part E summary.** Done: suite `partE` (commit e16cd24, identical to `pE.3`), NVE drift, profile. Against `pD.1`/`partC`: MD ×1.06–1.17, MC ×1.07–1.23 on every level; against `baseline`: MD ×2.71/1.38/1.28/1.32 with sampling and ×3.08/1.41/1.33/1.31 without, MC ×2.0–4.4. LAMMPS CSVR is 0.83–1.21× as fast with sampling and 1.29–1.51× without. NVE at 5 fs, 13 seeds: drift −0.014 ± 0.007 K per atom per ns against +0.005 ± 0.007 for `pD.1`, the same spread over the seeds: no measurable change. Profile: the force pass 77.8%, RDF 8.3%, setup 4.8%, rebuilds 4.5%, `kick_drift` 1.7%.
  - Suite label `partE`, `results.md`, STATUS.
  - The NVE energy drift of the final code (argon N=1000, dt 1 and
    5 fs, 100 000 steps, 3 seeds) against `pD.1`.
  - One profile of MD N=5000.

**STOP: report Part E. Part G starts only after the go.**

### Part G: scored items #5, #10 and #11 on the Part E code (branch `perf-part-g`, from `perf-part-e`)

Added 2026-10-15 at the user's request (go given with it): the scored
items #5, #10 and #11 of `README.md`, on the code of Part E (Part F, on
`perf-part-f` and `perf-part-f2-axes`, is not part of it). The suite ran
on the shared c109 without `--exclusive`, each label next to a rerun of
the `partE` binary on the other cores (`CORES`).

- [-] **G1 Energy and virial only on sample steps (#5).** Dropped: the
  upper bound is too small. An uncommitted build without the energy and
  virial sums of the list force pass (`x5-noenergy`, against `partE-r4`)
  ran MD ×1.01–1.02 at N=5000 and 10000 and ×0.96–1.08 at N=1000–2000
  (noise); the virial is the force coefficient's intermediate, so only
  the energy term and two sums go. Doing it for real would also change
  the console block averages, which read the energy and the virial after
  every cycle (`BlockAverages::add`), as does `check_state`.
- [x] **G2 One walk for the old and the new probe (#10).** *identical.*
  Done: commit 3cbf3a1, suite `pG.1` (against `partE-r7`). The setup's
  initial relaxation is 50 N trial moves with two probe walks each; at
  MD N=5000 it was 72% of a 100-step run (`--features profiling`: the
  probes 51%, the list rebuilds 19%). `System::epart_old_new` sums both
  probes in one walk at the list and the full-scan level (the grid level
  and fractional molecules keep two walks); `Ensemble::init` and the
  translation use it. The setup is ×1.24–1.35 faster (N=1000–10000, 3
  repeats, final configuration identical); the suite times the cycles
  only, so MD is unchanged. MC translations: list ×1.04–1.38, full scan
  ×1.15–1.37, grid ×1.21 at N=500 (full scan there) and ×0.97–1.01 at
  N≥1500, Widom ×1.05–1.07. Changing only the setup (`pG.10-b`, against
  `partE-r6`, cores swapped) slowed the translation's full scan
  ×0.87–0.95 (the probe walk is inlined differently with a second
  caller), so the translation uses the walk too. New test
  `the_old_new_walk_is_the_two_probes_bit_for_bit`.
- [-] **G3 Positions in a permanent contiguous or per-axis array
  (#11).** Nothing left to do: A2 made the positions one contiguous
  array, and F2 (per axis) was slower (`pF.2`, `pF.2-32`).

**STOP: report Part G. The plan ends here.**

## Not in this plan

These are candidates for later. Each needs the user to add it as a task
first.

- **The periodic shift per list entry** (scored item #6). For MD it gave
  ×2 at N=1000 and +18% at N=2000 (`MCEXP=4`). Of everything listed here
  it has the largest MD gain for the expected run sizes.
- **Energy and virial only on sample steps** (#5, dropped in G1): the per-step blow-up
  check in `md_step` needs `total_energy()`.
- **The RDF inside the force pass** (#4).
- **A half stencil for the MD rebuild** (#7).
- **Spatial sorting of the particles** (#9).
- **The setup, `Ensemble::init`**: 7–12% of short runs (#10; its probe walk in G2).
- **SIMD in the force loop** (#12), threads and ghost atoms.
- **The MC O(N²) rebuild from a half scan** (each pair once). It matters
  little after P0.4.
- **The per-cycle checkpoint copy in MD** (about 1%).
- **Profile-guided optimization:** needs `llvm-tools`, which is not
  installed.
- **Changing `SKIN_MOVES`:** measured, at most +2–4% (design note 0.4).
- **`ParticleStore::push`/`swap_remove` limited to the `system` module**
  (`pub(super)`), so that insertions and removals go through
  `System::add_particle`/`remove_particle`, which also update the
  neighbor lists.

## Found during the work

- 2026-10-14, **stale builds.** A build on c109 right after an edit on the
  login node kept the previous binary: c109's NFS attribute cache still
  had the old modification time. The first `p0.6` suite measured the
  `p0.5` binary; this was caught because the checksums were equal, and
  the suite was repeated. The build command above now runs
  `cargo clean -p mc` first and prints the checksum.
- 2026-10-14, **noise of the short runs.** After P0.3, MD at N=1000 runs
  its 5000 production steps in about 2 s. Its repeats show sporadic
  ~15% slow outliers, for any binary, even with only 10 runs on the
  node; the larger cases do not. A median of 3 can then pick up one slow
  repeat. For a doubtful MD N=1000 number, run an A/B of the two binaries
  with 5 repeats each (as done for `p0.6`). A longer production for the
  small cases would change the suite's inputs, so it needs a new
  baseline; not done.
- 2026-10-14, **dirty lists stay dirty longer (P0.4).** An insertion,
  removal or regrow dirties the list, and a dirty list rebuilds only
  once the drift budget runs out; the grid serves until then. With net
  displacements the budget runs out much later, so runs with many
  swaps or regrows walk the grid for longer stretches. The shortened
  example inputs (Gibbs, reaction Gibbs, CFC) showed no slowdown, but
  they are small. If a large run with many swaps or regrows gets slower,
  a dirty list could rebuild after a number of accepted moves instead;
  not done.
- 2026-10-15, **the samples' kinetic passes (C4).** A sample computes the
  kinetic energy three times (`kinetic_energy`, `temperature`,
  `md_pressure`, from `sampling/averages.rs` and `Ensemble::pressure`).
  They cannot reuse the value of the step within C4's files: NEMD
  changes the velocities between `md_step` and the samples (Müller-Plathe
  exchanges, eHEX), so a kinetic energy cached on `System` would go stale
  unless the store or NEMD clears it. With samples every 10 steps that is
  0.3 passes per step, about as much as C4 saved; not done.
- 2026-10-15, **the `Grid` cap still builds the list (D5).** Under
  `MaxWalkLevel` `Grid`, `ensure_neighbor_list` builds the list with the
  grid although no walk may use it. At N=500 of the suite (`mc_grid`)
  the grid does not pay, so every walk runs the full scan while the
  list is rebuilt from all pairs about 200 times; from N=1500 each grid
  rebuild also fills the unused list. Only runs capped at `Grid` pay
  for it; not changed.
- 2026-10-14, **unused return value.** `Ensemble::random_displacement`
  still returns the squared step length, which no caller uses since
  P0.4 (`translation.rs` and `cfc/mod.rs` ignore it); not removed.
  Resolved by E3 (2026-10-15), which rewrote the function.

## Design notes

### Part 0

How the experiments were measured:

- Each change was applied by
  [simple-experiments/apply.py](simple-experiments/apply.py) and
  [apply2.py](simple-experiments/apply2.py) to a copy of the tree, built
  with `target-cpu=native` and run on c109, one pinned core per run, 2
  repeats.
- The base was `main` before the `RandomGenerator` merge. The suite
  baseline on the newer `main` runs at the same speed.
- MD: the NVT argon benchmark without sampling, except where marked.
- MC: NVT argon at the same density, translations only, with a 400-cycle
  production of N=1000 and a 100-cycle production of N=5000; these
  production lengths differ from the suite's MC cases.
- Every variant's averages, RDF and MSD files were byte-identical to the
  unchanged code.

| # | Change | MD N=1000 | MD N=5000 | MD N=10000 | MC N=1000 | MC N=5000 |
|---|---|---|---|---|---|---|
| 0.1 | Kernels stored per table, dispatched once per walk | +14% | +8% | +9% | +2% alone, +9% with 0.4 | +12% with 0.4 |
| 0.2 | Cut-off test before the force update | +12% | +12% | +13% | – | – |
| 0.3 | Minimum image with selects | +41–56% (noisy repeats) | +4% | +4% | +82% | +2% |
| 0.4 | MC rebuilds on the net displacement | – | – | – | ×2.5 | ×2.1 |
| 0.5 | Box wrap early exit | +1% | +1% | +1% | 0 | 0 |
| 0.6 | RDF r² prefilter | – | +2% (with sampling) | – | – | – |
| 0.7 | Widom count outside the insertion loop | – | – | – | +2–9% (`mc_sample`, suite sizes) | – |
| | **0.1–0.6 together** | **+153%** | **+19%** | **+20%** | **×3.9** | **×2.3** |

After 0.1–0.6:

- the gap to LAMMPS without sampling shrinks from 4.3×, 1.7× and 1.75×
  to 1.7×, 1.44× and 1.46× (N = 1000, 5000, 10000);
- the MC profile (N=1000) moves from 65% rebuild and 26% energy probes
  to 18% rebuild and 67% energy probes.

**0.1 Kernels stored per table (the LAMMPS storage).**

- **Why it is safe.** `ForceField::combine` panics on mixed potential
  types, so every `PairTable` holds one kernel type. That is LAMMPS' case:
  one pair style per run, with per-type-pair arrays and one row per i.
- **The cost today.** The table stores `Vec<PairPotential>`, an enum per
  entry. Every pair or candidate:
  - loads both species (inside the 96 B `Particle`);
  - indexes `i * n + j` with a bounds check;
  - matches on the enum.
- **The new storage:**

  ```rust
  pub struct PairTable { nspecies: usize, kernels: Kernels }
  pub enum Kernels {
      LennardJones(Vec<LjKernel>), WangFrenkel(Vec<WfKernel>),
      Morse(Vec<MorseKernel>), Kick(Vec<KickKernel>),
  }
  pub trait Kernel {
      fn virial_energy(&self, r2: f64) -> (f64, f64);
      fn forces_virial_energy(&self, r2: f64) -> (f64, f64, f64);
  }
  ```

- **The cold paths** (cut-offs, tails, the CFC soft core, reactions,
  tests) use `pair(i, j)` and `iter()`. These return a borrowed
  `PairRef<'_>` (an enum of references) with today's method names
  (P0.1a).
- **The hot walks** (`compute_forces`, `etot`, `epart_wholes`) go through
  one `match` in a macro (P0.1b):

  ```rust
  dispatch_kernels!(table, |kernel_of| { /* walk… kernel_of(si, sj).virial_energy(r2) … */ })
  ```

  The macro expands the body per kernel type, and per type once for one
  species (`kernel_of` ignores its arguments, so no species load) and
  once for several (`&v[si * n + sj]`).
- `probe_wholes` with its `impl Fn(&PairPotential, f64)` (the CFC soft
  core) stays on the cold path.
- The experiment covered the single-species LJ path only. With several
  species the species loads remain, so the gain will be smaller.

**0.2 Cut-off test before the force update.**

- The MD list reaches cut-off + skin = 10.5 Å, so 1 − (8.5/10.5)³ = 47%
  of its pairs lie beyond the cut-off.
- The kernel returns zeros for them, but `compute_forces` still
  multiplies and adds them into `forces[i]` and `forces[j]`. The
  compiler cannot drop that, because adding `0.0 * r` is not provably a
  no-op in floating point. LAMMPS skips them with `if (rsq < cutsq)`.
- The change is the one in task P0.2.

**0.3 Minimum image with selects.**

- **The problem.** `displacement` branches twice per axis on `|d| > L/2`.
  These branches are unpredictable whenever many pairs cross a box face:
  - small boxes, where the crossing fraction scales as r_list/L;
  - full O(N²) scans, where half the pairs cross on each axis.
- **The change**, bit-identical to the branches in every case
  (including ±0):

  ```rust
  let x = a[k] - b[k];
  let lo = if x > half { bl[k] } else { 0.0 };
  let hi = if x < -half { bl[k] } else { 0.0 };
  d[k] = x - (lo - hi);
  ```

- **Avoid the int→float form**
  (`x - L * (f64::from(u8::from(x > half)) - …)`). It loses 5–8% at
  large N; the select form loses nowhere.

**0.4 MC list freshness from the net displacement.**

- **The cause.**
  - `note_accepted_move` adds every accepted step length to the moved
    particle's counter. The list rebuilds as soon as one counter passes
    the threshold (3 full-size moves), which the most-moved of N
    particles reaches within a few cycles.
  - When the cell stencil wraps the box (fewer than 6 cells per axis,
    see `suite/results.md`), each rebuild scans all pairs.
  - Together: 65% of the MC time at N=1000.
- **The change.** Use the net displacement since the rebuild, as MD and
  LAMMPS do:
  - `d_i = |r_i − s·r0_i|` (minimum image), with `r0` the list's
    `rebuild_positions` and `s` its `volume_scale_since_rebuild`;
  - the running maximum is kept monotone, so it is always a valid bound;
  - the net displacement grows like √k instead of k, so rebuilds become
    rare.
- **Bookkeeping.** The experiment had translations only.
  - The callers report after the position update. `translation.rs` and
    `init.rs` report before it today; `nve_verlet.rs` (the hybrid move)
    and `ehex.rs` already report after.
  - `rebuild_positions` stays aligned with the particles:
    - `note_inserted` pushes the new position;
    - `note_removed` swap-removes its 3 entries;
    - `note_relocated` (regrow) sets the reference to the new position
      and the particle's counter to 0, because its grid cell moved with
      it.
  - A reference written after volume moves is stored as `r / s`, so
    `s · r0` stays right after later volume moves.
- **The skin.** `SKIN_MOVES = 3` stays. With 0.4, the values 1.5, 2, 3, 4
  and 6 gave 143/95, 243/181, 255/257, 262/268 and 233/245 k moves/s
  (N = 1000/5000).
- **Not worth it:** grid-only MC
  (`"NeighborList": {"MaxWalkLevel": "Grid"}`) is slower than the list:
  28k vs 65k and 59k vs 111k moves/s.

**0.5 Box wrap early exit.**

- `wrap_into_box` runs `rem_euclid` (an `fmod` call), a division and a
  `round` per coordinate, every MD step.
- A coordinate in `[0, L)` needs none of them:
  `if *x >= 0.0 && *x < bl { continue; }`. This is bit-identical.

**0.6 RDF r² prefilter.**

- Test `r2 < rmax² · (1 + 1e-9)` before the `sqrt`.
- Keep the exact `r < rmax` test after the `sqrt`, so the result is
  bit-identical.

**0.7 Widom count.**

- `Widom::sample` calls `npart_of_species(s)`, an O(N) count, once per
  insertion, which makes each sample O(N²).
- Take it once per species before the insertion loop. Nothing is
  inserted during the loop, so the result is bit-identical.

### Part A

**Principles.**

1. **One store, private arrays.** `src/system/particles.rs` holds
   `pub struct Particles`. Its fields (one `Vec` per property) are
   private. Rust privacy is per module, so no other module can index an
   array.
2. **Objects at the surface.** Other code sees:
   - `ParticleRef<'_>` (reads);
   - `ParticleMut<'_>` (setters that keep the invariants);
   - the owned value type `Particle` (moving particles in and out of a
     box).
3. **Bulk access only where it pays.** The hot loops borrow read-only
   slices (`positions()`, `species_ids()`). Writes to whole arrays happen
   only inside `particles.rs`, plus `force_view()` (A3).
4. **The layout is the module's business.** It can change by editing
   `particles.rs` alone.

`System` keeps `pub particles: Particles`: the store is public, its
arrays are not.

**A1. The arrays** (all of length N, always aligned):

| Array | From | Type | Notes |
|---|---|---|---|
| `positions` | `Particle.position` | `Vec<[f64; 3]>` | 24 B per atom. Read by every walk. |
| `velocities` | `Particle.velocity` | `Vec<[f64; 3]>` | MD and hybrid MC. |
| `images` | `Particle.image` | `Vec<[i32; 3]>` | Box crossings, for the MSD and the unwrapped output. |
| `species` | `Particle.species` | `Vec<u32>` | `species()` returns `usize`. |
| `masses` | `Particle.mass` | `Vec<f64>` | The store has no access to the components; a flat array for the integrator. |
| `forces` | `System.force` | `Vec<[f64; 3]>` | Aligned through insertion, removal and sorting. |
| `cn_old`, `cn_new` | `Particle.cn_*` | `Vec<f64>` | Kick only. |

`[f64; 3]` per atom (the LAMMPS `dbl3_t` layout) gathers one neighbor
from one cache line. Whole-array loops can treat it as a flat `&[f64]`
(`as_flattened()`).

Not in the store:

- the neighbor-structure arrays (derived, kept aligned by `note_*`);
- `fractional` (CFC, a few owned `Particle`s);
- `cn_touched`, and `etotal`/`vtotal`/`vcoord`.

**A2. API:**

| Group | Methods |
|---|---|
| `ParticleRef` | `index()`, `position()`, `velocity()`, `image()`, `mass()`, `species()`, `force()`, `cn_old()`, `cn_new()`, `unwrapped(bl)`, `to_owned() -> Particle` |
| `ParticleMut` | `set_position(p)`, `move_to(p, bl)` (wrap and image counts together), `set_velocity(v)`, `velocity_mut()`, `set_image(i)`, `set_cn_old(x)`, `set_cn_new(x)`, `as_ref()` |
| Store, per particle | `len()`, `is_empty()`, `get(i)`, `get_mut(i)`, `iter()`, `iter_mut_each(f)` |
| Store, whole particles | `push(Particle)`, `swap_remove(i) -> Particle`, `clear()`, `truncate(n)`, `From<Vec<Particle>>`, `to_vec()`, `Clone` / `clone_from` |
| Store, read-only slices | `positions()`, `velocities()`, `images()`, `species_ids()`, `masses()`, `forces()` |

The syntax is `get(i)`, because `Index` cannot return a view.

**A3. Bulk operations inside the store:**

- `scale_positions(s)`, `save_positions()`, `restore_positions(v)`: the
  volume moves;
- `save_state()`, `restore_state(..)`, `zero_velocities()`: the hybrid MC
  rejection;
- `scale_velocities(f)` and `kinetic_energy()`;
- `set_cn_old_all(&[f64])`;
- `force_view(&mut self) -> (&[[f64; 3]], &[u32], &mut [[f64; 3]])`;
- later the integrator steps (C1).

**A4. Call sites.** 238 uses of `.particles` in 30 files:

| Today | After |
|---|---|
| `sys.particles[i].position` | `sys.particles.get(i).position()` |
| `sys.particles[i].position = p` | `sys.particles.get_mut(i).set_position(p)` |
| `wrap_into_box(&mut p.position, &mut p.image, bl)` | `….get_mut(i).move_to(p, bl)` |
| `for p in &sys.particles` | `for p in sys.particles.iter()` |
| `iter_mut()` loops | a bulk method or `iter_mut_each` |
| `sys.force` | `forces()` / `force_view()` |
| `Configuration.boxes: Vec<([f64; 3], Vec<Particle>)>` | `Vec<([f64; 3], Particles)>` |
| `&[Particle]` in `neighbors/maintenance.rs` | `&[[f64; 3]]` |

- **The walk macros** hand `pi`/`pj` as `ParticleRef`.
- **Heavy files:** `coordination/mod.rs` (28 uses), `simulation/init.rs`
  (21), `neighbors/tests.rs` (20), `nemd/muller_plathe.rs` (16),
  `system/mod.rs` (15), `moves/translation.rs` (14), `energy/epart.rs`
  (13), `energy/etot.rs` (11).
- **Borrowing.** A view borrows only `sys.particles`. Copy values out
  before a `&mut self` call on `System`.

**A5. Store tests:**

- `push` / `swap_remove` keep every array aligned, including with an
  index other than the last;
- the round trips are exact (`to_owned`/`push`, `From`/`to_vec`);
- `move_to` gives the same position and image as `wrap_into_box`;
- `clone_from` equals `clone`;
- the `force_view` lengths match.

### Part B

1. **The list level only:** `pair_level(ListKind::Pair, 1.0) ==
   WalkLevel::List`. The other levels keep `walk_pairs!`.
2. **Slices once per pass:** `let (pos, spc, forces) =
   self.particles.force_view();`.
3. **Kernel dispatch** per kernel type: `list_forces::<K, HALF>`, with a
   `Kernel` trait for the kernel types (P0.1b needed none). With one
   species the kernel is fetched once; with several, the row of i is
   taken once per i and indexed by `spc[j]`. Measured in P0.1b on the
   generic walk: `dispatch_kernels!` in `compute_forces` gave +2.5% at
   N=1000 but −6% at N=2000, and a by-value kernel copy −19% to −24% at
   N=1000, so check the generated code of the hot loop (spills, if-
   converted cut-off branch) and A/B every variant at N=1000 and 2000.
4. **The i-force in registers:** add it to `forces[i]` once per i. Only
   `forces[j]` is written per pair.
5. **`HALF`:**
   - `true` (MD, `md_skin`): no `j > i` test;
   - `false` (the full list of the hybrid MC move): keeps the test.
6. **Bounds checks** (B2):
   - `assert_eq!` the slice lengths, `debug_assert!` the CSR offsets;
   - then `get_unchecked` with a `SAFETY:` comment (`rebuild` pushes only
     `j < n`), or pre-sliced slices.
7. **The minimum image stays** `displacement(pi, pj, bl)`, written so
   the per-entry shift (not in this plan) could replace that one line.

Measured before: the contiguous layout with this loop gave +15–19%
(`MCEXP=1`), and no bounds checks +7–17% (`MCEXP=8` vs `7`). Part of
that is already in P0.1b and P0.2.

### Part C

1. **`kick_drift(dt, bl)`**, one pass:
   - `v += 0.5 dt a`, then `x += v dt`;
   - the wrap by a conditional ±L with the image update, exact
     (Sterbenz), so bit-identical to `rem_euclid` for |Δx| < L per step;
   - `kick(dt)` is the second half kick.
2. **Vectorization.** The kick is a flat loop over 3N values with the
   per-atom factor `0.5 dt / (m · units)`; with one species it is an
   `axpy`. LLVM should vectorize it with AVX-512. C3 checks this rather
   than assuming it.
3. **`note_net_drift`**: squared distances against the squared
   threshold, leaving at the first atom past it.
4. **One kinetic-energy pass per step**, shared by SVR, the blow-up check
   and the samples.

Expected: Part C is the O(N) part of a step, ~3–5% of an MD run at
N ≥ 5000 and more at N = 1000.

### Part E

1. **Representation.** Per axis `k`: `q_k` an unsigned integer of `B`
   bits, the fractional coordinate `q_k / 2^B`, the position
   `x_k = q_k * s_k` with the lattice spacing `s_k = L_k / 2^B`. The
   image `n_k` (`isize`) counts the crossings; the unwrapped position is
   `(q_k + n_k 2^B) s_k`.
2. **The wrap is the overflow.** A step `dq` (signed, `|dq| < 2^(B-1)`,
   i.e. less than half a box): `(q, carry) = q.overflowing_add_signed(dq)`,
   and the image moves by the sign of `dq` when it carries. A larger step
   (a blown-up trajectory, a restart) takes a general path with a
   division.
3. **The minimum image is the wrapping difference read as signed.**
   `d_k = (qa_k.wrapping_sub(qb_k) as iB) as f64 * s_k`: in
   `[-L/2, L/2)`, exactly, with no compare, select or branch. Per axis a
   subtraction, a conversion and a multiplication; the current select
   form (P0.3) takes 6 to 7 instructions (a subtraction, two compares,
   one or two masked moves, two more subtractions; see the `pB.1`
   assembly). With `B = 32` the conversion is exact
   (`vcvtdq2pd`); with `B = 64` it rounds the difference to 53 bits of
   itself (`vcvtqq2pd`, AVX-512DQ), which is finer than the subtraction
   of two absolute `f64` coordinates today.
4. **Precision.**

   | | spacing at L = 36.8 A (N=1000) | at L = 108 A |
   |---|---|---|
   | `B = 32` | 8.6e-9 A | 2.5e-8 A |
   | `B = 64` | 2.0e-18 A | 5.9e-18 A |
   | `f64` today (half an ulp at `L`) | 3.6e-15 A | 7.1e-15 A |
   | `f32` (single-precision MD codes) | 1.9e-6 A | 3.8e-6 A |

   An MD step moves an argon atom by about 2e-3 A at 87 K and 1 fs; with
   `B = 32` the rounding of a step (at most half a spacing, 4.3e-9 A at
   N=1000) is about 2e-6 of it. E0 measures what that does to the
   energy conservation.
5. **Bit-reversible dynamics.** With integer positions and the drift
   `round(v dt / s)` (symmetric rounding), velocity Verlet is exactly
   time-reversible (Levesque and Verlet, J. Stat. Phys. 72, 519 (1993)):
   the floating-point kicks are sign-symmetric too.
6. **Volume moves.** The positions are fractional coordinates, so a
   volume move changes only the box and `s`: no scaling of the
   positions, no copy to restore on a rejection.
7. **Cells.** The cell of `q` is `(q * nc) >> B` (in a wider integer):
   exact and always in `[0, nc)`.
8. **MC proposals.** A translation adds `round(u * delta / s)` with `u`
   uniform in `[-1, 1)`: a symmetric integer step, so detailed balance
   holds on the lattice. An insertion draws a uniform lattice point.
9. **Input and output.** Positions are read and written as Cartesian
   `f64`. Reading rounds to the lattice: with `B = 32` a written position
   reads back to the same `q`; with `B = 64` to 53 bits. The images go to
   `output.h5` as 64-bit integers; files with 32-bit images still read.
10. **The box with the store.** The store converts with `s`, so it must
    see every change of the box: `System` changes the edges through one
    method that sets both, and the setters of `SimulationBox` are not
    reachable outside `system`.
11. **Expected gain.** The minimum image shrinks from 6–7 to 3
    instructions per axis, and with `B = 32` a position takes 12 bytes
    instead of 24 (at N=2000 the positions, 24 KB, then fit the 32 KB
    L1). The conversion and the multiplication cost back part of it;
    E0 measures before E1–E4 rewrite the code.
12. **MINT32** (T.-S. Lee, J. Chem. Inf. Model. 66, 4645 (2026),
    doi:10.1021/acs.jcim.5c03063, open access): the same scheme with
    `int32` on GPUs in AMBER. The box maps onto the signed 32-bit range,
    `X = round(x 2^32 / L)`; periodicity by two's-complement overflow
    ("self-wrapping", no branch divergence); the integer difference is
    exact (no cancellation) and the resolution uniform (translation
    invariant); the update `X += round(v dt S)`, rounded to nearest.
    NVE energy drift 5–10x lower than FP32, as low as FP64. An NPT move
    should change only the scale (not done there); the images are left
    to the analysis tools; the box is orthorhombic, with a triclinic
    extension in fractional coordinates. Here: 64 bits (finer than
    `f64`, E0), unsigned in `[0, L)` (the Cartesian range of the code
    stays), and the images kept by the carry.
13. **The branchless wrap.** A write of a Cartesian `x`: `t = x / L`,
    `k = floor(t)`, `q = (t - k) 2^BITS` (saturating), image `+= k`. A
    drift by `dx`: `k = round(dx / L)` whole boxes, `dq = round((dx -
    k L) / s)` (ties to even, so `-dx` gives `-dq`), `sum = q as i128 +
    dq as i128`, `q = sum as usize`, image `+= k + (sum >> BITS)`. For a
    normal step `k = 0` and `dx - k L = dx` exactly. No compare or
    branch at any step size; the float-to-integer conversions saturate
    with selects.
14. **The branchless minimum image** (design note 3) with `usize`:
    `(qa.wrapping_sub(qb) as isize) as f64 * s`, 7 instructions for the
    three axes in the E0 loop (`vpsubq`, `vcvtqq2pd`, `vmulpd` packed).
