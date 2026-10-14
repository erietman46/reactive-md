# MD performance on c109: mc vs LAMMPS vs RASPA3

These are the timings and experiments behind the question "why is our
molecular dynamics slower than LAMMPS and RASPA3?". The runs replace the
laptop numbers of [../README.md](../README.md).

## Setup

- **Node:** c109, an AMD EPYC 9754 (Zen 4c with AVX-512, 1 MB L2 per
  core, 16 MB L3 per 8-core CCX). Every run uses one core, pinned with
  `taskset`. Up to ~80 runs shared the node, at most ~3 per CCX, so the
  L3 and memory bandwidth were shared the same way for all codes.
- **System:** LJ argon with ε = 119.8 K, σ = 3.405 Å, shifted at
  8.5 Å with no tail correction. ρ = 0.02 Å⁻³ (liquid), NVT at 87.3 K,
  dt = 1 fs, 2 Å list skin with a rebuild check every step. Each run has
  1000 equilibration and 5000 production steps.
- **Sampling:** the RDF (500 bins up to 8.5 Å) and the order-n MSD
  (10 blocks × 10 elements), both every 10 steps:
  - mc: `Radial` and `Diffusion`;
  - LAMMPS: `compute rdf` with `fix ave/time`, and OCTP `fix ordern`
    (the same order-n algorithm as ours);
  - RASPA3: `ComputeConventionalRDF` and `ComputeMSD`.
- **Binaries:**
  - `lmp_avx512 -sf omp -pk omp 1` (GCC 13, OPENMP package, one thread);
  - `raspa3_3.1.0_avx512`;
  - mc, built on c109 three ways: `default` (the release profile),
    `native` (`-C target-cpu=native`, i.e. znver4 with AVX-512) and
    `native-lto` (`native` plus `CARGO_PROFILE_RELEASE_LTO=fat`).
- **Rates:** production steps per second, the median of 3 runs (2 for
  the experiments). The repeats agree within 1% (LAMMPS 1000: 4%).

Files in this folder:

- [make_inputs.py](make_inputs.py) writes every input;
- [run_case.sh](run_case.sh) and [bench.sbatch](bench.sbatch) run one
  case per array task;
- [collect.py](collect.py) builds the tables;
- [force-loop-experiment.patch](force-loop-experiment.patch) is the
  throwaway `MCEXP` force loop (not for merging);
- [todo-md-force-loop.md](todo-md-force-loop.md) is the follow-up plan as
  a checklist, and [suite/](suite/) the benchmark suite it uses (MD at
  N = 1000–10000, MC at N = 250–2000, LAMMPS with CSVR), with its results
  in [suite/results.md](suite/results.md).

## 1. Benchmark: RDF + MSD sampling on

| steps/s | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| LAMMPS (`-sf omp`) | **2450** | **841** | **312** | **157** |
| mc `default` | 1067 | 504 | 197 | 95 |
| mc `native` | 1112 | 526 | 206 | 100 |
| mc `native-lto` | 1122 | 524 | 204 | 99 |
| mc `native`, no sampling | 1276 | 582 | 225 | 110 |
| RASPA3 3.1.0 | 294 | 96 | 19 | 5.0 |
| **LAMMPS / mc `native`** | 2.2× | 1.6× | 1.5× | 1.6× |
| **mc `native` / RASPA3** | 3.8× | 5.5× | 10.8× | 20× |

- **RASPA3 is slower than mc at every size, and the gap grows with N.**
  Its MD has no neighbor or cell list.
  `Interactions::computeInterMolecularGradient` is an all-pairs O(N²)
  loop. It takes 66–71% of RASPA3's production time.
  `computeMolecularPressure`, another O(N²) pass every 10 steps, takes
  10–14%. The O(N²) conventional RDF takes another 11–12%. A rigid-body
  NO_SQUISH rotation runs even for single atoms (8% at N=1000). If
  RASPA3 looked faster elsewhere, check the output frequencies of that mc
  input first: [../README.md](../README.md) measured a 3.6× slowdown from
  a trajectory and a samples row written every step.
- **Compiler flags:** `target-cpu=native` gains 4–5% at every size. Fat
  LTO adds nothing on top. PGO was not tried (`llvm-tools` is not
  installed).
- **Sampling:**
  - Ours costs 9–13% of the run. The RDF is nearly all of it (8% in the
    profile); the order-n MSD is below 0.5%.
  - LAMMPS' sampling costs 55% (N=1000) to 18% (N=10000) of its run. Its
    `compute rdf` builds its own occasional list.
  - Without sampling the gap to LAMMPS is therefore larger, see §2.

## 2. Where the time goes in mc

The profile (`--features profiling`, `native`, N=5000, sampling on, whole
run including setup):

| Part | Share |
|---|---|
| `compute_forces` (LJ kernel inlined) | 77% |
| `Radial::sample` | 7.5% |
| `Ensemble::init` (initial insertion, `epart_wholes`) | 7% |
| `VerletList::rebuild` | 3% |
| integrator, SVR, `note_net_drift`, cycle bookkeeping | ~4% |
| `Diffusion::sample` (order-n MSD) | < 0.5% |

The force pass is the gap. Both codes walk the same half list: about 48
neighbors per atom, the same skin, the same rebuild rule, and 26–30
rebuilds per 5000 steps in LAMMPS.

### Cost per pair

LAMMPS `Pair` time ÷ (steps × pairs), with no sampling:

| | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| LAMMPS ns/pair | 3.1 | 7.9 | 10.2 | 10.3 |
| mc (current) ns/pair, approx. | 13.7 | – | – | 15.9 |

The per-pair cost of both codes triples between N=1000 and N=5000. The
working set (positions, forces, neighbor list) fits in the 1 MB L2 at
1000 atoms, is borderline at 2000 and lives in L3 from 5000 on. So:

- **Small N is compute-bound.** Per-pair instructions and branch
  mispredictions decide the speed, and LAMMPS is 4.3× faster.
- **Large N is memory-bound.** Instruction count matters less, and LAMMPS
  is 1.7× faster.

### Force-loop experiments

The `MCEXP` levels of the patch, each without sampling. The forces are
bit-identical across levels: every level that computes the energy gives
the same mean production energy.

| Level | What it adds | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|---|
| 0 | current `compute_forces` | 1272 | 588 | 228 | 110 |
| 1 | positions copied to a contiguous `Vec<[f64;3]>`, i-force in registers, one specialized LJ loop (no enum dispatch, species lookup or `j > i` test per pair) | 1479 (+16%) | 677 (+15%) | 265 (+16%) | 131 (+19%) |
| 2 | 1 + branchless minimum image `d -= L·round(d/L)` | 2103 | 666 | 247 | 122 |
| 4 | 1 + **no minimum image**: positions kept relative to their image at the last rebuild (LAMMPS: `pbc()` only on reneighbor steps); the periodic shift of each list entry is stored at the rebuild | 3190 (+116%) | 802 (+18%) | 280 (+6%) | 137 (+4%) |
| 6 | 4 + loop in cell order (relabelled at each rebuild, gather/scatter every step) | 3416 | 795 | 282 | 140 |
| 7 | 6 + no energy/virial accumulation (LAMMPS skips them on non-thermo steps) | 3891 | 813 | 289 | 143 |
| 8 | 7 + no bounds checks (`get_unchecked`) | **4390** | **991** | **313** | **153** |
| | LAMMPS, no sampling | 5462 | 1221 | 385 | 192 |
| | LAMMPS, no sampling, `atom_modify sort 0 0.0` | 5057 | 1154 | 364 | 179 |

What this shows:

1. **The minimum image is the biggest single cost for small boxes.**
   - `displacement` makes three data-dependent compare-and-branch tests
     per pair. The fraction of pairs that cross a box face scales as
     r_list/L, so mispredictions are frequent in small boxes and rare in
     large ones.
   - Removing the image math (level 4) doubles the speed at N=1000 but
     gains only 4% at N=10000.
   - The branchless form (level 2) gains 42% at N=1000 but loses 7% at
     N=10000.
2. **The contiguous, specialized loop gives a steady 15–19% at all
   sizes** (level 1).
3. **Bounds checks cost 7–17%** (level 8 vs 7).
4. **Skipping the energy and virial gives 2–14%.** It matters most when
   compute-bound.
5. **Spatial sorting is worth 5–8% in LAMMPS at these sizes.** Our
   relabelled loop gains 1–7%, even after paying a gather and a scatter
   every step. The gain grows with N (≥ 10⁵ atoms).
6. **Even level 8 is 1.25× behind LAMMPS at every size.** The rest is
   outside the pair loop:
   - the gather/scatter of the experiment;
   - the per-step `rem_euclid` wrap of every coordinate (`fmod`);
   - `note_net_drift` (a minimum image and a `sqrt` per atom per step);
   - the full-stencil rebuild with a `j > i` filter (LAMMPS uses a half
     stencil): 3–4% of our time vs 1.4–1.9% of LAMMPS';
   - the kinetic energy computed several times per step (SVR, drift
     check, samples).

## 3. Design differences

| | mc | LAMMPS (`pair lj/cut/omp`, `fix nvt`) | RASPA3 (`velocityVerlet`) |
|---|---|---|---|
| Pair search | half Verlet list, CSR, built from cells of r/2 with a full stencil | half list, bins of r/2, half stencil, ghost atoms | none: O(N²) every step |
| Periodic images | minimum image per pair (branchy) | ghost atoms. `pbc()` and the ghost refresh run on rebuild steps; between rebuilds the ghosts are moved by `forward_comm` | minimum image per pair, with a `switch` on the box type |
| Position storage | `Particle` AoS, 96 B per atom | `double[N][3]`, 24 B per atom | `Atom` AoS, 128 B per atom |
| Pair loop | generic `walk_pairs!` macro, `pair(si, sj)` enum dispatch per pair, forces written to memory per pair, bounds checks | template `eval<EVFLAG,EFLAG,NEWTON>`, `_noalias` raw pointers, i-force in registers | iterator pair loop, soft-core LJ with dU/dλ per pair |
| Energy/virial | every step | only on thermo/output steps | every step, plus a full pressure pass every 10 steps |
| Atom order | insertion order, never sorted | sorted by bin every 1000 steps | insertion order |
| Wrap into box | every atom, every step (`rem_euclid`) | rebuild steps only | every step |
| RDF | half-list walk with a `sqrt` per pair | own occasional list | O(N²) |
| MSD | order-n over unwrapped positions | OCTP order-n (`fix ordern`) | order-n |

The MC performance is similar across the codes because an MC move is
dominated by one particle's energy (O(neighbors)), random numbers and
bookkeeping. None of the MD differences above apply: there is no
whole-box force pass, no per-step energy and no sorting. The gap is
specific to the tight whole-box force loop of MD.

## 4. Improvements, scored

- **Complexity:** 1 = a flag or a few lines, 5 = a refactor of the data
  model.
- **MC compatibility:**
  - *High*: shared code that MC also uses or that MC does not notice;
  - *Medium*: an MD-only fast path next to the MC path, gated on the
    half list / `md_skin`;
  - *Low*: conflicts with MC moves (insertion, removal, volume, CFC,
    hybrid MC).
- **Gains** are measured unless marked "est.".

| # | Change | Gain (MD) | Complexity | MC compat. | Notes |
|---|---|---|---|---|---|
| 1 | Build with `-C target-cpu=native` (or `x86-64-v4`, which runs on both c109 and the Cascade Lake login node) in a `.cargo/config.toml` or the job script | +4–5% | **1** | High (MC gets it too) | Fat LTO measured 0%: skip it. PGO is untested (needs `rustup component add llvm-tools`). |
| 2 | Specialized MD force loop: copy positions once per step into a contiguous `Vec<[f64;3]>`, i-force in registers, `match` on the pair kernel *outside* the loop (generic over the kernel), drop the redundant `j > i` test on the half list | +15–19% | **2** | High: a new branch inside `compute_forces` when the list is a valid half list; the MC walks are untouched | Same idea as `MCEXP=1`, about 60–100 lines |
| 3 | Bounds-check-free inner loop: slices sized up front with `assert`s, or a small audited `unsafe` block | +7–17% | **1–2** | High | Can also go into the MC probe walk later |
| 4 | Fold the RDF into the force pass on sample steps (`r2` is already there; a `sqrt` only for counted pairs), or sample it less often | ≈ +8% with sampling | **2** | High: MC keeps the separate `walk_pairs!` | MSD cost is negligible, leave it |
| 5 | Energy/virial only on sample/print steps (an `eflag` to `compute_forces`) | +2–14% | **2–3** | High (MD-only flag) | The blow-up check in `md_step` reads `total_energy()` every step. It would move to the sample steps. SVR needs only the kinetic energy. |
| 6 | No per-pair minimum image in MD: wrap positions only on rebuild steps and store a 1-byte periodic shift per list entry at the rebuild (`MCEXP=4`) | **+116%** at N=1000, +18% at 2000, +4–6% at ≥5000 | **3** | Medium: MD half list only. MC moves wrap per accepted move and probe with full lists, so they keep the minimum image. Hybrid MC needs the gate. | The MSD keeps working off `image`. The `images` bookkeeping moves to the rebuild. |
| 6b | Ghost atoms (true LAMMPS design) instead of #6 | ≈ #6 (est.) | 5 | Low: every insertion, removal, volume and CFC move would have to maintain ghosts | Not worth it on one core; #6 gets the same win |
| 6c | Branchless minimum image only (`round`, needs `native`) | +42% at N=1000, −7% at N=10000 | 1 | High (shared `displacement`) | Mixed. Only worth it when chosen by box size; #6 dominates it. |
| 7 | Cheaper rebuild: half stencil for the half list; squared distances in `note_net_drift` (no `sqrt`); the wrap moves to rebuild steps (with #6) | ≈ +2–4% (est.) | 2 | High: MC full lists unchanged | Rebuild is 3–4% of our time vs 1.4–1.9% in LAMMPS |
| 8 | One kinetic-energy pass per step, shared by SVR, the drift check and the samples | ≈ +1–2% (est.) | 1–2 | High | Mostly visible at small N |
| 9 | Spatial sort of `particles` by cell every k rebuilds | +5–8% in LAMMPS at these N, more at ≥10⁵ | 3–4 | Medium: any per-index state must follow the permutation (the MSD stored positions, Kick coordination, CFC/fractional indices, output order) | Do this after #2–#6 |
| 10 | Speed up `Ensemble::init` (initial insertion) | 7–10% of a 6000-step run, fixed cost | ? (investigate) | High (shared with MC) | Irrelevant for long production runs. Distorts short benchmarks. |
| 11 | Permanent contiguous/SoA position array in `System` instead of the per-step copy of #2 | small beyond #2 for MD; helps MC probes | 5 | High benefit, large refactor | Every `particles[i].position` user changes |
| 12 | Explicit SIMD over j (as in the LAMMPS INTEL package) | unknown, possibly 1.5–2× more (est.) | 4–5 | Medium | Beyond the comparison: LAMMPS `-sf omp` is scalar too |

### Where the easy gains are

- **Free:** #1 (`target-cpu=native`) gives ~5% with no code change.
- **Cheap, contained to `compute_forces`, MC untouched:** #2 + #3 + #5,
  together about +30–50%. This is estimated by multiplying the measured
  steps of levels 1, 7 and 8, without the sorting and the image shift.
  At N ≥ 5000 that leaves mc about 1.3–1.4× behind LAMMPS without
  sampling. With sampling on and #4 added, mc comes within about 10–20%
  of LAMMPS, because LAMMPS' samplers are expensive.
- **With sampling on:** #4 is another ~8%.
- **The one structural change worth making:** #6, an MD-only periodic
  shift per list entry. It doubles the speed of small systems (N ≲ 2000),
  where the gap to LAMMPS is currently 2–4×. It is moderate work and
  stays out of the MC code paths.
- **Later:** #9 (sorting), #11 (SoA) and #12 (SIMD) are larger refactors
  with smaller or uncertain gains at these sizes.

## Reproducing

```bash
python md-performance-report/c109/make_inputs.py larger_tests/md_bench_c109/inputs
# build on c109: default, RUSTFLAGS="-C target-cpu=native", and native + CARGO_PROFILE_RELEASE_LTO=fat,
# into larger_tests/md_bench_c109/target-{default,native,native-lto}
# cases.txt: one "<variant> <N> <rep>" per line (variants: see run_case.sh)
sbatch --array=0-71 bench.sbatch $PWD/larger_tests/md_bench_c109
python md-performance-report/c109/collect.py larger_tests/md_bench_c109/runs
```

The experiment: apply `force-loop-experiment.patch` to a copy of the
tree (`git archive HEAD | tar -x -C <dir>`), build with `native` and run
the `mc_nosample` inputs with `MCEXP=0..8`. Level 4 and above require a
valid MD half list and a single LJ species.
