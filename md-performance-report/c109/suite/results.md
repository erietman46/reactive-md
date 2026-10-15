# Benchmark suite results (c109)

## How the numbers are made

- **Node and layout:** c109 (AMD EPYC 9754, Zen 4c with AVX-512), the
  whole node reserved (`--exclusive`). All runs of one suite start at
  once, each on its own core.
- **Rates:** the production rate of each run, from its own report. The
  median over 3 repeats; ± is half the spread between them.
  - mc MD: `timesteps_per_second` (steps/s);
  - mc MC: `moves_per_second` (shown in k moves/s);
  - LAMMPS: `Performance … timesteps/s`.
- **Cases:** the systems are in [make_inputs.py](make_inputs.py): LJ
  argon at ρ = 0.02 Å⁻³ and 87.3 K, with fixed seeds.
  - MD: 1000 equilibration and 5000 production steps of 1 fs, SVR (mc)
    or `fix nve` + `fix temp/csvr` (LAMMPS), τ = 100 fs. The sampling
    variant takes the RDF and the order-n MSD every 10 steps.
  - MC: NVT, translations only. The sampling variant adds Widom and the
    RDF every cycle.
- **Running it:** [run_suite.sh](run_suite.sh) runs a suite,
  [collect.py](collect.py) makes these tables. With `--baseline` it also
  gives the speed-up and checks that every repeat's `*.production.csv`
  is byte-identical to the baseline's.

## Labels

| Label | Date | Code | Notes |
|---|---|---|---|
| `baseline` | 2026-10-14 | `main` 716b39f with `target-cpu=native` (the merge of `main` and `perf-benchmark-suite`, tree c8a3f62) | the reference of every later label |
| `lammps` | 2026-10-14 | `lmp_avx512 -sf omp -pk omp 1` (GCC 13, OPENMP), `fix nve` + `fix temp/csvr` | run once; the binary does not change |
| `w1` | 2026-10-14 | `baseline` plus the Widom count outside the insertion loop (plan item 0.7), `mc_sample` only | experiment |

## `baseline`

| MD (steps/s) | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| RDF + MSD every 10 steps | 1108 | 524 | 204 | 99 |
| no sampling | 1271 | 581 | 224 | 108 |

| MC (k moves/s) | N=250 | N=500 | N=1000 | N=2000 |
|---|---|---|---|---|
| translations | 156.5 | 107.0 | 64.5 | 122.8 |
| translations, Widom + RDF every cycle | 74.4 | 50.4 | 72.3 | 59.5 |

All repeats agree within 1%.

## `lammps` (CSVR)

| MD (steps/s) | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| RDF + MSD every 10 steps | 2481 | 845 | 313 | 158 |
| no sampling | 5526 | 1230 | 386 | 193 |

LAMMPS with CSVR runs at the speed of its Nosé–Hoover runs in
[../README.md](../README.md) (within 1%).

| LAMMPS / mc `baseline` | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| with sampling | 2.24× | 1.61× | 1.53× | 1.60× |
| no sampling | 4.35× | 2.12× | 1.72× | 1.79× |

## `w1` (experiment)

| MC, Widom + RDF (k moves/s) | N=250 | N=500 | N=1000 | N=2000 |
|---|---|---|---|---|
| rate | 76.0 | 51.4 | 76.0 | 65.1 |
| vs `baseline` | ×1.02 | ×1.02 | ×1.05 | ×1.09 |
| output | identical | identical | identical | identical |

## MC list regime of the baseline

The MC list radius is cut-off + 7√3 × the adapted maximum displacement.
Its cell grid has cells of half that radius. When fewer than 6 cells fit
per axis, the 5-cell stencil wraps the box and the rebuild scans all pairs
(O(N²)). The adapted displacement ends near 0.30–0.32 Å, and N=1000 sits
right on this edge:

| Case | max step (Å) | list radius (Å) | cells/axis | rebuild |
|---|---|---|---|---|
| `mc` N=250 | 0.322 | 11.6 | 4 | no list (it would cover > 40% of the box) |
| `mc` N=500 | 0.320 | 12.4 | 4 | O(N²) |
| `mc` N=1000 | 0.317 | 12.3 | 5 | **O(N²)** |
| `mc` N=2000 | 0.303 | 12.2 | 7 | grid |
| `mc_sample` N=1000 | 0.304 | 12.2 | 6 | **grid** |

The Widom insertions draw random numbers, so `mc_sample` ends at a
different maximum displacement than `mc`. At N=1000 this flips the
rebuild from O(N²) to the grid, which is why `mc_sample` is faster than
`mc` there. Plan item 0.4 (rebuilds on the net displacement) makes
rebuilds rare, so this edge matters much less after it.

## Part 0 runs

Each label below is the code after its task, compared with `baseline`.

### `p0.2`: P0.2, commit 1c7c32b, 2026-10-14

MD ×1.09–1.11, MC ×1.00; every case identical.

**MD, RDF + MSD every 10 steps** (steps/s, label `p0.2`)

| | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| rate | 1219 (±0%) | 572 (±0%) | 224 (±0%) | 109 (±0%) |
| vs `baseline` | ×1.10 | ×1.09 | ×1.10 | ×1.10 |
| output | identical | identical | identical | identical |

**MD, no sampling** (steps/s, label `p0.2`)

| | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| rate | 1414 (±0%) | 638 (±0%) | 247 (±0%) | 120 (±0%) |
| vs `baseline` | ×1.11 | ×1.10 | ×1.10 | ×1.11 |
| output | identical | identical | identical | identical |

**MC translations** (k moves/s, label `p0.2`)

| | N=250 | N=500 | N=1000 | N=2000 |
|---|---|---|---|---|
| rate | 156.2 (±0%) | 107.2 (±0%) | 64.5 (±0%) | 122.7 (±1%) |
| vs `baseline` | ×1.00 | ×1.00 | ×1.00 | ×1.00 |
| output | identical | identical | identical | identical |

**MC translations, Widom + RDF every cycle** (k moves/s, label `p0.2`)

| | N=250 | N=500 | N=1000 | N=2000 |
|---|---|---|---|---|
| rate | 74.5 (±0%) | 50.5 (±0%) | 72.4 (±0%) | 59.3 (±1%) |
| vs `baseline` | ×1.00 | ×1.00 | ×1.00 | ×1.00 |
| output | identical | identical | identical | identical |

### `p0.3`: P0.3, commit 0314653, 2026-10-14

Against `baseline`: MD ×2.09 (N=1000), ×1.24 (2000), ×1.13 (≥5000) without sampling; MC ×1.5–1.8 where the rebuild or probes scan all pairs, ×1.02–1.06 on the grid. Against `p0.2`: MD ×1.88 at N=1000, ×1.02–1.03 at N≥5000. Every case identical.

**MD, RDF + MSD every 10 steps** (steps/s, label `p0.3`)

| | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| rate | 2118 (±0%) | 620 (±1%) | 227 (±0%) | 111 (±0%) |
| vs `baseline` | ×1.91 | ×1.18 | ×1.11 | ×1.11 |
| output | identical | identical | identical | identical |

**MD, no sampling** (steps/s, label `p0.3`)

| | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| rate | 2654 (±0%) | 722 (±1%) | 253 (±0%) | 123 (±0%) |
| vs `baseline` | ×2.09 | ×1.24 | ×1.13 | ×1.13 |
| output | identical | identical | identical | identical |

**MC translations** (k moves/s, label `p0.3`)

| | N=250 | N=500 | N=1000 | N=2000 |
|---|---|---|---|---|
| rate | 277.4 (±0%) | 159.2 (±1%) | 116.2 (±1%) | 125.3 (±1%) |
| vs `baseline` | ×1.77 | ×1.49 | ×1.80 | ×1.02 |
| output | identical | identical | identical | identical |

**MC translations, Widom + RDF every cycle** (k moves/s, label `p0.3`)

| | N=250 | N=500 | N=1000 | N=2000 |
|---|---|---|---|---|
| rate | 136.8 (±1%) | 90.3 (±0%) | 76.8 (±0%) | 62.4 (±0%) |
| vs `baseline` | ×1.84 | ×1.79 | ×1.06 | ×1.05 |
| output | identical | identical | identical | identical |

### `p0.5`: P0.5, commit 663b4db, 2026-10-14

Against `p0.3`: MD ×1.02–1.05, MC ×0.99–1.02 (noise). Every case identical; MD N=1000 with sampling had one outlying repeat (±10%).

**MD, RDF + MSD every 10 steps** (steps/s, label `p0.5`)

| | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| rate | 2180 (±10%) | 631 (±0%) | 232 (±0%) | 114 (±0%) |
| vs `baseline` | ×1.97 | ×1.20 | ×1.14 | ×1.14 |
| output | identical | identical | identical | identical |

**MD, no sampling** (steps/s, label `p0.5`)

| | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| rate | 2782 (±0%) | 744 (±1%) | 260 (±0%) | 126 (±0%) |
| vs `baseline` | ×2.19 | ×1.28 | ×1.16 | ×1.17 |
| output | identical | identical | identical | identical |

**MC translations** (k moves/s, label `p0.5`)

| | N=250 | N=500 | N=1000 | N=2000 |
|---|---|---|---|---|
| rate | 274.8 (±1%) | 160.2 (±0%) | 118.2 (±1%) | 126.2 (±0%) |
| vs `baseline` | ×1.76 | ×1.50 | ×1.83 | ×1.03 |
| output | identical | identical | identical | identical |

**MC translations, Widom + RDF every cycle** (k moves/s, label `p0.5`)

| | N=250 | N=500 | N=1000 | N=2000 |
|---|---|---|---|---|
| rate | 137.0 (±0%) | 90.4 (±0%) | 77.1 (±0%) | 62.8 (±0%) |
| vs `baseline` | ×1.84 | ×1.80 | ×1.07 | ×1.06 |
| output | identical | identical | identical | identical |

### `p0.6`: P0.6, commit 45d4645, 2026-10-14

Against `p0.5`: MD with sampling ×1.02–1.05; the rest unchanged. Every case identical. MD N=1000 without sampling shows ×0.86 here (two slow repeats of three); an A/B run of the p0.5 and p0.6 binaries (5 repeats each) gave the same speed, 2743–2793 steps/s, with sporadic slow repeats of both. The first p0.6 run used a stale binary (see Found during the work) and was repeated.

**MD, RDF + MSD every 10 steps** (steps/s, label `p0.6`)

| | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| rate | 2286 (±0%) | 645 (±0%) | 237 (±0%) | 116 (±0%) |
| vs `baseline` | ×2.06 | ×1.23 | ×1.16 | ×1.16 |
| output | identical | identical | identical | identical |

**MD, no sampling** (steps/s, label `p0.6`)

| | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| rate | 2391 (±15%) | 724 (±2%) | 260 (±0%) | 126 (±0%) |
| vs `baseline` | ×1.88 | ×1.25 | ×1.16 | ×1.17 |
| output | identical | identical | identical | identical |

**MC translations** (k moves/s, label `p0.6`)

| | N=250 | N=500 | N=1000 | N=2000 |
|---|---|---|---|---|
| rate | 279.7 (±0%) | 161.1 (±1%) | 116.7 (±0%) | 124.9 (±0%) |
| vs `baseline` | ×1.79 | ×1.51 | ×1.81 | ×1.02 |
| output | identical | identical | identical | identical |

**MC translations, Widom + RDF every cycle** (k moves/s, label `p0.6`)

| | N=250 | N=500 | N=1000 | N=2000 |
|---|---|---|---|---|
| rate | 140.5 (±0%) | 91.0 (±0%) | 77.0 (±1%) | 62.8 (±0%) |
| vs `baseline` | ×1.89 | ×1.81 | ×1.07 | ×1.06 |
| output | identical | identical | identical | identical |

### `p0.7`: P0.7, commit 7309e59, 2026-10-14

Against `p0.6`: MC with Widom ×0.99, ×1.04, ×1.06 and ×1.10 (N = 250 to 2000); the rest unchanged. Every case identical.

**MD, RDF + MSD every 10 steps** (steps/s, label `p0.7`)

| | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| rate | 2280 (±0%) | 647 (±1%) | 236 (±0%) | 116 (±0%) |
| vs `baseline` | ×2.06 | ×1.23 | ×1.15 | ×1.16 |
| output | identical | identical | identical | identical |

**MD, no sampling** (steps/s, label `p0.7`)

| | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| rate | 2782 (±0%) | 745 (±0%) | 260 (±0%) | 126 (±0%) |
| vs `baseline` | ×2.19 | ×1.28 | ×1.16 | ×1.17 |
| output | identical | identical | identical | identical |

**MC translations** (k moves/s, label `p0.7`)

| | N=250 | N=500 | N=1000 | N=2000 |
|---|---|---|---|---|
| rate | 277.4 (±0%) | 160.3 (±0%) | 116.6 (±1%) | 125.5 (±0%) |
| vs `baseline` | ×1.77 | ×1.50 | ×1.81 | ×1.02 |
| output | identical | identical | identical | identical |

**MC translations, Widom + RDF every cycle** (k moves/s, label `p0.7`)

| | N=250 | N=500 | N=1000 | N=2000 |
|---|---|---|---|---|
| rate | 138.8 (±0%) | 94.8 (±0%) | 81.9 (±0%) | 69.2 (±0%) |
| vs `baseline` | ×1.86 | ×1.88 | ×1.13 | ×1.16 |
| output | identical | identical | identical | identical |

### `p0.1a`: P0.1a, commit 47777f7, 2026-10-14

Every case identical. Against `p0.7`: MC ×0.89–0.97 without and ×0.92–1.01 with sampling, MD ×0.97–1.08: the MC probe looks up `pair(probe, species)` per candidate instead of indexing a row; P0.1b replaces that path. Files: also `src/system/mod.rs` (`max_cutoff`); `fractional.rs`, `cfc/mod.rs`, `reaction.rs` and `input/tests.rs` compile unchanged. The `Kernel` trait is not added: the macro of P0.1b needs none (it moves to B1).

**MD, RDF + MSD every 10 steps** (steps/s, label `p0.1a`)

| | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| rate | 2418 (±0%) | 641 (±1%) | 233 (±0%) | 114 (±0%) |
| vs `baseline` | ×2.18 | ×1.22 | ×1.14 | ×1.15 |
| output | identical | identical | identical | identical |

**MD, no sampling** (steps/s, label `p0.1a`)

| | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| rate | 3011 (±15%) | 723 (±1%) | 256 (±0%) | 125 (±0%) |
| vs `baseline` | ×2.37 | ×1.24 | ×1.14 | ×1.15 |
| output | identical | identical | identical | identical |

**MC translations** (k moves/s, label `p0.1a`)

| | N=250 | N=500 | N=1000 | N=2000 |
|---|---|---|---|---|
| rate | 246.5 (±0%) | 151.3 (±0%) | 113.4 (±0%) | 122.6 (±0%) |
| vs `baseline` | ×1.58 | ×1.41 | ×1.76 | ×1.00 |
| output | identical | identical | identical | identical |

**MC translations, Widom + RDF every cycle** (k moves/s, label `p0.1a`)

| | N=250 | N=500 | N=1000 | N=2000 |
|---|---|---|---|---|
| rate | 133.1 (±0%) | 87.5 (±1%) | 82.6 (±0%) | 69.3 (±0%) |
| vs `baseline` | ×1.79 | ×1.74 | ×1.14 | ×1.17 |
| output | identical | identical | identical | identical |

### `p0.1b`: P0.1b, commit 48bfc31, 2026-10-14

Every case identical. Against `p0.7`: MC ×1.09–1.31, MC with Widom ×1.11–1.16, MD ×1.07–1.08 at N=1000 and ×0.99–1.01 elsewhere. **The force pass does not use the dispatch:** with it (A/B, 3–4 repeats), MD was +2.5% at N=1000 but −6% at N=2000; returning a kernel copy instead of a reference gave −19% to −24% at N=1000. `compute_forces` keeps the per-pair `pair()` lookup of P0.1a; the force-pass kernel handling moves to B1. Files: `potentials/mod.rs`, `etot.rs`, `epart.rs`.

**MD, RDF + MSD every 10 steps** (steps/s, label `p0.1b`)

| | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| rate | 2443 (±0%) | 650 (±1%) | 236 (±0%) | 115 (±0%) |
| vs `baseline` | ×2.21 | ×1.24 | ×1.16 | ×1.16 |
| output | identical | identical | identical | identical |

**MD, no sampling** (steps/s, label `p0.1b`)

| | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| rate | 3013 (±10%) | 743 (±1%) | 259 (±0%) | 125 (±0%) |
| vs `baseline` | ×2.37 | ×1.28 | ×1.15 | ×1.15 |
| output | identical | identical | identical | identical |

**MC translations** (k moves/s, label `p0.1b`)

| | N=250 | N=500 | N=1000 | N=2000 |
|---|---|---|---|---|
| rate | 364.5 (±0%) | 177.3 (±0%) | 126.8 (±0%) | 136.3 (±0%) |
| vs `baseline` | ×2.33 | ×1.66 | ×1.97 | ×1.11 |
| output | identical | identical | identical | identical |

**MC translations, Widom + RDF every cycle** (k moves/s, label `p0.1b`)

| | N=250 | N=500 | N=1000 | N=2000 |
|---|---|---|---|---|
| rate | 161.2 (±0%) | 105.2 (±1%) | 93.4 (±1%) | 77.8 (±1%) |
| vs `baseline` | ×2.17 | ×2.09 | ×1.29 | ×1.31 |
| output | identical | identical | identical | identical |

### `p0.4`: P0.4, commit 3d9b6e3, 2026-10-14

Against `p0.1b`: MC ×1.01 (N=250, no list), ×1.79–2.16 (N≥500); MC with Widom ×1.33–1.41 (N≥500); MD ×0.99–1.00. Every MC output identical; MD outputs differ only in the last digit (pressure, 15th significant digit) and in the noise-level Onsager column of one component (~1e-29 Å²): the initial MC relaxation of an MD run rebuilds its lists at other moments, which changes the summation order of a few energies, and MD amplifies that. Every average agrees with `baseline` to all printed digits (0.00σ): statistical gate met. Tests: `neighbors:: moves:: simulation::init` (82, with the new `counters_hold_the_net_displacement_and_rebuild_resets`, `references_follow_insertions_removals_relocations_and_rescales`, `hybrid_moves_and_regrows_keep_the_lists_exact`, `a_restore_without_notice_keeps_the_largest_counter_a_bound`), `md:: sampling::nemd`, `--test e2e mc::`. Files beyond the list: `src/neighbors/mod.rs` (the docs of the counters) and the call sites `src/md/nve_verlet.rs` and `src/sampling/nemd/ehex.rs` (`note_accepted_move` lost its distance argument). A volume move scales the largest counter instead of recomputing it from the counters: a rejected hybrid move restores positions without telling the lists. Nine shortened example inputs (Gibbs, reaction Gibbs, CFC, NPT, NVT, hybrid, Kick) ran at the speed of `p0.1b` within ±2%, `kick-morse` +39%.

**MD, RDF + MSD every 10 steps** (steps/s, label `p0.4`)

| | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| rate | 2414 (±0%) | 642 (±0%) | 233 (±0%) | 114 (±0%) |
| vs `baseline` | ×2.18 | ×1.22 | ×1.14 | ×1.15 |
| output | identical | **differs**: rep1/diffusion.production.csv, rep2/diffusion.production.csv, rep3/diffusion.production.csv | identical | **differs**: rep1/averages.production.csv, rep1/diffusion.production.csv, rep2/averages.production.csv, rep2/diffusion.production.csv, rep3/averages.production.csv, rep3/diffusion.production.csv |

**MD, no sampling** (steps/s, label `p0.4`)

| | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| rate | 2998 (±0%) | 738 (±2%) | 256 (±0%) | 124 (±0%) |
| vs `baseline` | ×2.36 | ×1.27 | ×1.14 | ×1.15 |
| output | identical | identical | identical | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv |

**MC translations** (k moves/s, label `p0.4`)

| | N=250 | N=500 | N=1000 | N=2000 |
|---|---|---|---|---|
| rate | 366.6 (±0%) | 317.5 (±0%) | 271.9 (±0%) | 294.1 (±0%) |
| vs `baseline` | ×2.34 | ×2.97 | ×4.22 | ×2.40 |
| output | identical | identical | identical | identical |

**MC translations, Widom + RDF every cycle** (k moves/s, label `p0.4`)

| | N=250 | N=500 | N=1000 | N=2000 |
|---|---|---|---|---|
| rate | 161.6 (±0%) | 139.5 (±1%) | 126.0 (±0%) | 110.0 (±1%) |
| vs `baseline` | ×2.17 | ×2.77 | ×1.74 | ×1.85 |
| output | identical | identical | identical | identical |

## Part 0 result (`part0`), commit 3d9b6e3, 2026-10-14

All of Part 0 (P0.1a–P0.7), built fresh from the committed branch
`perf-part0`; the binary equals the one of `p0.4`. The MD outputs that
differ do so in the last digits only (see `p0.4`).

**MD, RDF + MSD every 10 steps** (steps/s, label `part0`)

| | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| rate | 2413 (±0%) | 637 (±1%) | 234 (±0%) | 114 (±0%) |
| vs `baseline` | ×2.18 | ×1.21 | ×1.14 | ×1.15 |
| output | identical | **differs**: rep1/diffusion.production.csv, rep2/diffusion.production.csv, rep3/diffusion.production.csv | identical | **differs**: rep1/averages.production.csv, rep1/diffusion.production.csv, rep2/averages.production.csv, rep2/diffusion.production.csv, rep3/averages.production.csv, rep3/diffusion.production.csv |

**MD, no sampling** (steps/s, label `part0`)

| | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| rate | 2972 (±9%) | 739 (±0%) | 256 (±0%) | 124 (±0%) |
| vs `baseline` | ×2.34 | ×1.27 | ×1.14 | ×1.15 |
| output | identical | identical | identical | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv |

**MC translations** (k moves/s, label `part0`)

| | N=250 | N=500 | N=1000 | N=2000 |
|---|---|---|---|---|
| rate | 366.7 (±0%) | 318.0 (±0%) | 271.8 (±0%) | 294.0 (±0%) |
| vs `baseline` | ×2.34 | ×2.97 | ×4.21 | ×2.39 |
| output | identical | identical | identical | identical |

**MC translations, Widom + RDF every cycle** (k moves/s, label `part0`)

| | N=250 | N=500 | N=1000 | N=2000 |
|---|---|---|---|---|
| rate | 161.7 (±0%) | 141.2 (±2%) | 126.5 (±1%) | 109.8 (±0%) |
| vs `baseline` | ×2.17 | ×2.80 | ×1.75 | ×1.85 |
| output | identical | identical | identical | identical |

| LAMMPS CSVR / mc | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| with sampling: `baseline` | 2.24× | 1.61× | 1.53× | 1.60× |
| with sampling: `part0` | **1.03×** | **1.33×** | **1.34×** | **1.39×** |
| no sampling: `baseline` | 4.35× | 2.12× | 1.72× | 1.79× |
| no sampling: `part0` | **1.86×** | **1.66×** | **1.51×** | **1.56×** |

| MC, `part0` / `baseline` | N=250 | N=500 | N=1000 | N=2000 |
|---|---|---|---|---|
| translations | ×2.34 | ×2.97 | ×4.21 | ×2.39 |
| Widom + RDF | ×2.17 | ×2.80 | ×1.75 | ×1.85 |

## Part A runs

Each label below is the code after its task. The identity check is
against `part0` (the state before Part A: some MD files differ from
`baseline` since P0.4).

### `pA.1`: A1, commit dccc7e9, 2026-10-15

Against `part0`: MD ×1.00–1.01, MC ×0.99–1.07; every case identical. A
first run with views that looked their particle up by index on every
read was 26% slower for MC at N=250 (full-scan probes); `ParticleRef`
now holds its particle, found once.

**MD, RDF + MSD every 10 steps** (steps/s, label `pA.1`)

| | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| rate | 2422 (±0%) | 645 (±1%) | 235 (±0%) | 115 (±0%) |
| vs `part0` | ×1.00 | ×1.01 | ×1.01 | ×1.01 |
| output | identical | identical | identical | identical |

**MD, no sampling** (steps/s, label `pA.1`)

| | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| rate | 3007 (±0%) | 748 (±0%) | 258 (±0%) | 125 (±0%) |
| vs `part0` | ×1.01 | ×1.01 | ×1.01 | ×1.01 |
| output | identical | identical | identical | identical |

**MC translations** (k moves/s, label `pA.1`)

| | N=250 | N=500 | N=1000 | N=2000 |
|---|---|---|---|---|
| rate | 392.9 (±0%) | 317.0 (±0%) | 271.5 (±0%) | 295.6 (±0%) |
| vs `part0` | ×1.07 | ×1.00 | ×1.00 | ×1.01 |
| output | identical | identical | identical | identical |

**MC translations, Widom + RDF every cycle** (k moves/s, label `pA.1`)

| | N=250 | N=500 | N=1000 | N=2000 |
|---|---|---|---|---|
| rate | 170.8 (±0%) | 141.4 (±1%) | 125.7 (±0%) | 109.9 (±1%) |
| vs `part0` | ×1.06 | ×1.00 | ×0.99 | ×1.00 |
| output | identical | identical | identical | identical |

### `pA.2`: A2, commit 3adf247, 2026-10-15

Against `pA.1`: MD ×0.99–1.02, MC ×1.01–1.05 at N≥500, ×0.91–0.92 at
N=250; every case identical. Against `part0`: MC N=250 ×0.98. Two other
views were measured (A/B, 3 repeats): one that copies only the position
and reads the species by index, and one that holds a reference to the
position. Both were slower everywhere (MC N=1000 −16% and −19%): an
indexed species read keeps its bounds check in the hot loop even when a
single-species kernel ignores the value. The view of A2 copies the
position and the species from the zipped arrays.

**MD, RDF + MSD every 10 steps** (steps/s, label `pA.2`)

| | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| rate | 2473 (±0%) | 645 (±1%) | 237 (±0%) | 117 (±0%) |
| vs `pA.1` | ×1.02 | ×1.00 | ×1.01 | ×1.02 |
| output | identical | identical | identical | identical |

**MD, no sampling** (steps/s, label `pA.2`)

| | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| rate | 3051 (±0%) | 743 (±1%) | 260 (±0%) | 126 (±1%) |
| vs `pA.1` | ×1.01 | ×0.99 | ×1.01 | ×1.01 |
| output | identical | identical | identical | identical |

**MC translations** (k moves/s, label `pA.2`)

| | N=250 | N=500 | N=1000 | N=2000 |
|---|---|---|---|---|
| rate | 359.3 (±0%) | 324.5 (±11%) | 276.7 (±0%) | 298.9 (±0%) |
| vs `pA.1` | ×0.91 | ×1.02 | ×1.02 | ×1.01 |
| output | identical | identical | identical | identical |

**MC translations, Widom + RDF every cycle** (k moves/s, label `pA.2`)

| | N=250 | N=500 | N=1000 | N=2000 |
|---|---|---|---|---|
| rate | 156.8 (±0%) | 144.6 (±1%) | 131.6 (±0%) | 115.0 (±0%) |
| vs `pA.1` | ×0.92 | ×1.02 | ×1.05 | ×1.05 |
| output | identical | identical | identical | identical |

### `pA.3`: A3, commit bf7cd6f, 2026-10-15

Against `pA.2`: ×0.98–1.03, MC with Widom at N=500 ×0.95 (that case
ranged 131–145k moves/s over the earlier labels); every case identical.

**MD, RDF + MSD every 10 steps** (steps/s, label `pA.3`)

| | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| rate | 2478 (±0%) | 647 (±1%) | 237 (±0%) | 117 (±0%) |
| vs `pA.2` | ×1.00 | ×1.00 | ×1.00 | ×1.00 |
| output | identical | identical | identical | identical |

**MD, no sampling** (steps/s, label `pA.3`)

| | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| rate | 3056 (±15%) | 747 (±0%) | 260 (±0%) | 127 (±1%) |
| vs `pA.2` | ×1.00 | ×1.01 | ×1.00 | ×1.00 |
| output | identical | identical | identical | identical |

**MC translations** (k moves/s, label `pA.3`)

| | N=250 | N=500 | N=1000 | N=2000 |
|---|---|---|---|---|
| rate | 363.6 (±0%) | 323.0 (±0%) | 275.3 (±0%) | 298.6 (±0%) |
| vs `pA.2` | ×1.01 | ×1.00 | ×0.99 | ×1.00 |
| output | identical | identical | identical | identical |

**MC translations, Widom + RDF every cycle** (k moves/s, label `pA.3`)

| | N=250 | N=500 | N=1000 | N=2000 |
|---|---|---|---|---|
| rate | 161.1 (±0%) | 137.4 (±2%) | 129.5 (±2%) | 112.4 (±1%) |
| vs `pA.2` | ×1.03 | ×0.95 | ×0.98 | ×0.98 |
| output | identical | identical | identical | identical |

## Part A result (`partA`), commit bf7cd6f, 2026-10-15

All of Part A (A1–A3), built fresh from the committed branch
`perf-part-a`; the binary equals the one of `pA.3`. Every output is
identical to `part0`.

**MD, RDF + MSD every 10 steps** (steps/s, label `partA`)

| | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| rate | 2480 (±0%) | 642 (±1%) | 237 (±0%) | 117 (±0%) |
| vs `part0` | ×1.03 | ×1.01 | ×1.01 | ×1.03 |
| output | identical | identical | identical | identical |

**MD, no sampling** (steps/s, label `partA`)

| | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| rate | 3057 (±3%) | 749 (±0%) | 260 (±0%) | 127 (±1%) |
| vs `part0` | ×1.03 | ×1.01 | ×1.02 | ×1.02 |
| output | identical | identical | identical | identical |

**MC translations** (k moves/s, label `partA`)

| | N=250 | N=500 | N=1000 | N=2000 |
|---|---|---|---|---|
| rate | 363.7 (±0%) | 323.2 (±0%) | 275.2 (±0%) | 298.4 (±7%) |
| vs `part0` | ×0.99 | ×1.02 | ×1.01 | ×1.02 |
| output | identical | identical | identical | identical |

**MC translations, Widom + RDF every cycle** (k moves/s, label `partA`)

| | N=250 | N=500 | N=1000 | N=2000 |
|---|---|---|---|---|
| rate | 161.1 (±0%) | 143.0 (±0%) | 129.6 (±2%) | 113.3 (±0%) |
| vs `part0` | ×1.00 | ×1.01 | ×1.02 | ×1.03 |
| output | identical | identical | identical | identical |

| vs `baseline` | N=1000 / 250 | N=2000 / 500 | N=5000 / 1000 | N=10000 / 2000 |
|---|---|---|---|---|
| MD with sampling | ×2.24 | ×1.23 | ×1.16 | ×1.18 |
| MD no sampling | ×2.40 | ×1.29 | ×1.16 | ×1.17 |
| MC translations | ×2.32 | ×3.02 | ×4.27 | ×2.43 |
| MC Widom + RDF | ×2.17 | ×2.84 | ×1.79 | ×1.90 |

| LAMMPS CSVR / mc | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| with sampling: `part0` | 1.03× | 1.33× | 1.34× | 1.39× |
| with sampling: `partA` | **1.00×** | **1.32×** | **1.32×** | **1.35×** |
| no sampling: `part0` | 1.86× | 1.66× | 1.51× | 1.56× |
| no sampling: `partA` | **1.81×** | **1.64×** | **1.48×** | **1.52×** |

## Part B runs

Each label below is the code after its task, compared with `partA`.
The MD outputs change in the last digits (the force sums run in another
order), so the MD gate is statistical: a script in the work directory
(`statcmp.py`, not versioned) compares every average of the log
(`name value +/- std`) of every repeat with `partA` rep1, in units of
the larger standard deviation.

### `pB.1`: B1, commit ac9a2ce, 2026-10-15

Against `partA`: MD ×1.05/1.00/1.04/1.04 with sampling and
×1.06/0.99/1.04/1.06 without (N = 1000/2000/5000/10000); MC ×0.99–1.01,
identical. Every MD average agrees with `partA` within 0.00σ (the
largest difference: the pressure in the 13th significant digit).
Statistical gate met.

The kernel by reference against a copy (Part B design note 3), A/B on c109,
5 repeats per variant, the variants interleaved over the cores; median
steps/s against the `partA` binary:

| | MD N=1000 | MD N=2000 | no sampling N=1000 | no sampling N=2000 |
|---|---|---|---|---|
| `partA` | 2471 | 639 | 3053 | 746 |
| kernel by reference | ×1.04 | ×0.99 | ×1.05 | ×0.98 |
| kernel copy (kept) | ×1.05 | ×1.01 | ×1.06 | ×0.99 |

With the copy, the kernel constants stay in registers across the loop
(checked in the assembly of the Lennard-Jones loop); by reference, they
are loaded per pair. The cut-off test `r2 < rc2` is a branch (taken for
about half the list entries). The remaining stack reloads in the loop
are the slice pointers and lengths of the bounds checks (B2) and the
box edges.


**MD, RDF + MSD every 10 steps** (steps/s, label `pB.1`)

| | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| rate | 2606 (±8%) | 646 (±0%) | 246 (±0%) | 122 (±0%) |
| vs `partA` | ×1.05 | ×1.00 | ×1.04 | ×1.04 |
| output | **differs**: rep1/averages.production.csv, rep1/diffusion.production.csv, rep2/averages.production.csv, rep2/diffusion.production.csv, rep3/averages.production.csv, rep3/diffusion.production.csv | **differs**: rep1/averages.production.csv, rep1/diffusion.production.csv, rep2/averages.production.csv, rep2/diffusion.production.csv, rep3/averages.production.csv, rep3/diffusion.production.csv | **differs**: rep1/averages.production.csv, rep1/diffusion.production.csv, rep2/averages.production.csv, rep2/diffusion.production.csv, rep3/averages.production.csv, rep3/diffusion.production.csv | **differs**: rep1/averages.production.csv, rep1/diffusion.production.csv, rep2/averages.production.csv, rep2/diffusion.production.csv, rep3/averages.production.csv, rep3/diffusion.production.csv |

**MD, no sampling** (steps/s, label `pB.1`)

| | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| rate | 3243 (±0%) | 742 (±0%) | 270 (±0%) | 134 (±1%) |
| vs `partA` | ×1.06 | ×0.99 | ×1.04 | ×1.06 |
| output | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv |

**MC translations** (k moves/s, label `pB.1`)

| | N=250 | N=500 | N=1000 | N=2000 |
|---|---|---|---|---|
| rate | 364.2 (±0%) | 323.6 (±0%) | 275.7 (±0%) | 297.2 (±0%) |
| vs `partA` | ×1.00 | ×1.00 | ×1.00 | ×1.00 |
| output | identical | identical | identical | identical |

**MC translations, Widom + RDF every cycle** (k moves/s, label `pB.1`)

| | N=250 | N=500 | N=1000 | N=2000 |
|---|---|---|---|---|
| rate | 159.9 (±1%) | 143.7 (±0%) | 131.3 (±0%) | 114.5 (±0%) |
| vs `partA` | ×0.99 | ×1.00 | ×1.01 | ×1.01 |
| output | identical | identical | identical | identical |

### `pB.2`: B2, commit 24d4dac, 2026-10-15

Against `pB.1`: MD ×1.01–1.04, MC ×0.99–1.01; every case identical.

The forms of the bounds checks, A/B on c109 on `md_nosample`, the
variants interleaved over the cores; median steps/s against `pB.1`
(run 1: 5 repeats, run 2: 4 repeats):

| | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| `pB.1` (two checks per entry: `positions[j]`, `forces[j]`), run 2 | 3227 | 741 | 270 | 132 |
| pre-sliced `&mut forces[..n]` (one check), run 1 | ×0.99 | ×0.98 | ×0.99 | ×0.99 |
| pre-sliced, run 2 | ×0.99 | ×0.98 | ×0.98 | ×0.98 |
| `get_unchecked` (no check), run 1 | ×0.99 | ×1.02 | ×1.00 | ×1.01 |
| `get_unchecked`, run 2 | ×1.00 | ×1.02 | ×1.00 | ×1.00 |
| `assert_eq!` of the lengths (one check, kept), run 2 | ×1.02 | ×1.05 | ×1.02 | ×1.02 |

`get_unchecked` gains +0.1% to +4.2% over the pre-sliced form, below
the 5% of the task: the `unsafe` form is not kept. The slice and the
assert give the same single check per entry; with the assert, the
particle count stays in a register in the Lennard-Jones loop, with the
slice it is reloaded from the stack per entry. In the mixture loop the
assert removes the check of `species[j]` as well (checked in the
assembly).


**MD, RDF + MSD every 10 steps** (steps/s, label `pB.2`)

| | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| rate | 2626 (±0%) | 657 (±0%) | 247 (±0%) | 124 (±0%) |
| vs `pB.1` | ×1.01 | ×1.02 | ×1.01 | ×1.01 |
| output | identical | identical | identical | identical |

**MD, no sampling** (steps/s, label `pB.2`)

| | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| rate | 3278 (±0%) | 770 (±0%) | 272 (±0%) | 136 (±1%) |
| vs `pB.1` | ×1.01 | ×1.04 | ×1.01 | ×1.01 |
| output | identical | identical | identical | identical |

**MC translations** (k moves/s, label `pB.2`)

| | N=250 | N=500 | N=1000 | N=2000 |
|---|---|---|---|---|
| rate | 363.8 (±0%) | 323.5 (±0%) | 275.4 (±9%) | 298.1 (±0%) |
| vs `pB.1` | ×1.00 | ×1.00 | ×1.00 | ×1.00 |
| output | identical | identical | identical | identical |

**MC translations, Widom + RDF every cycle** (k moves/s, label `pB.2`)

| | N=250 | N=500 | N=1000 | N=2000 |
|---|---|---|---|---|
| rate | 161.6 (±0%) | 143.3 (±0%) | 129.4 (±0%) | 113.1 (±0%) |
| vs `pB.1` | ×1.01 | ×1.00 | ×0.99 | ×0.99 |
| output | identical | identical | identical | identical |

## Part B result (`partB`), commit 24d4dac, 2026-10-15

All of Part B (B1–B2), built fresh from the committed branch
`perf-part-b`; the binary equals the one of `pB.2`, and every output is
identical to `pB.2`. Against `partA`: MC identical; MD statistical, every
average within 0.00σ.


**MD, RDF + MSD every 10 steps** (steps/s, label `partB`)

| | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| rate | 2629 (±0%) | 658 (±0%) | 247 (±0%) | 124 (±0%) |
| vs `partA` | ×1.06 | ×1.02 | ×1.04 | ×1.05 |
| output | **differs**: rep1/averages.production.csv, rep1/diffusion.production.csv, rep2/averages.production.csv, rep2/diffusion.production.csv, rep3/averages.production.csv, rep3/diffusion.production.csv | **differs**: rep1/averages.production.csv, rep1/diffusion.production.csv, rep2/averages.production.csv, rep2/diffusion.production.csv, rep3/averages.production.csv, rep3/diffusion.production.csv | **differs**: rep1/averages.production.csv, rep1/diffusion.production.csv, rep2/averages.production.csv, rep2/diffusion.production.csv, rep3/averages.production.csv, rep3/diffusion.production.csv | **differs**: rep1/averages.production.csv, rep1/diffusion.production.csv, rep2/averages.production.csv, rep2/diffusion.production.csv, rep3/averages.production.csv, rep3/diffusion.production.csv |

**MD, no sampling** (steps/s, label `partB`)

| | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| rate | 3288 (±0%) | 771 (±0%) | 272 (±0%) | 134 (±0%) |
| vs `partA` | ×1.08 | ×1.03 | ×1.05 | ×1.06 |
| output | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv |

**MC translations** (k moves/s, label `partB`)

| | N=250 | N=500 | N=1000 | N=2000 |
|---|---|---|---|---|
| rate | 363.8 (±0%) | 323.9 (±0%) | 275.9 (±0%) | 298.1 (±0%) |
| vs `partA` | ×1.00 | ×1.00 | ×1.00 | ×1.00 |
| output | identical | identical | identical | identical |

**MC translations, Widom + RDF every cycle** (k moves/s, label `partB`)

| | N=250 | N=500 | N=1000 | N=2000 |
|---|---|---|---|---|
| rate | 160.9 (±1%) | 143.4 (±0%) | 129.6 (±0%) | 113.4 (±0%) |
| vs `partA` | ×1.00 | ×1.00 | ×1.00 | ×1.00 |
| output | identical | identical | identical | identical |

| vs `baseline` | N=1000 / 250 | N=2000 / 500 | N=5000 / 1000 | N=10000 / 2000 |
|---|---|---|---|---|
| MD with sampling | ×2.37 | ×1.25 | ×1.21 | ×1.24 |
| MD no sampling | ×2.59 | ×1.33 | ×1.21 | ×1.24 |
| MC translations | ×2.32 | ×3.03 | ×4.28 | ×2.43 |
| MC Widom + RDF | ×2.16 | ×2.85 | ×1.79 | ×1.91 |

| LAMMPS CSVR / mc | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| with sampling: `partA` | 1.00× | 1.32× | 1.32× | 1.35× |
| with sampling: `partB` | **0.94×** | **1.28×** | **1.27×** | **1.28×** |
| no sampling: `partA` | 1.81× | 1.64× | 1.49× | 1.52× |
| no sampling: `partB` | **1.68×** | **1.59×** | **1.42×** | **1.44×** |

### Profile of MD N=5000 (`partB`)

`--features profiling` (pprof, 997 Hz), the suite's `md` case at
N=5000 (RDF + MSD every 10 steps), one run on c109, whole run including
the setup; 26185 samples. Shares of all samples, from the flamegraph:

| Part | Share |
|---|---|
| `compute_forces` (`list_forces`, Lennard-Jones inlined) | 77.6% |
| `VerletList::rebuild` during the steps | 3.2% |
| rest of the time step (kicks, drift, wrap, `note_net_drift`, SVR) | 1.7% |
| `Radial::sample` | 7.4% |
| `Averages::sample` | 1.1% |
| `Diffusion::sample` (order-n MSD) | 0.7% |
| `Ensemble::init` (setup: insertion and MC relaxation) | 4.8% |
| `Checkpoint::update` (the per-cycle checkpoint copy) | 3.1% |
| block averages, close | 0.5% |

The force pass keeps its share of the D1 profile (77%): the passes
around it became faster as well (Part 0). The per-cycle checkpoint copy
(3.1%, "Not in this plan") is now about as large as the list rebuilds.

## Part C runs

Each label below is the code after its task, compared with `partB`.

### `pC.1`: C1, commit 5de687e, 2026-10-15

Against `partB`: MD ×1.00–1.01, MC ×0.99–1.00; every case identical.
The integrator was 1.7% of the MD N=5000 profile (`partB`), so no
visible gain was expected from the bulk methods alone.


**MD, RDF + MSD every 10 steps** (steps/s, label `pC.1`)

| | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| rate | 2619 (±0%) | 656 (±0%) | 248 (±1%) | 124 (±0%) |
| vs `partB` | ×1.00 | ×1.00 | ×1.00 | ×1.01 |
| output | identical | identical | identical | identical |

**MD, no sampling** (steps/s, label `pC.1`)

| | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| rate | 3286 (±0%) | 774 (±2%) | 274 (±0%) | 135 (±1%) |
| vs `partB` | ×1.00 | ×1.00 | ×1.01 | ×1.01 |
| output | identical | identical | identical | identical |

**MC translations** (k moves/s, label `pC.1`)

| | N=250 | N=500 | N=1000 | N=2000 |
|---|---|---|---|---|
| rate | 359.3 (±0%) | 325.4 (±0%) | 277.2 (±0%) | 299.0 (±0%) |
| vs `partB` | ×0.99 | ×1.00 | ×1.00 | ×1.00 |
| output | identical | identical | identical | identical |

**MC translations, Widom + RDF every cycle** (k moves/s, label `pC.1`)

| | N=250 | N=500 | N=1000 | N=2000 |
|---|---|---|---|---|
| rate | 159.5 (±1%) | 143.3 (±0%) | 129.8 (±0%) | 113.6 (±0%) |
| vs `partB` | ×0.99 | ×1.00 | ×1.00 | ×1.00 |
| output | identical | identical | identical | identical |

### `pC.2`: C2, commit 7ee280c, 2026-10-15

Against `pC.1`: MD ×0.99–1.00, MC ×0.99–1.01; every case identical. The
MC cases, which do not call `note_net_drift`, move by the same ±1%: no
measurable change (`note_net_drift` was 0.13% of the `partB` profile).


**MD, RDF + MSD every 10 steps** (steps/s, label `pC.2`)

| | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| rate | 2613 (±0%) | 652 (±0%) | 246 (±0%) | 123 (±0%) |
| vs `pC.1` | ×1.00 | ×0.99 | ×0.99 | ×0.99 |
| output | identical | identical | identical | identical |

**MD, no sampling** (steps/s, label `pC.2`)

| | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| rate | 3271 (±0%) | 767 (±0%) | 271 (±0%) | 134 (±1%) |
| vs `pC.1` | ×1.00 | ×0.99 | ×0.99 | ×0.99 |
| output | identical | identical | identical | identical |

**MC translations** (k moves/s, label `pC.2`)

| | N=250 | N=500 | N=1000 | N=2000 |
|---|---|---|---|---|
| rate | 364.2 (±0%) | 322.4 (±11%) | 275.1 (±0%) | 298.0 (±0%) |
| vs `pC.1` | ×1.01 | ×0.99 | ×0.99 | ×1.00 |
| output | identical | identical | identical | identical |

**MC translations, Widom + RDF every cycle** (k moves/s, label `pC.2`)

| | N=250 | N=500 | N=1000 | N=2000 |
|---|---|---|---|---|
| rate | 161.8 (±0%) | 143.3 (±1%) | 129.4 (±1%) | 113.1 (±2%) |
| vs `pC.1` | ×1.01 | ×1.00 | ×1.00 | ×0.99 |
| output | identical | identical | identical | identical |

### C3: vectorization of `kick_drift` and `kick`, commit c1b350b, 2026-10-15

No suite run (no code change). The release assembly of the library
(`--emit asm`, `target-cpu=native` on c109):

- **`Particles::kick`** is vectorized with AVX-512: 8 particles per
  iteration in `zmm` registers. The `[x, y, z]` triples are split into
  per-axis vectors with `vpermt2pd`, the accelerations are three
  `vdivpd` per 8 particles, and the leftover particles run in an
  unrolled scalar loop.
- **`Particles::kick_drift`** is scalar (`xmm`, `vdivsd`), one particle
  at a time. Two things keep it from vectorizing: the wrap's
  per-coordinate branches, with the `wrap_into_box` call for a
  coordinate one edge or more outside, and the running maximum of the
  drift.

Both keep the arithmetic of the per-particle loop: `f / (m * units)`
per component, then `0.5 * dt` times that. A per-particle factor
`0.5 dt / (m * units)` would replace three divisions by one, but it
rounds differently, so it is not byte-identical. The integrator
(`kick_drift`, `kick`, `note_net_drift`, wrap) was 1.7% of the `partB`
profile at N=5000, so vectorizing `kick_drift` could gain at most
about 1% there.

### `pC.4`: C4, commit ff4e9c9, 2026-10-15

Against `pC.2`: ×1.00 in every case; every case identical. The step
computes the kinetic energy once, the thermostat rescales it by
`alpha2`, and the blow-up check takes the rescaled value. The energy
the thermostat removes and the velocities are those of before, so the
outputs are byte-identical; only the conserved-energy sum of the check
(not written out) can differ in the last bits. The samples keep their
own passes (see the plan, "Found during the work").


**MD, RDF + MSD every 10 steps** (steps/s, label `pC.4`)

| | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| rate | 2617 (±1%) | 654 (±0%) | 247 (±0%) | 123 (±0%) |
| vs `pC.2` | ×1.00 | ×1.00 | ×1.00 | ×1.00 |
| output | identical | identical | identical | identical |

**MD, no sampling** (steps/s, label `pC.4`)

| | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| rate | 3279 (±0%) | 768 (±0%) | 272 (±0%) | 134 (±1%) |
| vs `pC.2` | ×1.00 | ×1.00 | ×1.00 | ×1.00 |
| output | identical | identical | identical | identical |

**MC translations** (k moves/s, label `pC.4`)

| | N=250 | N=500 | N=1000 | N=2000 |
|---|---|---|---|---|
| rate | 364.3 (±0%) | 323.0 (±0%) | 275.2 (±0%) | 297.5 (±6%) |
| vs `pC.2` | ×1.00 | ×1.00 | ×1.00 | ×1.00 |
| output | identical | identical | identical | identical |

**MC translations, Widom + RDF every cycle** (k moves/s, label `pC.4`)

| | N=250 | N=500 | N=1000 | N=2000 |
|---|---|---|---|---|
| rate | 161.4 (±2%) | 143.6 (±0%) | 129.8 (±0%) | 113.4 (±0%) |
| vs `pC.2` | ×1.00 | ×1.00 | ×1.00 | ×1.00 |
| output | identical | identical | identical | identical |

## Part C result (`partC`), commit ff4e9c9, 2026-10-15

All of Part C (C1–C4), built fresh from the committed branch
`perf-part-c`; the binary equals the one of `pC.4`. Every output is
identical to `partB`, and the speed is unchanged (×0.99–1.00): the O(N)
work of a step (integrator, drift check, kinetic energy) was 1.7% of the
`partB` profile at N=5000, and the bulk methods, the squared-distance
drift check and the shared kinetic-energy pass did not move it
measurably at any size.


**MD, RDF + MSD every 10 steps** (steps/s, label `partC`)

| | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| rate | 2619 (±0%) | 655 (±0%) | 247 (±0%) | 123 (±1%) |
| vs `partB` | ×1.00 | ×1.00 | ×1.00 | ×1.00 |
| output | identical | identical | identical | identical |

**MD, no sampling** (steps/s, label `partC`)

| | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| rate | 3282 (±0%) | 769 (±0%) | 272 (±0%) | 134 (±1%) |
| vs `partB` | ×1.00 | ×1.00 | ×1.00 | ×1.00 |
| output | identical | identical | identical | identical |

**MC translations** (k moves/s, label `partC`)

| | N=250 | N=500 | N=1000 | N=2000 |
|---|---|---|---|---|
| rate | 364.3 (±0%) | 322.4 (±0%) | 275.2 (±0%) | 298.0 (±0%) |
| vs `partB` | ×1.00 | ×1.00 | ×1.00 | ×1.00 |
| output | identical | identical | identical | identical |

**MC translations, Widom + RDF every cycle** (k moves/s, label `partC`)

| | N=250 | N=500 | N=1000 | N=2000 |
|---|---|---|---|---|
| rate | 161.4 (±0%) | 143.0 (±1%) | 129.7 (±0%) | 112.5 (±0%) |
| vs `partB` | ×1.00 | ×1.00 | ×1.00 | ×0.99 |
| output | identical | identical | identical | identical |

| vs `baseline` | N=1000 / 250 | N=2000 / 500 | N=5000 / 1000 | N=10000 / 2000 |
|---|---|---|---|---|
| MD with sampling | ×2.36 | ×1.25 | ×1.21 | ×1.24 |
| MD no sampling | ×2.58 | ×1.32 | ×1.21 | ×1.24 |
| MC translations | ×2.33 | ×3.01 | ×4.27 | ×2.43 |
| MC Widom + RDF | ×2.17 | ×2.84 | ×1.79 | ×1.89 |

| LAMMPS CSVR / mc | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| with sampling: `partB` | 0.94× | 1.28× | 1.27× | 1.28× |
| with sampling: `partC` | **0.95×** | **1.29×** | **1.27×** | **1.28×** |
| no sampling: `partB` | 1.68× | 1.59× | 1.42× | 1.44× |
| no sampling: `partC` | **1.68×** | **1.60×** | **1.42×** | **1.44×** |

## Suite v2: MC per walk level, every state again (D5), 2026-10-15

The first suite ran every MC case on the automatic walk level, so its
MC numbers mixed the levels by size and never timed grid-level
translations. Suite v2 (`make_inputs.py`, work directory
`larger_tests/md_bench_c109/suite-v2/`) keeps the state point (LJ argon,
87.3 K, 0.02 A^-3) and adds two translation-only series capped by the
input `NeighborList.MaxWalkLevel`: `mc_grid` (`Grid`) and `mc_fullscan`
(`FullScan`). N = 1500 replaces N = 1000, which sat on the stencil edge:
its production list (radius 12.3 A) gave 5.97 cells per axis, and the
grid pays from 6, so its rebuild mode flipped between the stencil and
all pairs with the adapted displacement.

**Walk levels, measured.** An instrumented copy of `partC` (not
committed) counted the level of every walk and the kind of every
rebuild, one run per case (whole run, equilibration included):

| Case | N=250 | N=500 | N=1500 | N=2000 |
|---|---|---|---|---|
| `mc` | full scan (list off: sphere > 40% of the box) | list, all-pairs rebuilds | list, stencil rebuilds | list, stencil rebuilds |
| `mc_grid` | full scan | full scan (grid does not pay; the list is still rebuilt) | grid (full scan early in the equilibration) | grid |
| `mc_fullscan` | full scan | full scan | full scan | full scan |
| `mc_sample` Widom | full scan | full scan | grid | grid |

Every MD case (N = 1000 to 10000, with and without sampling) runs its
force pass and its RDF on the half list, rebuilt through the stencil;
only the initial MC relaxation at N=1000 rebuilt from all pairs 5 times.
In the first suite, MC N=500 and 1000 also ran on the list (N=1000 with
mixed rebuilds), N=2000 on the list with stencil rebuilds, and the
Widom insertions on the grid from N=1000.

**Every state on suite v2.** The saved binaries of `baseline`, `part0`,
`partA`, `partB` and `partC` (the fresh builds of the first suite,
checksums as in `rerun.log`), one label after the other on the
exclusive node, then LAMMPS. Median of 3 repeats; × against `baseline`.

**MD, RDF + MSD every 10 steps** (steps/s; ×: against `baseline`)

| | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| `baseline` | 1109 | 524.5 | 204.7 | 99.5 |
| `part0` | 2414 (×2.18) | 641.9 (×1.22) | 233.3 (×1.14) | 114.1 (×1.15) |
| `partA` | 2473 (×2.23) | 648.7 (×1.24) | 236.8 (×1.16) | 117.3 (×1.18) |
| `partB` | 2622 (×2.36) | 654.2 (×1.25) | 247.3 (×1.21) | 123.5 (×1.24) |
| `partC` | 2580 (×2.33) | 653.2 (×1.25) | 246.6 (×1.20) | 123.4 (×1.24) |

Outputs: `part0` vs `baseline`: differs at N=2000, 10000; `partA` vs `part0`: identical; `partB` vs `partA`: differs at N=1000, 2000, 5000, 10000; `partC` vs `partB`: identical.

**MD, no sampling** (steps/s; ×: against `baseline`)

| | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| `baseline` | 1245 | 579.6 | 224.4 | 108.8 |
| `part0` | 2999 (×2.41) | 737.9 (×1.27) | 255.6 (×1.14) | 124.6 (×1.15) |
| `partA` | 3061 (×2.46) | 747.8 (×1.29) | 259.8 (×1.16) | 126.5 (×1.16) |
| `partB` | 3285 (×2.64) | 770.5 (×1.33) | 272.3 (×1.21) | 134.0 (×1.23) |
| `partC` | 3280 (×2.63) | 766.8 (×1.32) | 272.0 (×1.21) | 133.8 (×1.23) |

Outputs: `part0` vs `baseline`: differs at N=10000; `partA` vs `part0`: identical; `partB` vs `partA`: differs at N=1000, 2000, 5000, 10000; `partC` vs `partB`: identical.

**MC translations, list (full scan at N=250: no list)** (k moves/s; ×: against `baseline`)

| | N=250 | N=500 | N=1500 | N=2000 |
|---|---|---|---|---|
| `baseline` | 156.7 | 106.6 | 120.4 | 121.5 |
| `part0` | 362.9 (×2.32) | 319.9 (×3.00) | 290.1 (×2.41) | 293.5 (×2.42) |
| `partA` | 363.7 (×2.32) | 322.7 (×3.03) | 295.6 (×2.46) | 298.6 (×2.46) |
| `partB` | 364.1 (×2.32) | 323.6 (×3.04) | 294.9 (×2.45) | 298.3 (×2.46) |
| `partC` | 364.0 (×2.32) | 322.3 (×3.02) | 295.0 (×2.45) | 297.6 (×2.45) |

Outputs: `part0` vs `baseline`: identical; `partA` vs `part0`: identical; `partB` vs `partA`: identical; `partC` vs `partB`: identical.

**MC translations, MaxWalkLevel Grid (grid from N=1500, full scan below)** (k moves/s; ×: against `baseline`)

| | N=250 | N=500 | N=1500 | N=2000 |
|---|---|---|---|---|
| `baseline` | 156.9 | 56.8 | 58.6 | 63.0 |
| `part0` | 366.8 (×2.34) | 190.0 (×3.35) | 101.5 (×1.73) | 111.4 (×1.77) |
| `partA` | 363.7 (×2.32) | 190.9 (×3.36) | 105.7 (×1.80) | 113.9 (×1.81) |
| `partB` | 363.9 (×2.32) | 191.0 (×3.36) | 105.6 (×1.80) | 112.7 (×1.79) |
| `partC` | 364.4 (×2.32) | 190.4 (×3.35) | 105.8 (×1.80) | 113.9 (×1.81) |

Outputs: `part0` vs `baseline`: identical; `partA` vs `part0`: identical; `partB` vs `partA`: identical; `partC` vs `partB`: identical.

**MC translations, MaxWalkLevel FullScan** (k moves/s; ×: against `baseline`)

| | N=250 | N=500 | N=1500 | N=2000 |
|---|---|---|---|---|
| `baseline` | 157.0 | 80.3 | 27.4 | 20.5 |
| `part0` | 368.0 (×2.34) | 210.4 (×2.62) | 101.7 (×3.71) | 80.7 (×3.94) |
| `partA` | 364.5 (×2.32) | 210.8 (×2.63) | 102.2 (×3.73) | 80.9 (×3.95) |
| `partB` | 365.0 (×2.33) | 211.4 (×2.63) | 102.3 (×3.73) | 81.0 (×3.96) |
| `partC` | 365.4 (×2.33) | 210.9 (×2.63) | 102.2 (×3.73) | 80.9 (×3.95) |

Outputs: `part0` vs `baseline`: identical; `partA` vs `part0`: identical; `partB` vs `partA`: identical; `partC` vs `partB`: identical.

**MC translations, Widom + RDF every cycle** (k moves/s; ×: against `baseline`)

| | N=250 | N=500 | N=1500 | N=2000 |
|---|---|---|---|---|
| `baseline` | 74.4 | 50.4 | 59.0 | 59.7 |
| `part0` | 160.9 (×2.16) | 141.8 (×2.81) | 106.0 (×1.80) | 110.6 (×1.85) |
| `partA` | 161.0 (×2.16) | 142.9 (×2.83) | 110.0 (×1.86) | 113.5 (×1.90) |
| `partB` | 161.0 (×2.16) | 142.8 (×2.83) | 109.9 (×1.86) | 113.4 (×1.90) |
| `partC` | 161.7 (×2.17) | 142.8 (×2.83) | 109.9 (×1.86) | 113.4 (×1.90) |

Outputs: `part0` vs `baseline`: identical; `partA` vs `part0`: identical; `partB` vs `partA`: identical; `partC` vs `partB`: identical.

LAMMPS / mc, md: N=1000: 2.25 / 1.03 / 1.01 / 0.95 / 0.97, N=2000: 1.61 / 1.32 / 1.30 / 1.29 / 1.29, N=5000: 1.53 / 1.34 / 1.32 / 1.27 / 1.27, N=10000: 1.59 / 1.38 / 1.35 / 1.28 / 1.28

LAMMPS / mc, md_nosample: N=1000: 4.44 / 1.84 / 1.81 / 1.68 / 1.69, N=2000: 2.12 / 1.67 / 1.65 / 1.60 / 1.60, N=5000: 1.72 / 1.51 / 1.49 / 1.42 / 1.42, N=10000: 1.77 / 1.55 / 1.52 / 1.44 / 1.44

The `part0` MD differences are the last-digit changes of P0.4, `partB`'s
the force summation order of B1 (both statistical, see above).

| LAMMPS CSVR / mc | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| with sampling: `baseline` | 2.25× | 1.61× | 1.53× | 1.59× |
| with sampling: `partC` | **0.97×** | **1.29×** | **1.27×** | **1.28×** |
| no sampling: `baseline` | 4.44× | 2.12× | 1.72× | 1.77× |
| no sampling: `partC` | **1.69×** | **1.60×** | **1.42×** | **1.44×** |

What suite v2 adds:

- **Every MC level gains, all of it from Part 0.** Against `baseline`:
  list ×2.3–3.0, grid ×1.8 (N=1500, 2000), full scan ×2.3–4.0. Parts A,
  B and C move MC by at most 2%, as before.
- **The levels at equal N (`partC`).** At N=1500 the list runs 295k
  moves/s, the grid 106k and the full scan 102k: the grid barely beats
  the full scan there. At N=2000: list 298k, grid 114k, full scan 81k.
  A translation on the grid walks 125 cells of about 5 particles, on the
  list about 160 neighbors.
- **The unused list under the `Grid` cap** costs 10% at N=500: `mc_grid`
  runs the full scan at 190k moves/s while rebuilding a list it never
  walks, `mc_fullscan` 211k (see the plan, "Found during the work").
- **MD and the first suite agree**: the MD rates of v2 match the first
  suite's within 1% for every label and size, except `baseline` without
  sampling at N=1000 (−2.0%) and `partC` with sampling at N=1000
  (−1.5%), the noisy short case.

## Part D runs (suite v2)

### `pD.1`: D1, commit 2a3529e, 2026-10-15

The rename of `Particles` to `ParticleStore`. Against `partC` (suite
v2): ×0.99–1.01, every case identical. The binary differs from
`partC`'s (`77ca182c…`): the symbol names changed.


**MD, RDF + MSD every 10 steps** (steps/s, label `pD.1`)

| | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| rate | 2560 (±1%) | 654 (±0%) | 247 (±0%) | 123 (±0%) |
| vs `partC` | ×0.99 | ×1.00 | ×1.00 | ×1.00 |
| output | identical | identical | identical | identical |

**MD, no sampling** (steps/s, label `pD.1`)

| | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| rate | 3275 (±1%) | 768 (±0%) | 272 (±0%) | 135 (±0%) |
| vs `partC` | ×1.00 | ×1.00 | ×1.00 | ×1.01 |
| output | identical | identical | identical | identical |

**MC translations, list (full scan at N=250: no list)** (k moves/s, label `pD.1`)

| | N=250 | N=500 | N=1500 | N=2000 |
|---|---|---|---|---|
| rate | 364.8 (±3%) | 322.8 (±0%) | 294.9 (±0%) | 297.9 (±0%) |
| vs `partC` | ×1.00 | ×1.00 | ×1.00 | ×1.00 |
| output | identical | identical | identical | identical |

**MC translations, MaxWalkLevel Grid (grid from N=1500, full scan below)** (k moves/s, label `pD.1`)

| | N=250 | N=500 | N=1500 | N=2000 |
|---|---|---|---|---|
| rate | 364.2 (±0%) | 190.5 (±0%) | 105.6 (±0%) | 113.1 (±1%) |
| vs `partC` | ×1.00 | ×1.00 | ×1.00 | ×0.99 |
| output | identical | identical | identical | identical |

**MC translations, MaxWalkLevel FullScan** (k moves/s, label `pD.1`)

| | N=250 | N=500 | N=1500 | N=2000 |
|---|---|---|---|---|
| rate | 365.3 (±0%) | 210.9 (±0%) | 102.2 (±0%) | 81.1 (±0%) |
| vs `partC` | ×1.00 | ×1.00 | ×1.00 | ×1.00 |
| output | identical | identical | identical | identical |

**MC translations, Widom + RDF every cycle** (k moves/s, label `pD.1`)

| | N=250 | N=500 | N=1500 | N=2000 |
|---|---|---|---|---|
| rate | 161.7 (±0%) | 143.1 (±1%) | 109.8 (±0%) | 113.2 (±0%) |
| vs `partC` | ×1.00 | ×1.00 | ×1.00 | ×1.00 |
| output | identical | identical | identical | identical |

## Part E runs (suite v2)

### E0: integer minimum image, `B = 32` and `B = 64` (experiment), 2026-10-15

A copy of `perf-part-d` (`larger_tests/md_bench_c109/suite-v2/e0/src-e0`,
not committed), compiled three ways: unchanged (`f64`, the `pD.1`
binary), `--cfg e0_b32` and `--cfg e0_b64`. In the two fixed-point
builds the store keeps a fixed-point copy of the positions:

- MD: the copy is made at the start of every force pass (an O(N) cost
  the full design does not have), and the list force loop takes the
  minimum image from it, `(qi.wrapping_sub(qj) as iB) as f64 * s`;
- MC: the copy is kept up to date on every accepted move, and the
  list-level probe of the translations reads it (the probe position
  quantized once);
- `B = 32` also snaps the stored positions to the lattice (in the
  drift and on every write), so its trajectories are those of positions
  stored as `u32`. `B = 64` is finer than `f64` and changes nothing
  there.

**Speed**, A/B on c109, 5 repeats per variant, variants interleaved over
the cores; median against `f64`. Run 2 (105 runs, every other core):

| | MD no sampling N=1000 | N=2000 | N=5000 | N=10000 | MC list N=500 | N=1500 | N=2000 |
|---|---|---|---|---|---|---|---|
| `f64` | 3274 | 767 | 272 | 133.4 | 322.5 | 294.5 | 298.0 |
| `B = 32` | ×1.15 | ×1.10 | ×1.10 | ×1.11 | ×1.04 | ×1.07 | ×1.07 |
| `B = 64` | ×1.05 | ×1.12 | ×1.11 | ×1.11 | ×1.04 | ×1.07 | ×1.07 |

Run 1 (180 runs, every core busy, slower and noisier) gave the same
picture: MD with sampling ×1.10–1.11 (`B = 32`) and ×1.02–1.14
(`B = 64`), MD without ×1.08–1.15 and ×1.06–1.11, MC on the list
×1.04–1.07 for both; the MC full scan, which the prototype does not
change, ×1.01 (the cost of keeping the copy).

**The generated code** of the Lennard-Jones loop (`--emit asm`): the
minimum image of the three axes takes 13 instructions in `f64` (the
select form, x and y packed: a subtraction, two compares, a masked move,
a masked and a plain subtraction; z the same in scalar with one more
masked move), with the box edges and `rc2` reloaded from the stack per
entry. `B = 32`: 8 instructions (`vmovq`, `vpsubd`, `vcvtdq2pd`,
`vmulpd` for x and y; `movl`, `subl`, `vcvtsi2sd`, `vmulsd` for z), the
constants in registers. `B = 64`: 7 (`vpsubq` with a memory operand,
`vcvtqq2pd`, `vmulpd`; `movq`, `subq`, `vcvtsi2sd`, `vmulsd`).

**Precision**: NVE argon N=1000 (87.3 K, 2000 thermostatted equilibration
steps), 100 000 production steps at dt 1 fs and 5 fs, 3 seeds; the
conserved energy `H = U + K` every 100 steps, its linear drift and its
rms about the fit:

| variant | dt | seed | drift (K per atom per ns) | rms of H about the fit (K per atom) | mean T (K) |
|---|---|---|---|---|---|
| f64 | 1 fs | 1 | -0.0060 | 0.00025 | 91.61 |
| f64 | 1 fs | 2 | -0.0098 | 0.00024 | 86.34 |
| f64 | 1 fs | 3 | -0.0042 | 0.00022 | 85.97 |
| f64 | 5 fs | 1 | -0.0004 | 0.00319 | 91.41 |
| f64 | 5 fs | 2 | -0.0051 | 0.00292 | 86.37 |
| f64 | 5 fs | 3 | -0.0038 | 0.00252 | 85.91 |
| b32 | 1 fs | 1 | +0.0362 | 0.00021 | 91.26 |
| b32 | 1 fs | 2 | +0.0065 | 0.00020 | 86.31 |
| b32 | 1 fs | 3 | -0.0112 | 0.00036 | 85.96 |
| b32 | 5 fs | 1 | -0.0076 | 0.00401 | 91.29 |
| b32 | 5 fs | 2 | -0.0174 | 0.00360 | 86.35 |
| b32 | 5 fs | 3 | -0.0065 | 0.00406 | 85.93 |
| b64 | 1 fs | 1 | -0.0188 | 0.00023 | 91.33 |
| b64 | 1 fs | 2 | +0.0022 | 0.00028 | 86.33 |
| b64 | 1 fs | 3 | +0.0065 | 0.00020 | 85.96 |
| b64 | 5 fs | 1 | +0.0112 | 0.00466 | 91.38 |
| b64 | 5 fs | 2 | -0.0193 | 0.00300 | 86.41 |
| b64 | 5 fs | 3 | -0.0190 | 0.00431 | 85.87 |

Every variant drifts by at most 0.04 K per atom per ns (under 5e-4 kT
per ns) with the same rms. `B = 64` adds no rounding at the precision of
`f64`, yet scatters as much as `B = 32`: the differences between the
variants are those of different (chaotic) trajectories, not a cost of
the lattice. The lattice of `B = 32` has no measurable effect on the
energy conservation here.

**Tests on the prototypes** (`energy::forces moves::translation md::`):
`B = 64` passes all but one, which compares two stores with `==` and
sees the prototype's copy. `B = 32` fails three more, all through the
lattice spacing of 5e-9 A: a finite-difference step of 1e-5 A, a pair
placed at r = 3.0 A (not a lattice point) checked to 1e-9, and the
running energy of the Kick test, where the prototype evaluates the
coordination of the unsnapped trial position. The full design would
generate trials on the lattice (E4); the other two need tests written
for the lattice.

**What E0 says for the decision:**

- The integer minimum image gains about 10% in MD at every size and
  4–7% in MC on the list, with either width; the prototype still pays an
  O(N) conversion per force pass.
- `B = 64` (`u64`, `usize` here) is as fast as `B = 32` within the
  noise (B = 32 ahead at MD N=1000, B = 64 at N=2000), keeps every
  position at least as precise as `f64` today, keeps the tests with
  exact coordinates, and reads restart files to `f64` precision.
- `B = 32` halves the position array (12 bytes per particle), which
  shows nowhere in these sizes, and needs the tests written for its
  lattice.

### `pE.1`: E1, commit 6ff2fad, 2026-10-15

The store keeps `usize` lattice points and `isize` images; the drift,
every write and the minimum image of the list force loop and of the
neighbor maintenance are branchless integer arithmetic. Against `pD.1`
(suite v2): MD ×1.06/1.11/1.05/1.05 with sampling and
×1.08/1.15/1.10/1.06 without (N = 1000/2000/5000/10000); MC ×0.55–0.82
on every level. The MC walks still read Cartesian positions: every
candidate converts its lattice point (three conversions, products and
minimums), which E2 removes. Every average agrees with `pD.1` within
0.00σ (MC in the 13th significant digit: the 64-bit lattice is finer
than `f64`, so most trajectories keep their acceptance decisions).


**MD, RDF + MSD every 10 steps** (steps/s, label `pE.1`)

| | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| rate | 2710 (±0%) | 727 (±0%) | 260 (±0%) | 130 (±0%) |
| vs `pD.1` | ×1.06 | ×1.11 | ×1.05 | ×1.05 |
| output | **differs**: rep1/averages.production.csv, rep1/diffusion.production.csv, rep2/averages.production.csv, rep2/diffusion.production.csv, rep3/averages.production.csv, rep3/diffusion.production.csv | **differs**: rep1/averages.production.csv, rep1/diffusion.production.csv, rep2/averages.production.csv, rep2/diffusion.production.csv, rep3/averages.production.csv, rep3/diffusion.production.csv | **differs**: rep1/averages.production.csv, rep1/diffusion.production.csv, rep2/averages.production.csv, rep2/diffusion.production.csv, rep3/averages.production.csv, rep3/diffusion.production.csv | **differs**: rep1/averages.production.csv, rep1/diffusion.production.csv, rep2/averages.production.csv, rep2/diffusion.production.csv, rep3/averages.production.csv, rep3/diffusion.production.csv |

**MD, no sampling** (steps/s, label `pE.1`)

| | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| rate | 3533 (±0%) | 884 (±0%) | 301 (±0%) | 143 (±0%) |
| vs `pD.1` | ×1.08 | ×1.15 | ×1.10 | ×1.06 |
| output | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv |

**MC translations, list (full scan at N=250: no list)** (k moves/s, label `pE.1`)

| | N=250 | N=500 | N=1500 | N=2000 |
|---|---|---|---|---|
| rate | 239.3 (±0%) | 251.6 (±0%) | 240.3 (±0%) | 240.9 (±0%) |
| vs `pD.1` | ×0.66 | ×0.78 | ×0.81 | ×0.81 |
| output | identical | identical | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv |

**MC translations, MaxWalkLevel Grid (grid from N=1500, full scan below)** (k moves/s, label `pE.1`)

| | N=250 | N=500 | N=1500 | N=2000 |
|---|---|---|---|---|
| rate | 239.4 (±0%) | 128.2 (±0%) | 84.7 (±0%) | 92.7 (±0%) |
| vs `pD.1` | ×0.66 | ×0.67 | ×0.80 | ×0.82 |
| output | identical | identical | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv |

**MC translations, MaxWalkLevel FullScan** (k moves/s, label `pE.1`)

| | N=250 | N=500 | N=1500 | N=2000 |
|---|---|---|---|---|
| rate | 239.8 (±0%) | 135.3 (±0%) | 57.4 (±0%) | 44.6 (±0%) |
| vs `pD.1` | ×0.66 | ×0.64 | ×0.56 | ×0.55 |
| output | identical | identical | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv | identical |

**MC translations, Widom + RDF every cycle** (k moves/s, label `pE.1`)

| | N=250 | N=500 | N=1500 | N=2000 |
|---|---|---|---|---|
| rate | 118.8 (±0%) | 105.2 (±0%) | 87.9 (±0%) | 92.5 (±0%) |
| vs `pD.1` | ×0.73 | ×0.74 | ×0.80 | ×0.82 |
| output | identical | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv | identical | identical |

### `pE.2`: E2, commit 8c2f119, 2026-10-15

Every particle-particle distance takes the integer minimum image: the
probe and pair walks hand lattice points, the cell grid is
`(q nc) >> 64`, and a probe at a Cartesian position is turned into a
lattice point once. Against `pD.1`: MD ×1.17/1.11/1.05/1.05 with
sampling and ×1.17/1.11/1.09/1.04 without; MC on the list
×1.04/1.04/1.09/1.08, on the grid ×1.04/1.03/1.18/1.14 (full scan
below N=1500), on the full scan ×1.03–1.05, with Widom ×1.03–1.08.
Against `pE.1`: MC ×1.30–1.92, MD ×0.97–1.10. No case is slower than
`pD.1`, so E1 meets the speed rule here. Every average agrees with
`pD.1` within 0.00σ.


**MD, RDF + MSD every 10 steps** (steps/s, label `pE.2`)

| | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| rate | 2993 (±1%) | 722 (±0%) | 260 (±0%) | 129 (±0%) |
| vs `pD.1` | ×1.17 | ×1.11 | ×1.05 | ×1.05 |
| output | **differs**: rep1/averages.production.csv, rep1/diffusion.production.csv, rep2/averages.production.csv, rep2/diffusion.production.csv, rep3/averages.production.csv, rep3/diffusion.production.csv | **differs**: rep1/averages.production.csv, rep1/diffusion.production.csv, rep2/averages.production.csv, rep2/diffusion.production.csv, rep3/averages.production.csv, rep3/diffusion.production.csv | **differs**: rep1/averages.production.csv, rep1/diffusion.production.csv, rep2/averages.production.csv, rep2/diffusion.production.csv, rep3/averages.production.csv, rep3/diffusion.production.csv | **differs**: rep1/averages.production.csv, rep1/diffusion.production.csv, rep2/averages.production.csv, rep2/diffusion.production.csv, rep3/averages.production.csv, rep3/diffusion.production.csv |

**MD, no sampling** (steps/s, label `pE.2`)

| | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| rate | 3830 (±0%) | 855 (±0%) | 297 (±1%) | 141 (±0%) |
| vs `pD.1` | ×1.17 | ×1.11 | ×1.09 | ×1.04 |
| output | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv |

**MC translations, list (full scan at N=250: no list)** (k moves/s, label `pE.2`)

| | N=250 | N=500 | N=1500 | N=2000 |
|---|---|---|---|---|
| rate | 379.3 (±0%) | 334.2 (±0%) | 321.2 (±0%) | 320.5 (±0%) |
| vs `pD.1` | ×1.04 | ×1.04 | ×1.09 | ×1.08 |
| output | identical | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv |

**MC translations, MaxWalkLevel Grid (grid from N=1500, full scan below)** (k moves/s, label `pE.2`)

| | N=250 | N=500 | N=1500 | N=2000 |
|---|---|---|---|---|
| rate | 379.6 (±0%) | 196.3 (±0%) | 124.3 (±0%) | 129.3 (±0%) |
| vs `pD.1` | ×1.04 | ×1.03 | ×1.18 | ×1.14 |
| output | identical | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv |

**MC translations, MaxWalkLevel FullScan** (k moves/s, label `pE.2`)

| | N=250 | N=500 | N=1500 | N=2000 |
|---|---|---|---|---|
| rate | 381.0 (±0%) | 218.3 (±0%) | 107.0 (±0%) | 85.5 (±0%) |
| vs `pD.1` | ×1.04 | ×1.03 | ×1.05 | ×1.05 |
| output | identical | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv |

**MC translations, Widom + RDF every cycle** (k moves/s, label `pE.2`)

| | N=250 | N=500 | N=1500 | N=2000 |
|---|---|---|---|---|
| rate | 165.7 (±0%) | 146.9 (±0%) | 118.4 (±0%) | 120.6 (±0%) |
| vs `pD.1` | ×1.03 | ×1.03 | ×1.08 | ×1.06 |
| output | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv | identical | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv | identical |

### `pE.3`: E3, commit e16cd24, 2026-10-15

The translation, the translation of a CFC fractional molecule and the
initial overlap relaxation step on the lattice (`displaced`: the
branchless drift with the crossings from the carry), and the trials
probe their own lattice points. Against `pD.1`: MD
×1.17/1.11/1.06/1.06 with sampling and ×1.17/1.10/1.10/1.05 without;
MC on the list ×1.23/1.08/1.10/1.08, on the grid ×1.24/1.18/1.18/1.15,
on the full scan ×1.23/1.17/1.12/1.11, with Widom ×1.16/1.06/1.08/1.07.
Against `pE.2`: MC ×1.00–1.19 (most at small N, where the remainder of
`wrap_into_box` and the round trip through `f64` weighed most), MD
×0.99–1.01. Every average agrees with `pD.1` within 0.00σ.


**MD, RDF + MSD every 10 steps** (steps/s, label `pE.3`)

| | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| rate | 2991 (±0%) | 724 (±0%) | 263 (±0%) | 131 (±0%) |
| vs `pD.1` | ×1.17 | ×1.11 | ×1.06 | ×1.06 |
| output | **differs**: rep1/averages.production.csv, rep1/diffusion.production.csv, rep2/averages.production.csv, rep2/diffusion.production.csv, rep3/averages.production.csv, rep3/diffusion.production.csv | **differs**: rep1/averages.production.csv, rep1/diffusion.production.csv, rep2/averages.production.csv, rep2/diffusion.production.csv, rep3/averages.production.csv, rep3/diffusion.production.csv | **differs**: rep1/averages.production.csv, rep1/diffusion.production.csv, rep2/averages.production.csv, rep2/diffusion.production.csv, rep3/averages.production.csv, rep3/diffusion.production.csv | **differs**: rep1/averages.production.csv, rep1/diffusion.production.csv, rep2/averages.production.csv, rep2/diffusion.production.csv, rep3/averages.production.csv, rep3/diffusion.production.csv |

**MD, no sampling** (steps/s, label `pE.3`)

| | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| rate | 3826 (±1%) | 849 (±1%) | 300 (±0%) | 142 (±0%) |
| vs `pD.1` | ×1.17 | ×1.10 | ×1.10 | ×1.05 |
| output | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv |

**MC translations, list (full scan at N=250: no list)** (k moves/s, label `pE.3`)

| | N=250 | N=500 | N=1500 | N=2000 |
|---|---|---|---|---|
| rate | 449.6 (±0%) | 348.8 (±0%) | 323.0 (±0%) | 322.1 (±0%) |
| vs `pD.1` | ×1.23 | ×1.08 | ×1.10 | ×1.08 |
| output | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv |

**MC translations, MaxWalkLevel Grid (grid from N=1500, full scan below)** (k moves/s, label `pE.3`)

| | N=250 | N=500 | N=1500 | N=2000 |
|---|---|---|---|---|
| rate | 449.8 (±0%) | 224.2 (±0%) | 124.5 (±0%) | 129.6 (±0%) |
| vs `pD.1` | ×1.24 | ×1.18 | ×1.18 | ×1.15 |
| output | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv |

**MC translations, MaxWalkLevel FullScan** (k moves/s, label `pE.3`)

| | N=250 | N=500 | N=1500 | N=2000 |
|---|---|---|---|---|
| rate | 450.7 (±0%) | 247.6 (±0%) | 114.3 (±0%) | 90.3 (±0%) |
| vs `pD.1` | ×1.23 | ×1.17 | ×1.12 | ×1.11 |
| output | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv |

**MC translations, Widom + RDF every cycle** (k moves/s, label `pE.3`)

| | N=250 | N=500 | N=1500 | N=2000 |
|---|---|---|---|---|
| rate | 187.8 (±0%) | 152.2 (±0%) | 118.3 (±0%) | 120.6 (±1%) |
| vs `pD.1` | ×1.16 | ×1.06 | ×1.08 | ×1.07 |
| output | identical | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv | identical | identical |

## Part E result (`partE`), commit e16cd24, 2026-10-15

All of Part E (E1–E3), built fresh from the committed branch
`perf-part-e`; the binary equals the one of `pE.3`, and every output is
identical to `pE.3`. Against `pD.1`: every average within 0.00σ.


**MD, RDF + MSD every 10 steps** (steps/s, label `partE`)

| | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| rate | 3006 (±0%) | 724 (±0%) | 262 (±0%) | 131 (±0%) |
| vs `pD.1` | ×1.17 | ×1.11 | ×1.06 | ×1.06 |
| output | **differs**: rep1/averages.production.csv, rep1/diffusion.production.csv, rep2/averages.production.csv, rep2/diffusion.production.csv, rep3/averages.production.csv, rep3/diffusion.production.csv | **differs**: rep1/averages.production.csv, rep1/diffusion.production.csv, rep2/averages.production.csv, rep2/diffusion.production.csv, rep3/averages.production.csv, rep3/diffusion.production.csv | **differs**: rep1/averages.production.csv, rep1/diffusion.production.csv, rep2/averages.production.csv, rep2/diffusion.production.csv, rep3/averages.production.csv, rep3/diffusion.production.csv | **differs**: rep1/averages.production.csv, rep1/diffusion.production.csv, rep2/averages.production.csv, rep2/diffusion.production.csv, rep3/averages.production.csv, rep3/diffusion.production.csv |

**MD, no sampling** (steps/s, label `partE`)

| | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| rate | 3839 (±0%) | 816 (±2%) | 300 (±1%) | 142 (±0%) |
| vs `pD.1` | ×1.17 | ×1.06 | ×1.10 | ×1.05 |
| output | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv |

**MC translations, list (full scan at N=250: no list)** (k moves/s, label `partE`)

| | N=250 | N=500 | N=1500 | N=2000 |
|---|---|---|---|---|
| rate | 449.4 (±0%) | 348.3 (±1%) | 322.8 (±0%) | 322.5 (±0%) |
| vs `pD.1` | ×1.23 | ×1.08 | ×1.09 | ×1.08 |
| output | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv |

**MC translations, MaxWalkLevel Grid (grid from N=1500, full scan below)** (k moves/s, label `partE`)

| | N=250 | N=500 | N=1500 | N=2000 |
|---|---|---|---|---|
| rate | 449.4 (±0%) | 224.4 (±0%) | 124.7 (±0%) | 129.5 (±0%) |
| vs `pD.1` | ×1.23 | ×1.18 | ×1.18 | ×1.14 |
| output | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv |

**MC translations, MaxWalkLevel FullScan** (k moves/s, label `partE`)

| | N=250 | N=500 | N=1500 | N=2000 |
|---|---|---|---|---|
| rate | 450.8 (±0%) | 247.5 (±0%) | 114.2 (±0%) | 90.5 (±0%) |
| vs `pD.1` | ×1.23 | ×1.17 | ×1.12 | ×1.12 |
| output | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv |

**MC translations, Widom + RDF every cycle** (k moves/s, label `partE`)

| | N=250 | N=500 | N=1500 | N=2000 |
|---|---|---|---|---|
| rate | 188.4 (±0%) | 152.2 (±0%) | 117.9 (±1%) | 120.9 (±0%) |
| vs `pD.1` | ×1.17 | ×1.06 | ×1.07 | ×1.07 |
| output | identical | **differs**: rep1/averages.production.csv, rep2/averages.production.csv, rep3/averages.production.csv | identical | identical |

| `partE` against | N=1000 / 250 | N=2000 / 500 | N=5000 / 1500 | N=10000 / 2000 |
|---|---|---|---|---|
| `baseline`: MD with sampling | ×2.71 | ×1.38 | ×1.28 | ×1.32 |
| `baseline`: MD no sampling | ×3.08 | ×1.41 | ×1.33 | ×1.31 |
| `baseline`: MC on the list | ×2.87 | ×3.27 | ×2.68 | ×2.65 |
| `baseline`: MC on the grid cap | ×2.86 | ×3.95 | ×2.13 | ×2.06 |
| `baseline`: MC on the full scan | ×2.87 | ×3.08 | ×4.17 | ×4.42 |
| `baseline`: MC Widom + RDF | ×2.53 | ×3.02 | ×2.00 | ×2.03 |
| `partC`: MD with sampling | ×1.16 | ×1.11 | ×1.06 | ×1.06 |
| `partC`: MD no sampling | ×1.17 | ×1.06 | ×1.10 | ×1.06 |
| `partC`: MC, every level | ×1.17–1.23 | ×1.07–1.18 | ×1.07–1.18 | ×1.07–1.14 |

| LAMMPS CSVR / mc | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| with sampling: `partC` | 0.97× | 1.29× | 1.27× | 1.28× |
| with sampling: `partE` | **0.83×** | **1.17×** | **1.20×** | **1.21×** |
| no sampling: `partC` | 1.69× | 1.60× | 1.42× | 1.44× |
| no sampling: `partE` | **1.44×** | **1.51×** | **1.29×** | **1.35×** |

### NVE energy conservation (`partE` against `pD.1`)

The NVE runs of E0 (argon N=1000, 87.3 K, 100 000 steps), with the final
code:

| code | dt | drift per seed (K per atom per ns) | rms of H about the fit (K per atom) | mean T (K) |
|---|---|---|---|---|
| `pD.1` (f64) | 1 fs | -0.0060, -0.0098, -0.0042 | 0.00024 | 91.61, 86.34, 85.97 |
| `pD.1` (f64) | 5 fs | -0.0004, -0.0051, -0.0038 | 0.00288 | 91.41, 86.37, 85.91 |
| `partE` (usize) | 1 fs | -0.0116, -0.0085, -0.0111 | 0.00023 | 91.43, 86.35, 85.82 |
| `partE` (usize) | 5 fs | -0.0408, -0.0088, -0.0310 | 0.00399 | 91.46, 86.36, 85.88 |

At 5 fs, 13 seeds each (seeds 1–3 above and 4–13): the drift of `pD.1`
is +0.005 ± 0.007 K per atom per ns (mean ± standard error; standard
deviation over the seeds 0.025), of `partE` −0.014 ± 0.007 (0.026); the
rms of `H` about its fit 0.0032 and 0.0036 K per atom. The spread over
the seeds is the same, and the means differ by 1.9 standard errors:
no measurable change of the energy conservation. Every drift is below
1e-3 kT per ns.

### Profile of MD N=5000 (`partE`)

`--features profiling`, the suite's `md` case at N=5000, one run on
c109; 23588 samples. The profiler puts the inlined force loop under the
first call site of `compute_forces` (`Dynamics::new`) and names the
`HALF = false` instance: the inline frames of one machine-code address
resolve to one call site. The shares:

| Part | Share |
|---|---|
| `compute_forces` (`list_forces`, Lennard-Jones inlined) | 77.8% |
| `Radial::sample` | 8.3% |
| `Ensemble::init` (setup) | 4.8% |
| `VerletList::rebuild` (setup and steps) | 4.5% |
| `kick_drift` (the lattice drift) | 1.7% |
| `Averages::sample` | 1.3% |
| `Checkpoint::update` | 1.0% |
| `Diffusion::sample` | 0.7% |
| `note_net_drift` | 0.5% |
| block averages, close | 0.5% |

### `pG.1`: G2, commit 3cbf3a1, 2026-10-15

Against `partE-r7`, the `partE` binary run next to it on the shared node
(even and odd cores). Every case identical. MC translations: list
×1.04–1.38, full scan ×1.15–1.37, grid ×1.21 at N=500 (a full scan
there) and ×0.97–1.01 at N≥1500 (two walks), Widom + RDF ×1.05–1.07.
MD is unchanged: the suite times the cycles, not the setup. Two cells
are noise of this run: MD N=1000 without sampling ×0.69 (repeats 3286,
2167, 1967 steps/s against 3309, 3160, 1975 for `partE-r7`) and MC grid
N=250 ×0.91 (`partE-r7` itself spread 186k–283k moves/s). The same code
before `cargo fmt` (`xG.10t`, against `partE-r5`, three suites on every
third core) ran MD ×0.97–0.99 and MC grid N=250 ×1.09.

The setup alone (the MD inputs with 100 production cycles and no
equilibration, minus the cycles' wall time, median of 3): N=1000 0.24 s
to 0.18 s (×1.35), N=2000 0.43 to 0.34 (×1.27), N=5000 1.22 to 0.97
(×1.25), N=10000 2.63 to 2.12 (×1.24). In the suite's MD runs the setup
was 5–6% of the time (11.6% at N=1000).


**MD, RDF + MSD every 10 steps** (steps/s, label `pG.1`)

| | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| rate | 2248 (±8%) | 614 (±1%) | 252 (±1%) | 129 (±0%) |
| vs `partE-r7` | ×0.96 | ×0.99 | ×1.00 | ×0.99 |
| output | identical | identical | identical | identical |

**MD, no sampling** (steps/s, label `pG.1`)

| | N=1000 | N=2000 | N=5000 | N=10000 |
|---|---|---|---|---|
| rate | 2167 (±30%) | 708 (±1%) | 283 (±1%) | 140 (±0%) |
| vs `partE-r7` | ×0.69 | ×0.98 | ×0.98 | ×0.99 |
| output | identical | identical | identical | identical |

**MC translations, list (full scan at N=250: no list)** (k moves/s, label `pG.1`)

| | N=250 | N=500 | N=1500 | N=2000 |
|---|---|---|---|---|
| rate | 358.5 (±18%) | 306.4 (±24%) | 316.7 (±15%) | 266.1 (±17%) |
| vs `partE-r7` | ×1.04 | ×1.24 | ×1.38 | ×1.14 |
| output | identical | identical | identical | identical |

**MC translations, MaxWalkLevel Grid (grid from N=1500, full scan below)** (k moves/s, label `pG.1`)

| | N=250 | N=500 | N=1500 | N=2000 |
|---|---|---|---|---|
| rate | 348.7 (±13%) | 207.3 (±8%) | 107.7 (±2%) | 116.4 (±1%) |
| vs `partE-r7` | ×0.91 | ×1.21 | ×0.97 | ×1.01 |
| output | identical | identical | identical | identical |

**MC translations, MaxWalkLevel FullScan** (k moves/s, label `pG.1`)

| | N=250 | N=500 | N=1500 | N=2000 |
|---|---|---|---|---|
| rate | 426.9 (±25%) | 271.6 (±21%) | 136.4 (±11%) | 111.1 (±6%) |
| vs `partE-r7` | ×1.15 | ×1.32 | ×1.37 | ×1.32 |
| output | identical | identical | identical | identical |

**MC translations, Widom + RDF every cycle** (k moves/s, label `pG.1`)

| | N=250 | N=500 | N=1500 | N=2000 |
|---|---|---|---|---|
| rate | 171.2 (±11%) | 137.4 (±13%) | 111.1 (±10%) | 114.9 (±7%) |
| vs `partE-r7` | ×1.06 | ×1.05 | ×1.06 | ×1.07 |
| output | identical | identical | identical | identical |
