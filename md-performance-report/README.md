# MD performance: mc vs LAMMPS vs RASPA3 (NVE and NVT, one core)

This report compares the molecular dynamics workflow of `mc` (`src/md/`,
`src/energy/forces.rs`, `src/neighbors/`, `src/simulation/mod.rs`) with
LAMMPS (`fix nve`, `fix nvt`, `pair lj/cut[/omp]`) and RASPA3
(`molecular_dynamics.cpp`, `integrators/`). It uses source reading and a
first set of timings.

**The timings are preliminary.** They come from a laptop (AMD Ryzen 7 PRO
7840U, WSL2) with no CPU pinning, and each number is from one or two runs.
Differences under about 10% are within noise. Repeat them on a quiet HPC
node using [run.sh](run.sh) (see *Reproducing*).

## Summary

1. **The example inputs mostly measure output.** `examples/md-nve.json` and
   `md-nvt.json` write a trajectory frame every step, to both `traject.xyz`
   and `output.h5`. They also write an equilibration `samples` row every
   step. For 11 000 steps of 256 atoms that is 159 MB of XYZ and 268 MB of
   HDF5. The run takes **3.2 s with this output and 0.89 s without it
   (3.6×)**. LAMMPS and RASPA3 runs normally output every 100–1000 steps.
2. **Without output, the steady-state step is about 1.8–2.4× slower than
   LAMMPS** (with or without the OPENMP styles, one thread). The pair (force)
   loop accounts for nearly all of the gap. Both codes use the same Verlet
   list, cut-off, skin and rebuild check.
3. **Contiguous positions plus force accumulation in registers recover part
   of the gap.** A throwaway rewrite of the force loop gained 7–46%
   ([force-loop-experiment.patch](force-loop-experiment.patch)). The gain is
   largest together with `-C target-cpu=native`. The remaining ~1.6–1.9× is
   not yet attributed. The prime suspects are the per-pair minimum image,
   which LAMMPS replaces with ghost atoms, and missing spatial sorting.
4. **Neighbor rebuilds cost 6.6% of the run against 1–1.6% in LAMMPS.**
5. **Building the initial ensemble takes ~18% of a 4000-atom, 2200-step
   run** (`Ensemble::init` → `epart_wholes`). LAMMPS creates the lattice in
   negligible time.
6. **NVT is not the problem.** SVR costs one O(N) velocity scaling and one
   Gamma draw per step, the same as LAMMPS `fix temp/csvr`. NVT runs within
   noise of NVE in all three codes.
7. **RASPA3 cannot be faster per pair than mc.** Its MD has no neighbor or
   cell list: it runs a plain O(N²) half loop every step. It deep-copies the
   component vector several times per step and always evaluates the
   soft-core LJ form. If RASPA3 was observed to be faster, the likely cause
   is item 1, the output frequency of our inputs. This has to be verified:
   there is no RASPA3 binary on the test machine
   (`~/software/raspa3/build` has no executable).

## Measurements

All runs use argon with LJ ε = 119.8 K and σ = 3.405 Å, a shifted cut-off
of 8.5 Å, ρ = 0.02 Å⁻³ (an fcc lattice), a 1 fs time step, a 2 Å list skin
and a rebuild check every step. They run 2200 steps (mc: 200 equilibration
+ 2000 production) on one core.

| Run | mc (default flags) | mc (`target-cpu=native`) | LAMMPS plain | LAMMPS `-sf omp -pk omp 1` |
|---|---|---|---|---|
| 256 atoms, NVE | 13.4k–14.3k steps/s | 13.7k | 26.7k | 33.0k |
| 256 atoms, NVT | ≈ NVE (0.91 s vs 0.89 s wall) | – | 24.4k | 30.2k |
| 4000 atoms, NVE | 384–391 steps/s | 412 | 691 | 785 |
| 4000 atoms, NVT | 378–385 steps/s | – | 685 | 751 |

The mc rates are the `timesteps_per_second` of the production stage, so
they exclude setup. The LAMMPS rates come from the `Loop time`. The
256-atom mc runs take 11 000 steps, not 2200.

LAMMPS is built with GCC 15, `-O3 -march=native` and the OPENMP package.
Its 4000-atom timer breakdown is Pair 94–96%, Neigh 1.0–1.6%, Comm ~1.2%
and Modify (the integrator) 1.2–2.7%.

The mc profile of the 4000-atom NVE run comes from the `profiling` feature
(pprof). Its shares are of the whole run, including setup:

| Part | Share |
|---|---|
| `compute_forces` (the LJ kernel inlined) | 73.4% |
| `Ensemble::init` (setup, 10.3% of it in `epart_wholes`) | 17–18% |
| `VerletList::ensure` (rebuilds) | 6.6% |
| Rest of `nve_verlet_step` and the cycle bookkeeping | a few % |

### Force-loop experiment

The experiment ([force-loop-experiment.patch](force-loop-experiment.patch))
was not committed into `src/`. It is selected with the environment variable
`MCEXP` and adds a list-only, single-species LJ path to `compute_forces`.
Each level adds to the one before:

- `MCEXP=1`: positions are copied once per step into a contiguous
  `Vec<[f64; 3]>` (24 B per atom instead of the 96 B `Particle`). The force
  on i is accumulated in registers. There is no enum dispatch, species
  lookup or `j > i` test per pair.
- `MCEXP=2`: the branchless minimum image `d -= L * round(d / L)`.
- `MCEXP=3`: no energy or virial accumulation (as LAMMPS does on
  non-thermo steps).

| steps/s | exp0 (current) | exp1 | exp2 | exp3 |
|---|---|---|---|---|
| 4000 atoms, default flags | 395 | 422 | 291 | 292 |
| 4000 atoms, `target-cpu=native` | 423 | 488 | 458 | 482 |
| 256 atoms, default flags | 12.6k | 14.8k | 8.5k | 8.2k |
| 256 atoms, `target-cpu=native` | 12.0k | 17.5k | 17.2k | 19.1k |

What this shows:

- The layout and register accumulation are worth 7–20% with default flags
  and 15–46% with `target-cpu=native`.
- Without SSE4.1 (the default x86-64 target), `f64::round` is a libm call:
  the branchless minimum image is then ~30% *slower*. With `native` it is
  about equal to the branchy version.
- Skipping the energy and virial gives 0–10%, within the noise here.
- Even the best variant (488 steps/s, 4000 atoms) is still 1.6× behind
  LAMMPS OMP (785).

## Per-step workflow side by side

| Step | mc | LAMMPS (`Verlet::run`) | RASPA3 (`velocityVerlet`) |
|---|---|---|---|
| Thermostat | SVR after the step: 1 KE pass, Gamma draw, 1 scaling pass | NH chain: half-step chain update, 2 scaling passes, 1 KE pass (or `temp/csvr` as mc) | NH chain before and after the step, KE up to 3× |
| Half kick + drift | one loop over the `Particle` AoS, wrap into the box every step | `fix nve` over contiguous `v`, `x`, `f`. No wrap: `pbc()` only on rebuild steps | COM + quaternion velocities, NO_SQUISH rotation (25 sin/cos pairs per molecule), atoms rebuilt from COM |
| List check | `note_net_drift`: minimum-image `sqrt` per atom, every step | `check_distance`: squared distance against `xhold`, early exit | none (no list) |
| Rebuild | cells of radius/2, full-sphere stencil (O(N²) when the stencil does not pay, e.g. 256 atoms) | bins of (rc+skin)/2, **half stencil**, atom sort every 1000 steps | – |
| Periodic images | minimum image per pair (3 compare-and-branch) | ghost atoms. Positions are refreshed by `forward_comm` every step; no image math in the pair loop | minimum image per pair, `switch` on box type per call |
| Pair loop | macro walk over the CSR half list, `Particle` loads (96 B), `pair(si, sj)` enum dispatch, forces to memory, energy + virial every step | `eval<EVFLAG,EFLAG,NEWTON>`: row pointers per i, i-force in registers, energy/virial compiled out on non-thermo steps, virial by f·r once | O(N²) over all atoms, 128 B `Atom`, soft-core LJ + dU/dλ per pair, `std::erfc` for charges |
| After the step | drift check (KE pass), `check_state`, block averages (KE twice: T and P), samplers, rows, trajectory, checkpoint copy (every cycle when there is no trajectory) | `end_of_step` fixes, output only on thermo/dump steps | `sampleProperties` every step (KE again), molecular pressure (a full extra force pass) every 10 cycles, ~16 `system_clock::now()` calls, several deep copies of `std::vector<Component>` |
| Build | `opt-level=3`, `codegen-units=1`, no `target-cpu` | `-O3 -march=native` | `-O3 -ffast-math`, LTO, mostly no `-march` |

## Where the differences come from, and the work to close them

The impact column holds measured values where available; everything else
is an estimate. "Effort" is a rough size of the change in mc.

| # | Difference (mc vs LAMMPS/RASPA3) | Impact | Effort | Notes |
|---|---|---|---|---|
| 1 | Example inputs write the trajectory (XYZ **and** HDF5) and an equilibration sample every step, plus RDF | **3.6×** (measured, 256 atoms) | Trivial: input frequencies. Small: a guide line in the README | Production `Frequency: 1000`, `Trajectory` every 100–1000 steps. Check whether both trajectory formats are needed. |
| 2 | Force loop reads the 96 B `Particle` AoS, writes `forces[i]` per pair, dispatches the pair enum and looks up species per pair, and tests `j > i` on a half list | 7–46% (measured, `MCEXP=1`) | Small–medium: a contiguous position copy (or a permanent SoA `positions` array) and a specialized list loop in `compute_forces`, ~50–100 lines. A full SoA refactor of `Particle` is large | Keep the generic walk for MC; give the MD force pass its own loop. Specialize by species count or monomorphize per kernel. |
| 3 | Minimum image per pair vs LAMMPS ghost atoms | Unmeasured; likely a large part of the remaining 1.6× | Large: a ghost-atom array refreshed every step, lists over owned+ghost, force fold-back (reverse comm), virial via f·r | Cheaper first step: the branchless `round` form, but only with SSE4.1+ (see #4), or with images stored per list entry at rebuild (an image-shift index per neighbor). Medium. |
| 4 | No `target-cpu`; `f64::round` becomes a libm call on baseline x86-64 | ~5% alone, more combined with #2/#3 | Trivial: `RUSTFLAGS="-C target-cpu=native"` on the HPC build, or `.cargo/config.toml` per machine | Build on the compute node's architecture. |
| 5 | Energy and virial accumulated every step; LAMMPS only on thermo steps | 0–10% (measured, noisy) | Small–medium: an `eflag` to `compute_forces`. The per-step blow-up check (`md_step`) and block averages need `etotal` every step, so they would move to sample steps | Low priority. |
| 6 | Neighbor rebuild 6.6% vs 1–1.6% | ~5% | Small–medium: half stencil for the half list, O(N²) fallback for small boxes, squared distances in `note_net_drift` | `MAX_LIST_FRACTION` and the stencil rules come from MC; MD may want its own. |
| 7 | No spatial sorting of particles (LAMMPS sorts every 1000 steps) | Unmeasured; grows with N and run length as atoms diffuse | Medium: permute `particles`, then invalidate the lists. Every index-based structure (samplers, NEMD slabs, output order) must tolerate a reorder or keep an id map | Matters for ≥10⁴ atoms. |
| 8 | Setup `Ensemble::init` ~18% of a short 4000-atom run | ~1.3 s fixed cost | Unknown; investigate first. Its cost lies in `epart_wholes`, likely the initial insertion | Irrelevant for long runs. Distorts short benchmarks. |
| 9 | Repeated O(N) passes per step: KE ~4× (SVR, drift check, temperature, pressure), checkpoint copy every cycle without a trajectory, `catch_unwind` per cycle | ≤ a few % | Small: cache KE once per step; checkpoint less often | LAMMPS computes KE once (NVT) or only on thermo steps (NVE). |
| 10 | OpenMP threads (LAMMPS `-pk omp N`) | Not part of this one-core comparison | Large (rayon over i with per-thread force arrays) | Listed for completeness. |

RASPA3 is not a target for the force loop. Its MD loop is O(N²) with no
neighbor list, so mc should already beat it per step for anything beyond a
few hundred atoms once item 1 is fixed.

## Reproducing

```bash
git switch md-performance-report
cargo build --release                                    # default flags
RUSTFLAGS="-C target-cpu=native" CARGO_TARGET_DIR=target-native cargo build --release
md-performance-report/run.sh target/release/mc /path/to/lmp /scratch/mdbench
md-performance-report/run.sh target-native/release/mc /path/to/lmp /scratch/mdbench-native
```

- `mc/nve_256_example.json` is `examples/md-nve.json` unchanged (with
  output). `nve_256`/`nvt_256` are the same runs without output files.
  `nve_4000`/`nvt_4000` are the same density at 4000 atoms.
- `lammps/in.<N>.<ens>` are the matching LAMMPS decks: real units,
  `pair_modify shift yes`, `neighbor 2.0 bin`,
  `neigh_modify every 1 delay 0 check yes`. NVT uses `fix nvt` with
  τ = 100 fs. mc uses SVR with τ = 100 fs, so swap in `fix nve` +
  `fix temp/csvr` for a like-for-like thermostat.
- The force-loop experiment:
  `git apply md-performance-report/force-loop-experiment.patch`, build,
  then run with `MCEXP=0..3`. Revert it afterwards; it assumes one LJ
  species and a valid half list.
- Profile with `cargo run --release --features profiling -- <input>`. It
  writes `flamegraph.svg`.

For stable numbers, pin the process to one core (`taskset -c 0`), run each
case 3–5 times, and use larger systems (≥ 32 000 atoms) to separate the
cache-size effects of #2 and #7.
