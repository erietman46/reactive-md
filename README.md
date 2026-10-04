# mc — Monte Carlo in the NVT, NpT, muVT and Gibbs ensembles

A Rust port of the FORTRAN reference code in `FORTRAN/Source` (Smit's
Gibbs-ensemble Monte Carlo course code): single-component Lennard-Jones
or Wang-Frenkel particles in cubic boxes, with displacement, particle
swap and volume moves, and the matching ensemble averages.

## Usage

```sh
cargo build --release
./target/release/mc [path/to/Input.json]   # default: Input.json in the cwd
```

The input is a RASPA3-style JSON file; see `examples/nvt.json`,
`examples/npt.json`, `examples/muvt.json`, `examples/gibbs.json` and
`examples/mixture.json` (argon: epsilon = 119.8 K, sigma = 3.405 A,
39.948 amu) and the field table in `src/input.rs`. A run writes:

| File            | Content                                              | Units                |
|-----------------|------------------------------------------------------|----------------------|
| `Results`       | per cycle: density, energy per particle, pressure     | A^-3, K, Pa          |
| `Rho`           | density histogram (NpT and Gibbs)                    | A^-3                 |
| `Radial`        | radial distribution function g(r) (NVT)              | r in A, g dimensionless |
| `Traject.xyz`   | movie trajectory (XYZ or PDB, via molio)             | A                    |
| `Coordnew*.xyz` | final coordinates, one file per box                  | A                    |

## Units

The RASPA3 unit system (see `src/units.rs`): length in Angstrom, time in
picosecond, mass in amu, charge in elementary charges, temperature in
Kelvin. Energies (and virials and chemical potentials) are expressed in
Kelvin through the Boltzmann constant, so the Metropolis factor is
`exp(-U[K] / T[K])`. Pressure is input and output in Pascal and
internally `Kelvin/Angstrom^3`, so `P * V` is directly an energy in
Kelvin. The FORTRAN code works in reduced LJ units; `units::ReducedUnits`
converts between the two for output comparisons (see
`tests/fortran_units.rs`).

## Testing

```sh
cargo test                                        # everything
cargo test --test e2e -- --nocapture              # end-to-end per ensemble, with wall-clock times
cargo test --test fortran_units -- --nocapture    # reduced-unit comparison with the FORTRAN outputs
```

The suite is: unit tests per module, e2e runs of the binary for every
ensemble (with timing), the FORTRAN-unit comparisons, the performance
report, and the memory checks below.

## Benchmarking

```sh
cargo bench                                       # criterion statistics + the FORTRAN comparison
cargo bench --bench mc                            # only the criterion statistics of the hot functions
cargo bench -- --test                            # one smoke iteration of each benchmark
cargo bench --bench fortran_comparison            # only the FORTRAN-vs-Rust comparison
cargo bench --bench fortran_comparison -- 5      # 5 runs per case (default 3)
cargo test --test performance -- --nocapture     # timing report as a test (debug profile)
```

Benchmarked functions (`benches/mc.rs`, argon at liquid density,
256 particles): `System::epart` (O(N), the inner loop of the moves),
`System::etot` (O(N^2), the inner loop of the volume moves), a
256-trial displacement sweep, a Gibbs sweep (one particle swap + one
volume change) and `RadialSampler::sample`. The timing test prints
us/call and Mpair-evals/s; its assertions only guard against
catastrophic regressions.

### FORTRAN comparison (`benches/fortran_comparison.rs`)

A wall-clock comparison against the FORTRAN reference code over all
four ensembles: 256 particles, 1000 cycles per case, matched inputs
from `examples/fortran-comparison/` (each ensemble directory holds the
fixed-format FORTRAN `Input` and the equivalent `Input.json` in the
RASPA3 unit system - the FORTRAN code works in reduced Lennard-Jones
units). Before every run both codes are compiled with optimizations:
the FORTRAN sources with `gfortran -O3`, the Rust binary with
`cargo build --release`. Without `gfortran` the bench skips itself
with a message instead of failing. Every run happens in a fresh
temporary directory, so neither program's output files collide.

Reference result (3 runs, this repository as of the pair-potential
table commit): rust/fortran = 1.08-1.25x (NVT 1.12x, NpT 1.15x, muVT
1.15x, Gibbs 1.11x) - the port is within ~15% of the -O3 FORTRAN on
every ensemble, with the remaining gap concentrated in the O(N^2)
scans (see the performance TODO).

## Profiling

```sh
cargo bench --bench flamegraph                   # release profile: writes target/flamegraph.svg
cargo bench --profile dev --bench flamegraph     # the debug-profile variant
cargo run --release --features profiling         # a run writes flamegraph.svg in the cwd
cargo test --features profiling --test e2e -- --nocapture           # e2e flamegraph (debug)
cargo test --release --features profiling --test e2e -- --nocapture  # e2e flamegraph (release)
```

(Note: `cargo bench --test e2e` runs nothing - it puts the test harness
into bench mode, in which every `#[test]` is reported as ignored and
only legacy `#[bench]` items would run. Use `cargo test --release` for
release-profile test runs.)

The flamegraph bench runs the hot loops in-process under the pprof
sampling profiler (~1 kHz) and writes an SVG ready for a browser; as a
bench it builds with the release profile by default (line tables are
enabled in Cargo.toml so the profiler can resolve function names), and
it is a dedicated bench binary so only the simulation shows up in the
profile. With the `profiling` feature the binary itself is profiled.

## Memory checks

```sh
cargo test --test memory -- --nocapture
```

`tests/memory.rs` installs a counting global allocator and verifies
that the displacement hot loop does not allocate at all, that the
volume moves only allocate their position snapshot (~1 allocation per
move), and that ensembles return every byte when dropped (leak check
after each phase). It also reports the peak memory of a 256-particle
simulation.

## Performance TODO

From the flamegraph of the benchmarking workload
(`cargo bench --bench flamegraph`, ~625 profiler samples, release
profile; the workload follows the driver at its natural ratio). The
compute time splits as:

```
epart  ~75%  (49% via the displacement moves, 26% via the Widom
              insertions of sample_mu)
radial ~20%  (RadialSampler::sample, O(N^2) pair histogram)
etot    ~3%  (the inner loop of the volume moves)
```

and inside `epart` the release profile shows the visible hot kernel to
be `ForceField::energy_virial` -> `LennardJones::cutoff_energy` ->
`f64::powi`: the per-pair recomputation of the cut-off shift
(`powi(6)` and `powi(3)` per pair). The Lorentz-Berthelot
`ForceField::combine` is inlined into the `epart` loop in release (no
separate frame) but still executes per pair - in the debug profile,
where the frames are visible, it accounts for ~25% of the whole run
(its `sqrt` alone ~9%), plus the OO loop bookkeeping
(enumerate/Option/Vec indexing, ~10%).

Improvements, prioritized by ease and risk of implementation, expected
gain, and the system size from which they start to matter (each step
its own commit, proven with a `cargo bench` before/after; stop when
the curve flattens):

| # | Improvement | Effort / risk | Expected gain | Matters from |
|---|--------------|---------------|---------------|--------------|
| 1 | Precompute the pair force field | small / low | ~30-40% of `epart` - the release hot kernel | every system size |
| 2 | Sampling-frequency knob (radial, Widom) | trivial / none - a statistics trade-off | up to ~15-20% (the sampling block is ~46% in release) | every size |
| 3 | Cell-accelerated Verlet list | medium / medium | ~2x overall at N = 256, 4-6x at N >= 1000 | N ~ 256, growing with N |
| 4 | Per-system positions + SIMD | medium-high / high | ~2-3x on the pair math; the full scans are ~23% | release profile, N >= 256, largest at big N |
| 5 | rayon parallelism | medium / medium | ~3-5x on the sampling side | N >= 1000-2000 only |

Items 1 and 2 are **done**:

1. *Precomputed species pair-potential table* (see the design decisions
   below): `PairPotential::table(components)` builds the
   Lorentz-Berthelot parameters of every species pair once, together
   with the derived constants (`rcutsq`, the LJ shift `ecut`, the WF
   `alpha`, `sigma^2`); the pair loops reduce to plain arithmetic. It
   now also carries the mixed-species parameters, so the mixture
   support below costs nothing extra. Measured effect on the e2e runs
   (debug profile, 256 particles, 1000 cycles): NVT 3.19 -> 2.72 s,
   NpT 5.97 -> 5.49 s, muVT 3.25 -> 2.76 s, Gibbs 4.07 -> 3.69 s
   (FORTRAN -O3 reference: 2.27/4.55/2.20/3.05 s).
2. *`SampleFrequency` input field* (default 1 = every cycle, so the
   statistics are unchanged unless asked for): sample the observables
   every N-th cycle after equilibration - the statistics-vs-time lever
   for the sampling block, at zero code risk.

The remaining items, in priority order:

The earlier "inline the pair kernels" item is retired: the release
flamegraph shows the compiler already inlines the pair kernels into the
`epart` loop (they have no frames of their own) - the remaining per-pair
cost is real work, and removing it is exactly item 1.

1. **Precompute the pair force field** - *implemented* (see above): the
   species pair-potential table. The pair loops now read their
   parameters from it, so this item only remains as the record of the
   measured gains. For mixtures the table has one entry per species
   pair, filled with the Lorentz-Berthelot rules.
2. **A sampling-frequency knob** - *implemented* (see above): the
   `SampleFrequency` input field. The radial histogram needs *all*
   pairs up to half the box, so the Verlet list (item 3) does not help
   it - this knob is its only lever.
3. **Cell-accelerated Verlet list** (~3x on `epart` - the 75% path -
   so ~2x overall at N = 256, and 4-6x at N >= 1000): `epart` scans all
   N particles while only the ones within the cut-off contribute (~51
   of 256 at liquid density; ~88 within a skin of rcut + 0.5 sigma).
   Design, in the flat-and-packed spirit of the code:
   - the list lives on the `System` as two flat arrays (a CSR layout),
     not per-particle `Vec`s: `neighbors: Vec<u32>` (neighbor indices)
     and `neighbor_offsets: Vec<u32>` (start of each particle's
     neighbors - the per-particle counter);
   - a per-particle `displacement_since_rebuild: Vec<f64>` accumulates
     |delta r| of accepted moves (one f64 add per acceptance) and
     triggers a rebuild when its maximum exceeds skin/2;
   - the skin is `rcut + 2 * MaximumDisplacement`, so trial moves at
     r_old +- delta stay valid against the list without rebuilds;
   - rebuilds use a flat cell grid so they cost O(N) - a *pure* cell
     list would lose at this scale (27 cells of size rcut hold ~340
     candidates > 256 particles), cells are only the rebuild engine;
   - invalidation: insertion/removal (muVT, Gibbs swaps) marks the
     list dirty; an accepted volume move multiplies the displacement
     counters by the scale factor (exact for uniform scaling);
   - the neighbor indices are stored in cell-sorted order, so the
     `epart` gather stays cache-friendly;
   - Widom insertions probe arbitrary positions and keep the full scan
     until N grows past ~1000.
   The memory test's "hot loop allocates nothing" claim requires the
   rebuild to reuse its buffers.
4. **Per-system position array + SIMD** (~2-3x on the remaining pair
   math in the release profile, plus the O(N^2) scans): two different
   loops want different things.
   - The full scans (`etot`, `RadialSampler::sample`, ~23% of the time
     in release)
     benefit most from dense contiguous positions: a
     `Vec<[f64; 3]>` packs ~4x more particles per cache line than the
     current `Vec<Particle>` stride, and these branch-light loops
     autovectorize.
   - After step 3, `epart` becomes an indexed *gather* over the
     neighbor list - there the layout matters less than the spatial
     order of the indices (step 3), and the win is explicit SIMD
     (`std::simd`) over the gathered lanes with a cut-off mask (process
     4-8 pairs per instruction, minimum image and the Lennard-Jones
     terms restructured into mask-friendly form).
   - Design rule: the neighbor list is *derived* state (rebuildable,
     no second source of truth) - an acceptable OO break. Positions are
     *primary* state: do not duplicate them (a `Particle.position`
     next to a `System.positions` is two sources of truth and a
     silent-physics-bug farm). If positions move to the system, make
     `System.positions` the single source of truth and reduce
     `Particle` to name/mass/force-field accessed by index - a
     deliberate departure from the "particle owns everything" design,
     to be documented as such.
   Steps 1, 3 and 4 compound to an estimated 5-8x at N = 256 (item 2
   trades statistics, not code speed); after that, radial and the
   output I/O become the next ceiling.
5. **Parallelism with rayon** - *only critical above ~1000-2000
   particles*; below that it is net negative. rayon's per-task
   overhead is on the order of microseconds - more than a whole
   256-particle `epart` costs in the release profile - and the serial
   optimizations 1-4 shrink the per-call costs further, pushing the
   crossover out. The code shape cooperates: `epart` and `etot` are
   `&self` (pure read-only folds over plain `Send + Sync` data). Two
   rules keep it correct and reproducible:
   - the Markov chain itself stays serial - every trial move reads the
     configuration the previous accepted move produced; only the work
     *inside* one energy evaluation is parallelized, never across
     moves;
   - reproducibility: parallel paths never draw from the shared MT19937
     (draw all random numbers serially first - e.g. all Widom
     coordinates - then evaluate in parallel), and reductions use a
     *fixed* index-range chunking with the partial sums combined in
     index order, so the results are bit-identical regardless of
     scheduling or thread count. (Adaptive work-stealing sums in
     non-deterministic order, and a last-ulp energy difference can
     flip a marginal acceptance and silently diverge the trajectory.)
   What parallelizes, in implementation order, behind a `parallel`
   cargo feature (default off, so the default build stays
   dependency-free and bit-deterministic):
   - `RadialSampler::sample` (14% of the time): an all-pairs read-only
     fold with no random numbers - trivial and hazard-free;
   - the Widom insertions of `sample_mu` (28%): independent probes of
     the same frozen configuration, with pre-drawn positions;
   - the two `etot` calls of a Gibbs volume move: `rayon::join` (~7%);
   - the pair loops inside `epart`/`etot` at large N: fixed-chunk
     folds.
   Expected ~3-5x on the sampling side at N >= 1000 on a typical
   8-core machine; the move chain itself stays 1x, so the overall
   speedup saturates around 2-3x.

The percentages are from the release profile of the bench workload;
use `cargo bench --profile dev --bench flamegraph` for the debug
variant, and `cargo bench` for the per-function release statistics.

## Code layout

```
src/
├── system.rs        the state: Ensemble of Systems, one SimulationBox and a
│                    packed Vec<Particle> per System; Particle carries its
│                    ForceField (LennardJones | WangFrenkel); Component is
│                    the particle template
├── epart.rs         pair energy of one particle  (FORTRAN epart.f)
├── etot.rs          total energy of a box        (FORTRAN etot.f)
├── moves.rs         displacement move           (FORTRAN move.f)
├── swap.rs          muVT and Gibbs swap moves    (FORTRAN swap_*.f)
├── volume.rs        NpT and Gibbs volume moves  (FORTRAN volume_*.f)
├── init.rs          initial configuration        (FORTRAN init.f)
├── sample.rs        ensemble averages, Widom mu  (FORTRAN sample.f)
├── sample_radial.rs radial distribution function (FORTRAN sample_radial.f)
├── selectint.rs     random integer selection     (FORTRAN selectint.f)
├── accept.rs        Metropolis acceptance test   (FORTRAN accept.f)
├── coords.rs        coordinate I/O via molio (extended XYZ and PDB)
├── input.rs         RASPA3-style JSON input and validation
├── units.rs         the unit system and ReducedUnits (FORTRAN comparison)
├── fortran_io.rs    the FORTRAN Ew.d output format
└── main.rs          the driver (FORTRAN mc.f)
benches/mc.rs              criterion benchmarks of the hot functions
benches/flamegraph.rs      the in-process flamegraph of the hot loops
benches/fortran_comparison.rs  wall-clock FORTRAN-vs-Rust comparison
tests/                     e2e, performance, memory, fortran_units
examples/                  example inputs for every ensemble (argon)
examples/fortran-comparison/  matched FORTRAN/Rust inputs of the comparison
```

## Design decisions

- **Object-oriented state.** The FORTRAN common block `/Mycomms/` (flat
  `Rx`/`Ry`/`Rz`/`Ibox` arrays indexed by box) became
  `Ensemble { systems, components, beta, rng }`, one `System` per
  simulation box holding a single `SimulationBox` and its particles in
  one contiguous packed `Vec<Particle>`. Less vectorizable than flat
  arrays, but easier to maintain; the hot loops are verified to be
  allocation-free.
- **Per-particle force fields.** Every particle carries its own
  `ForceField`: the 12-6 Lennard-Jones potential (shifted at the
  cut-off, exactly as in `mc.f`) or the Wang-Frenkel potential (Wang et
  al., PCCP 22, 10624 (2020); mu = nu = 1 as in LAMMPS' `wf/cut` and
  HOOMD-blue). Pairs combine with the Lorentz-Berthelot rules.
- **Mixtures.** Multiple components are supported: each `Components`
  entry brings its own force field, mass and creation count, and pairs
  combine with the Lorentz-Berthelot rules through a precomputed
  per-species-pair table (`PairPotential::table`, one entry per species
  pair with the derived constants `rcutsq`/`ecut`/`alpha`/`sigma^2`).
  The moves stay global (shared `TranslationProbability`,
  `SwapProbability`, `MaximumDisplacement`), the muVT fugacity and the
  Gibbs/muVT swap acceptance are per species (`N_s` of that species,
  its fugacity), and the Widom chemical potential is sampled per
  species (`<Mu>[Ar] (Widom)`, ...; a single component keeps the
  unlabelled `<Mu> (Widom)` format). The atom names in the coordinate
  files identify the species, so a restart maps every particle back to
  its force field. A muVT mixture needs a `Fugacity` per component; a
  single component may keep using the system's `ExternalPressure`.
- **Random-number stream.** MT19937 via the `rand_mt` crate replaces the
  FORTRAN generators; the draw order of every move is preserved, so the
  port reproduces the FORTRAN trajectories for the same seed (a mixture
  draws its species selection only when there is more than one). Runs are
  seeded from the wall clock (like the FORTRAN `System_Clock`), or
  reproducibly with the optional `RandomSeed` input field.
- **Sampling ratio.** The observables are sampled once per cycle of
  `Max(20, Npart)` trial moves (the RASPA convention); `mc.f` samples
  after every single trial move, which over-counts rejected
  configurations. Sampling draws no random numbers, so the sampled
  configurations are unchanged. The optional `SampleFrequency` input
  field (default 1) samples every N-th cycle after equilibration - the
  statistics-vs-time trade-off (see the performance TODO).
- **Units.** RASPA3 physical units everywhere (Angstrom, Kelvin, Pascal,
  amu) instead of reduced LJ units; `units::ReducedUnits` converts
  between the two for comparisons with the FORTRAN outputs, and every
  output value carries its unit.
- **Dynamic particle count.** The particles live in one contiguous heap
  `Vec<Particle>` per system: it grows geometrically (appends are
  amortized O(1)) and the buffer stays contiguous, so the cache
  behavior is that of a fixed-size array - without the FORTRAN
  `Parameter (Maxpart = 512)` limit. muVT boxes grow without an
  artificial cap; `Vec::reserve` can pre-allocate headroom for
  insertion-heavy runs.
- **Testing beyond correctness.** The suite also guards performance
  (criterion statistics, a debug-profile timing report with loose
  bounds), produces a flamegraph of the compute time, and checks
  allocations and leaks with a counting global allocator.
