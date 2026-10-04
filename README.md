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
`examples/npt.json`, `examples/muvt.json` and `examples/gibbs.json`
(argon: epsilon = 119.8 K, sigma = 3.405 A, 39.948 amu) and the field
table in `src/input.rs`. A run writes:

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
report, the flamegraph, and the memory checks below.

## Benchmarking

```sh
cargo bench                                       # criterion statistics of the hot functions
cargo bench -- --test                            # one smoke iteration of each benchmark
cargo test --test performance -- --nocapture     # timing report as a test (debug profile)
```

Benchmarked functions (`benches/mc.rs`, argon at liquid density,
256 particles): `System::epart` (O(N), the inner loop of the moves),
`System::etot` (O(N^2), the inner loop of the volume moves), a
256-trial displacement sweep, a Gibbs sweep (one particle swap + one
volume change) and `RadialSampler::sample`. The timing test prints
us/call and Mpair-evals/s; its assertions only guard against
catastrophic regressions.

## Profiling

```sh
cargo test --test flamegraph -- --nocapture       # writes target/flamegraph.svg
cargo run --features profiling                    # a run writes flamegraph.svg in the cwd
cargo test --features profiling --test e2e -- --nocapture  # e2e: flamegraph of a full run
```

The flamegraph test runs the hot loops in-process under the pprof
sampling profiler (~1 kHz) and writes an SVG ready for a browser; it is
a dedicated single-test binary so only the simulation shows up in the
profile. With the `profiling` feature the driver itself is profiled.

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

From the flamegraph of the testing workload (`cargo test --test flamegraph`,
~600 profiler samples; the workload follows the driver at its natural
ratio). The compute time splits as:

```
epart  ~77%  (49% via the displacement moves, 28% via the Widom
              insertions of sample_mu)
radial ~14%  (RadialSampler::sample, O(N^2) pair histogram)
etot    ~7%  (the inner loop of the volume moves)
```

and inside `epart` roughly a third of the time is *per-pair recomputation
of constants*: `ForceField::combine` (the Lorentz-Berthelot rules, ~25%
of the whole run, its `sqrt` alone ~9%), `LennardJones::cutoff_energy`
(`powi(6)` and `powi(3)` per pair, ~3%), plus the OO loop bookkeeping
(enumerate/Option/Vec indexing, ~10% in the debug profile).

Improvements, in expected-gain order:

1. **Precompute the pair force field** (biggest win, ~25-30% of
   `epart`): every pair of a single-component system has *identical*
   parameters, yet `ForceField::combine` runs per pair interaction.
   Build the pair parameters once per `epart`/`etot` call - or cache
   them per (component, component) pair for the future mixture case -
   together with the derived constants (`rcutsq`, the LJ shift `ecut`,
   the WF `alpha`, `sigma^2`). The pair loop then reduces to plain
   arithmetic.
2. **Inline the pair kernels** (cheap, try before the rest): mark
   `ForceField::combine`/`energy_virial` `#[inline]` so the optimizer
   can fold the per-pair constants into the `epart`/`etot` loops.
3. **Neighbor (Verlet) lists or cell lists** (~4-5x for `epart` at 256
   particles, more at larger N): `epart` scans all N particles but only
   the ones within the cut-off contribute (~50 of 256 at liquid
   density). A Verlet list with a skin - rebuilt when a particle moved
   more than skin/2, and on swaps, insertions and volume scaling - or a
   cell grid indexed by position cuts the inner loop from O(N) to
   O(neighbors).
4. **Vectorization (SIMD)**: the packed array-of-structs layout
   (`Vec<Particle>`) is cache-friendly for the sequential pair scan but
   SIMD-unfriendly - the positions are strided by name, mass and force
   field. Options, in increasing invasiveness:
   - split the hot positions into their own `Vec<[f64; 3]>` per system
     (a hybrid AoS/SoA): contiguous position triples for the pair loop,
     the particles keep the rest;
   - full SoA with index-based access;
   - explicit SIMD (`std::simd` or auto-vectorization): process 4 or 8
     pairs at once with a cut-off mask, which needs the minimum-image +
   branchy Lennard-Jones loop restructured into mask-friendly form.
   The OO style is kept deliberately - SoA buys on the order of 2-4x on
   the pair loops at the cost of readability, so this is only worth it
   after 1-3.
5. **Parallelism**: the boxes of the Gibbs ensemble are independent for
   `etot`/`epart`, and the pair loops themselves can be split over
   threads (rayon) from ~1000 particles up; the Markov chain itself
   stays serial.

The percentages are from the debug profile of the test workload; use
`cargo bench` for release-profile numbers.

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
benches/mc.rs        criterion benchmarks of the hot functions
tests/               e2e, performance, flamegraph, memory, fortran_units
examples/            example inputs for every ensemble (argon)
```

## Design decisions

- **Object-oriented state.** The FORTRAN common block `/Mycomms/` (flat
  `Rx`/`Ry`/`Rz`/`Ibox` arrays indexed by box) became
  `Ensemble { systems, component, beta, rng }`, one `System` per
  simulation box holding a single `SimulationBox` and its particles in
  one contiguous packed `Vec<Particle>`. Less vectorizable than flat
  arrays, but easier to maintain; the hot loops are verified to be
  allocation-free.
- **Per-particle force fields.** Every particle carries its own
  `ForceField`: the 12-6 Lennard-Jones potential (shifted at the
  cut-off, exactly as in `mc.f`) or the Wang-Frenkel potential (Wang et
  al., PCCP 22, 10624 (2020); mu = nu = 1 as in LAMMPS' `wf/cut` and
  HOOMD-blue). Pairs combine with the Lorentz-Berthelot rules.
- **Random-number stream.** MT19937 via the `rand_mt` crate replaces the
  FORTRAN generators; the draw order of every move is preserved, so the
  port reproduces the FORTRAN trajectories for the same seed.
- **Sampling ratio.** The observables are sampled once per cycle of
  `Max(20, Npart)` trial moves (the RASPA convention); `mc.f` samples
  after every single trial move, which over-counts rejected
  configurations. Sampling draws no random numbers, so the sampled
  configurations are unchanged.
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
