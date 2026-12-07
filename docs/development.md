# Development

Contents:

- [Origins](#origins)
- [Testing](#testing)
- [Benchmarking and profiling](#benchmarking-and-profiling)
- [Lints, hooks and docs](#lints-hooks-and-docs)
- [Code layout](#code-layout)
- [Design notes](#design-notes)
- [TODO](#todo)

## Origins

This code is a Rust port of the FORTRAN Monte Carlo code of T.J.H. Vlugt
and B. Smit; each file header names the FORTRAN source it ports. The
FORTRAN sources were in `FORTRAN_SMIT_VLUGT/` until 9 November 2026,
with Brick-CFCMC in `FORTRAN_VLUGT_HENS/`. To find them:

```sh
git log --diff-filter=D -- FORTRAN_SMIT_VLUGT   # the commit that removed them; its parent holds them
```

The continuous fractional component (CFC) moves of Brick-CFCMC, the
MuVT ensemble and the reaction ensemble are kept on the
`stale_muvt_cfcmc_reaction` branch.

## Testing

```sh
cargo test --all-features                 # everything (the pre-push hook), about 30 s
cargo test --test e2e                     # the binary on JSON inputs
cargo test --test memory -- --nocapture   # allocations per move, leaks, peak memory
```

### Physics checks

Each check compares against an exact or textbook result rather than a
stored number.

- **Thermodynamics of the potentials.** The virial of a box is minus
  `3V dU/dV`, a finite difference of the energy under a uniform rescale.
  This is checked for every potential and
  an argon-xenon mixture (Allen and Tildesley, Sec. 2.4). The tail
  corrections of a Lennard-Jones mixture match the textbook integrals
  (Allen and Tildesley, Eqs. 2.143-2.144), also for one particle added.
- **Statistical mechanics of the sampling.** Every move samples the
  Boltzmann distribution of two particles, `P(r) ~ r^2 exp(-beta U(r))`.
  A dilute Lennard-Jones gas (T* = 2, rho* = 0.04) gives the energy and
  the compressibility of the virial expansion to second order in the
  density, with $B_2$ and $B_3$ computed from the code's own pair energy
  ($B_3$ from the bipolar-coordinate integral, checked on hard spheres;
  McQuarrie, Ch. 12). The Widom insertions there give
  $\beta \mu_\text{ex} = 2 B_2 \rho + \tfrac{3}{2} B_3 \rho^2$. The
  ideal-gas limits are checked too: the NPT volume, the Gibbs splits,
  Widom and $g(r) = 1$.
- **Dynamics.** Velocity Verlet conserves the energy for every potential
  with forces and for a mixture, with an error second order in the time
  step (twice the step, four times the fluctuation). Reversing the
  velocities retraces the trajectory to 1e-9 A. The SVR thermostat gives
  the canonical kinetic-energy distribution. In a binary mixture the
  conserved momentum ties the Onsager coefficients,
  `m_A^2 L_AA = m_B^2 L_BB = -m_A m_B L_AB` (Krishna and Wesselingh,
  1997).

### Where the tests are

- **Unit tests** sit next to the code of every module: each potential
  against its textbook formula and the gradient of its energy, every
  move's acceptance rule and its running energy against a full
  recomputation, every sampler's table against values computed by hand,
  and the neighbor lists against brute force at every walk level. The
  unit tests remove every file they write.
- **`tests/e2e/`** runs the binary on JSON inputs: every ensemble and
  potential, molecular dynamics and NEMD, restarts, signals, the output
  switches and formats, bad input, and every input of `examples/`
  (shortened). A passing test removes its run folder from `target/tmp`;
  a failing one keeps it.
- **`tests/memory.rs`** checks the allocations per move and the leaks.

## Benchmarking and profiling

```sh
cargo bench --bench mc                      # every move, sampler and energy
cargo bench --bench mc -- translation       # a filter
cargo bench -- --test                       # one smoke iteration each
```

`benches/mc.rs` names every benchmark `<operation>/<potential>/<N>`. The
systems are argon at liquid density (1024 and 2048 particles; 256 in a
40 A box, where the Verlet list is on). `benches/anchor.rs` times the
KickAnchored pair kernel alone, `benches/anchor_md.rs` (`cargo bench --bench
anchor_md`) one force pass and one RATTLE step of 256 and 2048 rigid NO2
rods at $\rho^* = 0.4$, per element one pair of centres within the
cut-off.

| Group | Benchmarks |
|-------|------------|
| energies | `epart` (full scan and on the walks), `epart_old_new` (the fused old and trial probe of a translation), `etot` (full scan and on the walks), `rebuild` |
| moves | `translation_sweep`, `regrow_sweep`, `hybrid_mc` (Lennard-Jones only), `volume_change`, `gibbs_volume_change`, `gibbs_swap` |
| samplers | `averages`, `widom`, `radial`, `radial_long`, `density_histogram` |
| molecular dynamics | `forces` (one force pass), `nve_verlet_step` (one 1 fs step), `nvt_svr_step` (the step and the SVR thermostat); on Lennard-Jones, Wang-Frenkel and Morse argon and an argon-xenon mixture |

With the `profiling` feature the binary writes `flamegraph.svg` of every
run:

```sh
cargo run --release --features profiling -- input.json
```

## Lints, hooks and docs

- `cargo clippy-all` (an alias in `.cargo/config.toml`) runs clippy's
  pedantic group on every target with every feature. `Cargo.toml` lists
  the pedantic lints that are allowed.
- The hooks in `.cargo-husky/hooks/` are installed into `.git/hooks`
  when the `cargo-husky` dev-dependency builds (the first `cargo test`):
  - pre-commit requires `cargo fmt --check` and
    `cargo clippy-all -- -D warnings`, and stages nothing;
  - pre-push runs `cargo test --all-features`.
- `cargo doc --no-deps` builds the API reference, with the README as its
  front page.
- After changing an input struct, regenerate `input.schema.json` with
  `cargo test write_input_schema -- --ignored`.

## Code layout

```text
src/
├── lib.rs             the crate root: the module table, the lints, the README as the cargo doc front page
├── main.rs            the binary: input.json -> simulation::run
├── simulation/        the run (mc.f): mod.rs setup and cycles, init.rs initial configuration (init.f),
│                      molecular.rs the molecular dynamics of rigid molecules, molecular_mc.rs their Monte Carlo,
│                      report.rs stdout, status.rs how a run ends (completed, interrupted, failed) and the stop requests
├── input/             input.json: mod.rs keys and validation, enums.rs enumerated values, forcefield.rs potentials, tests.rs
├── system/            the state: Ensemble, System, Particle/Component, SimulationBox; testing.rs fixtures
├── potentials/        one module per potential: parameters + precomputed kernel (kick_anchored.rs the KickAnchored potential of the NO2 rods)
├── neighbors/         Verlet lists, cell grid, every pair walk (walk.rs), maintenance.rs, tests.rs
├── energy/            epart.rs one particle (epart.f), etot.rs one box (etot.f), forces.rs the forces of a box (MD)
├── md/                molecular dynamics: nve_verlet.rs the NVE velocity-Verlet integrator and its split step
│                      (a swap in the middle of the drift); nvt_svr.rs the SVR thermostat (NVT);
│                      kinetic.rs the kinetic energy, its degrees of freedom (3N - 3; rigid molecules 5N - 3),
│                      the temperature and the pressure; molecules.rs the rigid two-bead rods (beads A, B; centre and anchor virtual);
│                      rattle.rs their constrained NVE step (RATTLE, closed-form constraint solves);
│                      anchor_forces.rs their force pass (KickAnchored, half list of the centres, virials by term);
│                      pressure.rs their molecular and site pressures; heat_current.rs the heat current of both
├── moves/             one file per move (hybrid_mc.rs the hybrid MC/MD move, regrow.rs the regrow;
│                      molecule_mc/ the moves of the rigid molecules with AVBMC, the hybrid move and the cell list);
│                      accept.rs the Metropolis test (accept.f)
├── sampling/          the samplers of every run: averages, widom, radial (blocks.rs: the block averages);
│                      mc/ Monte Carlo only: density_histogram;
│                      emd/ equilibrium MD: order_n.rs the multiple-window order-n correlator,
│                           diffusion.rs the self-diffusion and Onsager MSDs (particles or centres of mass),
│                           vacf.rs the velocity autocorrelation, helfand.rs the Helfand moments of a current,
│                           viscosity.rs those of the shear stresses, thermal_conductivity.rs those of the heat current;
│                      clusters/ the bonded clusters of any potential (docs/cluster-sampling.md): graph.rs, union_find.rs,
│                           sites.rs (point particles or the rod centres), states.rs, contacts.rs the anchor contacts,
│                           commitment.rs the committed states and events, correlator.rs, lifetime.rs, durations.rs,
│                           diffusion.rs the state-gated displacements, fraction.rs the dimer-fraction relaxation;
│                      nemd/ reverse NEMD: mod.rs slabs, profile and gradient fit, muller_plathe.rs (the momentum
│                           and the kinetic-energy exchange, the shadow-energy change of a swap and its correction),
│                           ehex.rs (the heat exchange)
├── io/                coords.rs coordinate files, h5.rs the restart from output.h5, table.rs tables, output.rs the files of a run
├── random.rs          select_int (selectint.f), Ensemble::random, standard_normal (Box-Muller)
└── units.rs           units and their conversions
tests/                 e2e/ (main.rs and one module per topic), memory.rs, kick_anchored_reference.rs (the KickAnchored kernel and force pass against reference/)
reference/             kick_anchored_reference.py: an independent NumPy reference of the KickAnchored potential and its fixtures
benches/               mc.rs, anchor.rs, anchor_md.rs
fits/                  the fits of the retired Anchor model (kept for the record; not used by KickAnchored)
models/                generator/seeds.json: the database of the KickAnchored toy model generator
runs/                  the Snellius campaigns of tasks 7-13 (runs/README.md)
examples/              example inputs and their README
docs/                  the detailed documentation (this file, the input reference, outputs, NEMD, ...)
docs/molecules.md      rigid molecules: the KickAnchored rods, their MD and MC, the stress tensor, restarts, the heat current
docs/cluster-sampling.md  the clusters sampler: every table and its definition
docs/BUGGS.md          open scientific and statistical-mechanical issues
scripts/               build-portable.sh and mc-launcher: one binary per x86-64 level and the `mc` that picks it;
                       kickanchored_model.py: the KickAnchored models (NO2 and generator toys) to inputs
input.schema.json      the JSON Schema of input.json (generated)
.vscode/settings.json  links input.schema.json to input.json and examples/*.json in the editor
.cargo/config.toml     the `cargo clippy-all` alias, the native-CPU build
.cargo-husky/hooks/    the pre-commit and pre-push hooks
```

## Design notes

- **State.** One `System` per box holds its particles (a store with one
  array per property: position, velocity, image, mass, species,
  force), its running energy, its forces (MD), its
  neighbor lists and the moves within it. The `Ensemble` holds the
  boxes, the components, the temperature, the RNG, whether the run is
  molecular dynamics, and the moves between boxes.
- **Potentials.** Every potential is a parameter struct and a
  precomputed kernel with `virial_energy(r2)` and
  `forces_virial_energy(r2)`. A table of kernels per species pair
  (Lorentz-Berthelot) feeds the pair loops.
- **Molecular dynamics.** One velocity-Verlet step per cycle: the half
  kick, the drift (wrapped, with the images counting the crossings), one
  force pass over the pair walk (which also refreshes the running energy
  and virial), and the second half kick.
  - The neighbor lists hold the pairs within the cut-off plus a skin
    (`NeighborList.Skin`, 2 Å) and are rebuilt once a particle is half
    the skin away from its position at the last rebuild (its net
    displacement).
  - They are half lists, with every pair once (the force pass applies it
    to both particles), built from a half stencil as LAMMPS
    `half/bin/newton`: the own cell and the forward half of the others.
    The rebuild visits every pair once, and the cells decide which of
    the two lists holds it. Monte Carlo keeps full lists.
  - A run whose conserved energy drifts from its start by more than kT
    per particle has blown up (far too large a time step) and stops with
    `Error TimeStep !!!`. The check runs at the observed cycles.
- **NEMD.** See [nemd.md](nemd.md#implementation-and-validation).
- **Hybrid move.** Fresh Boltzmann velocities in every trial make the
  proposal symmetric, so the rule is plain Metropolis on the total
  energy, $e^{-\beta (H_\text{new} - H_\text{old})}$. RASPA3's
  `hybridmc.cpp` uses $e^{-\beta \lvert H_\text{new} - H_\text{old}
  \rvert}$ instead, which is biased: it rejects energy-lowering
  trajectories as if they raised the energy (a pair distribution off by
  10-20 sigma at large time steps, against 1.5 sigma with this rule).
- **Neighbor walks.** Every computation over the neighbors of a position
  or over all pairs is a kernel handed to the walks of
  `src/neighbors/walk.rs`: the Verlet list, the cell-grid stencil or the
  full scan, whichever is valid and pays (capped by
  `NeighborList.MaxWalkLevel`). The lists are derived state: a skin
  keeps them valid across trial moves, accepted moves and volume changes
  spend its budget, Gibbs swaps update the grid in O(1), and a list
  whose sphere covers too much of the box is not built. The start and
  end energy checks use the full scan.
- **Positions.** Unlike the FORTRAN reference, LAMMPS and RASPA, which
  store floating-point positions, this code stores every position as a
  64-bit fixed-point fraction of each box edge (2^64 lattice points per
  edge, finer than `f64`, which keeps the energy drift down). A position
  therefore always lies in the primary box: a time step wraps by the
  overflow of the integer addition, and every distance between two
  particles (or a particle and a probe) takes the minimum image as their
  wrapping difference read as signed, both without a branch. This is the
  MINT32 scheme (T.-S. Lee, J. Chem. Inf. Model. 66, 4645 (2026),
  [doi:10.1021/acs.jcim.5c03063](https://doi.org/10.1021/acs.jcim.5c03063)),
  which uses 32 bits on GPUs; 32 bits were not measurably faster here. A
  volume move keeps the fractions, so the positions scale with the box
  exactly. Every particle counts its box crossings (`image`), so the
  unwrapped trajectory is exact.
- **Random numbers.** MT19937 (the default `RandomGenerator`) replaces
  the FORTRAN generators with the same draw order (and the ten initial
  draws of `ran_uniform.f`), so a seed reproduces a run. Each uniform
  number is one 32-bit draw, $(x + 0.5) / 2^{32}$ (`genrand_real3`), in
  $(0, 1)$: never 0 or 1, and $2^{-33}$ above the FORTRAN
  `genrand_real2`. `output.h5` keeps the generator state with its final
  state (for the Mersenne Twisters, the outputs they have ahead, from
  which `recover` rebuilds them), and a restart from it continues the
  stream.
- **Sampling.** Once per cycle: after max(20, N) trial moves (as RASPA),
  not after every move (as `mc.f`), or after one MD time step.

## TODO

- SIMD for the pair loops (the full scans and the list gather).
- Parallel sampling (radial, Widom) with rayon, kept reproducible.
- Bonded molecules (bond partners, a rotation move) and three-body
  force fields.
- Partial radial distribution functions per species pair of a mixture
  (see [BUGGS.md](BUGGS.md), section 2.4).
- The NPT barostat of molecular dynamics.
- NEMD: block error bars of the transport coefficients, and the
  mass-weighted heat exchange of molecules (needs bonded molecules).
