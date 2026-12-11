# mc: Monte Carlo and molecular dynamics of simple and reactive fluids

`mc` is a Rust simulation code for classical fluids. It runs Monte Carlo
in the NVT, NPT and Gibbs ensembles and molecular dynamics in NVE and
NVT, with Lennard-Jones, Wang-Frenkel and Morse potentials, mixtures,
reverse NEMD for transport coefficients, and on-the-fly samplers. 


It started as a port of the FORTRAN Monte Carlo code of Vlugt and Smit and
works in physical units (Angstrom, amu, Kelvin). 

The research goal is to develop and test a cheap anisotropic model of
reactive NO2 (2 NO2 <-> N2O4): the KickAnchored model, rigid two-bead
rods with a Lennard-Jones centre and a bond anchor on the axis, bound by
a controlled-barrier axis profile (a C2 quintic Hermite spline through
97 knots between a repulsive core and Lennard-Jones). The 190 toy models
of the controlled-barrier generator (well depth D, barrier B) are built
in next to NO2. The campaign picks a model, samples it with AVBMC Monte
Carlo, NVT molecular dynamics and NVE molecular dynamics, and measures
its equilibrium, kinetics and transport, pilots first (tasks 7-13 in
[runs/README.md](runs/README.md)). A second rod potential, PatchyLJ (a
Lennard-Jones core with one switched bonding patch per rod, 190 toys in
`models/patchy_lj`), runs everywhere the KickAnchored one does; task 7
and stage 1 are set up for it in `runs/patchylj/`. This branch holds
those models and the engine they build on.

## Quick start

You need a Rust toolchain (edition 2024). No C libraries are needed.

```sh
cargo build --release                       # the binary is target/release/mc
mkdir -p run && cd run                      # a run writes into its working directory
../target/release/mc ../examples/nvt.json | tee report.txt
```

This runs liquid argon in NVT and takes a few seconds (the release
build takes a few minutes). The run writes into the working directory:

| File | Content |
|------|---------|
| `report.txt` (stdout) | the input record, progress lines, averages with error bars, move statistics, the run status |
| `averages.production.csv`, `widom.production.csv`, ... | the end-of-stage tables, one file per sampler and stage |
| `samples.production.csv` | one row per sampled cycle (when enabled in `Output`) |
| `traject.xyz`, `coordnew.xyz` | the trajectory and the final coordinates |
| `output.h5` | everything at full precision, and the final state for a restart |

The input is one JSON file, the only argument (default: `input.json` in
the working directory). Start from an example and see the
[input reference](docs/input-reference.md).

## What it can do

| Feature | Options | Details |
|---------|---------|---------|
| Monte Carlo ensembles | NVT, NPT, Gibbs (two boxes) | [input reference](docs/input-reference.md#the-run) |
| Monte Carlo moves | translation, regrow, volume change, Gibbs volume change, Gibbs swap; for rigid molecules rotation, reorientation and AVBMC | [moves](docs/input-reference.md#moves) |
| Molecular dynamics | velocity Verlet in NVE; NVT with the stochastic velocity rescaling (SVR) thermostat | [MD block](docs/input-reference.md#molecular-dynamics-and-monte-carlo-blocks) |
| Potentials | Lennard-Jones (shifted, or truncated with tail corrections), Wang-Frenkel, Morse; mixtures by Lorentz-Berthelot | [potentials](docs/input-reference.md#components-and-potentials) |
| Rigid molecules | two-bead NO2 rods (RATTLE) with the KickAnchored dimerisation potential or the PatchyLJ patchy Lennard-Jones potential, in NVE and NVT MD and NVT MC, the stress tensor by term | [molecules.md](docs/molecules.md) |
| Reverse NEMD | shear viscosity (Müller-Plathe); thermal conductivity (Müller-Plathe, eHEX, eHEX/a) | [nemd.md](docs/nemd.md) |
| Samplers | block averages, Widom chemical potential, g(r), density histogram, order-n MSDs for self-diffusion and Onsager coefficients, velocity autocorrelation, Einstein-Helfand viscosity and thermal conductivity | [sampling](docs/input-reference.md#sampling) |
| Clusters | bonded clusters, dimer fraction, bond lengths, dimer lifetimes, association and dissociation rates, the trimer check | [cluster-sampling.md](docs/cluster-sampling.md) |
| Restarts | continue from `output.h5`, random stream included; clean stop on SIGTERM, SIGINT, SIGUSR1, SIGHUP | [running.md](docs/running.md) |

Positions are stored as 64-bit fixed-point fractions of the box edges,
so periodic wrapping and the minimum image are exact
([design notes](docs/development.md#design-notes)).

## Examples

One input per use case in [examples/](examples/). Its
[README](examples/README.md) lists the results each one gives.

| Example | What it shows |
|---------|---------------|
| `nvt.json` | MC NVT liquid argon with Widom insertions |
| `npt.json` | MC NPT liquid argon at 1 bar, the density histogram |
| `gibbs.json` | MC Gibbs vapour-liquid coexistence of argon at 110 K |
| `mixture.json` | MC NVT argon-xenon mixture |
| `nvt-gas-regrow.json` | supercritical argon gas: regrow moves, neighbor-list settings, g(r) |
| `npt-methane.json` | Brick's liquid methane with tail corrections |
| `md-nve.json` | MD NVE liquid argon |
| `md-nve-wf.json` | MD NVE with the Wang-Frenkel potential |
| `md-nve-morse.json` | MD NVE Morse fluid |
| `md-nvt.json` | MD NVT with the SVR thermostat |
| `md-nvt-diffusion.json` | self-diffusion and Onsager coefficients of argon-xenon |
| `nemd-viscosity.json` | shear viscosity by reverse NEMD |
| `nemd-viscosity-corrected.json` | the same, with the per-swap energy correction |
| `nemd-viscosity-staggered.json` | the same, with staggered swaps |
| `nemd-tconductivity.json` | thermal conductivity by eHEX/a |
| `emd-viscosity-argon.json`, `emd-thermal-conductivity-argon.json` | Einstein-Helfand viscosity and thermal conductivity of the LJ fluid |
| `md-nve-anchor-no2.json`, `mc-nvt-anchor-no2.json` | KickAnchored NO2 by MD (NVT then NVE) and by MC with AVBMC |
| `md-nvt-nve-patchylj-toy.json`, `mc-nvt-patchylj-toy.json` | the PatchyLJ toy D = 4, B = 3 by MD and by MC |
| `md-nvt-nve-kickanchored-no2-stress.json`, `md-nvt-nve-kickanchored-toy.json` | NVT equilibration then NVE of NO2 and of a generator toy, with the stress tensor |
| `emd-viscosity-anchor-no2.json`, `emd-thermal-conductivity-anchor-no2.json`, `emd-diffusion-anchor-no2.json` | the transport of rigid NO2 |

## Tests

```sh
cargo test --all-features    # everything, about 30 s; also the pre-push hook
cargo test --test e2e        # only the end-to-end runs of the binary
cargo clippy-all             # the lints the pre-commit hook enforces (with cargo fmt --check)
```

The tests check physics against exact or textbook results (virial
theorem, virial expansion, ideal-gas limits, energy conservation). See
[development.md](docs/development.md#testing).

## Code map

| Path | Purpose |
|------|---------|
| `src/main.rs`, `src/simulation/` | the binary and the run: setup, cycles, report, how a run ends |
| `src/input/` | reading and validating `input.json` |
| `src/system/` | the state: boxes, particles, components |
| `src/potentials/` | pair potentials, the KickAnchored and the PatchyLJ potential of the rods |
| `src/neighbors/`, `src/energy/` | Verlet lists, cell grid, pair walks; energies and forces |
| `src/moves/` | Monte Carlo moves and the Metropolis test |
| `src/md/` | velocity Verlet and the SVR thermostat |
| `src/sampling/` | the samplers, including NEMD |
| `src/io/` | coordinate files, tables, `output.h5` |
| `tests/`, `benches/` | end-to-end and memory tests; criterion benchmarks |
| `examples/` | example inputs |
| `runs/` | the cluster campaigns (DelftBlue, HAL): `runs/kickanchored/` (tasks 7-14, stages 1-3) and `runs/patchylj/` (task 7 and stage 1 with PatchyLJ) ([runs/README.md](runs/README.md)) |
| `models/`, `scripts/kickanchored_model.py`, `scripts/patchylj_model.py` | the toy tables (`models/controlled_barrier`, `models/patchy_lj`) and the scripts that turn a model into an input |
| `reference/`, `fits/` | an independent NumPy reference of KickAnchored; the fits of the retired Anchor model |
| `docs/` | the detailed documentation |
| `scripts/` | the portable build for clusters with mixed CPUs |

The full layout is in [development.md](docs/development.md#code-layout).

## Documentation

| Page | Content |
|------|---------|
| [docs/running.md](docs/running.md) | building (native and portable), running, stopping early, restarting |
| [docs/input-reference.md](docs/input-reference.md) | every input key, units and conventions |
| [docs/outputs.md](docs/outputs.md) | every output file and column, `output.h5`, the stdout report |
| [docs/molecules.md](docs/molecules.md) | rigid molecules: the KickAnchored and PatchyLJ rods, the toy models, their MD and MC, the stress tensor, restarts, the heat current |
| [docs/cluster-sampling.md](docs/cluster-sampling.md) | the clusters sampler: every table and its definition |
| [docs/nemd.md](docs/nemd.md) | the reverse NEMD methods, their energy drift and their validation |
| [docs/development.md](docs/development.md) | origins, testing, benchmarks, lints and hooks, code layout, design notes, TODO |
| [docs/BUGGS.md](docs/BUGGS.md) | known scientific and implementation issues |
