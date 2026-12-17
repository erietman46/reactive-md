# mc: Monte Carlo and molecular dynamics of simple and reactive fluids

`mc` is a Rust simulation code for classical fluids. It runs Monte Carlo
in the NVT, NPT and Gibbs ensembles and molecular dynamics in NVE and
NVT, with Lennard-Jones, Wang-Frenkel and Morse potentials, mixtures,
reverse NEMD for transport coefficients, and on-the-fly samplers. 


It started as a port of the FORTRAN Monte Carlo code of Vlugt and Smit and
works in physical units (Angstrom, amu, Kelvin). 

The research goal is to develop and test a cheap anisotropic model of a
reactive dimerising fluid (2 M <-> D, at the scales of NO2): the PatchyLJ
model, monomers of one Lennard-Jones sphere with one switched angular
bonding patch each (a centre and a patch orientation) and a C2 double-well
bond. The 16 single-bond models of its Table 2 (PMF well w_1, barrier dW;
[models/patchy_lj](models/patchy_lj/README.md)) are built in. A campaign
picks a model, samples it with AVBMC Monte Carlo, NVT molecular dynamics
and NVE molecular dynamics, and measures its equilibrium, kinetics and
transport, pilots first ([runs/](runs/README.md)). This branch holds
those models and the engine they build on.

## The single-bond double-well patchy model with RATTLE (reduced units)

The current research pipeline for the new potential — U = (1 - G1G2) U0 +
G1G2 Ub on rigid two-site monomers integrated with RATTLE, constant-K model
families, Monte Carlo and time-step validation, reaction kinetics, and
Green-Kubo transport with uncertainty quantification, in three gated
Snellius stages — lives in [pipeline/](pipeline/README.md) (Python) and
[src/rattle](src/rattle/mod.rs) (engine, binary `patchy_md`). The derivation
of the microscopic currents is in [docs/rattle-transport.md](docs/rattle-transport.md).
Stage 1 on the cluster of `runs/config.sh` (DelftBlue by default), from the
repository root on a login node: `git pull && ./full.sh submit-s1`.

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
| Monte Carlo moves | translation, regrow, volume change, Gibbs volume change, Gibbs swap; for patchy monomers rotation, reorientation and AVBMC | [moves](docs/input-reference.md#moves) |
| Molecular dynamics | velocity Verlet in NVE; NVT with the stochastic velocity rescaling (SVR) thermostat | [MD block](docs/input-reference.md#molecular-dynamics-and-monte-carlo-blocks) |
| Potentials | Lennard-Jones (shifted, or truncated with tail corrections), Wang-Frenkel, Morse; mixtures by Lorentz-Berthelot | [potentials](docs/input-reference.md#components-and-potentials) |
| Patchy monomers | one sphere with one angular patch each (linear rotors) with the PatchyLJ patchy Lennard-Jones dimerisation potential, in NVE and NVT MD and NVT MC, the stress tensor by term | [molecules.md](docs/molecules.md) |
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
| `md-nvt-nve-patchylj.json`, `mc-nvt-patchylj.json` | the PatchyLJ model W1 = -3, DW = 7 by MD (NVT then NVE, with the stress tensor) and by MC with AVBMC |
| `md-nve-patchylj.json` | the PatchyLJ model by MD with the clusters sampler |
| `emd-viscosity-patchylj.json`, `emd-thermal-conductivity-patchylj.json`, `emd-diffusion-patchylj.json` | the transport of the PatchyLJ monomers |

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
| `src/potentials/` | pair potentials, the PatchyLJ potential of the monomers |
| `src/neighbors/`, `src/energy/` | Verlet lists, cell grid, pair walks; energies and forces |
| `src/moves/` | Monte Carlo moves and the Metropolis test |
| `src/md/` | velocity Verlet and the SVR thermostat; the patchy monomers, their time step and their force pass |
| `src/sampling/` | the samplers, including NEMD |
| `src/io/` | coordinate files, tables, `output.h5` |
| `tests/`, `benches/` | end-to-end and memory tests; criterion benchmarks |
| `examples/` | example inputs |
| `runs/` | the cluster scripts and the run library for the campaigns (DelftBlue, HAL) ([runs/README.md](runs/README.md)) |
| `models/`, `scripts/patchylj_model.py` | the PatchyLJ model note and Table 2 (`models/patchy_lj`), and the script that computes a model's PMF and K, solves new models and turns a model into an input |
| `fits/` | the fits of the retired Anchor model (kept for the record) |
| `docs/` | the detailed documentation |
| `scripts/` | the portable build for clusters with mixed CPUs |

The full layout is in [development.md](docs/development.md#code-layout).

## Documentation

| Page | Content |
|------|---------|
| [docs/running.md](docs/running.md) | building (native and portable), running, stopping early, restarting |
| [docs/input-reference.md](docs/input-reference.md) | every input key, units and conventions |
| [docs/outputs.md](docs/outputs.md) | every output file and column, `output.h5`, the stdout report |
| [docs/molecules.md](docs/molecules.md) | patchy monomers: the PatchyLJ model, the models of Table 2, their MD and MC, the stress tensor, restarts, the heat current |
| [docs/cluster-sampling.md](docs/cluster-sampling.md) | the clusters sampler: every table and its definition |
| [docs/nemd.md](docs/nemd.md) | the reverse NEMD methods, their energy drift and their validation |
| [docs/development.md](docs/development.md) | origins, testing, benchmarks, lints and hooks, code layout, design notes, TODO |
| [docs/BUGGS.md](docs/BUGGS.md) | known scientific and implementation issues |
