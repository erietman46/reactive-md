# mc — Monte Carlo in the NVT, NPT and Gibbs ensembles, and NVE and NVT molecular dynamics

A Rust port of the Fortran Monte Carlo code of T.J.H. Vlugt and B. Smit
(`FORTRAN_SMIT_VLUGT/`), in physical units, with Lennard-Jones,
Wang-Frenkel and Morse potentials (also mixtures) and the reactive Kick
bond-barrier-dispersion potentials with a coordination penalty: cuboid
boxes, translations, volume changes, Gibbs volume changes and swaps,
and the matching averages and histograms. It also runs NVE and NVT
molecular dynamics (`SimulationType: MolecularDynamics`, `Ensemble:
NVE` or `NVT`): the velocity-Verlet integrator, one time step per
cycle (NVT: with the stochastic velocity rescaling thermostat of
Bussi, Donadio and Parrinello after every step, as LAMMPS `fix
temp/csvr`), on the
Lennard-Jones, Wang-Frenkel and Morse potentials (the Kick potentials
have no force kernel), the initial velocities drawn from the Boltzmann distribution at
`ExternalTemperature` with the centre-of-mass drift removed (zero total
momentum, mixtures included), and the same neighbor lists as the Monte
Carlo moves. The same integrator drives the hybrid
Monte Carlo/molecular dynamics move (`HybridMC`) of every
Monte Carlo ensemble. On top of NVE it runs reverse non-equilibrium
molecular dynamics (`Nemd`): the shear viscosity by the momentum
exchange of Müller-Plathe and the thermal conductivity by the enhanced
heat exchange (eHEX), as LAMMPS `fix viscosity` and `fix ehex`. Equilibrium
NVE and NVT runs sample the mean squared displacements of
self-diffusion and of the Onsager coefficients (pure components and
mixtures) with the multiple-window order-n algorithm of OCTP `fix
ordern` (`Sampling.Diffusion`).
Chemical reactions run as trial moves (`Reactions`): the
reaction ensemble, alone or combined with the Gibbs ensemble, as in
the code of Polat et al. for the NO2/N2O4 dimerization
([reactions](#reactions)). The continuous fractional component moves
of Brick-CFCMC (`CFC`) add fractional molecules for the NVT, Gibbs
and reaction ensembles, with Wang-Landau weights
([CFC](#continuous-fractional-component-cfc-moves)).

Unlike the FORTRAN reference, LAMMPS and RASPA, which store
floating-point positions, this code stores every position as integers:
a 64-bit fixed-point fraction of each box edge. The periodic wrap and
the minimum image are then exact, branchless integer arithmetic, and
the positions are finer than `f64`, which keeps the energy drift
down. The scheme is MINT32
(T.-S. Lee, J. Chem. Inf. Model. 66, 4645 (2026),
[doi:10.1021/acs.jcim.5c03063](https://doi.org/10.1021/acs.jcim.5c03063)),
with 64 bits in place of its 32 ([positions](#design)).

## Usage

```sh
cargo build --release
./target/release/mc [path/to/input.json]   # default: input.json in the working directory
```

`.cargo/config.toml` builds for the CPU of the build machine
(`-C target-cpu=native`), so build on the node type that runs the
binary (or set `RUSTFLAGS`, e.g. `-C target-cpu=x86-64-v4`, for a
portable AVX-512 build).

The input file is the only argument. `examples/` holds one input per
use case: every ensemble, potential and move, molecular dynamics with
the diffusion sampler and reverse NEMD, the reactions and the CFC
moves. [examples/README.md](examples/README.md) lists them with what
each demonstrates and the results it gives.

### Stopping early and continuing (batch jobs)

A run that cannot finish closes like a completed one, with the cycles
it completed: the end-of-stage tables, the averages, `output.h5` with
its `final_state`, the final coordinates and the stdout report.

- **Interrupted**: SIGTERM (a batch scheduler at its time limit,
  `kill`), SIGINT (Ctrl-C) or SIGUSR1 (an early warning, e.g. SLURM
  `--signal=USR1@120`) stops the run after the cycle in progress; the
  final state is the state of the last cycle. A second signal exits at
  once, without the outputs.
- **Failed**: an illegal state stops a cycle (a blown-up MD time step, a
  volume move below twice the cut-off, a non-finite energy, any other
  error). The boxes go back to the restart point kept in memory - the
  last trajectory cycle (every `Trajectory.Frequency`-th cycle of each
  stage), or without a trajectory the last observed cycle (see below) -
  and the run closes with that state; the cycles since are lost to the
  final state, not to the tables.

The run looks at its state only at the *observed* cycles: a samples row,
a sampler due, a stdout line (every `PrintFrequency` cycles), a
trajectory frame and the end of a stage. Only there it computes the
output energies and the coordination virial and runs the blow-up check
of molecular dynamics, so their cost follows the output frequencies
rather than the cycles.

The status is the `Status` section that ends the stdout report and the
root attributes of `output.h5` (`running` while the run writes it); the
exit code is 0 (completed), 1 (failed) or 2 (interrupted). To continue,
restart from the final state: `"RestartFile": "output.h5"` (a copy:
the new run writes `output.h5`)
with the cycles still to run.

## Input reference

One JSON object with PascalCase keys. Unknown keys are an error at every
level; enumerated values (`"NVT"`, `"csv"`, `"full-scan"`) ignore case,
`-` and `_`. Units: lengths in Angstrom, volumes in Angstrom^3,
temperatures and energies in Kelvin, pressures in Pascal, masses in
amu. The smallest input:

```json
{
  "SimulationType": "MonteCarlo",
  "Ensemble": "NVT",
  "ExternalTemperature": 87.3,
  "NumberOfCycles": 1000,
  "NumberOfEquilibrationCycles": 100,
  "Systems": [ { "BoxLengths": [23.4, 23.4, 23.4], "Translation": { "MaximumDisplacement": 0.5 } } ],
  "Components": [ { "Name": "Ar", "CreateNumberOfMolecules": 256 } ]
}
```

### The run

| Key | Default | Meaning |
|-----|---------|---------|
| `SimulationType` | required | `MonteCarlo` or `MolecularDynamics` (Lennard-Jones, Wang-Frenkel and Morse; the Kick potentials have no force kernel) |
| `Description` | none | free text, printed and recorded |
| `Ensemble` | required | `NVT`, `NPT` or `Gibbs` (MonteCarlo); `NVE` or `NVT` (MolecularDynamics; NVT runs the SVR thermostat after every time step) |
| `ExternalTemperature` | required | the temperature in Kelvin, one for all boxes |
| `NumberOfCycles` | required | the production cycles, at least 100; the equilibration cycles run before them, on top of this number; a MonteCarlo cycle is max(20, N) trial moves, a MolecularDynamics cycle one time step |
| `NumberOfEquilibrationCycles` | required | the equilibration cycles at the start of the run: no sampling; the step adjustment (MonteCarlo) or `EquilibrationTimeStep` (MolecularDynamics) |
| `RandomSeed` | wall clock | the seed of the random number generator; the recorded input holds the one used |
| `RandomGenerator` | `MT19937` | `MT19937` (the stream of the FORTRAN code), `MT19937_64`, `Xoshiro256++` or `PCG64`; the 64-bit generators take `RandomSeed` through their `seed_from_u64` (MT19937-64: `init_genrand64`) |
| `TailCorrections` | `false` | Lennard-Jones truncated at the cut-off without the shift, with the analytic tail corrections of the energy and the pressure (Brick `LJ_Truncation TailCorrections`; see [tail corrections](#tail-corrections)); MonteCarlo only |
| `InitialBox1Fraction` | 0.5 | Gibbs: the share of each component that starts in box 1, rounded (e.g. most of them in a small liquid box next to a large vapour box) |
| `RestartFile` | none: built from scratch | the initial coordinates (`.xyz`, `.extxyz` or `.pdb`; `_1`/`_2` per Gibbs box) or the `output.h5` of a previous run (its `final_state`, every box in one file); an extended XYZ with a `velocities:R:3` column seeds the molecular dynamics velocities (absent: drawn from the Boltzmann distribution) |

### Neighbor lists

The `NeighborList` block (absent: its defaults):

```json
"NeighborList": { "MaxWalkLevel": "List", "Skin": 2.0 }
```

| Key | Default | Meaning |
|-----|---------|---------|
| `MaxWalkLevel` | `List` | the fastest neighbor walk: `List`, `Grid` (only the cell grid is built) or `FullScan` (no list or grid at all) |
| `Skin` | see right | the skin of the Verlet lists in Angstrom: a list holds the pairs within the cut-off plus the skin. Molecular dynamics: default 2, a rebuild once a particle is half the skin away from its position at the last rebuild. MonteCarlo: at least `7 sqrt(3) x MaximumDisplacement` (a rebuild once a particle is three full-size moves away from its position at the last rebuild; it follows the adjusted displacement), default that minimum; a larger value widens the list and spaces the rebuilds |

### Molecular dynamics and MonteCarlo

A molecular dynamics run needs the `MolecularDynamics` block (an error
in a MonteCarlo run); a MonteCarlo run may set the `MonteCarlo` block
(an error in molecular dynamics):

```json
"MolecularDynamics": {
  "TimeStep": 2.0,
  "EquilibrationTimeStep": 1.0,
  "Thermostat": { "TimeConstant": 200.0 }
},
"MonteCarlo": { "AdjustMoveSizes": true }
```

| Key | Default | Meaning |
|-----|---------|---------|
| `TimeStep` | required | the time step in fs of the production cycles |
| `EquilibrationTimeStep` | `TimeStep` | the time step in fs of the equilibration cycles |
| `Thermostat.TimeConstant` | 100 x `TimeStep` | NVT only: the time constant `tau` in fs of the SVR thermostat after every time step, the relaxation time of the kinetic energy towards `ExternalTemperature` (an NVT run thermostats with the defaults when the block is absent) |
| `EquilibrationThermostat.TimeConstant` | 100 x `TimeStep` | NVE only: the SVR thermostat at `ExternalTemperature` after every equilibration time step, never in the production; NVE keeps the energy, so this sets the temperature the production runs at (a NEMD run needs it) |
| `AdjustMoveSizes` | `true` | MonteCarlo: scale every maximum step towards 50% acceptance during the equilibration only (2 x acceptance per window of 5000 trials, clamped to 0.5..2); the hybrid time step towards 65% (acceptance / 0.65 per window of 100 trials) |

### The moves

A move runs when its block is present; a block of a move the ensemble
does not run is an error, and molecular dynamics runs no trial move at
all. `Probability` is a relative weight (default 1), normalized over
every move of every box. A box's moves are blocks of its `Systems`
entry; the moves between the two Gibbs boxes and the reactions are
blocks of the run:

```json
"Systems": [ {
  "BoxLengths": [23.4, 23.4, 23.4],
  "ExternalPressure": 1.0e5,
  "Translation": { "Probability": 1.0, "MaximumDisplacement": 0.5 },
  "Regrow": { "Probability": 0.1 },
  "HybridMC": { "Probability": 0.1, "TimeStep": 2.0, "MaximumSteps": 10 },
  "VolumeChange": { "Probability": 0.01, "MaximumChange": 500.0 }
} ],
"GibbsVolumeChange": { "Probability": 0.01, "MaximumChange": 500.0 },
"GibbsSwap": { "Probability": 0.5 },
"Reactions": { "Probability": 0.1, "List": [ ... ] }
```

| Block | Where | Move |
|-------|-------|------|
| `Translation` | system | translation, up to `MaximumDisplacement` per axis (required; at most the cut-off, also when adjusted) |
| `Regrow` | system | regrow: a random particle moved to a uniformly random position anywhere in its box, accepted as a translation (no step; the unwrapped trajectory of a regrown particle jumps) |
| `HybridMC` | system | hybrid Monte Carlo/molecular dynamics: Boltzmann velocities for the whole box, then `1..=MaximumSteps` NVE time steps of `TimeStep` fs (both required; the time step adjusted towards 65% acceptance in the equilibration), accepted on the total energy; every ensemble, Lennard-Jones, Wang-Frenkel and Morse (the Kick potentials have no force kernel) |
| `VolumeChange` | system | volume change at `ExternalPressure`, up to `MaximumChange` (required; NPT; 0 to 40% of the box volume, also when adjusted) |
| `GibbsVolumeChange` | run | volume exchange between the boxes, up to `MaximumChange` (required; Gibbs; 0 to 40% of the smaller box volume, also when adjusted) |
| `GibbsSwap` | run | a particle moves to the other box (Gibbs) |
| `Reactions` | run | one of `List` runs forward or reverse in a random box (every MonteCarlo ensemble; see [reactions](#reactions)) |
| `CFC.Lambda`, `CFC.SwapChange` | run | the CFC moves of the fractional groups (see [CFC](#continuous-fractional-component-cfc-moves)) |

A `Systems` entry also holds `BoxLengths` (the x, y and z edges of a
cuboid box; the shortest edge at least twice the cut-off; the volume
changes scale all three alike), `ExternalPressure` (in Pascal, default
0; only with the `VolumeChange` of its box: in Gibbs the total volume
is fixed and the boxes reach equal pressure) and `Nemd` (reverse
non-equilibrium molecular dynamics in the production of the box, NVE;
see [NEMD](#nemd)).

### The components

| Key | Default | Meaning |
|-----|---------|---------|
| `Name` | required | non-empty and unique; the atom name of the coordinate files |
| `Mass` | 1 | amu |
| `CreateNumberOfMolecules` | required | particles of the initial configuration; a Gibbs run puts half of each component in each box (box 1 takes an odd one), whatever the box volumes, or the share `InitialBox1Fraction` in box 1 |
| `InitialDimerFraction` | equilibrium | Kick only: the fraction of the initial particles in dimers |
| `LnQ` | 0 | `ln(q / Lambda^3)` with `Lambda` in A at `ExternalTemperature` (required by the components of `Reactions`; see [reactions](#reactions)) |
| `ForceField` | Lennard-Jones 1 K, 1 A, 2.5 A | `{ "Potential": ..., "Parameters": { ... } }` |

| `Potential` | `Parameters` (* optional) |
|-------------|---------------------------|
| `LennardJones` | `Epsilon`\*, `Sigma`\*, `Cutoff`\* (1 K, 1 A, 2.5 A); shifted to zero at the cut-off, or truncated with `TailCorrections` |
| `WangFrenkel` | as `LennardJones`; `Cutoff` > `Sigma` |
| `Morse` | `Epsilon` (the depth), `BondDistance` (the minimum), `BondBeta` (1/A), `Cutoff` > `BondDistance`; `Epsilon (e^(-2 beta (r - r_min)) - 2 e^(-beta (r - r_min)))`, shifted to zero at the cut-off; mixtures take the geometric mean of the depths, the arithmetic means of `BondDistance` and `BondBeta` |
| `KickMorse` | `BondDistance`, `BondDepth`, `BondBeta` (1/A), `BarrierSigma`, `BarrierHeight`, `BarrierCurvature`\* (K/A^2), `Epsilon`, `Sigma`, `Cutoff`, `CoordinationStrength`, `SwitchCutoff`, `SwitchWidth`, `PenaltyWidth` |
| `KickWF` | as `KickMorse`, with `BondCutoffRatio` (cut-off / sigma of the bond well) in place of `BondBeta` |

#### Tail corrections

With `TailCorrections` every Lennard-Jones pair is cut at its cut-off
without the shift, and each box adds the pairs beyond it as a uniform
fluid (Brick `energy_correction.f`):

```text
U_tail = sum_ij N_i N_j / V  2 pi int_rc^inf r^2 U_ij(r) dr        = sum_ij N_i N_j / V  2 pi [a / (9 rc^9) - b / (3 rc^3)]
W_tail = sum_ij N_i N_j / V  2 pi int_rc^inf r^2 (-r dU_ij/dr) dr  = sum_ij N_i N_j / V  2 pi [4 a / (3 rc^9) - 2 b / rc^3]
```

with `a = 4 eps sigma^12`, `b = 4 eps sigma^6` per species pair; the
pressure gets `W_tail / (3V)`. A fractional molecule of the CFC moves
counts in `N` at its scale `lambda_LJ` (Brick `N_FracmolLJ`), and its
soft core loses the shift too. The tails are part of the running energy
and virial (and the full-scan check): every move that changes a volume,
a count or a scale adds the change of the tails to its energy change -
the volume changes, the Gibbs swaps, the reactions, the CFC lambda and
hybrid moves and the Widom insertions.

Mixtures combine with the Lorentz-Berthelot rules (the cut-off of an
unlike pair is the mean of the two, so cut-offs of `k Sigma` combine to
`k Sigma_ij`) and need one potential type. The Kick potentials ("Potential 1" of the pair potential explorer)
join a bond well (Morse or Wang-Frenkel, minimum `-BondDepth` at
`BondDistance`) and a Wang-Frenkel dispersion well (`Epsilon`, `Sigma`,
`Cutoff`) through a barrier (`BarrierHeight` at `BarrierSigma`) with C²
quintic Hermite segments, plus a coordination penalty that allows one
bond per particle:

```text
n_i = sum_j s(r_ij)     s: 1 below SwitchCutoff - SwitchWidth, 0 beyond SwitchCutoff
E_c = CoordinationStrength sum_i [P(n_i) - P(0)],   P(n) = (n-1)^2 (1 + tanh((n-1)/PenaltyWidth)) / 2
```

`BarrierCurvature` defaults to the middle of the range that keeps both
segments monotonic. A Kick run is single component; its initial
configuration places separated monomers and dimers (the ideal
monomer-dimer equilibrium, or `InitialDimerFraction`).
[kick-coordination.md](kick-coordination.md) explains how the Monte
Carlo moves update the coordination numbers and the penalty energy.

### Reactions

The `Reactions` block holds the weight of the reaction move and the
list of chemical reactions, each by the stoichiometric coefficients of
the components taking part (reactants negative, products positive):

```json
"Reactions": {
  "Probability": 0.10,
  "List": [ { "Stoichiometry": { "NO2": -2, "N2O4": 1 } } ]
}
```

A reaction trial picks one reaction uniformly, the direction (50%
each) and a box at random, removes random reactant particles and
inserts the products at random positions; too few reactants in the box
is a rejected trial. It is accepted with (Johnson, Panagiotopoulos and
Gubbins, Mol. Phys. 81, 717, 1994; Polat et al., Fluid Phase Equilib.
582, 114084, 2024, Eq. 9)

```text
acc = min(1, prod_i N_i! / (N_i + nu_i)! * (V q_i / Lambda_i^3)^nu_i * exp(-beta dU))
```

with `nu_i` the coefficients of the direction run and `N_i` the counts
of the box. `LnQ` is `ln(q_i / Lambda_i^3)` of a component (`q_i` the
isolated-molecule partition function without its translational part,
`Lambda_i` the de Broglie wavelength in A) at `ExternalTemperature`: it
sets the ideal-gas equilibrium constant `K_IG = prod_i (q_i /
Lambda_i^3)^nu_i`. Polat et al. fit NO2 and N2O4 as `LnQ = 110983.613 /
T + 16.403` and `228591.177 / T + 23.218`. With `Sampling.Widom` the
chemical potential `mu_<name>_K` includes `-kT LnQ`, and the `widom`
table adds `sum_nu_mu_reaction<r>_K`, `sum_i nu_i mu_i` per box (0 at
chemical equilibrium). The move counts are the `reaction_<r>` rows of
the move report. A Kick run (single component) has no reactions.
[examples/reaction-gibbs.json](examples/reaction-gibbs.json) is system
1 of Polat et al. at 400 K (single LJ sites for NO2 and N2O4, their
moves: 79% translations, 10% swaps, 1% volume changes, 10% reactions).

### Continuous fractional component (CFC) moves

The `CFC` block ports the CFC moves of Brick-CFCMC
(`FORTRAN_VLUGT_HENS/SOURCE`) to `src/moves/cfc/`. A fractional
group interacts at the scale `lambda_LJ` of its fractional parameter
`lambda` through the soft-core Lennard-Jones potential of Brick
(`energy_intermolecular.f`, `alpha = 0.5`, `C = 6`):

```text
R0 = 1 / ((r / sigma)^6 + alpha (1 - lambda_LJ))
U  = lambda_LJ 4 eps [R0 (R0 - 1) - R0(rcut) (R0(rcut) - 1)]
```

(`TailCorrections`: no `R0(rcut)` shift.) `lambda_LJ` is 0 in the first of the `N` `LambdaBins` bins of
`lambda`, then `(lambda - 1/N) / (1 - 1/N)` up to 1 at `lambda = 1`
(Brick `interactionlambda.f` with `LambdaSwitch = 1`; Brick's `dU/dlambda`
path, `(20/9) lambda` up to 1 at 0.5, is not ported). Two fractional molecules interact at the
product of their scales. Fractional molecules are kept out of the whole
ones: the counts, densities, coordinate files and restarts hold the whole
molecules only (a run places its fractional groups anew, `lambda` in the
first bin). The volume moves scale them with their box and count them in
`N + N_frac`. The translations move them too (with their share of all
molecules). Lennard-Jones only, MonteCarlo only, no hybrid MC/MD move.
The move report counts the moves of group `g` in the rows
`cfc_lambda`, `cfc_swap` and `cfc_change` of `frac<g>`.

```json
"CFC": {
  "Lambda": { "Probability": 0.1 },
  "SwapChange": { "Probability": 0.1, "SwapSwitch": 0.3, "ChangeSwitch": 0.7 },
  "WangLandau": { "Modification": 0.1, "Reduction": 4.0, "Flatness": 0.2 },
  "Fractionals": [ { "Type": "Gibbs", "Component": "NO2" },
                   { "Type": "Reaction", "Reaction": 1, "Box": 1 } ]
}
```

| Key | Default | Meaning |
|-----|---------|---------|
| `Lambda.Probability` | off, 1 | the lambda move (`lambdamove.f`): `lambda += U(-1, 1) MaximumLambdaChange`, rejected outside (0, 1) |
| `SwapChange.Probability` | off, 1 | the hybrid move of the group's type: below `SwapSwitch` a swap, above `ChangeSwitch` an identity change (`*_hybrid.f`) |
| `SwapChange.SwapSwitch`, `ChangeSwitch` | 0.3, 0.7 | the switches of the hybrid move |
| `WangLandau` | off | build the weight function `W(lambda bin, box, step)` in the equilibration (absent: no bias) |
| `WangLandau.Modification`, `Reduction`, `Flatness` | 0.1, 4, 0.2 | Brick `Fmod`, `Fred`, `Flatc` |
| `Fractionals` | required | the groups: `Type`, `Component` (`NVT`, `Gibbs`) or `Reaction` (1-based, `Reaction`), `Box` (1), `LambdaBins` (50), `MaximumLambdaChange` (0.1) |

| `Type` | Ensembles | Swap (`lambda < SwapSwitch`) | Identity change (`lambda > ChangeSwitch`) |
|--------|-----------|------------------------------|-------------------------------------------|
| `NVT` | NVT, NPT | reinsertion at a random position, `exp(-beta dU)` | with a random whole molecule of the box, `exp(-beta dU)` |
| `Gibbs` | Gibbs | to a random position in the other box, `exp(-beta dU + dW + n ln(V_new / V_old))` | the group becomes whole, a random whole molecule of the other box fractional, `N_new / (N_old + 1) exp(-beta dU + dW)` |
| `Reaction` | every MonteCarlo | reactants replaced by products at random positions (or back), `exp(-beta dU + dW + sum_new (ln V + LnQ) - sum_old (ln V + LnQ))` | the group becomes whole, random whole molecules of the other side fractional, `prod_s N_s! / (N_s + n_old,s - n_new,s)! exp(-beta dU + dW)` |

The lambda move is accepted with `exp(-beta dU + W(new) - W(old))`. The
Wang-Landau scheme lowers `W` by the modification at the group's state
after every CFC move of the equilibration. Once per cycle it checks the
histogram over the blocks the group visits. When the spread is below
`WangLandau.Flatness` times the mean, it shifts `W` to a zero minimum,
keeps these weights and divides the modification by
`WangLandau.Reduction`. The production keeps the weights of the last flat
histogram (zero when none was flat).

**Reweighting.** Every sampled average of the production (the
`averages`, `widom`, `radial`, `density_histogram` and `cfc` tables) is
weighted by `exp(-sum W)` over the groups' states, which undoes the bias
of the weights (Brick `update_averages.f`). The `samples` rows and the
stdout block averages are not weighted. The tables `lambda` and `cfc`
(see [outputs](#outputs)) give `p(lambda)` and the chemical potentials
from `p(1) / p(0)`.

Not ported: the GCMC fractional groups (`GCMC_lambdamove.f`, no MuVT
ensemble on this branch), interpolated weight functions, weight
functions read from a file, `dU/dlambda`, charges.

**Validation.**

- *Brick's own examples*, ported in argon units and run next to Brick
  (gfortran build) on 3 seeds each (`runs/BrickLJ/v2` on hal), in
  reduced units, mean (standard error):
  [examples/cfc-gibbs-lj.json](examples/cfc-gibbs-lj.json) (Brick
  `Gibbs_Ensemble/Example_1_VLE_LJ`, T* = 0.8, 255 atoms, CFC transfers
  only), [examples/cfc-npt-lj.json](examples/cfc-npt-lj.json)
  (`NPT_Ensemble/Example_10_LJ_dUdl`, T* = 2, P* = 1, tail corrections)
  and [examples/cfc-npt-lj-dense.json](examples/cfc-npt-lj-dense.json)
  (`NPT_Ensemble/Example_8_Partial_Molar_Properties`, T* = 2, P* = 6.5):

  | | Brick | this code | Widom (this code) |
  |---|---|---|---|
  | Gibbs: liquid / vapour density | 0.7278(4) / 0.0193(5) | 0.7288(3) / 0.0202(8) | |
  | Gibbs: liquid / vapour energy | -1080.7(14) / -2.59(16) | -1079.8(29) / -2.85(23) | |
  | Gibbs: liquid / vapour `mu_excess` | -3.12(2) / -0.215(6) | -3.05(5) / -0.20(2) | -3.09(1) / -0.203(10) |
  | NPT P* = 1: density | 0.4819(1) | 0.4815(2) | |
  | NPT P* = 1: `mu_excess` | -0.70(4) | -0.62(10) | -0.638(1) |
  | NPT P* = 6.5: density | 0.8163(4) | 0.8155(2) | |
  | NPT P* = 6.5: `mu_excess` | 7.01(4) | 7.14(4) | 6.96(6) |

  The densities and energies agree. The CFC `mu_excess` of the two
  codes differ by up to 2.4 standard errors; the Widom insertions sit
  between them. [examples/npt-methane.json](examples/npt-methane.json)
  (`NPT_Ensemble/Example_1_Methane`, no CFC) gives 297.7(11) kg/m^3
  against Brick's 296.3(4).
- *NVT argon (150 K, 200 atoms, 5 seeds).* The CFC `mu_excess`
  is -202.9 +/- 3 K, against Widom's -203.4 K.
- *Gibbs CFC transfers.* In the ideal-gas limit they give the
  volume-fraction split (unit test).
- *Plain swaps with the CFC moves together.* Two-phase argon keeps
  the plain-swap coexistence.
- *Reaction groups.* They reproduce the NO2/N2O4 composition of the
  plain reaction move.

The Gibbs transfers by identity changes alone mix slowly: one
transfer needs a full `lambda` round trip and a swap, so give them
long runs. The reaction `sum_nu_mu_K` of the `cfc` table is noisy (tens
of K per run) and carries a finite-size offset.

### NEMD

`"Nemd": { "NumberOfSlabs": 20, "MullerPlathe": { "ExchangeFrequency": 20 } }`
(or `"eHEX": { "HeatRate": 0.5 }` in place of the `MullerPlathe` block)
in a `Systems` entry cuts that box into slabs along z, slab 0 the source
and slab `NumberOfSlabs / 2` the sink, and drives a flux between them
through both halves of the (periodic) box. Exactly one method block:

| Key | Default | Meaning |
|-----|---------|---------|
| `NumberOfSlabs` | 20 | even, at least 6 |
| `MullerPlathe.ExchangeFrequency` | required | the shear viscosity: time steps between two momentum exchanges |
| `eHEX.HeatRate` | required | the thermal conductivity: the heat added to the source and removed from the sink, in K/fs (energies in Kelvin; 1 K/fs = 1.380649e-8 W) |

- **Müller-Plathe** (J. Chem. Phys. 106, 6082, 1997): every
  `ExchangeFrequency` steps the particle of the source with the largest
  positive vx and the particle of the sink with the most negative vx
  exchange x momentum as an elastic collision, `v' = 2 v_cm - v` (exact
  for unequal masses). `eta = J / |dvx/dz|` with the momentum flux
  `J = P / (2 A t)` (P the momentum moved, A = Lx Ly).
- **eHEX** (Wirnsberger, Frenkel and Dellago, J. Chem. Phys. 143,
  124104, 2015): every step the velocities of the source are scaled
  about their centre of mass to add `HeatRate dt`, those of the sink to
  remove it, with the position correction that removes the energy drift
  of plain HEX. `kappa = J / |dT/dz|` with `J = HeatRate / (2 A)`.

The method acts in every cycle: the equilibration builds the steady
state (`NumberOfEquilibrationCycles` long enough for the profile to
settle), the production measures. Both keep the total energy and
momentum, so the mean temperature is the one the production starts
with: set it with `MolecularDynamics.EquilibrationThermostat`. The
gradient is a least-squares line through each half of the box without
the source and sink slabs, the mean of the two magnitudes; vx is the
mass-weighted (barycentric) velocity of a slab, T its kinetic
temperature `2 K / (3 n)` with the slab's flow included, as LAMMPS
`fix ave/chunk temp` computes it. The box must be longer along z than along
x and y (`BoxLengths`, or the box of the restart file): a cubic box
stops with `Error Nemd !!!` (LAMMPS uses Lz = 2 Lx = 2 Ly).

### The outputs

The `Output` block (absent: its defaults, no samples tables and no
trajectory). A table or the trajectory is written when its block is
present; `{}` takes the defaults:

```json
"Output": {
  "Format": "Both",
  "PrintFrequency": 10000,
  "FinalCoordinateFile": "coordnew.xyz",
  "EquilibrationSamples": { "Frequency": 1 },
  "ProductionSamples": { "Frequency": 1 },
  "Trajectory": { "Frequency": 1, "File": "traject.xyz", "Unwrapped": true }
}
```

| Key | Default | Output |
|-----|---------|--------|
| `Format` | `Both` | `CSV` (the CSV and movie files), `HDF5` (`output.h5`) or `Both` |
| `PrintFrequency` | 10000 | stdout: the block averages of density, energy and pressure (Gibbs: and particles per box), one line per N cycles of each stage after the line of its cycle 0 |
| `FinalCoordinateFile` | `coordnew.xyz` | the final coordinates, named like `RestartFile` |
| `EquilibrationSamples.Frequency` | off, 1 | `samples.equilibration`: one row every N equilibration cycles, from cycle 0 (the initial state) |
| `ProductionSamples.Frequency` | off, 1 | `samples.production`: one row every N production cycles, from cycle 0 (the state the equilibration left) |
| `Trajectory.Frequency`, `File`, `Unwrapped` | off, 1, `traject.xyz`, `true` | the movie file (per box with `_1`/`_2` in Gibbs; unwrapped positions, position + L x image) and the `trajectory` group of each stage in `output.h5`; every N cycles of each stage |

The `Sampling` block: a sampler runs when its block is present (`{}`
takes its defaults); the averages always run:

```json
"Sampling": {
  "Averages": { "Frequency": 1 },
  "Widom": { "Frequency": 1 },
  "Radial": { "Frequency": 1 },
  "RadialLong": { "Frequency": 1 },
  "DensityHistogram": { "Frequency": 1 },
  "Diffusion": { "Frequency": 1, "OrderNBlocks": 10, "OrderNBlockElements": 10 }
}
```

| Block | Default | Output |
|-------|---------|--------|
| `Averages` | always, 1 | `averages`: energy, virial, pressure, density, volume, particles per box |
| `Widom` | off, 1 | `widom`: the chemical potential per component |
| `Radial` | off, 1 | `radial`: g(r) of box 1 up to the largest cut-off |
| `RadialLong` | off, 1 | `radial_long`: g(r) of box 1 up to half the box (fixed boxes: NVT, NVE) |
| `DensityHistogram` | off, 1 | `density_histogram` of every box (NPT, Gibbs) |
| `Diffusion` | off, 1 | `diffusion`: the order-n mean squared displacements of self-diffusion and the Onsager coefficients of box 1 (molecular dynamics); one sample every N time steps, the shortest lag; `OrderNBlocks` and `OrderNBlockElements` (10, 10; at least 2 elements): lags from 1 to `OrderNBlockElements^OrderNBlocks` samples, with `OrderNBlocks x OrderNBlockElements` stored positions per particle |

A run has two stages, the equilibration and the production; each counts
its cycles from 0 and writes its own files, `<name>.equilibration.csv`
and `<name>.production.csv` (the `equilibration/<name>` and
`production/<name>` groups of `output.h5`). The samplers and the NEMD
sample each stage on its own, every `Frequency`-th cycle of it. A frequency above the number of
production cycles is an error (the sampler would never sample); an
equilibration shorter than a frequency writes no equilibration table of
that sampler. The trajectory counts the cycles of the whole
run.

`input.schema.json` (JSON Schema, generated from the input structs)
gives editors completion and checks; `.vscode/settings.json` links it to
`input.json` and `examples/*.json`. After changing an input struct:
`cargo test write_input_schema -- --ignored`.

## Outputs

| File | Content |
|------|---------|
| `samples.<stage>.csv` | per row: `cycle`, then per box `density_box<k>_kg_per_m3` (the mass density), `potential_energy_per_particle_box<k>_K`, then (MD) `kinetic_energy_per_particle_box<k>_K`, `total_energy_per_particle_box<k>_K` and `conserved_energy_per_particle_box<k>_K`, then `virial_per_particle_box<k>_K`, `pressure_box<k>_Pa`, then (MD) `temperature_box<k>_K` (and `coordination_box<k>` for Kick) |
| `averages.<stage>.csv`, `widom.<stage>.csv` | block averages: per box a `mean` and a `std` row (`statistic`, `box`, `potential_energy_per_particle_K`, `virial_per_particle_K`, `pressure_Pa`, `density_kg_per_m3`, `volume_A3`, `particles`, then (Kick) `coordination` (the mean per particle), then (MD) `kinetic_energy_per_particle_K`, `total_energy_per_particle_K`, `conserved_energy_per_particle_K` and `temperature_K`, and `particles_<name>`; `mu_<name>_K` (with `-kT LnQ`), `mu_excess_<name>_K`, `mu_ideal_<name>_K`, then `sum_nu_mu_reaction<r>_K` per reaction) |
| `coordination.production.csv` | Kick: one row per particle at the end of the run - `box`, `particle` (1-based, the order of the final state), `coordination_running` (the running count), `coordination_full` (a full recount), `coordination_diff` (running - full) |
| `radial.<stage>.csv`, `radial_long.<stage>.csv` | `r_A` (bin centre), `g` |
| `density_histogram.<stage>.csv` | `density_kg_per_m3` (bin centre; bins of 2.5 kg/m^3 up to 5000), `probability_box<k>` |
| `lambda.<stage>.csv` | CFC: per `fractional`, `box`, `step` (reaction groups: 0 reactants, 1 products) and `bin`: `lambda` (`bin / (bins - 1)`), `weight`, `p_biased` (the visits) and `p` (visits times `exp(-W)`), both normalized per (box, step) |
| `cfc.<stage>.csv` | CFC: per `fractional` and `box`: `mu_excess_K = -kT ln(p(1) / p(0))` and `mu_K = -kT ln<V / (N + 1)> + mu_excess - kT LnQ` (`NVT`, `Gibbs`); `mu_reactants_K`, `mu_products_K` (`-kT ln<prod V^n N! / (N + n)!> - kT sum n LnQ - kT ln(p(1) / p(0))` per side) and `sum_nu_mu_K` (`Reaction`) |
| `diffusion.<stage>.csv` | one row per lag, shortest first: `time_fs`, `correlations` (the time origins averaged over), per component `msd_<name>_A2` (`<sum over its particles of abs(dr)^2> / N_name`), per component pair `onsager_<a>_<b>_A2` (`<(sum_a dr) . (sum_b dr)> / N`); in the diffusive regime `D_name = slope / 6` and `Lambda_ab = slope / 6` (OCTP, Jamali et al. 2018/2019) |
| `nemd_profile.<stage>.csv` | NEMD: one row per slab - `slab`, `z_A` (centre), `particles` (mean), `temperature_K`, `velocity_x_A_per_fs` (the time steps of the stage; the equilibration's shows the steady state building) |
| `nemd.<stage>.csv` | NEMD: one row - the flux, the gradients of the two halves and `viscosity_mPa_s` or `thermal_conductivity_W_per_m_K` (the production's also in the stdout section `NEMD`) |
| `traject.xyz` | the movie of the whole run (every `Trajectory.Frequency`-th cycle of each stage); a Gibbs run writes one per box, `traject_1.xyz` and `traject_2.xyz`, each frame with its own box |
| `coordnew.xyz` | the final coordinates, one file per box |
| `output.h5` | the input record and the initial state, then per stage every table at full precision and the trajectory, the state at the end of the equilibration and the final state of every box (the `final_state` group a restart reads back) |

The averages and the chemical potentials are block averages (as in
RASPA3): the samples a stage completed split into 5 consecutive blocks
of equal size; `mean` is the average over the stage and `std` its
standard error, the standard deviation of the 5 block values over
`sqrt(5)` (the chemical potentials per block from that block's
insertions). The blocks form at the end from the samples taken, so a
run that stops early, by a signal or a failed cycle, still reports its
completed cycles in 5 blocks with their uncertainty.

Every column is named the same way in the CSV header, the HDF5 dataset
and the stdout report: lowercase words, the unit last (`pressure_Pa`,
`density_kg_per_m3`; lengths before times, `K_per_A2_fs`). Boxes and
fractional groups count from 1 (`box1`, `fractional` 1); bins, slabs and
reaction steps from 0. The CSV values are rounded to six digits; `output.h5`
holds the exact numbers:

```text
/                         attrs: status (running, then completed, interrupted or failed),
                          status_message (the signal or the error),
                          equilibration_cycles_completed, production_cycles_completed,
                          final_state_cycle (the cycle of final_state, over the whole run)
initial_state             attrs: json (the input record), code_version
  box<k>                  a state: the boxes the run starts from
equilibration
  samples/<column>        the rows of the equilibration, from cycle 0
  averages, widom, radial, radial_long, density_histogram, diffusion, lambda, cfc, nemd_profile, nemd
                          the end-of-stage tables, one dataset per column
  trajectory/box<k>       per frame: cycle (of the stage), box_x_A box_y_A box_z_A, particles;
                          per particle of every frame: x_A y_A z_A image_x image_y image_z species
  final_state/box<k>      a state: the boxes the equilibration ends in
production                the same for the production, without final_state
final_state/box<k>        a state: the boxes the run ends in (what a restart reads)

a state:                  attrs: box_length_A [x, y, z], particles; per particle: name,
                          x_A y_A z_A, image_x image_y image_z, species
                          (and vx_A_per_fs vy_A_per_fs vz_A_per_fs in MD)
                          final_state of a Kick run, per particle also:
                          coordination_running, coordination_full,
                          coordination_diff (running - full)
```

The input record holds the settings the run uses and nothing else: the
input with the seed it used, every applied default filled in, and the
settings it does not use dropped - the moves and the pressure of
another ensemble, the switched-off samplers with their frequencies and
files, the restart file of a run built from scratch. A setting absent
from the record played no part in the run; the record reproduces it:
write `input/json` to a file and run it.

The row tables and the movie stay open during the run behind buffers;
`output.h5` is created at the start and grows in batches, so a long run
uses bounded memory and a crash keeps everything appended before it.

Every energy of the outputs and the stdout report is per particle: the
potential energy (MonteCarlo and molecular dynamics), and in molecular
dynamics the kinetic, the total (potential plus kinetic) and the
conserved energy. The conserved energy is the total energy plus the
kinetic energy the SVR thermostat removed since the start of the run
(LAMMPS `econserve`): it is the total energy in NVE and stays put in NVT
as well, so its drift is the error of the integration in either
ensemble. An averages column per particle is the summed box total over
the summed particle count, `<E> / <N>`.

The stdout report has the sections:

- `Input`: the input record, as JSON;
- `Initial State`;
- `Equilibration` and `Production`, each as the stage runs: the line of
  its cycle 0 (the state the stage starts from), then one line per
  `PrintFrequency` cycles and one for a last partial block - the cycle,
  counted from 0 per stage, then per box the mean density, energy per
  particle (MonteCarlo: the potential energy; MD: the total and the
  conserved energy) and pressure of the observed cycles of the block (MD:
  and the mean temperature; Gibbs: and the mean number of particles);
- `Equilibration Moves`, after the equilibration cycles: attempts,
  acceptance and maximum step of every move and how often its step was
  adjusted (MD: the time step throughput);
- `NEMD`: the flux, the gradients and the transport coefficient;
- `Averages`: per box `mean +/- std` of the production averages and chemical potentials;
- `Moves`: the same as `Equilibration Moves` for the production cycles, whose
  counts start at zero (MD: `Timesteps`);
- `Final State` (MD: with the kinetic energy, the temperature and the
  total energy);
- `Energy Check`: the running energy, virial and coordination against
  full recomputations (MD: and the kinetic state);
- `Status`: `completed`, `interrupted` or `failed`, the signal or the
  error, the cycles completed per stage and the cycle of the final state.

A run that stops early reports `Stopped` when it stops, its
`Equilibration Moves` section there when it stops inside the equilibration,
and the sections of the stages it reached.

## Units

RASPA3 units: Angstrom, amu, Kelvin; energies in Kelvin (`E / kB`), so
the Metropolis factor is `exp(-dU / T)`. Pressures are Pascal outside
and `Kelvin / Angstrom^3` inside, where `P V` is an energy.
The FORTRAN comparison bench (`benches/fortran_comparison.rs`) converts
to the reduced Lennard-Jones units of the FORTRAN code.

The virial `W` (pair plus coordination) is an energy, in Kelvin. The
pressure is the ideal gas plus the virial term, `P = N kT / V + W /
(3V)`, written in Pascal; molecular dynamics takes `T` from the
velocities (the kinetic term `2 Ekin / (3V)` in place of `N kT / V`).
The reported temperature of molecular dynamics is `2 Ekin / (3N - 3)`:
the total momentum is zero and conserved, which takes three degrees of
freedom. The SVR thermostat draws its kinetic energy from the
canonical distribution of the same `3N - 3` degrees of freedom; the
energy it removes is added to the potential plus kinetic energy, the
conserved energy the blow-up check holds in NVT as in NVE.

Molecular dynamics: time in fs, velocities in Angstrom/fs, forces in
Kelvin/Angstrom, the kinetic energy in Kelvin (`units::kinetic_kelvin`,
`units::acceleration`, `units::thermal_velocity` convert).

## Testing

```sh
cargo test --all-features        # everything (the pre-push hook), about 30 s
cargo test --test e2e            # the binary on JSON inputs
cargo test --test memory -- --nocapture   # allocations per move, leaks, peak memory
```

The physics checks, each against an exact or textbook result rather
than a stored number:

- *Thermodynamics of the potentials.* The virial of a box is minus
  `3V dU/dV`, a finite difference of the energy under a uniform
  rescale, for every potential, the Kick coordination penalty and an
  argon-xenon mixture (Allen and Tildesley, Sec. 2.4). The tail
  corrections of a Lennard-Jones mixture are the textbook integrals
  (Allen and Tildesley, Eqs. 2.143-2.144), also for one particle added.
- *Statistical mechanics of the sampling.* Every move samples the
  Boltzmann distribution of two particles, `P(r) ~ r^2 exp(-beta
  U(r))`. A dilute Lennard-Jones gas (T* = 2, rho* = 0.04) gives the
  energy and the compressibility of the virial expansion to second
  order in the density, with `B2` and `B3` computed from the code's own
  pair energy (`B3` from the bipolar-coordinate integral, checked on
  hard spheres; McQuarrie, Ch. 12). The Widom insertions there give
  `beta mu_ex = 2 B2 rho + 3/2 B3 rho^2`. The ideal-gas limits: the NPT
  volume, the Gibbs splits, the reaction equilibrium, Widom and `g(r) =
  1`.
- *Dynamics.* Velocity Verlet conserves the energy for every potential
  with forces and a mixture, with an error second order in the time
  step (twice the step, four times the fluctuation), and reversing the
  velocities retraces the trajectory to 1e-9 A. The SVR thermostat gives
  the canonical kinetic-energy distribution. In a binary mixture the
  conserved momentum ties the Onsager coefficients, `m_A^2 L_AA = m_B^2
  L_BB = -m_A m_B L_AB` (Krishna and Wesselingh, 1997).

The checks of the implementation, per module:

- Every potential: the kernel against the textbook formula, zero at the
  cut-off, the virial against a finite difference; the force kernels
  (Lennard-Jones, Wang-Frenkel, Morse) against the gradient. Morse
  argon runs Monte Carlo with an exact running energy and NVE
  molecular dynamics with a conserved total energy.
- The forces of a box: minus the gradient of the energy, summing to
  zero, the same at every walk level.
- The integrator: the total energy and the momentum conserved, the
  running energy against a full recomputation after the drift, the
  Boltzmann velocities with zero total momentum (a mixture of 40-fold
  different masses included).
- Every move (`src/moves/*.rs`, the same four tests each): the
  acceptance rule, the bookkeeping, the running energy against a full
  recomputation for every potential (the hybrid move: every potential
  with forces), and detailed balance on a system with a known
  distribution. The hybrid move also: its time step adjusting to 65%
  acceptance from far too large and far too small a start.
- NEMD: the Müller-Plathe exchange keeps momentum and kinetic energy
  for unequal masses; eHEX adds exactly `HeatRate dt` to a slab and
  keeps its momentum, and stops on a slab it would drain; both keep
  the total energy of a run and build their profile the right way
  round.
- The SVR thermostat: the chi-squared draws have their mean and
  variance, the kinetic energy relaxes to its canonical distribution,
  the momentum stays zero, and NVT dynamics holds its temperature and
  its conserved energy.
- The order-n correlator: every lag against the sample that many
  steps back; the diffusion MSD of ballistic motion across the
  periodic boundaries, and of liquid argon (ballistic at short lags,
  diffusive within a picosecond, a centre of mass at rest).
- Every sampler: its table against values computed by hand.
- The neighbor lists: against brute force after every move type, every
  walk level against the full scan, also in an elongated cuboid box.
- `tests/e2e/`: every ensemble and potential through the binary,
  molecular dynamics, NEMD, a cuboid box keeping its shape under NPT,
  every neighbor walk level and random generator, the regrow, the
  output switches and formats, restarts (from coordinate files and
  from `output.h5`), bad input, and every input of `examples/`
  (shortened). A passing test removes its run folder from the
  temporary directory; a failing one keeps it.
- `tests/memory.rs`: the translations allocate nothing, the volume
  moves only their snapshot, no leaks.

## Benchmarking

```sh
cargo bench --bench mc                      # every move, sampler and energy
cargo bench --bench mc -- translation       # a filter
cargo bench -- --test                       # one smoke iteration each
cargo bench --bench fortran_comparison      # wall time against the FORTRAN code (needs gfortran)
cargo bench --bench fortran_comparison -- 5 nvt   # 5 runs of one case
```

`benches/mc.rs` names every benchmark `<operation>/<potential>/<N>`:
argon at liquid density (1024, 2048 particles; 256 in a 40 A box where
the Verlet list is on) and KickMorse. The energies: `epart` (full scan
and on the walks), `epart_old_new` (the fused old and trial probe of a
translation), `etot` (full scan and on the walks), `rebuild`. The moves:
`translation_sweep`, `regrow_sweep`, `hybrid_mc` (Lennard-Jones only),
`volume_change`, `gibbs_volume_change`, `gibbs_swap`. The samplers:
`averages`, `widom`, `radial`, `radial_long`, `density_histogram`. The
molecular dynamics benchmarks `forces` (one force pass),
`nve_verlet_step` (one 1 fs step) and `nvt_svr_step` (the step and the
SVR thermostat) run Lennard-Jones, Wang-Frenkel and Morse argon and an
argon-xenon mixture. `benches/fortran_comparison.rs`
runs the cases of `examples/fortran-comparison/` with the FORTRAN code
(`gfortran -O3`, its `Input` generated from the case's `input.json`) and
with this code at every `NeighborList.MaxWalkLevel`, and tabulates the wall times.
With `--features profiling` the binary writes `flamegraph.svg` of every
run (`cargo run --release --features profiling`).

## Lints and hooks

`cargo clippy-all` runs clippy's pedantic group on every target with
every feature. The hooks in `.cargo-husky/hooks/` are installed on every
`cargo build`: pre-commit formats, re-stages and requires
`cargo clippy-all -- -D warnings`; pre-push runs
`cargo test --all-features`.

`cargo doc --no-deps` builds the API reference with this
README as its front page.

## Code layout

```text
src/
├── main.rs            the binary: input.json -> simulation::run
├── simulation/        the run (mc.f): mod.rs setup and cycles, init.rs initial configuration (init.f), report.rs stdout
├── input/             input.json: mod.rs keys and validation, enums.rs enumerated values, forcefield.rs potentials, tests.rs
├── system/            the state: Ensemble, System, Particle/Component, SimulationBox; testing.rs fixtures
├── potentials/        one module per potential: parameters + precomputed kernel
├── coordination/      the coordination penalty of the Kick potentials
├── neighbors/         Verlet lists, cell grid, every pair walk (walk.rs), maintenance.rs, tests.rs
├── energy/            epart.rs one particle (epart.f), etot.rs one box (etot.f), forces.rs the forces of a box (MD), fractional.rs the CFC fractional molecules
├── md/                molecular dynamics: nve_verlet.rs the NVE velocity-Verlet integrator; nvt_svr.rs the SVR thermostat (NVT); kinetic.rs the kinetic energy, its degrees of freedom, the temperature and the pressure
├── moves/             one file per move (hybrid_mc.rs the hybrid MC/MD move, regrow.rs the regrow, reaction.rs the reaction move, cfc/ the CFC moves); accept.rs the Metropolis test (accept.f)
├── sampling/          the samplers of every run: averages, widom, radial (blocks: the block averages); mc/ the Monte Carlo only ones: density_histogram, cfc (p(lambda)); emd/ equilibrium MD: order_n.rs the multiple-window order-n correlator, diffusion.rs the self-diffusion and Onsager MSDs; nemd/ reverse NEMD: mod.rs slabs, profile and gradient fit, muller_plathe.rs (viscosity), ehex.rs (thermal conductivity)
├── io/                coords.rs coordinate files, h5.rs the restart from output.h5, table.rs tables, output.rs the files of a run
├── random.rs          select_int (selectint.f), Ensemble::random, standard_normal (Box-Muller)
└── units.rs           units and their conversions
tests/                 e2e/ (main.rs and one module per topic), memory.rs
benches/               mc.rs, fortran_comparison.rs
examples/              example inputs and their README; fortran-comparison/ the comparison cases
FORTRAN_SMIT_VLUGT/    the reference FORTRAN code (Smit and Vlugt) this code ports
FORTRAN_VLUGT_HENS/    Brick-CFCMC (Vlugt, Hens et al.), the reference of the step adjustment and the CFC moves
kick-coordination.md   how the Monte Carlo moves keep the Kick coordination numbers
input.schema.json      the JSON Schema of input.json (generated, see the input reference)
.cargo/config.toml     the `cargo clippy-all` alias, the native-CPU build
.cargo-husky/hooks/    the pre-commit and pre-push hooks
```

## Design

- **State.** One `System` per box holds its particles (a store with one
  array per property: position, velocity, image, mass, species,
  coordination, force), its running energy, its forces (MD), its neighbor
  lists and the moves within it; the `Ensemble` holds the boxes, the
  components, the temperature, the RNG, whether the run is molecular
  dynamics, the moves between boxes, the reactions with the
  `LnQ` of every component, and the CFC fractional groups (their
  `lambda` and Wang-Landau weights; the fractional molecules of a box
  sit in `System::fractional`, apart from the whole ones).
- **Potentials.** Every potential is a parameter struct and a
  precomputed kernel with `virial_energy(r2)` and (Lennard-Jones,
  Wang-Frenkel, Morse) `forces_virial_energy(r2)`; the Kick kernel
  reuses the unshifted Morse or a Wang-Frenkel kernel as its bond well
  and a Wang-Frenkel kernel as its dispersion well; a table of kernels per
  species pair (Lorentz-Berthelot) feeds the pair loops.
- **Molecular dynamics.** One velocity-Verlet step per cycle: the half
  kick, the drift (wrapped, the images counting the crossings), one
  force pass over the pair walk (which also refreshes the running
  energy and virial), the second half kick. The neighbor lists hold
  the pairs within the cut-off plus a skin (`NeighborList.Skin`, 2 Å) and rebuild once a
  particle is half the skin away from its position at the last rebuild
  (its net displacement). A run whose conserved
  energy drifts from its start by more than kT per particle has blown
  up (far too large a time step) and stops with `Error TimeStep !!!`;
  the check runs at the observed cycles.
- **NEMD.** The method acts once per production time step, after the
  integrator (as LAMMPS applies `fix viscosity` and `fix ehex` at the
  end of a step); the profile is sampled after it. The eHEX position
  correction moves particles by O(dt^3) after the step's force pass,
  which the next step's pass absorbs (the run's last step gets one
  extra pass). Validated against LAMMPS 29Aug2024 on the LJ fluid
  (`runs/NEMD` on hal: same system, run lengths and estimator).
- **Hybrid move.** Fresh Boltzmann velocities every trial make the
  proposal symmetric, so the rule is plain Metropolis on the total
  energy, `exp(-beta (H_new - H_old))`. RASPA3's `hybridmc.cpp` uses
  `exp(-beta |H_new - H_old|)` instead, which is biased: it rejects
  energy-lowering trajectories as if they raised the energy (a pair
  distribution off by 10-20 sigma at large time steps, against
  1.5 sigma with this rule).
- **Neighbor walks.** Every computation over the neighbors of a
  position or over all pairs is a kernel handed to the walks of
  `src/neighbors/walk.rs`: the Verlet list, the cell-grid stencil or the
  full scan, whichever is valid and pays (capped by `NeighborList.MaxWalkLevel`). The
  lists are derived state: a skin keeps them valid across trial moves,
  accepted moves and volume changes spend its budget, Gibbs swaps
  and accepted reactions update the grid in O(1) (a reaction computes
  its energy change from probes and pair corrections without touching
  the box, so a rejected one keeps the list), and a list whose sphere covers too
  much of the box is not built. The start and end energy checks use the
  full scan.
- **Positions.** A position is stored as a 64-bit fixed-point fraction
  of each box edge (2^64 lattice points per edge, finer than `f64`), so
  it always lies in the primary box: a time step wraps by the overflow
  of the integer addition, and every distance between two particles (or
  a particle and a probe) takes the minimum image as their wrapping
  difference read as signed, both without a branch (as
  MINT32, T.-S. Lee, J. Chem. Inf. Model. 66, 4645 (2026),
  [doi:10.1021/acs.jcim.5c03063](https://doi.org/10.1021/acs.jcim.5c03063),
  with 32 bits on GPUs); 32 bits were not measurably faster here. A
  volume move keeps the fractions, so the positions scale with the box
  exactly. Every particle counts its box crossings (`image`), so
  the unwrapped trajectory is exact.
- **Random numbers.** MT19937 (the default `RandomGenerator`) replaces
  the FORTRAN generators with the same draw order (and the ten initial
  draws of `ran_uniform.f`), so a seed reproduces a run.
- **Sampling.** Once per cycle - max(20, N) trial moves (RASPA), not
  after every move (`mc.f`), or one MD time step. With CFC groups every
  sample is weighted by `exp(-sum W)` (Brick `update_averages.f`).

## TODO

- The MuVT (grand-canonical) ensemble is temporarily parked as part of
  the project: it lives on the `muvt` branch (insertions and removals
  at the component fugacities, `src/moves/swap.rs`) and returns to
  `main` once the core is settled. The GCMC fractional groups of the
  CFC moves (`GCMC_lambdamove.f`) come with it.
- CFC: interpolated weight functions, weight functions read from a
  file, `dU/dlambda`, charges.
- Per-system position arrays and SIMD for the pair loops (the full
  scans and the list gather).
- Parallel sampling (radial, Widom) with rayon: random numbers drawn
  serially first, fixed-order reductions, so runs stay reproducible.
- Bonded molecules: bond partners and a rotation move for them.
- Three-body force fields, analytic and tabulated.
- Partial radial distribution functions per species pair of a mixture.
- Forces of the Kick potentials (the bond, barrier and dispersion
  kernel and the coordination penalty), for molecular dynamics and the
  hybrid move on them; the input rejects both for now.
- The NPT barostat of molecular dynamics.
- NEMD: more flux directions (now x momentum and heat along z), the
  mass-weighted heat exchange of molecules, and block error bars of
  the transport coefficients.
- The neighbor-list skin of the hybrid move: it follows the largest
  drift of one time step seen so far and never shrinks, and every
  rejected hybrid move rebuilds the list.
