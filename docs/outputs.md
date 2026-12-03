# Outputs

A run writes its files into the working directory: CSV tables, a movie
file, the final coordinates and `output.h5`, plus a report on stdout.
Which tables appear depends on the `Output` and `Sampling` blocks of the
input ([input reference](input-reference.md#output)).

Contents:

- [Files](#files)
- [Block averages](#block-averages)
- [Column names and precision](#column-names-and-precision)
- [Layout of output.h5](#layout-of-outputh5)
- [The input record](#the-input-record)
- [Energies](#energies)
- [The stdout report](#the-stdout-report)

## Files

`<stage>` is `equilibration` or `production`; each stage writes its own
tables.

| File | Content |
|------|---------|
| `samples.<stage>.csv` | one row per sample: `cycle`, then per box `density_box<k>_kg_per_m3` (the mass density), `potential_energy_per_particle_box<k>_K`, then (MD) `kinetic_energy_per_particle_box<k>_K`, `total_energy_per_particle_box<k>_K` and `conserved_energy_per_particle_box<k>_K`, then `virial_per_particle_box<k>_K`, `pressure_box<k>_Pa`, then (MD) `temperature_box<k>_K` (and `coordination_box<k>` for Kick) |
| `averages.<stage>.csv` | block averages, per box a `mean` and a `std` row: `statistic`, `box`, `potential_energy_per_particle_K`, `virial_per_particle_K`, `pressure_Pa`, `density_kg_per_m3`, `volume_A3`, `particles`, then (Kick) `coordination` (the mean per particle), then (MD) `kinetic_energy_per_particle_K`, `total_energy_per_particle_K`, `conserved_energy_per_particle_K` and `temperature_K`, and `particles_<name>` |
| `widom.<stage>.csv` | block averages, per box a `mean` and a `std` row: `mu_<name>_K`, `mu_excess_<name>_K`, `mu_ideal_<name>_K` |
| `radial.<stage>.csv`, `radial_long.<stage>.csv` | `r_A` (bin centre), `g`; not written when box 1 never held two particles |
| `density_histogram.<stage>.csv` | `density_kg_per_m3` (bin centre; bins of 2.5 kg/m^3 up to 5000), `probability_box<k>` |
| `diffusion.<stage>.csv` | one row per lag, shortest first: `time_fs`, `correlations` (the time origins averaged over), per component `msd_<name>_A2` (`<sum over its particles of abs(dr)^2> / N_name`), per component pair `onsager_<a>_<b>_A2` (`<(sum_a dr) . (sum_b dr)> / N`). In the diffusive regime `D_name = slope / 6` and `Lambda_ab = slope / 6` (OCTP, Jamali et al. 2018/2019) |
| `nemd_profile.<stage>.csv` | NEMD: one row per slab: `slab`, `z_A` (centre), `particles` (mean), then the method's profile: `velocity_x_A_per_fs` (`MullerPlathe`) or `temperature_K` (`MullerPlatheThermal`, eHEX, eHEX/a), over the time steps of the stage. The equilibration's profile shows the steady state building |
| `nemd.<stage>.csv` | NEMD: one row: the flux, the gradients of the two halves and `viscosity_mPa_s` or `thermal_conductivity_W_per_m_K` (the production's also in the stdout section `NEMD`). `MullerPlathe` and `MullerPlatheThermal` add `swap_shadow_energy_change_K_per_particle`, the summed shadow-energy change of the swaps: the energy drift they predict, or with `ShadowEnergyCorrection` the energy given back |
| `kick_states.<stage>.csv` | Kick (deprecated): two rows per box, `statistic` `mean` and `std`: `box`, `particles`, per method `<method>_monomers`, `<method>_dimers`, `hard_other` / `stable_unassigned` (the particles in neither state) and `<method>_dimer_fraction` (`2 dimers / particles`); methods `hard`, `coordination`, `stable` |
| `kick_lifetime.<stage>.csv` | Kick (deprecated): one row per lag: `time_fs`, `correlations` (the time origins), and the correlation functions of the dimers of an origin, 1 at lag 0: `hard_intermittent` (still the same Hard dimer), `hard_continuous` (the same Hard dimer at every sample in between), `coordination` (`<w(0) w(t)> / <w(0)^2>`, `w` the switch of the origin's strongest pair) and `stable_states` (not yet absorbed in another stable state). The lifetime is the integral, for example of a fit to decaying exponentials |
| `kick_diffusion.<stage>.csv` | Kick (deprecated): one row per lag: `time_fs`, `correlations` (the time origins), per method (`hard`, `stable`) `<method>_msd_monomer_A2` (the monomers of an origin that stayed monomers throughout, `abs(dr)^2` of their unwrapped lattice points, exact), `<method>_monomers` (those contributions per origin), and `<method>_msd_dimer_A2`, `<method>_dimers` for the centres of mass of the dimers that stayed the same dimer. `D = slope / 6`. At lags beyond a state's lifetime only its long-lived members remain (the contributions show how many) |
| `coordination.production.csv` | Kick (deprecated): one row per particle at the end of the run: `box`, `particle` (1-based, the order of the final state), `coordination_running` (the running count), `coordination_full` (a full recount), `coordination_diff` (running - full) |
| `traject.xyz` | the movie of the whole run (every `Trajectory.Frequency`-th cycle of each stage). A Gibbs run writes one per box, `traject_1.xyz` and `traject_2.xyz`, each frame with its own box |
| `coordnew.xyz` | the final coordinates, one file per box |
| `output.h5` | the input record and the initial state; then per stage every table at full precision and the trajectory; the state at the end of the equilibration; and the final state of every box (the `final_state` group a restart reads back). See [below](#layout-of-outputh5) |

The row tables and the movie stay open during the run behind buffers.
`output.h5` is created at the start and grows in batches, so a long run
uses bounded memory and a crash keeps everything appended before it.

## Block averages

The averages and the chemical potentials are block averages, as in
RASPA3. The samples a stage completed are split into 5 consecutive
blocks of nearly equal size (within one part in 20). `mean` is the
average over the stage; `std` is its standard error, the standard
deviation of the 5 block values over $\sqrt{5}$. The chemical potential
of a block comes from that block's insertions.

The blocks are formed at the end from the samples taken. A run that
stops early, by a signal or a failed cycle, still reports its completed
cycles in 5 blocks with their uncertainty.

## Column names and precision

Every column has the same name in the CSV header, the HDF5 dataset and
the stdout report: lowercase words with the unit last (`pressure_Pa`,
`density_kg_per_m3`; lengths before times, `K_per_A2_fs`). Boxes count
from 1 (`box1`); bins and slabs count from 0.

CSV values are rounded to six decimals, in scientific notation with six
decimals below 1e-4 and from 1e10. A value such as 0.000235 therefore
keeps only three significant digits. `output.h5` holds the exact
numbers.

## Layout of output.h5

```text
/                         attrs: status (running, then completed, interrupted or failed),
                          status_message (the signal or the error),
                          equilibration_cycles_completed, production_cycles_completed,
                          final_state_cycle (the cycle of final_state, over the whole run)
initial_state             attrs: json (the input record), code_version
  box<k>                  a state: the boxes the run starts from
equilibration
  samples/<column>        the rows of the equilibration, from cycle 0
  averages, widom, radial, radial_long, density_histogram, diffusion, kick_states, kick_lifetime, kick_diffusion, nemd_profile, nemd
                          the end-of-stage tables, one dataset per column
  trajectory/box<k>       per frame: cycle (of the stage), box_x_A box_y_A box_z_A, particles;
                          per particle of every frame: x_A y_A z_A image_x image_y image_z species
  final_state/box<k>      a state: the boxes the equilibration ends in
production                the same for the production (plus coordination for Kick), without final_state
final_state               attrs: random_state (the generator state, JSON: the stream a restart continues)
final_state/box<k>        a state: the boxes the run ends in (what a restart reads)

a state:                  attrs: box_length_A [x, y, z], particles; per particle: name,
                          x_A y_A z_A, image_x image_y image_z, species
                          (and vx_A_per_fs vy_A_per_fs vz_A_per_fs in MD)
```

## The input record

The input record holds the settings the run used: the input, with the
seed it used and the defaults it applied filled in. A switch left at
`false` (such as `TailCorrections`) stays out, as do the samplers and
outputs left off. A setting the run would not use stops the run at the
start, so the record holds nothing that played no part in the run.

The record reproduces the run: write the `json` attribute of
`initial_state` to a file and run it.

## Energies

Every energy in the outputs and the stdout report is per particle:

- the potential energy (Monte Carlo and molecular dynamics);
- in molecular dynamics also the kinetic, the total (potential plus
  kinetic) and the conserved energy.

The conserved energy is the total energy plus the kinetic energy the SVR
thermostat removed since the start of the run (LAMMPS `econserve`). It
equals the total energy in NVE and stays constant in NVT as well, so its
drift measures the integration error in either ensemble.

An averages column per particle is the summed box total over the summed
particle count, $\langle E \rangle / \langle N \rangle$.

## The stdout report

The report has these sections, in order:

| Section | Content |
|---------|---------|
| `Input` | the input record, as JSON |
| `Initial State` | first the instruction set the binary was built for (`instruction_set`: `x86-64`, `x86-64-v3`, `x86-64-v4`, or the architecture elsewhere), then the state |
| `Equilibration`, `Production` | printed as each stage runs: the line of its cycle 0 (the state the stage starts from), then one line per `PrintFrequency` cycles and one for a last partial block. Each line has the cycle (counted from 0 per stage), then per box the mean density, energy per particle (MonteCarlo: the potential energy; MD: the total and the conserved energy) and pressure over the observed cycles of the block (MD: also the mean temperature; Gibbs: also the mean number of particles) |
| `Equilibration Moves` | after the equilibration: attempts, acceptance and maximum step of every move, and how often its step was adjusted (MD: `Equilibration Timesteps`, the time-step throughput); then per box the rebuilds of its pair list (`list_rebuilds_box<k>`, as LAMMPS reports `Neighbor list builds`; 0 in a box smaller than twice the list radius, which keeps no list) |
| `NEMD` | the flux, the gradients and the transport coefficient |
| `Averages` | per box `mean +/- std` of the production averages and chemical potentials |
| `Moves` | as `Equilibration Moves`, for the production cycles; the counts start at zero (MD: `Timesteps`) |
| `Final State` | the final state (MD: with the kinetic energy, the temperature and the total energy) |
| `Energy Check` | the running energy, virial and coordination against full recomputations (MD: also the kinetic state) |
| `Status` | `completed`, `interrupted` or `failed`, the signal or the error, the cycles completed per stage and the cycle of the final state |

A run that stops early prints `Stopped` when it stops. If it stops inside
the equilibration it prints its `Equilibration Moves` (MD:
`Equilibration Timesteps`) section there, followed by the sections of
the stages it reached. See [running.md](running.md#stopping-early).
