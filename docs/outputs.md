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
| `samples.<stage>.csv` | one row per sample: `cycle`, then per box `density_box<k>_kg_per_m3` (the mass density), `potential_energy_per_particle_box<k>_K`, then (MD) `kinetic_energy_per_particle_box<k>_K`, `total_energy_per_particle_box<k>_K` and `conserved_energy_per_particle_box<k>_K`, then `virial_per_particle_box<k>_K`, `pressure_box<k>_Pa`, then (MD) `temperature_box<k>_K` |
| `averages.<stage>.csv` | block averages, per box a `mean` and a `std` row: `statistic`, `box`, `potential_energy_per_particle_K`, `virial_per_particle_K`, `pressure_Pa`, `density_kg_per_m3`, `volume_A3`, `particles`, then (MD) `kinetic_energy_per_particle_K`, `total_energy_per_particle_K`, `conserved_energy_per_particle_K` and `temperature_K`, and `particles_<name>` |
| `widom.<stage>.csv` | block averages, per box a `mean` and a `std` row: `mu_<name>_K`, `mu_excess_<name>_K`, `mu_ideal_<name>_K` |
| `radial.<stage>.csv`, `radial_long.<stage>.csv` | `r_A` (bin centre), `g`; not written when box 1 never held two particles |
| `density_histogram.<stage>.csv` | `density_kg_per_m3` (bin centre; bins of 2.5 kg/m^3 up to 5000), `probability_box<k>` |
| `diffusion.<stage>.csv` | one row per lag, shortest first: `time_fs`, `correlations` (the time origins averaged over), per component `msd_<name>_A2` (`<sum over its particles of abs(dr)^2> / N_name`), per component pair `onsager_<a>_<b>_A2` (`<(sum_a dr) . (sum_b dr)> / N`). In the diffusive regime `D_name = slope / 6` and `Lambda_ab = slope / 6` (OCTP, Jamali et al. 2018/2019) |
| `viscosity.<stage>.csv` | one row per lag, shortest first: `time_fs`, `correlations`, `einstein_mPa_s_fs` (`V <(G(t) - G(0))^2> / (2 kB T)` averaged over the five shear stresses, `G` the time integral of a stress, `T` the mean temperature of the samples) and the running viscosity `viscosity_mPa_s` (`einstein_mPa_s_fs / time_fs`); the viscosity is the slope of `einstein_mPa_s_fs` in its linear regime, which `viscosity_mPa_s` approaches as `1 / t` (Dubbeldam et al., Mol. Simul. 35, 1084 (2009), as RASPA); the same of the bulk viscosity, `bulk_einstein_mPa_s_fs` (`V <(G_P(t) - G_P(0) - <P> t)^2> / (2 kB T)`, `G_P` the time integral of the scalar pressure, `<P>` its mean over the stage) and `bulk_viscosity_mPa_s` (meaningful in NVE only) |
| `velocity_autocorrelation.<stage>.csv` | one row per lag from 0: `time_fs`, `correlations` (the origins; lag 0: every sample), per component `vacf_<name>_A2_per_fs2` (`<v(t) . v(0)>`) and `diffusion_<name>_A2_per_fs` (the running Green-Kubo integral over 3; 1 A^2/fs = 1e-5 m^2/s), up to the first lag without a correlation |
| `thermal_conductivity.<stage>.csv` | one row per lag, shortest first: `time_fs`, `correlations`, `einstein_W_per_m_K_fs` (`kB <(G(t) - G(0))^2> / (2 V T^2)` averaged over x, y and z, `G` the time integral of the heat current, `T` the mean temperature of the samples) and the running conductivity `thermal_conductivity_W_per_m_K` (that over `time_fs`); the conductivity is the slope of `einstein_W_per_m_K_fs` in its linear regime. Patchy monomers with `Sampling.Clusters` add the dimer current `J_d` (the summed centre-of-mass velocities of the dimers of `BondCutoff`): `dimer_moment_A2` (`<(G_d(t) - G_d(0))^2>` per component), `cross_moment_K_A2` (`<dG dG_d>`) and the running frozen conductivity `frozen_thermal_conductivity_W_per_m_K`, the Onsager part at zero dimer current, `(L_ee - L_ed^2 / L_dd) / T^2` |
| `stress_tensor.<stage>.csv` | `StressTensor` (MD of patchy monomers): one row per sample: `time_fs`, then `<term>_<ab>_Pa` for the terms `kinetic`, `core`, `patch`, `molecular_virial` (= `core` + `patch`) and the components `xx` ... `zz`: each a tensor over the volume in Pa ([molecules.md](molecules.md#the-stress-tensor)) |
| `conservation.<stage>.csv` | `Conservation` (MD of patchy monomers): one row per sample: `time_fs`, `momentum_{x,y,z}_amu_A_per_fs`, `angular_momentum_{x,y,z}_amu_A2_per_fs` (about the COM, unwrapped centres, plus the rotations `I w`), `orientation_residual_max` (max \|\|n\| - 1\|) |
| `clusters.<stage>.csv`, `cluster_bond_lengths.<stage>.csv`, `cluster_lifetime.<stage>.csv`, `cluster_events.<stage>.csv`, `cluster_waiting_times.<stage>.csv`, `cluster_diffusion.<stage>.csv`, `cluster_fraction_correlation.<stage>.csv`, `cluster_relaxation.<stage>.csv`, `cluster_contacts.<stage>.csv`, `cluster_chemical_bonds.<stage>.csv`, `cluster_patch_angles.<stage>.csv`, `cluster_bond_energies.<stage>.csv`, `cluster_snapshots.<stage>.xyz` | the `Clusters` sampler: see [cluster-sampling.md](cluster-sampling.md) |
| `nemd_profile.<stage>.csv` | NEMD: one row per slab: `slab`, `z_A` (centre), `particles` (mean), then the method's profile: `velocity_x_A_per_fs` (`MullerPlathe`) or `temperature_K` (`MullerPlatheThermal`, eHEX, eHEX/a), over the time steps of the stage. The equilibration's profile shows the steady state building |
| `nemd.<stage>.csv` | NEMD: one row: the flux, the gradients of the two halves and `viscosity_mPa_s` or `thermal_conductivity_W_per_m_K` (the production's also in the stdout section `NEMD`). `MullerPlathe` and `MullerPlatheThermal` add `swap_shadow_energy_change_K_per_particle`, the summed shadow-energy change of the swaps: the energy drift they predict, or with `ShadowEnergyCorrection` the energy given back |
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
  averages, widom, radial, radial_long, density_histogram, diffusion, velocity_autocorrelation,
  viscosity, thermal_conductivity, stress_tensor, conservation, clusters, cluster_bond_lengths, cluster_lifetime, cluster_events,
  cluster_waiting_times, cluster_diffusion, cluster_fraction_correlation, cluster_relaxation,
  cluster_contacts, cluster_chemical_bonds, cluster_patch_angles, cluster_bond_energies,
  nemd_profile, nemd
                          the end-of-stage tables, one dataset per column
  trajectory/box<k>       per frame: cycle (of the stage), box_x_A box_y_A box_z_A, particles;
                          per particle of every frame: x_A y_A z_A image_x image_y image_z species
  final_state/box<k>      a state: the boxes the equilibration ends in
production                the same for the production, without final_state
final_state               attrs: random_state (the generator state, JSON: the stream a restart continues)
final_state/box<k>        a state: the boxes the run ends in (what a restart reads)

a state:                  attrs: box_length_A [x, y, z], particles; per particle: name,
                          x_A y_A z_A, image_x image_y image_z, species
                          (and vx_A_per_fs vy_A_per_fs vz_A_per_fs in MD)
```

Patchy monomers ([molecules.md](molecules.md)) report per monomer. The
`samples` and `averages` tables of molecular dynamics add the
`translational_temperature` and `rotational_temperature` (K) columns;
those of Monte Carlo add `dimer_fraction`, and its stdout report the
acceptance of every move. Their trajectory and final coordinates hold
one line per monomer, named after the component: the centre wrapped
into the box and the orientation (`orientation:R:3`), and in the final
coordinates of molecular dynamics the velocity (`velocities:R:3`) and
the angular velocity (`angular_velocity:R:3`, rad/fs). Their states in
`output.h5` hold the centres (with their velocities in molecular
dynamics), the orientations `orientation_x`, `orientation_y`,
`orientation_z` and, in molecular dynamics, the angular velocities
`wx_rad_per_fs`, `wy_rad_per_fs`, `wz_rad_per_fs`, which a restart reads
back; the trajectory frames of `output.h5` hold the centres.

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
| `Energy Check` | the running energy and virial against full recomputations (MD: also the kinetic state) |
| `Status` | `completed`, `interrupted` or `failed`, the signal or the error, the cycles completed per stage and the cycle of the final state |

A run that stops early prints `Stopped` when it stops. If it stops inside
the equilibration it prints its `Equilibration Moves` (MD:
`Equilibration Timesteps`) section there, followed by the sections of
the stages it reached. See [running.md](running.md#stopping-early).
