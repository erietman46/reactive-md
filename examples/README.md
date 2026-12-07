# Examples

One input per use case. Run one in a directory of its own:

```sh
mkdir run && cd run
../target/release/mc ../examples/nvt.json
```

The run writes its tables (`<name>.<stage>.csv` and `output.h5`), the
final coordinates and the stdout report (see the
[outputs](../docs/outputs.md)). No example sets
`RandomSeed`, so every run draws its own (recorded in `output.h5`). The
`Description` key of each file says what it models.

## What each example shows

| Example | Ensemble | Shows |
|---|---|---|
| [nvt.json](nvt.json) | MC NVT | liquid argon (Lennard-Jones, 256 atoms, 87.3 K), Widom insertions |
| [npt.json](npt.json) | MC NPT | liquid argon at 1 bar: volume changes, the density histogram |
| [gibbs.json](gibbs.json) | MC Gibbs | argon vapour-liquid coexistence at 110 K: Gibbs volume changes and swaps |
| [mixture.json](mixture.json) | MC NVT | an argon-xenon mixture: Lorentz-Berthelot pairs, Widom per component |
| [hybrid-mixture.json](hybrid-mixture.json) | MC NVT | the hybrid MC/MD move next to the translations, its time step adjusted towards 65% acceptance |
| [nvt-gas-regrow.json](nvt-gas-regrow.json) | MC NVT | supercritical argon gas: regrows, `NeighborList` (grid cap, skin), `RandomGenerator`, the radial distribution |
| [npt-methane.json](npt-methane.json) | MC NPT | Brick's liquid methane (TraPPE united atom) with tail corrections |
| [md-nve.json](md-nve.json) | MD NVE | liquid argon, velocity Verlet, the temperature set by `EquilibrationThermostat` |
| [md-nve-wf.json](md-nve-wf.json) | MD NVE | the Wang-Frenkel potential, a separate equilibration time step |
| [md-nve-morse.json](md-nve-morse.json) | MD NVE | a Morse fluid with the Lennard-Jones well of argon, `EquilibrationThermostat` |
| [md-nvt.json](md-nvt.json) | MD NVT | the SVR thermostat |
| [md-nve-anchor-no2.json](md-nve-anchor-no2.json) | MD NVT -> NVE | rigid NO2 rods (`Sites`: two beads, `HalfLength` 0.25 sigma, RATTLE) with the `KickAnchored` dimerisation potential (the NO2 baseline) at rho* = 0.4 and 300 K, dt = 1 fs (task 7 fixes the production step): SVR equilibration, then NVE; the molecular and the site pressure, the translational and the rotational temperature |
| [mc-nvt-anchor-no2.json](mc-nvt-anchor-no2.json) | MC NVT | the same NO2 rods by Monte Carlo: translations, axis rotations, reorientations and the AVBMC moves that make and break the dimer bonds; the dimer fraction and the acceptance of every move |
| [md-nvt-nve-kickanchored-no2-stress.json](md-nvt-nve-kickanchored-no2-stress.json) | MD NVT -> NVE | NO2 rods written by `scripts/kickanchored_model.py input no2 ... --transport --stress`: clusters, transport and the `stress_tensor` table |
| [md-nvt-nve-kickanchored-toy.json](md-nvt-nve-kickanchored-toy.json) | MD NVT -> NVE | a toy model of the generator (seed T=1, D=4, B=4) at T* = 1, dt = 0.5 fs, with clusters and the stress tensor |
| [md-nvt-diffusion.json](md-nvt-diffusion.json) | MD NVT | self-diffusion and Onsager coefficients of an argon-xenon mixture (`Sampling.Diffusion`) |
| [emd-viscosity-argon.json](emd-viscosity-argon.json) | MD NVE | the shear viscosity of the Lennard-Jones fluid near its triple point from the Helfand moments of the pressure tensor (`Sampling.Viscosity`) |
| [emd-viscosity-anchor-no2.json](emd-viscosity-anchor-no2.json) | MD NVE | the same for rigid NO2 molecules, from the molecular (centre-of-mass) pressure tensor |
| [emd-thermal-conductivity-argon.json](emd-thermal-conductivity-argon.json) | MD NVE | the thermal conductivity of the Lennard-Jones fluid near its triple point from the Helfand moments of the heat current (`Sampling.ThermalConductivity`), with the self-diffusion and its velocity autocorrelation |
| [emd-thermal-conductivity-anchor-no2.json](emd-thermal-conductivity-anchor-no2.json) | MD NVE | the thermal conductivity of rigid NO2 molecules from the molecular heat current |
| [emd-diffusion-anchor-no2.json](emd-diffusion-anchor-no2.json) | MD NVE | the self-diffusion of rigid NO2 molecules: the mean squared displacement of the centres of mass (`Sampling.Diffusion`) and the Green-Kubo integral of their velocity autocorrelation (`Sampling.VelocityAutocorrelation`) |
| [nemd-viscosity.json](nemd-viscosity.json) | MD NVE | the shear viscosity of an argon-xenon liquid by reverse NEMD (Müller-Plathe: x momentum, `MomentumComponent`, exchanged across a gradient along z, `GradientAxis`; the profile sampled every 10 steps, `ProfileFrequency`, as LAMMPS `fix ave/chunk` Nevery; `ShadowEnergyCorrection` or `SwapPlacement` `Staggered` in the `MullerPlathe` block remove the energy drift of the swaps) |
| [nemd-viscosity-corrected.json](nemd-viscosity-corrected.json) | MD NVE | the same run with the per-swap correction (`ShadowEnergyCorrection`): every swap gives its shadow-energy change back, so the swaps make no energy drift |
| [nemd-viscosity-staggered.json](nemd-viscosity-staggered.json) | MD NVE | the same run with the staggered swaps (`SwapPlacement` `Staggered`): one swap in three at the end of its time step, two in the middle of the drift, so the energy drift of the swaps cancels |
| [nemd-tconductivity.json](nemd-tconductivity.json) | MD NVE | its thermal conductivity by reverse NEMD (eHEX/a, as LAMMPS `fix ehex`; `eHEX` for the paper's version, `MullerPlatheThermal` for the kinetic-energy exchange of Müller-Plathe; the heat flows along z, `GradientAxis`) |


## What they give

One run of each, at the length in the file (2026-11-10, `main` at 8d0e9b3): the production mean and,
in parentheses, its standard error over the block averages (the
`averages` table). `U/N` is the potential energy per particle, `mu_ex`
the excess chemical potential of the Widom insertions. The npt-methane
row gives the mean over the seeds of its comparison with Brick in the
[tail corrections](../docs/input-reference.md#tail-corrections) of the input reference.

| Example | Result |
|---|---|
| nvt | U/N = -581.5 K, P = 110(11) bar, mu_ex = -388(29) K |
| npt | 1298(6) kg/m^3, U/N = -573.1 K, mu_ex = -386(27) K |
| gibbs | liquid 1098(5) kg/m^3 and 196 atoms, vapour 94(6) kg/m^3; P = 16.0(11) and 15.7(7) bar; mu_ex = -331(4) and -60(4) K |
| mixture | U/N = -681.5 K, P = 260(32) bar |
| hybrid-mixture | U/N = -687.0 K, P = 157(8) bar (the mixture above, sampled by the hybrid move) |
| nvt-gas-regrow | 159 kg/m^3, P = 98.76(9) bar, U/N = -58.6 K, mu_ex = -6.0(5) K; about 60% of the regrows accepted |
| npt-methane | 298.3 kg/m^3, mu_ex = -444.5 K; against Brick in the [tail corrections](../docs/input-reference.md#tail-corrections) |
| md-nve | T = 86.4(3) K, P = 32(11) bar, U/N = -586.1 K (82.6 to 88.2 K over four seeds) |
| md-nve-wf | T = 94.7(2) K, P = 56(5) bar, U/N = -684.1 K (83.6 to 94.7 K over four seeds) |
| md-nve-morse | T = 84.6(2) K, P = 68(7) bar, U/N = -527.9 K |
| md-nvt | T = 87.7(8) K, P = 67(24) bar, U/N = -583.5 K |
| md-nve-anchor-no2 | to be rerun with KickAnchored (the former result was of the retired Anchor potential) |
| mc-nvt-anchor-no2 | to be rerun with KickAnchored (the former result was of the retired Anchor potential) |
| md-nvt-diffusion | T = 99.9(4) K; D(Ar) = 2.9e-9 and D(Xe) = 2.1e-9 m^2/s from the slope of the MSDs |
| nemd-viscosity | shear viscosity 0.242 mPa s (T = 99.5 K) |
| nemd-viscosity-corrected | shear viscosity 0.230 mPa s (T = 100.5 K); the swaps logged -0.014 K per particle, given back |
| nemd-viscosity-staggered | shear viscosity 0.244 mPa s (T = 99.9 K); the swaps logged -0.003 K per particle |
| nemd-tconductivity | thermal conductivity 0.099 W/(m K) (T = 98.1 K) |
