# Examples

One input per use case. Run one in a directory of its own:

```sh
mkdir run && cd run
../target/release/mc ../examples/nvt.json
```

The run writes its tables (`<name>.<stage>.csv` and `output.h5`), the
final coordinates and the stdout report (see the
[outputs](../README.md#the-outputs) of the main README). No example sets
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
| [kick-morse.json](kick-morse.json) | MC NVT | reactive NO2 with the KickMorse potential: bonds, the coordination penalty |
| [kick-wf.json](kick-wf.json) | MC NVT | the same with the KickWF bond |
| [reaction-gibbs.json](reaction-gibbs.json) | MC Gibbs | the reaction 2 NO2 <-> N2O4 combined with the Gibbs ensemble (Polat et al. 2024, system 1) |
| [cfc-reaction.json](cfc-reaction.json) | MC NVT | the same reaction through a CFC reaction group with Wang-Landau weights |
| [cfc-gibbs-lj.json](cfc-gibbs-lj.json) | MC Gibbs | Brick-CFCMC's LJ coexistence example: transfers by CFC Gibbs moves only |
| [cfc-npt-lj.json](cfc-npt-lj.json) | MC NPT | Brick's LJ example at P* = 1 with tail corrections: an NVT/NPT fractional group |
| [cfc-npt-lj-dense.json](cfc-npt-lj-dense.json) | MC NPT | Brick's LJ example at P* = 6.5 |
| [npt-methane.json](npt-methane.json) | MC NPT | Brick's liquid methane (TraPPE united atom) with tail corrections |
| [md-nve.json](md-nve.json) | MD NVE | liquid argon, velocity Verlet |
| [md-nve-wf.json](md-nve-wf.json) | MD NVE | the Wang-Frenkel potential, a separate equilibration time step |
| [md-nve-morse.json](md-nve-morse.json) | MD NVE | a Morse fluid with the Lennard-Jones well of argon, `EquilibrationThermostat` |
| [md-nvt.json](md-nvt.json) | MD NVT | the SVR thermostat |
| [md-nvt-diffusion.json](md-nvt-diffusion.json) | MD NVT | self-diffusion and Onsager coefficients of an argon-xenon mixture (`Sampling.Diffusion`) |
| [nemd-viscosity.json](nemd-viscosity.json) | MD NVE | the shear viscosity of an argon-xenon liquid by reverse NEMD (Müller-Plathe) |
| [nemd-tconductivity.json](nemd-tconductivity.json) | MD NVE | its thermal conductivity by reverse NEMD (eHEX) |

`fortran-comparison/` holds the cases of `benches/fortran_comparison.rs`
(NVT, NPT and Gibbs argon against the FORTRAN code in
`FORTRAN_SMIT_VLUGT/`).

## What they give

One run of each, at the length in the file: the production mean and,
in parentheses, its standard error over the block averages (the
`averages` table). `U/N` is the potential energy per particle, `mu_ex`
the excess chemical potential (of the Widom insertions unless marked
CFC). The Brick examples are in reduced Lennard-Jones units: `rho* =
rho sigma^3`, `mu* = mu / epsilon`; their rows (cfc-gibbs-lj,
cfc-npt-lj, cfc-npt-lj-dense, npt-methane) give the means over the
seeds of the [CFC validation](../README.md#continuous-fractional-component-cfc-moves),
which holds their standard errors and Brick's values.

| Example | Result |
|---|---|
| nvt | U/N = -584.5 K, P = 70(19) bar, mu_ex = -374(14) K |
| npt | 1280(15) kg/m^3, U/N = -564.1 K, mu_ex = -388(21) K |
| gibbs | liquid 1089(8) kg/m^3 and 204 atoms, vapour 82(4) kg/m^3; P = 15.2(12) and 14.6(4) bar; mu_ex = -330(3) and -52(3) K |
| mixture | U/N = -681 K, P = 257(41) bar |
| hybrid-mixture | U/N = -686.5 K, P = 162(10) bar (the mixture above, sampled by the hybrid move) |
| nvt-gas-regrow | 159 kg/m^3, P = 98.74(16) bar, U/N = -58.5 K, mu_ex = -3.9(6) K; about 60% of the regrows accepted |
| kick-morse | mean coordination 0.78(2), U/N = -5155 K |
| kick-wf | mean coordination 0.720(5), U/N = -4393 K |
| reaction-gibbs | vapour 174(6) NO2 and 172(12) N2O4, liquid 54(3) and 214(14); P = 58.5(10) and 58.6(17) bar (Polat et al.: 54.95 bar); `sum_nu_mu` = -1.6(31) and -7(8) K, 0 at chemical equilibrium |
| cfc-reaction | 84(2) NO2 and 208(1) N2O4 from a start of 250 and 125; the plain reaction move on the same box gives 88(1) and 206(1) |
| cfc-gibbs-lj | liquid rho* = 0.7293, vapour 0.0202; CFC mu_ex* = -3.08 in the liquid, Widom -3.08; against Brick in the [CFC validation](../README.md#continuous-fractional-component-cfc-moves) |
| cfc-npt-lj | rho* = 0.4824; CFC mu_ex* = -0.66, Widom -0.639; against Brick in the [CFC validation](../README.md#continuous-fractional-component-cfc-moves) |
| cfc-npt-lj-dense | rho* = 0.8158; CFC mu_ex* = 6.96, Widom 6.98; against Brick in the [CFC validation](../README.md#continuous-fractional-component-cfc-moves) |
| npt-methane | 298.3 kg/m^3, mu_ex = -444.5 K; against Brick in the [CFC validation](../README.md#continuous-fractional-component-cfc-moves) |
| md-nve | T = 94.1(2) K, P = 190(14) bar, U/N = -578.2 K |
| md-nve-wf | T = 79.7(4) K, P = -155(5) bar, U/N = -701.2 K |
| md-nve-morse | T = 83.4(2) K, P = 58(9) bar, U/N = -529.0 K |
| md-nvt | T = 88.6(4) K, P = 106(13) bar, U/N = -582.9 K |
| md-nvt-diffusion | T = 99.8(3) K; D(Ar) = 3.0e-9 and D(Xe) = 2.4e-9 m^2/s from the slope of the MSDs |
| nemd-viscosity | shear viscosity 0.246 mPa s (T = 99.3 K) |
| nemd-tconductivity | thermal conductivity 0.103 W/(m K) (T = 100.9 K) |

The CFC examples of Brick are validated against Brick itself in the
[CFC section](../README.md#continuous-fractional-component-cfc-moves) of
the main README, and reaction-gibbs against Polat et al. in its
[reactions section](../README.md#reactions).
