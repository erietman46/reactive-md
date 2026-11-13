# Dimers and monomers of the Kick potential: counts, lifetimes, diffusion

The `Sampling.KickStates` block classifies every particle of a Kick run as a
monomer, part of a dimer, or neither, and from that classification samples

1. the numbers of monomers and dimers (every run: Monte Carlo, molecular
   dynamics, NEMD), table `kick_states`;
2. the dimer lifetime correlation functions (molecular dynamics),
   table `kick_lifetime`;
3. the mean squared displacements of monomers and of dimer centres of mass,
   counted only while the particle stays in its state (molecular dynamics),
   table `kick_diffusion`.

The code lives in `src/sampling/kick/`. The analysis follows the
time-correlation functions of lionanalysis (M. Hellström,
`TResidenceTime`, `TResidenceTimeSSP`, `TMSD` with membership escapes),
computed on the fly.

## Input

```json
"KickStates": {
  "Frequency": 1,
  "Methods": ["Hard", "Coordination", "StableStates"],
  "BondCutoff": 2.6,
  "DimerCutoff": 1.8,
  "MonomerCutoff": 2.8,
  "Lifetime": true,
  "Diffusion": true,
  "Correlator": "OrderN",
  "OrderNBlocks": 10,
  "OrderNBlockElements": 10,
  "MaxLag": 1000,
  "OriginInterval": 10
}
```

| Key | Default | Meaning |
|-----|---------|---------|
| `Frequency` | 1 | classify every N cycles (time steps); the shortest lag |
| `Methods` | all three | the classifications sampled side by side |
| `BondCutoff` | `r_h`, the barrier top | Hard: the dividing distance |
| `DimerCutoff` | `r_s - w`, where the switch is 1 | StableStates: a bond shorter than this is a stable dimer |
| `MonomerCutoff` | `r_s`, where the switch is 0 | StableStates: no neighbor within this is a stable monomer |
| `Lifetime` | false | the `kick_lifetime` table (molecular dynamics) |
| `Diffusion` | false | the `kick_diffusion` table (molecular dynamics; Hard and StableStates) |
| `Correlator` | `OrderN` | the time origins and lags of both tables: `OrderN` or `Linear` |
| `OrderNBlocks`, `OrderNBlockElements` | 10, 10 | `OrderN`: lags from 1 to `OrderNBlockElements^OrderNBlocks` samples, spaced logarithmically |
| `MaxLag`, `OriginInterval` | 1000, 10 | `Linear`: every lag from 1 to `MaxLag` samples, a time origin every `OriginInterval` samples |

The barrier top is the dividing surface of transition-state theory. The
two stable-state cut-offs are the ends of the coordination switch, so the
Coordination method interpolates smoothly between the two stable states.
All cut-offs must lie within `SwitchCutoff` `r_s`: on a sample step the
classification walks the coordination list (the switch cut-off plus the
skin), about ten neighbors per particle in a liquid.

## 1. Classification

Every classification walks the pairs of the coordination list once and keeps per particle
the neighbors within `BondCutoff` and within `MonomerCutoff`.

| Method | Dimer | Monomer | Neither |
|--------|-------|---------|---------|
| Hard | exactly one neighbor within `BondCutoff`, which has only it | no neighbor within `BondCutoff` | `other`: clusters of three or more |
| StableStates | exactly one neighbor within `MonomerCutoff`, which has only it, closer than `DimerCutoff` | no neighbor within `MonomerCutoff` | `unassigned`: the window between the two states |
| Coordination | weight `min(n_i, 1)` | weight `1 - min(n_i, 1)` | none |

`n_i` is the coordination number the penalty uses (`s(r)` summed over the
neighbors). The Coordination counts are `dimers = sum_i min(n_i, 1) / 2`
and `monomers = N - 2 dimers`; the other two count whole particles, and
always `monomers + 2 dimers + other = N`.

The `kick_states` table holds per box the block-averaged mean and standard
error of `particles` and per method `<method>_monomers`, `<method>_dimers`,
`<method>_other` (Hard) or `<method>_unassigned` (StableStates) and `<method>_dimer_fraction`
(`2 dimers / particles`, from the summed counts).

## 2. Lifetimes

The lifetime is the integral of a correlation function that decays from 1
to 0, usually from a fit to one or two decaying exponentials. The lags are
therefore spaced logarithmically, with the order-n algorithm of
`Sampling.Diffusion` (`src/sampling/emd/order_n.rs`).

A particle in a dimer at the time origin `t0` stores its partner `p`.

| Column | Function | lionanalysis |
|--------|----------|--------------|
| `hard_intermittent` | `<h(t0) h(t)> / <h(t0)>`, `h = 1` while `i` is in a Hard dimer with `p` | `TResidenceTime` |
| `hard_continuous` | as above, and `h = 1` at every classification in between | `TResidenceTime`, `NewMemberEscape1 -1 0 -1 VR` |
| `coordination` | `<w(t0) w(t)> / <w(t0)^2>`, `w(t) = s(r_ip(t))`, `p` the neighbor of the largest switch at `t0` | (smooth intermittent) |
| `stable_states` | stable dimer at `t0` that has not reached another stable state by `t` | `TResidenceTimeSSP` with absorbing products |

In the stable states picture a particle commits to a stable state when it
enters one; passing through the unassigned window keeps the committed
state. The products (a stable monomer, or a stable dimer with another
partner) absorb: once reached, the particle counts 0 at every later lag.

`Linear` correlates every sample with every open origin (as
lionanalysis does), at a cost of `MaxLag / OriginInterval` origins per
sample; it is there to check `OrderN` against, in results and in speed.

### Continuity with the order-n algorithm

Order-n correlates the current sample with a stored one, without the
samples in between. The path conditions still reduce to an end-point test:
every particle keeps the sample `since_i` at which its state (Hard: its
label; StableStates: its committed state) last changed. "In the same state
throughout `[t0, t]`" is `since_i <= t0`. The stamps are updated at every
classification, so `Frequency` must resolve the shortest event that should
break a state.

## 3. State-gated diffusion

As lionanalysis' `TMSD` with `OldMemberEscape1 0 0 0 UR` and
`NewMemberEscape1 -1 0 -1 UR`: a particle contributes to lag `t` only when
it was in the state at `t0` and stayed in it up to `t0 + t`; afterwards it
drops out of that origin (it is not counted as zero).

- Monomers: `|r_i(t) - r_i(t0)|^2` of the unwrapped lattice points (the
  image count above the 64-bit lattice point, in `i128`): the
  displacement is exact until its one conversion to Angstrom.
- Dimers: the centre of mass `r_i + (p_i - r_i)/2` (minimum image of the
  bond, so a dimer across the boundary is whole), counted once per pair,
  while the same pair stays a dimer (both stamps).

Per method (Hard, StableStates) the table holds `<method>_msd_monomer_A2`,
`<method>_monomers` (the contributors per time origin), and the same for
dimers. The diffusion coefficient is `slope / 6` in the diffusive regime.
At lags beyond the lifetime of a state only the long-lived members remain,
so the tail is biased towards them; the contributor columns show where the
statistics run out.

## Test runs

Test simulations of the three samplers with KickQuintic, evaluated in
`r^2` only (`"PenaltyGate": "Smoothstep"`, `"SwitchVariable": "R2"`).
Common settings: NO2, mass 46.0055, 300 K, NVT molecular dynamics with
`TimeStep` 1 fs and `Thermostat.TimeConstant` 1000 fs, 20000
equilibration steps; `BondDistance` 1.7, `BarrierSigma` 2.6, `Sigma`
3.7, `Cutoff` 10, `CoordinationStrength` 3000, `SwitchCutoff` 2.8,
`SwitchWidth` 1.0, `PenaltyWidth` 0.05. Sampling every 5 steps:
`Diffusion` (`OrderNBlocks` 5, `OrderNBlockElements` 10) and
`KickStates` (all methods, `Lifetime`, `Diffusion`, `OrderN` 5 x 10).

1. Gas, done (2026-11-09): 256 particles, 40 A box, `BondDepth` 500,
   `BarrierHeight` 400, `Epsilon` 100, 400 ps. Hard dimer fraction 0.30;
   `hard_continuous` tau 7.3 ps, `stable_states` tau 57 ps (k 0.017/ps,
   so about 6 in 7 crossings of `r_h` recross); D all particles
   1.19e-7 m^2/s. The state-gated D are rough: the gas becomes diffusive
   only after about 20 ps, as long as a state lasts.
2. Liquid, done (2026-11-09): 512 particles, 30 A box (1450 kg/m^3),
   `BondDepth` 300, `BarrierHeight` 900, `Epsilon` 262.17, 500 ps; no
   warnings, g(r) 0.96 to 1.04 from 10 to 15 A, P = -1230 bar (a liquid
   under tension, no cavity). Hard dimer fraction 0.87 (13 of 512 in
   `hard_other`). `hard_continuous` tau 3.9 ps (k 0.25/ps),
   `stable_states` tau 147 to 164 ps (k 0.0061/ps): about 2.5 % of the
   crossings of `r_h` end in a dissociation; `hard_intermittent` and
   `coordination` decay like `stable_states` (the same pair re-forms).
   The liquid is diffusive from about 2 ps: D all particles 4.7e-9
   m^2/s, stable dimers 4.1e-9 (contributions to 200 ps), stable
   monomers about 8e-9 and Hard monomers about 10e-9 (which last about
   5 ps).
3. Speed, done (2026-11-09, one laptop session, `TimeStep` 1 fs): Kick
   liquid bare 1698 steps/s (0.147 ns/day), with all samplers every 5
   steps 1185 steps/s (0.102 ns/day); Lennard-Jones at the same box,
   mass, temperature, `Sigma` 3.7 and `Cutoff` 10, bare, 3288 steps/s
   (0.284 ns/day). An earlier session ran the same Kick inputs at 3898
   and 2360 steps/s: the absolute speed of the laptop varies by about 2,
   the ratios (Kick 0.52 of Lennard-Jones, samplers 0.6 to 0.7 of bare)
   less.
4. Done: the classification walks the coordination list (the switch
   cut-off plus the skin) instead of the pair list up to the potential's
   cut-off, on sample steps only, and every distance and displacement
   of the samplers is taken on the lattice points. A/B on the same
   liquid (20000 + 50000 steps, all samplers every 5 steps, runs
   alternated in one session, repeats within 0.2 %): bare 1738 steps/s;
   pair-list walk (1412f4e) 1211 steps/s; coordination-list walk 1341
   steps/s. The samplers' cost per step drops from 0.25 to 0.17 ms,
   their overhead from 30 % to 23 %.
