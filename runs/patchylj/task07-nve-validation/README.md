# Task 7 (PatchyLJ): NVE simulations and conservation checks

The NVE validation of the PatchyLJ monomers (`runs/patchylj/README.md`):
microcanonical runs
without thermostat, barostat or momentum removal at the trial time steps
dt* = dt/tau = 0.005, 0.0025, 0.001, 0.0005, 0.00025, 0.000125 (tau =
1712.2 fs: 8.56 ... 0.214 fs), for three PatchyLJ toys:

- **D = 4, B = 3:** the reference toy.
- **D = 10, B = 10:** the narrowest bond switch (w_b = 0.048 σ) and the
  highest barrier.
- **D = 1, B = 10.**

B = 1 is left out of every campaign.

| system | what | duration | expected |
|---|---|---|---|
| free | two monomers beyond the cut-off, rotating only | 20 ps | constant kinetic energy, unit orientations |
| pair | an isolated interacting pair, 1.2 sigma apart | 20 ps | E, P and L conserved |
| dimer | a bound dimer, facing patches at r_b = 0.85 sigma (the minimum -eps_b of the facing pair energy) | 20 ps | stable vibration and rotation |
| encounter | facing monomers approaching at 3 kT | 20 ps | potential and kinetic energy exchanged |
| small | 64 monomers, rho* = 0.4, periodic | 100 ps | unit orientations, no momentum drift |
| dense | 256 monomers, rho* = 0.6 | 100 ps | long-time energy stability, convergence |

The fluids start from states equilibrated with SVR (NVT) at 0.25 fs for
100 ps (stage `prepare`). The two-monomer systems start from hand-built
extended XYZ files (`runs/lib/states.py`).

Translations and rotations share energy slowly (only the patch switch
turns the monomers; docs/molecules.md, "Equilibrate long"), so after
100 ps the translational and rotational temperatures may still differ.
That does not matter here: the NVE checks test conservation, not
equipartition.

**Expect blow-ups** at the largest steps. A `--test` check already blew
up at 8.56 fs:
- D = 10, B = 10 and D = 1, B = 10: the bound dimer;
- D = 4, B = 3: the encounter.

A failed run (status `failed`, "the integration blew up") is a result.

## Run

From `runs/patchylj`: `./full.sh submit`, which runs this task with
stage 1 (README there). Or by hand:

```bash
cd runs/patchylj/task07-nve-validation
python3 make_inputs.py prepare && ../../submit.sh $RUNS_ROOT/patchylj/task07-prepare
python3 make_inputs.py sweep && ../../submit.sh $RUNS_ROOT/patchylj/task07-sweep      # after prepare
python3 collect.py $RUNS_ROOT/patchylj/task07-sweep --update-results --plots
```

A pilot first: `--pilot` on both stages writes `task07-prepare-pilot`
and `task07-sweep-pilot`. Other steps: `--dt-star`. Other toys:
`--models patchy:D=6,B=5 ...`.

The criteria (collect.py):
- rms e_E ≤ 1e-3;
- |drift| ≤ 1e-3 per ns;
- |P| ≤ 1e-8 of its thermal scale;
- the orientation residual max | |n| − 1 | ≤ 1e-8.

The justified step is the largest dt that passes every system, with
every smaller step passing too. Write it into `PATCHY_TIME_STEP_FS` of
`runs/config.sh`.
