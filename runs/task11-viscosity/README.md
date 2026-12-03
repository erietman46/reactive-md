# Roadmap task 11: viscosity (placeholder)

Not set up yet. The shear viscosity of the NO2 anchor model will come
from reverse non-equilibrium MD (`Nemd`, Müller-Plathe momentum exchange;
see the NEMD section of the top-level README and
`examples/nemd-viscosity*.json`). The code does not run `Nemd` for rigid
molecules yet (the input check refuses `Sites` with `Nemd`): that comes
first.

The time step is not fixed here: like task 8, the inputs will take
`PRODUCTION_TIME_STEP_FS` from `../config.sh` (a placeholder, 0.5 fs,
until task 7 gives the step). This directory gets its generator and
submit script then, following `../task08-nvt-clusters/` (template,
generator, job array) and `../collect.py`.
