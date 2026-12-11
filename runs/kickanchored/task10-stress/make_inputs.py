#!/usr/bin/env python3
"""Task 10: the complete stress tensor of the rods.

`Sampling.StressTensor` writes the full 3x3 pressure tensor (positive
compression) by term every sample: kinetic (beads), kinetic_com, core
(Lennard-Jones on the centres), patch (the bond correction on the
anchors), constraint (RATTLE, continuous multiplier) and the molecular
virial (docs/molecules.md, "The stress tensor"). The affine-strain check
of the virials against numerical energy derivatives (unconstrained with
D scaled, rigid with D fixed) and the symmetry of the pair terms are unit
tests (src/md/anchor_forces/tests.rs). This campaign checks the tensor in
real runs (campaign task10-stress):

    fluid  per model at rho* = 0.1, 0.4, 0.6 (N = 256): SVR 100 ps, then
           NVE 50 ps with the stress tensor every time step
    ideal  the NO2 rods with every energy scaled by 1e-8 (non-interacting),
           rho* = 0.1, 300 K: P V = (N - 1) k_B T_trans (one momentum removed)
    lj     the Lennard-Jones benchmark of the point-particle engine: argon at
           T* = 0.722, rho* = 0.8442 (N = 500, cut-off 2.5 sigma) by NVE MD and
           by NVT MC, whose pressures must agree

    python3 make_inputs.py [--models ...] [--pilot | --test]
    ../../submit.sh $RUNS_ROOT/task10-stress

--pilot writes task10-stress-pilot: N <= 128, one seed, a tenth as long.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lib"))
import common as c  # noqa: E402

MODELS = ["no2", "toy:D=4,B=3"]
DENSITIES = [0.1, 0.4, 0.6]

ARGON = {"Name": "Ar", "Mass": 39.948, "CreateNumberOfMolecules": 500,
         "ForceField": {"Potential": "LennardJones",
                        "Parameters": {"Epsilon": 119.8, "Sigma": 3.405, "Cutoff": 8.5125}}}


def lj_inputs(t, seed, pilot=False):
    edge = round((500 / 0.8442) ** (1 / 3) * 3.405, 6)
    temperature = round(0.722 * 119.8, 4)
    md = {
        "SimulationType": "MolecularDynamics",
        "Description": "Task 10 LJ benchmark: argon at T* = 0.722, rho* = 0.8442, NVE MD after SVR",
        "Ensemble": "NVE", "ExternalTemperature": temperature, "RandomSeed": seed,
        "NumberOfEquilibrationCycles": c.shrink(20000, t, 200, pilot), "NumberOfCycles": c.shrink(200000, t, 200, pilot),
        "MolecularDynamics": {"TimeStep": 5.0, "EquilibrationThermostat": {"TimeConstant": 500.0}},
        "Output": {"PrintFrequency": 20000, "EquilibrationSamples": {"Frequency": 20},
                   "ProductionSamples": {"Frequency": 20}},
        "Sampling": {"Averages": {"Frequency": 20}},
        "Systems": [{"BoxLengths": [edge] * 3}],
        "Components": [ARGON],
    }
    mc = {
        "SimulationType": "MonteCarlo",
        "Description": "Task 10 LJ benchmark: argon at T* = 0.722, rho* = 0.8442, NVT MC",
        "Ensemble": "NVT", "ExternalTemperature": temperature, "RandomSeed": seed,
        "NumberOfEquilibrationCycles": c.shrink(10000, t, 100, pilot), "NumberOfCycles": c.shrink(50000, t, 100, pilot),
        "Output": {"PrintFrequency": 10000, "EquilibrationSamples": {"Frequency": 10},
                   "ProductionSamples": {"Frequency": 10}},
        "Sampling": {"Averages": {"Frequency": 10}},
        "Systems": [{"BoxLengths": [edge] * 3, "Translation": {"Probability": 1.0, "MaximumDisplacement": 0.3}}],
        "Components": [ARGON],
    }
    return md, mc


def main():
    ap = c.parser(__doc__, MODELS)
    args = ap.parse_args()
    t, pilot = args.test, args.pilot
    seeds = range(1, (args.replicas or (1 if pilot else 3)) + 1)
    n = c.pilot_n(256, pilot)
    camp = c.Campaign(c.campaign_name("task10-stress", args), args.root, t)
    for spec in args.models:
        model = c.load_model(spec)
        dt = c.production_dt(model)
        for rho in DENSITIES:
            for seed in seeds:
                nvt = c.shrink(c.steps_for(100.0, dt), t, 200, pilot)
                nve = c.shrink(c.steps_for(50.0, dt), t, 200, pilot)
                inp = c.md_input(model, n, rho, dt, nvt, nve, seed=seed, sample_every=1)
                inp["Sampling"]["StressTensor"] = {"Frequency": 1}
                inp["Description"] += " (task 10: the stress tensor every step)"
                camp.add(f"fluid/{model['name']}/rho{rho:g}/s{seed}", inp,
                         {**c.model_meta(model), "series": "fluid", "n": n, "rho": rho, "seed": seed,
                          "dt_fs": dt, "temperature_K": c.temperature_k(model)},
                         c.md_hours(n, nvt + nve, rho))
    # Non-interacting rods: the NO2 parameters with every energy x 1e-8.
    no2 = c.load_model("no2")
    for seed in seeds:
        inp = c.md_input(no2, n, 0.1, 1.0, c.shrink(10000, t, 200, pilot), c.shrink(20000, t, 200, pilot),
                         temperature=300.0, seed=seed, sample_every=10)
        # The axis profile is in units of epsilon: scaling it scales every energy.
        p = inp["Components"][0]["ForceField"]["Parameters"]
        p["Epsilon"] = p["Epsilon"] * 1e-8
        inp["Sampling"]["StressTensor"] = {"Frequency": 10}
        inp["Description"] = "Task 10 ideal-gas limit: NO2 rods with every energy scaled by 1e-8, rho* = 0.1, 300 K"
        camp.add(f"ideal/s{seed}", inp, {"series": "ideal", "model": "no2-ideal", "n": n, "rho": 0.1,
                                         "seed": seed, "dt_fs": 1.0, "temperature_K": 300.0},
                 c.md_hours(n, 30000, 0.1))
    for seed in seeds:
        md, mc = lj_inputs(t, seed, pilot)
        camp.add(f"lj/md/s{seed}", md, {"series": "lj", "model": "argon", "method": "md", "seed": seed,
                                         "n": 500, "rho": 0.8442, "temperature_K": md["ExternalTemperature"]},
                 c.md_hours(500, 220000, 1.0) / 4)
        camp.add(f"lj/mc/s{seed}", mc, {"series": "lj", "model": "argon", "method": "mc", "seed": seed,
                                         "n": 500, "rho": 0.8442, "temperature_K": mc["ExternalTemperature"]},
                 c.mc_hours(500, 60000, 1.0) / 4)
    camp.write()


if __name__ == "__main__":
    main()
