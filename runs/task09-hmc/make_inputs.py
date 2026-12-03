#!/usr/bin/env python3
"""Write the inputs of roadmap task 9: hybrid Monte Carlo of rigid NO2.

    python3 make_inputs.py OUT_DIR            # the campaign
    python3 make_inputs.py OUT_DIR --test     # every run, a few hundred cycles

Does the HybridMC move (RATTLE trajectories of the whole box, accepted on
U + K) sample the same equilibrium as the local and AVBMC moves, and does
it decorrelate the fluid faster per CPU second? NVT Monte Carlo of 256
rigid NO2 at 300 K (examples/mc-nvt-anchor-no2.json through
../md/template.py: Translation, Rotation, Reorientation, AVBMC), at
rho* 0.2, 0.4 and 0.6, in two series that differ only in the hybrid move:

  local/rho<rho>_r<k>    the moves of the template
  hybrid/rho<rho>_r<k>   the same plus HybridMC (Probability 0.001: some
                         one trial per cycle of 256 molecules, about the
                         cost of the local moves of a cycle; TimeStep
                         2 fs, adjusted towards 65% acceptance in the
                         equilibration; MaximumSteps 20, a length drawn
                         uniformly per trial, never a fixed length:
                         docs/molecules.md, "HybridMC trajectory length")

The same seeds in both series. collect.py compares the equilibrium
averages (they must agree within their errors) and the integrated
autocorrelation times of the potential energy and of the dimer fraction
per CPU second. tasks_<series>.txt lists the runs (line k: Slurm array
index k).
"""

import json
import sys
from pathlib import Path

sys.dont_write_bytecode = True  # no __pycache__ in runs/
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "md"))
from template import box_edge, load_mc_template, load_template, write_run, write_tasks  # noqa: E402

TEMPERATURE_K = 300.0
RHO_STARS = [0.2, 0.4, 0.6]
MOLECULES = 256
REPLICAS = 4
FIRST_SEED = 20260901
HYBRID = {"Probability": 0.001, "TimeStep": 2.0, "MaximumSteps": 20}
# (equilibration, production) cycles of N trial moves; samples every
# SAMPLE_EVERY cycles for the autocorrelation times
LENGTHS = {"production": (50000, 1000000), "test": (100, 200)}
SAMPLE_EVERY = {"production": 10, "test": 2}


def monte_carlo(base, series, rho, cycles, every, seed):
    d = json.loads(json.dumps(base))
    equilibration, production = cycles
    d["Description"] = (
        f"Task 9 {series}: {MOLECULES} rigid NO2, NVT Monte Carlo at {TEMPERATURE_K:g} K, rho* = {rho:g}, "
        + ("local and AVBMC moves plus HybridMC (MaximumSteps)" if series == "hybrid" else "local and AVBMC moves")
        + f", seed {seed}"
    )
    d["ExternalTemperature"] = TEMPERATURE_K
    d["RandomSeed"] = seed
    d["NumberOfEquilibrationCycles"] = equilibration
    d["NumberOfCycles"] = production
    d["Output"] = {
        "PrintFrequency": max(1, (equilibration + production) // 20),
        "EquilibrationSamples": {"Frequency": every},
        "ProductionSamples": {"Frequency": every},
    }
    clusters = load_template()["Sampling"]["Clusters"]
    d["Sampling"] = {
        "Averages": {"Frequency": every},
        "Clusters": {"Frequency": every, **{k: clusters[k] for k in ["BondCutoff", "DimerCutoff", "MonomerCutoff"]}},
    }
    system = d["Systems"][0]
    system["BoxLengths"] = [box_edge(d, MOLECULES, rho)] * 3
    if series == "hybrid":
        system["HybridMC"] = dict(HYBRID)
    d["Components"][0]["CreateNumberOfMolecules"] = MOLECULES
    return d


def main():
    args = [a for a in sys.argv[1:] if a != "--test"]
    if len(args) != 1:
        sys.exit(__doc__)
    root = Path(args[0])
    mode = "test" if "--test" in sys.argv else "production"
    base = load_mc_template()
    tasks, seed = {}, FIRST_SEED
    for rho in RHO_STARS:
        for r in range(1, REPLICAS + 1):
            for series in ["local", "hybrid"]:
                d = monte_carlo(base, series, rho, LENGTHS[mode], SAMPLE_EVERY[mode], seed)
                write_run(root, series, f"rho{rho:g}_r{r:02d}", d, tasks)
            seed += 1
    write_tasks(root, tasks)


if __name__ == "__main__":
    main()
