#!/usr/bin/env python3
"""Write the inputs of roadmap task 11: the transport of the NO2 anchor model.

    python3 make_inputs.py OUT_DIR            # the campaign
    python3 make_inputs.py OUT_DIR --pilot    # rho* 0.4 only, 2 x 0.5 ns, the phase check
    python3 make_inputs.py OUT_DIR --test     # every run, a few hundred steps

Equilibrium (Green-Kubo / Einstein-Helfand) molecular dynamics of rigid
NO2 (../md/template.json, the sites and the time step of ../config.sh):
the shear viscosity (Sampling.Viscosity, the Helfand moments of the
molecular pressure tensor), the thermal conductivity (ThermalConductivity,
the molecular heat current), the self-diffusion of the centres of mass
(Diffusion) and its Green-Kubo check (VelocityAutocorrelation), with the
clusters sampler to follow the composition. The model dimerises slowly in
MD from a random start (task 8), so every MD run starts from the
equilibrium state of an AVBMC Monte Carlo run (the MC -> MD restart:
the velocities drawn at ExternalTemperature), is thermostatted (SVR) for
EQUILIBRATION_PS, and then runs NVE: transport needs unperturbed
dynamics. Five series:

  mc/rho<rho>_r<k>     AVBMC Monte Carlo of N molecules at 300 K and rho*
                       (../md/template.py: load_mc_template), its own seed
  md/rho<rho>_r<k>     the transport run from the final state of mc/ of
                       the same name (it waits for it: submit.sh)
  phase-mc/rho<rho>    the start of the phase-separation check: AVBMC
                       Monte Carlo of PHASE_MOLECULES molecules
  phase/rho<rho>       the check: NVT MD (SVR) of PHASE_MOLECULES
                       molecules from phase-mc/ of the same name, with
                       PHASE_FRAMES trajectory frames: collect.py takes the
                       structure factor at the smallest wave vectors and
                       the local densities from them (the radial samplers
                       do not take rigid molecules). rho* 0.4 at
                       300 K (T* = 1.14) lies inside the vapour-liquid
                       coexistence region of the full Lennard-Jones fluid;
                       the dimerising fluid with its shifted-force
                       cut-off may or may not separate there, and the
                       transport of a separating box means nothing
  argon/r<k>           the sanity point: Lennard-Jones argon at T* = 0.722,
                       rho* = 0.8442 (examples/emd-*-argon.json), the same
                       samplers, against eta* = 3.24 (Ferrario et al., Phys.
                       Rev. A 44, 6936 (1991)) and lambda* = 7.1 (Evans,
                       Phys. Rev. A 34, 1449 (1986))

Every tasks_<series>.txt lists its runs (line k: Slurm array index k).
The pilot (--pilot, its own OUT_DIR) runs rho* 0.4 only: 2 transport
replicas of 0.5 ns, the phase check at full length and one argon run,
some 2 core-hours: the cost per run, the drift of the conserved energy,
the shape of the Helfand moments and, first of all, whether the fluid
separates.
"""

import json
import sys
from pathlib import Path

sys.dont_write_bytecode = True  # no __pycache__ in runs/
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "md"))
from template import (  # noqa: E402  (../md/template.py)
    box_edge,
    load_mc_template,
    load_template,
    production_time_step_fs,
    steps,
    write_run,
    write_tasks,
)

EXAMPLES = Path(__file__).resolve().parents[2] / "examples"
TEMPERATURE_K = 300.0
RHO_STARS = [0.2, 0.4, 0.6]  # 0.4: the state point of tasks 8 and 11
MOLECULES = 256
REPLICAS = 8
ARGON_REPLICAS = 4
PILOT = {"rho_stars": [0.4], "replicas": 2, "argon_replicas": 1}
PHASE_MOLECULES = 2048  # a box of 17 sigma at rho* 0.4: room for a slab
PHASE_FRAMES = 100
FIRST_SEED = 20261101
THERMOSTAT_TAU_FS = 100.0

LENGTHS = {
    "production": {
        # Monte Carlo cycles (N moves each): f_d reaches equilibrium within
        # 5e4 cycles at rho* 0.4 from a random start (task 8)
        "mc": (100000, 10000),
        "equilibration_ps": 20.0,  # SVR: the light patch shares its energy slowly
        # 5 ns of NVE: the Helfand moments reach their linear regime within
        # a few ps (the stress and heat-current correlations decay in under
        # 1 ps here); the order-n lags reach 0.2 ns, and 5 ns of production
        # give the slope at 100 ps an error of some 10% per replica
        "production_ps": 5000.0,
        "argon_cycles": (20000, 400000),  # 5 fs steps: 0.1 + 2 ns
        # the phase check: a separating fluid coarsens visibly within some
        # 100 tau; 1 ns is 580 tau
        "phase_mc": (50000, 5000),
        "phase_ps": 1000.0,
    },
    "pilot": {
        "mc": (100000, 10000),
        "equilibration_ps": 20.0,
        "production_ps": 500.0,
        "argon_cycles": (20000, 400000),
        "phase_mc": (50000, 5000),
        "phase_ps": 1000.0,
    },
    "test": {
        "mc": (100, 100),
        "equilibration_ps": 0.02,
        "production_ps": 0.05,
        "argon_cycles": (20, 100),
        "phase_mc": (100, 100),  # the fewest the code runs
        "phase_ps": 0.05,
    },
}
# The sample interval of the Helfand moments and the VACF, and of the MSD (fs).
CURRENT_EVERY_FS = 2.0
MSD_EVERY_FS = 10.0
CLUSTERS_EVERY_FS = 100.0
VACF_MAX_LAG_FS = 10000.0


def cluster_cutoffs(frequency):
    """The clusters sampler of template.json: its cut-offs, no time correlations."""
    clusters = load_template()["Sampling"]["Clusters"]
    keys = ["BondCutoff", "DimerCutoff", "MonomerCutoff"]
    return {"Frequency": frequency, **{k: clusters[k] for k in keys}}


def monte_carlo(base, rho, cycles, seed, n=MOLECULES):
    d = json.loads(json.dumps(base))
    equilibration, production = cycles
    d["Description"] = (
        f"Task 11 start state: {n} rigid NO2, NVT AVBMC Monte Carlo at {TEMPERATURE_K:g} K, "
        f"rho* = {rho:g}, seed {seed}"
    )
    d["ExternalTemperature"] = TEMPERATURE_K
    d["RandomSeed"] = seed
    d["NumberOfEquilibrationCycles"] = equilibration
    d["NumberOfCycles"] = production
    every = max(1, (equilibration + production) // 100)
    d["Output"] = {
        "PrintFrequency": max(1, (equilibration + production) // 10),
        "EquilibrationSamples": {"Frequency": every},
        "ProductionSamples": {"Frequency": every},
    }
    d["Sampling"] = {"Averages": {"Frequency": 10}, "Clusters": cluster_cutoffs(10)}
    d["Systems"][0]["BoxLengths"] = [box_edge(d, n, rho)] * 3
    d["Components"][0]["CreateNumberOfMolecules"] = n
    return d


def transport(base, rho, lengths, seed, restart, dt):
    d = json.loads(json.dumps(base))
    d["Description"] = (
        f"Task 11: the transport of {MOLECULES} rigid NO2 at {TEMPERATURE_K:g} K, rho* = {rho:g}, "
        f"from the Monte Carlo state {restart}: SVR for {lengths['equilibration_ps']:g} ps, then "
        f"{lengths['production_ps']:g} ps of NVE at dt = {dt} fs; viscosity, thermal conductivity, "
        f"self-diffusion, velocity autocorrelation; seed {seed}"
    )
    d["Ensemble"] = "NVE"
    d["ExternalTemperature"] = TEMPERATURE_K
    d["RandomSeed"] = seed
    d["RestartFile"] = restart
    d["NumberOfEquilibrationCycles"] = steps(lengths["equilibration_ps"] * 1000.0, dt)
    d["NumberOfCycles"] = steps(lengths["production_ps"] * 1000.0, dt)
    d["MolecularDynamics"] = {"TimeStep": dt, "EquilibrationThermostat": {"TimeConstant": THERMOSTAT_TAU_FS}}
    total = d["NumberOfEquilibrationCycles"] + d["NumberOfCycles"]
    every = max(1, total // 1000)
    d["Output"] = {
        "PrintFrequency": max(1, total // 20),
        "EquilibrationSamples": {"Frequency": every},
        "ProductionSamples": {"Frequency": every},
    }

    # every(t): a sample interval of t fs, at most a twentieth of the
    # production (the --test runs are shorter than the longest intervals)
    def every_fs(t):
        return min(steps(t, dt), max(1, d["NumberOfCycles"] // 20))

    current = every_fs(CURRENT_EVERY_FS)
    order_n = {"OrderNBlocks": 5, "OrderNBlockElements": 10}  # lags to 1e5 samples, 0.2 ns
    d["Sampling"] = {
        "Viscosity": {"Frequency": current, **order_n},
        "ThermalConductivity": {"Frequency": current, **order_n},
        "Diffusion": {"Frequency": every_fs(MSD_EVERY_FS), **order_n},
        "VelocityAutocorrelation": {
            "Frequency": current,
            "MaxLag": steps(VACF_MAX_LAG_FS, current * dt),
            "OriginInterval": 50,
        },
        "Clusters": {**base["Sampling"]["Clusters"], "Frequency": every_fs(CLUSTERS_EVERY_FS)},
    }
    d["Systems"][0]["BoxLengths"] = [box_edge(d, MOLECULES, rho)] * 3
    d["Components"][0]["CreateNumberOfMolecules"] = MOLECULES
    return d


def phase_check(base, rho, lengths, seed, restart, dt):
    """NVT MD of PHASE_MOLECULES molecules, PHASE_FRAMES frames of it."""
    d = json.loads(json.dumps(base))
    d["Description"] = (
        f"Task 11 phase-separation check: {PHASE_MOLECULES} rigid NO2 at {TEMPERATURE_K:g} K, rho* = {rho:g}, "
        f"from the Monte Carlo state {restart}: NVT (SVR {THERMOSTAT_TAU_FS:g} fs) for {lengths['phase_ps']:g} ps "
        f"at dt = {dt} fs; {PHASE_FRAMES} frames; seed {seed}"
    )
    d["Ensemble"] = "NVT"
    d["ExternalTemperature"] = TEMPERATURE_K
    d["RandomSeed"] = seed
    d["RestartFile"] = restart
    d["NumberOfEquilibrationCycles"] = 0
    d["NumberOfCycles"] = steps(lengths["phase_ps"] * 1000.0, dt)
    d["MolecularDynamics"] = {"TimeStep": dt, "Thermostat": {"TimeConstant": THERMOSTAT_TAU_FS}}
    total = d["NumberOfCycles"]
    every = max(1, total // 1000)
    d["Output"] = {
        "PrintFrequency": max(1, total // 20),
        "ProductionSamples": {"Frequency": every},
        "Trajectory": {"Frequency": max(1, total // PHASE_FRAMES), "File": "traject.xyz", "Unwrapped": False},
    }
    d["Sampling"] = {"Clusters": cluster_cutoffs(min(steps(CLUSTERS_EVERY_FS, dt), max(1, total // 20)))}
    d["Systems"][0]["BoxLengths"] = [box_edge(d, PHASE_MOLECULES, rho)] * 3
    d["Components"][0]["CreateNumberOfMolecules"] = PHASE_MOLECULES
    return d


def argon(cycles, seed):
    d = json.loads((EXAMPLES / "emd-thermal-conductivity-argon.json").read_text())
    viscosity = json.loads((EXAMPLES / "emd-viscosity-argon.json").read_text())["Sampling"]["Viscosity"]
    equilibration, production = cycles
    d["Description"] = (
        "Task 11 sanity point: Lennard-Jones argon at T* = 0.722, rho* = 0.8442 (500 atoms, 5 fs), "
        "NVE after SVR; viscosity against eta* = 3.24 (Ferrario et al. 1991), thermal conductivity "
        f"against lambda* = 7.1 (Evans 1986); seed {seed}"
    )
    d["RandomSeed"] = seed
    d["NumberOfEquilibrationCycles"] = equilibration
    d["NumberOfCycles"] = production
    d["Output"]["PrintFrequency"] = max(1, (equilibration + production) // 20)
    d["Sampling"]["Viscosity"] = viscosity
    return d


def main():
    args = [a for a in sys.argv[1:] if a not in ("--test", "--pilot")]
    if len(args) != 1:
        sys.exit(__doc__)
    root = Path(args[0])
    profile = "test" if "--test" in sys.argv else "pilot" if "--pilot" in sys.argv else "production"
    lengths = LENGTHS[profile]
    rho_stars, replicas, argon_replicas = RHO_STARS, REPLICAS, ARGON_REPLICAS
    if profile == "pilot":
        rho_stars, replicas, argon_replicas = PILOT["rho_stars"], PILOT["replicas"], PILOT["argon_replicas"]
    dt = production_time_step_fs()
    mc_base, md_base = load_mc_template(), load_template()
    tasks, seed = {}, FIRST_SEED
    for rho in rho_stars:
        for r in range(1, replicas + 1):
            name = f"rho{rho:g}_r{r:02d}"
            write_run(root, "mc", name, monte_carlo(mc_base, rho, lengths["mc"], seed), tasks)
            restart = f"../../mc/{name}/output.h5"
            write_run(root, "md", name, transport(md_base, rho, lengths, seed + 1, restart, dt), tasks)
            seed += 2
        name = f"rho{rho:g}"
        d = monte_carlo(mc_base, rho, lengths["phase_mc"], seed, n=PHASE_MOLECULES)
        write_run(root, "phase-mc", name, d, tasks)
        restart = f"../../phase-mc/{name}/output.h5"
        write_run(root, "phase", name, phase_check(md_base, rho, lengths, seed + 1, restart, dt), tasks)
        seed += 2
    for r in range(1, argon_replicas + 1):
        write_run(root, "argon", f"r{r:02d}", argon(lengths["argon_cycles"], seed), tasks)
        seed += 1
    write_tasks(root, tasks)
    print(f"NO2 at dt = {dt} fs; MD runs of {lengths['equilibration_ps']:g} + {lengths['production_ps']:g} ps")


if __name__ == "__main__":
    main()
