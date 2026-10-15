"""Writes the inputs of the c109 benchmark suite.

Usage: python make_inputs.py <output dir>

Every case is LJ argon (eps 119.8 K, sigma 3.405 A, shifted at 8.5 A, no
tail) at rho = 0.02 A^-3 and 87.3 K, with a fixed random seed:

  md/<N>                   mc, NVT MD (SVR, tau 100 fs), dt 1 fs, 1000 + 5000
                           steps, RDF (500 bins to the cut-off) and order-n
                           MSD (10 x 10) every 10 steps
  md_nosample/<N>          the same without the samplers
  mc/<N>                   mc, NVT MC, translations only, no samplers, the
                           automatic walk level (`MaxWalkLevel` List)
  mc_grid/<N>              the same capped at `MaxWalkLevel` Grid
  mc_fullscan/<N>          the same capped at `MaxWalkLevel` FullScan
  mc_sample/<N>            `mc` with Widom and the RDF every cycle
  lammps_csvr/<N>          LAMMPS: fix nve + fix temp/csvr (tau 100 fs), the
                           same steps, compute rdf + OCTP fix ordern every
                           10 steps
  lammps_csvr_nosample/<N> the same without the samplers

MD sizes: 1000, 2000, 5000, 10000. MC sizes: 250, 500, 1500, 2000.

The walk level of the MC translations in production (the maximum
displacement adapts only during the equilibration, to about 0.31 A; the
grid pays from 6 cells per axis, about N = 1050 here):

  N      mc                         mc_grid      mc_fullscan
  250    full scan (no list: its    full scan    full scan
         sphere > 40% of the box)
  500    list, all-pairs rebuilds   full scan    full scan
  1500   list, stencil rebuilds     grid         full scan
  2000   list, stencil rebuilds     grid         full scan

Widom insertions (mc_sample) walk the full scan at N = 250 and 500 and
the grid from N = 1500. Every MD case walks its half list.
"""

import json
import sys
from pathlib import Path

RHO = 0.02
T = 87.3
MD_SIZES = [1000, 2000, 5000, 10000]
MC_SIZES = [250, 500, 1500, 2000]
# The `MaxWalkLevel` of each translation-only MC case.
MC_LEVELS = {"mc": "List", "mc_grid": "Grid", "mc_fullscan": "FullScan"}
MD_EQ, MD_PROD, MD_EVERY = 1000, 5000, 10
# MC cycles (each max(20, N) moves): about 5-15 s of production per run
# with the code of the baseline; the equilibration adjusts the maximum
# displacement.
MC_CYCLES = {250: 5000, 500: 2000, 1500: 700, 2000: 500}

ARGON = {
    "Name": "Ar",
    "Mass": 39.948,
    "ForceField": {
        "Potential": "LennardJones",
        "Parameters": {"Epsilon": 119.8, "Sigma": 3.405, "Cutoff": 8.5},
    },
}


def box(n):
    return round((n / RHO) ** (1 / 3), 4)


def md(n, sampling):
    inp = {
        "SimulationType": "MolecularDynamics",
        "Description": f"Benchmark: LJ argon, {n} atoms, NVT MD",
        "Ensemble": "NVT",
        "ExternalTemperature": T,
        "RandomSeed": 42,
        "NumberOfCycles": MD_PROD,
        "NumberOfEquilibrationCycles": MD_EQ,
        "MolecularDynamics": {
            "TimeStep": 1.0,
            "EquilibrationTimeStep": 1.0,
            "Thermostat": {"TimeConstant": 100.0},
        },
        "Output": {"PrintFrequency": 1000},
        "Systems": [{"BoxLengths": [box(n)] * 3}],
        "Components": [dict(ARGON, CreateNumberOfMolecules=n)],
    }
    if sampling:
        inp["Sampling"] = {
            "Radial": {"Frequency": MD_EVERY},
            "Diffusion": {"Frequency": MD_EVERY, "OrderNBlocks": 10, "OrderNBlockElements": 10},
        }
    return inp


def mc(n, sampling, level="List"):
    cycles = MC_CYCLES[n]
    inp = {
        "SimulationType": "MonteCarlo",
        "Description": f"Benchmark: LJ argon, {n} atoms, NVT MC",
        "Ensemble": "NVT",
        "ExternalTemperature": T,
        "RandomSeed": 42,
        "NumberOfCycles": cycles,
        "NumberOfEquilibrationCycles": cycles // 5,
        "Output": {"PrintFrequency": 100000},
        "NeighborList": {"MaxWalkLevel": level},
        "Systems": [
            {
                "BoxLengths": [box(n)] * 3,
                "Translation": {"Probability": 1.0, "MaximumDisplacement": 0.5},
            }
        ],
        "Components": [dict(ARGON, CreateNumberOfMolecules=n)],
    }
    if sampling:
        inp["Sampling"] = {"Widom": {}, "Radial": {}}
    return inp


def lammps(n, sampling):
    text = f"""units real
atom_style atomic
region box block 0 {box(n)} 0 {box(n)} 0 {box(n)}
create_box 1 box
create_atoms 1 random {n} 4928 NULL overlap 2.8 maxtry 500
mass 1 39.948
pair_style lj/cut 8.5
pair_modify shift yes
pair_coeff 1 1 0.238065 3.405
neighbor 2.0 bin
neigh_modify every 1 delay 0 check yes
thermo 1000
minimize 1.0e-4 1.0e-6 200 2000
reset_timestep 0
velocity all create {T} 42
timestep 1.0
fix nve all nve
fix csvr all temp/csvr {T} {T} 100.0 54321
run {MD_EQ}
reset_timestep 0
"""
    if sampling:
        text += f"""compute rdf all rdf 500
fix rdf all ave/time {MD_EVERY} 1 {MD_EVERY} c_rdf[*] ave running file rdf.dat mode vector
compute pos all position
fix msd all ordern diffusivity {MD_EVERY} {MD_PROD} c_pos nb 10 nbe 10 file diffself.dat diffonsag.dat
"""
    return text + f"run {MD_PROD}\n"


def write(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)


def main():
    out = Path(sys.argv[1])
    for n in MD_SIZES:
        write(out / "md" / str(n) / "input.json", json.dumps(md(n, True), indent=2) + "\n")
        write(out / "md_nosample" / str(n) / "input.json", json.dumps(md(n, False), indent=2) + "\n")
        write(out / "lammps_csvr" / str(n) / "simulation.in", lammps(n, True))
        write(out / "lammps_csvr_nosample" / str(n) / "simulation.in", lammps(n, False))
    for n in MC_SIZES:
        for case, level in MC_LEVELS.items():
            write(out / case / str(n) / "input.json", json.dumps(mc(n, False, level), indent=2) + "\n")
        write(out / "mc_sample" / str(n) / "input.json", json.dumps(mc(n, True), indent=2) + "\n")


if __name__ == "__main__":
    main()
