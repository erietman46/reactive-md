"""Writes the c109 benchmark inputs: LJ argon (eps 119.8 K, sigma 3.405 A,
shifted at 8.5 A, no tail), rho = 0.02 A^-3, NVT at 87.3 K, dt = 1 fs,
1000 equilibration and 5000 production steps, the RDF (500 bins up to the
cut-off) and the order-n MSD (10 blocks x 10 elements) sampled every 10
steps, for mc, LAMMPS and RASPA3.

Usage: python make_inputs.py <output dir>
"""

import json
import sys
from pathlib import Path

SIZES = [1000, 2000, 5000, 10000]
RHO = 0.02
T = 87.3
EQ, PROD, EVERY = 1000, 5000, 10


def box(n):
    return round((n / RHO) ** (1 / 3), 4)


def mc(n, sampling):
    inp = {
        "SimulationType": "MolecularDynamics",
        "Description": f"LJ argon, {n} atoms, NVT benchmark",
        "Ensemble": "NVT",
        "ExternalTemperature": T,
        "RandomSeed": 42,
        "NumberOfCycles": PROD,
        "NumberOfEquilibrationCycles": EQ,
        "MolecularDynamics": {
            "TimeStep": 1.0,
            "EquilibrationTimeStep": 1.0,
            "Thermostat": {"TimeConstant": 100.0},
        },
        "Output": {"PrintFrequency": 1000},
        "Systems": [{"BoxLengths": [box(n)] * 3}],
        "Components": [
            {
                "Name": "Ar",
                "Mass": 39.948,
                "CreateNumberOfMolecules": n,
                "ForceField": {
                    "Potential": "LennardJones",
                    "Parameters": {"Epsilon": 119.8, "Sigma": 3.405, "Cutoff": 8.5},
                },
            }
        ],
    }
    if sampling:
        inp["Sampling"] = {
            "Radial": {"Frequency": EVERY},
            "Diffusion": {"Frequency": EVERY, "OrderNBlocks": 10, "OrderNBlockElements": 10},
        }
    return json.dumps(inp, indent=2) + "\n"


def lammps(n):
    return f"""units real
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
fix nvt all nvt temp {T} {T} 100.0
run {EQ}
reset_timestep 0
compute rdf all rdf 500
fix rdf all ave/time {EVERY} 1 {EVERY} c_rdf[*] ave running file rdf.dat mode vector
compute pos all position
fix msd all ordern diffusivity {EVERY} {PROD} c_pos nb 10 nbe 10 file diffself.dat diffonsag.dat
run {PROD}
"""


def raspa(n):
    sim = {
        "SimulationType": "MolecularDynamics",
        "NumberOfCycles": PROD,
        "NumberOfInitializationCycles": 20,
        "NumberOfEquilibrationCycles": EQ,
        "PrintEvery": 1000,
        "Systems": [
            {
                "Type": "Box",
                "BoxLengths": [box(n)] * 3,
                "ExternalTemperature": T,
                "ChargeMethod": "None",
                "Ensemble": "NVT",
                "TimeStep": 0.001,
                "CutOffVDW": 8.5,
                "ComputeConventionalRDF": True,
                "SampleConventionalRDFEvery": EVERY,
                "WriteConventionalRDFEvery": PROD,
                "NumberOfBinsConventionalRDF": 500,
                "RangeConventionalRDF": 8.5,
                "ComputeMSD": True,
                "SampleMSDEvery": EVERY,
                "WriteMSDEvery": PROD,
            }
        ],
        "Components": [
            {
                "Name": "argon",
                "TranslationProbability": 1.0,
                "CreateNumberOfMolecules": n,
            }
        ],
    }
    ff = {
        "PseudoAtoms": [
            {"name": "Ar", "framework": False, "print_to_output": True, "element": "Ar",
             "print_as": "Ar", "mass": 39.948, "charge": 0.0}
        ],
        "SelfInteractions": [
            {"name": "Ar", "type": "lennard-jones", "parameters": [119.8, 3.405]}
        ],
        "MixingRule": "Lorentz-Berthelot",
        "TruncationMethod": "shifted",
        "TailCorrections": False,
    }
    mol = {
        "CriticalTemperature": 150.687,
        "CriticalPressure": 4863000.0,
        "AcentricFactor": -0.0022,
        "Type": "rigid",
        "pseudoAtoms": [["Ar", [0.0, 0.0, 0.0]]],
    }
    return {
        "simulation.json": json.dumps(sim, indent=2) + "\n",
        "force_field.json": json.dumps(ff, indent=2) + "\n",
        "argon.json": json.dumps(mol, indent=2) + "\n",
    }


def main():
    out = Path(sys.argv[1])
    for n in SIZES:
        for name, sampling in (("mc", True), ("mc_nosample", False)):
            d = out / name / str(n)
            d.mkdir(parents=True, exist_ok=True)
            (d / "input.json").write_text(mc(n, sampling))
        d = out / "lammps" / str(n)
        d.mkdir(parents=True, exist_ok=True)
        (d / "simulation.in").write_text(lammps(n))
        d = out / "raspa3" / str(n)
        d.mkdir(parents=True, exist_ok=True)
        for fname, text in raspa(n).items():
            (d / fname).write_text(text)


if __name__ == "__main__":
    main()
