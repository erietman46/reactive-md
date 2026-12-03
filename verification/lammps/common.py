"""Shared pieces of the LAMMPS cross-check: the unit conversions, the
model parameters of an `mc` input and the state in an `output.h5`.

Units. `mc` works in Angstrom, fs, amu and Kelvin (energies as E/kB);
LAMMPS `units real` in Angstrom, fs, g/mol and kcal/mol. Both take the
same length, time and mass, so only the energy unit differs. LAMMPS
converts m v^2 to kcal/mol with `mvv2e = 48.88821291^2`, `mc` converts it
to Kelvin with `amu (A/fs)^2 / kB` (CODATA 2018). The Kelvin in kcal/mol
that makes the two equations of motion identical is their ratio,
KB_KCAL = 0.00198720426 kcal/mol/K. It is not LAMMPS's own `boltz`
(0.0019872067, 1.2e-6 larger), which enters only the reported LAMMPS
temperature: every comparison takes energies, never that temperature.
"""

import json

import h5py
import numpy as np

AMU = 1.66053906660e-27  # kg, as in mc::units
KB = 1.380649e-23  # J/K, as in mc::units
AMU_A2_PER_FS2_IN_K = AMU * 1e10 / KB
MVV2E = 48.88821291 * 48.88821291  # LAMMPS real: kcal/mol per g/mol (A/fs)^2
KB_KCAL = MVV2E / AMU_A2_PER_FS2_IN_K  # kcal/mol per Kelvin
NKTV2P = 68568.415  # LAMMPS real: atm per kcal/mol/A^3
LAMMPS_BOLTZ = 0.0019872067  # LAMMPS real: kcal/mol/K


def k_per_a3_to_pa(p):
    """Kelvin/A^3 to Pascal, as mc::units does."""
    return p * KB / 1e-30


def model(input_json):
    """The rigid molecule and its anchor potential in the `mc` input
    `input_json`: masses (amu), bond length, sigma (A), epsilon (K) and
    the core cut-off (A). The cross-check needs the Lennard-Jones limit
    (BondedSize = Sigma, BondDepth = Epsilon), which LAMMPS can run."""
    with open(input_json) as f:
        component = json.load(f)["Components"][0]
    sites = component["Sites"]
    p = component["ForceField"]["Parameters"]
    assert component["ForceField"].get("Tail", "ShiftedForce") == "ShiftedForce"
    assert p["BondedSize"] == p["Sigma"] and p["BondDepth"] == p["Epsilon"], (
        "LAMMPS runs the Lennard-Jones limit of the anchor potential only"
    )
    patch_mass = sites["PatchMass"]
    return {
        "core_mass": component["Mass"] - patch_mass,
        "patch_mass": patch_mass,
        "bond_length": sites["CorePatchDistance"],
        "sigma": p["Sigma"],
        "epsilon": p["Epsilon"],
        "cutoff": p["Cutoff"],
    }


def final_state(h5_path):
    """The `final_state/box1` of an `output.h5` of rigid molecules: box
    edges, cores (wrapped, with images), bond vectors and site velocities,
    one row per molecule."""
    with h5py.File(h5_path, "r") as f:
        g = f["final_state/box1"]

        def triple(*names):
            return np.column_stack([g[n][()] for n in names])

        return {
            "length": np.asarray(g.attrs["box_length_A"], dtype=float),
            "cores": triple("x_A", "y_A", "z_A"),
            "images": triple("image_x", "image_y", "image_z").astype(int),
            "bonds": triple("bond_x_A", "bond_y_A", "bond_z_A"),
            "core_velocities": triple("vx_A_per_fs", "vy_A_per_fs", "vz_A_per_fs"),
            "patch_velocities": triple(
                "patch_vx_A_per_fs", "patch_vy_A_per_fs", "patch_vz_A_per_fs"
            ),
        }
