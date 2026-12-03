"""The anchor models of task 12 and their engine inputs.

A model is a dict of reduced parameters (lengths in sigma, energies in
epsilon), as in roadmap Eqs. (2)-(3) and in fits/quintic-fit/toy_models.tsv:

    a, k0, delta, s_lo, s_hi, z_lo, z_hi     the potential
    temperature_K                             the state point
    bond_cutoff, dimer_cutoff, monomer_cutoff the cluster criteria (sigma)

plus free-form metadata ("name", "source", the targets). engine_input()
turns it into a complete input of the mc binary in its units (Angstrom,
kelvin, amu, fs): an NVE molecular-dynamics run of rigid core + patch
molecules with an SVR-thermostatted equilibration, the clusters sampler
on (lifetimes, events, dimer-fraction relaxation). make_inputs.py sets the
lengths, the seed and the time step of each run.

Units are those of NO2 (Polat; roadmap Table 1): sigma = 3.727 A,
epsilon / kB = 262.17 K, m = 46.0055 amu, so
tau = sigma sqrt(m / epsilon) = 1712.2 fs. The moment of inertia is
held at the NO2 value I* = I / (m sigma^2) = 0.006266 (task 5): with
the patch at distance a from the core, I = m_p m_c / m a^2, which needs
a patch mass of 2.913844 amu at a = 0.325 sigma and 8.947 amu at
a = 0.2 sigma (the toys).
"""

import json
import math

SIGMA_A = 3.727
EPSILON_K = 262.17
MASS_AMU = 46.0055
AMU_KG = 1.66053906660e-27
KB_J_PER_K = 1.380649e-23

# The cut-off of the anchor potential (ShiftedForce), as in the task 7
# and 8 runs: 2.5 sigma.
CUTOFF_SIGMA = 2.5

# I* of NO2 (task 5) and the patch masses that hold it.
INERTIA_REDUCED = 0.006266
PATCH_MASS_AMU = {0.325: 2.913844, 0.2: 8.947}

# The NO2 baseline of roadmap Table 1 (the selected quintic model), with
# the cluster criteria of task 8: bonds below R_c = 0.70 sigma, stable
# monomers past the PMF barrier top at 0.88 sigma (298.15 K).
NO2_BASELINE = {
    "name": "no2-baseline",
    "source": "roadmap Table 1",
    "a": 0.325,
    "k0": 0.5906,
    "delta": 26.9750,
    "s_lo": 0.005397,
    "s_hi": 0.55,
    "z_lo": 0.005397,
    "z_hi": 0.072561,
    "temperature_K": 298.15,
    "bond_cutoff": 0.70,
    "dimer_cutoff": 0.70,
    "monomer_cutoff": 0.88,
}


def tau_fs():
    """tau = sigma sqrt(m / epsilon) in fs."""
    return SIGMA_A * 1e-10 * math.sqrt(MASS_AMU * AMU_KG / (EPSILON_K * KB_J_PER_K)) * 1e15


def patch_mass_amu(a):
    """The patch mass that gives I* = INERTIA_REDUCED at core-patch distance a (sigma).

    I* = mu a^2 / m with mu = m_p (m - m_p) / m, solved for the lighter root.
    """
    if a in PATCH_MASS_AMU:
        return PATCH_MASS_AMU[a]
    mu_over_m = INERTIA_REDUCED / a**2
    return MASS_AMU * (1 - math.sqrt(1 - 4 * mu_over_m)) / 2


def inertia_reduced(a, patch):
    """I* = m_p m_c / m a^2 / (m sigma^2) of a patch mass (amu) at a (sigma)."""
    core = MASS_AMU - patch
    return patch * core / MASS_AMU * a**2 / MASS_AMU


def anchor_parameters(model):
    """The Anchor force-field parameters of a model, in Angstrom and kelvin."""
    s = SIGMA_A
    return {
        "Sigma": SIGMA_A,
        "Epsilon": EPSILON_K,
        "BondedSize": round(model["k0"] * s, 10),
        "BondDepth": round(model["delta"] * EPSILON_K, 8),
        "SizeSwitchLower": round(model["s_lo"] * s, 10),
        "SizeSwitchUpper": round(model["s_hi"] * s, 10),
        "DepthSwitchLower": round(model["z_lo"] * s, 10),
        "DepthSwitchUpper": round(model["z_hi"] * s, 10),
        "Cutoff": round(CUTOFF_SIGMA * s, 10),
    }


def engine_input(model, molecules=256, rho_star=0.4, time_step_fs=0.5):
    """A complete NVE input of the mc binary for `model`: `molecules` rigid
    molecules at rho* = N sigma^3 / V, the lengths and frequencies zero
    (make_inputs.py fills them in), the SVR thermostat on in the
    equilibration only."""
    box = (molecules / rho_star) ** (1 / 3) * SIGMA_A
    a = model["a"]
    return {
        "SimulationType": "MolecularDynamics",
        "Description": f"Task 12 model {model['name']} ({model.get('source', '')}): rigid core + patch, "
        f"anchor potential, rho* = {rho_star}, {model['temperature_K']} K",
        "Ensemble": "NVE",
        "ExternalTemperature": model["temperature_K"],
        "RandomSeed": 1,
        "NumberOfCycles": 0,
        "NumberOfEquilibrationCycles": 0,
        "MolecularDynamics": {
            "TimeStep": time_step_fs,
            "EquilibrationTimeStep": time_step_fs,
            "EquilibrationThermostat": {"TimeConstant": 100.0},
        },
        "Output": {
            "PrintFrequency": 0,
            "EquilibrationSamples": {"Frequency": 0},
            "ProductionSamples": {"Frequency": 0},
        },
        "Sampling": {
            "Clusters": {
                "Frequency": 0,
                "BondCutoff": round(model["bond_cutoff"] * SIGMA_A, 6),
                "DimerCutoff": round(model["dimer_cutoff"] * SIGMA_A, 6),
                "MonomerCutoff": round(model["monomer_cutoff"] * SIGMA_A, 6),
                "Lifetime": True,
                "FractionCorrelation": True,
            }
        },
        "Systems": [{"BoxLengths": [round(box, 6)] * 3}],
        "Components": [
            {
                "Name": "N",
                "Mass": MASS_AMU,
                "CreateNumberOfMolecules": molecules,
                "Sites": {"CorePatchDistance": round(a * SIGMA_A, 10), "PatchMass": patch_mass_amu(a)},
                "ForceField": {"Potential": "Anchor", "Tail": "ShiftedForce", "Parameters": anchor_parameters(model)},
            }
        ],
    }


def write_model(path, model):
    """A model file: the reduced parameters and metadata ("model") and its
    engine input template ("input")."""
    path.write_text(json.dumps({"model": model, "input": engine_input(model)}, indent=2) + "\n")


def read_model(path):
    """The (model, input template) of a model file."""
    d = json.loads(path.read_text())
    return d["model"], d["input"]
