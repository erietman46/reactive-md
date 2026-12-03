"""The NO2 input template of every MD task, with the site masses of config.sh.

template.json holds the model (anchor parameters, cut-off, cluster
cut-offs). The split of the molecular mass over core and patch, and so
the moment of inertia, comes from the environment variable
PATCH_MASS_AMU (set in config.sh, exported by the submit scripts); unset,
it is the task 5 value below. A value sets Sites.PatchMass, the core
taking the rest of Mass; an empty value keeps the code's own default,
half of the mass on each site.
"""

import json
import math
import os
from pathlib import Path

TEMPLATE = Path(__file__).resolve().parent / "template.json"

# Task 5 (roadmap 6.1): the NO2 patch mass in amu, I* = 0.006266.
DEFAULT_PATCH_MASS_AMU = "2.913844"


def load_template():
    d = json.loads(TEMPLATE.read_text())
    comp = d["Components"][0]
    patch = os.environ.get("PATCH_MASS_AMU", DEFAULT_PATCH_MASS_AMU).strip()
    if patch:
        comp["Sites"]["PatchMass"] = float(patch)
        comp["Sites"].pop("CoreMass", None)
    return d


def tau_fs(d):
    """tau = sigma sqrt(m / epsilon) in fs of the (first) component of an input."""
    comp = d["Components"][0]
    p = comp["ForceField"]["Parameters"]
    return p["Sigma"] * 1e-10 * math.sqrt(comp["Mass"] * 1.66053906660e-27 / (p["Epsilon"] * 1.380649e-23)) * 1e15


def site_masses(d):
    """(core, patch) masses in amu of an input, as the code splits them."""
    comp = d["Components"][0]
    m, sites = comp["Mass"], comp["Sites"]
    patch = sites.get("PatchMass", m - sites.get("CoreMass", m / 2))
    return m - patch, patch
