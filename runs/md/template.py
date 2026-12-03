"""The NO2 input template of every MD task, with the site masses of config.sh.

template.json holds the model (anchor parameters, cut-off, cluster
cut-offs). The split of the molecular mass over core and patch, and so
the moment of inertia, comes from the environment variable
PATCH_MASS_AMU (set in config.sh, exported by the submit scripts): empty
or unset keeps the code's default, half of the mass on each site; a
value sets Sites.PatchMass, the core taking the rest of Mass.
"""

import json
import os
from pathlib import Path

TEMPLATE = Path(__file__).resolve().parent / "template.json"


def load_template():
    d = json.loads(TEMPLATE.read_text())
    comp = d["Components"][0]
    patch = os.environ.get("PATCH_MASS_AMU", "").strip()
    if patch:
        comp["Sites"]["PatchMass"] = float(patch)
        comp["Sites"].pop("CoreMass", None)
    return d


def site_masses(d):
    """(core, patch) masses in amu of an input, as the code splits them."""
    comp = d["Components"][0]
    m, sites = comp["Mass"], comp["Sites"]
    patch = sites.get("PatchMass", m - sites.get("CoreMass", m / 2))
    return m - patch, patch
