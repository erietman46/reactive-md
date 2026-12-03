"""The NO2 input templates and the shared helpers of every campaign.

template.json holds the MD model (anchor parameters, cut-off, cluster
cut-offs); examples/mc-nvt-anchor-no2.json the Monte Carlo moves. The
settings of ../config.sh come from the environment (submit.sh sources
config.sh, which exports them); unset, they take the defaults below,
the same values. PATCH_MASS_AMU sets Sites.PatchMass, the core taking
the rest of Mass (an empty value keeps the code's own default, half of
the mass on each site); CORE_PATCH_DISTANCE_A the bond; and
PRODUCTION_TIME_STEP_FS and CONTROL_TIME_STEP_FS the MD time steps.
A campaign writes run directories root/<series>/<name>/input.json and
root/tasks_<series>.txt, which ../md/run.slurm and ../run_local.sh run.
"""

import json
import math
import os
from pathlib import Path

TEMPLATE = Path(__file__).resolve().parent / "template.json"
# The NO2 Monte Carlo example: the moves of rigid molecules, AVBMC included.
MC_TEMPLATE = Path(__file__).resolve().parents[2] / "examples" / "mc-nvt-anchor-no2.json"

# The defaults of the settings of ../config.sh, for a generator run by hand.
# Task 5 (roadmap 6.1): the NO2 patch mass in amu, I* = 0.006266.
DEFAULT_PATCH_MASS_AMU = "2.913844"
DEFAULT_CORE_PATCH_DISTANCE_A = "1.211275"  # a = 0.325 sigma
# Task 7: the production step dt* = 1.25e-4 and its control, half of it.
DEFAULT_PRODUCTION_TIME_STEP_FS = "0.21402559"
DEFAULT_CONTROL_TIME_STEP_FS = "0.10701279"


def setting(name, default):
    """A setting of ../config.sh from the environment (submit.sh exports
    them), or its default."""
    return os.environ.get(name, default).strip()


def production_time_step_fs():
    """The NO2 production time step in fs (PRODUCTION_TIME_STEP_FS)."""
    return float(setting("PRODUCTION_TIME_STEP_FS", DEFAULT_PRODUCTION_TIME_STEP_FS))


def control_time_step_fs():
    """The time step of the control runs in fs (CONTROL_TIME_STEP_FS)."""
    return float(setting("CONTROL_TIME_STEP_FS", DEFAULT_CONTROL_TIME_STEP_FS))


def set_no2_sites(d):
    """The NO2 sites of config.sh in the (first) component of an input."""
    sites = d["Components"][0]["Sites"]
    sites["CorePatchDistance"] = float(setting("CORE_PATCH_DISTANCE_A", DEFAULT_CORE_PATCH_DISTANCE_A))
    patch = setting("PATCH_MASS_AMU", DEFAULT_PATCH_MASS_AMU)
    sites.pop("CoreMass", None)
    sites.pop("PatchMass", None)
    if patch:
        sites["PatchMass"] = float(patch)
    return d


def load_template():
    """The NO2 molecular-dynamics template (template.json)."""
    return set_no2_sites(json.loads(TEMPLATE.read_text()))


def load_mc_template():
    """The NO2 Monte Carlo template (examples/mc-nvt-anchor-no2.json)."""
    return set_no2_sites(json.loads(MC_TEMPLATE.read_text()))


def box_edge(d, n, rho_star):
    """The cubic box edge in A of `n` molecules at rho* = n sigma^3 / V."""
    sigma = d["Components"][0]["ForceField"]["Parameters"]["Sigma"]
    return round((n / rho_star) ** (1.0 / 3.0) * sigma, 6)


def steps(time_fs, dt_fs):
    """The whole number of time steps (or cycles) of `time_fs` (at least 1)."""
    return max(1, round(time_fs / dt_fs))


def write_run(root, series, name, d, tasks):
    """root/series/name/input.json, listed in tasks[series] (tasks_<series>.txt)."""
    run = Path(root) / series / name
    run.mkdir(parents=True, exist_ok=True)
    (run / "input.json").write_text(json.dumps(d, indent=2) + "\n")
    tasks.setdefault(series, []).append(name)


def write_tasks(root, tasks):
    """root/tasks_<series>.txt: line k is the run of Slurm array index k."""
    for series, names in tasks.items():
        (Path(root) / f"tasks_{series}.txt").write_text("\n".join(names) + "\n")
        print(f"{Path(root) / series}: {len(names)} runs")


TOYS = Path(__file__).resolve().parent / "toy_models.json"
# Toy models (a = 0.2 sigma): the patch mass in amu that keeps I* = 0.006266 of NO2.
DEFAULT_TOY_PATCH_MASS_AMU = "8.947"


def toy_names():
    return list(json.loads(TOYS.read_text())["models"])


def load_model(name):
    """The input template of a model: "no2" (template.json, the masses of
    PATCH_MASS_AMU), or a toy of toy_models.json. A toy keeps sigma,
    epsilon and m of NO2 (so tau is the same), takes its reduced
    parameters times sigma and epsilon, a = 0.2 sigma, the patch mass of
    TOY_PATCH_MASS_AMU (8.947 amu) and T* = 1, T = epsilon / k_B."""
    d = load_template()
    if name == "no2":
        return d
    toys = json.loads(TOYS.read_text())
    if name not in toys["models"]:
        raise SystemExit(f"unknown model '{name}': no2 or one of {', '.join(toys['models'])}")
    m = toys["models"][name]
    comp = d["Components"][0]
    p = comp["ForceField"]["Parameters"]
    sigma, eps = p["Sigma"], p["Epsilon"]
    p.update(
        BondedSize=round(m["k0"] * sigma, 10),
        BondDepth=round(m["delta"] * eps, 8),
        SizeSwitchLower=round(m["s_lo"] * sigma, 10),
        SizeSwitchUpper=round(m["s_hi"] * sigma, 10),
        DepthSwitchLower=round(m["z_lo"] * sigma, 10),
        DepthSwitchUpper=round(m["z_hi"] * sigma, 10),
    )
    comp["Sites"] = {
        "CorePatchDistance": round(toys["a"] * sigma, 10),
        "PatchMass": float(os.environ.get("TOY_PATCH_MASS_AMU", "").strip() or DEFAULT_TOY_PATCH_MASS_AMU),
    }
    d["ExternalTemperature"] = eps  # T* = 1
    d["Description"] = f"Toy model {name} (toy_models.json, table line {m['table_line']}): " + d["Description"]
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
