#!/usr/bin/env python3
"""PatchyLJ models for `mc`: the 190 toy models of the patchy
controlled-barrier table (models/patchy_lj/), converted to the input
blocks of a run and to ready inputs (`load`, `physical`, `md_input`,
`mc_input`): NVT -> NVE molecular dynamics, NVT molecular dynamics, or
NVT Monte Carlo with AVBMC.

A monomer is one Lennard-Jones sphere with one angular patch: a centre
and a unit orientation vector (the patch direction); the patch is no
site of its own. The PatchyLJ pair energy of two monomers (centres c_i,
c_j, orientations e_i, e_j, R = c_j - c_i, r = |R|, c_i = e_i . R/r, c_j =
-e_j . R/r: the cosines of the two patch angles) is

    U = U0(r) + g(c_i) g(c_j) B(r) [Ub(r) - U0(r)]

with U0 the Lennard-Jones core (sigma, epsilon; the tail acts on U0
only), Ub the bond Lennard-Jones (sigma_b = r_b / 2^(1/6), eps_b), B(r) =
1 - S((r - r_b) / w_b) the radial switch and g(c) = S((c - c_out) / (c_in
- c_out)) the patch switch between the cosines of theta_max + dtheta and
theta_max - dtheta; S is the smootherstep x^3 (10 - 15 x + 6 x^2). The
patches face when e_i points to j and e_j to i.

A model is given as one of

    patchy:D=4,B=3             a toy of the table (D = 1, 1.5, ... 10; B = 1, 2, ... 10),
    patchy-D4-B3               its name
    patchy:K=5,B=3             a member of a constant-K family (models/patchy_lj/K5,
                               scripts/patchylj_family.py): K = 5 sigma^3, the barrier
                               B = 1.5, 3, 5, 7, 10 kT
    patchy-K5-B3               its name
    path/to/model.json         a model file this script wrote (`save`)

The families of constant K keep the geometry of the toys (r_b, theta_max,
dtheta) and solve eps_b and w_b of every member for the target K and
barrier with the potential as simulated (shifted-force core); their inputs
give the parameters explicitly (no PatchModel).

The table was solved so that each toy has the target association
constant K of its depth label D (models/patchy_lj/patchy_K_barrier.html)
and the barrier of the PMF in k_B T* of B (dW: W at the barrier top r_top
less W at the outer Lennard-Jones contact): theta_max = 25 deg, dtheta =
8 deg, r_b = 0.85 sigma for every toy; eps_b and w_b set K and dW. The
bond criterion is R < R_c = r_top (0.885 ... 0.997 sigma), the PMF
barrier top of the toy.

Units: sigma = 3.727 A, eps/k_B = 262.17 K and m = 46.0055 amu (the
NO2 scales), so tau = sigma sqrt(m/eps) = 1712.2 fs; the toys are
designed at k_B T* = eps (262.17 K). A monomer turns as a linear rotor
with the moment of inertia of a uniform sphere of diameter sigma, I =
0.1 m sigma^2 = 63.905 amu A^2 (`mc`'s default for `Monomer`; mechanics
only, no effect on the equilibrium).

Commands:

    list   [--D 4] [--B 3] [--family 5]          the toy table (or the family K = 5)
    show   MODEL                                  parameters, the facing extrema, tau
    save   MODEL OUT.json                         the model file (input blocks included)
    input  MODEL OUT.json [options]               a ready input of the model

`input` options: --method md (NVT -> NVE, default) | nvt-md (NVT MD
production) | mc (NVT Monte Carlo with AVBMC); --n 256, --rho 0.4 (rho* =
N sigma^3 / V), --temperature-K (default the model's), --dt-fs (default
0.5; task 7 fixes it), --nvt-ps 100, --nve-ps 1000, --mc-cycles 20000,
--mc-eq-cycles 10000, --tail ShiftedForce, --seed, --no-clusters,
--transport (diffusion, VACF, viscosity, thermal conductivity), --stress
(the stress_tensor table), --restart FILE, --pilot (N = 128, 10 ps NVT +
20 ps NVE or 2000 + 2000 MC cycles: a check of a model and the costs
before a production run).
"""

import argparse
import csv
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MODELS = ROOT / "models" / "patchy_lj"
TABLE = MODELS / "toy_patchyLJ_controlled_barrier_D1-10_B1-10.csv"

SIGMA_A = 3.727
EPSILON_K = 262.17
MASS_AMU = 46.0055
#: The moment of inertia of a monomer, a uniform sphere of diameter
#: sigma: 0.1 m sigma^2 in amu A^2 (the default of `Monomer`).
INERTIA_AMU_A2 = 0.1 * MASS_AMU * SIGMA_A ** 2
TW = 2.0 ** (1.0 / 6.0)
TOY_DEPTHS = [1.0 + 0.5 * k for k in range(19)]
TOY_BARRIERS = [float(b) for b in range(1, 11)]
PREFIX = "patchy:"


def is_spec(spec):
    """Whether `spec` names a PatchyLJ model of this script."""
    s = str(spec).strip()
    return s.startswith(PREFIX) or s.startswith("patchy-D") or s.startswith("patchy-K")


# --- the table ---


def rows():
    """The rows of the table as dicts of floats."""
    with open(TABLE) as f:
        for row in csv.DictReader(f):
            yield {k: float(v) for k, v in row.items()}


def toy_name(depth, barrier):
    return f"patchy-D{depth:g}-B{barrier:g}"


# --- the pair energy (reduced units), for `show` and the integrals ---


def smootherstep(x):
    x = min(max(x, 0.0), 1.0)
    return x * x * x * (10.0 - 15.0 * x + 6.0 * x * x)


def lj(r, sigma=1.0, eps=1.0):
    x = (sigma / r) ** 6
    return 4.0 * eps * (x * x - x)


def facing(model, r):
    """The pair energy of facing patches (c_i = c_j = 1) at the centre
    distance r, plain LJ core (no tail): the on-axis profile."""
    p = model["patch"]
    b = 1.0 - smootherstep((r - p["r_b"]) / p["w_b"])
    u0 = lj(r)
    ub = lj(r, p["r_b"] / TW, p["eps_b"])
    return u0 + b * (ub - u0)


def extrema(model):
    """The facing minimum (at r_b, -eps_b) and the maximum beyond it."""
    p = model["patch"]
    lo, hi = p["r_b"], p["r_b"] + p["w_b"] + 0.3
    rs = [lo + (hi - lo) * k / 4000 for k in range(4001)]
    us = [facing(model, r) for r in rs]
    peaks = [j for j in range(1, len(us) - 1) if us[j] >= us[j - 1] and us[j] >= us[j + 1]]
    top = (rs[peaks[0]], us[peaks[0]]) if peaks else None
    return (p["r_b"], facing(model, p["r_b"])), top


def model_dict(row, temperature=EPSILON_K, name=None):
    d, b = row["D"], row["B"]
    m = {
        "name": name or toy_name(d, b),
        "kind": "patchy",
        "potential": "PatchyLJ",
        "source": f"patchy controlled-barrier table D = {d:g}, B = {b:g}",
        "patch_model": f"D={d:g},B={b:g}",
        "D": d,
        "B": b,
        "bond_cutoff_sigma": row["toy_r_top"],
        "temperature_K": float(temperature),
        "T_star": float(temperature) / EPSILON_K,
        "patch": {"eps_b": row["eps_b"], "w_b": row["w_b"], "r_b": row["r_b"],
                  "theta_max_deg": row["theta_max_deg"], "dtheta_deg": row["dtheta_deg"]},
        "observables": {
            "K": row["K_sigma3"], "lnK": row["lnK"], "dW_kT": row["dW_kT"],
            "D_pmf": -row["toy_w1"], "B_pmf": row["dW_kT"], "Rb_pmf": row["toy_r1"], "Rh_pmf": row["toy_r_top"],
            "W_top_kT": row["toy_w_top"], "break_barrier_kT": row["toy_break_barrier"],
        },
    }
    low, top = extrema(m)
    m["axis_minimum"] = list(low)
    m["axis_maximum"] = list(top) if top else None
    return m


# --- the families of constant K (scripts/patchylj_family.py) ---


def family_table(k):
    """The table of the constant-K family K (sigma^3)."""
    return MODELS / f"K{k:g}" / f"patchyLJ_K{k:g}_family.csv"


def family_rows(k):
    path = family_table(k)
    if not path.exists():
        raise SystemExit(f"no PatchyLJ family K = {k:g}: {path} is missing (scripts/patchylj_family.py solve --K {k:g})")
    with open(path) as f:
        for row in csv.DictReader(f):
            yield {key: (float(v) if v not in ("", None) else float("nan")) for key, v in row.items()}


def family_name(k, barrier):
    return f"patchy-K{k:g}-B{barrier:g}"


def family_dict(row, temperature=EPSILON_K):
    k, b = row["K_target"], row["B"]
    m = {
        "name": family_name(k, b),
        "kind": "patchy",
        "potential": "PatchyLJ",
        "source": f"PatchyLJ family K = {k:g} sigma^3, barrier B = {b:g} kT (models/patchy_lj/K{k:g})",
        "patch_model": None,
        "family": f"K{k:g}",
        "K_target": k,
        "D": None,
        "B": b,
        "bond_cutoff_sigma": row["r_top"],
        "temperature_K": float(temperature),
        "T_star": float(temperature) / EPSILON_K,
        "patch": {"eps_b": row["eps_b"], "w_b": row["w_b"], "r_b": row["r_b"],
                  "theta_max_deg": row["theta_max_deg"], "dtheta_deg": row["dtheta_deg"]},
        "observables": {
            "K": row["K"], "lnK": row["lnK"], "dW_kT": row["dW"], "K_chem": row["K_chem"], "K_plain": row["K_plain"],
            "D_pmf": -row["w1"], "B_pmf": row["dW"], "Rb_pmf": row["r1"], "Rh_pmf": row["r_top"],
            "W_top_kT": row["w_top"], "break_barrier_kT": row["break_barrier"],
        },
    }
    low, top = extrema(m)
    m["axis_minimum"] = list(low)
    m["axis_maximum"] = list(top) if top else None
    return m


def family_member(k, barrier):
    for row in family_rows(k):
        if math.isclose(row["B"], barrier):
            return family_dict(row)
    raise SystemExit(f"no member B = {barrier:g} in the PatchyLJ family K = {k:g} ({family_table(k)})")


def toy(depth, barrier):
    for row in rows():
        if row["D"] == depth and row["B"] == barrier:
            return model_dict(row)
    raise SystemExit(f"no PatchyLJ toy D = {depth}, B = {barrier}: D = 1, 1.5, ... 10 and B = 1, 2, ... 10")


def load(spec):
    spec = str(spec).strip()
    body = spec[len(PREFIX):] if spec.startswith(PREFIX) else spec
    if body.startswith("D="):
        want = dict(item.strip().split("=") for item in body.split(","))
        return toy(float(want["D"]), float(want["B"]))
    if body.startswith("K="):
        want = dict(item.strip().split("=") for item in body.split(","))
        return family_member(float(want["K"]), float(want["B"]))
    if body.startswith("patchy-D"):
        depth, barrier = body[8:].split("-B")
        return toy(float(depth), float(barrier))
    if body.startswith("patchy-K"):
        k, barrier = body[8:].split("-B")
        return family_member(float(k), float(barrier))
    if Path(spec).exists():
        return json.loads(Path(spec).read_text())
    raise SystemExit(f"unknown PatchyLJ model {spec!r}: patchy:D=<D>,B=<B>, patchy:K=<K>,B=<B> or a model file")


def all_toys():
    return [model_dict(row) for row in rows()]


# --- the inputs ---


def tau_fs():
    amu, kb = 1.66053906660e-27, 1.380649e-23
    return SIGMA_A * 1e-10 * math.sqrt(MASS_AMU * amu / (EPSILON_K * kb)) * 1e15


def is_patchy(model):
    """Whether `model` is a PatchyLJ model of this script (every model is)."""
    return model.get("kind") == "patchy"


def potential_name(model):
    """The pair potential of `model`."""
    return "PatchyLJ"


def physical(model, tail="ShiftedForce", cutoff_sigma=2.5):
    """The ForceField and Monomer blocks of an input in Angstrom and Kelvin
    (the Monomer block empty: the default moment of inertia
    INERTIA_AMU_A2)."""
    params = {"Sigma": SIGMA_A, "Epsilon": EPSILON_K, "Cutoff": round(cutoff_sigma * SIGMA_A, 9)}
    ff = {"Potential": "PatchyLJ", "Tail": tail}
    if model.get("patch_model"):
        ff["PatchModel"] = model["patch_model"]
    else:  # a refitted or hand-made model: its parameters
        p = model["patch"]
        params.update(BondEpsilon=round(p["eps_b"] * EPSILON_K, 6), BondDistance=round(p["r_b"] * SIGMA_A, 9),
                      BondWidth=round(p["w_b"] * SIGMA_A, 9), PatchAngle=p["theta_max_deg"],
                      PatchWidth=p["dtheta_deg"], BondCutoff=round(model["bond_cutoff_sigma"] * SIGMA_A, 9))
    ff["Parameters"] = params
    return {
        "ForceField": ff,
        "Monomer": {},
        "Mass": MASS_AMU,
        "TemperatureK": round(model["temperature_K"], 6),
        "BondCutoffA": round(model["bond_cutoff_sigma"] * SIGMA_A, 6),
    }


def box_edge(n, rho):
    return round((n / rho) ** (1 / 3) * SIGMA_A, 6)


def default_dt(model):
    return 0.5  # the production step of the toys (runs/patchylj/task07-nve-validation)


def component(model, n, tail, name="N"):
    p = physical(model, tail)
    return {"Name": name, "Mass": p["Mass"], "CreateNumberOfMolecules": n, "Monomer": p["Monomer"],
            "ForceField": p["ForceField"]}


def add_transport(d, dt, sample):
    every = max(1, round(2.0 / dt))  # every 2 fs
    d["Sampling"].update(
        Diffusion={"Frequency": sample, "OrderNBlocks": 5, "OrderNBlockElements": 10},
        VelocityAutocorrelation={"Frequency": every, "MaxLag": 5000, "OriginInterval": 50},
        Viscosity={"Frequency": every, "OrderNBlocks": 5, "OrderNBlockElements": 10},
        ThermalConductivity={"Frequency": every, "OrderNBlocks": 5, "OrderNBlockElements": 10},
    )


def md_input(model, n=256, rho=0.4, temperature=None, dt_fs=None, nvt_ps=100.0, nve_ps=1000.0,
             tail="ShiftedForce", seed=None, clusters=True, transport=False, stress=False,
             restart=None, name="N", ensemble="NVE", thermostat_fs=100.0):
    """Molecular dynamics of `model`: `nvt_ps` of SVR (NVT) equilibration,
    then `nve_ps` of production in `ensemble` (NVE, or NVT with the same
    thermostat)."""
    p = physical(model, tail)
    temperature = p["TemperatureK"] if temperature is None else temperature
    dt = dt_fs or default_dt(model)
    nvt, prod = max(0, round(nvt_ps * 1000 / dt)), max(1, round(nve_ps * 1000 / dt))
    sample = max(1, round(10.0 / dt))  # every 10 fs
    md = {"TimeStep": dt}
    if ensemble == "NVT":  # the thermostat in every cycle, equilibration included
        md["Thermostat"] = {"TimeConstant": thermostat_fs}
    elif nvt:
        md["EquilibrationThermostat"] = {"TimeConstant": thermostat_fs}
    d = {
        "SimulationType": "MolecularDynamics",
        "Description": (
            f"{potential_name(model)} monomers, model {model['name']} ({model['source']}): {n} monomers at rho* = {rho}, "
            f"T = {temperature} K; {nvt_ps} ps of SVR (NVT) equilibration, then {nve_ps} ps of {ensemble}, "
            f"dt = {dt} fs (dt* = {dt / tau_fs():.3g})"
        ),
        "Ensemble": ensemble,
        "ExternalTemperature": temperature,
        "NumberOfEquilibrationCycles": nvt,
        "NumberOfCycles": prod,
        "MolecularDynamics": md,
        "Output": {
            "PrintFrequency": max(1, prod // 20),
            "EquilibrationSamples": {"Frequency": sample},
            "ProductionSamples": {"Frequency": sample},
        },
        "Sampling": {"Averages": {"Frequency": sample}},
        "Systems": [{"BoxLengths": [box_edge(n, rho)] * 3}],
        "Components": [component(model, n, tail, name)],
    }
    if seed is not None:
        d["RandomSeed"] = seed
    if restart:
        d["RestartFile"] = restart
    if clusters:
        d["Sampling"]["Clusters"] = {
            "Frequency": sample,
            "BondCutoff": p["BondCutoffA"],
            "Lifetime": True,
            "FractionCorrelation": True,
        }
    if transport:
        add_transport(d, dt, sample)
    if stress:
        d["Sampling"]["StressTensor"] = {"Frequency": max(1, round(10.0 / dt))}
    return d


def mc_input(model, n=256, rho=0.4, cycles=20000, eq_cycles=10000, temperature=None, seed=None,
             sample_every=10, bonded_radius=None, avbmc=0.25, tail="ShiftedForce", clusters=True):
    """NVT Monte Carlo of `model`: translations, axis rotations,
    reorientations and the AVBMC moves (weights `avbmc`, 0 for none) that
    make and break the bonds in R < R_c."""
    p = physical(model, tail)
    temperature = p["TemperatureK"] if temperature is None else temperature
    system = {
        "BoxLengths": [box_edge(n, rho)] * 3,
        "Translation": {"Probability": 1.0, "MaximumDisplacement": 0.5},
        "Rotation": {"Probability": 1.0, "MaximumAngle": 0.5},
        "Reorientation": {"Probability": 0.25},
    }
    if avbmc:
        system["AVBMC"] = {"InProbability": avbmc, "OutProbability": avbmc,
                           "BondedRadius": bonded_radius or p["BondCutoffA"], "Concentration": 100.0}
    d = {
        "SimulationType": "MonteCarlo",
        "Description": f"{potential_name(model)} monomers, model {model['name']} ({model['source']}): NVT Monte Carlo with AVBMC "
                       f"of {n} molecules at rho* = {rho}, T = {temperature} K",
        "Ensemble": "NVT",
        "ExternalTemperature": temperature,
        "NumberOfCycles": int(cycles),
        "NumberOfEquilibrationCycles": int(eq_cycles),
        "Output": {
            "PrintFrequency": max(1, int(cycles) // 10),
            "EquilibrationSamples": {"Frequency": sample_every},
            "ProductionSamples": {"Frequency": sample_every},
        },
        "Sampling": {"Averages": {"Frequency": sample_every}},
        "Systems": [system],
        "Components": [component(model, n, tail)],
    }
    if seed is not None:
        d["RandomSeed"] = seed
    if clusters:
        d["Sampling"]["Clusters"] = {"Frequency": sample_every, "BondCutoff": p["BondCutoffA"]}
    return d


def describe(model):
    p = physical(model)
    (rmin, umin), top = model["axis_minimum"], model["axis_maximum"]
    pt = model["patch"]
    lines = [
        f"{model['name']}: {model['source']}",
        f"  PatchModel {model.get('patch_model') or '(parameters)'}; eps_b = {pt['eps_b']:.6g} eps, "
        f"r_b = {pt['r_b']:g} sigma, w_b = {pt['w_b']:.6g} sigma, theta_max = {pt['theta_max_deg']:g} deg, "
        f"dtheta = {pt['dtheta_deg']:g} deg",
        f"  R_c = r_top = {model['bond_cutoff_sigma']:g} sigma = {p['BondCutoffA']} A, "
        f"I = {INERTIA_AMU_A2:.6g} amu A^2 (0.1 m sigma^2)",
        f"  facing minimum {umin:.6g} eps at r = {rmin:.6g} sigma"
        + (f"; maximum {top[1]:.6g} eps at {top[0]:.6g} sigma" if top else "; no maximum beyond it"),
        f"  T = {p['TemperatureK']} K (T* = {model['T_star']:.6g}), tau = {tau_fs():.2f} fs",
        "  ForceField: " + json.dumps(p["ForceField"]),
        "  observables: " + json.dumps(model["observables"]),
    ]
    return "\n".join(lines)


PILOT = {"n": 128, "nvt_ps": 10.0, "nve_ps": 20.0, "mc_cycles": 2000, "mc_eq_cycles": 2000}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="command", required=True)
    ls = sub.add_parser("list")
    ls.add_argument("--D", type=float)
    ls.add_argument("--B", type=float)
    ls.add_argument("--family", type=float, metavar="K", help="list the constant-K family K instead of the toys")
    sh = sub.add_parser("show")
    sh.add_argument("model")
    sv = sub.add_parser("save")
    sv.add_argument("model")
    sv.add_argument("out")
    sv.add_argument("--tail", default="ShiftedForce")
    ip = sub.add_parser("input")
    ip.add_argument("model")
    ip.add_argument("out")
    ip.add_argument("--method", default="md", choices=["md", "nvt-md", "mc"])
    ip.add_argument("--n", type=int)
    ip.add_argument("--rho", type=float, default=0.4)
    ip.add_argument("--temperature-K", type=float)
    ip.add_argument("--dt-fs", type=float)
    ip.add_argument("--nvt-ps", type=float)
    ip.add_argument("--nve-ps", type=float)
    ip.add_argument("--mc-cycles", type=int)
    ip.add_argument("--mc-eq-cycles", type=int)
    ip.add_argument("--tail", default="ShiftedForce", choices=["Truncated", "Shifted", "ShiftedForce"])
    ip.add_argument("--seed", type=int)
    ip.add_argument("--no-clusters", action="store_true")
    ip.add_argument("--transport", action="store_true")
    ip.add_argument("--stress", action="store_true")
    ip.add_argument("--restart")
    ip.add_argument("--pilot", action="store_true", help="a small, short run: " + json.dumps(PILOT))
    a = ap.parse_args(argv)
    if a.command == "list" and a.family is not None:
        print(f"{'model':18s} {'K (sigma^3)':>12s} {'dW (kT)':>8s} {'eps_b':>8s} {'w_b':>7s} {'r_top':>7s} {'W_1 (kT)':>8s}")
        for row in family_rows(a.family):
            print(f"{family_name(a.family, row['B']):18s} {row['K']:12.4g} {row['dW']:8.3f} {row['eps_b']:8.4f} "
                  f"{row['w_b']:7.4f} {row['r_top']:7.4f} {row['w1']:8.3f}")
    elif a.command == "list":
        print(f"{'model':18s} {'K (sigma^3)':>12s} {'dW (kT)':>8s} {'eps_b':>8s} {'w_b':>7s} {'r_top':>7s}")
        for row in rows():
            if (a.D is not None and row["D"] != a.D) or (a.B is not None and row["B"] != a.B):
                continue
            print(f"{toy_name(row['D'], row['B']):18s} {row['K_sigma3']:12.4g} {row['dW_kT']:8.3f} "
                  f"{row['eps_b']:8.4f} {row['w_b']:7.4f} {row['toy_r_top']:7.4f}")
    elif a.command == "show":
        print(describe(load(a.model)))
    elif a.command == "save":
        m = load(a.model)
        m["input_blocks"] = physical(m, a.tail)
        Path(a.out).write_text(json.dumps(m, indent=2) + "\n")
        print(f"wrote {a.out}")
    elif a.command == "input":
        m = load(a.model)
        size = PILOT if a.pilot else {"n": 256, "nvt_ps": 100.0, "nve_ps": 1000.0, "mc_cycles": 20000,
                                      "mc_eq_cycles": 10000}
        pick = lambda value, key: size[key] if value is None else value  # noqa: E731
        n = pick(a.n, "n")
        if a.method == "mc":
            d = mc_input(m, n, a.rho, pick(a.mc_cycles, "mc_cycles"), pick(a.mc_eq_cycles, "mc_eq_cycles"),
                         a.temperature_K, a.seed, tail=a.tail, clusters=not a.no_clusters)
        else:
            d = md_input(
                m, n, a.rho, a.temperature_K, a.dt_fs, pick(a.nvt_ps, "nvt_ps"), pick(a.nve_ps, "nve_ps"),
                a.tail, a.seed, not a.no_clusters, a.transport, a.stress, a.restart,
                ensemble="NVT" if a.method == "nvt-md" else "NVE",
            )
        if a.pilot:
            d["Description"] = "PILOT (a check, not a result): " + d["Description"]
        Path(a.out).write_text(json.dumps(d, indent=2) + "\n")
        print(f"wrote {a.out}")


if __name__ == "__main__":
    main()
