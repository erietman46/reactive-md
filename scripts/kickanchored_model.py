#!/usr/bin/env python3
"""KickAnchored models for `mc`: the controlled-barrier NO2 model and the
190 toy models of the controlled-barrier generator
(models/controlled_barrier/), converted to the input blocks of a run and
to ready inputs: NVT -> NVE molecular dynamics, NVT molecular dynamics,
or NVT Monte Carlo with AVBMC.

A model is given as one of

    no2                        the NO2 model (Table A1 knots, d = 0.05589 sigma, R_c = 0.86 sigma)
    toy:D=4,B=3                a toy model of the table (D = 1, 1.5, ... 10; B = 1, 2, ... 10;
    D=4,B=3                    d = 1e-4 sigma, R_c = 0.78 sigma)
    knots:FILE.csv[:d=..][:rc=..]
                               your own axis profile: 97 knots in the format of
                               models/controlled_barrier/NO2_Uaxis_knots.csv (knot, r, U,
                               dU_dr, d2U_dr2 at r = 0.15 + 0.01 k sigma, reduced units), its
                               anchor offset d and bond criterion R_c in sigma (default the
                               toy values); the input then carries AxisKnots
    path/to/model.json         a model file this script wrote (`save`)
    patchy:D=4,B=3             a PatchyLJ toy of models/patchy_lj (scripts/patchylj_model.py):
                               every function here takes it too, so the run generators
                               build the inputs of either potential

Units: sigma = 3.727 A, eps/k_B = 262.17 K and m = 46.0055 amu for every
model, so tau = sigma sqrt(m/eps) = 1712.2 fs. The toys are designed at
k_B T* = eps (262.17 K): their D and B are the PMF well depth and barrier
in k_B T* there. NO2 runs at 298.15 K by default (the temperature of the
reference ln K_p). The rods have half length l = 0.25 sigma (mechanics
only, no effect on the equilibrium). The bond criterion R < R_c is 0.86
sigma for NO2 and 0.78 sigma (the barrier top R_h) for the toys.

Commands:

    list   [--D 4] [--B 3]                       the toy table with its PMF observables
    show   MODEL                                  parameters, the on-axis extrema, tau
    save   MODEL OUT.json                         the model file (input blocks included)
    input  MODEL OUT.json [options]               a ready input of the model

`input` options: --method md (NVT -> NVE, default) | nvt-md (NVT MD
production) | mc (NVT Monte Carlo with AVBMC); --n 256, --rho 0.4 (rho* =
N sigma^3 / V), --temperature-K (default the model's), --dt-fs (default 1.0
for NO2, 0.5 for a toy; task 7 fixes it), --nvt-ps 100, --nve-ps 1000,
--mc-cycles 20000, --mc-eq-cycles 10000, --tail ShiftedForce, --seed,
--no-clusters, --transport (diffusion, VACF, viscosity, thermal
conductivity), --stress (the stress_tensor table), --restart FILE,
--pilot (N = 128, 10 ps NVT + 20 ps NVE or 2000 + 2000 MC cycles: a
check of a model and the costs before a production run).
"""

import argparse
import csv
import json
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import patchylj_model as plm  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
MODELS = ROOT / "models" / "controlled_barrier"
NO2_KNOTS = MODELS / "NO2_Uaxis_knots.csv"
TOY_TABLE = MODELS / "toy_models_D1-10_B1-10.csv"
TOY_OBSERVABLES = MODELS / "toy_observables.json"

SIGMA_A = 3.727
EPSILON_K = 262.17
MASS_AMU = 46.0055
HALF_LENGTH_SIGMA = 0.25
TW = 2.0 ** (1.0 / 6.0)
AMU, KB = 1.66053906660e-27, 1.380649e-23
R0, H, KNOTS = 0.15, 0.01, 97

NO2_ANCHOR_OFFSET = 0.05589
NO2_BOND_CUTOFF = 0.86
NO2_TEMPERATURE_K = 298.15
TOY_ANCHOR_OFFSET = 1e-4
TOY_BOND_CUTOFF = 0.78
TOY_DEPTHS = [1.0 + 0.5 * k for k in range(19)]
TOY_BARRIERS = [float(b) for b in range(1, 11)]


def tau_fs():
    return SIGMA_A * 1e-10 * math.sqrt(MASS_AMU * AMU / (EPSILON_K * KB)) * 1e15


# --- the axis profile (reduced units), for `show` and the start states ---


def core(knots):
    u0, d0, c0 = knots[0]
    p = -R0 * c0 / d0 - 1.0
    return u0, -R0 * d0 / p, p


def u_lj(r):
    x = r ** -6
    return 4.0 * (x * x - x)


def axis(knots, r):
    """U_axis(r) of the knots: the core, the quintic Hermite spline, LJ."""
    if r >= TW:
        return u_lj(r)
    if r < R0:
        e0, a, p = core(knots)
        return e0 + a * ((R0 / r) ** p - 1.0)
    i = min(int((r - R0) / H), KNOTS - 1)
    lo = R0 + H * i
    hi = R0 + H * (i + 1) if i + 1 < KNOTS else TW
    k1 = knots[i + 1] if i + 1 < KNOTS else (-1.0, 0.0, 72.0 * 2.0 ** (-1.0 / 3.0))
    (u0, d0, s0), (u1, d1, s1) = knots[i], k1
    w = hi - lo
    t = (r - lo) / w
    c = [u0, u0 + w * d0 / 5, u0 + 2 * w * d0 / 5 + w * w * s0 / 20,
         u1 - 2 * w * d1 / 5 + w * w * s1 / 20, u1 - w * d1 / 5, u1]
    b = [1, 5, 10, 10, 5, 1]
    return sum(b[j] * t ** j * (1 - t) ** (5 - j) * c[j] for j in range(6))


def extrema(knots):
    """The on-axis minimum and the maximum beyond it (reduced), by a scan
    and golden-section refinement."""
    rs = [R0 + 0.0005 * k for k in range(int((TW - R0) / 0.0005))]
    us = [axis(knots, r) for r in rs]
    k = min(range(len(us)), key=us.__getitem__)

    def refine(lo, hi, sign):
        g = (math.sqrt(5) - 1) / 2
        for _ in range(80):
            a, b = hi - g * (hi - lo), lo + g * (hi - lo)
            if sign * axis(knots, a) < sign * axis(knots, b):
                hi = b
            else:
                lo = a
        r = 0.5 * (lo + hi)
        return r, axis(knots, r)

    rmin = refine(rs[max(k - 1, 0)], rs[min(k + 1, len(rs) - 1)], 1)
    tail = range(k + 1, len(us) - 1)
    peaks = [j for j in tail if us[j] >= us[j - 1] and us[j] >= us[j + 1]]
    rmax = refine(rs[peaks[0] - 1], rs[peaks[0] + 1], -1) if peaks else None
    return rmin, rmax


# --- the models ---


def read_knot_csv(path):
    with open(path) as f:
        rows = list(csv.DictReader(f))
    if len(rows) != KNOTS:
        raise SystemExit(f"{path}: {KNOTS} knots needed, not {len(rows)}")
    knots = []
    for k, row in enumerate(rows):
        r = float(row["r"])
        if abs(r - (R0 + H * k)) > 1e-9:
            raise SystemExit(f"{path}: knot {k} at r = {r}, not {R0 + H * k:.2f}")
        knots.append((float(row["U"]), float(row["dU_dr"]), float(row["d2U_dr2"])))
    return knots


def toy_rows():
    with open(TOY_TABLE) as f:
        reader = csv.reader(f)
        next(reader)
        for row in reader:
            x = [float(v) for v in row]
            yield x[0], x[1], [tuple(x[5 + 3 * k: 8 + 3 * k]) for k in range(KNOTS)]


def toy_observables():
    data = json.loads(TOY_OBSERVABLES.read_text())
    return {(m["D"], m["B"]): m for m in data["models"]}


def toy_name(depth, barrier):
    return f"toy-D{depth:g}-B{barrier:g}"


def model_dict(name, kind, source, knots, d, rc, temperature, axis_model=None, observables=None, extra=None):
    e0, a, p = core(knots)
    if not (knots[0][1] < 0 and p > 0 and a > 0):
        raise SystemExit(f"{name}: the core needs U0' < 0 and p > 0, not U0' = {knots[0][1]}, p = {p}")
    if not 0 <= 2 * d < TW:
        raise SystemExit(f"{name}: need 0 <= 2d < 2^(1/6), not d = {d}")
    if d >= HALF_LENGTH_SIGMA:
        raise SystemExit(f"{name}: the anchor offset d = {d} must lie inside the rod (l = {HALF_LENGTH_SIGMA})")
    (r_min, u_min), top = extrema(knots)
    m = {
        "name": name,
        "kind": kind,
        "source": source,
        "axis_model": axis_model,
        "d_sigma": float(d),
        "bond_cutoff_sigma": float(rc),
        "half_length_sigma": HALF_LENGTH_SIGMA,
        "temperature_K": float(temperature),
        "T_star": float(temperature) / EPSILON_K,
        "axis_minimum": [r_min, u_min],
        "axis_maximum": list(top) if top else None,
        "core": [e0, a, p],
        "observables": observables or {},
    }
    if axis_model is None:
        m["knots"] = [list(k) for k in knots]
    m.update(extra or {})
    return m


def no2():
    return model_dict(
        "no2", "no2", "controlled-barrier NO2 model (Table A1 knots)", read_knot_csv(NO2_KNOTS),
        NO2_ANCHOR_OFFSET, NO2_BOND_CUTOFF, NO2_TEMPERATURE_K, "NO2",
        {"lnKp_298.15K_model": 1.881, "lnKp_298.15K_MC": 1.873},
    )


def toy(depth, barrier):
    for d, b, knots in toy_rows():
        if d == depth and b == barrier:
            obs = toy_observables().get((d, b), {})
            keep = ("K", "Kn", "Kh", "D_pmf", "B_pmf", "Rb_pmf", "Rh_pmf", "kw", "kh", "kr", "kth", "dimer", "trimer")
            return model_dict(
                toy_name(d, b), "toy", f"controlled-barrier toy table D = {d:g}, B = {b:g}", knots,
                TOY_ANCHOR_OFFSET, TOY_BOND_CUTOFF, EPSILON_K, f"D={d:g},B={b:g}",
                {k: obs[k] for k in keep if k in obs}, {"D": d, "B": b},
            )
    raise SystemExit(f"no toy model D = {depth}, B = {barrier}: D = 1, 1.5, ... 10 and B = 1, 2, ... 10")


def custom(spec):
    parts = spec.split(":")
    path, opts = parts[0], dict(p.split("=") for p in parts[1:])
    d = float(opts.get("d", TOY_ANCHOR_OFFSET))
    rc = float(opts.get("rc", TOY_BOND_CUTOFF))
    temperature = float(opts.get("T", EPSILON_K))
    return model_dict(Path(path).stem, "custom", f"axis knots {path}", read_knot_csv(path), d, rc, temperature)


def load(spec):
    spec = spec.strip()
    if plm.is_spec(spec):
        return plm.load(spec)
    if spec.lower() == "no2":
        return no2()
    if spec.startswith("knots:"):
        return custom(spec[6:])
    body = spec[4:] if spec.startswith("toy:") else spec
    if body.startswith("D="):
        want = dict(item.strip().split("=") for item in body.split(","))
        return toy(float(want["D"]), float(want["B"]))
    if spec.startswith("toy-D"):
        depth, barrier = spec[5:].split("-B")
        return toy(float(depth), float(barrier))
    if Path(spec).exists():
        return json.loads(Path(spec).read_text())
    raise SystemExit(f"unknown model {spec!r}: no2, toy:D=<D>,B=<B>, knots:FILE.csv or a model file")


def all_toys():
    return [toy(d, b) for d, b, _ in toy_rows()]


# --- the inputs ---


def is_patchy(model):
    """Whether `model` is a PatchyLJ model (scripts/patchylj_model.py)."""
    return model.get("kind") == "patchy"


def potential_name(model):
    """The pair potential of `model`: KickAnchored or PatchyLJ."""
    return "PatchyLJ" if is_patchy(model) else "KickAnchored"


def physical(model, tail="ShiftedForce", cutoff_sigma=2.5):
    """The ForceField and Sites blocks of an input in Angstrom and Kelvin."""
    if is_patchy(model):
        return plm.physical(model, tail, cutoff_sigma)
    ff = {"Potential": "KickAnchored", "Tail": tail}
    params = {"Sigma": SIGMA_A, "Epsilon": EPSILON_K, "Cutoff": round(cutoff_sigma * SIGMA_A, 9)}
    if model.get("axis_model"):
        ff["AxisModel"] = model["axis_model"]
    else:
        ff["AxisKnots"] = model["knots"]
        params["AnchorOffset"] = round(model["d_sigma"] * SIGMA_A, 12)
    ff["Parameters"] = params
    return {
        "ForceField": ff,
        "Sites": {"HalfLength": round(model["half_length_sigma"] * SIGMA_A, 9)},
        "Mass": MASS_AMU,
        "TemperatureK": round(model["temperature_K"], 6),
        "BondCutoffA": round(model["bond_cutoff_sigma"] * SIGMA_A, 6),
    }


def box_edge(n, rho):
    return round((n / rho) ** (1 / 3) * SIGMA_A, 6)


def default_dt(model):
    return 1.0 if model["kind"] == "no2" else 0.5  # a KickAnchored or PatchyLJ toy: 0.5


def component(model, n, tail, name="N"):
    p = physical(model, tail)
    return {"Name": name, "Mass": p["Mass"], "CreateNumberOfMolecules": n, "Sites": p["Sites"],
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
            f"{potential_name(model)} rods, model {model['name']} ({model['source']}): {n} molecules at rho* = {rho}, "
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
        "Description": f"{potential_name(model)} rods, model {model['name']} ({model['source']}): NVT Monte Carlo with AVBMC "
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
    if is_patchy(model):
        return plm.describe(model)
    p = physical(model)
    rmin, umin = model["axis_minimum"]
    top = model["axis_maximum"]
    e0, a, pw = model["core"]
    lines = [
        f"{model['name']}: {model['source']}",
        f"  AxisModel {model['axis_model'] or '(AxisKnots)'}; d = {model['d_sigma']:g} sigma, "
        f"R_c = {model['bond_cutoff_sigma']:g} sigma = {p['BondCutoffA']} A, l = {model['half_length_sigma']} sigma",
        f"  U_axis minimum {umin:.6g} eps at r = {rmin:.6g} sigma"
        + (f"; maximum {top[1]:.6g} eps at {top[0]:.6g} sigma" if top else "; no maximum beyond it"),
        f"  core: E0 = {e0:.6g}, A = {a:.6g}, p = {pw:.6g} (r < 0.15 sigma)",
        f"  T = {p['TemperatureK']} K (T* = {model['T_star']:.6g}), tau = {tau_fs():.2f} fs",
        "  ForceField: " + json.dumps({k: v for k, v in p["ForceField"].items() if k != "AxisKnots"}),
    ]
    if model["observables"]:
        lines.append("  observables: " + json.dumps(model["observables"]))
    return "\n".join(lines)


PILOT = {"n": 128, "nvt_ps": 10.0, "nve_ps": 20.0, "mc_cycles": 2000, "mc_eq_cycles": 2000}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="command", required=True)
    ls = sub.add_parser("list")
    ls.add_argument("--D", type=float)
    ls.add_argument("--B", type=float)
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
    if a.command == "list":
        obs = toy_observables()
        print(f"{'model':16s} {'K (sigma^3)':>12s} {'r_min':>7s} {'U_min':>9s} {'r_max':>7s} {'U_max':>8s}")
        for d, b, _ in toy_rows():
            if (a.D is not None and d != a.D) or (a.B is not None and b != a.B):
                continue
            m = obs[(d, b)]
            print(f"{toy_name(d, b):16s} {m['K']:12.4g} {m['Umin_r']:7.4f} {m['Umin_E']:9.3f} "
                  f"{m['Umax_r']:7.4f} {m['Umax_E']:8.3f}")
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
