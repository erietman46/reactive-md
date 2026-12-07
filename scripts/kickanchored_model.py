#!/usr/bin/env python3
"""KickAnchored models for `mc`: the NO2 baseline and the toy models of the
toy model generator (`KickAnchored_KickQuintic_toy_model_generator_*.html`),
converted to the input blocks of a run and to a ready NVT -> NVE input.

A model is given as one of

    no2                         the NO2 baseline of the model description
    seed:T=1,D=4,B=4            a record of models/generator/seeds.json (the generator's
                                database: T = k_BT/eps it was fitted at, D and B its targets)
    seed:7                      record number 7 of that database (see `list`)
    path/to/model.json          a model exported by the generator ("Export model" button),
                                or a model file this script wrote (`save`)
    path/to/db.csv[:row]        the generator's database export ("Export database"), a row

The generator works in reduced units (eps = sigma = 1, k_BT = T eps); a toy
keeps the NO2 sigma = 3.727 A, eps/k_B = 262.17 K and m = 46.0055 amu, so
tau = sigma sqrt(m/eps) = 1712.2 fs is the same for every model, and
runs at T = T* eps/k_B. The rods have half length l = 0.25 sigma for every
model (mechanics only, no effect on the equilibrium). The bond criterion
R < Rc is the barrier top of the generator's PMF (R_h of the record, the
"bond_cutoff" of an export) and 0.73 sigma for NO2.

Commands:

    list   [--T 1] [--D 4] [--recommended]       the database records
    show   MODEL                                  reduced and physical parameters, tau
    save   MODEL OUT.json                         the model file (input blocks included)
    input  MODEL OUT.json [options]               an NVT-equilibrated NVE run of the model

`input` options: --n 256, --rho 0.4 (rho* = N sigma^3 / V), --temperature-K
(default T* eps), --dt-fs (default: NO2 1.0, toy 0.5; task 7 fixes it),
--nvt-ps 100, --nve-ps 1000, --tail ShiftedForce, --seed, --clusters
(the clusters sampler with lifetimes and the dimer-fraction correlation),
--transport (diffusion, VACF, viscosity, thermal conductivity), --stress
(the stress_tensor table, every 10 steps), --restart FILE.
"""

import argparse
import csv
import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SEEDS = ROOT / "models" / "generator" / "seeds.json"

SIGMA_A = 3.727
EPSILON_K = 262.17
MASS_AMU = 46.0055
HALF_LENGTH_SIGMA = 0.25
TW = 2.0 ** (1.0 / 6.0)
AMU, KB = 1.66053906660e-27, 1.380649e-23

NO2_REDUCED = {"d": 0.02858, "delta": 28.1808, "rb": 0.64486, "rh": 0.74486, "Eh": -0.7434}
# The NO2 runs of the roadmap sit at 300 K; the toys at the T* they were fitted at.
NO2_TEMPERATURE_K = 300.0
NO2_BOND_CUTOFF_SIGMA = 0.73


def tau_fs():
    return SIGMA_A * 1e-10 * math.sqrt(MASS_AMU * AMU / (EPSILON_K * KB)) * 1e15


KAPPA_F = 4.0 * (156.0 * TW ** -14 - 42.0 * TW ** -8) / (4.0 * TW * TW)


def eh_min(delta, rb, rh):
    """The KickQuintic bound of the generator (KA.ehMin)."""
    l1, l2 = rh * rh - rb * rb, TW * TW - rh * rh

    def bound(eh):
        kb = 10 * abs(eh + delta) / l1 ** 2
        kh = min(4 / 9 * KAPPA_F, kb)
        q0, q2 = kh * l2 * l2, KAPPA_F * l2 * l2
        return (0.75 * (q0 + q2) - math.sqrt(q0 * q2)) / 15 - 1

    e = bound(0.0)
    if 10 * abs(e + delta) / l1 ** 2 >= 4 / 9 * KAPPA_F:
        return e
    lo, hi = -1.0, 50.0
    for _ in range(200):
        m = 0.5 * (lo + hi)
        if m - bound(m) > 0:
            hi = m
        else:
            lo = m
    return hi


def check(reduced, name):
    d, delta, rb, rh, eh = (reduced[k] for k in ("d", "delta", "rb", "rh", "Eh"))
    problems = []
    if not (0 < rb < rh < TW):
        problems.append(f"need 0 < r_b < r_h < 2^(1/6), not {rb}, {rh}")
    if not (0 < 2 * d < TW):
        problems.append(f"need 0 < 2d < 2^(1/6), not d = {d}")
    if delta <= 0:
        problems.append(f"delta must be positive, not {delta}")
    if not problems and eh <= eh_min(delta, rb, rh):
        problems.append(f"E_h = {eh} must exceed E_h^min = {eh_min(delta, rb, rh)}")
    if d >= HALF_LENGTH_SIGMA:
        problems.append(f"the anchor offset d = {d} must lie inside the rod (l = {HALF_LENGTH_SIGMA})")
    if problems:
        raise SystemExit(f"{name}: " + "; ".join(problems))


def model_from(reduced, name, source, t_star, bond_cutoff_sigma, observables=None):
    check(reduced, name)
    return {
        "name": name,
        "source": source,
        "reduced": {k: float(reduced[k]) for k in ("d", "delta", "rb", "rh", "Eh")},
        "T_star": float(t_star),
        "bond_cutoff_sigma": float(bond_cutoff_sigma),
        "half_length_sigma": HALF_LENGTH_SIGMA,
        "observables": observables or {},
    }


def no2():
    return model_from(
        NO2_REDUCED,
        "no2",
        "NO2 baseline (KickAnchored KickQuintic double well, Table 1)",
        NO2_TEMPERATURE_K / EPSILON_K,
        NO2_BOND_CUTOFF_SIGMA,
        {"Kp_fit": "NIST-JANAF 250-500 K", "R_b_A_298K": 2.4136},
    )


def seed_name(r):
    return f"toy-T{r['T']:g}-D{r['D_target']:g}-B{r['B_target']:g}" + ("-rec" if r.get("recommended") else "")


def from_record(r, source):
    obs = {k: r[k] for k in ("D", "B", "R_b", "R_h", "K_n", "K_08", "wallH", "nMax") if k in r and r[k] != ""}
    reduced = {k: float(r[k]) for k in ("d", "delta", "rb", "rh", "Eh")}
    return model_from(reduced, seed_name(r), source, float(r["T"]), float(r["R_h"]), obs)


def records():
    return json.loads(SEEDS.read_text())["records"]


def from_seed(spec):
    recs = records()
    if spec.isdigit():
        k = int(spec)
        return from_record(recs[k], f"models/generator/seeds.json record {k}")
    want = dict(item.split("=") for item in spec.split(","))
    keys = {"T": "T", "D": "D_target", "B": "B_target"}
    hits = [
        (k, r)
        for k, r in enumerate(recs)
        if all(abs(float(r[keys[a]]) - float(v)) < 1e-9 for a, v in want.items() if a in keys)
        and ("rec" not in want or bool(r.get("recommended")) == (want["rec"] in ("1", "true", "yes")))
    ]
    if not hits:
        raise SystemExit(f"no record of {SEEDS} with {spec} (see `list`)")
    if len(hits) > 1:
        # The recommended formulation first, as in the generator.
        hits.sort(key=lambda kr: not kr[1].get("recommended"))
        print(f"note: {len(hits)} records match {spec}; taking record {hits[0][0]}", file=sys.stderr)
    k, r = hits[0]
    return from_record(r, f"models/generator/seeds.json record {k}")


def from_export(path):
    data = json.loads(Path(path).read_text())
    if "reduced" in data and "T_star" in data:  # a file of `save`
        check(data["reduced"], data["name"])
        return data
    ua = data["U_axis"]
    reduced = {"d": data["anchor_offset_d"], "delta": ua["delta"], "rb": ua["rb"], "rh": ua["rh"], "Eh": ua["Eh"]}
    obs = data.get("observables", {})
    cutoff = data.get("bond_cutoff") or obs.get("R_h")
    name = Path(path).stem
    t_star = data.get("fitted_at_kBT", data.get("measured_at_kBT"))
    return model_from(reduced, name, f"generator export {Path(path).name} ({data.get('source', '')})", t_star, cutoff, obs)


def from_csv(spec):
    path, _, row = spec.partition(":")
    rows = list(csv.DictReader(open(path)))
    r = rows[int(row or 0)]
    r = {k: (v if v == "" else (float(v) if k not in ("source",) and v not in ("true", "false") else v)) for k, v in r.items()}
    r["recommended"] = r.get("recommended") == "true"
    return from_record(r, f"generator database {Path(path).name} row {row or 0}")


def load(spec):
    if spec == "no2":
        return no2()
    if spec.startswith("seed:"):
        return from_seed(spec[5:])
    path = spec.split(":")[0]
    if path.endswith(".csv"):
        return from_csv(spec)
    if Path(spec).exists():
        return from_export(spec)
    raise SystemExit(f"unknown model {spec!r}: no2, seed:T=..,D=..,B=.., seed:<n>, a .json or a .csv")


def physical(model, tail="ShiftedForce", cutoff_sigma=2.5):
    """The ForceField and Sites blocks of an input in Angstrom and Kelvin."""
    r = model["reduced"]
    return {
        "ForceField": {
            "Potential": "KickAnchored",
            "Tail": tail,
            "Parameters": {
                "Sigma": SIGMA_A,
                "Epsilon": EPSILON_K,
                "AnchorOffset": round(r["d"] * SIGMA_A, 12),
                "BondDepth": round(r["delta"] * EPSILON_K, 9),
                "BondLength": round(r["rb"] * SIGMA_A, 12),
                "BarrierLength": round(r["rh"] * SIGMA_A, 12),
                "BarrierEnergy": round(r["Eh"] * EPSILON_K, 9),
                "Cutoff": round(cutoff_sigma * SIGMA_A, 9),
            },
        },
        "Sites": {"HalfLength": round(model["half_length_sigma"] * SIGMA_A, 9)},
        "Mass": MASS_AMU,
        "TemperatureK": round(model["T_star"] * EPSILON_K, 6),
        "BondCutoffA": round(model["bond_cutoff_sigma"] * SIGMA_A, 6),
    }


def box_edge(n, rho):
    return round((n / rho) ** (1 / 3) * SIGMA_A, 6)


def md_input(model, n=256, rho=0.4, temperature=None, dt_fs=None, nvt_ps=100.0, nve_ps=1000.0,
             tail="ShiftedForce", seed=None, clusters=True, transport=False, stress=False,
             restart=None, name="N"):
    """An NVE run of `model` after an SVR (NVT) equilibration."""
    p = physical(model, tail)
    temperature = p["TemperatureK"] if temperature is None else temperature
    dt = dt_fs or (1.0 if model["name"] == "no2" else 0.5)
    nvt, nve = max(1, round(nvt_ps * 1000 / dt)), max(1, round(nve_ps * 1000 / dt))
    sample = max(1, round(10.0 / dt))  # every 10 fs
    d = {
        "SimulationType": "MolecularDynamics",
        "Description": (
            f"KickAnchored rods, model {model['name']} ({model['source']}): {n} molecules at rho* = {rho}, "
            f"T = {temperature} K; {nvt_ps} ps of SVR (NVT) equilibration, then {nve_ps} ps of NVE, dt = {dt} fs "
            f"(dt* = {dt / tau_fs():.3g})"
        ),
        "Ensemble": "NVE",
        "ExternalTemperature": temperature,
        "NumberOfEquilibrationCycles": nvt,
        "NumberOfCycles": nve,
        "MolecularDynamics": {"TimeStep": dt, "EquilibrationThermostat": {"TimeConstant": 100.0}},
        "Output": {
            "PrintFrequency": max(1, nve // 20),
            "EquilibrationSamples": {"Frequency": sample},
            "ProductionSamples": {"Frequency": sample},
        },
        "Sampling": {"Averages": {"Frequency": sample}},
        "Systems": [{"BoxLengths": [box_edge(n, rho)] * 3}],
        "Components": [
            {
                "Name": name,
                "Mass": p["Mass"],
                "CreateNumberOfMolecules": n,
                "Sites": p["Sites"],
                "ForceField": p["ForceField"],
            }
        ],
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
        every = max(1, round(2.0 / dt))  # every 2 fs
        d["Sampling"].update(
            Diffusion={"Frequency": sample, "OrderNBlocks": 5, "OrderNBlockElements": 10},
            VelocityAutocorrelation={"Frequency": every, "MaxLag": 5000, "OriginInterval": 50},
            Viscosity={"Frequency": every, "OrderNBlocks": 5, "OrderNBlockElements": 10},
            ThermalConductivity={"Frequency": every, "OrderNBlocks": 5, "OrderNBlockElements": 10},
        )
    if stress:
        d["Sampling"]["StressTensor"] = {"Frequency": max(1, round(10.0 / dt))}
    return d


def describe(model):
    p = physical(model)
    r = model["reduced"]
    lines = [
        f"{model['name']}: {model['source']}",
        f"  reduced: d = {r['d']:.6g}, delta = {r['delta']:.6g}, r_b = {r['rb']:.6g}, r_h = {r['rh']:.6g}, "
        f"E_h = {r['Eh']:.6g} (E_h^min = {eh_min(r['delta'], r['rb'], r['rh']):.6g})",
        f"  T* = {model['T_star']:g} (T = {p['TemperatureK']} K), Rc = {model['bond_cutoff_sigma']:.4g} sigma "
        f"= {p['BondCutoffA']} A, l = {model['half_length_sigma']} sigma",
        f"  tau = {tau_fs():.2f} fs",
        "  ForceField: " + json.dumps(p["ForceField"]["Parameters"]),
    ]
    if model["observables"]:
        lines.append("  generator observables: " + json.dumps(model["observables"]))
    return "\n".join(lines)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="command", required=True)
    ls = sub.add_parser("list")
    ls.add_argument("--T", type=float)
    ls.add_argument("--D", type=float)
    ls.add_argument("--recommended", action="store_true")
    sh = sub.add_parser("show")
    sh.add_argument("model")
    sv = sub.add_parser("save")
    sv.add_argument("model")
    sv.add_argument("out")
    sv.add_argument("--tail", default="ShiftedForce")
    ip = sub.add_parser("input")
    ip.add_argument("model")
    ip.add_argument("out")
    ip.add_argument("--n", type=int, default=256)
    ip.add_argument("--rho", type=float, default=0.4)
    ip.add_argument("--temperature-K", type=float)
    ip.add_argument("--dt-fs", type=float)
    ip.add_argument("--nvt-ps", type=float, default=100.0)
    ip.add_argument("--nve-ps", type=float, default=1000.0)
    ip.add_argument("--tail", default="ShiftedForce", choices=["Truncated", "Shifted", "ShiftedForce"])
    ip.add_argument("--seed", type=int)
    ip.add_argument("--no-clusters", action="store_true")
    ip.add_argument("--transport", action="store_true")
    ip.add_argument("--stress", action="store_true")
    ip.add_argument("--restart")
    a = ap.parse_args(argv)
    if a.command == "list":
        for k, r in enumerate(records()):
            if a.T is not None and abs(r["T"] - a.T) > 1e-9:
                continue
            if a.D is not None and abs(r["D_target"] - a.D) > 1e-9:
                continue
            if a.recommended and not r.get("recommended"):
                continue
            print(
                f"{k:4d}  T*={r['T']:<5g} D={r['D_target']:<3g} B={r['B_target']:<5g} "
                f"{'rec ' if r.get('recommended') else '    '} d={r['d']:.3e} delta={r['delta']:.3f} "
                f"R_b={r['R_b']:.3f} R_h={r['R_h']:.3f} K_n={r['K_n']:.3g}"
            )
    elif a.command == "show":
        print(describe(load(a.model)))
    elif a.command == "save":
        m = load(a.model)
        m["input_blocks"] = physical(m, a.tail)
        Path(a.out).write_text(json.dumps(m, indent=2) + "\n")
        print(f"wrote {a.out}")
    elif a.command == "input":
        m = load(a.model)
        d = md_input(
            m, a.n, a.rho, a.temperature_K, a.dt_fs, a.nvt_ps, a.nve_ps, a.tail, a.seed,
            not a.no_clusters, a.transport, a.stress, a.restart,
        )
        Path(a.out).write_text(json.dumps(d, indent=2) + "\n")
        print(f"wrote {a.out}")


if __name__ == "__main__":
    main()
