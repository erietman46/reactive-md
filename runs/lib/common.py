"""Shared pieces of the generators of runs/: the models, the inputs, the
campaign directories and the cost estimates.

A generator (`runs/taskNN-*/make_inputs.py`) builds a `Campaign`: a
directory under RUNS_ROOT with one run directory per run (input.json and
any start file), `tasks.txt` (the run directories, one per line, for
submit.sh and run_local.sh), `jobs.json` (the estimated wall time of the
longest run) and `manifest.json` (what every run is: the model, the
state point, the parameters collect.py groups by).

The models come from scripts/kickanchored_model.py: `no2` or any record
of the toy model generator (`seed:T=1,D=4,B=4`, ...). Everything here
uses the standard library only.
"""

import argparse
import copy
import json
import math
import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
import kickanchored_model as km  # noqa: E402

SIGMA_A = km.SIGMA_A
EPSILON_K = km.EPSILON_K
MASS_AMU = km.MASS_AMU
#: Boltzmann's constant in amu A^2 fs^-2 K^-1.
KB_AMU = 1.380649e-23 / (1.66053906660e-27 * 1e-20 / 1e-30)


def tau_fs():
    """sigma sqrt(m / epsilon) in fs: 1712.2 fs for every model."""
    return km.tau_fs()


def runs_root():
    """RUNS_ROOT of config.sh, or ~/kickanchored-runs by hand."""
    return Path(os.environ.get("RUNS_ROOT", Path.home() / "kickanchored-runs"))


def load_model(spec):
    """A model of scripts/kickanchored_model.py (no2, seed:..., a file)."""
    return km.load(spec)


def is_no2(model):
    return model["name"] == "no2"


def production_dt(model):
    """The production time step in fs of config.sh (task 7 fixes it)."""
    if is_no2(model):
        return float(os.environ.get("NO2_TIME_STEP_FS", "1.0"))
    return float(os.environ.get("TOY_TIME_STEP_FS", "0.5"))


def temperature_k(model):
    """The temperature of the model: 300 K for NO2, T* epsilon for a toy."""
    return km.physical(model)["TemperatureK"]


def bond_cutoff_a(model):
    """The bond criterion R_c in Angstrom (0.73 sigma for NO2, R_h for a toy)."""
    return km.physical(model)["BondCutoffA"]


def box_edge(n, rho):
    """The cubic box edge in Angstrom of n molecules at rho* = n sigma^3 / V."""
    return km.box_edge(n, rho)


def cutoff_a(model, cutoff_sigma=2.5):
    return round(cutoff_sigma * SIGMA_A, 9)


def md_input(model, n, rho, dt, nvt_steps, nve_steps, temperature=None, seed=1,
             sample_every=None, clusters=False, tail="ShiftedForce", thermostat_fs=100.0):
    """An NVE run of `model` after `nvt_steps` SVR (NVT) steps of dt fs.

    The samples and averages every `sample_every` steps (default: every
    10 fs); the samplers are added by the caller. No trajectory.
    """
    d = km.md_input(model, n=n, rho=rho, temperature=temperature, dt_fs=dt, nvt_ps=1.0, nve_ps=1.0,
                    tail=tail, seed=seed, clusters=False)
    every = sample_every or max(1, round(10.0 / dt))
    d["NumberOfEquilibrationCycles"] = int(nvt_steps)
    d["NumberOfCycles"] = int(nve_steps)
    d["MolecularDynamics"]["EquilibrationThermostat"] = {"TimeConstant": thermostat_fs}
    d["Output"] = {
        "PrintFrequency": max(1, int(nve_steps) // 10),
        "EquilibrationSamples": {"Frequency": every},
        "ProductionSamples": {"Frequency": every},
    }
    d["Sampling"] = {"Averages": {"Frequency": every}}
    if nvt_steps == 0:
        del d["MolecularDynamics"]["EquilibrationThermostat"]
    if clusters:
        add_clusters(d, model, every)
    d["Description"] = (
        f"KickAnchored rods, model {model['name']}: {n} molecules at rho* = {rho}, T = {d['ExternalTemperature']} K; "
        f"{nvt_steps} SVR (NVT) steps, then {nve_steps} NVE steps of {dt} fs (dt* = {dt / tau_fs():.3g})"
    )
    return d


def add_clusters(d, model, every, lifetime=False, fraction=False, contacts=False, snapshots=0,
                 bond_cutoff=None, bins=200):
    c = {"Frequency": every, "BondCutoff": bond_cutoff or bond_cutoff_a(model), "BondLengthBins": bins,
         "MaxClusterSize": 5}
    if lifetime:
        c["Lifetime"] = True
    if fraction:
        c["FractionCorrelation"] = True
    if contacts:
        c["PatchContacts"] = True
        if snapshots:
            c["ClusterSnapshots"] = snapshots
    d["Sampling"]["Clusters"] = c
    return c


def mc_input(model, n, rho, cycles, eq_cycles, temperature=None, seed=1, sample_every=10,
             bonded_radius=None, avbmc=0.25, hybrid=None, tail="ShiftedForce"):
    """NVT Monte Carlo of `model`: translations, rotations, reorientations,
    AVBMC (weights `avbmc`, 0 for none) and optionally a HybridMC block
    (`hybrid`: a dict of the input, e.g. {"Probability": .., "TimeStep": .., "FixedSteps": 100})."""
    p = km.physical(model, tail)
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
    if hybrid:
        system["HybridMC"] = dict(hybrid)
    return {
        "SimulationType": "MonteCarlo",
        "Description": f"KickAnchored rods, model {model['name']}: NVT Monte Carlo of {n} molecules at rho* = {rho}, "
                       f"T = {temperature} K",
        "Ensemble": "NVT",
        "ExternalTemperature": temperature,
        "NumberOfCycles": int(cycles),
        "NumberOfEquilibrationCycles": int(eq_cycles),
        "RandomSeed": seed,
        "Output": {
            "PrintFrequency": max(1, int(cycles) // 10),
            "EquilibrationSamples": {"Frequency": sample_every},
            "ProductionSamples": {"Frequency": sample_every},
        },
        "Sampling": {"Averages": {"Frequency": sample_every}},
        "Systems": [system],
        "Components": [{
            "Name": "N", "Mass": p["Mass"], "CreateNumberOfMolecules": n,
            "Sites": p["Sites"], "ForceField": p["ForceField"],
        }],
    }


# Cost model: seconds per molecule and time step (MD) or per trial move
# (MC) on one core, measured on a 2.3 GHz Xeon (256 NO2 rods at rho* 0.4:
# 0.25 ms per step), times 2 for safety; denser boxes cost more per
# molecule. Only the time limits depend on it.
MD_SECONDS = 2.0e-6
MC_SECONDS = 4.0e-6


def md_hours(n, steps, rho=0.4):
    return n * steps * MD_SECONDS * max(1.0, rho / 0.4) / 3600.0


def mc_hours(n, cycles, rho=0.4, extra=1.0):
    return n * cycles * MC_SECONDS * max(1.0, rho / 0.4) * extra / 3600.0


class Campaign:
    """The run directories of one series under RUNS_ROOT/<name>."""

    def __init__(self, name, root=None, test=False):
        self.name = name
        self.dir = Path(root or runs_root()) / name
        self.test = test
        self.runs = {}
        self.hours = 0.0

    def add(self, run, inp, meta, hours, files=None):
        """Write run directory `run` with input.json and `files` (name ->
        text); `meta` goes to the manifest for collect.py."""
        d = self.dir / run
        d.mkdir(parents=True, exist_ok=True)
        (d / "input.json").write_text(json.dumps(inp, indent=2) + "\n")
        for name, text in (files or {}).items():
            (d / name).write_text(text)
        self.runs[run] = dict(meta)
        self.hours = max(self.hours, hours)

    def write(self, extra=None):
        self.dir.mkdir(parents=True, exist_ok=True)
        (self.dir / "tasks.txt").write_text("".join(f"{r}\n" for r in self.runs))
        (self.dir / "jobs.json").write_text(json.dumps({"hours": round(max(self.hours, 0.05), 3)}) + "\n")
        manifest = {"campaign": self.name, "test": self.test, "runs": self.runs}
        manifest.update(extra or {})
        (self.dir / "manifest.json").write_text(json.dumps(manifest, indent=1) + "\n")
        print(f"{self.dir}: {len(self.runs)} runs, the longest about {self.hours:.2f} core-hours")
        here = Path(__file__).resolve().parents[1]
        print(f"  submit:   {here}/submit.sh {self.dir}")
        print(f"  or local: {here}/run_local.sh <mc> <jobs> {self.dir}")


def parser(doc, models_default):
    """The common options of the generators."""
    ap = argparse.ArgumentParser(description=doc, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", help="the campaign parent directory (default RUNS_ROOT)")
    ap.add_argument("--models", nargs="+", default=models_default,
                    help=f"models of scripts/kickanchored_model.py (default: {' '.join(models_default)})")
    ap.add_argument("--replicas", type=int, default=None, help="independent replicas per point")
    ap.add_argument("--test", action="store_true",
                    help="every run a few hundred steps or cycles and small: a check of the inputs, numbers meaningless")
    return ap


def shrink(steps, test, minimum=200):
    """`steps`, or at most `minimum` of them for --test."""
    return min(int(steps), minimum) if test else int(steps)


def deep(d):
    return copy.deepcopy(d)


def model_meta(model):
    r = model["reduced"]
    return {"model": model["name"], "T_star": model["T_star"], "d": r["d"], "delta": r["delta"], "rb": r["rb"],
            "rh": r["rh"], "Eh": r["Eh"], "bond_cutoff_A": bond_cutoff_a(model),
            "observables": model.get("observables", {})}


def steps_for(ps, dt):
    return max(1, int(round(ps * 1000.0 / dt)))


def isclose(a, b):
    return math.isclose(a, b, rel_tol=1e-12)


# The equilibrated start states of the MD campaigns (tasks 11-13): NVT
# Monte Carlo with AVBMC brings the composition (the dimer fraction) to
# equilibrium far faster than MD from a random start, whose NO2 bonds
# form only over nanoseconds. The MD of a task restarts from the final
# state (`output.h5`, velocities drawn at the temperature), equilibrates
# with SVR (NVT) and then runs NVE.


def state_run(model, rho, n, seed):
    return f"{model['name']}/rho{rho:g}/n{n}/s{seed}"


def write_states(name, points, root=None, test=False, cycles=100_000, eq_cycles=100_000):
    """Campaign `name` of the Monte Carlo start states: `points` is a list
    of (model, rho, n, seed)."""
    camp = Campaign(name, root, test)
    for model, rho, n, seed in points:
        cyc, eq = shrink(cycles, test, 200), shrink(eq_cycles, test, 100)
        inp = mc_input(model, n, rho, cyc, eq, seed=1000 + seed, sample_every=10)
        add_clusters(inp, model, 10)
        inp["Description"] += " (the equilibrated start state of the MD of " + name.split("-")[0] + ")"
        camp.add(state_run(model, rho, n, seed), inp,
                 {**model_meta(model), "rho": rho, "n": n, "seed": seed, "method": "mc",
                  "temperature_K": temperature_k(model)},
                 mc_hours(n, cyc + eq, rho))
    camp.write()
    return camp


def state_file(name, model, rho, n, seed, root=None, test=False):
    """The output.h5 of a start state; exits when it is missing (not --test)."""
    path = Path(root or runs_root()) / name / state_run(model, rho, n, seed) / "output.h5"
    if not test and not path.exists():
        sys.exit(f"{path} is missing: run the states stage first ({name})")
    return str(path)
