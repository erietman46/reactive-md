"""The run protocol of the reactive-transport stages (2 and 3): the Monte
Carlo start state with the chemical bond criterion and the MD production
with every sampler of the validation (composition, kinetics, self and
mutual diffusion, VACF, viscosity, thermal conductivity with the dimer
current, trajectory frames).

Both stages call these functions, so the production measures exactly what
the validation checked.
"""

import json
import sys
from pathlib import Path

import common as c

#: Seconds per molecule and MD step of the dilute gas on one core (task 14:
#: 1.9e-7 measured at rho* = 0.005-0.02), times 1.3.
MD_SECONDS = 2.5e-7
#: The chemical bond criterion: a bond is a pair within BondCutoff whose
#: KickAnchored pair energy is below this (epsilon); the shelf contacts of
#: the low-barrier toys stay above -2.5 epsilon, the wells below -6.
BOND_ENERGY_EPS = -3.0


def bond_energy_k(eps):
    return round(eps * c.EPSILON_K, 4)


def point_name(model, p, n, seed, extra=""):
    """The run directory of a point: model/rho/n/T[extra]/seed."""
    return f"{model['name']}/rho{p['rho']:g}/n{n}/T{p['T_star']:g}{extra}/s{seed}"


def state_input(model, p, n, seed, cycles, test, bond_energy_eps=BOND_ENERGY_EPS, what="start state"):
    """NVT Monte Carlo with AVBMC (cycles equilibration + cycles
    production) and the chemical bond criterion; returns (input, meta,
    core-hours)."""
    t = round(p["T_star"] * c.EPSILON_K, 4)
    inp = c.mc_input(model, n, p["rho"], cycles, cycles, temperature=t, seed=1000 + seed, sample_every=10)
    cl = c.add_clusters(inp, model, 10)
    cl["BondEnergy"] = bond_energy_k(bond_energy_eps)
    inp["Description"] += f"; {what} (chemical bond criterion)"
    meta = {**c.model_meta(model), **p, "n": n, "seed": seed, "method": "mc", "temperature_K": t,
            "series": "states", "bond_energy_eps": bond_energy_eps}
    return inp, meta, c.mc_hours(n, 2 * cycles, p["rho"])


def production_input(model, p, n, seed, ns, dt, start, test=False, pilot=False, ensemble="NVE", sampling=True,
                     bond_energy_eps=BOND_ENERGY_EPS, vacf_ps=1000.0, frames=200, label="stage 2 validation",
                     equil_ps=200.0, check_start=True):
    """SVR (NVT) `equil_ps` (default 200) ps from the state `start` (output.h5), then `ns` ns of
    `ensemble` (NVT: SVR with tau = 1 ps) at dt fs; returns (input, meta,
    core-hours).

    With `sampling`: samples every ps; MSD (order-n) and clusters every
    10 fs (lifetimes, events, stable states, the dimer-fraction relaxation,
    stable-state diffusion, chemical bond criterion); the VACF every 50 fs
    out to `vacf_ps`; viscosity and thermal conductivity every 4 fs; `frames`
    trajectory frames. Without: only the samples (the time-step check).
    check_start=False for a start file the caller puts into the run
    directory itself (`start` relative to it).
    """
    temperature = round(p["T_star"] * c.EPSILON_K, 4)
    nvt = c.shrink(c.steps_for(equil_ps, dt), test, 200, pilot)
    steps = c.steps_for(ns * 1000.0, dt)
    nve = min(steps, 400) if test else (max(c.steps_for(ns * 100.0, dt), 1) if pilot else steps)
    sample = max(1, round(1000.0 / dt))  # samples every ps
    inp = c.md_input(model, n, p["rho"], dt, nvt, nve, temperature=temperature, seed=seed,
                     sample_every=sample if not test else 10, ensemble=ensemble, thermostat_fs=1000.0)
    if check_start and not test and not Path(start).exists():
        sys.exit(f"{start} is missing: run the states series first")
    inp["RestartFile"] = str(start)
    if sampling:
        every = max(1, round(10.0 / dt))   # 10 fs: clusters, MSD
        fine = max(1, round(4.0 / dt))     # 4 fs: the stress and heat currents
        vacf_every = max(1, round(50.0 / dt))
        s = inp["Sampling"]
        s["Diffusion"] = {"Frequency": every, "OrderNBlocks": 8, "OrderNBlockElements": 10}
        s["VelocityAutocorrelation"] = {"Frequency": vacf_every,
                                        "MaxLag": max(1, round(vacf_ps * 1000.0 / (vacf_every * dt))) if not test else 50,
                                        "OriginInterval": 100 if not test else 5}
        s["Viscosity"] = {"Frequency": fine, "OrderNBlocks": 8, "OrderNBlockElements": 10}
        s["ThermalConductivity"] = {"Frequency": fine, "OrderNBlocks": 8, "OrderNBlockElements": 10}
        cl = c.add_clusters(inp, model, every, lifetime=True, fraction=True)
        cl.update({"Diffusion": True, "Correlator": "OrderN", "OrderNBlocks": 8, "OrderNBlockElements": 10,
                   "BondEnergy": bond_energy_k(bond_energy_eps), "MaxClusterSize": 5})
        frames = frames if not test else 4
        inp["Output"]["Trajectory"] = {"Frequency": max(1, nve // frames), "File": "traject.xyz",
                                       "Unwrapped": False}
    inp["Description"] += f" ({label})"
    meta = {**c.model_meta(model), **p, "n": n, "seed": seed, "dt_fs": dt, "temperature_K": temperature,
            "ensemble": ensemble, "ns": nve * dt / 1e6, "bond_energy_eps": bond_energy_eps}
    return inp, meta, n * (nvt + nve) * MD_SECONDS / 3600.0


def refit(model, t_star, folder):
    """The toy `model` refitted to T* = t_star with its K and PMF barrier B
    kept (scripts/pair_integrals.py rescale): a knots CSV in `folder` (made
    once) and the model spec `knots:...`. Needs numpy."""
    import pair_integrals as pi
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    path = folder / f"{model['name']}-T{t_star:g}.csv"
    if not path.exists():
        _, knots, _, _, got = pi.rescale(f"toy:D={model['D']:g},B={model['B']:g}", t_star, "shifted-force",
                                         True, None, True)
        pi.write_knots(path, knots)
        (folder / f"{path.stem}.json").write_text(json.dumps(got, indent=1) + "\n")
    kelvin = t_star * c.EPSILON_K
    return f"knots:{path}:d={model['d_sigma']:g}:rc={model['bond_cutoff_sigma']:g}:T={kelvin:.4f}"
