"""The run protocol of the reactive-transport stages (2 and 3) of the
PatchyLJ monomers: the Monte Carlo start states and the molecular
dynamics with every sampler of the kinetics and transport validation.

Both stages call these functions, so the production measures exactly what
stage 2 validated.

The start states follow the stage 1 protocol
(runs/patchylj/stage1-equilibrium: NVT Monte Carlo with AVBMC within the
bond criterion R_c = r_bar, the PMF barrier top, the patch contacts and
trajectory frames), each replica with its own seed. Below r_bar = 0.84
sigma an unbonded pair sits on the Lennard-Jones wall (some 20 eps up), so
the distance criterion alone is the chemical bond. A molecular dynamics run restarts
from the final state of one (`output.h5`): an MC state holds no
velocities, so `mc` draws the centre and the angular velocities from the
Maxwell-Boltzmann distribution at T (docs/molecules.md, Restarts),
equilibrates with SVR and then runs NVE (or NVT).

Standard library only.
"""

import sys
from pathlib import Path

import common as c

#: Seconds per molecule and MD step on one core in the dilute gas with every
#: sampler of `production_input`: 1.0e-7 measured (N = 1024, rho* = 0.01, a
#: 2.3 GHz Xeon), times 2.5. Only the time limits and the cost estimates
#: depend on it; collect.py measures the real cost from the logs.
MD_SECONDS = 2.5e-7
#: Seconds per molecule and Monte Carlo cycle of the dilute gas (stage 1
#: dilute: 6e-7 measured, times 2).
MC_SECONDS = 1.2e-6
#: The integrator of the orientations of every MD run: the two mass points
#: held by LINCS (Task 2.2; docs/molecules.md). "Rotor" for the linear rotor.
INTEGRATOR = "Lincs"
#: The monomer of every MD run (decided 2026-12-16): the Lennard-Jones centre
#: on site A, the dummy site B = A + sigma n, both of mass m / 2, so the
#: centre of mass is A + (sigma / 2) n and I = m sigma^2 / 4
#: (docs/molecules.md). The Monte Carlo keeps "Monomer": {} (the equilibrium
#: does not depend on it).
MONOMER = {"Sites": "CoreAndDummy"}


def md_hours(n, steps):
    return n * steps * MD_SECONDS / 3600.0


def mc_hours(n, cycles):
    return n * cycles * MC_SECONDS / 3600.0


def spec(model):
    """The spec of a model: its name (patchy-K5-DW7, patchy-W3-DW7) loads it."""
    return model.get("spec") or model["name"]


def point_name(model, rho, n, t_star, seed, extra=""):
    """The run directory of a point: model/rho/n/T[extra]/seed (stage 1's layout)."""
    return f"{model['name']}/rho{rho:g}/n{n}/T{t_star:g}{extra}/s{seed}"


def meta_of(model, rho, n, t_star, seed, **extra):
    return {**c.model_meta(model), "spec": spec(model), "rho": rho, "n": n, "T_star": t_star, "seed": seed, "temperature_K": round(t_star * c.EPSILON_K, 4),
            **extra}


#: The random seed of a start state is STATE_SEED + replica: stage 1 used 1000 +
#: replica, so these states are independent of every stage 1 run.
STATE_SEED = 2000


def state_input(model, rho, n, t_star, seed, eq_cycles, cycles, test=False, frames=100, what="stage 2 start state",
                pilot=False):
    """The stage 1 Monte Carlo (AVBMC, the bond criterion, patch contacts,
    `frames` trajectory frames) with seed STATE_SEED + seed; returns (input,
    meta, core-hours)."""
    kelvin = round(t_star * c.EPSILON_K, 4)
    cyc = c.shrink(cycles, test, 400, pilot)
    eq = c.shrink(eq_cycles, test, 200, pilot)
    every = 10 if not test else 5
    inp = c.mc_input(model, n, rho, cyc, eq, temperature=kelvin, seed=STATE_SEED + seed, sample_every=every)
    cl = c.add_clusters(inp, model, every, contacts=True)
    cl["MaxClusterSize"] = 6
    frames = max(2, min(frames, cyc // every))
    inp["Output"]["Trajectory"] = {"Frequency": max(1, cyc // frames), "File": "traject.xyz", "Unwrapped": False}
    inp["Description"] += f"; {what} (the stage 1 protocol)"
    meta = meta_of(model, rho, n, t_star, seed, method="mc", cycles=cyc, eq_cycles=eq)
    return inp, meta, mc_hours(n, cyc + eq)


#: The sampling of the production (fs): clusters and the MSD every 10 fs (the
#: bond vibrates with a period of 200-245 fs; the recrossings last ~100 fs);
#: the stress and the heat current every 4 fs (their collisional parts last
#: some 100 fs); the VACF every 50 fs; the samples (energy, pressure,
#: temperatures) every ps.
SAMPLING_FS = {"clusters": 10.0, "msd": 10.0, "currents": 4.0, "vacf": 50.0, "samples": 1000.0}


def production_input(model, rho, n, t_star, seed, ns, dt, start=None, test=False, ensemble="NVE",
                     vacf_ps=1000.0, frames=200, label="stage 2",
                     equil_ps=250.0, thermostat_fs=1000.0, dimer_cutoff=None, monomer_cutoff=None,
                     check_start=True, sampling=True, integrator=INTEGRATOR, transport=True):
    """SVR (NVT) `equil_ps` from the state `start` (an output.h5 or XYZ, None
    for a fresh random start), then `ns` ns of `ensemble` (NVT: SVR with
    `thermostat_fs` throughout) at dt fs; returns (input, meta, core-hours).
    The thermostat acts on the translation and the rotations apart
    (`SeparateRotation`); `integrator` turns the orientations (Lincs: two
    mass points, Rotor) of the core-and-dummy monomers (`MONOMER`).

    With `sampling`: the clusters by the bond criterion with the
    lifetimes, the committed events, the waiting times, the dimer-fraction
    relaxation and the state-gated diffusion; the self-diffusion (MSD,
    order-n) and the VACF out to `vacf_ps`; the shear and bulk viscosity
    and the thermal conductivity with the dimer current (order-n Helfand
    moments; not without `transport`); `frames` trajectory frames. The
    stable states of the events: `dimer_cutoff` and `monomer_cutoff`
    (Angstrom, `stable_cutoffs`; default: the bond criterion R_c and 1.2
    R_c, docs/cluster-sampling.md).
    """
    kelvin = round(t_star * c.EPSILON_K, 4)
    nvt = c.shrink(c.steps_for(equil_ps, dt), test, 200)
    steps = c.steps_for(ns * 1000.0, dt)
    prod = min(steps, 400) if test else steps
    sample = max(1, round(SAMPLING_FS["samples"] / dt)) if not test else 10
    inp = c.md_input(model, n, rho, dt, nvt, prod, temperature=kelvin, seed=seed, sample_every=sample,
                     ensemble=ensemble, thermostat_fs=thermostat_fs)
    # The rotations exchange energy with the translation only in the rare
    # encounters of facing patches (a few in a thousand collisions in the
    # dilute gas): one thermostat for each, or their split stays as drawn.
    md = inp["MolecularDynamics"]
    for comp in inp["Components"]:
        comp["Monomer"] = dict(MONOMER)
    if integrator != "Rotor":
        md["Integrator"] = integrator
    for key in ("Thermostat", "EquilibrationThermostat"):
        if key in md:
            md[key]["SeparateRotation"] = True
    # NVE starts at the target temperature, not at the thermostat's last
    # draw (2 % of T at N = 1024, and K changes ~9 % per 1 % of T).
    if ensemble == "NVE" and nvt > 0:
        md["RescaleAtProduction"] = True
    if start is not None:
        if check_start and not test and not Path(start).exists():
            sys.exit(f"{start} is missing: run the states series first")
        inp["RestartFile"] = str(start)
    if sampling:
        every = max(1, round(SAMPLING_FS["clusters"] / dt))
        s = inp["Sampling"]
        if transport:
            add_transport(s, dt, test, vacf_ps)
        cl = c.add_clusters(inp, model, every, lifetime=True, fraction=True)
        cl.update({"Diffusion": True, "Correlator": "OrderN", "OrderNBlocks": 8, "OrderNBlockElements": 10,
                   "MaxClusterSize": 5})
        if dimer_cutoff:
            cl["DimerCutoff"] = round(dimer_cutoff, 6)
        if monomer_cutoff:
            cl["MonomerCutoff"] = round(monomer_cutoff, 6)
        frames = frames if not test else 4
        inp["Output"]["Trajectory"] = {"Frequency": max(1, prod // frames), "File": "traject.xyz",
                                       "Unwrapped": False}
    inp["Description"] += f" ({label})"
    meta = meta_of(model, rho, n, t_star, seed, method="md", dt_fs=dt, ensemble=ensemble, ns=prod * dt / 1e6,
                   equil_ps=nvt * dt / 1e3, integrator=integrator, sites=MONOMER["Sites"],
                   start=str(start) if start is not None else "random")
    return inp, meta, md_hours(n, nvt + prod)


def add_transport(s, dt, test=False, vacf_ps=1000.0):
    """The self-diffusion (MSD, order-n), the VACF out to `vacf_ps`, the
    shear and bulk viscosity and the thermal conductivity with the dimer
    current (order-n Helfand moments)."""
    fine = max(1, round(SAMPLING_FS["currents"] / dt))
    vacf_every = max(1, round(SAMPLING_FS["vacf"] / dt))
    s["Diffusion"] = {"Frequency": max(1, round(SAMPLING_FS["msd"] / dt)), "OrderNBlocks": 8,
                      "OrderNBlockElements": 10}
    s["VelocityAutocorrelation"] = {
        "Frequency": vacf_every,
        "MaxLag": max(2, round(vacf_ps * 1000.0 / (vacf_every * dt))) if not test else 20,
        "OriginInterval": 20 if not test else 5}
    s["Viscosity"] = {"Frequency": fine, "OrderNBlocks": 8, "OrderNBlockElements": 10}
    s["ThermalConductivity"] = {"Frequency": fine, "OrderNBlocks": 8, "OrderNBlockElements": 10}


def stable_cutoffs(model, rise_kt=1.0):
    """The stable states of the committed events (Angstrom): a dimer deep in
    the bonded well, R below the outer edge of the well `rise_kt` above its
    minimum w_1 (0.635 sigma for every member of the K5 family, well
    inside the barrier top r_bar = 0.836 ... 0.839 sigma), and a monomer
    with no neighbour within r_0 = 2^(1/6) sigma, where the bond energy
    ends (the PMF is the core beyond it). A bond that stretches over the
    barrier top and falls back before reaching r_0 is a recrossing, no
    event; one that crosses r_bar inwards and leaves again before reaching
    the well is no association either."""
    import numpy as np
    import patchylj_model as plm
    p, tail = model["patch"], plm.model_tail(model)
    ob = model["observables"]
    r = np.linspace(ob["r1"], ob["r_bar"], 4001)
    w = plm.pmf(r, p, model["T_star"], tail) / model["T_star"]
    edge = float(r[np.argmax(w > ob["w1_kT"] + rise_kt)])
    return round(edge * c.SIGMA_A, 6), round(plm.TW * c.SIGMA_A, 6)
