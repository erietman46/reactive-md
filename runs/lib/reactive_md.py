"""The run protocol of the reactive-transport stages (2 and 3) of the
PatchyLJ monomers: the Monte Carlo start states and the molecular
dynamics with every sampler of the kinetics and transport validation.

Both stages call these functions, so the production measures exactly what
stage 2 validated.

The start states follow the stage 1 protocol (runs/patchylj/stage1-
screening: NVT Monte Carlo with AVBMC within R_c = r_top, the chemical
bond criterion R < R_c and U < -3 eps, the patch contacts and trajectory
frames), each replica with its own seed. A molecular dynamics run restarts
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
#: The chemical bond criterion: a pair within R_c = r_top whose PatchyLJ pair
#: energy lies below this (epsilon). Stage 1 used the same.
BOND_ENERGY_EPS = -3.0


def bond_energy_k(eps):
    return round(eps * c.EPSILON_K, 4)


def md_hours(n, steps):
    return n * steps * MD_SECONDS / 3600.0


def mc_hours(n, cycles):
    return n * cycles * MC_SECONDS / 3600.0


def spec(model):
    """The spec of a family member (patchy:K=5,B=..) or a toy."""
    if model.get("family"):
        return f"patchy:K={model['K_target']:g},B={model['B']:g}"
    return model.get("spec") or f"patchy:D={model['D']:g},B={model['B']:g}"


def point_name(model, rho, n, t_star, seed, extra=""):
    """The run directory of a point: model/rho/n/T[extra]/seed (stage 1's layout)."""
    return f"{model['name']}/rho{rho:g}/n{n}/T{t_star:g}{extra}/s{seed}"


def meta_of(model, rho, n, t_star, seed, **extra):
    return {**c.model_meta(model), "spec": spec(model), "family": model.get("family"), "B": model.get("B"),
            "rho": rho, "n": n, "T_star": t_star, "seed": seed, "temperature_K": round(t_star * c.EPSILON_K, 4),
            **extra}


#: The random seed of a start state is STATE_SEED + replica: stage 1 used 1000 +
#: replica, so these states are independent of every stage 1 run.
STATE_SEED = 2000


def state_input(model, rho, n, t_star, seed, eq_cycles, cycles, test=False, bond_energy_eps=BOND_ENERGY_EPS,
                frames=100, what="stage 2 start state"):
    """The stage 1 Monte Carlo (AVBMC, chemical criterion, patch contacts,
    `frames` trajectory frames) with seed STATE_SEED + seed; returns (input,
    meta, core-hours)."""
    kelvin = round(t_star * c.EPSILON_K, 4)
    cyc = c.shrink(cycles, test, 400)
    eq = c.shrink(eq_cycles, test, 200)
    every = 10 if not test else 5
    inp = c.mc_input(model, n, rho, cyc, eq, temperature=kelvin, seed=STATE_SEED + seed, sample_every=every)
    cl = c.add_clusters(inp, model, every, contacts=True)
    cl["MaxClusterSize"] = 6
    cl["BondEnergy"] = bond_energy_k(bond_energy_eps)
    frames = max(2, min(frames, cyc // every))
    inp["Output"]["Trajectory"] = {"Frequency": max(1, cyc // frames), "File": "traject.xyz", "Unwrapped": False}
    inp["Description"] += f"; {what} (the stage 1 protocol, chemical bond criterion U < {bond_energy_eps:g} eps)"
    meta = meta_of(model, rho, n, t_star, seed, method="mc", cycles=cyc, eq_cycles=eq,
                   bond_energy_eps=bond_energy_eps, criterion="chemical")
    return inp, meta, mc_hours(n, cyc + eq)


#: The sampling of the production (fs): clusters and the MSD every 10 fs (the
#: bond vibrates with a period of 200-245 fs; the recrossings last ~100 fs);
#: the stress and the heat current every 4 fs (their collisional parts last
#: some 100 fs); the VACF every 50 fs; the samples (energy, pressure,
#: temperatures) every ps.
SAMPLING_FS = {"clusters": 10.0, "msd": 10.0, "currents": 4.0, "vacf": 50.0, "samples": 1000.0}


def production_input(model, rho, n, t_star, seed, ns, dt, start=None, test=False, ensemble="NVE",
                     bond_energy_eps=BOND_ENERGY_EPS, vacf_ps=1000.0, frames=200, label="stage 2",
                     equil_ps=250.0, thermostat_fs=1000.0, dimer_cutoff=None, monomer_cutoff=None,
                     check_start=True, sampling=True):
    """SVR (NVT) `equil_ps` from the state `start` (an output.h5 or XYZ, None
    for a fresh random start), then `ns` ns of `ensemble` (NVT: SVR with
    `thermostat_fs` throughout) at dt fs; returns (input, meta, core-hours).
    The thermostat acts on the translation and the rotations apart
    (`SeparateRotation`).

    With `sampling`: the clusters by the chemical criterion with the
    lifetimes, the committed events, the waiting times, the dimer-fraction
    relaxation and the state-gated diffusion; the self-diffusion (MSD,
    order-n) and the VACF out to `vacf_ps`; the shear and bulk viscosity
    and the thermal conductivity with the dimer current (order-n Helfand
    moments); `frames` trajectory frames. The stable states of the events:
    `dimer_cutoff` and `monomer_cutoff` (Angstrom; default: the bond
    criterion R_c and 1.2 R_c, docs/cluster-sampling.md).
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
        fine = max(1, round(SAMPLING_FS["currents"] / dt))
        vacf_every = max(1, round(SAMPLING_FS["vacf"] / dt))
        s = inp["Sampling"]
        s["Diffusion"] = {"Frequency": max(1, round(SAMPLING_FS["msd"] / dt)), "OrderNBlocks": 8,
                          "OrderNBlockElements": 10}
        s["VelocityAutocorrelation"] = {
            "Frequency": vacf_every,
            "MaxLag": max(2, round(vacf_ps * 1000.0 / (vacf_every * dt))) if not test else 20,
            "OriginInterval": 20 if not test else 5}
        s["Viscosity"] = {"Frequency": fine, "OrderNBlocks": 8, "OrderNBlockElements": 10}
        s["ThermalConductivity"] = {"Frequency": fine, "OrderNBlocks": 8, "OrderNBlockElements": 10}
        cl = c.add_clusters(inp, model, every, lifetime=True, fraction=True)
        cl.update({"Diffusion": True, "Correlator": "OrderN", "OrderNBlocks": 8, "OrderNBlockElements": 10,
                   "BondEnergy": bond_energy_k(bond_energy_eps), "MaxClusterSize": 5})
        if dimer_cutoff:
            cl["DimerCutoff"] = round(dimer_cutoff, 6)
        if monomer_cutoff:
            cl["MonomerCutoff"] = round(monomer_cutoff, 6)
        frames = frames if not test else 4
        inp["Output"]["Trajectory"] = {"Frequency": max(1, prod // frames), "File": "traject.xyz",
                                       "Unwrapped": False}
    inp["Description"] += f" ({label})"
    meta = meta_of(model, rho, n, t_star, seed, method="md", dt_fs=dt, ensemble=ensemble, ns=prod * dt / 1e6,
                   equil_ps=nvt * dt / 1e3, bond_energy_eps=bond_energy_eps,
                   start=str(start) if start is not None else "random")
    return inp, meta, md_hours(n, nvt + prod)


def stable_cutoffs(model):
    """The stable states of the committed events (Angstrom): a dimer deep in
    the bonded well, R below its outer edge 1 kT above the minimum
    (`well_right_1kT` of the family table: 0.900 sigma for B = 1.5 down to
    0.859 for B = 10, well inside the barrier top r_top = 0.964 ... 0.883),
    and a monomer with no neighbour within the outer contact minimum r_out of
    the PMF (1.123 sigma for every member). A bond that stretches over the
    barrier top and falls back before reaching r_out is a recrossing, no
    event; one that crosses r_top inwards and leaves again before reaching
    the well is no association either."""
    import patchylj_model as plm
    k = float(model["family"][1:]) if model.get("family") else None
    if k is None:
        raise SystemExit(f"{model['name']}: the stable states need a member of a constant-K family")
    row = next(r for r in plm.family_rows(k) if abs(float(r["B"]) - model["B"]) < 1e-9)
    return float(row["well_right_1kT"]) * c.SIGMA_A, float(row["r_out"]) * c.SIGMA_A
