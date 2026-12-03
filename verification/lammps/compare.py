"""Compare `mc` and LAMMPS on the same molecules (see README.md):

    python compare.py single input.json rust_state.json lammps_single.npz
    python compare.py nve input.json output.h5 lammps_nve.npz

Every quantity is taken to the units of `mc` (Kelvin, K/A^3, Pa) with
the constants of common.py. A relative difference of arrays is the
largest absolute difference over the largest magnitude of the `mc`
values.
"""

import json
import sys

import h5py
import numpy as np

from common import AMU_A2_PER_FS2_IN_K, KB_KCAL, LAMMPS_BOLTZ, NKTV2P, k_per_a3_to_pa, model

# The order of a LAMMPS pressure vector.
VOIGT = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]


def rel(lammps, rust):
    lammps, rust = np.asarray(lammps, float), np.asarray(rust, float)
    return np.max(np.abs(lammps - rust)) / np.max(np.abs(rust))


def voigt(tensor):
    """The six components of a 3 x 3 tensor in the LAMMPS order."""
    t = np.asarray(tensor)
    return np.array([t[a, b] for a, b in VOIGT])


def atm_to_k_per_a3(p):
    return np.asarray(p) / NKTV2P / KB_KCAL


def row(quantity, value, note=""):
    print(f"| {quantity} | {value:.2e} | {note} |")


def single(input_json, rust_json, lammps_npz):
    m = model(input_json)
    r = {k: np.asarray(v) if isinstance(v, list) else v for k, v in json.load(open(rust_json)).items()}
    lmp = np.load(lammps_npz)
    n = len(r["cores_A"])
    volume = float(np.prod(r["box_length_A"]))
    mass = m["core_mass"] + m["patch_mass"]

    cores = r["cores_A"] + r["core_images"] * r["box_length_A"]
    sites = np.vstack([cores, cores + r["bonds_A"]])
    forces = np.vstack([r["core_forces_K_per_A"], r["patch_forces_K_per_A"]])
    f_lammps = lmp["forces"] / KB_KCAL
    w_pair = atm_to_k_per_a3(lmp["pair_pressure"]) * volume

    # The constraint virial of fix rattle: SHAKE solves for the positions
    # one step ahead, so its multipliers are O(dt) off those of the
    # continuous dynamics (mc's), until the rounding of SHAKE's quadratic
    # takes over at small steps. The error of the steps dt and 2 dt
    # extrapolates it to dt -> 0 (Richardson).
    timesteps = list(lmp["rattle_timesteps"])
    w_con = atm_to_k_per_a3(lmp["rattle_pressure"]) * volume
    w_con_rust = voigt(r["virial_constraint_K"])
    fine, coarse = timesteps.index(0.01), timesteps.index(0.02)
    w_con_limit = 2 * w_con[fine] - w_con[coarse]

    # The molecular virial from the LAMMPS pair virial and forces:
    # W_mol = W_pair + sum_i e_i (x) F_i, e_i = (m_p / m) d_i the COM
    # seen from the core and F_i the force on the molecule (the patches
    # carry no force in the Lennard-Jones limit, so W_pair is the core
    # virial).
    bonds = lmp["positions"][n:] - lmp["positions"][:n]
    total_forces = f_lammps[:n] + f_lammps[n:]
    w_pair_tensor = np.zeros((3, 3))
    for k, (a, b) in enumerate(VOIGT):
        w_pair_tensor[a, b] = w_pair_tensor[b, a] = w_pair[k]
    w_mol = w_pair_tensor + m["patch_mass"] / mass * bonds.T @ total_forces
    v = lmp["velocities"]
    v_com = (m["core_mass"] * v[:n] + m["patch_mass"] * v[n:]) / mass
    k_trans = mass * AMU_A2_PER_FS2_IN_K * v_com.T @ v_com
    p_mol = (k_trans + w_mol) / volume

    # The constraint virial of the continuous dynamics evaluated on the
    # LAMMPS state, -sum_i lambda_i d_i (x) d_i with lambda |d|^2 = m_red
    # |u|^2 + d . (m_c f_p - m_p f_c) / m (u = v_p - v_c; the pair forces
    # of the run without constraints): the formula mc implements.
    u = v[n:] - v[:n]
    lam = (
        m["core_mass"] * m["patch_mass"] / mass * AMU_A2_PER_FS2_IN_K * np.sum(u * u, axis=1)
        + np.sum(bonds * (m["core_mass"] * f_lammps[n:] - m["patch_mass"] * f_lammps[:n]), axis=1) / mass
    ) / np.sum(bonds * bonds, axis=1)
    w_con_formula = -np.einsum("i,ia,ib->ab", lam, bonds, bonds)

    # The site pressure: the kinetic tensor of the sites, the pair virial
    # and the constraint virial of fix rattle extrapolated to dt -> 0.
    k_sites = np.zeros((3, 3))
    for mass_site, v_site in ((m["core_mass"], v[:n]), (m["patch_mass"], v[n:])):
        k_sites += mass_site * AMU_A2_PER_FS2_IN_K * v_site.T @ v_site
    p_site = (voigt(k_sites) + w_pair + w_con_limit) / volume

    # The trace identity tr W_mol = tr W_site + tr W_con + 2 K_rot with
    # LAMMPS's numbers.
    k_rot = 0.5 * (np.trace(k_sites) - np.trace(k_trans))
    identity = np.trace(w_mol) - (w_pair[:3].sum() + w_con_limit[:3].sum() + 2 * k_rot)

    print(f"Check 1: {n} molecules, one configuration\n")
    print("| quantity | max relative difference | note |")
    print("|---|---|---|")
    row("site positions read by LAMMPS", rel(lmp["positions"], sites), "input fidelity")
    row("potential energy", rel(lmp["pe"] / KB_KCAL, r["potential_energy_K"]))
    row("kinetic energy", rel(lmp["ke"] / KB_KCAL, r["kinetic_energy_K"]))
    row("core forces (all 3N components)", rel(f_lammps[:n], forces[:n]))
    print(f"| patch forces | max abs {np.abs(f_lammps[n:]).max():.1e} (mc {np.abs(forces[n:]).max():.1e}) K/A | both zero |")
    for k, (a, b) in enumerate(VOIGT):
        c = "xyz"[a] + "xyz"[b]
        row(f"pair virial W_{c}", rel(w_pair[k], r["virial_site_K"][a][b]))
    row("pair virial, symmetric (mc W_site)", rel(w_pair, voigt(r["virial_site_K"])))
    row("molecular virial W_mol (9 components)", rel(w_mol, r["virial_molecular_K"]))
    row("molecular pressure P_mol (9 components)", rel(p_mol, r["pressure_molecular_K_per_A3"]))
    for k, dt in enumerate(timesteps):
        note = "O(dt)" if dt >= 0.01 else "rounding of SHAKE's quadratic (~ eps / dt^2)"
        row(f"constraint virial W_con, fix rattle at dt = {dt:g} fs", rel(w_con[k], w_con_rust), note)
    row("W_con extrapolated from dt = 0.02 and 0.01 fs", rel(w_con_limit, w_con_rust), "O(dt^2)")
    row("W_con of the continuous multipliers on the LAMMPS state", rel(voigt(w_con_formula), w_con_rust), "mc's formula, LAMMPS's numbers")
    p_site_rust = voigt(r["pressure_site_K_per_A3"])
    row("site pressure P_site (6 comp.), W_con extrapolated", rel(p_site, p_site_rust))
    row("LAMMPS thermo press at dt = 1 fs vs P_site", rel(atm_to_k_per_a3(lmp["rattle_press"][0]), p_site_rust), "O(dt)")
    row(
        "LAMMPS thermo press at dt = 0.01 fs vs P_site",
        rel(atm_to_k_per_a3(lmp["rattle_press"][fine]), p_site_rust),
        "O(dt)",
    )
    row(
        "trace identity with LAMMPS numbers",
        abs(identity) / abs(np.trace(w_mol)),
        "tr W_mol - tr W_site - tr W_con - 2 K_rot",
    )
    identity_rust = np.trace(r["virial_molecular_K"]) - (
        np.trace(r["virial_site_K"]) + np.trace(r["virial_constraint_K"]) + 2 * r["rotational_kinetic_energy_K"]
    )
    row(
        "trace identity with mc numbers",
        abs(identity_rust) / abs(np.trace(r["virial_molecular_K"])),
        "the same, mc's own virials",
    )
    print(f"\ntemperature degrees of freedom: LAMMPS {lmp['rattle_temperature_dof']:.6f}, mc {r['kinetic_dof']}")


def blocks(x, nblocks=10):
    """Mean and standard error of `x` from `nblocks` block means."""
    b = np.array([c.mean() for c in np.array_split(np.asarray(x), nblocks)])
    return b.mean(), b.std(ddof=1) / np.sqrt(nblocks)


def com_msd(frames, n, core_mass, patch_mass, max_lag):
    """The mean squared displacement of the molecular centres of mass
    of `frames` (frames x 2n sites x 3, unwrapped, cores then patches),
    averaged over every time origin, for the lags 0..max_lag frames."""
    com = (core_mass * frames[:, :n] + patch_mass * frames[:, n:]) / (core_mass + patch_mass)
    return np.array(
        [np.mean(np.sum((com[lag:] - com[: len(com) - lag]) ** 2, axis=-1)) for lag in range(max_lag + 1)]
    )


def nve(input_json, h5_path, lammps_npz):
    m = model(input_json)
    mass = m["core_mass"] + m["patch_mass"]
    lmp = np.load(lammps_npz)
    t, tm = lmp["thermo"], lmp["molecules"]
    col = {c: k for k, c in enumerate(lmp["thermo_columns"])}
    mcol = {c: k for k, c in enumerate(lmp["molecule_columns"])}
    volume, dt = float(lmp["volume"]), float(lmp["dt"])
    every = int(lmp["frame_every"])

    with h5py.File(h5_path, "r") as f:
        s = {k: v[()] for k, v in f["production/samples"].items()}
        traj = f["production/trajectory/box1"]
        npart = int(traj["particles"][0])
        length = np.array([traj[f"box_{a}_A"][0] for a in "xyz"])
        frames_rust = np.stack(
            [traj[f"{a}_A"][()] + traj[f"image_{a}"][()] * length[k] for k, a in enumerate("xyz")],
            axis=-1,
        ).reshape(-1, npart, 3)
        frame_cycles = traj["cycle"][()]
    n = npart // 2
    steps = len(s["cycle"]) - 1

    rust = {
        "pe": s["potential_energy_per_particle_box1_K"] * n,
        "ke": s["kinetic_energy_per_particle_box1_K"] * n,
        "etotal": s["total_energy_per_particle_box1_K"] * n,
        "T": s["temperature_box1_K"],
        "P_mol": s["pressure_box1_Pa"],
        "P_site": s["site_pressure_box1_Pa"],
    }
    ke = t[:, col["ke"]] / KB_KCAL
    dof = 2 * t[:, col["ke"]] / (LAMMPS_BOLTZ * t[:, col["temp"]])
    trace = lambda table, c, prefix: sum(table[:, c[f"{prefix}_{a}{a}"]] for a in "xyz")
    w_pair = atm_to_k_per_a3(trace(t, col, "pair")) * volume
    # W_mol = W_pair + sum_i e_i (x) F_i (see single()), every `every` steps.
    w_mol = w_pair[::every] + trace(tm, mcol, "com_force") / KB_KCAL
    k_trans = trace(tm, mcol, "com_kinetic") * AMU_A2_PER_FS2_IN_K
    lammps = {
        "pe": t[:, col["pe"]] / KB_KCAL,
        "ke": ke,
        "etotal": t[:, col["etotal"]] / KB_KCAL,
        "T": 2 * ke / dof,
        "P_mol": k_per_a3_to_pa((k_trans + w_mol) / (3 * volume)),
        "P_site": k_per_a3_to_pa(atm_to_k_per_a3(trace(t, col, "press") / 3)),
    }
    assert len(lammps["pe"]) == steps + 1
    assert np.array_equal(lmp["molecule_steps"], np.arange(0, steps + 1, every))
    # P_mol of LAMMPS is sampled every `every` steps: compare it there.
    rust["P_mol"] = rust["P_mol"][::every]

    print(f"Check 2: {n} molecules, {steps} NVE steps of {dt} fs\n")
    print(f"LAMMPS temperature degrees of freedom: {dof.min():.6f} to {dof.max():.6f} (5N - 3 = {5 * n - 3})")
    print(f"LAMMPS velocity constraint: largest bond component of v_p - v_c {tm[:, mcol['bond_velocity']].max():.1e} A/fs\n")

    print("Early steps, relative difference LAMMPS - mc:\n")
    print("| step | potential energy | kinetic energy | P_mol | P_site | core positions (max abs, A) |")
    print("|---|---|---|---|---|---|")
    lammps_frames = lmp["frames"]
    for step in (1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000, steps):
        if step > steps:
            continue
        diffs = [f"{rel(lammps[k][step], rust[k][step]):.2e}" for k in ("pe", "ke")]
        diffs.append(f"{rel(lammps['P_mol'][step // every], rust['P_mol'][step // every]):.2e}" if step % every == 0 else "-")
        diffs.append(f"{rel(lammps['P_site'][step], rust['P_site'][step]):.2e}")
        position = "-"
        if step % every == 0 and step in frame_cycles:
            frame = int(np.searchsorted(frame_cycles, step))
            position = f"{np.abs(lammps_frames[step // every][:n] - frames_rust[frame][:n]).max():.2e}"
        print(f"| {step} | " + " | ".join(diffs) + f" | {position} |")

    print("\nEnergy conservation (total energy per molecule, K):\n")
    print("| code | std | drift per ns | max - min |")
    print("|---|---|---|---|")
    time_ns = np.arange(steps + 1) * dt * 1e-6
    for name, d in (("mc", rust), ("LAMMPS", lammps)):
        e = d["etotal"] / n
        slope = np.polyfit(time_ns, e, 1)[0]
        print(f"| {name} | {e.std():.3e} | {slope:.3e} | {e.max() - e.min():.3e} |")

    print("\nMeans over the run (10 blocks, standard error):\n")
    print("| quantity | mc | LAMMPS | difference / combined error |")
    print("|---|---|---|---|")
    for key, label in (
        ("T", "temperature (5N-3), K"),
        ("pe", "potential energy per molecule, K"),
        ("P_mol", "molecular pressure, Pa"),
        ("P_site", "site pressure, Pa"),
    ):
        scale = 1 / n if key == "pe" else 1
        (mr, er), (ml, el) = blocks(rust[key] * scale), blocks(lammps[key] * scale)
        print(f"| {label} | {mr:.6g} +/- {er:.2g} | {ml:.6g} +/- {el:.2g} | {(ml - mr) / np.hypot(er, el):+.2f} |")
    for name, d in (("mc", rust), ("LAMMPS", lammps)):
        diff = d["P_site"][::every] - d["P_mol"]
        print(f"\n{name}: mean P_site - P_mol = {diff.mean():.4g} Pa, "
              f"std of the difference {diff.std():.4g} Pa (every {every} steps)")

    # A rough self-diffusion coefficient: the slope of the COM MSD over
    # the second half of lags up to half the run, from the frames. One
    # short run, so only an indication (the halves of the run give its
    # spread). mc writes no frame at step 0, LAMMPS does: both from step
    # `every` on.
    assert np.array_equal(frame_cycles, np.arange(every, steps + 1, every))
    frame_dt = every * dt
    max_lag = (len(frame_cycles) - 1) // 2
    lags = np.arange(max_lag // 2, max_lag + 1)
    print("\nCentre-of-mass diffusion (MSD slope / 6, lags "
          f"{lags[0] * frame_dt / 1000:.2f} to {lags[-1] * frame_dt / 1000:.2f} ps), 1e-9 m^2/s:\n")
    print("| code | whole run | first half | second half |")
    print("|---|---|---|---|")
    for name, frames in (("mc", frames_rust), ("LAMMPS", lammps_frames[1:])):
        half = len(frames) // 2
        values = []
        for part in (frames, frames[: half + 1], frames[half:]):
            lag_max = min(max_lag, (len(part) - 1) // 2)
            part_lags = np.arange(lag_max // 2, lag_max + 1)
            msd = com_msd(part, n, m["core_mass"], m["patch_mass"], lag_max)[part_lags]
            slope = np.polyfit(part_lags * frame_dt, msd, 1)[0]  # A^2/fs
            values.append(slope / 6 * 1e-5 / 1e-9)  # A^2/fs = 1e-5 m^2/s
        print(f"| {name} | " + " | ".join(f"{v:.4g}" for v in values) + " |")
    msd = [com_msd(f, n, m["core_mass"], m["patch_mass"], max_lag) for f in (frames_rust, lammps_frames[1:])]
    print(f"\nCOM MSD, lags 0 to {max_lag * frame_dt / 1000:.2f} ps: max relative difference {rel(msd[1], msd[0]):.2e}")
    print("(2 ps is barely past the ballistic regime: an indication, not a converged D.)")


if __name__ == "__main__":
    mode, *args = sys.argv[1:]
    {"single": single, "nve": nve}[mode](*args)
