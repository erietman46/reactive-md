#!/usr/bin/env python3
"""Dilute-gas check of the self-diffusion reference (Stage 3, 2027-01-01).

Read-only with respect to the production: no potential, criterion, gate or
run is changed. Outputs go to results/dilute_check/.

  dilute_check.py collision [--processes P]   Q(E) tables and Omega(T) for
                                              the full and the truncated-shifted LJ
  dilute_check.py trajectories [...]          first-approximation D of
                                              spheres, dumbbells and dimers by
                                              classical-trajectory Monte Carlo
  dilute_check.py md RUN_DIR...               analyse local nonreactive MD baselines
  dilute_check.py report                      results/dilute_check/report.md
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from patchy import dilute as dl  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "results", "dilute_check")
E_GRID = np.geomspace(1e-3, 300.0, 161)
VALIDATION_T = (0.5, 1.0, 1.2, 2.0, 5.0)

# Lennard-Jones (12-6) reference values: Monchick & Mason (1961) /
# Hirschfelder, Curtiss & Bird, as tabulated in Cantera
# src/transport/MMCollisionInt.cpp (delta* = 0 column; Omega11* = Omega22*/A*)
REFERENCE_MM = {
    0.5: {"Omega22*": 2.2837, "A*": 1.1053, "C*": 0.82629},
    1.0: {"Omega22*": 1.5929, "A*": 1.1063, "C*": 0.8363},
    1.2: {"Omega22*": 1.4551, "A*": 1.1020, "C*": 0.84762},
    2.0: {"Omega22*": 1.1757, "A*": 1.0934, "C*": 0.88479},
    5.0: {"Omega22*": 0.92676, "A*": 1.0997, "C*": 0.93135},
}


def _save(name, obj):
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, name), "w") as f:
        json.dump(obj, f, indent=1)


def cmd_collision(a):
    out = {"time": time.strftime("%Y-%m-%dT%H:%M:%S"), "E_grid": E_GRID.tolist(), "potentials": {}}
    for name, phi in (("lj_full", dl.lj_full), ("lj_ts_2.5", dl.lj_ts(2.5))):
        t0 = time.time()
        Q = dl.q_table(phi, E_GRID, processes=a.processes)
        rows = {}
        for T in VALIDATION_T:
            om, red = dl.omega_from_table(E_GRID, Q, T)
            rows[str(T)] = dl.ce_transport(om, red, T)
        out["potentials"][name] = {"Q1": Q[:, 0].tolist(), "Q2": Q[:, 1].tolist(), "by_T": rows,
                                   "seconds": time.time() - t0}
        print(f"{name}: {time.time() - t0:.0f} s; T=1 Omega11* {rows['1.0']['Omega11*']:.5f} "
              f"Omega22* {rows['1.0']['Omega22*']:.5f}", file=sys.stderr)
    out["reference_MM"] = {str(k): v for k, v in REFERENCE_MM.items()}
    _save("collision.json", out)
    return 0


def cmd_md_prepare(a):
    """Configs of the chemistry-free MD baselines (as run for this check):
    the nonreactive model (patch inert) with either point particles
    (m_A = 1, m_B = 0; dt 0.005) or the production two-site mechanics
    (m_A = m_B = 1/2, |AB| = 1; dt 0.002); Langevin 50 + NVE 100, then NVE
    production. Run each with `patchy_md md config.json --out DIR`."""
    from patchy import io, workflow as wf
    import stage3
    db = io.load_db()
    nonreactive = dict(io.model_params(io.model(db, "D3_dW7")), nonreactive=True)
    mech = {"point": {"m_a": 1.0, "m_b": 0.0, "l": 1.0}, "dumbbell": {"m_a": 0.5, "m_b": 0.5, "l": 1.0}}
    dts = {"point": 0.005, "dumbbell": 0.002}
    for r in range(a.replicas):
        dt = dts[a.kind]
        stages = [wf.stage("prep", "langevin", 50.0, gamma=1.0), wf.stage("equilibration", "nve", 100.0),
                  wf.stage("production", "nve", a.time, sample=True)]
        cfg = wf.md_config(None, a.rho, 1000, dt, r, stages, tag=a.kind, mechanics=mech[a.kind], model_params=nonreactive,
                           sampling=stage3.sampling_transport(None, dt, every_tau=0.01, series_every=50),
                           model_id="LJ_" + a.kind)
        cfg["seed"] = io.seed_of(cfg["id"] + "_dilute_check")
        d = os.path.join(a.root, f"{a.kind[0]}{int(round(a.rho * 1000)):03d}_r{r}")
        os.makedirs(d, exist_ok=True)
        with open(os.path.join(d, "config.json"), "w") as f:
            json.dump(cfg, f, indent=1)
        print(d)
    return 0


def _d_lnD_d_lnT():
    """d ln D / d ln T at T = 1 of the first CE approximation, D ~ T^(3/2) /
    Omega11(T) (truncated-shifted LJ, from collision.json): used only to move
    an MD run from its measured temperature to T = 1 (shifts of < 0.5 %)."""
    c = json.load(open(os.path.join(OUT, "collision.json")))
    Q = np.array([c["potentials"]["lj_ts_2.5"]["Q1"], c["potentials"]["lj_ts_2.5"]["Q2"]]).T
    E = np.array(c["E_grid"])
    o = {}
    for T in (0.98, 1.02):
        om, _ = dl.omega_from_table(E, Q, T)
        o[T] = om[(1, 1)]
    # D ~ T / Omega11 (dimensional Omega11 already carries sqrt(T))
    return 1.0 - (math.log(o[1.02]) - math.log(o[0.98])) / (math.log(1.02) - math.log(0.98))


def cmd_md(a):
    """D of local nonreactive MD baselines (the production MSD estimator),
    moved to T = 1 with the CE temperature exponent; replicas grouped by
    model id and density."""
    from patchy import equilibrium as eq, io, transport as tr
    expo = _d_lnD_d_lnT()
    groups = {}
    for d in a.dirs:
        cfg = io.read_json(os.path.join(d, "config.json"))
        res = io.read_json(os.path.join(d, "results.json"))
        th = eq.thermo_summary(d)
        D = tr.diffusion_msd(res)["D"]
        Dv = tr.diffusion_vacf(res)["all"]
        T = th["T"]["mean"]
        row = {"dir": os.path.basename(d), "T": T, "D_msd": D, "D_vacf": Dv, "D_msd_T1": D * T ** -expo,
               "production_time": res["production_time"], "dt": cfg["dt"], "mechanics": cfg["mechanics"],
               "E_drift_per_particle_per_time": th["E_drift_per_unit_time_per_particle"]}
        groups.setdefault(f"{cfg['model_id']} rho {cfg['density']:g}", []).append(row)
    out = {"time": time.strftime("%Y-%m-%dT%H:%M:%S"), "T_exponent": expo, "groups": {}}
    import stage3
    from patchy import plan3
    for k, rows in sorted(groups.items()):
        v = np.array([r["D_msd_T1"] for r in rows])
        g = {"runs": rows, "D_T1": float(v.mean()),
             "D_T1_se": float(v.std(ddof=1) / math.sqrt(len(v))) if len(v) > 1 else float("nan")}
        # eta and lambda with the production estimator (same curves, window and tail test)
        reps = []
        for r in rows:
            d = [x for x in a.dirs if os.path.basename(x.rstrip("/")) == r["dir"]][0]
            res = io.read_json(os.path.join(d, "results.json"))
            reps.append({"curves": stage3.gk_curves(res, r["T"]), "T": r["T"]})
        for q in ("eta", "lambda"):
            lags, I, w = stage3.gk_window(reps, q)
            if not w["converged"]:
                g[q] = {"converged": False}
                continue
            kk = int(np.searchsorted(lags, w["t_cut"]))
            vals = I[:, kk]
            t_run = min(r["production_time"] for r in rows)
            tail = plan3.slow_tail(lags, I, w["t_cut"], float(vals.mean()), t_run, plan3.CRITERIA3["precision"][0])
            g[q] = {"converged": True, "t_cut": w["t_cut"], "value": float(vals.mean()),
                    "se": float(vals.std(ddof=1) / math.sqrt(len(vals))), "tail": tail,
                    "at_multiples": {str(m): float(np.mean([np.interp(m * w["t_cut"], lags, Ii) for Ii in I]))
                                     for m in (2, 5, 10) if m * w["t_cut"] <= lags[-1]}}
        out["groups"][k] = g
        msg = f"{k}: D(T=1) {v.mean():.4f} +- {g['D_T1_se']:.4f} ({len(v)} runs)"
        for q in ("eta", "lambda"):
            if g[q].get("converged"):
                msg += f"; {q} {g[q]['value']:.4g} +- {g[q]['se']:.2g} (t_cut {g[q]['t_cut']:.0f})"
        print(msg, file=sys.stderr)
    _save("md_baselines.json", out)
    return 0


def _traj_job(args):
    a_name, b_name, n, seed, dt = args
    bodies = {"point": dl.point_body(), "monomer": dl.monomer_body(), "dimer": dl.dimer_body()}
    return dl.collision_mc(bodies[a_name], bodies[b_name], n_traj=n, dt=dt, rng=np.random.default_rng(seed))


def cmd_trajectories(a):
    """k_AB of the pairs asked for, in independent chunks (seeds) run in
    parallel; combined as the mean of chunk means (equal sizes)."""
    from multiprocessing import Pool
    jobs = []
    for pair in a.pairs:
        A, B = pair.split(":")
        for c in range(a.chunks):
            jobs.append((A, B, a.n_per_chunk, 1000 * (sum(map(ord, pair)) % 997) + c + 100000 * a.seed, a.dt))
    with Pool(a.processes) as pool:
        res = pool.map(_traj_job, jobs)
    path = os.path.join(OUT, "trajectories.json")
    old = json.load(open(path)) if os.path.exists(path) else {"runs": []}
    for pair in a.pairs:
        A, B = pair.split(":")
        rs = [r for r, j in zip(res, jobs) if (j[0], j[1]) == (A, B)]
        ks = np.array([r["k"] for r in rs])
        row = {"pair": pair, "dt": a.dt, "chunks": len(rs), "n": int(sum(r["n"] for r in rs)),
               "k": float(ks.mean()), "k_se": float(ks.std(ddof=1) / math.sqrt(len(ks))),
               "k_se_within": float(math.sqrt(sum(r["k_se"] ** 2 for r in rs)) / len(rs)),
               "n_capped": int(sum(r["n_capped"] for r in rs)),
               "energy_error_rms": float(np.sqrt(np.mean([r["energy_error_rms"] ** 2 for r in rs]))),
               "energy_error_max": float(max(r["energy_error_max"] for r in rs)), "time": time.strftime("%Y-%m-%dT%H:%M:%S")}
        old["runs"].append(row)
        print(f"{pair} dt {a.dt}: k {row['k']:.4f} +- {row['k_se']:.4f} (within {row['k_se_within']:.4f}), "
              f"n {row['n']}, capped {row['n_capped']}, |dE| rms {row['energy_error_rms']:.1e}", file=sys.stderr)
    _save("trajectories.json", old)
    return 0


def _k(trj, pair, dt=1e-3, min_chunks=8):
    """Pooled k (inverse-variance over the runs of that pair and dt with at
    least min_chunks chunks; the 2-chunk time-step pairs are reported apart)."""
    rows = [r for r in trj["runs"] if r["pair"] == pair and abs(r["dt"] - dt) < 1e-12 and r["chunks"] >= min_chunks]
    if not rows:
        return None
    w = np.array([1 / r["k_se"] ** 2 for r in rows])
    k = np.array([r["k"] for r in rows])
    return {"k": float(np.sum(w * k) / np.sum(w)), "se": float(1 / math.sqrt(np.sum(w))),
            "n": int(sum(r["n"] for r in rows)), "capped": int(sum(r["n_capped"] for r in rows)),
            "energy_error_max": float(max(r["energy_error_max"] for r in rows))}


def mixture_D(k_mm, k_md, k_dd, rho, x, T=1.0, M_m=1.0, M_d=2.0):
    """First-approximation tracer D of monomers and dimers in the mixture
    with a fraction x of the units in dimers, and the unit-averaged D that
    the MSD of all units measures: D_units = (1 - x) D_M + x D_D.
    k_md: monomer tracer in a dimer bath; k_dm = k_md (M_m/M_d)^2."""
    n_m, n_d = rho * (1 - x), rho * x / 2
    k_dm = k_md * (M_m / M_d) ** 2
    nu_m = (n_m * k_mm + n_d * k_md) / (3 * T / M_m)
    nu_d = (n_m * k_dm + n_d * k_dd) / (3 * T / M_d)
    D_m, D_d = T / (M_m * nu_m), T / (M_d * nu_d)
    return {"D_M": D_m, "D_D": D_d, "D_units": (1 - x) * D_m + x * D_d}


def _report_sections(a, L, c, md, trj, summ, v):
    """The detailed sections of report.md (v: the local variables of cmd_report)."""
    full, ts, old = v["full"], v["ts"], v["old"]
    pt, db, pt2, db2 = v["pt"], v["db"], v["pt2"], v["db2"]
    kpp, kmm, kmd, kdd, k_exact = v["kpp"], v["kmm"], v["kmd"], v["kdd"], v["k_exact"]
    rho, D_ts, D1_m, fam = v["rho"], v["D_ts"], v["D1_m"], v["fam"]
    L += ["## 1. Conventions checked", "",
          "* Potential between monomers (unchanged): Lennard-Jones between the A sites, **truncated at r_c = 2.5 and "
          "shifted in energy** (U0 = U_LJ - U_LJ(r_c) for r < r_c; the force is not shifted, so this is not a "
          "shifted-force potential); the patch double well replaces it only for r < r_0 = 2^(1/6) with both patches "
          "inside their cones.",
          "* Mechanics of a monomer: two sites A and B, m_A = m_B = 1/2 (total mass 1), rigid |AB| = 1; only A carries "
          "the core. The force centre is therefore **1/2 away from the centre of mass**, moment of inertia "
          "I = m_A m_B / (m_A + m_B) |AB|^2 = 1/4, two rotational degrees of freedom.",
          "* Density: rho* = N_units / V = 0.005 (N = 1000 units, L = 58.48); units in dimers are counted as units.",
          "* MD estimator: D = slope / 6 of the order-n MSD of the centres of mass of **all** units (bonded or not) "
          "between 5 velocity-relaxation times and 0.3 t_run (transport.diffusion_msd), at T = 1 by the temperature "
          "control variate. The VACF integral agrees within the noise. The hydrodynamic finite-size correction "
          "2.837 T / (6 pi eta L) = 0.02 (0.07 %) is negligible.",
          "* CE formulas (reduced units, k_B = 1, mu = m/2): n D = 3 T / (8 m Omega^(1,1)) f_D with "
          "Omega^(1,1) = Omega11* sqrt(T / (2 pi mu)) pi; the report used m = 1 and n = rho* = 0.005 (all units as "
          "monomers). Both are the right conventions for spheres of the monomer mass; they are confirmed by the "
          "point-particle MD below. What the reference leaves out is the mechanics of the monomer (and the dimers).",
          ""]
    L += ["## 2. Collision integrals (independent calculation)", "",
          "Classical scattering with adaptive quadrature (patchy/dilute.py), Q(E) on 161 energies 1e-3 ... 300, "
          "spline in ln E, Gauss-Legendre in sqrt(E/T). Reference: Lennard-Jones (12-6) tables of Monchick and "
          "Mason / Hirschfelder, Curtiss and Bird as given in Cantera (MMCollisionInt.cpp, delta* = 0; "
          "Omega11* = Omega22* / A*).", "",
          "| T* | Omega11* | table | diff | Omega22* | table | diff | C* | table |", "|---|---|---|---|---|---|---|---|---|"]
    for T, ref in REFERENCE_MM.items():
        r = c["potentials"]["lj_full"]["by_T"][str(T)]
        o11 = ref["Omega22*"] / ref["A*"]
        L.append(f"| {T:g} | {r['Omega11*']:.5f} | {o11:.5f} | {100 * (r['Omega11*'] / o11 - 1):+.3f} % | "
                 f"{r['Omega22*']:.5f} | {ref['Omega22*']:.5f} | {100 * (r['Omega22*'] / ref['Omega22*'] - 1):+.3f} % | "
                 f"{r['C*']:.4f} | {ref['C*']:.4f} |")
    L += ["", "At T* = 1:", "",
          "| potential | Omega11* | Omega22* | f_D (Kihara) | D at rho* = 0.005 | earlier module (lj_reference.json) |",
          "|---|---|---|---|---|---|"]
    for nm, r, o in (("untruncated LJ", full, old["full"]), ("truncated-shifted, r_c = 2.5", ts, old["ts"])):
        L.append(f"| {nm} | {r['Omega11*']:.5f} | {r['Omega22*']:.5f} | {r['f_D']:.6f} | {r['nD_2'] / rho:.3f} | "
                 f"Omega11* {o['Omega11*']:.5f}, D {o['nD_2'] / rho:.3f} |")
    L += ["", f"The cutoff lowers Omega11* by {100 * (1 - ts['Omega11*'] / full['Omega11*']):.2f} % and so raises the CE "
          f"D by {100 * (D_ts / v['D_full'] - 1):.2f} %. The report already used the truncated-shifted value (29.659; "
          f"new calculation {D_ts:.3f}, {100 * (old['ts']['nD_2'] / ts['nD_2'] - 1):+.2f} %). The earlier module's "
          f"untruncated Omega11* is {100 * (old['full']['Omega11*'] / full['Omega11*'] - 1):+.2f} % off the tables; it "
          "was not used for any Stage-3 number. **The cutoff explains about 1 % and is already in the reference; "
          "it is not the cause of the 17-20 % gap.** The second-approximation factors are negligible (f_D - 1 < 1e-4).", ""]
    L += ["## 3. MD without chemistry (local, production engine)", "",
          "N = 1000, Langevin 50 + NVE 100 then NVE production; point particles (m_A = 1, m_B = 0) at dt = 0.005 and "
          "two-site monomers (production mechanics) at dt = 0.002, both with the nonreactive model (the patch "
          "inert: U = U0 for every orientation). Energy drift below 3e-8 per particle per time unit. D moved to "
          f"T = 1 with d ln D / d ln T = {md['T_exponent']:.3f} (CE at fixed density).", "",
          "| system | rho* | runs | t_run | D(T = 1) | rho D | eta | lambda |", "|---|---|---|---|---|---|---|---|"]
    for k, g in sorted(md["groups"].items()):
        r0 = float(k.split("rho ")[1])
        cells = []
        for q in ("eta", "lambda"):
            e = g.get(q, {})
            cells.append(f"{e['value']:.4f} +- {e['se']:.4f}" if e.get("converged") else "unresolved")
        L.append(f"| {k.split(' rho')[0]} | {r0:g} | {len(g['runs'])} | {g['runs'][0]['production_time']:.0f} | "
                 f"{g['D_T1']:.3f} +- {g['D_T1_se']:.3f} | {r0 * g['D_T1']:.4f} | " + " | ".join(cells) + " |")
    x0 = {}
    for nm, g1, g2 in (("point", pt, pt2), ("two-site", db, db2)):
        if g1 and g2:
            a1, s1 = 0.005 * g1["D_T1"], 0.005 * g1["D_T1_se"]
            a2, s2 = 0.01 * g2["D_T1"], 0.01 * g2["D_T1_se"]
            x0[nm] = (2 * a1 - a2, math.hypot(2 * s1, s2))
    L += ["", "Linear extrapolation of rho D to rho* -> 0 (two densities): " + "; ".join(
        f"{nm}: {v0:.4f} +- {s0:.4f} (D at 0.005: {v0 / 0.005:.2f} +- {s0 / 0.005:.2f})" for nm, (v0, s0) in x0.items())
        + f". CE for point particles: {ts['nD_2']:.4f}.", "",
        "**The point-particle MD reproduces the CE value** ("
        f"{100 * (pt['D_T1'] / D_ts - 1):+.1f} +- {100 * pt['D_T1_se'] / D_ts:.1f} % at rho* = 0.005): the prefactors, "
        "units, mass, density definition and the MSD estimator are consistent. **The two-site monomer without "
        f"chemistry already gives D = {db['D_T1']:.2f}**, {100 * (db['D_T1'] / D_ts - 1):+.1f} % above the sphere "
        "value, i.e. the whole gap. The viscosity of the point particles agrees with CE "
        f"({pt['eta']['value']:.4f} vs {ts['eta_2']:.4f}).", ""]
    L += ["## 4. First approximation for the two-site monomer (trajectory Monte Carlo)", "",
          "With the velocity as the only trial function the first CE approximation of the tracer diffusion "
          "coefficient is D^[1] = T / (M nu), nu = n < g int d^2b (-(mu/M)^2 g . dg) > / (3T/M), averaged over "
          "the equilibrium distribution of relative velocities, orientations and angular velocities "
          "(flux-weighted encounters, classical trajectories with the production core; patchy/dilute.py). For "
          "spheres it is exactly the CE result, which checks the code:", "",
          "| pair | trajectories | k | exact | D^[1] at rho* = 0.005 | max energy error |", "|---|---|---|---|---|---|"]
    L.append(f"| point-point | {kpp['n']} | {kpp['k']:.3f} +- {kpp['se']:.3f} | {k_exact:.3f} (8 T Omega11 / m) | "
             f"{3 / (rho * kpp['k']):.2f} +- {3 * kpp['se'] / (rho * kpp['k'] ** 2):.2f} | {kpp['energy_error_max']:.1e} |")
    L.append(f"| monomer-monomer | {kmm['n']} | {kmm['k']:.3f} +- {kmm['se']:.3f} | - | {D1_m:.2f} +- "
             f"{D1_m * kmm['se'] / kmm['k']:.2f} | {kmm['energy_error_max']:.1e} |")
    dtp = [r for r in trj["runs"] if r["pair"] == "monomer:monomer" and r["chunks"] == 2]
    if len(dtp) >= 2:
        a1 = next(r for r in dtp if abs(r["dt"] - 1e-3) < 1e-12)
        a2 = next(r for r in dtp if abs(r["dt"] - 5e-4) < 1e-12)
        L += ["", f"Time step (same initial conditions, {a1['n']} trajectories): k = {a1['k']:.4f} at dt = 1e-3 and "
              f"{a2['k']:.4f} at dt = 5e-4 ({100 * (a2['k'] / a1['k'] - 1):+.2f} %)."]
    L += ["", f"**The rigid two-site mechanics raises the first-approximation D by {100 * (D1_m / D_ts - 1):.1f} +- "
          f"{100 * D1_m * kmm['se'] / kmm['k'] / D_ts:.1f} %** over spheres of the same core and mass. The MD value is "
          f"{100 * (db['D_T1'] / D1_m - 1):+.1f} +- {100 * math.hypot(db['D_T1_se'] / D1_m, db['D_T1'] * kmm['se'] / kmm['k'] / D1_m):.1f} % "
          "above the first approximation (higher approximations and the finite density together). A plausible "
          "picture, not a derivation: an impulse at the off-centre core also turns the monomer, so the core "
          "recoils more easily and less centre-of-mass momentum is exchanged per encounter.", ""]
    L += ["## 5. Mixture with dimers and the production states", ""]
    if kmd and kdd:
        L += [f"Dimers as rigid linear bodies (cores A1, A2 at 0.6 = r_b on the axis, patch axes along it, mass 2, "
              f"I = 0.58): k(monomer in dimers) = {kmd['k']:.3f} +- {kmd['se']:.3f}, k(dimer in dimers) = "
              f"{kdd['k']:.3f} +- {kdd['se']:.3f}. Unit-averaged D_units = (1 - x) D_M + x D_D with x the MC "
              "fraction of units in dimers; the mixture factor D_units / D_M(x = 0) is applied to the nonreactive MD "
              "value (assumes the same higher-order factor for both species).", "",
              "| family | x (MC) | mixture factor (first approx.) | predicted D | production D (mean of barriers) | "
              "production / predicted |", "|---|---|---|---|---|---|"]
        pure = mixture_D(kmm["k"], kmd["k"], kdd["k"], rho, 0.0)["D_units"]
        for f in sorted(fam):
            x = float(np.mean([e["mc"]["f_units"] for e in fam[f]]))
            mx = mixture_D(kmm["k"], kmd["k"], kdd["k"], rho, x)["D_units"] / pure
            pv = np.array([e["transport"]["D"]["value"] for e in fam[f]])
            ps = math.sqrt(np.sum(np.array([e["transport"]["D"]["sem"] for e in fam[f]]) ** 2)) / len(pv)
            pred = db["D_T1"] * mx
            v.setdefault("ratios", []).append((f, pv.mean() / pred, math.hypot(ps / pred, pv.mean() * db["D_T1_se"] / pred ** 2)))
            L.append(f"| {f} | {x:.4f} | {mx:.4f} | {pred:.2f} +- {db['D_T1_se'] * mx:.2f} | {pv.mean():.2f} +- {ps:.2f} | "
                     f"{pv.mean() / pred:.4f} +- {math.hypot(ps / pred, pv.mean() * db['D_T1_se'] / pred ** 2):.4f} |")
    else:
        L += ["(dimer collision runs not available)"]
    if kmd and kdd:
        L += ["", f"Of the {kmd['n'] + kdd['n']} dimer trajectories, {kmd['capped'] + kdd['capped']} were still bound "
              "at the time cap (400) and enter with their dg at that moment; their energy is measured without the "
              "potential, which is why the largest energy errors of these pairs are of order 1 T (the rms over the "
              "finished trajectories is of the size of the monomer pairs). Their weight in k is < 1e-4."]
    L += ["", "The remaining chemical effects (the patch replaces the core only for aligned, close pairs; transient "
          "bonds) are inside the production/predicted ratio.", ""]
    eta_r = db["eta"]["value"] / ts["eta_2"] - 1
    lam_ref = ts["eta_2"] * 15 / 4 + ts["nD_2"]
    lam_r = db["lambda"]["value"] / lam_ref - 1
    L += ["## 5b. Viscosity and thermal conductivity without chemistry", "",
          f"For eta and lambda the sphere references agree with the nonreactive two-site MD within its precision: "
          f"eta {db['eta']['value']:.4f} +- {db['eta']['se']:.4f} vs CE {ts['eta_2']:.4f} ({100 * eta_r:+.1f} +- "
          f"{100 * db['eta']['se'] / ts['eta_2']:.1f} %); lambda {db['lambda']['value']:.4f} +- {db['lambda']['se']:.4f} "
          f"vs CE + Eucken rotational term {lam_ref:.4f} ({100 * lam_r:+.1f} +- {100 * db['lambda']['se'] / lam_ref:.1f} %). "
          "The offset core matters much less for the momentum and energy fluxes than for the self-diffusion "
          "of a tagged unit at this precision. The local baselines (4 replicas x 20,000) are too short to serve "
          "as references for the chemical effect on eta and lambda at the Stage-3 precision.", ""]
    L += ["## 6. Assumptions and limitations", "",
          "* Classical mechanics, T* = 1; the nonreactive model changes only the patch (U = U0 everywhere); "
          "masses, |AB|, core and cutoff as in production.",
          "* The first approximation uses only the velocity as trial function; for spheres its error is "
          "< 1e-4 (f_D), for the two-site monomer the MD comparison bounds it together with the density effect.",
          "* The local MD baselines have 2-4 replicas of 10,000-40,000 time units (D to 0.5-1.4 %; eta and lambda to "
          "2-5 %, not precise enough to use as references for them).",
          "* The dimer is approximated as rigid and straight (in the production it vibrates in the bond well and the "
          "patch axes fluctuate inside the cones); it enters only through x <= 6 %.",
          "* Nothing here changes the frozen criteria or the production estimators; the 'theory' column of the "
          "Stage-3 report still shows the sphere reference.", ""]
    L += ["## 7. Consequences", "",
          "* The 17-20 % excess of D over 'CE' is not a discrepancy of the simulation: it is the difference between a "
          "sphere and the actual two-site monomer (" f"{100 * (D1_m / D_ts - 1):.1f} % at the first approximation, "
          f"{100 * (db['D_T1'] / D_ts - 1):.1f} % in MD). With that and "
          "the dimer fraction the production D of all three families is reproduced: production/predicted = "
          + ", ".join(f"{r:.3f} +- {e:.3f} ({f})" for f, r, e in v.get("ratios", [])) + ".",
          "* The sphere reference is the wrong baseline for D. The appropriate chemistry-free reference is the "
          "nonreactive two-site model with the production mechanics: it isolates the effect of the chemistry "
          "(dimers and patches) on each coefficient.",
          "* Proposal, not applied (needs approval): nonreactive two-site baselines on the cluster with 8 replicas, "
          "long enough for eta and lambda at about 1.5 % (from the local scatter about 8 x 40,000-50,000 time units "
          "at dt = 0.002, roughly 10 core-hours in all), and the D column of the report relabelled or referred to "
          "this baseline. The frozen criteria do not use the theory column and would not change.",
          "* None of this bears on the barrier comparison, which compares production states with one another.", ""]
    return L


def _gk_section(L, summ, md):
    """Part B: what the interim summary already says about the Green-Kubo
    cutoff (the frozen tail test of every state), and the same test on the
    chemistry-free baselines. The decisive check needs the trajectories
    (gk_check.py on the cluster)."""
    L += ["# Part B. Green-Kubo cutoff (eta of D2_dW6.5), from the interim summary", "",
          "The frozen tail test compares the per-replica running integral at the state's plateau cutoff t_cut with "
          "its value at t_long = max(10 t_cut, 1000) (at most 5 % of the run); flag when |z| > 2.576 and the change "
          "exceeds half the precision target.", ""]
    for q in ("eta", "lambda"):
        L += [f"| {q}: state | t_cut | t_long | change | z |", "|---|---|---|---|---|"]
        rel, se, zs, grp = [], [], [], []
        for e in summ["states"]:
            t = e["transport"][q]["tail"]
            v = e["transport"][q]["value"]
            if not t.get("tested"):
                continue
            rel.append(t["change"] / v)
            se.append(t["change_se"] / v)
            zs.append(t["z"])
            grp.append(e["model"].endswith("dW6.5"))
            L.append(f"| {e['model']} | {t['t_cut']:.0f} | {t['t_long']:.0f} | {100 * t['change'] / v:+.1f} +- "
                     f"{100 * t['change_se'] / v:.1f} % | {t['z']:+.2f}" + (" (flag)" if t["flag"] else "") + " |")
        rel, se, grp = np.array(rel), np.array(se), np.array(grp)
        w = 1 / se ** 2
        from scipy import stats
        chi2 = float(np.sum(np.array(zs) ** 2))
        L += ["", f"Pooled over {len(rel)} states: weighted mean change {100 * np.sum(w * rel) / np.sum(w):+.2f} +- "
              f"{100 / math.sqrt(np.sum(w)):.2f} %; sum of z^2 = {chi2:.1f} on {len(zs)} dof "
              f"(p = {1 - stats.chi2.cdf(chi2, len(zs)):.2f})."]
        if q == "eta" and grp.any():
            wa, wb = w[grp], w[~grp]
            ma, mb = np.sum(wa * rel[grp]) / np.sum(wa), np.sum(wb * rel[~grp]) / np.sum(wb)
            sd = math.sqrt(1 / np.sum(wa) + 1 / np.sum(wb))
            L += ["", f"Split by barrier (chosen after seeing the table, so the nominal significance overstates it): "
                  f"barrier 6.5 {100 * ma:+.1f} +- {100 / math.sqrt(np.sum(wa)):.1f} %, barriers 7 and 8 "
                  f"{100 * mb:+.1f} +- {100 / math.sqrt(np.sum(wb)):.1f} %, difference {100 * (ma - mb):+.1f} +- "
                  f"{100 * sd:.1f} % (z {(ma - mb) / sd:.1f})."]
        L.append("")
    L += ["Chemistry-free baselines (local MD, same estimator and test):", ""]
    for k, g in sorted(md["groups"].items()):
        cells = []
        for q in ("eta", "lambda"):
            t = g.get(q, {}).get("tail") or {}
            cells.append(f"{q} {100 * t['relative_change']:+.1f} % (z {t['z']:+.1f})" if t.get("tested") else f"{q} not tested")
        L.append(f"* {k} ({len(g['runs'])} runs): " + "; ".join(cells))
    L += ["", "Reading, with the limits of 8 replicas and of this table:", "",
          "* One flag among 18 tests is what chance gives about 1 time in 6 (1 - 0.99^18 = 0.17), and the sum of "
          "z^2 is not significant. The flag alone does not show a cutoff problem.",
          "* Against that, the pooled eta change is positive, and it is largest at barrier 6.5 in all three "
          "families. If that is real, the plateau rule cuts off a slow eta contribution that depends on the "
          "barrier, which would bias the barrier comparison of eta (the D2 'eta 7 vs 6.5 +6 %' is of that size). "
          "A candidate mechanism is the stress carried by transient, rotating bonded pairs (more frequent at the "
          "lower barrier: the all-bond formation rate is 4.5x higher at 6.5 than at 8); it is a hypothesis, not "
          "shown.",
          "* A shear-stress tail cannot come from the composition itself: a scalar relaxation does not couple to "
          "the traceless stress at zero wave vector (Curie principle), so tau_chem is not the time scale to "
          "expect for eta.",
          "* The point-particle gas (no rotation, no chemistry) also shows a positive eta change (z about 2), "
          "the two-site gas a negative one: at this noise level the test cannot tell a general bias of the "
          "plateau rule from chance.",
          "", "The decisive check needs the stored correlation functions: `gk_check.py` (read-only) repeats, for "
          "every finished state with one procedure, the integral at multiples of t_cut, at common cutoffs for all "
          "states (so the barrier comparison can be redone with one cutoff), per replica and leave-one-out, and "
          "the Einstein-Helfand estimate, which needs no cutoff choice.", ""]
    return L


def cmd_report(a):
    c = json.load(open(os.path.join(OUT, "collision.json")))
    md = json.load(open(os.path.join(OUT, "md_baselines.json")))
    trj = json.load(open(os.path.join(OUT, "trajectories.json")))
    summ = json.load(open(a.summary))
    rho = 0.005
    full, ts = c["potentials"]["lj_full"]["by_T"]["1.0"], c["potentials"]["lj_ts_2.5"]["by_T"]["1.0"]
    old = {("ts" if r["r_c"] else "full"): r for r in json.load(open(os.path.join(HERE, "models", "lj_reference.json")))["rows"]}
    D_full, D_ts = full["nD_2"] / rho, ts["nD_2"] / rho
    G = md["groups"]
    pt, db = G.get("LJ_point rho 0.005"), G.get("LJ_dumbbell rho 0.005")
    pt2, db2 = G.get("LJ_point rho 0.01"), G.get("LJ_dumbbell rho 0.01")
    kpp, kmm = _k(trj, "point:point"), _k(trj, "monomer:monomer")
    kmd, kdd = _k(trj, "monomer:dimer"), _k(trj, "dimer:dimer")
    # exact sphere value of k: 8 T Omega11 / M (dimensional Omega11 of the truncated potential)
    k_exact = 8 * ts["Omega11*"] * dl.hard_sphere_omega(1, 1, 1.0, 0.5)
    D1_m = dl.first_approx_D({"m": kmm["k"]}, 1.0, {"m": rho})
    fam = {}
    for e in summ["states"]:
        if e["N"] != 1000:
            continue
        f = e["model"].split("_")[0]
        fam.setdefault(f, []).append(e)
    L = ["# Dilute-gas check of the self-diffusion reference (Stage 3)", "",
         f"Generated {time.strftime('%Y-%m-%d')} from results/dilute_check/*.json and the interim phase-1 summary "
         f"({os.path.relpath(a.summary, HERE)}). No potential, criterion, gate or production run was changed; the local "
         "MD baselines ran on the development machine with the production engine.", ""]
    L += ["## Summary", ""]
    L += ["| step | D at T* = 1, rho* = 0.005 | relative to the report's reference |", "|---|---|---|"]
    ref = ts["nD_2"] / rho

    def row(name, v, se=None):
        L.append(f"| {name} | {v:.3f}" + (f" +- {se:.3f}" if se else "") + f" | {100 * (v / ref - 1):+.1f} %" + (f" +- {100 * se / ref:.1f} %" if se else "") + " |")
    row("CE, untruncated LJ sphere (tables)", D_full)
    row("CE, truncated-shifted LJ sphere (the report's reference)", D_ts)
    row("MD, truncated-shifted LJ point particles", pt["D_T1"], pt["D_T1_se"])
    row("first approximation, two-site monomer (trajectory Monte Carlo)", D1_m, D1_m * kmm["se"] / kmm["k"])
    row("MD, nonreactive two-site monomer (production mechanics, no chemistry)", db["D_T1"], db["D_T1_se"])
    for f in sorted(fam):
        v = np.array([e["transport"]["D"]["value"] for e in fam[f]])
        se = np.array([e["transport"]["D"]["sem"] for e in fam[f]])
        row(f"production {f} (barriers {', '.join(e['model'].split('_dW')[1] for e in fam[f])}; mean)", float(v.mean()),
            float(math.sqrt(np.sum(se ** 2)) / len(se)))
    L += [""]
    a.lines = L
    _report_sections(a, L, c, md, trj, summ, locals())
    _gk_section(L, summ, md)
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, "report.md"), "w") as f:
        f.write("\n".join(L) + "\n")
    print(f"-> {os.path.join(OUT, 'report.md')}", file=sys.stderr)
    return 0


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("collision")
    c.add_argument("--processes", type=int, default=1)
    c.set_defaults(fn=cmd_collision)
    mp = sub.add_parser("md-prepare")
    mp.add_argument("kind", choices=["point", "dumbbell"])
    mp.add_argument("--rho", type=float, default=0.005)
    mp.add_argument("--time", type=float, default=20000.0)
    mp.add_argument("--replicas", type=int, default=4)
    mp.add_argument("--root", required=True)
    mp.set_defaults(fn=cmd_md_prepare)
    m = sub.add_parser("md")
    m.add_argument("dirs", nargs="+")
    m.set_defaults(fn=cmd_md)
    t = sub.add_parser("trajectories")
    t.add_argument("--pairs", nargs="+", default=["monomer:monomer"])
    t.add_argument("--chunks", type=int, default=8)
    t.add_argument("--n-per-chunk", type=int, default=4000)
    t.add_argument("--processes", type=int, default=4)
    t.add_argument("--dt", type=float, default=1e-3)
    t.add_argument("--seed", type=int, default=0)
    t.set_defaults(fn=cmd_trajectories)
    r = sub.add_parser("report")
    r.add_argument("--summary", default=os.path.join(HERE, "results", "stage3", "latest", "summary.json"))
    r.set_defaults(fn=cmd_report)
    a = p.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
