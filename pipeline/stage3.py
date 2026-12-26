#!/usr/bin/env python3
"""Stage 3 - production MD and transport properties.

    python3 pipeline/stage3.py reference                 # dilute-gas CE reference of the truncated LJ (exact scattering)
    python3 pipeline/stage3.py prepare-validation [opt]  # transport benchmarks (LJ point particles, nonreactive
                                                         #   two-site monomers, sampling/dt checks of a reactive state)
    python3 pipeline/stage3.py prepare-production        # replicas of the reviewed Stage-2 production matrix only
    python3 pipeline/stage3.py status [--resubmit]
    python3 pipeline/stage3.py run-local CAMPAIGN
    python3 pipeline/stage3.py collect [--group validation|production]
                                                         # GK + Helfand + D, UQ, theory -> stage3/<group>.json, figures

Every reported coefficient carries its value, 95 % replica interval, the
selected correlation window, production duration, replica count and
convergence flag; an unresolved integral is reported as unresolved (NaN
value), never as a number. Checks done for every state:
  * GK (multiple-tau correlator) against Einstein-Helfand (stored moments),
    both evaluated as int_0^t (1 - s/t) C(s) ds at the same t;
  * molecular (COM) against site pressure tensor (the GK integrals must agree:
    they differ by a time derivative of a bounded quantity);
  * total energy current J against the A-site-localized J_A (same integral);
  * isotropy: the per-axis heat-current integrals and the diagonal against the
    off-diagonal shear components;
  * the selected window against the measured chemical relaxation time (the
    window must exceed it, or the bulk viscosity / conductivity misses the
    slow chemical contribution).
"""

from __future__ import annotations

import argparse
import glob
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from patchy import io, workflow as wf, transport as tr, kinetics as kin, theory, figures  # noqa: E402
from patchy.stats import replica_ci  # noqa: E402

STAGE = "stage3"
GATE2 = os.path.join(HERE, "gates", "stage2.json")
LJREF = os.path.join(HERE, "models", "lj_reference.json")


def sdir(*p):
    return os.path.join(wf.ROOT, STAGE, *p)


def cmd_reference(a):
    from patchy import collision
    out = {"description": "Chapman-Enskog (second approximation) transport of the LJ potential truncated at 2.5 "
                          "and shifted in energy, from direct classical scattering (patchy/collision.py), m = 1",
           "T": 1.0, "rows": []}
    for rc in [2.5, None]:
        phi = (lambda r, rc=rc: collision.lj(r, rc)) if rc else collision.lj
        t = collision.transport(phi, 1.0, 1.0, b_max=rc or 6.0, ng=48, nb=600)
        t = {k: float(v) for k, v in t.items()}
        t["r_c"] = rc
        out["rows"].append(t)
        print(f"r_c {rc}: eta {t['eta_2']:.5f} lambda {t['lambda_2']:.5f} nD {t['nD_2']:.5f} Omega22* {t['Omega22*']:.4f}")
    with open(LJREF, "w") as f:
        json.dump(out, f, indent=1)
    print(f"-> {LJREF}")
    return 0


def sampling_transport(m, dt, every_tau=0.005, series_every=20, diffusion_tau=0.1):
    ce = max(1, int(round(every_tau / dt)))
    s = wf.sampling_for(m, {}) if m else {}
    s.update({"thermo_every": 20 * ce, "currents_every": ce, "series_every": series_every, "bonds_every": 10 * ce,
              "kinetics_every": max(1, ce // 5), "structure_every": 2000 * ce,
              "diffusion_every": max(1, int(round(diffusion_tau / dt))), "vacf_lags": 2000, "vacf_stride": 50,
              "intermittent_lags": 2000})
    return s


def cmd_prepare_validation(a):
    db = io.load_db()
    tasks = []
    ref_model = io.model(db, "D3_dW7")
    nonreactive = dict(io.model_params(ref_model), nonreactive=True)

    def add(cfg, hours, label):
        d = sdir("validation", cfg["id"])
        wf.write_run(d, cfg, provenance={"stage": STAGE, "campaign": a.campaign, "benchmark": label})
        tasks.append({"kind": "md", "dir": d, "input": "config.json", "hours": hours})

    for rho in a.lj_densities:
        for rep in range(a.replicas):
            stages = [wf.stage("prep", "langevin", 50.0, gamma=1.0), wf.stage("equilibration", "nve", 100.0),
                      wf.stage("production", "nve", a.lj_time, sample=True)]
            cfg = wf.md_config(None, rho, a.n, a.lj_dt, rep, stages, tag="ljpoint",
                               sampling=sampling_transport(None, a.lj_dt, every_tau=0.01, series_every=50),
                               mechanics={"m_a": 1.0, "m_b": 0.0, "l": 1.0}, model_params=nonreactive,
                               model_id="LJ_point")
            add(cfg, (a.lj_time + 150) / a.lj_dt * wf.bench_seconds_per_step(a.n, rho) / 3600, "lj_point")
    for rho in a.nr_densities:
        for rep in range(a.replicas):
            stages = [wf.stage("prep", "langevin", 50.0, gamma=1.0), wf.stage("equilibration", "nve", 100.0),
                      wf.stage("production", "nve", a.nr_time, sample=True)]
            cfg = wf.md_config(None, rho, a.n, a.nr_dt, rep, stages, tag="nonreactive",
                               sampling=sampling_transport(None, a.nr_dt, series_every=50), model_params=nonreactive,
                               model_id="LJ_twosite_nonreactive")
            add(cfg, (a.nr_time + 150) / a.nr_dt * wf.bench_seconds_per_step(a.n, rho) / 3600, "nonreactive")
    # reactive convergence checks: sampling frequency and time step on one approved state
    for spec in a.reactive or []:
        mid, rho = spec.split(":")
        rho = float(rho)
        m = io.model(db, mid)
        for label, dt, every in [("ref", a.dt, 0.005), ("coarse", a.dt, 0.025), ("dt2", 2 * a.dt, 0.005)]:
            for rep in range(a.replicas):
                mc_state = os.path.join(wf.ROOT, "stage1", "mc", wf.mc_id(mid, rho, a.n, rep % 4), "state.json")
                stages = [wf.stage("prep", "langevin", 20.0, gamma=1.0), wf.stage("equilibration", "nve", a.react_eq),
                          wf.stage("production", "nve", a.react_time, sample=True)]
                cfg = wf.md_config(m, rho, a.n, dt, rep, stages, tag=f"conv{label}",
                                   sampling=sampling_transport(m, dt, every_tau=every),
                                   init={"from": "state", "path": "", "keep_velocities": False})
                d = sdir("validation", cfg["id"])
                cfg["init"]["path"] = os.path.relpath(mc_state, d)
                add(cfg, (a.react_time + a.react_eq + 20) / dt * wf.bench_seconds_per_step(a.n, rho) / 3600,
                    f"reactive_{label}")
    p = wf.write_tasks(STAGE, a.campaign, tasks)
    sb = wf.render_sbatch(p, "stage3.py", cores_per_element=a.cores, partition=a.partition, account=a.account, mem=a.mem_per_cpu)
    print(f"{len(tasks)} validation runs ({sum(t['hours'] for t in tasks):.1f} core-h) -> {p}\nsubmit: sbatch {sb}")
    return 0


def cmd_prepare_production(a):
    if not os.path.exists(GATE2):
        raise SystemExit("no gates/stage2.json: run Stage 2 and `stage2.py gate --write`")
    g = io.read_json(GATE2)
    if not g.get("reviewed") and not a.allow_unreviewed:
        raise SystemExit("the production matrix of gates/stage2.json has not been reviewed (set \"reviewed\": true "
                         "after checking the cost estimates and pilot convergence)")
    db = io.load_db()
    tasks = []
    s2 = io.read_json(os.path.join(wf.ROOT, "stage2", "summary.json"))
    tau_meas = {(e["model"], e["rho"], e["N"]): e["tau_chem"] for e in s2["states"]}
    for e in g["production_matrix"]:
        m = io.model(db, e["model"])
        dt = e["dt"]
        tau = tau_meas.get((e["model"], e["rho"], e["N"]), float("nan"))
        t_eq = max(100.0, 2 * tau) if tau == tau else 100.0
        for rep in range(e["replicas"]):
            mc_state = os.path.join(wf.ROOT, "stage1", "mc", wf.mc_id(e["model"], e["rho"], e["N"], rep % a.mc_replicas),
                                    "state.json")
            stages = [wf.stage("prep", "langevin", 20.0, gamma=1.0), wf.stage("equilibration", "nve", t_eq),
                      wf.stage("production", "nve", e["t_production"], sample=True)]
            cfg = wf.md_config(m, e["rho"], e["N"], dt, rep, stages, tag="prod", sampling=sampling_transport(m, dt),
                               init={"from": "state", "path": "", "keep_velocities": False})
            d = sdir("production", cfg["id"])
            cfg["init"]["path"] = os.path.relpath(mc_state, d)
            wf.write_run(d, cfg, provenance={"stage": STAGE, "campaign": a.campaign, "gate": os.path.relpath(GATE2, io.REPO),
                                             "t_eq": t_eq, "tau_chem_measured": tau})
            tasks.append({"kind": "md", "dir": d, "input": "config.json", "hours": e["core_hours_per_replica"]})
    p = wf.write_tasks(STAGE, a.campaign, tasks)
    sb = wf.render_sbatch(p, "stage3.py", cores_per_element=a.cores, partition=a.partition, account=a.account, mem=a.mem_per_cpu)
    print(f"{len(tasks)} production replicas ({sum(t['hours'] for t in tasks):.0f} core-h) -> {p}\nsubmit: sbatch {sb}")
    return 0


def cmd_status(a):
    for p in sorted(glob.glob(sdir("tasks", "*.tsv"))):
        if p.endswith(("_rerun.tsv", "_failed.tsv")):
            continue
        wf.print_status(p)
        if a.resubmit:
            rr, nr, ff, nf, _ = wf.resubmit_list(p)
            if nr:
                print(f"  rerun {nr}: sbatch {wf.render_sbatch(rr, 'stage3.py', cores_per_element=a.cores, partition=a.partition, account=a.account, mem=a.mem_per_cpu)}")
            if nf:
                print(f"  {nf} failed runs listed in {ff}: inspect before rerunning")
    return 0


def cmd_run_local(a):
    p = sdir("tasks", a.campaign + ".tsv")
    wf.run_local(p, a.jobs)
    wf.print_status(p)
    return 0


# ---------------------------------------------------------------- analysis

def helfand_equivalent(lags, c, t):
    """int_0^t (1 - s/t) C(s) ds: what the Helfand estimator converges to at lag t."""
    m = lags <= t
    s = lags[m]
    return float(np.trapezoid(c[m] * (1 - s / t), s))


def state_transport(dirs, db):
    """All coefficients of one state (list of replica run directories)."""
    res = [io.read_json(os.path.join(d, "results.json")) for d in dirs]
    cfg = io.read_json(os.path.join(dirs[0], "config.json"))
    out = {"model": cfg["model_id"], "rho": cfg["density"], "N": cfg["n"], "dt": cfg["dt"], "replicas": len(dirs),
           "duration_per_replica": float(np.mean([r["production_time"] for r in res])),
           "runs": [os.path.basename(d) for d in dirs], "coefficients": {}, "checks": {}}
    tau_chem = float("nan")
    if not cfg["model"].get("nonreactive"):
        try:
            mdl = io.model(db, cfg["model_id"])
            tc = min(mdl["states"], key=lambda x: abs(x["rho"] - cfg["density"]))["collision_time"]
            rates = [kin.rates(d, collision_time=tc) for d in dirs]  # lag grid in collision times (2026-12-26)
            k = kin.combine(rates)
            out["kinetics"] = {kk: k[kk] for kk in ["kf", "kb", "tau_chem", "K_kin", "K_eq_rt"]}
            out["kinetics"]["formations"] = k["formations"]
            out["kinetics"]["dissociations"] = k["dissociations"]
            st = k.get("stable") or {}
            out["kinetics"]["stable"] = {kk: st.get(kk) for kk in ["plateau_lag", "kf", "kb", "nf", "nd", "tau_chem",
                                                                   "K_kin", "K_eq", "stabilised_fraction"]}
            # the composition relaxes with the stable bonds; the ACF value is the fallback
            tau_chem = st.get("tau_chem") or k["tau_chem"]["mean"]
        except Exception as e:
            out["kinetics_error"] = repr(e)
    for coef, kind, form in [("eta", "shear", "mol"), ("eta_site", "shear", "site"), ("eta_V", "bulk", "mol"),
                             ("eta_V_site", "bulk", "site"), ("lambda", "heat", "mol"), ("lambda_A", "heat_A", "mol")]:
        g = tr.gk(res, kind, form)
        entry = {k: g[k] for k in ["converged", "value", "sem", "ci95", "t_cut"]}
        if g["converged"]:
            entry["tail"] = g["tail"]
            lags = np.asarray(g["lags"])
            c = np.asarray(g["c_mean"])
            t_h = 2 * g["t_cut"]
            hv = []
            for d in dirs:
                hl, hc = tr.helfand_moments(d, kind, form)
                if hl is not None and len(hl) and hl[-1] >= t_h:
                    hv.append(float(np.interp(t_h, hl, hc)))
            entry["helfand_at_2tcut"] = replica_ci(hv)
            entry["gk_equivalent_at_2tcut"] = helfand_equivalent(lags, c, t_h)
            entry["window_over_tau_chem"] = g["t_cut"] / tau_chem if tau_chem == tau_chem and tau_chem > 0 else None
            entry["window_covers_chemistry"] = bool(not (tau_chem == tau_chem) or g["t_cut"] >= 3 * tau_chem)
        entry["running"] = {"t": g["lags"], "I": g["I_mean"], "I_sem": g["I_sem"]}
        out["coefficients"][coef] = entry
    # self-diffusion of the units: MSD and VACF
    dm = [tr.diffusion_msd(r) for r in res]
    dv = [tr.diffusion_vacf(r) for r in res]
    # the production must run at zero total momentum (barycentric frame)
    pmax = 0.0
    for d in dirs:
        x, cols = io.series(d, "thermo")
        if x is not None and len(x):
            t0 = io.read_json(os.path.join(d, "results.json"))
            t0 = t0["time"] - t0["production_time"]
            sel = x[:, 0] >= t0 - 1e-12
            pmax = max(pmax, float(np.abs(x[sel][:, [cols.index("p_x"), cols.index("p_y"), cols.index("p_z")]]).max()))
    out["checks"]["max_total_momentum"] = pmax
    out["checks"]["momentum_ok"] = bool(pmax < 1e-8 * cfg["n"])
    out["coefficients"]["D_msd"] = dict(replica_ci([x["D"] for x in dm]), converged=all(x["D"] == x["D"] for x in dm))
    out["coefficients"]["D_vacf"] = dict(replica_ci([x["all"] for x in dv]), converged=True)
    out["coefficients"]["D_conditional"] = {k: replica_ci([x.get(k) for x in dv]) for k in
                                            ["free_persistent", "bonded_persistent"]}
    # consistency checks
    C = out["coefficients"]
    ch = out["checks"]
    for a_, b_ in [("eta", "eta_site"), ("eta_V", "eta_V_site"), ("lambda", "lambda_A")]:
        if C[a_]["converged"] and C[b_]["converged"]:
            diff = C[a_]["value"] - C[b_]["value"]
            err = math.hypot(C[a_]["ci95"] or 0, C[b_]["ci95"] or 0)
            ch[f"{a_}_vs_{b_}"] = {"diff": diff, "ci95": err, "consistent": bool(abs(diff) <= max(err, 1e-12))}
    for c_ in ["eta", "eta_V", "lambda"]:
        e = C[c_]
        if e["converged"] and e["helfand_at_2tcut"]["n"]:
            h = e["helfand_at_2tcut"]
            ch[f"{c_}_gk_vs_helfand"] = {"gk_equivalent": e["gk_equivalent_at_2tcut"], "helfand": h["mean"],
                                         "helfand_ci95": h["ci95"],
                                         "rel": h["mean"] / e["gk_equivalent_at_2tcut"] - 1 if e["gk_equivalent_at_2tcut"] else None}
    if C["D_msd"]["n"] and C["D_vacf"]["n"]:
        ch["D_msd_vs_vacf"] = {"msd": C["D_msd"]["mean"], "vacf": C["D_vacf"]["mean"],
                               "rel": C["D_vacf"]["mean"] / C["D_msd"]["mean"] - 1}
    # isotropy of the heat current: per-axis running integrals at the window
    if C["lambda"]["converged"]:
        tc = C["lambda"]["t_cut"]
        ax = []
        for x in "xyz":
            vals = []
            for r in res:
                l, c = tr.multitau_correlation(r, [f"J_{x}*J_{x}"])
                vals.append(float(np.interp(tc, l, tr.running_integral(l, c))) / (r["volume"] * r["temperature_target"] ** 2))
            ax.append(replica_ci(vals))
        ch["heat_isotropy"] = [{"mean": v["mean"], "ci95": v["ci95"]} for v in ax]
    return out


def theory_for(state, db):
    m = None
    try:
        m = io.model(db, state["model"])
    except KeyError:
        pass
    if state["model"] == "LJ_point":
        ref = io.read_json(LJREF)["rows"][0] if os.path.exists(LJREF) else None
        if not ref:
            return {}
        return {"eta": ref["eta_2"], "lambda": ref["lambda_2"], "D": ref["nD_2"] / state["rho"], "eta_V": 0.0,
                "source": "Chapman-Enskog, truncated-shifted LJ (exact scattering), second approximation"}
    if m is None:
        return {}
    k = state.get("kinetics")
    kk = None
    if k:
        kf_st = (k.get("stable") or {}).get("kf")
        if kf_st is not None and kf_st == kf_st:
            kk = {"kf": kf_st}  # stable-bond rate: the one that relaxes the composition
        elif k["kf"]["mean"] == k["kf"]["mean"]:
            kk = {"kf": k["kf"]["mean"]}
    t = theory.reactive_transport_theory(m, state["rho"], kk)
    ce = t["chapman_enskog_monomer"]
    return {"eta": ce["eta0"], "lambda": ce["lambda_trans"] + ce["lambda_rot_eucken"] + t["lambda_reactive_equilibrium"],
            "lambda_reactive": t["lambda_reactive_equilibrium"], "eta_V": t["eta_V_chemical"], "D": ce["D0"],
            "tau_UV": t["tau_UV"], "f_units": t["composition"]["f_units_in_dimers"],
            "source": t["note"], "kinetics_source": t["kinetics_source"]}


def cmd_collect(a):
    db = io.load_db()
    groups = {}
    for d in sorted(glob.glob(sdir(a.group, "*"))):
        if io.status(d).get("state") != "completed" or not os.path.exists(os.path.join(d, "results.json")):
            continue
        key = os.path.basename(d).rsplit("_r", 1)[0]
        groups.setdefault(key, []).append(d)
    states = []
    for key, dirs in sorted(groups.items()):
        st = state_transport(dirs, db)
        st["key"] = key
        st["theory"] = theory_for(st, db)
        states.append(st)
        C = st["coefficients"]
        th = st["theory"]
        msg = []
        for c in ["eta", "lambda", "eta_V"]:
            e = C[c]
            v = f"{e['value']:.4g} ± {e['ci95']:.2g}" if e["converged"] else "unresolved"
            if e["converged"] and th.get(c):
                v += f" (theory {th[c]:.4g})"
            msg.append(f"{c} {v}")
        msg.append(f"D msd {C['D_msd']['mean']:.4g} vacf {C['D_vacf']['mean']:.4g}" + (f" (theory {th['D']:.4g})" if th.get("D") else ""))
        print(f"{key} [{st['replicas']} reps, {st['duration_per_replica']:.0f} τ]: " + "; ".join(msg))
    out = {"time": time.strftime("%Y-%m-%dT%H:%M:%S"), "git_commit": wf.git_commit(), "group": a.group, "states": states}
    os.makedirs(sdir(), exist_ok=True)
    p = sdir(f"{a.group}.json")
    with open(p, "w") as f:
        json.dump(out, f, indent=1, default=float)
    rows = transport_rows(states, db)
    if rows:
        with open(sdir(f"{a.group}_coefficients.json"), "w") as f:
            json.dump(rows, f, indent=1, default=float)
        fig = sdir("figures", a.group)
        if a.group == "production":
            for num, coef in [(8, "lambda"), (9, "eta"), (10, "eta_V"), (11, "D")]:
                figures.fig_transport_vs_barrier([dict(r) for r in rows], coef, num, fig)
            figures.fig12_vs_tau([dict(r) for r in rows], fig)
            figures.fig13_vs_fd([dict(r) for r in rows], fig)
            figures.fig14_density([dict(r) for r in rows], fig)
        figures.fig15_md_vs_theory([dict(r) for r in rows], fig)
        conv = {"running": []}
        for st in states[:6]:
            e = st["coefficients"]["eta"]
            if e["converged"]:
                conv["running"].append({"label": f"η {st['key']}", "t": e["running"]["t"], "I": e["running"]["I"],
                                        "I_sem": e["running"]["I_sem"], "t_cut": e["t_cut"], "value": e["value"]})
        conv["dt"] = [r for r in rows if r.get("conv") in ("ref", "dt2")]
        for r in conv["dt"]:
            r["dt"] = r["dt_value"]
        conv["N"] = []
        figures.fig16_convergence(conv, fig)
    print(f"-> {p}")
    return 0


def transport_rows(states, db):
    rows = []
    for st in states:
        try:
            m = io.model(db, st["model"])
            D, dW = m["family_D"], m["dW_target"]
        except KeyError:
            D, dW = 0, float("nan")
        k = st.get("kinetics", {})
        tau = float("nan")
        if k:
            tau = (k.get("stable") or {}).get("tau_chem") or k.get("tau_chem", {}).get("mean", float("nan"))
        th = st["theory"]
        st_db = None
        if D:
            st_db = min(m["states"], key=lambda s: abs(s["rho"] - st["rho"]))
        conv = None
        if "_conv" in st["key"]:
            conv = st["key"].split("_conv")[1].split("_")[0]
        for coef, key in [("eta", "eta"), ("lambda", "lambda"), ("eta_V", "eta_V"), ("D", "D_msd")]:
            e = st["coefficients"][key]
            val = e["value"] if "value" in e else e["mean"]
            ci = e["ci95"]
            rows.append({"key": st["key"], "model": st["model"], "D": D or 1, "dW": dW, "rho": st["rho"], "N": st["N"],
                         "dt_value": st["dt"], "coef": coef, "value": val, "ci95": ci,
                         "converged": bool(e.get("converged", True)) and val == val,
                         "t_cut": e.get("t_cut"), "duration": st["duration_per_replica"], "replicas": st["replicas"],
                         "tau_chem": tau, "theory": th.get(coef), "baseline": th.get(coef) or None,
                         "f_units": th.get("f_units"),
                         "tau_chem_over_tau_coll": tau / st_db["collision_time"] if st_db and tau == tau else float("nan"),
                         "conv": conv})
    return rows


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    common = argparse.ArgumentParser(add_help=False)
    wf.add_cluster_args(common)
    sub.add_parser("reference")
    p = sub.add_parser("prepare-validation", parents=[common])
    p.add_argument("--n", type=int, default=1000)
    p.add_argument("--replicas", type=int, default=5)
    p.add_argument("--lj-densities", type=float, nargs="*", default=[0.01, 0.02])
    p.add_argument("--lj-dt", type=float, default=0.005)
    p.add_argument("--lj-time", type=float, default=50000.0)
    p.add_argument("--nr-densities", type=float, nargs="*", default=[0.01])
    p.add_argument("--nr-dt", type=float, default=0.002)
    p.add_argument("--nr-time", type=float, default=20000.0)
    p.add_argument("--reactive", nargs="*", default=[], help="model:rho states for the sampling and dt checks")
    p.add_argument("--dt", type=float, default=1e-4)
    p.add_argument("--react-time", type=float, default=5000.0)
    p.add_argument("--react-eq", type=float, default=500.0)
    p.add_argument("--campaign", default="validation")
    p = sub.add_parser("prepare-production", parents=[common])
    p.add_argument("--mc-replicas", type=int, default=4)
    p.add_argument("--allow-unreviewed", action="store_true")
    p.add_argument("--campaign", default="production")
    p = sub.add_parser("status", parents=[common])
    p.add_argument("--resubmit", action="store_true")
    p = sub.add_parser("run-local")
    p.add_argument("campaign")
    p.add_argument("--jobs", type=int, default=None)
    p = sub.add_parser("collect")
    p.add_argument("--group", default="production", choices=["validation", "production"])
    a = ap.parse_args(argv)
    return {"reference": cmd_reference, "prepare-validation": cmd_prepare_validation,
            "prepare-production": cmd_prepare_production, "status": cmd_status, "run-local": cmd_run_local,
            "collect": cmd_collect}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
