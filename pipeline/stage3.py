#!/usr/bin/env python3
"""Stage 3 - production MD and transport properties.

Scope A (2026-12-28): D, eta, lambda and the reaction kinetics of the 12
validated models at rho* = 0.005, T* = 1, dt* = 5e-5 (criteria: patchy/plan3.py).

    python3 pipeline/stage3.py plan [--write] [--write-gate]  # budget from the Stage-2 pilots -> results/stage3/plan.md
    python3 pipeline/stage3.py prepare [--dry-run]            # phase 1 (needs the approved gates/stage3_plan.json)
    python3 pipeline/stage3.py extend --phase 1|2 --campaign NAME [--dry-run]   # one adaptive round
    python3 pipeline/stage3.py rerun CAMPAIGN                 # unfinished runs of a campaign
    python3 pipeline/stage3.py status [--resubmit]
    python3 pipeline/stage3.py run-local CAMPAIGN
    python3 pipeline/stage3.py collect                        # analyses -> stage3/summary.json, report.md

Transport benchmarks (unchanged):

    python3 pipeline/stage3.py reference                 # dilute-gas CE reference of the truncated LJ (exact scattering)
    python3 pipeline/stage3.py prepare-validation [opt]  # LJ point particles, nonreactive two-site monomers, dt checks
    python3 pipeline/stage3.py collect-validation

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
import shutil
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from patchy import io, workflow as wf, transport as tr, kinetics as kin, theory, figures  # noqa: E402
from patchy import plan3, pilot2  # noqa: E402
from patchy.stats import replica_ci  # noqa: E402

STAGE = "stage3"
GATE2 = os.path.join(HERE, "gates", "stage2.json")  # the Stage-2 closure record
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



# ================================================================ scope A production (2026-12-28)
#
# plan -> (approval of gates/stage3_plan.json) -> prepare (phase 1) ->
# extend --phase 1 (rounds) -> review -> extend --phase 2 (rounds) -> collect

PLAN3 = os.path.join(HERE, "gates", "stage3_plan.json")
RESULTS3 = os.path.join(HERE, "results", "stage3")
SUMMARY2 = os.path.join(HERE, "results", "stage2", "summary.json")
PREDICTIONS = os.path.join(HERE, "models", "analytical_predictions.json")


def _s2():
    import stage2  # the pilots' analysis and run tools (same directory)
    return stage2


# local end-to-end tests only (--criteria / --plan / --summary): a small
# campaign; prepare and extend then need --allow-unapproved
_OVERRIDE = {}


def _criteria():
    if "criteria" in _OVERRIDE:
        return json.loads(json.dumps(_OVERRIDE["criteria"]))
    return json.loads(json.dumps(plan3.CRITERIA3))


def _plan_path():
    return _OVERRIDE.get("plan", PLAN3)


def _summary2_path(a=None):
    return (getattr(a, "summary", None) if a is not None else None) or _OVERRIDE.get("summary", SUMMARY2)


def campaign_states(crit):
    """(model, N, purpose) of the campaign."""
    out = [(m, crit["N_production"], "production") for m in crit["models"]]
    out += [(m, crit["size_test_N"], "size") for m in crit["size_models"]]
    return out


def require_plan(a, phase=1):
    """Stage 2 closed and the Stage-3 plan approved, for this phase, with the
    criteria of this code."""
    if not os.path.exists(GATE2) or io.read_json(GATE2).get("status") != "closed-unresolved":
        raise SystemExit("Stage 2 is not closed: python3 pipeline/stage2.py close --write (then commit)")
    path = _plan_path()
    if not os.path.exists(path):
        raise SystemExit("no gates/stage3_plan.json: python3 pipeline/stage3.py plan --write-gate")
    p = io.read_json(path)
    if p.get("criteria") != _criteria():
        raise SystemExit("gates/stage3_plan.json was written with other criteria than patchy/plan3.CRITERIA3: "
                         "the criteria are frozen; a change needs a new plan and a new approval")
    if not p.get("approved") and not getattr(a, "allow_unapproved", False):
        raise SystemExit("the Stage-3 plan is not approved (gates/stage3_plan.json \"approved\": false); "
                         "review pipeline/results/stage3/plan.md first")
    if p.get("approved") and phase not in p.get("approved_phases", []) and not getattr(a, "allow_unapproved", False):
        raise SystemExit(f"phase {phase} is not approved (gates/stage3_plan.json approved_phases "
                         f"{p.get('approved_phases')}): it needs the project lead's approval after the "
                         "phase-1 review")
    return p


# ---------------------------------------------------------------- plan and budget

def plan_document(summary, db, crit):
    b = plan3.plan_budget(summary, crit)
    bu = plan3.plan_budget(summary, crit, inflate=plan3.UPPER_FACTOR)
    tot, totu = plan3.budget_totals(b), plan3.budget_totals(bu)
    # options: the phase-2 precision of 80 % power at +-5 %, other phase-2
    # targets, a +-5 % size test of eta and lambda
    se5 = plan3.barrier_se_needed(crit["barrier_margin"])
    alt = {}
    for prec in (0.025, crit["precision"][1], round(se5, 4), 0.0124):
        cb = json.loads(json.dumps(crit))
        cb["precision"] = [crit["precision"][0], prec]
        alt[f"{prec:g}"] = {"precision_phase2": prec, "power_analytic": plan3.barrier_power(prec),
                            "totals": plan3.budget_totals(plan3.plan_budget(summary, cb)),
                            "totals_upper": plan3.budget_totals(plan3.plan_budget(summary, cb,
                                                                                  inflate=plan3.UPPER_FACTOR))}
    tb = alt[f"{round(se5, 4):g}"]["totals"]
    # slow chemistry: production per replica if half of the pilot variance of
    # the driving transport coefficient relaxed with tau_chem (OU time average)
    slow = []
    for r in b["rows"]:
        p2 = r["phase2"]
        q = p2["driver"]
        t_half = None
        if q in plan3.OBSERVABLES:
            r8 = r["c"][q] / math.sqrt(r["replicas"] * r["t_pilot"])
            t_half = plan3.time_for(r8, p2["targets"][q], r["t_pilot"], r["tau_chem"], 0.5, 1e9)
        slow.append({"model": r["model"], "t": p2["t"], "driver": q, "t_slow_half": t_half})
    cs = json.loads(json.dumps(crit))
    cs["size_margin"]["eta"] = cs["size_margin"]["lambda"] = 0.05
    ts = plan3.budget_totals(plan3.plan_budget(summary, cs))
    bulk = plan3.bulk_assessment(summary, db, theory, io.model)
    return {"criteria": crit, "budget": b, "budget_upper": bu, "totals": tot, "totals_upper": totu,
            "phase2_alternatives": alt, "slow_sensitivity": slow,
            "options": {"barrier_5pct": {"precision_phase2": se5, "totals": tb},
                        "size_5pct_eta_lambda": {"totals": ts}},
            "barrier_supported_margin_at_target": {
                "precision": crit["precision"][1],
                "margin_80pct_power": crit["precision"][1] / se5 * crit["barrier_margin"],
                "power_at_target": plan3.barrier_power(crit["precision"][1])},
            "bulk": bulk, "t_phase1": {f"{r['model']}:{r['N']}": r["phase1"]["t"] for r in b["rows"] + b["size_rows"]},
            "summary2": {"time": summary.get("time"), "git_commit": summary.get("git_commit")}}


def write_plan_md(P):
    from patchy.plan_text import plan_markdown
    return plan_markdown(P)


def cmd_plan(a):
    summary = io.read_json(_summary2_path(a))
    db = io.load_db()
    crit = _criteria()
    P = plan_document(summary, db, crit)
    out_dir = _OVERRIDE.get("results", RESULTS3)
    text = write_plan_md(P)
    t = P["totals"]
    print(f"Stage 3 plan: phase 1 {t['production_phase1']:.0f}, phase 2 {t['production_phase2']:.0f}, "
          f"size {t['size']:.0f}, campaign {t['campaign']:.0f} core-hours (upper {P['totals_upper']['campaign']:.0f}); "
          f"pilots reused {t['pilots_reused']:.0f}")
    if a.write or a.write_gate:
        os.makedirs(out_dir, exist_ok=True)
        with open(os.path.join(out_dir, "plan.md"), "w") as f:
            f.write(text)
        with open(os.path.join(out_dir, "plan.json"), "w") as f:
            json.dump(P, f, indent=1, default=float)
        print(f"-> {os.path.join(out_dir, 'plan.md')}, plan.json")
    if a.write_gate:
        gp = _plan_path()
        if os.path.exists(gp) and io.read_json(gp).get("approved") and not a.force:
            raise SystemExit(f"{gp} is approved: not overwritten (--force)")
        g = {"status": "proposed", "approved": False, "approved_by": None, "approved_on": None,
             "created": time.strftime("%Y-%m-%dT%H:%M:%S"), "git_commit": wf.git_commit(),
             "criteria": crit, "t_phase1": P["t_phase1"], "totals": P["totals"], "totals_upper": P["totals_upper"],
             "plan": "pipeline/results/stage3/plan.md",
             "note": "approval freezes the criteria: set approved = true (with approved_by / approved_on) only "
                     "after reviewing plan.md; stage3.py prepare refuses an unapproved plan"}
        with open(gp, "w") as f:
            json.dump(g, f, indent=1)
        print(f"-> {gp} (approved: false)")
    return 0


def cmd_approve(a):
    """Record the project lead's approval in gates/stage3_plan.json (the
    criteria must equal CRITERIA3) and add the decision to plan.md."""
    gp = _plan_path()
    g = io.read_json(gp)
    if g.get("criteria") != _criteria():
        raise SystemExit(f"{gp} was written with other criteria: python3 pipeline/stage3.py plan --write-gate first")
    phases = sorted(set(g.get("approved_phases", []) + a.phases))
    g.update({"status": "approved", "approved": True, "approved_by": a.by,
              "approved_on": a.on or time.strftime("%Y-%m-%d"), "option": a.option, "approved_phases": phases,
              "approval_note": a.note or "", "approval_git_commit": wf.git_commit()})
    g.setdefault("approval_history", []).append({k: g[k] for k in ("approved_by", "approved_on", "option",
                                                                   "approved_phases", "approval_note")})
    with open(gp, "w") as f:
        json.dump(g, f, indent=1)
    P = plan_document(io.read_json(_summary2_path(a)), io.load_db(), _criteria())
    P["approval"] = {"approved_by": a.by, "approved_on": g["approved_on"], "option": a.option,
                     "approved_phases": phases, "note": a.note or ""}
    out_dir = _OVERRIDE.get("results", RESULTS3)
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, "plan.md"), "w") as f:
        f.write(write_plan_md(P))
    with open(os.path.join(out_dir, "plan.json"), "w") as f:
        json.dump(P, f, indent=1, default=float)
    print(f"{gp}: approved by {a.by} ({g['approved_on']}), option {a.option}, phases {phases}")
    return 0


# ---------------------------------------------------------------- prepare (phase 1)

def pdir(*p):
    return sdir("production", *p)


def _round_up(t):
    step = 10.0 ** math.floor(math.log10(t)) / 10
    return math.ceil(t / step - 1e-9) * step


def _done_time(d):
    """Production time reached by a run (its checkpoint or results)."""
    for name in ("results.json",):
        p = os.path.join(d, name)
        if os.path.exists(p):
            r = io.read_json(p)
            return float(r.get("production_time", 0.0))
    return 0.0


def _set_production(d, cfg, new, campaign, reason):
    """Production of a run set to `new` (an extension or the continuation of a
    copied pilot), recorded in provenance.json; incomplete unless reached."""
    prov_p = os.path.join(d, "provenance.json")
    prov = io.read_json(prov_p) if os.path.exists(prov_p) else {}
    old = cfg["stages"][-1]["time"]
    if os.path.exists(os.path.join(d, "results.json")):
        k = len(prov.get("extensions", []))
        shutil.copy(os.path.join(d, "results.json"), os.path.join(d, f"results.before_extension{k + 1}.json"))
    prov.setdefault("extensions", []).append({
        "time": time.strftime("%Y-%m-%dT%H:%M:%S"), "git_commit": wf.git_commit(), "campaign": campaign,
        "stage": STAGE, "from_production_time": old, "to_production_time": new, "reasons": reason})
    cfg["stages"][-1]["time"] = new
    with open(os.path.join(d, "config.json"), "w") as fh:
        json.dump(cfg, fh, indent=1)
    with open(prov_p, "w") as fh:
        json.dump(prov, fh, indent=1)
    if os.path.exists(os.path.join(d, "status.json")) and _done_time(d) < new - 1e-9:
        stv = io.status(d)
        stv.update({"state": "incomplete", "message": f"production set from {old:g} to {new:g}"})
        with open(os.path.join(d, "status.json"), "w") as fh:
            json.dump(stv, fh)


def needs_lengthening(d, cfg, new):
    """True when the production planned for run d (and reached) is shorter
    than `new`: extensions only lengthen, never shorten, a replica."""
    return max(cfg["stages"][-1]["time"], _done_time(d)) < new - 1e-9


def _hours(cfg, d=None, sps=None):
    """Core-hours still to run (measured seconds per step when given)."""
    done = _done_time(d) if d else 0.0
    rest = max(cfg["stages"][-1]["time"] - done, 0.0)
    if d is None or done == 0.0:
        rest = sum(x["time"] for x in cfg["stages"][:-1]) + cfg["stages"][-1]["time"] - done
    s = sps or wf.bench_seconds_per_step(cfg["n"], cfg["density"])
    return rest / cfg["dt"] * s / 3600


def cmd_prepare(a):
    """Phase 1: the 4 Stage-2 pilots of every campaign state copied (Stage 2
    stays untouched) and continued, plus new replicas with the identical
    protocol from further Stage-1 MC states, all to the phase-1 production
    of the approved plan."""
    s2 = _s2()
    gp = _plan_path()
    plan = require_plan(a) if not a.dry_run else (io.read_json(gp) if os.path.exists(gp) else None)
    crit = _criteria()
    db = io.load_db()
    summary2 = io.read_json(_summary2_path(a))
    if plan is None:
        plan = {"t_phase1": plan_document(summary2, db, crit)["t_phase1"]}
    sps2 = {(e["model"], e["N"]): e["seconds_per_step"] for e in summary2["states"]}
    tasks, lines = [], []
    for mid, n, purpose in campaign_states(crit):
        R = crit["replicas"] if purpose == "production" else crit["size_replicas"]
        avail = s2.mc_states_from_summary(mid, crit["rho"]) if a.dry_run else s2.mc_states(mid, crit["rho"])
        t = pilot2.tiling(n, avail)
        srcs = avail[t[0]] if t else []
        k = t[1] if t else 1
        pilots = []
        n_pilots = next((e["replicas"] for e in summary2["states"] if e["model"] == mid and e["N"] == n), 0)
        for rep in range(R):
            rid = wf.md_id(mid, crit["rho"], n, crit["dt"], rep)
            p = os.path.join(wf.ROOT, "stage2", "pilot", rid)
            if os.path.exists(os.path.join(p, "config.json")) or (a.dry_run and rep < n_pilots):
                pilots.append((rep, p))
        t1 = plan["t_phase1"].get(f"{mid}:{n}")
        if t1 is None:
            lines.append(f"  {mid} N {n}: not in the plan: skipped")
            continue
        done = [_done_time(p) for _, p in pilots] if not a.dry_run else []
        t1 = _round_up(max([t1] + done))
        sps = sps2.get((mid, n))
        n_new = 0
        ref_cfg = io.read_json(os.path.join(pilots[0][1], "config.json")) if pilots and not a.dry_run else None
        for rep in range(R):
            rid = wf.md_id(mid, crit["rho"], n, crit["dt"], rep)
            d = pdir(rid)
            src_pilot = dict(pilots).get(rep)
            if src_pilot is None and rep >= len(srcs) and not (a.dry_run and not srcs):
                lines.append(f"  {mid} N {n}: only {len(srcs)} Stage-1 MC states: {rep} replicas")
                break
            if a.dry_run:
                n_new += src_pilot is None
                tasks.append({"dir": d, "hours": plan3.core_hours(t1 - (0 if src_pilot is None else
                                                                        summary2_t(summary2, mid, n)), crit["dt"],
                                                                  sps or wf.bench_seconds_per_step(n, crit["rho"]))})
                continue
            if src_pilot is not None:
                fresh = not os.path.exists(d)
                if fresh:
                    shutil.copytree(src_pilot, d)
                    prov = io.read_json(os.path.join(d, "provenance.json"))
                    prov["continued_from"] = {"stage2_pilot": src_pilot, "copied": time.strftime("%Y-%m-%dT%H:%M:%S"),
                                              "production_time": _done_time(d)}
                    with open(os.path.join(d, "provenance.json"), "w") as fh:
                        json.dump(prov, fh, indent=1)
                cfg = io.read_json(os.path.join(d, "config.json"))
                # a fresh copy gets the phase-1 length even if its Stage-2 input
                # still carries the longer target of a cancelled extension round
                # (found 2027-01-01: those pilots ran on to it); a run already
                # extended in Stage 3 is never shortened (a second prepare)
                target = max(t1, _done_time(d)) if fresh else t1
                if (fresh and abs(cfg["stages"][-1]["time"] - target) > 1e-9) or cfg["stages"][-1]["time"] < target:
                    _set_production(d, cfg, target, a.campaign, ["Stage-3 phase 1 (continued Stage-2 pilot)"])
            else:
                n_new += 1
                if os.path.exists(os.path.join(d, "status.json")):
                    cfg = io.read_json(os.path.join(d, "config.json"))  # started: keep its input
                else:
                    if ref_cfg is None:
                        raise SystemExit(f"{mid} N {n}: no Stage-2 pilot to copy the protocol from")
                    # the pilot's input verbatim; only id, seed and initial state differ
                    cfg = json.loads(json.dumps(ref_cfg))
                    cfg["id"] = rid
                    cfg["seed"] = io.seed_of(rid)
                    cfg["init"] = {"from": "state", "path": "", "keep_velocities": False}
                    cfg["stages"][-1]["time"] = t1
                    os.makedirs(d, exist_ok=True)
                    if k > 1:
                        with open(os.path.join(d, "initial_state.json"), "w") as fh:
                            json.dump(pilot2.tile_state(io.read_json(srcs[rep]), k), fh)
                        cfg["init"]["path"] = "initial_state.json"
                    else:
                        cfg["init"]["path"] = os.path.relpath(srcs[rep], d)
                    wf.write_run(d, cfg, provenance={
                        "stage": STAGE, "campaign": a.campaign, "purpose": purpose, "initial_state": srcs[rep],
                        "tiling": k, "protocol_from": pilots[0][1], "plan": os.path.relpath(gp, io.REPO)})
            tasks.append({"kind": "md", "dir": d, "input": "config.json", "hours": _hours(cfg, d, sps)})
        lines.append(f"  {mid} N {n} ({purpose}): {len(pilots)} pilots continued + {n_new} new replicas, "
                     f"production {t1:g}")
    print("\n".join(lines), file=sys.stderr)
    total = sum(t["hours"] for t in tasks)
    if a.dry_run:
        print(f"dry run: {len(tasks)} runs, {total:.0f} core-hours in phase 1 (nothing written)", file=sys.stderr)
        return 0
    p = wf.write_tasks(STAGE, a.campaign, tasks)
    sb = wf.render_sbatch(p, "stage3.py", cores_per_element=a.cores, partition=a.partition, account=a.account,
                          mem=a.mem_per_cpu)
    print(f"{len(tasks)} runs ({total:.0f} core-hours) -> {p}", file=sys.stderr)
    print(sb)
    return 0


def summary2_t(summary2, mid, n):
    e = next((x for x in summary2["states"] if x["model"] == mid and x["N"] == n), None)
    return e["duration_total"] / e["replicas"] if e else 0.0


# ---------------------------------------------------------------- analysis

def equilibrium_mc(mid, rho):
    r = next((x for x in _s2().equilibrium_reference().get(mid, []) if abs(x["rho"] - rho) < 1e-12), None)
    return r


def gk_curves(res, T):
    """Shear-stress (molecular form) and heat-current autocorrelations of one
    replica, scaled to the NVE Green-Kubo formula at the replica temperature T
    (Stage 2 used the target)."""
    curves = {}
    for q, fn in (("eta", lambda: tr.shear_acf(res, "mol")), ("lambda", lambda: tr.heat_acf(res, "J"))):
        lags, c = fn()
        c = np.asarray(c, float) * (res["temperature_target"] / T) ** plan3.GK_T_POWER[q]
        curves[q] = (np.asarray(lags, float), c)
    return curves


def replica_values(d, db):
    """Everything the Stage-3 estimators need from one replica."""
    s2 = _s2()
    r = s2.analyse_run(d, db)
    res = io.read_json(os.path.join(d, "results.json"))
    T = r["thermo"]["T"]["mean"]
    curves = gk_curves(res, T)
    return {"dir": d, "model": r["model"], "N": r["N"], "T": T, "K": r["K_md"], "f": r["f_units_md"],
            "D": r["D_self"], "kin": r["kinetics"], "t": res["production_time"],
            "sps": res["seconds_per_step"], "curves": curves, "state": r["state"]}


def gk_window(vals, q):
    lags = None
    cs = []
    for v in vals:
        l, c = v["curves"][q]
        if lags is None or len(l) < len(lags):
            lags = l
        cs.append(c)
    n = len(lags)
    C = np.array([c[:n] for c in cs])
    w = tr.select_window(lags, C)
    I = np.array([tr.running_integral(lags, c) for c in C])
    return lags, I, w


def state_raw(vals, crit):
    """Per-replica values of one state: transport at the common Green-Kubo
    cut, D, K, composition, lasting-dimer kinetics at the pooled plateau lag."""
    mid, n = vals[0]["model"], vals[0]["N"]
    T = np.array([v["T"] for v in vals])
    out = {"model": mid, "N": n, "replicas": len(vals), "T": T.tolist(),
           "t_per_replica": float(min(v["t"] for v in vals)), "dirs": [v["dir"] for v in vals],
           "seconds_per_step": float(np.mean([v["sps"] for v in vals])), "y": {}, "gk": {}}
    for q in ("eta", "lambda"):
        lags, I, w = gk_window(vals, q)
        if w["converged"]:
            k = int(np.searchsorted(lags, w["t_cut"]))
            out["y"][q] = I[:, k].tolist()
            out["gk"][q] = {"t_cut": w["t_cut"], "lags": lags.tolist(), "I": I.tolist()}
        else:
            out["y"][q] = [float("nan")] * len(vals)
            out["gk"][q] = {"t_cut": float("nan"), "reason": w.get("reason")}
    out["y"]["D"] = [v["D"] if v["D"] is not None else float("nan") for v in vals]
    out["y"]["K"] = [v["K"] if v["K"] is not None else float("nan") for v in vals]
    mc = equilibrium_mc(mid, crit["rho"]) or {}
    out["mc"] = {"K_app": mc.get("K_app"), "K_app_se": mc.get("K_app_se"), "f_units": mc.get("f_units")}
    out["f"] = [v["f"] if v["f"] is not None else float("nan") for v in vals]
    pooled = kin.combine([v["kin"] for v in vals])
    out["pooled_kinetics"] = {k: pooled[k] for k in ("formations", "dissociations", "kf_pooled", "kb_pooled",
                                                     "kf_pooled_rel", "kb_pooled_rel")}
    out["pooled_kinetics"]["stable"] = pooled.get("stable")
    L = (pooled.get("stable") or {}).get("plateau_lag")
    per = [plan3.replica_kinetics(v["kin"].get("stable"), L) if L is not None else None for v in vals]
    out["per_kinetics"] = per
    for q in plan3.KINETICS:
        out["y"][q] = [p[q] if p else float("nan") for p in per]
    out["y"]["kf_all"] = [v["kin"].get("kf", float("nan")) for v in vals]
    rhoM = [v["kin"].get("rho_M") for v in vals if v["kin"].get("rho_M")]
    out["rho_M"] = float(np.mean(rhoM)) if rhoM else None
    return out


LINEAR = ("D", "eta", "lambda", "K")


def family_slopes(raws, crit):
    """Control-variate coefficients common to the production states of each
    family: d q / dT (linear quantities), d ln q / dT (rates), and with the
    composition as second covariate."""
    out = {}
    for f in plan3.FAMILIES:
        rs = [r for r in raws if r["model"].startswith(f"D{f}_") and r["N"] == crit["N_production"]]
        o = {}
        for q in list(LINEAR) + list(plan3.KINETICS) + ["kf_all"]:
            log = q not in LINEAR
            g = {r["model"]: (r["y"][q], {"T": [t - 1 for t in r["T"]]}) for r in rs}
            s1, dof1 = plan3.common_slopes(g, ["T"], log=log)
            o[q] = {"T": s1["T"], "dof": dof1}
            if q in ("D", "eta", "lambda") and all(r["mc"].get("f_units") for r in rs):
                g2 = {r["model"]: (r["y"][q], {"T": [t - 1 for t in r["T"]],
                                               "f": [x - r["mc"]["f_units"] for x in r["f"]]}) for r in rs}
                s2_, dof2 = plan3.common_slopes(g2, ["T", "f"], log=False)
                o[q]["with_composition"] = {"T": s2_["T"], "f": s2_["f"], "dof": dof2}
        out[f] = o
    return out


def state_estimates(raw, slopes, crit, phase=None):
    """Estimates at T = 1 of one state (primary: temperature control variate
    with the family coefficient; secondary: temperature and composition)."""
    fam = int(raw["model"][1])
    sl = slopes[fam]
    Tc = [t - 1 for t in raw["T"]]
    target = crit["precision"][(phase or 2) - 1]
    e = {"model": raw["model"], "N": raw["N"], "replicas": raw["replicas"], "t_per_replica": raw["t_per_replica"],
         "T_mean": float(np.mean(raw["T"])), "T_range": [min(raw["T"]), max(raw["T"])], "transport": {}}
    for q in ("D", "eta", "lambda"):
        est = plan3.cv_fixed(raw["y"][q], {"T": Tc}, {"T": sl[q]["T"][0]})
        if q in raw["gk"]:
            g = raw["gk"][q]
            est["t_cut"] = g["t_cut"]
            if g.get("I"):
                est["tail"] = plan3.slow_tail(g["lags"], g["I"], g["t_cut"], est["value"], raw["t_per_replica"],
                                              target, crit)
            else:
                est["reason"] = g.get("reason")
                est["value"] = float("nan")
        wc = sl[q].get("with_composition")
        if wc and raw["mc"].get("f_units"):
            fc = [x - raw["mc"]["f_units"] for x in raw["f"]]
            e2 = plan3.cv_fixed(raw["y"][q], {"T": Tc, "f": fc}, {"T": wc["T"][0], "f": wc["f"][0]})
            est["composition_adjusted"] = {k: e2[k] for k in ("value", "sem", "dof")}
            v1 = est["sem"] ** 2
            est["slow_fraction"] = (float(min(max(1 - e2["sem"] ** 2 / v1, 0.0), 1.0))
                                    if plan3._fin(v1) and v1 > 0 and plan3._fin(e2["sem"]) else 0.0)
        e["transport"][q] = est
    K = plan3.cv_fixed(raw["y"]["K"], {"T": Tc}, {"T": sl["K"]["T"][0]})
    if plan3._fin(K.get("value")) and K["value"]:
        K["log_se"] = K["sem"] / K["value"]
    e["K"] = K
    e["mc"] = raw["mc"]
    e["kinetics"] = plan3.kinetics_estimates(raw["per_kinetics"], raw["T"], raw["pooled_kinetics"],
                                             {q: sl[q]["T"][0] for q in plan3.KINETICS}, raw.get("rho_M"))
    e["kinetics"]["kf_all"] = plan3.cv_fixed(raw["y"]["kf_all"], {"T": Tc}, {"T": sl["kf_all"]["T"][0]}, log=True)
    tc = e["kinetics"].get("tau_chem")
    e["tau_chem"] = tc["value"] if tc else None
    e["seconds_per_step"] = raw["seconds_per_step"]
    return e


def analyse_campaign(db, crit, include_unfinished=False, extra_dirs=None):
    """Raw values and estimates of every campaign state with all replicas
    finished (others listed as unfinished)."""
    by = {}
    for d in sorted(glob.glob(pdir("*"))):
        if not os.path.exists(os.path.join(d, "config.json")):
            continue
        cfg = io.read_json(os.path.join(d, "config.json"))
        by.setdefault((cfg["model_id"], cfg["n"]), []).append(d)
    for key, dirs in (extra_dirs or {}).items():
        by.setdefault(key, []).extend(dirs)
    raws, unfinished = [], {}
    for key, dirs in sorted(by.items()):
        un = [d for d in dirs if io.status(d).get("state") != "completed"]
        if un and not include_unfinished:
            unfinished[key] = un
            continue
        dirs = [d for d in dirs if os.path.exists(os.path.join(d, "results.json"))]
        if not dirs:
            continue
        try:
            raws.append(state_raw([replica_values(d, db) for d in dirs], crit))
        except Exception as ex:  # reported, never silently dropped
            unfinished[key] = [f"analysis failed: {ex!r}"]
    slopes = family_slopes(raws, crit)
    return raws, slopes, unfinished


# ---------------------------------------------------------------- extend

def cmd_extend(a):
    """One adaptive round of a phase: every finished campaign state whose
    estimates miss the phase targets (plan3.needs; size states: the size
    targets) is lengthened on all replicas, within the per-replica budget."""
    require_plan(a, a.phase)
    crit = _criteria()
    db = io.load_db()
    raws, slopes, unfinished = analyse_campaign(db, crit)
    tasks, lines = [], []
    for key, dirs in sorted(unfinished.items()):
        for d in dirs:
            if os.path.isdir(d):
                cfg = io.read_json(os.path.join(d, "config.json"))
                tasks.append({"kind": "md", "dir": d, "input": "config.json", "hours": _hours(cfg, d)})
        lines.append(f"  {key[0]} N {key[1]}: {len(dirs)} unfinished: continue")
    size_tg = plan3.size_targets(crit)
    for raw in raws:
        e = state_estimates(raw, slopes, crit, a.phase)
        mid, n = e["model"], e["N"]
        if n == crit["size_test_N"]:
            reqs = size_needs(e, {q: v[1] for q, v in size_tg.items()}, crit)
        else:
            reqs = plan3.needs(e, a.phase, crit)
            if a.phase == 2 and mid in crit["size_models"]:
                reqs += size_needs(e, {q: v[0] for q, v in size_tg.items()}, crit)
        T = e["t_per_replica"]
        if not reqs:
            lines.append(f"  {mid} N {n}: phase {a.phase} met (production {T:g})")
            continue
        new = plan3.extended_time(T, reqs, crit)
        per = e["seconds_per_step"] / crit["dt"] / 3600
        cap = crit["max_core_hours_per_replica"]
        if T * per >= cap * (1 - 1e-9):
            lines.append(f"  {mid} N {n}: BUDGET SPENT ({T * per:.0f} core-h per replica): "
                         + "; ".join(r for r, _ in reqs))
            continue
        limited = new * per > cap
        if limited:
            new = math.floor(cap / per / 100.0) * 100.0
        reasons = [r for r, _ in reqs] + (["budget-limited"] if limited else [])
        kept = 0
        for d in raw["dirs"]:
            cfg = io.read_json(os.path.join(d, "config.json"))
            if not needs_lengthening(d, cfg, new):
                kept += 1  # already planned or run at least that long: never shortened
                continue
            if not a.dry_run:
                _set_production(d, cfg, new, a.campaign, reasons)
            tasks.append({"kind": "md", "dir": d, "input": "config.json",
                          "hours": (new - max(_done_time(d), 0.0)) * per})
        if kept:
            reasons.append(f"{kept} replicas already at least {new:g}: kept")
        lines.append(f"  {mid} N {n}: production {T:g} -> {new:g} ({'; '.join(reasons)})")
    print("\n".join(lines), file=sys.stderr)
    if not tasks:
        print(f"{a.campaign}: nothing to run (phase {a.phase} met or budget spent)", file=sys.stderr)
        return 1
    total = sum(t["hours"] for t in tasks)
    if a.dry_run:
        print(f"dry run: {len(tasks)} tasks, {total:.0f} core-hours", file=sys.stderr)
        return 0
    p = wf.write_tasks(STAGE, a.campaign, tasks)
    sb = wf.render_sbatch(p, "stage3.py", cores_per_element=a.cores, partition=a.partition, account=a.account,
                          mem=a.mem_per_cpu)
    print(f"{len(tasks)} MD tasks ({total:.0f} core-hours) -> {p}", file=sys.stderr)
    print(sb)
    return 0


def size_needs(e, targets, crit):
    """Requirements of the size comparison: relative SE of each size
    quantity at most its share of the pair error."""
    T = e["t_per_replica"]
    tmax = crit["extension"]["max_factor"] * T
    out = []
    vals = dict(e["transport"])
    vals.update({q: e["kinetics"].get(q) for q in list(plan3.KINETICS) + ["kf_all"]})
    for q, tg in targets.items():
        r = plan3.rel(vals.get(q))
        if plan3._fin(r) and r > tg:
            if q in ("eta", "lambda"):
                t = plan3.time_for(r, tg, T, e.get("tau_chem") or float("nan"),
                                   (vals[q] or {}).get("slow_fraction"), tmax)
            else:
                t = T * (r / tg) ** 2
            out.append((f"size comparison, {q}: relative error {r:.4f} > {tg:.4f}", t))
    return [(r, t) for r, t in out if t is None or t > T * (1 + 1e-9)]


def cmd_rerun(a):
    rr, nr, ff, nf, _ = wf.resubmit_list(sdir("tasks", a.campaign + ".tsv"))
    if nf:
        print(f"{nf} failed runs listed in {ff}: inspect before rerunning", file=sys.stderr)
    if not nr:
        return 1
    print(f"{nr} {a.campaign} runs to rerun", file=sys.stderr)
    print(wf.render_sbatch(rr, "stage3.py", cores_per_element=a.cores, partition=a.partition, account=a.account,
                           mem=a.mem_per_cpu))
    return 0


# ---------------------------------------------------------------- collect: the scientific analyses

def theory3(e, db, ref):
    """Dilute-gas predictions: Chapman-Enskog (exact scattering, truncated LJ)
    for eta, D and translational lambda, Eucken rotational lambda, the
    Butler-Brokaw reactive lambda at the MC composition; plus the project's
    own analytical predictions if models/analytical_predictions.json exists."""
    m = io.model(db, e["model"])
    kf = (e["kinetics"].get("kf_stable") or {}).get("value")
    t = theory.reactive_transport_theory(m, CRIT_RHO(), {"kf": kf} if plan3._fin(kf) else None)
    out = {"D": ref["nD_2"] / CRIT_RHO(), "eta": ref["eta_2"],
           "lambda_trans": ref["lambda_2"], "lambda_rot": ref["nD_2"] * 1.0,
           "lambda_reactive": t["lambda_reactive_equilibrium"], "tau_UV": t["tau_UV"],
           "source": "Chapman-Enskog 2nd approx., truncated-shifted LJ by exact scattering (models/lj_reference.json) "
                     "+ Eucken rotational term + Butler-Brokaw (baseline; the project's own derivations were not "
                     "supplied)"}
    out["lambda"] = out["lambda_trans"] + out["lambda_rot"] + out["lambda_reactive"]
    if os.path.exists(PREDICTIONS):
        p = io.read_json(PREDICTIONS)
        own = (p.get("models") or {}).get(e["model"])
        if own:
            out["project"] = {"source": p.get("source"), **own}
    return out


def CRIT_RHO():
    return plan3.CRITERIA3["rho"]


def influences(ests, slopes, crit):
    """Well depth, equilibrium composition and chemical timescale, separately.
    composition: the within-state coefficient d q / d f_units (replicas of one
    Hamiltonian differ only in their composition history) times the MC
    composition, as a share of q; well depth: family means against D2 and the
    part the composition coefficient predicts; chemical timescale: within a
    family (K fixed), the slope d ln q / d ln tau_chem."""
    out = {"composition": {}, "well_depth": {}, "chemical_timescale": {}}
    prod = [e for e in ests if e["N"] == crit["N_production"]]
    fam_mean = {}
    for f in plan3.FAMILIES:
        es = [e for e in prod if e["model"].startswith(f"D{f}_")]
        for q in ("D", "eta", "lambda"):
            wc = slopes[f][q].get("with_composition")
            fu = np.mean([e["mc"]["f_units"] for e in es if e["mc"].get("f_units")]) if es else float("nan")
            ys = [e["transport"][q] for e in es if plan3._fin(e["transport"][q].get("value"))]
            if ys:
                w = np.array([1 / y["sem"] ** 2 for y in ys if plan3._fin(y["sem"]) and y["sem"] > 0])
                v = np.array([y["value"] for y in ys if plan3._fin(y["sem"]) and y["sem"] > 0])
                if len(w):
                    fam_mean[(f, q)] = (float(np.sum(w * v) / w.sum()), float(1 / math.sqrt(w.sum())), fu)
            if wc and (f, q) in fam_mean:
                b, bse = wc["f"]
                mval = fam_mean[(f, q)][0]
                out["composition"][f"D{f} {q}"] = {"dq_df": b, "dq_df_se": bse, "f_units_mc": fu,
                                                    "share": b * fu / mval, "share_se": bse * fu / mval}
            # chemical timescale within the family
            pts = [(math.log(e["tau_chem"]), e["transport"][q]) for e in es
                   if e.get("tau_chem") and plan3._fin(e["transport"][q].get("value"))]
            if len(pts) >= 3:
                x = np.array([p[0] for p in pts])
                y = np.array([p[1]["value"] for p in pts])
                s = np.array([p[1]["sem"] for p in pts])
                if np.all(s > 0):
                    W = 1 / s ** 2
                    xc = x - np.sum(W * x) / W.sum()
                    sl = float(np.sum(W * xc * y) / np.sum(W * xc * xc))
                    se = float(1 / math.sqrt(np.sum(W * xc * xc)))
                    ym = float(np.sum(W * y) / W.sum())
                    out["chemical_timescale"][f"D{f} {q}"] = {"dlnq_dlntau": sl / ym, "se": se / abs(ym),
                                                              "tau_range": [float(math.exp(x.min())),
                                                                            float(math.exp(x.max()))]}
    for f in (3, 4):
        for q in ("D", "eta", "lambda"):
            if (f, q) in fam_mean and (2, q) in fam_mean:
                a_, b_ = fam_mean[(f, q)], fam_mean[(2, q)]
                d = a_[0] / b_[0] - 1
                se = (1 + d) * math.hypot(a_[1] / a_[0], b_[1] / b_[0])
                wc = slopes[f][q].get("with_composition")
                pred = wc["f"][0] * (a_[2] - b_[2]) / b_[0] if wc else float("nan")
                out["well_depth"][f"D{f} vs D2 {q}"] = {"rel_diff": d, "se": se,
                                                        "composition_predicted": pred,
                                                        "beyond_composition": d - pred if plan3._fin(pred) else None}
    return out


def collect_document(db, crit):
    raws, slopes, unfinished = analyse_campaign(db, crit)
    # the intermediate sizes: Stage-2 pilots (not extended), for the size trend
    s2_dirs = {}
    for mid in crit["size_models"]:
        for n in crit["size_trend_N"]:
            ds = sorted(glob.glob(os.path.join(wf.ROOT, "stage2", "pilot",
                                               f"{mid}_rho{wf.fmt(crit['rho'])}_N{n}_dt{wf.fmt(crit['dt'])}_nve_r*")))
            ds = [d for d in ds if os.path.exists(os.path.join(d, "results.json"))]
            if ds:
                s2_dirs[(mid, n)] = ds
    trend_raws = []
    for (mid, n), ds in s2_dirs.items():
        try:
            trend_raws.append(state_raw([replica_values(d, db) for d in ds], crit))
        except Exception as ex:
            unfinished[(mid, n)] = [f"analysis failed: {ex!r}"]
    ests = [state_estimates(r, slopes, crit) for r in raws]
    trend = [state_estimates(r, slopes, crit) for r in trend_raws]
    E = {(e["model"], e["N"]): e for e in ests}
    ref = io.read_json(LJREF)["rows"][0]
    for e in ests:
        e["theory"] = theory3(e, db, ref)
    comp = plan3.composition_tests({f"{e['model']} N{e['N']}": {"K": e["K"], "K_mc": e["mc"]["K_app"],
                                                                "K_mc_se": e["mc"]["K_app_se"] or 0.0}
                                    for e in ests if e["mc"].get("K_app")}, crit)
    size = {}
    for mid in crit["size_models"]:
        a_, b_ = E.get((mid, crit["N_production"])), E.get((mid, crit["size_test_N"]))
        if not a_ or not b_:
            size[mid] = {"status": "missing"}
            continue
        tests = {}
        for q in plan3.SIZE_QUANTITIES:
            va = a_["transport"].get(q) or a_["kinetics"].get(q) or (a_["K"] if q == "K" else None)
            vb = b_["transport"].get(q) or b_["kinetics"].get(q) or (b_["K"] if q == "K" else None)
            tests[q] = plan3.size_test(va, vb, crit["size_margin"][q])
        tr_pts = {}
        for q in ("D", "eta", "lambda"):
            pts = [(n, E[(mid, n)]["transport"][q]) for n in (crit["N_production"], crit["size_test_N"])]
            pts += [(t["N"], t["transport"][q]) for t in trend if t["model"] == mid]
            tr_pts[q] = plan3.size_trend(sorted(pts, key=lambda x: x[0]))
        size[mid] = {"tests": tests, "decision": plan3.size_decision(tests, crit), "trend": tr_pts}
    barrier = {}
    for f in plan3.FAMILIES:
        for q in ("D", "eta", "lambda"):
            pts = [(float(e["model"].split("dW")[1]), e["transport"][q]) for e in ests
                   if e["model"].startswith(f"D{f}_") and e["N"] == crit["N_production"]]
            barrier[f"D{f} {q}"] = plan3.barrier_test(pts, crit["barrier_margin"])
    return {"time": time.strftime("%Y-%m-%dT%H:%M:%S"), "git_commit": wf.git_commit(), "criteria": crit,
            "states": ests, "size_trend_states": trend, "slopes": {f"D{k}": v for k, v in slopes.items()},
            "composition": comp, "size": size, "barrier": barrier, "influences": influences(ests, slopes, crit),
            "unfinished": {f"{k[0]} N{k[1]}": v for k, v in unfinished.items()},
            "bulk_viscosity": "not a production observable; desk assessment in results/stage3/plan.md"}


def cmd_collect_production(a):
    crit = _criteria()
    db = io.load_db()
    doc = collect_document(db, crit)
    from patchy.plan_text import report_markdown
    os.makedirs(sdir(), exist_ok=True)
    with open(sdir("summary.json"), "w") as f:
        json.dump(doc, f, indent=1, default=float)
    with open(sdir("report.md"), "w") as f:
        f.write(report_markdown(doc))
    print(f"{len(doc['states'])} states ({len(doc['unfinished'])} unfinished) -> {sdir('summary.json')}, report.md")
    return 0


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
    p = sub.add_parser("plan", help="scope-A plan and budget from the Stage-2 pilots")
    p.add_argument("--summary", default=None, help="Stage-2 summary (default: results/stage2/summary.json)")
    p.add_argument("--write", action="store_true", help="write results/stage3/plan.md and plan.json")
    p.add_argument("--write-gate", action="store_true", help="also write gates/stage3_plan.json (approved: false)")
    p.add_argument("--force", action="store_true")
    p = sub.add_parser("prepare", parents=[common], help="phase 1: continue the pilots, add replicas")
    p.add_argument("--campaign", default="p1")
    p.add_argument("--dry-run", action="store_true")
    p.add_argument("--allow-unapproved", action="store_true", help="local tests only")
    p = sub.add_parser("extend", parents=[common], help="one adaptive extension round of a phase")
    p.add_argument("--phase", type=int, choices=[1, 2], required=True)
    p.add_argument("--campaign", required=True)
    p.add_argument("--dry-run", action="store_true")
    p.add_argument("--allow-unapproved", action="store_true", help="local tests only")
    p = sub.add_parser("rerun", parents=[common])
    p.add_argument("campaign")
    p = sub.add_parser("approve", help="record the approval of the plan (gates/stage3_plan.json)")
    p.add_argument("--by", required=True)
    p.add_argument("--on", default=None, help="date (default today)")
    p.add_argument("--option", required=True)
    p.add_argument("--phases", type=int, nargs="+", required=True)
    p.add_argument("--note", default=None)
    p = sub.add_parser("status", parents=[common])
    p.add_argument("--resubmit", action="store_true")
    p = sub.add_parser("run-local")
    p.add_argument("campaign")
    p.add_argument("--jobs", type=int, default=None)
    p = sub.add_parser("collect", help="production analyses -> stage3/summary.json, report.md")
    p = sub.add_parser("collect-validation", help="the transport benchmarks (group validation)")
    p.add_argument("--group", default="validation", choices=["validation"])
    for q in sub.choices.values():
        q.add_argument("--criteria", default=None, help=argparse.SUPPRESS)
        q.add_argument("--plan", default=None, help=argparse.SUPPRESS)
        q.add_argument("--results", default=None, help=argparse.SUPPRESS)
        if "--summary" not in q._option_string_actions:
            q.add_argument("--summary", default=None, help=argparse.SUPPRESS)
        if "--allow-unapproved" not in q._option_string_actions:
            q.add_argument("--allow-unapproved", action="store_true", help=argparse.SUPPRESS)
    a = ap.parse_args(argv)
    _OVERRIDE.clear()
    if a.criteria or a.plan or a.results:
        if a.cmd in ("prepare", "extend") and not getattr(a, "allow_unapproved", False):
            raise SystemExit("--criteria/--plan are for local tests and need --allow-unapproved")
        if a.criteria:
            _OVERRIDE["criteria"] = io.read_json(a.criteria)
        if a.plan:
            _OVERRIDE["plan"] = a.plan
        if a.results:
            _OVERRIDE["results"] = a.results
    if a.summary:
        _OVERRIDE["summary"] = a.summary
    return {"reference": cmd_reference, "prepare-validation": cmd_prepare_validation, "plan": cmd_plan,
            "prepare": cmd_prepare, "approve": cmd_approve, "extend": cmd_extend, "rerun": cmd_rerun, "status": cmd_status,
            "run-local": cmd_run_local, "collect": cmd_collect_production,
            "collect-validation": cmd_collect}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
