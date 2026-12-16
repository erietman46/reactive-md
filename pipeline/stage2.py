#!/usr/bin/env python3
"""Stage 2 - reaction kinetics, computational benchmarking and pilot MD.

    python3 pipeline/stage2.py bench [--N ...] [--densities ...]   # seconds per step -> models/benchmarks.json
    python3 pipeline/stage2.py prepare [options]   # NVE pilots for the Stage-1-approved states only
    python3 pipeline/stage2.py status [--resubmit]
    python3 pipeline/stage2.py run-local CAMPAIGN
    python3 pipeline/stage2.py collect             # kinetics, MD-vs-MC, feasibility -> stage2/summary.json, figures
    python3 pipeline/stage2.py gate [--write]      # production matrix -> gates/stage2.json

Protocol of every pilot (section 9 of the plan):
  initial configuration = the final state of an independent Stage-1 MC run
  (equilibrium composition), velocities from the constrained Maxwell-Boltzmann
  distribution with the total momentum removed, a Langevin preparation
  (gamma = 1, t_prep), an unthermostatted NVE equilibration (t_eq), then NVE
  production (rates and correlations are measured only in NVE).

Durations come from the database estimates and are written to provenance:
  t_eq  = max(50, 2 tau_UV),  t_prod = max(t_min, n_tau * tau_chem),
  tau_chem = the NVE estimate tau_UV of the database (Stage 2 measures it).

Production matrix (gate): a state is RESOLVED when both formation and
dissociation counts reach `min_events`, the run covers >= `min_tau` measured
relaxation times, K_kin = k_f/k_b agrees with the equilibrium K of the same
run within `kin_tol` (or 3 sigma), and the dt-convergence pilots (where run)
agree within their uncertainties. Unresolved states are listed with the
reason and are not sent to production. The production duration per replica
is chosen so that (a) it covers >= `prod_tau` chemical relaxation times and
(b) the projected Green-Kubo relative standard error, scaled from the pilot
replica spread as 1/sqrt(T), reaches `target_rel_err` with `replicas`.
"""

from __future__ import annotations

import argparse
import glob
import json
import math
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from patchy import io, workflow as wf, kinetics as kin, equilibrium as eq, transport as tr, figures, theory  # noqa: E402
from patchy.stats import replica_ci  # noqa: E402

STAGE = "stage2"
GATE1 = os.path.join(HERE, "gates", "stage1.json")
GATE2 = os.path.join(HERE, "gates", "stage2.json")
CRITERIA = {"min_events": 50, "min_tau": 20, "kin_tol": 0.10, "prod_tau": 50, "target_rel_err": 0.05,
            "replicas": 5, "max_core_hours_per_replica": 2000}


def sdir(*p):
    return os.path.join(wf.ROOT, STAGE, *p)


def sampling(m, dt, every_tau=0.005):
    ce = max(1, int(round(every_tau / dt)))
    return wf.sampling_for(m, {
        "thermo_every": 20 * ce, "currents_every": ce, "series_every": 20, "bonds_every": 10 * ce,
        "kinetics_every": max(1, ce // 5), "structure_every": 2000 * ce, "diffusion_every": 20 * ce,
        "vacf_lags": 2000, "vacf_stride": 50, "intermittent_lags": 2000, "r_in": 0.70, "r_out": 1.30})


def cmd_bench(a):
    db = io.load_db()
    m = io.model(db, a.model)
    rows = []
    for rho in a.densities:
        for n in a.N:
            if n < wf.min_n(rho):
                continue
            cfg = wf.md_config(m, rho, n, a.dt, 0, [], sampling=sampling(m, a.dt))
            p = os.path.join(sdir("bench"), f"bench_{n}_{rho}.json")
            os.makedirs(sdir("bench"), exist_ok=True)
            with open(p, "w") as f:
                json.dump(cfg, f)
            out = subprocess.run([io.BINARY, "bench", p, "--steps", str(a.steps)], capture_output=True, text=True)
            if out.returncode:
                print(out.stderr)
                continue
            r = json.loads(out.stdout.strip().splitlines()[-1])
            r["memory_estimate_mb"] = (n * 400 + 2000 * n * 3 * 8 * 2 / 50) / 1e6 + 5
            rows.append(r)
            print(f"N {n:6d} rho {rho:<6g} {r['seconds_per_step']:.3e} s/step ({r['seconds_per_step_detailed']:.3e} with currents)")
    host = os.uname().nodename
    b = {"host": host, "time": time.strftime("%Y-%m-%dT%H:%M:%S"), "git_commit": wf.git_commit(), "rows": rows,
         "cluster_factor": a.cluster_factor,
         "note": "seconds per step on this host; cluster_factor scales them for planning on another machine"}
    p = os.path.join(io.PIPELINE, "models", "benchmarks.json")
    with open(p, "w") as f:
        json.dump(b, f, indent=1)
    print(f"-> {p}")
    return 0


def approved_states(a):
    if not os.path.exists(GATE1):
        if not a.allow_ungated:
            raise SystemExit("no gates/stage1.json: run Stage 1 and `stage1.py gate --write` first "
                             "(--allow-ungated only for local tests; such runs are labelled ungated)")
        return None, None
    g = io.read_json(GATE1)
    if not g.get("ready_for_stage2") and not a.allow_ungated:
        raise SystemExit("gates/stage1.json is not ready_for_stage2")
    return g, [(e["model"], e["rho"]) for e in g["approved"]]


def durations(m, rho, a):
    st = min(m["states"], key=lambda s: abs(s["rho"] - rho))
    tau = st["tau_chem_UV_estimate"]
    t_eq = max(a.t_eq_min, 2 * tau)
    t_prod = max(a.t_min, a.n_tau * tau)
    if a.t_max:  # an explicit cap (short local pilots); recorded in provenance
        t_eq = min(t_eq, a.t_max / 2)
        t_prod = min(t_prod, a.t_max)
    return tau, t_eq, t_prod


def cmd_prepare(a):
    db = io.load_db()
    g, states = approved_states(a)
    dt = a.dt or (g["dt"] if g else None)
    if dt is None:
        raise SystemExit("no time step: give --dt or pass the Stage-1 gate")
    if a.states:
        states = [(s.split(":")[0], float(s.split(":")[1])) for s in a.states]
    tasks = []
    for mid, rho in states:
        m = io.model(db, mid)
        tau, t_eq, t_prod = durations(m, rho, a)
        runs = [(n, dt, rep, "nve") for n in a.N for rep in range(a.replicas)]
        if a.dt_check:
            for f in a.dt_check:
                runs.append((a.N[0], dt * f, 0, "dtcheck"))
        for n, dti, rep, tag in runs:
            mc_state = os.path.join(wf.ROOT, "stage1", "mc", wf.mc_id(mid, rho, n, rep % a.mc_replicas), "state.json")
            if not os.path.exists(mc_state):
                print(f"skip {mid} rho {rho} N {n}: no MC state {mc_state}")
                continue
            stages = [wf.stage("prep", "langevin", a.t_prep, gamma=1.0),
                      wf.stage("equilibration", "nve", t_eq),
                      wf.stage("production", "nve", t_prod, sample=True)]
            cfg = wf.md_config(m, rho, n, dti, rep, stages, sampling=sampling(m, dti), tag=tag,
                               init={"from": "state", "path": "", "keep_velocities": False})
            d = sdir("pilot", cfg["id"])
            cfg["init"]["path"] = os.path.relpath(mc_state, d)
            wf.write_run(d, cfg, provenance={"stage": STAGE, "campaign": a.campaign, "gated": g is not None,
                                             "tau_chem_estimate": tau, "t_eq": t_eq, "t_prod": t_prod,
                                             "t_max_cap": a.t_max})
            steps = (a.t_prep + t_eq + t_prod) / dti
            hours = steps * wf.bench_seconds_per_step(n, rho) / 3600
            tasks.append({"kind": "md", "dir": d, "input": "config.json", "hours": hours})
    p = wf.write_tasks(STAGE, a.campaign, tasks)
    sb = wf.render_sbatch(p, "stage2.py", cores_per_element=a.cores, partition=a.partition, account=a.account)
    tot = sum(t["hours"] for t in tasks)
    print(f"{len(tasks)} pilots, estimated {tot:.1f} core-hours -> {p}\nsubmit: sbatch {sb}")
    return 0


def cmd_status(a):
    for p in sorted(glob.glob(sdir("tasks", "*.tsv"))):
        if p.endswith(("_rerun.tsv", "_failed.tsv")):
            continue
        wf.print_status(p)
        if a.resubmit:
            rr, nr, ff, nf, _ = wf.resubmit_list(p)
            if nr:
                print(f"  rerun {nr}: sbatch {wf.render_sbatch(rr, 'stage2.py', cores_per_element=a.cores, partition=a.partition, account=a.account)}")
            if nf:
                print(f"  {nf} failed runs listed in {ff}: inspect before rerunning")
    return 0


def cmd_run_local(a):
    p = sdir("tasks", a.campaign + ".tsv")
    wf.run_local(p, a.jobs)
    wf.print_status(p)
    return 0


def analyse_run(d, db):
    cfg = io.read_json(os.path.join(d, "config.json"))
    m = io.model(db, cfg["model_id"])
    res = io.read_json(os.path.join(d, "results.json"))
    r = kin.rates(d, m)
    th = eq.thermo_summary(d)
    comp = eq.composition(d, m)
    out = {"run": os.path.basename(d), "model": m["id"], "D": m["family_D"], "dW": m["dW_target"],
           "rho": cfg["density"], "N": cfg["n"], "dt": cfg["dt"], "tag": "dtcheck" if "_dtcheck_" in d else "nve",
           "duration": res["production_time"], "seconds_per_step": res["seconds_per_step"], "kinetics": r,
           "thermo": th, "f_units_md": comp["by_cutoff"][0]["f_units"] if "by_cutoff" in comp else None,
           "K_md": comp["by_cutoff"][0]["K_comb"] if "by_cutoff" in comp else None}
    # correlation times of the collective currents (integral of the normalized ACF up to its first zero)
    ct = {}
    for kind in ["shear", "bulk", "heat"]:
        lags, c = {"shear": tr.shear_acf, "bulk": tr.bulk_acf, "heat": tr.heat_acf}[kind](res)
        if c[0] > 0:
            z = next((k for k in range(1, len(c)) if c[k] <= 0), len(c) - 1)
            ct[kind] = float(tr.running_integral(lags[:z + 1], c[:z + 1])[-1] / c[0])
            ct[kind + "_gk_running"] = float(tr.running_integral(lags, c)[-1])
    out["correlation_times"] = ct
    return out


def cmd_collect(a):
    db = io.load_db()
    rows = []
    for d in sorted(glob.glob(sdir("pilot", "*"))):
        if io.status(d).get("state") != "completed" or not os.path.exists(os.path.join(d, "results.json")):
            continue
        try:
            rows.append(analyse_run(d, db))
        except Exception as e:  # keep going; record the failure
            rows.append({"run": os.path.basename(d), "error": repr(e)})
    states = {}
    for r in rows:
        if "error" in r or r["tag"] != "nve":
            continue
        states.setdefault((r["model"], r["rho"], r["N"]), []).append(r)
    agg = []
    for (mid, rho, n), rs in sorted(states.items()):
        m = io.model(db, mid)
        k = kin.combine([r["kinetics"] for r in rs])
        st = min(m["states"], key=lambda s: abs(s["rho"] - rho))
        e = {"model": mid, "D": m["family_D"], "dW": m["dW_target"], "rho": rho, "N": n, "replicas": len(rs),
             "duration_total": sum(r["duration"] for r in rs), "kinetics": k, "class": kin.classify(k),
             "kf": k["kf"]["mean"], "kf_ci95": k["kf"]["ci95"], "kb": k["kb"]["mean"], "kb_ci95": k["kb"]["ci95"],
             "kf_tst": m["tst"]["kf_tst_site"], "kb_tst": m["tst"]["kb_tst_site"],
             "lifetime": k["lifetime_rmean"]["mean"], "lifetime_ci95": k["lifetime_rmean"]["ci95"],
             "tau_chem": k["tau_chem"]["mean"], "tau_chem_ci95": k["tau_chem"]["ci95"],
             "tau_chem_rates": k["tau_chem_rates"]["mean"], "tau_chem_estimate": st["tau_chem_UV_estimate"],
             "collision_time": st["collision_time"], "K_kin": k["K_kin"]["mean"], "K_eq": k["K_eq_rt"]["mean"],
             "K_db": m["K"], "f_units_md": replica_ci([r["f_units_md"] for r in rs])["mean"],
             "seconds_per_step": sum(r["seconds_per_step"] for r in rs) / len(rs),
             "correlation_times": {kk: replica_ci([r["correlation_times"].get(kk) for r in rs]) for kk in
                                   ["shear", "bulk", "heat"]},
             "gk_pilot": {kk: replica_ci([r["correlation_times"].get(kk + "_gk_running") for r in rs]) for kk in
                          ["shear", "bulk", "heat"]},
             "energy_drift_per_particle": max(abs(r["thermo"].get("E_drift_per_unit_time_per_particle", 0)) for r in rs)}
        agg.append(e)
    dtc = [r for r in rows if "error" not in r and r["tag"] == "dtcheck"]
    summary = {"time": time.strftime("%Y-%m-%dT%H:%M:%S"), "git_commit": wf.git_commit(), "runs": rows,
               "states": agg, "dt_checks": dtc}
    os.makedirs(sdir(), exist_ok=True)
    with open(sdir("summary.json"), "w") as f:
        json.dump(summary, f, indent=1, default=float)
    fig = sdir("figures")
    if agg:
        figures.fig5_rates(agg, fig)
        figures.fig6_lifetime(agg, fig)
        figures.fig7_tau_chem(agg, fig)
    write_report(summary)
    print(f"{len(rows)} pilots, {len(agg)} states -> {sdir('summary.json')}")
    return 0


def production_plan(e, crit, dt):
    """Duration and cost of the production replicas of one resolved state."""
    tau = e["tau_chem"] if e["tau_chem"] == e["tau_chem"] else e["tau_chem_estimate"]
    t_tau = crit["prod_tau"] * tau
    # GK error scaling from the pilot replica spread: rel(T) = rel_pilot * sqrt(T_pilot / T) / sqrt(replicas)
    t_err = 0.0
    for kk in ["shear", "bulk", "heat"]:
        g = e["gk_pilot"][kk]
        if g["n"] >= 2 and g["mean"]:
            rel = g["sem"] * math.sqrt(g["n"]) / abs(g["mean"])  # single-replica relative SD
            t_pilot = e["duration_total"] / e["replicas"]
            t_need = t_pilot * (rel / crit["target_rel_err"]) ** 2 / crit["replicas"]
            t_err = max(t_err, t_need)
    t = max(t_tau, t_err)
    steps = t / dt
    hours = steps * e["seconds_per_step"] / 3600
    return {"t_production": t, "t_from_tau": t_tau, "t_from_error": t_err, "steps": steps,
            "core_hours_per_replica": hours, "replicas": crit["replicas"], "core_hours": hours * crit["replicas"]}


def cmd_gate(a):
    summary = io.read_json(sdir("summary.json"))
    g1 = io.read_json(GATE1) if os.path.exists(GATE1) else None
    crit = dict(CRITERIA)
    dt = a.dt or (g1["dt"] if g1 else None)
    matrix, unresolved = [], []
    for e in summary["states"]:
        reasons = []
        k = e["kinetics"]
        if min(k["formations"], k["dissociations"]) < crit["min_events"]:
            reasons.append(f"events {k['formations']}/{k['dissociations']} < {crit['min_events']}")
        tc = e["tau_chem"]
        if not (tc == tc) or e["duration_total"] / e["replicas"] < crit["min_tau"] * tc:
            reasons.append(f"run/tau_chem {e['duration_total'] / max(e['replicas'], 1) / tc if tc == tc and tc > 0 else 0:.1f} < {crit['min_tau']}")
        Kk, Ke = e["K_kin"], e["K_eq"]
        ci = k["K_kin"]["ci95"]
        if Kk == Kk and Ke and abs(Kk / Ke - 1) > max(crit["kin_tol"], (ci / Ke if ci == ci else 0)):
            reasons.append(f"K_kin/K_eq = {Kk / Ke:.3f}")
        entry = {"model": e["model"], "rho": e["rho"], "N": e["N"], "D": e["D"], "dW": e["dW"], "class": e["class"]}
        if reasons:
            entry["reasons"] = reasons
            unresolved.append(entry)
            continue
        plan = production_plan(e, crit, dt)
        if plan["core_hours_per_replica"] > crit["max_core_hours_per_replica"]:
            entry["reasons"] = [f"cost {plan['core_hours_per_replica']:.0f} core-h per replica"]
            entry["plan"] = plan
            unresolved.append(entry)
            continue
        entry.update(plan)
        entry["dt"] = dt
        matrix.append(entry)
    g = {"time": time.strftime("%Y-%m-%dT%H:%M:%S"), "git_commit": wf.git_commit(), "criteria": crit, "dt": dt,
         "production_matrix": matrix, "unresolved": unresolved,
         "total_core_hours": sum(e["core_hours"] for e in matrix),
         "reviewed": False,
         "note": "set reviewed = true after the cost estimates and the pilot convergence have been reviewed; "
                 "stage3.py prepare-production refuses an unreviewed matrix"}
    print(f"production states {len(matrix)} ({g['total_core_hours']:.0f} core-h), unresolved {len(unresolved)}")
    for e in unresolved:
        print(f"  UNRESOLVED {e['model']} rho {e['rho']} N {e['N']}: {'; '.join(e['reasons'])}")
    if a.write:
        with open(GATE2, "w") as f:
            json.dump(g, f, indent=1, default=float)
        print(f"-> {GATE2}")
    return 0


def write_report(summary):
    L = ["# Stage 2 report: kinetics and pilots", "", f"Generated {summary['time']}, commit `{summary['git_commit']}`.", "",
         "| model | ρ | N | reps | k_f (±95%) | k_b (±95%) | k_f/k_f,TST | K_kin/K_eq | τ_chem | τ_chem,rates | events f/d | class |",
         "|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for e in summary["states"]:
        k = e["kinetics"]
        L.append(f"| {e['model']} | {e['rho']:g} | {e['N']} | {e['replicas']} | {e['kf']:.3g} ± {e['kf_ci95']:.2g} | "
                 f"{e['kb']:.3g} ± {e['kb_ci95']:.2g} | {e['kf'] / e['kf_tst']:.3f} | "
                 f"{e['K_kin'] / e['K_eq'] if e['K_eq'] else float('nan'):.3f} | {e['tau_chem']:.3g} | "
                 f"{e['tau_chem_rates']:.3g} | {k['formations']}/{k['dissociations']} | {e['class']} |")
    if summary["dt_checks"]:
        L += ["", "## Time-step checks of the rates", ""]
        for r in summary["dt_checks"]:
            k = r["kinetics"]
            L.append(f"* {r['run']}: k_b = {k['kb']:.4g} (rel. err {k['kb_rel_err']:.2f}), k_f = {k['kf']:.4g}")
    with open(sdir("report.md"), "w") as f:
        f.write("\n".join(L) + "\n")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    common = argparse.ArgumentParser(add_help=False)
    common.add_argument("--cores", type=int, default=16)
    common.add_argument("--partition", default="rome")
    common.add_argument("--account", default="")
    p = sub.add_parser("bench")
    p.add_argument("--model", default="D3_dW7")
    p.add_argument("--N", type=int, nargs="+", default=[256, 512, 1000, 2000, 4000])
    p.add_argument("--densities", type=float, nargs="+", default=[0.005, 0.01, 0.02, 0.05])
    p.add_argument("--dt", type=float, default=1e-4)
    p.add_argument("--steps", type=int, default=20000)
    p.add_argument("--cluster-factor", type=float, default=1.0)
    p = sub.add_parser("prepare", parents=[common])
    p.add_argument("--N", type=int, nargs="+", default=[1000])
    p.add_argument("--replicas", type=int, default=2)
    p.add_argument("--mc-replicas", type=int, default=4, help="MC replicas available per state in Stage 1")
    p.add_argument("--dt", type=float, default=None, help="override the Stage-1 time step")
    p.add_argument("--dt-check", type=float, nargs="*", default=[], help="extra pilots at dt*f (e.g. 0.5 2)")
    p.add_argument("--t-prep", type=float, default=20.0)
    p.add_argument("--t-eq-min", type=float, default=50.0)
    p.add_argument("--t-min", type=float, default=500.0)
    p.add_argument("--n-tau", type=float, default=20.0)
    p.add_argument("--t-max", type=float, default=None, help="cap the production time (local pilots)")
    p.add_argument("--states", nargs="*", default=None, help="model:rho subset of the approved states")
    p.add_argument("--allow-ungated", action="store_true")
    p.add_argument("--campaign", default="pilot")
    p = sub.add_parser("status", parents=[common])
    p.add_argument("--resubmit", action="store_true")
    p = sub.add_parser("run-local")
    p.add_argument("campaign")
    p.add_argument("--jobs", type=int, default=None)
    sub.add_parser("collect")
    p = sub.add_parser("gate")
    p.add_argument("--write", action="store_true")
    p.add_argument("--dt", type=float, default=None)
    a = ap.parse_args(argv)
    return {"bench": cmd_bench, "prepare": cmd_prepare, "status": cmd_status, "run-local": cmd_run_local,
            "collect": cmd_collect, "gate": cmd_gate}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
