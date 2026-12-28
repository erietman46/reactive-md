#!/usr/bin/env python3
"""Stage 2 - MD pilots at the common production density: reaction rates,
chemical relaxation times, transport correlation times, system size and cost.

    python3 pipeline/stage2.py bench [--N ...] [--densities ...]   # seconds per step -> models/benchmarks.json
    python3 pipeline/stage2.py estimate            # a-priori cost from the database (no pilot data)
    python3 pipeline/stage2.py prepare [options]   # the pilot campaign (Stage-1-approved production states)
    python3 pipeline/stage2.py extend-md --campaign pilotrR   # round R: lengthen the unresolved pilots
    python3 pipeline/stage2.py status [--resubmit] | rerun CAMPAIGN | run-local CAMPAIGN
    python3 pipeline/stage2.py collect             # rates, tau_chem, correlation times, MD vs MC, size, cost
    python3 pipeline/stage2.py gate [--write]      # production matrix -> gates/stage2.json (unreviewed)

The campaign (2026-12-21, common-density policy): every model at the
production density of gates/stage1.json (rho* = 0.005 for all 12 models;
rho* = 0.01 and 0.02 only with --include-sensitivity), N = the Stage-1
production size, PILOT["replicas"] replicas, plus the size series of
PILOT["size_models"] at PILOT["size_N"] (patchy/pilot2.py).

Protocol of every pilot:
  initial configuration = the final state of a distinct Stage-1 MC run of the
  same model, density and N (equilibrium composition and structure), or for
  a box without an MC state, 2^3 or 3^3 copies of one (pilot2.tile_state);
  velocities from the constrained Maxwell-Boltzmann distribution with the
  total momentum removed; a Langevin preparation (gamma = 1, t_prep); an NVE
  equilibration that thermalises the kinetic degrees of freedom
  (pilot2.durations: max(200, 10 collision times), 1000 for tiled boxes);
  then NVE production (rates and correlations are measured only in NVE).
  The first production is max(2000, 5 database tau_chem); extend-md
  lengthens it in rounds (bit-identical continuation of the checkpoint) until
  the state is resolved or the per-replica budget is spent.

Resolved state (unchanged criteria): >= `min_events` stable-bond formations
and dissociations (the plateau of the lag-filtered rates), a run per replica
>= `min_tau` measured chemical relaxation times, K_kin = k_f/k_b in agreement
with the equilibrium K of the same runs within `kin_tol` (or 2 sigma), and
(added 2026-12-21) the MD composition not different from the Stage-1 K_app
at the same density and the production N established by the size series
(pilot2: relative differences of eta, lambda, D, k_f, k_b within +-10 %).
The production duration per replica covers >= `prod_tau` chemical relaxation
times and reaches `target_rel_err` for the Green-Kubo coefficients with
`replicas` replicas (error scaled from the pilots as 1/sqrt(T)).
"""

from __future__ import annotations

import argparse
import glob
import json
import math
import os
import re
import shutil
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from patchy import io, workflow as wf, kinetics as kin, equilibrium as eq, transport as tr, figures  # noqa: E402
from patchy import pilot2, gate1  # noqa: E402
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


def cmd_estimate(a):
    """A-priori cost of the full matrix, before any pilot: database time
    scales (tau_UV estimate with the ASSUMED transmission coefficient), the
    GK error scaling measured in the LJ benchmark (single-replica relative
    SD `--gk-rel-sd` of eta after `--gk-ref-time` at rho = 0.01, scaled with
    the collision time ~ 1/rho), and a chemical term: the GK integral of a
    slow exponential tail of relaxation time tau, cut at t_c ~ 2.5 tau, has
    relative variance ~ t_c^2 / (T tau) per replica, so the bulk viscosity
    needs T >= 6 tau / (target^2 replicas) when its chemical part dominates.
    --tau-scale multiplies the database tau (TST with an assumed transmission
    coefficient, which counts collision complexes): the D3/dW7 pilot measured
    a stable-bond tau_chem 15x the database value. Pilots replace every
    assumed number (stage2.py gate)."""
    db = io.load_db()
    rows = []
    for m in db["models"]:
        if int(round(m["family_D"])) not in a.families:
            continue
        for st in m["states"]:
            rho = st["rho"]
            if not any(abs(rho - r) < 1e-12 for r in a.densities):
                continue
            tau = st["tau_chem_UV_estimate"] * a.tau_scale
            t_gk = a.gk_ref_time * (a.gk_rel_sd / (a.target * math.sqrt(a.replicas))) ** 2 * (0.01 / rho)
            t_chem = 6 * tau / (a.target ** 2 * a.replicas)
            t = max(t_gk, t_chem, a.n_tau * tau)
            sps = wf.bench_seconds_per_step(a.n, rho, detail_fraction=0.02)
            steps = t / a.dt
            ch = steps * sps / 3600
            rows.append({"model": m["id"], "D": m["family_D"], "dW": m["dW_target"], "rho": rho,
                         "f_units": st["f_units_in_dimers"], "collision_time": st["collision_time"],
                         "bond_lifetime": st["bond_lifetime_estimate"], "tau_UV": tau, "t_gk": t_gk,
                         "t_chem": t_chem, "t_production": t, "steps": steps, "seconds_per_step": sps,
                         "core_hours_per_replica": ch, "core_hours": ch * a.replicas,
                         "storage_gb_per_replica": t / (a.dt * 50 * 20) * 68 * 8 / 1e9 + t / (a.dt * 1000) * 19 * 8 / 1e9})
    import csv
    p = os.path.join(io.PIPELINE, "models", "cost_estimate.csv")
    with open(p, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    tot = {}
    for r in rows:
        tot.setdefault(r["D"], 0.0)
        tot[r["D"]] += r["core_hours"]
    print(f"{'model':10s} {'rho':>6s} {'f_D':>6s} {'tau_UV':>8s} {'T_prod':>9s} {'core-h/rep':>10s}")
    for r in rows:
        print(f"{r['model']:10s} {r['rho']:6g} {r['f_units']:6.3f} {r['tau_UV']:8.0f} {r['t_production']:9.3g} "
              f"{r['core_hours_per_replica']:10.1f}")
    for D, v in sorted(tot.items()):
        print(f"family D={D:g}: {v:.0f} core-hours ({a.replicas} replicas, N={a.n}, dt={a.dt:g}, tau x{a.tau_scale:g})")
    print(f"total {sum(tot.values()):.0f} core-hours -> {p}")
    return 0


def approved_states(a):
    """The production states of the Stage-1 gate (role "production"; with
    --include-sensitivity also the finite-density sensitivity states):
    (gate, [{model, rho, N, role}])."""
    if not os.path.exists(GATE1):
        if not a.allow_ungated:
            raise SystemExit("no gates/stage1.json: run Stage 1 and `stage1.py gate --write` first "
                             "(--allow-ungated only for local tests; such runs are labelled ungated)")
        return None, []
    g = io.read_json(GATE1)
    if not g.get("ready_for_stage2") and not a.allow_ungated:
        raise SystemExit("gates/stage1.json is not ready_for_stage2")
    roles = {"production"} | ({"finite-density sensitivity"} if getattr(a, "include_sensitivity", False) else set())
    out = [dict(e, N=e.get("N") or 1000) for e in g.get("approved", []) if e.get("role", "production") in roles]
    return g, out


def mc_states(mid, rho):
    """The final states of the completed Stage-1 MC runs of a model and
    density: {N: [state.json paths, by replica]}."""
    out = {}
    for d in glob.glob(os.path.join(wf.ROOT, "stage1", "mc", f"{mid}_rho{wf.fmt(rho)}_N*_mc_r*")):
        p = os.path.join(d, "state.json")
        m = re.search(r"_N(\d+)_mc_r(\d+)$", d)
        if m and os.path.exists(p) and io.status(d).get("state") == "completed":
            out.setdefault(int(m.group(1)), []).append((int(m.group(2)), p))
    return {n: [p for _, p in sorted(v)] for n, v in out.items()}


SUMMARY1 = os.path.join(HERE, "results", "stage1", "summary.json")


def mc_states_from_summary(mid, rho):
    """The completed Stage-1 MC runs of the committed summary (for the dry
    run, where the runs themselves are not on this machine)."""
    out = {}
    if os.path.exists(SUMMARY1):
        for r in io.read_json(SUMMARY1).get("equilibrium", []):
            if r.get("model") == mid and abs(r.get("rho", -1) - rho) < 1e-12:
                out.setdefault(int(r["N"]), []).append(r["run"])
    return {n: sorted(v, key=lambda x: int(x.rsplit("_r", 1)[1])) for n, v in out.items()}


def pilot_plan(approved, a):
    """(model, rho, N, purpose) of the campaign: the production states and
    the size series of the size models at the production density."""
    plan = [(e["model"], e["rho"], e["N"], "pilot") for e in approved]
    if a.states:
        plan = []
        for x in a.states:
            f = x.split(":")
            plan.append((f[0], float(f[1]), int(f[2]) if len(f) > 2 else a.n_ref, "pilot"))
    have = {(m, r) for m, r, _, _ in plan}
    for mid in a.size_models:
        for (m, rho) in sorted(have):
            if m == mid:
                plan += [(mid, rho, n, "size series") for n in a.size_N]
    return plan


def cmd_prepare(a):
    db = io.load_db()
    g, approved = approved_states(a)
    dt = a.dt or (g["dt"] if g else None)
    if dt is None:
        raise SystemExit("no time step: give --dt or pass the Stage-1 gate")
    tasks, plan_rows = [], []
    for mid, rho, n, purpose in pilot_plan(approved, a):
        m = io.model(db, mid)
        st = min(m["states"], key=lambda x: abs(x["rho"] - rho))
        avail = mc_states(mid, rho) if not a.dry_run else mc_states_from_summary(mid, rho)
        t = pilot2.tiling(n, avail)
        if t is None:
            print(f"skip {mid} rho {rho} N {n}: no Stage-1 MC state of N, N/8 or N/27 monomers", file=sys.stderr)
            continue
        n_src, k = t
        srcs = avail[n_src]
        tau = st["tau_chem_UV_estimate"] * a.tau_scale
        t_eq, t_prod = pilot2.durations(tau, st["collision_time"], k > 1)
        if a.t_max:  # an explicit cap (short local pilots); recorded in provenance
            t_eq, t_prod = min(t_eq, a.t_max / 2), min(t_prod, a.t_max)
        for rep in range(a.replicas):
            if rep >= len(srcs):
                print(f"{mid} rho {rho} N {n}: only {len(srcs)} independent MC states, no replica {rep}",
                      file=sys.stderr)
                break
            stages = [wf.stage("prep", "langevin", a.t_prep, gamma=1.0),
                      wf.stage("equilibration", "nve", t_eq),
                      wf.stage("production", "nve", t_prod, sample=True)]
            cfg = wf.md_config(m, rho, n, dt, rep, stages, sampling=sampling(m, dt),
                               init={"from": "state", "path": "", "keep_velocities": False})
            d = sdir("pilot", cfg["id"])
            if a.dry_run:
                plan_rows.append((mid, rho, n, purpose, rep, k, t_eq, t_prod, cfg["temperature"], run_hours(cfg)))
                continue
            if os.path.exists(os.path.join(d, "status.json")):
                # started (possibly extended): keep its input
                cfg = io.read_json(os.path.join(d, "config.json"))
            else:
                if k > 1:
                    os.makedirs(d, exist_ok=True)
                    with open(os.path.join(d, "initial_state.json"), "w") as f:
                        json.dump(pilot2.tile_state(io.read_json(srcs[rep]), k), f)
                    cfg["init"]["path"] = "initial_state.json"
                else:
                    cfg["init"]["path"] = os.path.relpath(srcs[rep], d)
                wf.write_run(d, cfg, provenance={
                    "stage": STAGE, "campaign": a.campaign, "purpose": purpose, "gated": g is not None,
                    "density_policy": (g or {}).get("density_policy"), "initial_state": srcs[rep],
                    "tiling": k, "tau_chem_estimate": tau, "tau_scale": a.tau_scale, "t_eq": t_eq,
                    "t_prod": t_prod, "t_max_cap": a.t_max})
            tasks.append({"kind": "md", "dir": d, "input": "config.json", "hours": run_hours(cfg)})
    if a.dry_run:
        print(f"dry run (nothing written; MC states from {SUMMARY1}): dt* = {dt:g}", file=sys.stderr)
        print(f"{'model':10s} {'rho':>6s} {'N':>5s} {'purpose':12s} {'reps':>4s} {'tiled':>5s} {'T*':>4s} "
              f"{'t_eq':>6s} {'t_prod':>8s} {'core-h/rep':>10s}")
        by = {}
        for r in plan_rows:
            by.setdefault(r[:4], []).append(r)
        for (mid, rho, n, purpose), rs in by.items():
            r = rs[0]
            print(f"{mid:10s} {rho:6g} {n:5d} {purpose:12s} {len(rs):4d} {'2^3' if r[5] == 2 else '-':>5s} "
                  f"{r[8]:4g} {r[6]:6.0f} {r[7]:8.0f} {r[9]:10.1f}")
        print(f"{len(plan_rows)} pilots, first round {sum(r[9] for r in plan_rows):.0f} core-hours "
              "(benchmark table; the cluster measures its own)")
        return 0
    if not tasks:
        raise SystemExit("no pilots: no approved states with Stage-1 MC states under " + wf.ROOT)
    p = wf.write_tasks(STAGE, a.campaign, tasks)
    sb = wf.render_sbatch(p, "stage2.py", cores_per_element=a.cores, partition=a.partition, account=a.account,
                          mem=a.mem_per_cpu)
    tot = sum(t["hours"] for t in tasks)
    print(f"{len(tasks)} pilots, estimated {tot:.1f} core-hours -> {p}", file=sys.stderr)
    print(sb)
    return 0


def run_hours(cfg, done_time=0.0):
    """Core-hours of an MD run from the benchmark table (time still to run)."""
    total = sum(x["time"] for x in cfg["stages"])
    return max(total - done_time, 0.0) / cfg["dt"] * wf.bench_seconds_per_step(cfg["n"], cfg["density"]) / 3600


def _extend_md(d, cfg, new, campaign, reasons):
    """Lengthen the production stage of a finished pilot in place (patchy_md
    continues it from the checkpoint, bit-identical to a run planned that
    long); record it in provenance.json, keep the previous results.json,
    mark the run incomplete so that run_task.sh continues it."""
    prov_p = os.path.join(d, "provenance.json")
    prov = io.read_json(prov_p) if os.path.exists(prov_p) else {}
    k = len(prov.get("extensions", []))
    if os.path.exists(os.path.join(d, "results.json")):
        shutil.copy(os.path.join(d, "results.json"), os.path.join(d, f"results.before_extension{k + 1}.json"))
    old = cfg["stages"][-1]["time"]
    prov.setdefault("extensions", []).append({
        "time": time.strftime("%Y-%m-%dT%H:%M:%S"), "git_commit": wf.git_commit(), "campaign": campaign,
        "from_production_time": old, "to_production_time": new, "reasons": reasons})
    cfg["stages"][-1]["time"] = new
    with open(os.path.join(d, "config.json"), "w") as fh:
        json.dump(cfg, fh, indent=1)
    with open(prov_p, "w") as fh:
        json.dump(prov, fh, indent=1)
    stv = io.status(d)
    stv.update({"state": "incomplete", "message": f"production extended from {old:g} to {new:g}"})
    with open(os.path.join(d, "status.json"), "w") as fh:
        json.dump(stv, fh)


def cmd_extend_md(a):
    """One round of the pilot extension: every state (model, rho, N) whose
    pilots are all finished and which is not resolved (pilot2.extension_needs:
    stable events, run/tau_chem, Green-Kubo plateau and precision; the size
    series to the precision of their comparison) gets a longer production on
    every replica, within the per-replica budget. Prints the .sbatch path, or
    nothing (exit 1) when nothing needs to run."""
    db = io.load_db()
    P = dict(pilot2.PILOT)
    if a.budget is not None:
        P["budget_core_hours_per_replica"] = a.budget
    by = {}
    for d in sorted(glob.glob(sdir("pilot", "*"))):
        if not os.path.exists(os.path.join(d, "config.json")):
            continue
        cfg = io.read_json(os.path.join(d, "config.json"))
        by.setdefault((cfg["model_id"], cfg["density"], cfg["n"]), []).append((d, cfg))
    size_models = {m for (m, _, n) in by if n != a.n_ref}
    tasks, lines = [], []
    for (mid, rho, n), runs in sorted(by.items()):
        unfinished = [(d, c) for d, c in runs if io.status(d).get("state") != "completed"]
        if unfinished:
            for d, c in unfinished:
                tasks.append({"kind": "md", "dir": d, "input": "config.json",
                              "hours": run_hours(c, io.status(d).get("time", 0.0))})
            lines.append(f"  {mid} rho {rho:g} N {n}: {len(unfinished)} unfinished: continue")
            continue
        try:
            rows = [analyse_run(d, db) for d, _ in runs]
            e = aggregate(rows, io.model(db, mid), [d for d, _ in runs])
        except Exception as ex:  # an analysis failure is reported, the state is not extended
            lines.append(f"  {mid} rho {rho:g} N {n}: analysis failed ({ex!r}): not extended")
            continue
        needs, T = pilot2.extension_needs(e, CRITERIA, P, size_state=mid in size_models)
        if not needs:
            lines.append(f"  {mid} rho {rho:g} N {n}: resolved (production {T:g})")
            continue
        new = pilot2.extended_production(T, needs, P)
        cfg0 = runs[0][1]
        # core-hours spent per replica and per unit of simulated time: measured
        # (results.json), else from the benchmark table
        spent = e["core_hours_per_replica_used"]
        if not spent == spent:
            spent = sum(run_hours(c) for _, c in runs) / len(runs)
        cap = P["budget_core_hours_per_replica"]
        per_unit = (e["seconds_per_step"] / cfg0["dt"] / 3600 if e["seconds_per_step"] > 0 else
                    run_hours(dict(cfg0, stages=[dict(cfg0["stages"][-1], time=1.0)])))
        if spent >= cap * (1 - 1e-9):
            lines.append(f"  {mid} rho {rho:g} N {n}: BUDGET SPENT ({spent:.0f} core-h per replica): "
                         + "; ".join(r for r, _ in needs))
            continue
        budget_limited = spent + (new - T) * per_unit > cap
        if budget_limited:
            new = T + math.floor((cap - spent) / per_unit / 100.0) * 100.0
            if new <= T:
                lines.append(f"  {mid} rho {rho:g} N {n}: budget left too small: " + "; ".join(r for r, _ in needs))
                continue
        reasons = [r for r, _ in needs] + (["budget-limited"] if budget_limited else [])
        for d, c in runs:
            if not a.dry_run:
                _extend_md(d, c, new, a.campaign, reasons)
            tasks.append({"kind": "md", "dir": d, "input": "config.json", "hours": (new - T) * per_unit})
        lines.append(f"  {mid} rho {rho:g} N {n}: production {T:g} -> {new:g} ({'; '.join(reasons)})")
    print("\n".join(lines), file=sys.stderr)
    if not tasks:
        print(f"{a.campaign}: nothing to run", file=sys.stderr)
        return 1
    total = sum(t["hours"] for t in tasks)
    if a.dry_run:
        print(f"dry run: {len(tasks)} tasks, {total:.0f} core-hours (estimate; nothing written)", file=sys.stderr)
        return 0
    p = wf.write_tasks(STAGE, a.campaign, tasks)
    sb = wf.render_sbatch(p, "stage2.py", cores_per_element=a.cores, partition=a.partition, account=a.account,
                          mem=a.mem_per_cpu)
    print(f"{len(tasks)} MD tasks ({total:.0f} core-hours) -> {p}", file=sys.stderr)
    print(sb)
    return 0


def cmd_rerun(a):
    """An array of only the unfinished runs of a campaign: prints the .sbatch
    path, or nothing (exit 1)."""
    rr, nr, ff, nf, _ = wf.resubmit_list(sdir("tasks", a.campaign + ".tsv"))
    if nf:
        print(f"{nf} failed runs listed in {ff}: inspect before rerunning", file=sys.stderr)
    if not nr:
        return 1
    sb = wf.render_sbatch(rr, "stage2.py", cores_per_element=a.cores, partition=a.partition, account=a.account,
                          mem=a.mem_per_cpu)
    print(f"{nr} {a.campaign} runs to rerun", file=sys.stderr)
    print(sb)
    return 0


def cmd_status(a):
    for p in sorted(glob.glob(sdir("tasks", "*.tsv"))):
        if p.endswith(("_rerun.tsv", "_failed.tsv")):
            continue
        wf.print_status(p)
        if a.resubmit:
            rr, nr, ff, nf, _ = wf.resubmit_list(p)
            if nr:
                print(f"  rerun {nr}: sbatch {wf.render_sbatch(rr, 'stage2.py', cores_per_element=a.cores, partition=a.partition, account=a.account, mem=a.mem_per_cpu)}")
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
    st = min(m["states"], key=lambda x: abs(x["rho"] - cfg["density"]))
    r = kin.rates(d, m, collision_time=st["collision_time"])
    th = eq.thermo_summary(d)
    comp = eq.composition(d, m)
    out = {"run": os.path.basename(d), "dir": d, "model": m["id"], "D": m["family_D"], "dW": m["dW_target"],
           "rho": cfg["density"], "N": cfg["n"], "dt": cfg["dt"], "tag": "dtcheck" if "_dtcheck_" in d else "nve",
           "duration": res["production_time"], "seconds_per_step": res["seconds_per_step"],
           "wall_seconds": res.get("wall_seconds"), "kinetics": r, "thermo": th,
           "state": io.status(d).get("state"), "analysed_at": res["time"],
           "f_units_md": comp["by_cutoff"][0]["f_units"] if "by_cutoff" in comp else None,
           "K_md": comp["by_cutoff"][0]["K_comb"] if "by_cutoff" in comp else None}
    try:
        out["D_self"] = tr.diffusion_msd(res).get("D")
    except Exception:  # no MSD samples
        out["D_self"] = None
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


def equilibrium_reference():
    """The Stage-1 K_app(rho) (equilibrium_reference.json of the runs, else
    the committed copy in results/stage1)."""
    for p in (os.path.join(wf.ROOT, "stage1", "equilibrium_reference.json"),
              os.path.join(io.PIPELINE, "results", "stage1", "equilibrium_reference.json")):
        if os.path.exists(p):
            return io.read_json(p).get("models", {})
    return {}


def md_vs_mc(K, ref_rows, rho):
    """The MD composition K_app (replica mean) against the Stage-1 MC K_app
    at the same density: relative difference with its 95 % interval."""
    r = next((x for x in ref_rows if abs(x["rho"] - rho) < 1e-12), None)
    if r is None or not K or K["n"] < 2:
        return None
    d = K["mean"] / r["K_app"] - 1
    se = (1 + d) * math.hypot(K["sem"] / K["mean"], r["K_app_se"] / r["K_app"])
    h = K["ci95"] / K["sem"] * se if K["sem"] else float("nan")
    lo, hi = d - h, d + h
    return {"rel_diff": d, "se": se, "ci95": [lo, hi], "K_app_mc": r["K_app"], "K_md": K["mean"],
            "verdict": "different" if (lo > 0 or hi < 0) else ("within 5 %" if -0.05 < lo and hi < 0.05
                                                              else "not shown within 5 %")}


def aggregate(rs, m, dirs, ref=None):
    """The pooled pilot state of the replicas `rs` (analyse_run rows) of one
    model, density and N."""
    rho, n = rs[0]["rho"], rs[0]["N"]
    k = kin.combine([r["kinetics"] for r in rs])
    st = min(m["states"], key=lambda s: abs(s["rho"] - rho))
    run_per_replica = sum(r["duration"] for r in rs) / len(rs)
    stb = k.get("stable") or {}
    results = [io.read_json(os.path.join(d, "results.json")) for d in dirs]
    transport = {}
    for q, kind in (("eta", "shear"), ("lambda", "heat"), ("eta_bulk", "bulk")):
        try:
            g = tr.gk(results, kind)
            transport[q] = {"value": g["value"], "sem": g["sem"], "n": len(results), "converged": g["converged"],
                            "t_cut": g.get("t_cut")}
        except Exception as ex:  # too short for an ACF
            transport[q] = {"value": float("nan"), "sem": float("nan"), "n": len(results), "converged": False,
                            "error": repr(ex)}
    Dv = replica_ci([r.get("D_self") for r in rs])
    transport["D"] = {"value": Dv["mean"], "sem": Dv["sem"], "n": Dv["n"], "converged": Dv["n"] >= 2}
    Kmd = replica_ci([r.get("K_md") for r in rs])
    wall = [r.get("wall_seconds") for r in rs if r.get("wall_seconds")]
    e = {"model": m["id"], "D": m["family_D"], "dW": m["dW_target"], "rho": rho, "N": n, "dt": rs[0]["dt"],
         "replicas": len(rs),
         "duration_total": sum(r["duration"] for r in rs), "kinetics": k,
         "class": kin.classify(k, CRITERIA["min_events"], CRITERIA["min_tau"], run_per_replica),
         "stable_lag": stb.get("plateau_lag"),
         "stable_lag_collisions": stb["plateau_lag"] / st["collision_time"] if stb.get("plateau_lag") is not None
         else None,
         "max_lag": max((r["lag"] for r in stb.get("rows", [])), default=None),
         "unfinished_continuations": sum(r.get("state") != "completed" for r in rs),
         "kf_stable": stb.get("kf", float("nan")),
         "kb_stable": stb.get("kb", float("nan")), "kf_stable_rel": stb.get("kf_rel", float("nan")),
         "kb_stable_rel": stb.get("kb_rel", float("nan")), "stable_events": [stb.get("nf"), stb.get("nd")],
         "K_kin_stable": stb.get("K_kin", float("nan")), "K_eq_stable": stb.get("K_eq", float("nan")),
         "tau_chem_stable": stb.get("tau_chem", float("nan")),
         "kf_stable_ci95": 1.96 * stb.get("kf", float("nan")) * stb.get("kf_rel", float("nan")),
         "kb_stable_ci95": 1.96 * stb.get("kb", float("nan")) * stb.get("kb_rel", float("nan")),
         "tau_chem_stable_ci95": 1.96 * stb.get("tau_chem", float("nan")) * max(stb.get("kf_rel", float("nan")),
                                                                                stb.get("kb_rel", float("nan"))),
         "lifetime_stable_ci95": 1.96 * stb.get("lifetime", float("nan")) * stb.get("kb_rel", float("nan")),
         "lifetime_stable": stb.get("lifetime", float("nan")),
         "stabilised_fraction": stb.get("stabilised_fraction", float("nan")),
         # pooled over replicas (events / exposure) with Poisson 95 % intervals; the replica
         # spread is kept in kinetics.kf / kinetics.kb
         "kf": k["kf_pooled"], "kf_ci95": 1.96 * k["kf_pooled"] * k["kf_pooled_rel"],
         "kb": k["kb_pooled"], "kb_ci95": 1.96 * k["kb_pooled"] * k["kb_pooled_rel"],
         "kf_tst": m["tst"]["kf_tst_site"], "kb_tst": m["tst"]["kb_tst_site"],
         "lifetime": k["lifetime_rmean"]["mean"], "lifetime_ci95": k["lifetime_rmean"]["ci95"],
         "tau_chem": k["tau_chem"]["mean"], "tau_chem_ci95": k["tau_chem"]["ci95"],
         "tau_chem_rates": k["tau_chem_rates"]["mean"], "tau_chem_estimate": st["tau_chem_UV_estimate"],
         "collision_time": st["collision_time"], "K_kin": k["K_kin"]["mean"], "K_eq": k["K_eq_rt"]["mean"],
         "K_db": m["K"], "f_units_md": replica_ci([r["f_units_md"] for r in rs])["mean"],
         "K_md": Kmd, "md_vs_mc": md_vs_mc(Kmd, (ref or {}).get(m["id"], []), rho),
         "transport": transport,
         "seconds_per_step": sum(r["seconds_per_step"] for r in rs) / len(rs),
         "core_hours_per_replica_used": sum(wall) / len(wall) / 3600 if wall else float("nan"),
         "correlation_times": {kk: replica_ci([r["correlation_times"].get(kk) for r in rs]) for kk in
                               ["shear", "bulk", "heat"]},
         "gk_pilot": {kk: replica_ci([r["correlation_times"].get(kk + "_gk_running") for r in rs]) for kk in
                      ["shear", "bulk", "heat"]},
         "energy_drift_per_particle": max(abs(r["thermo"].get("E_drift_per_unit_time_per_particle", 0))
                                          for r in rs)}
    e["tau_chem_measured"] = pilot2.tau_known(e)
    return e


def size_inputs(agg):
    """{(model, N): {quantity: {value, sem, n}}} for pilot2.size_comparison."""
    out = {}
    for e in agg:
        q = {"eta": e["transport"]["eta"], "lambda": e["transport"]["lambda"], "D": e["transport"]["D"]}
        for x in ("kf_stable", "kb_stable"):
            v, rel = e.get(x), e.get(x + "_rel")
            if v == v and rel == rel and v:
                q[x] = {"value": v, "sem": v * rel, "n": 1000}
        out[(e["model"], e["N"])] = q
    return out


def cmd_collect(a):
    db = io.load_db()
    ref = equilibrium_reference()
    rows = []
    for d in sorted(glob.glob(sdir("pilot", "*"))):
        # a run with a results.json is analysed at its time (the last save:
        # end of the run, checkpoint, time limit or cancel); --completed-only:
        # finished runs only, as before 2026-12-26
        if not os.path.exists(os.path.join(d, "results.json")) or \
                (a.completed_only and io.status(d).get("state") != "completed"):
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
        try:
            agg.append(aggregate(rs, io.model(db, mid), [r["dir"] for r in rs], ref))
        except Exception as e:
            rows.append({"run": f"{mid}_rho{rho:g}_N{n}", "error": "aggregate: " + repr(e)})
    # a size comparison counts only between resolved pilots (a short pilot's
    # Green-Kubo plateau can be spurious); the others are inconclusive
    size_models = {e["model"] for e in agg if e["N"] != a.n_ref}
    for e in agg:
        needs, _ = pilot2.extension_needs(e, CRITERIA, size_state=e["model"] in size_models)
        e["open_requirements"] = [r for r, _ in needs]
    size = {}
    for rho in sorted({e["rho"] for e in agg}):
        sel = [e for e in agg if e["rho"] == rho]
        size[f"{rho:g}"] = pilot2.size_comparison(
            size_inputs(sel), a.n_ref, resolved={(e["model"], e["N"]) for e in sel if not e["open_requirements"]})
    dtc = [r for r in rows if "error" not in r and r["tag"] == "dtcheck"]
    summary = {"time": time.strftime("%Y-%m-%dT%H:%M:%S"), "git_commit": wf.git_commit(), "runs": rows,
               "states": agg, "dt_checks": dtc, "size": size, "n_ref": a.n_ref,
               "size_margin": pilot2.SIZE_MARGIN, "pilot_parameters": pilot2.PILOT}
    os.makedirs(sdir(), exist_ok=True)
    with open(sdir("summary.json"), "w") as f:
        json.dump(summary, f, indent=1, default=float)
    fig = sdir("figures")
    if agg:
        try:
            figures.fig5_rates(agg, fig)
            figures.fig5b_rates_vs_lag(agg, fig)
            figures.fig6_lifetime(agg, fig)
            figures.fig7_tau_chem(agg, fig)
        except Exception as e:  # no matplotlib: the report and summary are complete without figures
            print(f"figures skipped: {e!r}", file=sys.stderr)
    write_report(summary)
    print(f"{len(rows)} pilots, {len(agg)} states -> {sdir('summary.json')}")
    return 0


def chem_time(e):
    """tau_chem used for planning: the stable-bond rates (plateau lag), else
    the composition ACF, else the database estimate."""
    for k in ("tau_chem_stable", "tau_chem", "tau_chem_estimate"):
        if k == "tau_chem" and not e.get("kinetics", {}).get("tau_chem_resolved", False):
            continue  # an unresolved ACF integral is biased low by the finite run
        v = e.get(k)
        if v is not None and v == v and v > 0:
            return v
    return float("nan")


def production_plan(e, crit, dt):
    """Duration and cost of the production replicas of one resolved state."""
    tau = chem_time(e)
    t_tau = crit["prod_tau"] * tau
    # GK error scaling from the pilot replica spread: rel(T) = rel_pilot * sqrt(T_pilot / T) / sqrt(replicas)
    t_err = 0.0
    for kk, q in [("shear", "eta"), ("bulk", "eta_bulk"), ("heat", "lambda")]:
        x = (e.get("transport") or {}).get(q) or {}
        if x.get("converged") and x.get("value") and x.get("n", 0) >= 2:
            # the Green-Kubo integral at its plateau cut (since 2026-12-21)
            g = {"n": x["n"], "sem": x["sem"], "mean": x["value"]}
        else:
            g = e["gk_pilot"][kk]  # the running integral to the last lag
        if g["n"] >= 2 and g["mean"]:
            rel = g["sem"] * math.sqrt(g["n"]) / abs(g["mean"])  # single-replica relative SD
            t_pilot = e["duration_total"] / e["replicas"]
            t_need = t_pilot * (rel / crit["target_rel_err"]) ** 2 / crit["replicas"]
            t_err = max(t_err, t_need)
    t = max(t_tau, t_err)
    steps = t / dt
    hours = steps * e["seconds_per_step"] / 3600
    # NVE energy drift measured in the pilots, turned into the temperature
    # change over the planned production (c_v = 5/2 k_B per rigid linear unit,
    # dilute limit). Above 0.5 % the production must be split into NVE
    # segments with a rescale in between, or run at a smaller time step.
    drift = abs(e.get("energy_drift_per_particle") or 0.0)
    dT = drift * t / 2.5
    return {"t_production": t, "t_from_tau": t_tau, "t_from_error": t_err, "steps": steps,
            "temperature_drift_fraction": dT, "drift_ok": bool(dT <= 0.005),
            "core_hours_per_replica": hours, "replicas": crit["replicas"], "core_hours": hours * crit["replicas"]}


def gate_evaluation(summary, dt, crit=None):
    """The Stage-2 gate (criteria CRITERIA, unchanged since 2026-12-21) of a
    collected summary: (production matrix, unresolved states with reasons)."""
    crit = dict(crit or CRITERIA)
    matrix, unresolved = [], []
    n_ref = summary.get("n_ref", 1000)
    for e in summary["states"]:
        if e["N"] != n_ref:
            continue  # the size series establishes the production N; it is not a production state
        reasons = []
        n_prod, size_note = pilot2.production_size(summary.get("size", {}).get(f"{e['rho']:g}", {}),
                                                   int(round(e["D"])), n_ref)
        if n_prod is None:
            reasons.append(size_note)
        mm = e.get("md_vs_mc")
        if mm is None:
            reasons.append("no MD-vs-MC composition comparison (Stage-1 reference or replicas missing)")
        elif mm["verdict"] == "different":
            reasons.append(f"MD composition differs from the Stage-1 K_app: {mm['rel_diff']:+.3f} "
                           f"[{mm['ci95'][0]:+.3f}, {mm['ci95'][1]:+.3f}]")
        k = e["kinetics"]
        if e.get("stable_lag") is None:
            reasons.append(f"no plateau of the lag-filtered rates (events {k['formations']}/{k['dissociations']}, "
                           "mostly collision complexes)")
        nf, nd = [x or 0 for x in (e.get("stable_events") or [0, 0])]
        if min(nf or 0, nd or 0) < crit["min_events"]:
            reasons.append(f"stable-bond events {nf}/{nd} < {crit['min_events']}")
        tc = chem_time(e)
        if not (tc == tc) or e["duration_total"] / e["replicas"] < crit["min_tau"] * tc:
            reasons.append(f"run/tau_chem {e['duration_total'] / max(e['replicas'], 1) / tc if tc == tc and tc > 0 else 0:.1f} < {crit['min_tau']}")
        Kk, Ke = e.get("K_kin_stable", float("nan")), e.get("K_eq_stable", float("nan"))
        if Kk == Kk and Ke == Ke and Ke:
            rel = math.hypot(e["kf_stable_rel"], e["kb_stable_rel"])
            if abs(Kk / Ke - 1) > max(crit["kin_tol"], 2 * rel):
                reasons.append(f"K_kin/K_eq (stable bonds) = {Kk / Ke:.3f}")
        entry = {"model": e["model"], "rho": e["rho"], "N": n_prod or e["N"], "D": e["D"], "dW": e["dW"],
                 "class": e["class"], "size": size_note,
                 "md_vs_mc": (mm or {}).get("verdict")}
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
        if not plan["drift_ok"]:
            entry["warnings"] = [f"energy drift would change T by {100 * plan['temperature_drift_fraction']:.2f} % "
                                 "over the production: segment it or reduce dt"]
        matrix.append(entry)
    return matrix, unresolved


def cmd_gate(a):
    summary = io.read_json(sdir("summary.json"))
    g1 = io.read_json(GATE1) if os.path.exists(GATE1) else None
    crit = dict(CRITERIA)
    dt = a.dt or (g1["dt"] if g1 else None)
    size_states = [e for e in summary["states"] if e["N"] != summary.get("n_ref", 1000)]
    matrix, unresolved = gate_evaluation(summary, dt, crit)
    g = {"time": time.strftime("%Y-%m-%dT%H:%M:%S"), "git_commit": wf.git_commit(), "criteria": crit, "dt": dt,
         "density_policy": (g1 or {}).get("density_policy"), "production_density": (g1 or {}).get("production_density"),
         "size_margin": pilot2.SIZE_MARGIN, "size_series": summary.get("size", {}),
         "size_states": [{"model": e["model"], "rho": e["rho"], "N": e["N"]} for e in size_states],
         "production_matrix": matrix, "unresolved": unresolved,
         "total_core_hours": sum(e["core_hours"] for e in matrix),
         "reviewed": False,
         "note": "set reviewed = true after the cost estimates and the pilot convergence have been reviewed; "
                 "stage3.py prepare-production refuses an unreviewed matrix"}
    print(f"production states {len(matrix)} ({g['total_core_hours']:.0f} core-h), unresolved {len(unresolved)}")
    for e in unresolved:
        print(f"  UNRESOLVED {e['model']} rho {e['rho']} N {e['N']}: {'; '.join(e['reasons'])}")
    if a.write:
        if os.path.exists(GATE2) and io.read_json(GATE2).get("status") == "closed-unresolved":
            raise SystemExit(f"{GATE2}: Stage 2 is closed (unresolved) and its record is kept; not overwritten")
        with open(GATE2, "w") as f:
            json.dump(g, f, indent=1, default=float)
        print(f"-> {GATE2}")
    return 0



# ------------------------------------------------------------------ closure (2026-12-28)

RESULTS2 = os.path.join(HERE, "results", "stage2")
CLOSURE_DECISION = (
    "Stage 2 is closed as UNRESOLVED under its original criteria (in particular run/tau_chem >= 20 per pilot "
    "replica), not as passed. The original gate and its evaluation are kept unchanged. The project lead "
    "decided on 2026-12-28 to proceed with Stage 3, scope A (D, eta, lambda and the reaction kinetics of all "
    "12 models at rho* = 0.005, T* = 1, dt* = 5e-5, potentials unchanged; no bulk-viscosity production), "
    "with the open Stage-2 questions answered inside the Stage-3 production validation.")


def closure_record(summary, g1=None):
    """The closure of Stage 2: the original criteria and gate evaluation
    (recomputed, unchanged), every unresolved finding with its numbers, the
    cost of meeting the 20-tau_chem criterion with separate pilots, and the
    post-hoc temperature analysis of the MD composition (not a gate change)."""
    from patchy import plan3
    dt = (g1 or {}).get("dt") or 5e-5
    matrix, unresolved = gate_evaluation(summary, dt)
    n_ref = summary.get("n_ref", 1000)
    prod = [e for e in summary["states"] if e["N"] == n_ref]
    cost = []
    for e in prod:
        tc = chem_time(e)
        t_now = e["duration_total"] / e["replicas"]
        per = e["seconds_per_step"] / e["dt"] / 3600  # core-hours per unit of time, one replica
        t20 = CRITERIA["min_tau"] * tc
        t50 = CRITERIA["prod_tau"] * tc
        cost.append({"model": e["model"], "tau_chem": tc, "t_per_replica": t_now, "run_over_tau": t_now / tc,
                     "t_20tau": t20, "extra_core_hours_4_pilots": max(t20 - t_now, 0.0) * per * e["replicas"],
                     "wall_days_per_pilot": t20 * per / 24,
                     "core_hours_production_50tau_5_replicas": t50 * per * CRITERIA["replicas"]})
    # post-hoc: the MD composition with the replica temperature as control
    # variate (coefficient common to all runs; unbiased for any coefficient)
    ref = equilibrium_reference()
    by = {}
    for r in summary["runs"]:
        if r.get("tag") == "nve" and r.get("K_md"):
            by.setdefault((r["model"], r["N"]), []).append(r)
    groups = {k: ([r["K_md"] for r in rs], {"T": [r["thermo"]["T"]["mean"] - 1.0 for r in rs]})
              for k, rs in by.items()}
    sl, sl_dof = plan3.common_slopes(groups, ["T"], log=True)
    fam_sl = {f: plan3.common_slopes({k: v for k, v in groups.items() if k[0].startswith(f"D{f}_")}, ["T"],
                                     log=True)[0]["T"] for f in plan3.FAMILIES}
    temp, pv = [], {}
    for (mid, n), rs in sorted(by.items()):
        row = next((x for x in ref.get(mid, []) if abs(x["rho"] - rs[0]["rho"]) < 1e-12), None)
        if not row:
            continue
        T = [r["thermo"]["T"]["mean"] for r in rs]
        mse = row["K_app_se"] / row["K_app"]
        res = {}
        for tag, b in (("raw", 0.0), ("T_adjusted", sl["T"][0])):
            est = plan3.cv_fixed([r["K_md"] for r in rs], {"T": [t - 1 for t in T]}, {"T": b}, log=True)
            lr = math.log(est["value"] / row["K_app"])
            lse = math.hypot(est["log_se"], mse)
            iv = gate1.interval(math.expm1(lr), math.exp(lr) * lse, est["dof"])
            iv["p"] = plan3.p_two_sided(lr / lse, est["dof"])
            iv["different"] = bool(iv["ci95"][0] > 0 or iv["ci95"][1] < 0)
            iv["within_5pct"] = gate1.equivalent(iv, 0.05)
            res[tag] = iv
        pv[(mid, n)] = res["raw"]["p"]
        temp.append({"model": mid, "N": n, "replicas": len(rs), "T_min": min(T), "T_max": max(T), **res})
    holm = plan3.holm(pv, 0.05)
    for t in temp:
        t["raw"]["different_holm"] = holm[(t["model"], t["N"])]
    db = io.load_db()
    slopes = {}
    for mid in {t["model"] for t in temp}:
        th = io.model(db, mid).get("thermo", {})
        slopes[mid] = th.get("dlnK_dT")
    vis = [e for e in summary["states"]]
    bulk_rel = [e["transport"]["eta_bulk"]["sem"] / e["transport"]["eta_bulk"]["value"] for e in vis
                if (e["transport"].get("eta_bulk") or {}).get("value")]
    T_all = [r["thermo"]["T"]["mean"] for r in summary["runs"] if r.get("tag") == "nve"]
    findings = [
        {"id": "run_over_tau_chem", "status": "unresolved",
         "text": f"run/tau_chem per pilot replica {min(c['run_over_tau'] for c in cost):.1f}-"
                 f"{max(c['run_over_tau'] for c in cost):.1f} < {CRITERIA['min_tau']} for all {len(cost)} states"},
        {"id": "tau_chem_vs_estimate", "status": "finding",
         "text": "measured tau_chem (lasting-dimer rates) is "
                 f"{min(e['tau_chem_measured'] / e['tau_chem_estimate'] for e in prod):.0f}-"
                 f"{max(e['tau_chem_measured'] / e['tau_chem_estimate'] for e in prod):.0f} times the database "
                 "estimate (all committed bonds): most bonds are collision complexes that redissociate; a bond "
                 f"lasts with probability {min(e['stabilised_fraction'] for e in prod):.3f}-"
                 f"{max(e['stabilised_fraction'] for e in prod):.3f}"},
        {"id": "size", "status": "unresolved",
         "text": "size requirement not established for any family (size pilots N = 2000, 4096, 8000 not resolved; "
                 "comparison inconclusive)"},
        {"id": "md_vs_mc_composition", "status": "unresolved",
         "text": "MD vs Stage-1 MC composition: " + "; ".join(
             f"{e['model']} N {e['N']}: {e['md_vs_mc']['rel_diff']:+.3f} [{e['md_vs_mc']['ci95'][0]:+.3f}, "
             f"{e['md_vs_mc']['ci95'][1]:+.3f}] ({e['md_vs_mc']['verdict']})"
             for e in summary["states"] if (e.get("md_vs_mc") or {}).get("verdict") == "different")
                 + f"; the other {sum(1 for e in summary['states'] if e.get('md_vs_mc') and e['md_vs_mc']['verdict'] != 'different')} "
                   "states not shown within 5 %"},
        {"id": "replica_temperature", "status": "finding (post hoc); D3_dW7 still unresolved",
         "text": f"the NVE replicas run at their own temperatures, {min(T_all):.3f}-{max(T_all):.3f} (canonical "
                 "energy fluctuation of the starting states plus the composition-energy coupling), and the "
                 "composition, rates and transport follow them. With the replica temperature as control variate "
                 f"(common coefficient dlnK/dT = {sl['T'][0]:+.2f} +- {sl['T'][1]:.2f} over all runs, {sl_dof} dof; "
                 "the database values -7.6 to -9.7 are larger because the composition lags the replica "
                 "temperature in runs of a few tau_chem) the D3_dW7 difference becomes "
                 + "; ".join(f"{t['T_adjusted']['est']:+.3f} [{t['T_adjusted']['ci95'][0]:+.3f}, "
                             f"{t['T_adjusted']['ci95'][1]:+.3f}]" for t in temp
                             if t["model"] == "D3_dW7" and t["N"] == n_ref)
                 + ": no longer significant, but not shown within 5 % either, so NOT resolved. Over the "
                 f"{len(temp)} states one raw difference significant at 5 % is about what chance gives "
                 f"({0.05 * len(temp):.1f} expected); with a Holm correction none is "
                 f"({sum(t['raw']['different_holm'] for t in temp)} significant). This is an analysis of the "
                 "existing data, not a change of the Stage-2 gate; Stage 3 tests the composition with 8 "
                 "replicas, the predefined control variate and Holm's correction"},
        {"id": "gk_temperature", "status": "finding",
         "text": "the Green-Kubo prefactors used the target temperature 1, not the replica temperature "
                 "(1/T for eta, 1/T^2 for lambda): second order in the replica mean (mean T ~ 1), but it adds "
                 "replica scatter (up to ~6 % for lambda at T = 1.03); Stage 3 uses the replica temperature"},
        {"id": "bulk_viscosity", "status": "unresolved (preliminary values kept)",
         "text": f"bulk viscosity relative errors {min(bulk_rel):.2f}-{max(bulk_rel):.2f}; the plateau cuts are "
                 "mostly shorter than the chemical relaxation time, so the slow chemical part is only partly "
                 "contained; the values are preliminary and kept in results/stage2/summary.json"},
        {"id": "bulk_correlation_time_D4", "status": "not understood",
         "text": "the bulk-stress correlation time (integral to the first zero / C(0)) is 0.007-0.011 for the D4 "
                 "models against 10-830 for D2/D3; plausibly C(0) is dominated by fast vibrations of the "
                 "deep-well bonds (the shear time also falls from ~12 (D2) to ~3.8 (D4)); not tested"},
        {"id": "lag_grid", "status": "corrected (2026-12-26, after the data)",
         "text": "stable-bond lag grid in collision times (see 'Changes of the Stage-2 methodology')"},
    ]
    return {"status": "closed-unresolved", "closed": time.strftime("%Y-%m-%dT%H:%M:%S"),
            "git_commit": wf.git_commit(), "decision": CLOSURE_DECISION,
            "criteria": dict(CRITERIA), "size_margin": pilot2.SIZE_MARGIN, "dt": dt,
            "summary": os.path.relpath(os.path.join(RESULTS2, "summary.json"), io.REPO),
            "summary_time": summary.get("time"), "summary_git_commit": summary.get("git_commit"),
            "gate_evaluation": {"production_states": len(matrix), "unresolved": unresolved},
            "findings": findings, "cost_of_20_tau_pilots": cost,
            "cost_totals": {"extra_core_hours_4_pilots": sum(c["extra_core_hours_4_pilots"] for c in cost),
                            "core_hours_production_50tau_5_replicas":
                                sum(c["core_hours_production_50tau_5_replicas"] for c in cost)},
            "temperature_analysis": temp, "dlnK_dT_database": slopes,
            "dlnK_dT_common": {"all": sl["T"], "dof": sl_dof, "families": {f"D{f}": v for f, v in fam_sl.items()}},
            "stage3": {"scope": "A", "plan": "pipeline/gates/stage3_plan.json"}}


def write_closure(g):
    c = g["cost_totals"]
    L = ["# Stage 2 closure", "",
         f"Closed {g['closed'][:10]} (commit `{g['git_commit']}`), from the Stage-2 summary of "
         f"{g['summary_time']} (commit `{g['summary_git_commit']}`). The record is `pipeline/gates/stage2.json`; "
         "report.md, summary.json and gate_evaluation.txt in this directory are unchanged.", "",
         "## Decision", "", g["decision"], "",
         "## The original gate, unchanged", "",
         "Criteria (2026-12-21): " + ", ".join(f"{k} = {v}" for k, v in g["criteria"].items())
         + f"; size margin +-{g['size_margin']:.0%}.", "",
         f"Evaluation: **{g['gate_evaluation']['production_states']} production states, "
         f"{len(g['gate_evaluation']['unresolved'])} unresolved**.", "",
         "| model | N | reasons |", "|---|---|---|"]
    for e in g["gate_evaluation"]["unresolved"]:
        L.append(f"| {e['model']} | {e['N']} | {'; '.join(e['reasons'])} |")
    L += ["", "## Unresolved findings and other findings", ""]
    for f in g["findings"]:
        L.append(f"* **{f['id']}** ({f['status']}): {f['text']}.")
    L += ["", "## Why meeting 20 tau_chem with separate pilots is inefficient", "",
          "The 20-relaxation-time requirement was meant to let each pilot's composition relax, so that its "
          "time averages are unbiased and its errors estimable from the run itself. Two facts make separate "
          "pilots of that length a poor use of the computer:", "",
          "1. **It is not needed for unbiased estimates.** Every pilot starts from its own Stage-1 MC state, an "
          "equilibrium sample of the same Hamiltonian at T = 1 with the composition included (Stage 1 validated "
          "it). The replica ensemble is canonical from the start and stays so under NVE, so replica means are "
          "unbiased at any run length, and the scatter of independent replicas contains the slow chemical "
          "fluctuations. What a long run buys is precision, and precision is bought as cheaply by more "
          "replicas and by control variates (the replica temperature, whose canonical mean is exactly 1).",
          "2. **It costs as much as the production itself.** The chemical relaxation time is 12-28 times the "
          "database estimate. Reaching 20 tau_chem in the 4 existing pilots of each state would cost "
          f"**{c['extra_core_hours_4_pilots']:,.0f} core-hours** more, and the slowest pilot would need "
          f"{max(x['wall_days_per_pilot'] for x in g['cost_of_20_tau_pilots']):.0f} days of wall time; the "
          "original production plan (50 tau_chem x 5 replicas) would then add "
          f"**{c['core_hours_production_50tau_5_replicas']:,.0f} core-hours**. The pilots would have become the "
          "production runs, paid for twice.", "",
          "| model | tau_chem | run per replica | run/tau_chem | 20 tau_chem | extra core-h (4 pilots) | "
          "wall days per pilot | production 50 tau x 5 (core-h) |", "|---|---|---|---|---|---|---|---|"]
    for x in g["cost_of_20_tau_pilots"]:
        L.append(f"| {x['model']} | {x['tau_chem']:,.0f} | {x['t_per_replica']:,.0f} | {x['run_over_tau']:.1f} | "
                 f"{x['t_20tau']:,.0f} | {x['extra_core_hours_4_pilots']:,.0f} | {x['wall_days_per_pilot']:.0f} | "
                 f"{x['core_hours_production_50tau_5_replicas']:,.0f} |")
    L += ["", "Stage 3 continues these pilots instead of discarding them (plan: `pipeline/results/stage3/plan.md`).",
          "", "## Post-hoc analysis: MD composition at the replica temperatures", "",
          "Not a change of the gate (the evaluation above stands). Each replica's ln K_md is adjusted to T = 1 "
          "with a coefficient common to all runs, dlnK/dT = "
          f"{g['dlnK_dT_common']['all'][0]:+.2f} +- {g['dlnK_dT_common']['all'][1]:.2f} "
          f"({g['dlnK_dT_common']['dof']} dof; families: "
          + ", ".join(f"{k} {v[0]:+.2f} +- {v[1]:.2f}" for k, v in g["dlnK_dT_common"]["families"].items())
          + "); ybar - b (Tbar - 1) is unbiased for any b because the canonical mean of the replica temperature "
          "is 1. MD/MC - 1 with 95 % intervals (dof replicas - 1); p of the raw difference and Holm over all "
          "states (n.s.: not significant after the correction). The raw column is the replica-mean ratio; the "
          "gate evaluation above uses its own estimator, hence +0.178 there against +0.176 here for D3_dW7.", "",
          "| model | N | replicas | T range | MD/MC - 1 raw | p raw | Holm | MD/MC - 1 at T = 1 | within 5 % |",
          "|---|---|---|---|---|---|---|---|---|"]
    for t in g["temperature_analysis"]:
        r, a = t["raw"], t["T_adjusted"]
        L.append(f"| {t['model']} | {t['N']} | {t['replicas']} | {t['T_min']:.3f}-{t['T_max']:.3f} | "
                 f"{r['est']:+.3f} [{r['ci95'][0]:+.3f}, {r['ci95'][1]:+.3f}]{' different' if r['different'] else ''} | "
                 f"{r['p']:.3f} | {'different' if r['different_holm'] else 'n.s.'} | "
                 f"{a['est']:+.3f} [{a['ci95'][0]:+.3f}, {a['ci95'][1]:+.3f}]{' different' if a['different'] else ''} | "
                 f"{'yes' if a['within_5pct'] else 'not shown'} |")
    L.append("")
    return "\n".join(L)


def cmd_close(a):
    src = a.summary or os.path.join(RESULTS2, "summary.json")
    summary = io.read_json(src)
    g1 = io.read_json(GATE1) if os.path.exists(GATE1) else None
    g = closure_record(summary, g1)
    text = write_closure(g)
    print(text if a.print else f"Stage 2 closure: {g['gate_evaluation']['production_states']} production states, "
          f"{len(g['gate_evaluation']['unresolved'])} unresolved; status {g['status']}")
    if a.write:
        if os.path.exists(GATE2) and io.read_json(GATE2).get("status") == "closed-unresolved" and not a.force:
            raise SystemExit(f"{GATE2} already records the closure (--force rewrites it)")
        with open(GATE2, "w") as f:
            json.dump(g, f, indent=1, default=float)
        with open(os.path.join(RESULTS2, "closure.md"), "w") as f:
            f.write(text)
        print(f"-> {GATE2}, {os.path.join(RESULTS2, 'closure.md')}")
    return 0

METHOD_CHANGES = [
    "## Changes of the Stage-2 methodology", "",
    "| date | before | after | reason |", "|---|---|---|---|",
    "| 2026-12-26 | Stable-bond rates on a fixed lag grid 0, 0.5, 1, 2, 5, 10, 20, 50, 100 time units; the plateau "
    "test of the last lag needs a later one, so no plateau beyond L = 50 could be found | Lag grid in units of "
    "the collision time t_coll of the state: 0 and the 1-2-5 sequence from 0.02 t_coll up to half the run "
    "(kinetics.stable_lags); plateau test and its 5 % level unchanged | Error in the design of the pilot "
    "campaign, found after extension round 1 (so after seeing the data): the grid had been chosen for "
    "rho* = 0.05 (t_coll ~ 3); at the common density 0.005 (t_coll = 28.2) a bond needs several collisions to "
    "be stabilised, the rates still change with age beyond 50, and 15 of 21 states were extended for a "
    "plateau that no run length could show (round 2 stopped by the investigator on 2026-12-26). |",
    "| 2026-12-26 | Only finished runs analysed | Every run with a results.json, at its time: patchy_md rewrites "
    "results.json and checkpoint.json together at every save (end of the run, every 30 min, time limit, cancel); "
    "series rows after it are left out and the bonds open at that time, censored by patchy_md only at the end "
    "of a run, are censored from the checkpoint (kinetics.events_at); `collect --completed-only` restores the "
    "old selection | Analysis of the pilots after round 2 was stopped (round 1 and the part of round 2 that "
    "ran); the runs keep their checkpoints and can be continued. |", ""]


def write_report(summary):
    L = ["# Stage 2 report: kinetics and pilots", "", f"Generated {summary['time']}, commit `{summary['git_commit']}`.", ""]
    L += METHOD_CHANGES
    L += [
         "## All committed events (barrier crossings, including collision complexes)", "",
         "| model | ρ | N | reps | k_f (±95%) | k_b (±95%) | k_f/k_f,TST | K_kin/K_eq | τ_chem (ACF) | events f/d |",
         "|---|---|---|---|---|---|---|---|---|---|"]
    for e in summary["states"]:
        k = e["kinetics"]
        L.append(f"| {e['model']} | {e['rho']:g} | {e['N']} | {e['replicas']} | {e['kf']:.3g} ± {e['kf_ci95']:.2g} | "
                 f"{e['kb']:.3g} ± {e['kb_ci95']:.2g} | {e['kf'] / e['kf_tst']:.3f} | "
                 f"{e['K_kin'] / e['K_eq'] if e['K_eq'] else float('nan'):.3f} | {e['tau_chem']:.3g} | "
                 f"{k['formations']}/{k['dissociations']} |")
    L += ["", "## Stable bonds (lag-filtered rates at the plateau lag; pooled Poisson errors)", "",
          "| model | ρ | N | lag (t_coll) | k_f (rel. err) | k_b (rel. err) | stabilised fraction | K_kin/K_eq | τ_chem | lifetime | events f/d | class |",
          "|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for e in summary["states"]:
        lag = e.get("stable_lag")
        if lag is None:
            ml = e.get("max_lag")
            L.append(f"| {e['model']} | {e['rho']:g} | {e['N']} | none up to {_f(ml, '.3g')} | – | – | – | – | – | – | – "
                     f"| {e['class']} |")
            continue
        nf, nd = e["stable_events"]
        L.append(f"| {e['model']} | {e['rho']:g} | {e['N']} | {lag:.3g} ({_f(e.get('stable_lag_collisions'), '.2g')}) | "
                 f"{e['kf_stable']:.3g} ({e['kf_stable_rel']:.2f}) | "
                 f"{e['kb_stable']:.3g} ({e['kb_stable_rel']:.2f}) | {e['stabilised_fraction']:.3f} | "
                 f"{e['K_kin_stable'] / e['K_eq_stable']:.3f} | {e['tau_chem_stable']:.4g} | "
                 f"{e['lifetime_stable']:.4g} | {nf}/{nd} | {e['class']} |")
    L += ["", "### Lag dependence (pooled)", ""]
    for e in summary["states"]:
        rows = (e["kinetics"].get("stable") or {}).get("rows", [])
        L.append(f"* {e['model']} ρ {e['rho']:g}: " + "; ".join(
            f"L={r['lag']:g}: k_f {r['kf']:.3g} ({r['nf']}), k_b {r['kb']:.3g} ({r['nd']})" for r in rows))
    if summary["dt_checks"]:
        L += ["", "## Time-step checks of the rates", ""]
        for r in summary["dt_checks"]:
            k = r["kinetics"]
            L.append(f"* {r['run']}: k_b = {k['kb']:.4g} (rel. err {k['kb_rel_err']:.2f}), k_f = {k['kf']:.4g}")
    L += report_pilot_sections(summary)
    with open(sdir("report.md"), "w") as f:
        f.write("\n".join(L) + "\n")


def _f(x, fmt=".4g"):
    return format(x, fmt) if isinstance(x, (int, float)) and x == x else "-"


def report_pilot_sections(summary):
    """Equilibrium check, transport, size series and cost of the pilots."""
    L = ["", "## MD composition against the Stage-1 equilibrium reference", "",
         "K_app of the MD pilots (replica mean, 95 % CI) against the Stage-1 MC K_app at the same density "
         "(equilibrium_reference.json). A difference rejects the state; 'not shown within 5 %' is reported "
         "(the MD composition of a dilute gas with few bonds is imprecise).", "",
         "| model | rho* | N | K_app (MD) | K_app (MC) | rel. diff [95 % CI] | verdict |", "|---|---|---|---|---|---|---|"]
    for e in summary["states"]:
        mm = e.get("md_vs_mc")
        if mm:
            L.append(f"| {e['model']} | {e['rho']:g} | {e['N']} | {mm['K_md']:.4f} | {mm['K_app_mc']:.4f} | "
                     f"{mm['rel_diff']:+.3f} [{mm['ci95'][0]:+.3f}, {mm['ci95'][1]:+.3f}] | {mm['verdict']} |")
        else:
            L.append(f"| {e['model']} | {e['rho']:g} | {e['N']} | - | - | - | no comparison |")
    L += ["", "## Chemical relaxation and transport correlation times", "",
          "tau_chem: stable-bond relaxation time (else the resolved composition ACF); correlation times: "
          "integral of the normalised ACF to its first zero (replica mean); Green-Kubo coefficients at the "
          "plateau cut (patchy/transport.py select_window), relative standard error over replicas.", "",
          "| model | rho* | N | reps | run/replica | tau_chem | tau_shear | tau_heat | tau_bulk | eta (rel. se) | "
          "lambda (rel. se) | eta_bulk (rel. se) | D |", "|---|---|---|---|---|---|---|---|---|---|---|---|---|"]

    def coef(x):
        if not x or not x.get("converged"):
            return "no plateau"
        return f"{x['value']:.4g} ({abs(x['sem'] / x['value']):.2f})" if x["value"] else "-"
    for e in summary["states"]:
        ct, t = e["correlation_times"], e.get("transport", {})
        L.append(f"| {e['model']} | {e['rho']:g} | {e['N']} | {e['replicas']} | "
                 f"{e['duration_total'] / e['replicas']:.4g} | {_f(e.get('tau_chem_measured'))} | "
                 f"{_f(ct['shear']['mean'])} | {_f(ct['heat']['mean'])} | {_f(ct['bulk']['mean'])} | "
                 f"{coef(t.get('eta'))} | {coef(t.get('lambda'))} | {coef(t.get('eta_bulk'))} | "
                 f"{_f((t.get('D') or {}).get('value'))} |")
    L += ["", "## System size", "",
          f"Relative difference against N = {summary.get('n_ref', 1000)} (90 % CI; equivalence margin "
          f"+-{summary.get('size_margin', pilot2.SIZE_MARGIN):.0%}, fixed before the pilots). Larger boxes "
          "without an MC state start from 2^3 copies of one (pilot2.tile_state).", "",
          "| rho* | model | N | quantity | rel. diff | 90 % CI | verdict |", "|---|---|---|---|---|---|---|"]
    for rho, cmp in summary.get("size", {}).items():
        for mid, o in cmp.items():
            for n, qs in o["sizes"].items():
                for q, iv in qs.items():
                    if iv:
                        L.append(f"| {rho} | {mid} | {n} | {q} | {iv['est']:+.3f} | [{iv['ci90'][0]:+.3f}, "
                                 f"{iv['ci90'][1]:+.3f}] | {iv['verdict']} |")
                    else:
                        why = "pilots unresolved" if n in o.get("unresolved_pilots", []) else "no estimate"
                        L.append(f"| {rho} | {mid} | {n} | {q} | - | - | {why} |")
            L.append(f"| {rho} | {mid} | all | | | | **{o['verdict']}** |")
    L += ["", "## Cost of the pilots", "", "| model | rho* | N | seconds/step | core-h per replica used | run/replica |",
          "|---|---|---|---|---|---|"]
    for e in summary["states"]:
        L.append(f"| {e['model']} | {e['rho']:g} | {e['N']} | {e['seconds_per_step']:.3g} | "
                 f"{_f(e.get('core_hours_per_replica_used'), '.1f')} | {e['duration_total'] / e['replicas']:.4g} |")
    n_ref = summary.get("n_ref", 1000)
    L += ["", "## Estimated Stage-3 production cost", "",
          f"Per production state (N = {n_ref}): production length per replica = max({CRITERIA['prod_tau']} "
          f"tau_chem, the length that brings the Green-Kubo relative error to {CRITERIA['target_rel_err']:.0%} "
          f"with {CRITERIA['replicas']} replicas, scaled from the pilot scatter as 1/sqrt(T)); cost at the "
          "measured seconds per step. An estimate from the pilots, not a plan: states with open requirements "
          "are marked and their numbers rest on unresolved quantities.", "",
          "| model | t_prod/replica | from tau_chem | from GK error | core-h/replica | core-h total | "
          "T drift ok | open requirements |", "|---|---|---|---|---|---|---|---|"]
    tot = 0.0
    for e in summary["states"]:
        if e["N"] != n_ref:
            continue
        try:
            pl = production_plan(e, CRITERIA, e.get("dt") or 5e-5)
        except Exception as ex:  # no usable pilot numbers
            L.append(f"| {e['model']} | - | - | - | - | - | - | plan failed: {ex!r} |")
            continue
        tot += pl["core_hours"] if pl["core_hours"] == pl["core_hours"] else 0.0
        L.append(f"| {e['model']} | {pl['t_production']:.3g} | {pl['t_from_tau']:.3g} | {pl['t_from_error']:.3g} | "
                 f"{pl['core_hours_per_replica']:.0f} | {pl['core_hours']:.0f} | {'yes' if pl['drift_ok'] else 'no'} | "
                 f"{'; '.join(e.get('open_requirements') or []) or '-'} |")
    L += ["", f"Total: {tot:.0f} core-hours ({CRITERIA['replicas']} replicas per state)."]
    return L


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    common = argparse.ArgumentParser(add_help=False)
    wf.add_cluster_args(common)
    p = sub.add_parser("bench")
    p.add_argument("--model", default="D3_dW7")
    p.add_argument("--N", type=int, nargs="+", default=[256, 512, 1000, 2000, 4000])
    p.add_argument("--densities", type=float, nargs="+", default=[0.005, 0.01, 0.02, 0.05])
    p.add_argument("--dt", type=float, default=5e-5)
    p.add_argument("--steps", type=int, default=20000)
    p.add_argument("--cluster-factor", type=float, default=1.0)
    p = sub.add_parser("estimate")
    p.add_argument("--families", type=int, nargs="+", default=[2, 3, 4])
    p.add_argument("--densities", type=float, nargs="+", default=[0.005],
                   help="the common production density (0.01 0.02: sensitivity studies)")
    p.add_argument("--n", type=int, default=1000)
    p.add_argument("--dt", type=float, default=5e-5)
    p.add_argument("--replicas", type=int, default=5)
    p.add_argument("--target", type=float, default=0.05, help="relative standard error per coefficient")
    p.add_argument("--gk-rel-sd", type=float, default=0.08)
    p.add_argument("--gk-ref-time", type=float, default=20000.0)
    p.add_argument("--n-tau", type=float, default=50.0)
    p.add_argument("--tau-scale", type=float, default=1.0,
                   help="multiply the database tau_chem estimates (pilot/database ratio)")
    p = sub.add_parser("prepare", parents=[common])
    p.add_argument("--replicas", type=int, default=pilot2.PILOT["replicas"])
    p.add_argument("--n-ref", type=int, default=1000, help="N of --states entries without one")
    p.add_argument("--size-models", nargs="*", default=pilot2.PILOT["size_models"])
    p.add_argument("--size-N", type=int, nargs="*", default=pilot2.PILOT["size_N"])
    p.add_argument("--dt", type=float, default=None, help="override the Stage-1 time step")
    p.add_argument("--t-prep", type=float, default=pilot2.PILOT["t_prep"])
    p.add_argument("--tau-scale", type=float, default=1.0,
                   help="multiply the database tau_chem of the first production")
    p.add_argument("--t-max", type=float, default=None, help="cap the production time (local pilots)")
    p.add_argument("--states", nargs="*", default=None, help="model:rho[:N] instead of the approved states")
    p.add_argument("--include-sensitivity", action="store_true",
                   help="also the finite-density sensitivity states of the Stage-1 gate")
    p.add_argument("--allow-ungated", action="store_true")
    p.add_argument("--campaign", default="pilot")
    p.add_argument("--dry-run", action="store_true",
                   help="print the campaign (MC states from results/stage1/summary.json); write nothing")
    p = sub.add_parser("extend-md", parents=[common])
    p.add_argument("--campaign", required=True)
    p.add_argument("--n-ref", type=int, default=1000)
    p.add_argument("--budget", type=float, default=None,
                   help=f"core-hours per replica (default {pilot2.PILOT['budget_core_hours_per_replica']:g})")
    p.add_argument("--dry-run", action="store_true")
    p = sub.add_parser("rerun", parents=[common])
    p.add_argument("campaign")
    p = sub.add_parser("status", parents=[common])
    p.add_argument("--resubmit", action="store_true")
    p = sub.add_parser("run-local")
    p.add_argument("campaign")
    p.add_argument("--jobs", type=int, default=None)
    p = sub.add_parser("collect")
    p.add_argument("--n-ref", type=int, default=1000)
    p.add_argument("--completed-only", action="store_true",
                   help="analyse finished runs only (default: every run with a results.json, at its time)")
    p = sub.add_parser("close", help="close Stage 2 as unresolved (gates/stage2.json, results/stage2/closure.md)")
    p.add_argument("--summary", default=None, help="Stage-2 summary (default: results/stage2/summary.json)")
    p.add_argument("--write", action="store_true")
    p.add_argument("--force", action="store_true")
    p.add_argument("--print", action="store_true")
    p = sub.add_parser("gate")
    p.add_argument("--write", action="store_true")
    p.add_argument("--dt", type=float, default=None)
    a = ap.parse_args(argv)
    return {"bench": cmd_bench, "estimate": cmd_estimate, "prepare": cmd_prepare, "extend-md": cmd_extend_md,
            "rerun": cmd_rerun, "status": cmd_status, "run-local": cmd_run_local, "collect": cmd_collect,
            "gate": cmd_gate, "close": cmd_close}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
