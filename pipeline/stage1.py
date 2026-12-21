#!/usr/bin/env python3
"""Stage 1 - potential and equilibrium validation.

    python3 pipeline/stage1.py verify                   # force/potential/engine tests -> stage1/verification.json
    python3 pipeline/stage1.py prepare-mc [options]     # MC equilibrium runs (task list + SLURM array)
    python3 pipeline/stage1.py prepare-timestep [opt]   # time-step scans (needs the MC states for the fluid)
    python3 pipeline/stage1.py status                   # completed / incomplete / failed / stale per task list
    python3 pipeline/stage1.py extend-mc [--dry-run]    # extend MC runs with < 200 effective samples, finite-size series
    python3 pipeline/stage1.py run-local CAMPAIGN       # run a task list on this machine (pilots)
    python3 pipeline/stage1.py collect                  # analysis -> stage1/summary.json, figures, report.md
    python3 pipeline/stage1.py gate [--write]           # approved/rejected model-state combinations

The model database (pipeline/models/database.json) is produced by
pipeline/generate_models.py and is the single source of parameters.

Validation (revised 2026-12-20; stage1.py gate, patchy/gate1.py, the report
validation_report.md lists every criterion and every change):
* potential design: K/K_design - 1 extrapolated to zero density per model and
  the barrier matching within each family at each density, both shown by
  equivalence (90 % CI inside the margin), not by a non-significant test;
* dilute gas, per state point: K_app/K - 1 and Z/Z_ideal - 1 within +-5 %
  (90 % CI), compared with the second-virial theory of the associating gas
  (patchy/virial.py, models/virial_mixture.json); rho* = 0.005 reference,
  0.01 primary candidate, 0.02 sensitivity, 0.05 excluded;
* convergence: >= 200 effective samples per replica (extend-mc extends the
  runs below it), equilibration, replica consistency, stable errors;
* homogeneity, finite size (D2_dW7, D3_dW7, D4_dW7), the time step (the
  largest common dt passing patchy/numerics.py, unchanged criteria).
The original single criterion (CRITERIA, evaluate_gate) is still evaluated
and reported as superseded.
"""

from __future__ import annotations

import argparse
import glob
import json
import math
import os
import shutil
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from patchy import io, workflow as wf, equilibrium as eq, numerics, theory, figures, gate1, report1  # noqa: E402

STAGE = "stage1"
PRIORITY = [2, 3, 4]
BARRIERS = [6.5, 7.0, 8.0, 9.0]
DENSITIES = [0.005, 0.01, 0.02, 0.05]
DTS = [5e-5, 1e-4, 2e-4, 3e-4, 5e-4]
GATE_PATH = os.path.join(HERE, "gates", "stage1.json")
VIRIAL_PATH = os.path.join(HERE, "models", "virial_mixture.json")
CRITERIA = {"k_tol": 0.05, "min_neff": 200, "trimer_max": 1e-3, "homogeneity_factor": 2.0}


def sdir(*p):
    return os.path.join(wf.ROOT, STAGE, *p)


def select_models(db, families, barriers):
    return [m for m in db["models"]
            if int(round(m["family_D"])) in families and m["dW_target"] in barriers and m["checks"]["valid"]]


def cmd_verify(a):
    """Run the local test suites and store the outcome (the force validation of Stage 1)."""
    out = {"time": time.strftime("%Y-%m-%dT%H:%M:%S"), "git_commit": wf.git_commit(), "suites": {}}
    for name, cmd in [("cargo_rattle", ["cargo", "test", "--release", "--lib", "rattle"]),
                      ("pytest", [sys.executable, "-m", "pytest", "-q", os.path.join(HERE, "tests")])]:
        t0 = time.time()
        p = subprocess.run(cmd, cwd=io.REPO, capture_output=True, text=True)
        tail = (p.stdout + p.stderr).strip().splitlines()[-25:]
        out["suites"][name] = {"command": " ".join(cmd), "returncode": p.returncode, "seconds": time.time() - t0,
                               "tail": tail}
        print(f"{name}: {'PASSED' if p.returncode == 0 else 'FAILED'} ({time.time() - t0:.0f} s)")
    os.makedirs(sdir(), exist_ok=True)
    with open(sdir("verification.json"), "w") as f:
        json.dump(out, f, indent=1)
    return 0 if all(s["returncode"] == 0 for s in out["suites"].values()) else 1


def cmd_prepare_mc(a):
    db = io.load_db()
    models = select_models(db, a.families, a.barriers)
    tasks = []
    sizes = [(n, rho) for rho in a.densities for n in a.N]
    if a.finite_size:
        # finite-size series on the D3 reference barrier (and any family asked)
        for rho in a.densities:
            for n in a.finite_size:
                sizes.append(("fs", n, rho))
    for m in models:
        for item in sizes:
            fs = item[0] == "fs"
            n, rho = (item[1], item[2]) if fs else item
            if fs and not (int(round(m["family_D"])) in a.fs_families and m["dW_target"] == 7.0):
                continue
            if n < wf.min_n(rho):
                print(f"skip {m['id']} rho {rho} N {n}: box too small")
                continue
            for rep in range(a.replicas):
                cfg = wf.mc_config(m, rho, n, rep, a.equilibration, a.production)
                d = sdir("mc", cfg["id"])
                if extended_input(d, cfg):
                    continue  # its production was extended (extend-mc): it belongs to that campaign now
                wf.write_run(d, cfg, provenance={"stage": STAGE, "campaign": a.campaign})
                # 1000 moves per cycle at N=1000 ~ 0.7-1.3 ms on a laptop core
                hours = (a.equilibration + a.production) * n * 1.5e-6 * (1 + 10 * rho) / 3600
                tasks.append({"kind": "mc", "dir": d, "input": "config.json", "hours": hours})
    p = wf.write_tasks(STAGE, a.campaign, tasks)
    sb = wf.render_sbatch(p, "stage1.py", cores_per_element=a.cores, partition=a.partition, account=a.account, mem=a.mem_per_cpu)
    print(f"{len(tasks)} MC tasks -> {p}\nsubmit: sbatch {sb}")
    return 0


def extended_input(d, cfg):
    """True when the run in d is cfg with a longer production (extend-mc)."""
    p = os.path.join(d, "config.json")
    if not os.path.exists(p):
        return False
    old = io.read_json(p)
    if old == cfg or not old.get("mc") or not cfg.get("mc"):
        return False
    same = json.loads(json.dumps(old))
    same["mc"]["production_cycles"] = cfg["mc"]["production_cycles"]
    return same == cfg and old["mc"]["production_cycles"] > cfg["mc"]["production_cycles"]


# Extension of undersampled MC runs (criteria revision 2026-12-20, see the report)
EXTEND = {"target_neff": 200, "safety": 1.3, "min_factor": 1.25, "max_factor": 30.0,
          # pooled standard error of K_app/K_design per state: ~90 % power to show equivalence of
          # two barriers within the 3 % margin (0.03 / ((1.7 + 1.28) sqrt 2) = 0.007 gives 80 %) and
          # ~50 % to show K_app/K - 1 = +0.04 (second virial, rho* = 0.01) below 5 %; about 85
          # core-hours for the whole extension at the first campaign's errors
          "target_se": 0.005, "max_replicas": 24,
          "densities": [0.005, 0.01, 0.02], "fs_models": ["D2_dW7", "D4_dW7"], "fs_sizes": [512, 2000],
          "replicas": 4, "equilibration": 20000}


def run_convergence(d):
    """Convergence record of a finished MC run: n_eff (the smaller of the
    autocorrelation and blocking estimates), the relative block error of
    K_comb, the blocking plateau, the first-vs-second-half z and the
    error-estimate ratio (patchy/equilibrium.py)."""
    comp = eq.composition(d)
    if "error" in comp:
        return None
    p = comp["by_cutoff"][0]
    return {"neff": min(p["n_eff"], p["n_eff_block"]),
            "rel_sem": p["K_comb_sem"] / p["K_comb"] if p["K_comb"] > 0 else float("nan"),
            "K_rel": p["K_comb"], "plateau": bool(p["plateau"]), "equil_z": p["equil_z"], "sem_ratio": p["sem_ratio"]}


def diagnostic_flags(c):
    """The convergence checks other than n_eff that a run fails (gate1.CONVERGENCE)."""
    out = []
    if not c["plateau"]:
        out.append("no blocking plateau")
    if c["equil_z"] == c["equil_z"] and abs(c["equil_z"]) > gate1.CONVERGENCE["equil_z"]:
        out.append(f"halves differ (z = {c['equil_z']:+.1f})")
    r = c["sem_ratio"]
    if r == r and not 1 / gate1.CONVERGENCE["sem_ratio"] <= r <= gate1.CONVERGENCE["sem_ratio"]:
        out.append(f"error estimates disagree ({r:.2f})")
    return out


def seconds_per_cycle(d, cfg):
    """Measured wall time per MC cycle of a run (status.json), else the estimate."""
    st = io.status(d)
    if st.get("cycle") and st.get("wall_seconds"):
        return st["wall_seconds"] / st["cycle"]
    return cfg["n"] * 1.5e-6 * (1 + 10 * cfg["density"])


def _near(x, xs):
    return any(abs(x - y) < 1e-12 for y in xs)


def _extend_run(d, cfg, prod, new, neff, campaign, target, reason="effective sample size below target"):
    """Raise the production of a finished run in place (the chain continues
    from its checkpoint); record it in provenance.json, keep the previous
    mc_results.json, mark the run incomplete so that run_task.sh continues it."""
    p = os.path.join(d, "config.json")
    prov_p = os.path.join(d, "provenance.json")
    prov = io.read_json(prov_p) if os.path.exists(prov_p) else {}
    k = len(prov.get("extensions", []))
    if os.path.exists(os.path.join(d, "mc_results.json")):
        shutil.copy(os.path.join(d, "mc_results.json"), os.path.join(d, f"mc_results.before_extension{k + 1}.json"))
    prov.setdefault("extensions", []).append({
        "time": time.strftime("%Y-%m-%dT%H:%M:%S"), "git_commit": wf.git_commit(), "campaign": campaign,
        "from_production_cycles": prod, "to_production_cycles": new, "n_eff": neff, "target_neff": target,
        "reason": reason})
    cfg["mc"]["production_cycles"] = new
    with open(p, "w") as fh:
        json.dump(cfg, fh, indent=1)
    with open(prov_p, "w") as fh:
        json.dump(prov, fh, indent=1)
    stv = io.status(d)
    stv.update({"state": "incomplete", "message": f"production extended from {prod} to {new} cycles"})
    with open(os.path.join(d, "status.json"), "w") as fh:
        json.dump(stv, fh)


def matching_targets(val, power_z=0.84, dof=15):
    """Per-state standard errors that give a barrier pair not yet shown
    equivalent (the last evaluation, validation.json) ~80 % power to be shown
    equivalent within the unchanged margin, if the true difference equals the
    observed one: |d| + (t_0.95 + z_0.80) se_pair <= margin, with se_pair =
    sqrt(2) se per state. Pairs whose observed difference is not inside the
    margin get no target (more replicas cannot be planned to pass them). The
    margin and the test are those of the gate; only the number of replicas is
    planned from them."""
    margin = gate1.MARGINS["match"]
    out = {}
    for key, m in (val.get("matching") or {}).items():
        for p in m.get("pairs", []):
            if p.get("verdict") == "equivalent" or not math.isfinite(p.get("est", math.nan)):
                continue
            room = margin - abs(p["est"])
            if room <= 0:
                continue
            se = room / (gate1.t_quantile(0.95, dof) + power_z) / math.sqrt(2)
            for mid in (p["a"], p["b"]):
                k = (mid, m["rho"])
                out[k] = min(out.get(k, math.inf), se)
    return out


def cmd_extend_mc(a):
    """One round of the MC extension at the densities given (default 0.005,
    0.01, 0.02; 0.05 is excluded from Stages 2 and 3):

    1. convergence: every finished run with fewer than target_neff effective
       samples is extended (production x safety x target / n_eff, within
       [min_factor, max_factor], rounded up to 10^4 cycles; the chain continues
       from its checkpoint, bit-identical to a longer run);
    2. precision: a state whose replicas are all converged and whose pooled
       block error of K_app/K_design is above target_se (or above the error
       that gives an inconclusive barrier pair of the last evaluation ~80 %
       power within the unchanged margin, matching_targets) gets more
       replicas (new seeds, the production of its longest replica), up to
       max_replicas;
    3. finite size: the series of the representative models (fs_models x
       fs_sizes x the densities), 4 replicas with the production of their
       N = 1000 replicas, then steps 1-2 like every state.

    States with unfinished runs are left alone until they finish. Writes the
    task list and the SLURM array of --campaign; prints the .sbatch path, or
    nothing (exit 1) when nothing needs to run. --dry-run: the plan only."""
    db = io.load_db()
    E = dict(EXTEND)
    E.update({k: v for k, v in [("target_neff", a.target), ("max_factor", a.max_factor), ("target_se", a.target_se),
                                ("max_replicas", a.max_replicas), ("densities", a.densities),
                                ("fs_models", a.fs_models), ("fs_sizes", a.fs_sizes)] if v is not None})
    tasks, plan = [], []
    vp = sdir("validation.json")
    val = io.read_json(vp) if os.path.exists(vp) else {}
    inflate = val.get("replica_calibration", {}).get("block_error_inflation", 1.0)
    match_se = matching_targets(val)
    states = {}  # (model, rho, N) -> list of replica records
    planned = {}  # (model, rho, N) -> the longest production after this round
    for d in sorted(glob.glob(sdir("mc", "*"))):
        p = os.path.join(d, "config.json")
        if not os.path.exists(p):
            continue
        cfg = io.read_json(p)
        if not _near(cfg["density"], E["densities"]):
            continue
        st = io.status(d)
        r = {"dir": d, "cfg": cfg, "prod": cfg["mc"]["production_cycles"], "state": st.get("state", "missing"),
             "spc": seconds_per_cycle(d, cfg)}
        if r["state"] == "completed":
            c = run_convergence(d)
            r.update(c or {"neff": None, "rel_sem": None})
            r["flags"] = diagnostic_flags(c) if c else []
        states.setdefault((cfg["model_id"], cfg["density"], cfg["n"]), []).append(r)

    def add_task(d, cycles, spc, what, neff, p0, p1):
        tasks.append({"kind": "mc", "dir": d, "input": "config.json", "hours": max(cycles, 0) * spc * 1.3 / 3600})
        plan.append((os.path.basename(d), what, neff, p0, p1))

    for (mid, rho, n), reps in sorted(states.items()):
        unfinished = [r for r in reps if r["state"] != "completed"]
        planned[(mid, rho, n)] = max(r["prod"] for r in reps)
        if unfinished:
            for r in unfinished:
                c = r["cfg"]
                left = c["mc"]["equilibration_cycles"] + r["prod"] - io.status(r["dir"]).get("cycle", 0)
                add_task(r["dir"], left, r["spc"], "unfinished: continue", None, r["prod"], r["prod"])
            continue
        # 1. per-replica convergence: n_eff below target -> extend to it; the
        # other diagnostics failed (plateau, halves, error estimates) -> double
        after = []
        short = False
        for r in reps:
            neff = r["neff"]
            if neff is None:
                plan.append((os.path.basename(r["dir"]), "no samples", neff, r["prod"], r["prod"]))
                after.append((r, r["prod"], neff))
                continue
            if neff >= E["target_neff"] and not r["flags"]:
                plan.append((os.path.basename(r["dir"]), "converged", neff, r["prod"], r["prod"]))
                after.append((r, r["prod"], neff))
                continue
            if not os.path.exists(os.path.join(r["dir"], "mc_checkpoint.json")):
                plan.append((os.path.basename(r["dir"]), "NO CHECKPOINT: cannot extend", neff, r["prod"], r["prod"]))
                after.append((r, r["prod"], neff))
                continue
            if neff < E["target_neff"]:
                short = True
                f = min(E["max_factor"], max(E["min_factor"], E["safety"] * E["target_neff"] / max(neff, 1.0)))
                why, reason = "extend (n_eff)", "effective sample size below target"
            else:
                f = 2.0
                why, reason = "extend (" + "; ".join(r["flags"]) + ")", "; ".join(r["flags"])
            new = int(math.ceil(r["prod"] * f / 1e4) * 1e4)
            if not a.dry_run:
                _extend_run(r["dir"], r["cfg"], r["prod"], new, neff, a.campaign, E["target_neff"], reason)
            add_task(r["dir"], new - r["prod"], r["spc"], why, neff, r["prod"], new)
            after.append((r, new, neff * new / r["prod"]))
            planned[(mid, rho, n)] = max(planned[(mid, rho, n)], new)
        # 2. pooled precision, once every replica has enough effective samples
        # (the error of an undersampled run is itself unreliable): the larger
        # of the block-error and the replica-scatter estimates, the block
        # errors scaled by the calibration of the last evaluation
        R = len(reps)
        if short:
            continue
        terms = [r["rel_sem"] ** 2 for r in reps if r.get("rel_sem") is not None and math.isfinite(r["rel_sem"])]
        if len(terms) < R:
            continue
        se_pred = inflate * math.sqrt(sum(terms)) / R
        ys = [r["K_rel"] for r in reps]
        if R > 2:
            mean = sum(ys) / R
            se_pred = max(se_pred, math.sqrt(sum((x - mean) ** 2 for x in ys) / (R - 1) / R) / mean)
        target = E["target_se"]
        why = f"se {se_pred:.4f}"
        if n == gate1.N_REF and match_se.get((mid, rho), math.inf) < target:
            target = match_se[(mid, rho)]
            why += f", barrier matching: se {target:.4f}"
        if se_pred <= target or R >= E["max_replicas"]:
            continue
        R_new = min(E["max_replicas"], int(math.ceil(R * (se_pred / target) ** 2)))
        prod = max(r["prod"] for r in reps)
        m = io.model(db, mid)
        spc = min(r["spc"] for r in reps)
        for rep in range(R, R_new):
            cfg = wf.mc_config(m, rho, n, rep, E["equilibration"], prod)
            d = sdir("mc", cfg["id"])
            if not a.dry_run:
                wf.write_run(d, cfg, provenance={"stage": STAGE, "campaign": a.campaign, "purpose":
                                                 f"precision: pooled error {se_pred:.4f} > {target:.4f}"})
            add_task(d, E["equilibration"] + prod, spc, f"new replica ({why})", None, 0, prod)

    # finite-size series that do not exist yet, with the production planned
    # for their N = 1000 replicas (the next round treats them like every state)
    for mid in E["fs_models"]:
        m = io.model(db, mid)
        for rho in E["densities"]:
            ref = states.get((mid, rho, 1000), [])
            for n in E["fs_sizes"]:
                if n < wf.min_n(rho) or (mid, rho, n) in states:
                    continue
                prod = planned.get((mid, rho, 1000)) or max([r["prod"] for r in ref] or [200000])
                spc = (min(r["spc"] for r in ref) if ref else 1.5e-6 * 1000 * (1 + 10 * rho)) * n / 1000
                for rep in range(E["replicas"]):
                    cfg = wf.mc_config(m, rho, n, rep, E["equilibration"], prod)
                    d = sdir("mc", cfg["id"])
                    if not a.dry_run:
                        wf.write_run(d, cfg, provenance={"stage": STAGE, "campaign": a.campaign,
                                                         "purpose": "finite-size validation"})
                    add_task(d, E["equilibration"] + prod, spc, "new finite-size run", None, 0, prod)

    counts = {}
    for row in plan:
        key = row[1].split(" (")[0]
        counts[key] = counts.get(key, 0) + 1
    for name, what, neff, p0, p1 in plan:
        if what != "converged" or a.verbose:
            ne = f"{neff:7.0f}" if neff is not None else "      -"
            print(f"  {name:42s} {what:28s} n_eff {ne}  production {p0} -> {p1}", file=sys.stderr)
    print(f"{a.campaign}: " + ", ".join(f"{k} {v}" for k, v in sorted(counts.items())), file=sys.stderr)
    if not tasks:
        return 1
    total = sum(t["hours"] for t in tasks)
    if a.dry_run:
        print(f"dry run: {len(tasks)} tasks, longest {max(t['hours'] for t in tasks):.1f} h, total {total:.0f} "
              "core-hours (estimate; nothing written)", file=sys.stderr)
        return 0
    p = wf.write_tasks(STAGE, a.campaign, tasks)
    sb = wf.render_sbatch(p, "stage1.py", cores_per_element=a.cores, partition=a.partition, account=a.account,
                          mem=a.mem_per_cpu)
    print(f"{len(tasks)} MC tasks ({total:.0f} core-hours) -> {p}", file=sys.stderr)
    print(sb)
    return 0


def fluid_step_seconds(rho, n):
    """Seconds per MD step of the fluid (N monomers at rho*), measured with
    patchy_md on one core (N = 1000: 3.6e-5 s at rho* = 0.01, 7.8e-5 s at
    0.05), times 1.3 for a node shared by many runs (DelftBlue Stage 1:
    scans with a rho* = 0.05 fluid ran past 4.9 h, against 1.9 h estimated
    with the old 4e-5 s per step)."""
    return 1.3 * (2.5e-5 + 1.06e-3 * rho) * n / 1000


def timestep_hours(tasks):
    """The time limit of a time-step array. A scan resumes after its last
    finished sub-run (patchy_md keeps them in timestep_results.partial.jsonl),
    so the limit need not cover the whole scan; 1.5x the estimate lets most
    scans finish in one job."""
    longest = max(t["hours"] for t in tasks)
    return min(float(wf.CLUSTER.get("max_hours", 120)), max(1.0, 1.5 * longest + 0.5))


def cmd_rerun(a):
    """An array of only the unfinished runs of a campaign (incomplete, stale,
    pending; failed ones are listed apart and not rerun): prints the .sbatch
    path, or nothing (exit 1) when there is nothing to rerun."""
    rr, nr, ff, nf, _ = wf.resubmit_list(sdir("tasks", a.campaign + ".tsv"))
    if nf:
        print(f"{nf} failed runs listed in {ff}: inspect before rerunning", file=sys.stderr)
    if not nr:
        return 1
    hours = timestep_hours(wf.read_tasks(rr)) if a.campaign.startswith("timestep") else None
    sb = wf.render_sbatch(rr, "stage1.py", cores_per_element=a.cores, partition=a.partition, account=a.account,
                          mem=a.mem_per_cpu, hours=hours)
    print(f"{nr} {a.campaign} runs to rerun", file=sys.stderr)
    print(sb)
    return 0


def cmd_prepare_timestep(a):
    db = io.load_db()
    models = select_models(db, a.families, a.barriers)
    tasks = []
    for m in models:
        # the fluid: an equilibrated MC state of this model at N = a.n
        # (replica 0): --fluid-rho if given, else the densest state that the
        # collected Stage-1 summary marks homogeneous (a condensing state is
        # not the fluid the production runs simulate), else the densest one
        fluid, fluid_rho = None, None
        homogeneous = {}
        sp = sdir("summary.json")
        if os.path.exists(sp):
            for e in io.read_json(sp).get("equilibrium", []):
                key = (e["model"], e["rho"], e["N"])
                homogeneous[key] = homogeneous.get(key, True) and bool(e.get("homogeneous", False))
        rhos = [a.fluid_rho] if a.fluid_rho else sorted(a.densities, reverse=True)
        candidates = []
        for rho in rhos:
            cand = sdir("mc", wf.mc_id(m["id"], rho, a.n, 0), "state.json")
            if os.path.exists(cand):
                candidates.append((rho, cand))
        for rho, cand in candidates:
            if a.fluid_rho or homogeneous.get((m["id"], rho, a.n), False):
                fluid, fluid_rho = cand, rho
                break
        if fluid is None and candidates:
            fluid_rho, fluid = candidates[0]
            print(f"{m['id']}: no MC state is known to be homogeneous; using rho = {candidates[0][0]} "
                  "(run stage1.py collect first or pass --fluid-rho)")
        scen = ["monomer", "dimer", "monomer_monomer", "monomer_dimer", "dimer_dimer"]
        if fluid:
            scen.append("fluid")
        else:
            print(f"{m['id']}: no MC state yet: the fluid scenario is left out (run prepare-mc first)")
        d = sdir("timestep", m["id"])
        os.makedirs(d, exist_ok=True)
        scan = {"model": io.model_params(m), "model_id": m["id"], "dts": a.dts, "scenarios": scen,
                "replicas": a.replicas, "duration": a.duration, "fluid_duration": a.fluid_duration,
                "fluid_state": os.path.relpath(fluid, d) if fluid else None, "temperature": 1.0,
                "seed": io.seed_of(m["id"], "timestep"), "surfaces": [0.70, m["rt"], 1.30], "samples": 400}
        wf.write_run(d, scan, name="scan.json", provenance={"stage": STAGE, "campaign": a.campaign})
        seconds = sum(a.duration / dt for dt in a.dts) * len(scen[:5]) * a.replicas * 3e-6
        if fluid:
            seconds += sum(a.fluid_duration / dt for dt in a.dts) * min(a.replicas, 4) * fluid_step_seconds(fluid_rho, a.n)
        tasks.append({"kind": "timestep", "dir": d, "input": "scan.json", "hours": seconds / 3600})
    p = wf.write_tasks(STAGE, a.campaign, tasks)
    sb = wf.render_sbatch(p, "stage1.py", cores_per_element=a.cores, partition=a.partition, account=a.account,
                          mem=a.mem_per_cpu, hours=timestep_hours(tasks))
    print(f"{len(tasks)} time-step scans -> {p}\nsubmit: sbatch {sb}")
    return 0


def cmd_status(a):
    for p in sorted(glob.glob(sdir("tasks", "*.tsv"))):
        if p.endswith(("_rerun.tsv", "_failed.tsv")):
            continue
        wf.print_status(p)
        if a.resubmit:
            rr, nr, ff, nf, _ = wf.resubmit_list(p)
            if nr:
                sb = wf.render_sbatch(rr, "stage1.py", cores_per_element=a.cores, partition=a.partition,
                                      account=a.account, mem=a.mem_per_cpu)
                print(f"  rerun {nr}: sbatch {sb}")
            if nf:
                print(f"  {nf} failed runs listed in {ff}: inspect before rerunning")
    return 0


def cmd_run_local(a):
    p = sdir("tasks", a.campaign + ".tsv")
    codes = wf.run_local(p, a.jobs)
    print(f"exit codes: {sorted(set(codes))}")
    wf.print_status(p)
    return 0


def collect_equilibrium(db):
    rows = []
    for d in sorted(glob.glob(sdir("mc", "*"))):
        st = io.status(d)
        if st.get("state") != "completed":
            continue
        cfg = io.read_json(os.path.join(d, "config.json"))
        m = io.model(db, cfg["model_id"])
        comp = eq.composition(d, m)
        if "error" in comp:
            continue
        struct = eq.structure(d)
        hom = eq.homogeneity(struct, comp)
        p = comp["by_cutoff"][0]
        ideal = theory.composition(m["K"], cfg["density"])
        fin = theory.composition_finite_n(m["K"], cfg["n"], cfg["n"] / cfg["density"])
        rows.append({
            "run": os.path.basename(d), "model": m["id"], "D": m["family_D"], "dW": m["dW_target"],
            "rho": cfg["density"], "N": cfg["n"], "source": "mc",
            "f_units": p["f_units"], "f_units_ci": 2 * 2 * p["N_D_sem"] / cfg["n"],
            "f_units_ideal": ideal["f_units_in_dimers"], "f_units_ideal_finiteN": fin["f_units_in_dimers"],
            "x_D": p["x_D"], "x_D_ideal": ideal["x_dimer_particles"],
            "K_comb": p["K_comb"], "K_comb_sem": p["K_comb_sem"], "K_naive": p["K_naive"], "K_db": m["K"],
            "K_rel_dev": p["K_comb"] / m["K"] - 1, "n_eff": p["n_eff"], "plateau": p["plateau"],
            "n_eff_block": p["n_eff_block"], "equil_z": p["equil_z"], "sem_ratio": p["sem_ratio"],
            "K_first": p["K_first"], "K_second": p["K_second"], "samples": comp["samples"],
            "production_cycles": cfg["mc"]["production_cycles"],
            "K_by_cutoff": [{"cutoff": c["cutoff"], "K_comb": c["K_comb"], "K_pmf": c.get("K_pmf"),
                             "rel": c.get("K_rel_dev")} for c in comp["by_cutoff"]],
            "trimer_upper95_per_unit": comp["trimer_upper95_per_unit"],
            "frames_with_trimer": comp["frames_with_trimer_or_larger"],
            "multi_bonded_mean": comp["multi_bonded_mean"], "clusters_mean": comp["clusters_mean"],
            "S_kmin": hom["S_kmin"], "S_ideal": hom["S_ideal"], "dispersion": hom["dispersion_index"],
            "homogeneous": hom["homogeneous"],
            "E_pot_per_unit": None,
        })
        x, cols = io.series(d, "mc_samples")
        if x is not None and len(x):
            rows[-1]["E_pot_per_unit"] = float(x[:, cols.index("E_pot")].mean() / cfg["n"])
            rows[-1]["P"] = float(x[:, cols.index("P")].mean())
            rows[-1]["P_ideal_mixture"] = ideal["n_particles"]
    return rows


def collect_timestep():
    out = []
    for p in sorted(glob.glob(sdir("timestep", "*", "timestep_results.json"))):
        out.append(numerics.analyse(io.read_json(p)))
    return out


def cmd_collect(a):
    db = io.load_db()
    eqr = collect_equilibrium(db)
    ts = collect_timestep()
    ver = io.read_json(sdir("verification.json")) if os.path.exists(sdir("verification.json")) else None
    summary = {"time": time.strftime("%Y-%m-%dT%H:%M:%S"), "git_commit": wf.git_commit(),
               "equilibrium": eqr, "timestep": ts, "common_dt": numerics.common_dt(ts), "verification": ver}
    with open(sdir("summary.json"), "w") as f:
        json.dump(summary, f, indent=1, default=float)
    fig = sdir("figures")
    fams = sorted({int(round(m["family_D"])) for m in db["models"]})
    figures.fig1_pmf(db, os.path.join(io.PIPELINE, "models", "profiles"), fig, fams)
    figures.fig2_k_vs_barrier(db, fig)
    if eqr:
        agg = _aggregate_eq(eqr)
        figures.fig3_fd_vs_density(agg, db, fig, theory)
        figures.fig4_composition_vs_barrier(agg, fig)
    if ts:
        figures.fig_timestep(ts, fig)
    write_report(summary, db)
    print(f"summary -> {sdir('summary.json')}; figures -> {fig}; report -> {sdir('report.md')}")
    return 0


def _aggregate_eq(rows):
    """Average the MC replicas of one (model, rho, N)."""
    from patchy.stats import replica_ci
    keyed = {}
    for r in rows:
        keyed.setdefault((r["model"], r["rho"], r["N"]), []).append(r)
    out = []
    for (mid, rho, n), rs in sorted(keyed.items()):
        ci = replica_ci([r["f_units"] for r in rs])
        width = ci["ci95"] if len(rs) > 1 else rs[0]["f_units_ci"]
        out.append({"model": mid, "D": rs[0]["D"], "dW": rs[0]["dW"], "rho": rho, "N": n, "replicas": len(rs),
                    "f_units": ci["mean"], "f_units_ci": width, "f_units_ideal": rs[0]["f_units_ideal"],
                    "K_comb": sum(r["K_comb"] for r in rs) / len(rs), "K_db": rs[0]["K_db"]})
    return out


def evaluate_gate(summary, db, crit):
    approved, rejected = [], []
    by = {}
    for r in summary["equilibrium"]:
        by.setdefault((r["model"], r["rho"]), []).append(r)
    for (mid, rho), rs in sorted(by.items()):
        reasons = []
        m = io.model(db, mid)
        if not m["checks"]["valid"]:
            reasons.append("model invalid")
        for r in rs:
            dev = abs(r["K_rel_dev"])
            sem_rel = r["K_comb_sem"] / r["K_db"] if r["K_comb_sem"] == r["K_comb_sem"] else 0
            if dev > max(crit["k_tol"], 3 * sem_rel):
                reasons.append(f"{r['run']}: K_comb deviates {r['K_rel_dev']:+.3f} (sem {sem_rel:.3f})")
            if not r["plateau"] or r["n_eff"] < crit["min_neff"]:
                reasons.append(f"{r['run']}: MC not converged (plateau {r['plateau']}, n_eff {r['n_eff']:.0f})")
            if r["trimer_upper95_per_unit"] > crit["trimer_max"]:
                reasons.append(f"{r['run']}: trimer bound {r['trimer_upper95_per_unit']:.2e}")
            if r["multi_bonded_mean"] > crit["trimer_max"] * r["N"]:
                reasons.append(f"{r['run']}: multi-bonded units {r['multi_bonded_mean']:.3f}")
            f = crit["homogeneity_factor"]
            if r["S_kmin"] > f * r["S_ideal"] or r["dispersion"] > f * r["S_ideal"]:
                reasons.append(f"{r['run']}: inhomogeneous (S(kmin) {r['S_kmin']:.2f}, dispersion {r['dispersion']:.2f})")
        entry = {"model": mid, "rho": rho, "D": m["family_D"], "dW": m["dW_target"], "N": sorted({r["N"] for r in rs}),
                 "runs": [r["run"] for r in rs], "K_rel_dev": [r["K_rel_dev"] for r in rs]}
        if reasons:
            entry["reasons"] = reasons
            rejected.append(entry)
        else:
            approved.append(entry)
    cdt = summary["common_dt"]
    ok_models = {e["model"] for e in approved}
    ts_models = {a["model_id"] for a in summary["timestep"]}
    missing_ts = sorted(ok_models - ts_models)
    return {"approved": approved, "rejected": rejected, "dt": cdt.get("dt"), "dt_detail": cdt,
            "models_without_timestep_scan": missing_ts}


def legacy_gate(summary, db):
    """The original single criterion (superseded 2026-12-20), kept for comparison."""
    return evaluate_gate(summary, db, dict(CRITERIA))


def stage2_states(v):
    """The (model, rho, N) combinations the revised gate approves for Stage 2:
    every barrier of a family at its recommended production density and
    size, and at rho* = 0.02 as the finite-density sensitivity study when
    that state point passes every check but the dilute gas."""
    out = []
    for fam, r in v["recommendation"].items():
        if r["density"] is None:
            continue
        D = int(fam[1:])
        for b in gate1.BARRIERS:
            mid = f"D{D}_dW{b:g}"
            out.append({"model": mid, "rho": r["density"], "N": r["N"], "role": "production",
                        "size_validated": r["size_validated"]})
            for rho in r["sensitivity_densities"]:
                out.append({"model": mid, "rho": rho, "N": gate1.N_REF, "role": "finite-density sensitivity",
                            "size_validated": False})
    return out


def cmd_gate(a):
    """Evaluate the revised two-part Stage-1 validation (patchy/gate1.py) and
    the superseded criterion; write validation.json, equilibrium_reference.json
    and validation_report.md under the runs; --write: the gate file."""
    db = io.load_db()
    # --from-results: the committed copy (pipeline/results/stage1) instead of the runs
    base = (lambda *p: os.path.join(io.PIPELINE, "results", STAGE, *p)) if a.from_results else sdir
    summary = io.read_json(base("summary.json"))
    coeffs = io.read_json(VIRIAL_PATH)["models"]
    ver_ok = bool(summary.get("verification") and all(
        s["returncode"] == 0 for s in summary["verification"]["suites"].values()))
    models = {m["id"]: m for m in db["models"]}
    v = gate1.evaluate(summary["equilibrium"], models, coeffs, summary.get("common_dt"), ver_ok,
                       policy=a.density_policy, density=a.production_density, inflation=gate1.FIXED_INFLATION)
    # the same data with the inflation recomputed (the procedure before the freeze): sensitivity only
    vr = gate1.evaluate(summary["equilibrium"], models, coeffs, summary.get("common_dt"), ver_ok,
                        policy=a.density_policy, density=a.production_density, inflation=None)
    v["inflation_sensitivity"] = gate1.inflation_sensitivity(v, vr)
    legacy = legacy_gate(summary, db)
    stamp = {"time": time.strftime("%Y-%m-%dT%H:%M:%S"), "git_commit": wf.git_commit(),
             "summary": os.path.relpath(base("summary.json"), io.REPO), "virial": os.path.relpath(VIRIAL_PATH, io.REPO)}
    with open(base("validation.json"), "w") as f:
        json.dump(dict(v, **stamp), f, indent=1, default=float)
    with open(base("equilibrium_reference.json"), "w") as f:
        json.dump(dict(stamp, note="measured K_app(rho) = rho_D/rho_M^2 (N = 1000, pooled replicas): the "
                       "equilibrium reference of the Stage-2 MD validation", models=v["equilibrium_reference"]),
                  f, indent=1, default=float)
    with open(base("validation_report.md"), "w") as f:
        f.write(report1.markdown(v, legacy, summary))
    # the console summary (stage1_next.sh keeps it as gate_evaluation.txt)
    print("Stage 1 validation (revised criteria, patchy/gate1.py)")
    print("1. potential design: zero-density K/K_design - 1 (90 %% CI, margin +-%.0f %%)" % (100 * gate1.MARGINS["design"]))
    for m, d in v["design"].items():
        i = d.get("intercept")
        print(f"   {m:10s} " + (f"{i['est']:+.4f} [{i['ci90'][0]:+.4f}, {i['ci90'][1]:+.4f}]  {d['verdict']}" if i else d.get("error", "")))
    print("   barrier matching (all six pairs equivalent within +-%.0f %%):" % (100 * gate1.MARGINS["match"]))
    for k, mt in v["matching"].items():
        neq = sum(p["verdict"] == "equivalent" for p in mt.get("pairs", []))
        print(f"   {k:14s} pairs equivalent {neq}/{len(mt.get('pairs', []))}, chi2 p {mt.get('chi2_p', float('nan')):.2f}"
              f"  {'passed' if mt['passed'] else 'not shown'}")
    print("2. state points (design, matching, convergence, homogeneity, dilute gas +-%.0f %%):" % (100 * gate1.MARGINS["dilute"]))
    for sp in v["statepoints"]:
        print(f"   D{sp['D']} rho {sp['rho']:<6g} {sp['role']:27s} {sp['verdict']}"
              + (f"  (not shown: {', '.join(sp['blocking'])})" if sp["blocking"] and sp["verdict"] != "excluded" else ""))
    print("3. recommendation:")
    for fam, r in v["recommendation"].items():
        print(f"   {fam}: rho* {r['density']}, N {r['N']} ({r['note']}); sensitivity: "
              f"{', '.join(map(str, r['sensitivity_densities'])) or '-'}")
    print(f"   (density policy: {a.density_policy}" + (f", rho* = {a.production_density}" if a.density_policy == "common" else "") + ")")
    cal, sens = v["replica_calibration"], v["inflation_sensitivity"]
    print(f"block-error inflation: fixed {cal['block_error_inflation']:.4f} (frozen 2026-12-21); recomputed from "
          f"these data {cal['recomputed_inflation']:.4f} (variance ratio {cal.get('variance_ratio', float('nan')):.3f})")
    print("   sensitivity (recomputed instead of fixed): replica tests changed: "
          + (", ".join(sens["replica_verdicts_changed"]) or "none") + "; state points changed: "
          + (", ".join(f"D{x['D']} rho {x['rho']:g} ({x['fixed']} -> {x['recomputed']})"
                       for x in sens["statepoints_changed"]) or "none")
          + f"; ready: {sens['ready_fixed']} -> {sens['ready_recomputed']}")
    print(f"time step: {v['dt']}; verification passed: {ver_ok}")
    print(f"superseded single criterion: approved {len(legacy['approved'])}, rejected {len(legacy['rejected'])}")
    print(f"ready for Stage 2: {v['ready_for_stage2']}")
    print(f"report -> {base('validation_report.md')}")
    if a.write:
        g = {"criteria_version": gate1.METHODOLOGY, "density_policy": a.density_policy,
             "block_error_inflation": v["replica_calibration"]["block_error_inflation"],
             "inflation_sensitivity": {k: x for k, x in v["inflation_sensitivity"].items() if k != "replica_tests"},
             "production_density": a.production_density if a.density_policy == "common" else None,
             "margins": v["margins"],
             "convergence_criteria": v["convergence_criteria"], "homogeneity_criteria": v["homogeneity_criteria"],
             "timestep_criteria": numerics.CRITERIA, "dt": v["dt"], "dt_detail": summary.get("common_dt"),
             "verification_passed": ver_ok, "ready_for_stage2": v["ready_for_stage2"],
             "approved": stage2_states(v) if v["ready_for_stage2"] else [],
             "recommendation": v["recommendation"], "statepoints": v["statepoints"],
             "design": {m: {"verdict": d.get("verdict"), "intercept": d.get("intercept")} for m, d in v["design"].items()},
             "equilibrium_reference": os.path.relpath(base("equilibrium_reference.json"), io.REPO),
             "superseded": {"criteria": CRITERIA, "approved": len(legacy["approved"]), "rejected": len(legacy["rejected"])}}
        g.update(stamp)
        os.makedirs(os.path.dirname(GATE_PATH), exist_ok=True)
        with open(GATE_PATH, "w") as f:
            json.dump(g, f, indent=1, default=float)
        print(f"gate -> {GATE_PATH} (ready_for_stage2 = {g['ready_for_stage2']})")
    return 0


def write_report(summary, db):
    L = ["# Stage 1 validation report", "", f"Generated {summary['time']}, commit `{summary['git_commit']}`.", ""]
    v = summary.get("verification")
    L += ["## Force, potential and engine verification", ""]
    if v:
        for k, s in v["suites"].items():
            L.append(f"* `{s['command']}`: **{'passed' if s['returncode'] == 0 else 'FAILED'}** ({s['seconds']:.0f} s)")
    else:
        L.append("* not run yet (`stage1.py verify`)")
    L += ["", "## Constant-K families", "", "| model | K | K/K_target-1 | D_act | ΔW_assoc | ΔW_diss | r_t | ΔU_rxn | B2 |",
          "|---|---|---|---|---|---|---|---|---|"]
    for m in db["models"]:
        L.append(f"| {m['id']} | {m['K']:.6g} | {m['K'] / m['K_target'] - 1:.1e} | {m['D_act']:.4f} | "
                 f"{m['dW_assoc']:.3f} | {m['dW_diss']:.3f} | {m['rt']:.4f} | {m['thermo']['dU_rxn']:.3f} | "
                 f"{m['virial']['B2']:.3f} |")
    L += ["", "## Equilibrium (MC) versus ideal dilute-gas theory", ""]
    if summary["equilibrium"]:
        L += ["| run | f_units (MC) | f_units ideal (finite N) | K_comb/K - 1 | trimer bound/unit | S(kmin)/(1+f) | homogeneous |",
              "|---|---|---|---|---|---|---|"]
        for r in summary["equilibrium"]:
            L.append(f"| {r['run']} | {r['f_units']:.4f} ± {r['f_units_ci']:.4f} | {r['f_units_ideal_finiteN']:.4f} | "
                     f"{r['K_rel_dev']:+.4f} | {r['trimer_upper95_per_unit']:.1e} | {r['S_kmin'] / r['S_ideal']:.2f} | "
                     f"{r['homogeneous']} |")
    else:
        L.append("No completed MC runs.")
    L += ["", "## Time step", ""]
    for a in summary["timestep"]:
        L.append(f"* {a['model_id']}: largest passing Δt* = {a['largest_passing']}")
        for dt, row in a["per_dt"].items():
            if row["reasons"]:
                L.append(f"  * Δt* = {dt}: " + "; ".join(row["reasons"][:4]))
    L.append(f"* common time step: {summary['common_dt'].get('dt')}")
    L += ["", "Figures: `figures/` (PDF, PNG and the plotted data as CSV).", "",
          "The acceptance decisions (design and dilute-gas validation, convergence, finite size, the equilibrium "
          "reference K_app(rho) and the recommended production states) are in `validation_report.md`, written "
          "by `stage1.py gate`.", ""]
    with open(sdir("report.md"), "w") as f:
        f.write("\n".join(L))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    common = argparse.ArgumentParser(add_help=False)
    common.add_argument("--families", type=int, nargs="+", default=PRIORITY)
    common.add_argument("--barriers", type=float, nargs="+", default=BARRIERS)
    common.add_argument("--densities", type=float, nargs="+", default=DENSITIES)
    wf.add_cluster_args(common)
    sub.add_parser("verify")
    p = sub.add_parser("prepare-mc", parents=[common])
    p.add_argument("--N", type=int, nargs="+", default=[1000])
    p.add_argument("--replicas", type=int, default=4)
    p.add_argument("--equilibration", type=int, default=20000)
    p.add_argument("--production", type=int, default=200000)
    p.add_argument("--finite-size", type=int, nargs="*", default=[256, 512, 2000])
    p.add_argument("--fs-families", type=int, nargs="+", default=[3])
    p.add_argument("--campaign", default="mc")
    p = sub.add_parser("prepare-timestep", parents=[common])
    p.add_argument("--dts", type=float, nargs="+", default=DTS)
    p.add_argument("--replicas", type=int, default=8)
    p.add_argument("--duration", type=float, default=50.0)
    p.add_argument("--fluid-duration", type=float, default=1000.0,
                   help="per fluid replica; the slope noise falls as duration^-3/2 (200 tau did not decide 1e-4)")
    p.add_argument("--fluid-rho", type=float, default=None,
                   help="density of the MC state for the fluid scenario (default: densest homogeneous)")
    p.add_argument("--n", type=int, default=1000)
    p.add_argument("--campaign", default="timestep")
    p = sub.add_parser("status", parents=[common])
    p.add_argument("--resubmit", action="store_true")
    p = sub.add_parser("rerun", parents=[common])
    p.add_argument("campaign")
    p = sub.add_parser("extend-mc")
    wf.add_cluster_args(p)
    p.add_argument("--densities", type=float, nargs="+", default=None,
                   help=f"densities to extend ({' '.join(map(str, EXTEND['densities']))}; 0.05 is excluded)")
    p.add_argument("--campaign", default="mc2r1")
    p.add_argument("--target", type=int, default=None, help=f"effective samples per replica ({EXTEND['target_neff']})")
    p.add_argument("--max-factor", type=float, default=None, help=f"largest extension per round ({EXTEND['max_factor']})")
    p.add_argument("--target-se", type=float, default=None, help=f"pooled error of K_app/K per state ({EXTEND['target_se']})")
    p.add_argument("--max-replicas", type=int, default=None, help=f"replicas per state at most ({EXTEND['max_replicas']})")
    p.add_argument("--fs-models", nargs="*", default=None, help=f"finite-size series ({' '.join(EXTEND['fs_models'])})")
    p.add_argument("--fs-sizes", type=int, nargs="*", default=None, help=f"N of the series ({EXTEND['fs_sizes']})")
    p.add_argument("--dry-run", action="store_true")
    p.add_argument("--verbose", action="store_true")
    p = sub.add_parser("run-local")
    p.add_argument("campaign")
    p.add_argument("--jobs", type=int, default=None)
    sub.add_parser("collect")
    p = sub.add_parser("gate")
    p.add_argument("--write", action="store_true")
    p.add_argument("--density-policy", choices=gate1.DENSITY_POLICIES, default="common",
                   help="common (default): the production density --production-density for every family; "
                        "per-family: the densest accepted dilute state per family (0.01, else 0.005)")
    p.add_argument("--from-results", action="store_true",
                   help="evaluate the committed pipeline/results/stage1 (summary.json) and write the outputs there")
    p.add_argument("--production-density", type=float, default=gate1.PRODUCTION_DENSITY,
                   help=f"the common production density ({gate1.PRODUCTION_DENSITY})")
    a = ap.parse_args(argv)
    return {"verify": cmd_verify, "prepare-mc": cmd_prepare_mc, "prepare-timestep": cmd_prepare_timestep,
            "status": cmd_status, "rerun": cmd_rerun, "extend-mc": cmd_extend_mc, "run-local": cmd_run_local, "collect": cmd_collect, "gate": cmd_gate}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
