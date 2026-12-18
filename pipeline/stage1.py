#!/usr/bin/env python3
"""Stage 1 - potential and equilibrium validation.

    python3 pipeline/stage1.py verify                   # force/potential/engine tests -> stage1/verification.json
    python3 pipeline/stage1.py prepare-mc [options]     # MC equilibrium runs (task list + SLURM array)
    python3 pipeline/stage1.py prepare-timestep [opt]   # time-step scans (needs the MC states for the fluid)
    python3 pipeline/stage1.py status                   # completed / incomplete / failed / stale per task list
    python3 pipeline/stage1.py run-local CAMPAIGN       # run a task list on this machine (pilots)
    python3 pipeline/stage1.py collect                  # analysis -> stage1/summary.json, figures, report.md
    python3 pipeline/stage1.py gate [--write]           # approved/rejected model-state combinations

The model database (pipeline/models/database.json) is produced by
pipeline/generate_models.py and is the single source of parameters.

Gate criteria (all recorded in pipeline/gates/stage1.json):
* the model is valid in the database (K within 1e-6, PMF shape, alpha bounds);
* MC: K_comb at the r_t bond definition within `k_tol` (relative) of the
  database K, or within 3 standard errors; the blocking analysis reached a
  plateau; at least `min_neff` effective samples;
* trimers: 95 % upper bound on clusters > 2 per unit below `trimer_max`;
  no unit with two partners above the same bound;
* homogeneity: S(k_min) and the sub-cell dispersion index below twice the
  ideal-mixture value 1 + f_units;
* the time step: the largest common dt passing the scan criteria
  (patchy/numerics.py) for all approved models.
"""

from __future__ import annotations

import argparse
import glob
import json
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from patchy import io, workflow as wf, equilibrium as eq, numerics, theory, figures  # noqa: E402

STAGE = "stage1"
PRIORITY = [2, 3, 4]
BARRIERS = [6.5, 7.0, 8.0, 9.0]
DENSITIES = [0.005, 0.01, 0.02, 0.05]
DTS = [5e-5, 1e-4, 2e-4, 3e-4, 5e-4]
GATE_PATH = os.path.join(HERE, "gates", "stage1.json")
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
                wf.write_run(d, cfg, provenance={"stage": STAGE, "campaign": a.campaign})
                # 1000 moves per cycle at N=1000 ~ 0.7-1.3 ms on a laptop core
                hours = (a.equilibration + a.production) * n * 1.5e-6 * (1 + 10 * rho) / 3600
                tasks.append({"kind": "mc", "dir": d, "input": "config.json", "hours": hours})
    p = wf.write_tasks(STAGE, a.campaign, tasks)
    sb = wf.render_sbatch(p, "stage1.py", cores_per_element=a.cores, partition=a.partition, account=a.account, mem=a.mem_per_cpu)
    print(f"{len(tasks)} MC tasks -> {p}\nsubmit: sbatch {sb}")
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


def cmd_gate(a):
    db = io.load_db()
    summary = io.read_json(sdir("summary.json"))
    crit = dict(CRITERIA)
    g = evaluate_gate(summary, db, crit)
    g.update({"criteria": crit, "timestep_criteria": numerics.CRITERIA, "time": time.strftime("%Y-%m-%dT%H:%M:%S"),
              "git_commit": wf.git_commit(), "summary": os.path.relpath(sdir("summary.json"), io.REPO),
              "verification_passed": bool(summary.get("verification") and all(
                  s["returncode"] == 0 for s in summary["verification"]["suites"].values()))})
    print(f"approved {len(g['approved'])}, rejected {len(g['rejected'])}, common dt {g['dt']}")
    for e in g["rejected"]:
        print(f"  REJECT {e['model']} rho {e['rho']}: {e['reasons'][0]}" + (" ..." if len(e["reasons"]) > 1 else ""))
    if g["models_without_timestep_scan"]:
        print(f"  no time-step scan for: {', '.join(g['models_without_timestep_scan'])}")
    if not g["verification_passed"]:
        print("  the verification suites have not passed (run: stage1.py verify)")
    ready = g["dt"] is not None and g["verification_passed"] and not g["models_without_timestep_scan"]
    g["ready_for_stage2"] = bool(ready and g["approved"])
    if a.write:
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
    L += ["", "Figures: `figures/` (PDF, PNG and the plotted data as CSV).", ""]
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
    p = sub.add_parser("run-local")
    p.add_argument("campaign")
    p.add_argument("--jobs", type=int, default=None)
    sub.add_parser("collect")
    p = sub.add_parser("gate")
    p.add_argument("--write", action="store_true")
    a = ap.parse_args(argv)
    return {"verify": cmd_verify, "prepare-mc": cmd_prepare_mc, "prepare-timestep": cmd_prepare_timestep,
            "status": cmd_status, "rerun": cmd_rerun, "run-local": cmd_run_local, "collect": cmd_collect, "gate": cmd_gate}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
