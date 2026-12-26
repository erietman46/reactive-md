"""Run configurations, task lists, SLURM array scripts and job-status
detection, shared by the three stage drivers.

Layout under the runs root (environment PATCHY_RUNS, default pipeline/runs):

    <root>/stage1/mc/<run id>/            MC equilibrium runs
    <root>/stage1/timestep/<model>/        time-step scans
    <root>/stage2/pilot/<run id>/          NVE kinetics pilots
    <root>/stage3/validation/<run id>/     transport benchmarks
    <root>/stage3/production/<run id>/     production replicas
    <root>/<stage>/tasks/<campaign>.tsv    task list: kind, run dir, input, estimated hours
    <root>/<stage>/tasks/<campaign>.sbatch rendered SLURM array script

Every run directory holds its full input (config.json or scan.json), the
outputs, status.json and the checkpoint. Run identifiers are deterministic
functions of the defining parameters; seeds are SHA-256 of the identifier
and the replica index (independent streams, reproducible).
"""

from __future__ import annotations

import json
import math
import os
import subprocess
import time

from . import io

ROOT = os.environ.get("PATCHY_RUNS", os.path.join(io.PIPELINE, "runs"))
SCHEMA = 1
CLUSTERS_PATH = os.path.join(io.PIPELINE, "slurm", "clusters.json")


def cluster_profile(name=None):
    """The SLURM defaults of a cluster (pipeline/slurm/clusters.json), chosen
    by `name`, else $PATCHY_CLUSTER (env.sh sets it from the host name), else
    'local'. The returned dict carries its own name under 'name'."""
    with open(CLUSTERS_PATH) as f:
        profiles = {k: v for k, v in json.load(f).items() if not k.startswith("_")}
    explicit = name is not None
    name = name or os.environ.get("PATCHY_CLUSTER") or "local"
    if name not in profiles:
        raise SystemExit(f"unknown cluster profile {name!r} (known: {', '.join(sorted(profiles))})")
    prof = dict(profiles[name], name=name)
    if not explicit:  # the environment (./full.sh, from runs/config.sh) overrides the profile
        for key, var, conv in [("partition", "PATCHY_PARTITION", str), ("cores", "PATCHY_CORES", int),
                               ("max_hours", "PATCHY_MAX_HOURS", float), ("mem_per_cpu", "PATCHY_MEM_PER_CPU", str)]:
            if os.environ.get(var):
                prof[key] = conv(os.environ[var])
    return prof


CLUSTER = cluster_profile()


def add_cluster_args(parser):
    """--cores/--partition/--account/--mem-per-cpu with the cluster defaults."""
    c = CLUSTER
    parser.add_argument("--cores", type=int, default=c["cores"],
                        help=f"tasks (cores) per array element [{c['name']}: {c['cores']}]")
    parser.add_argument("--partition", default=c["partition"], help=f"[{c['name']}: {c['partition'] or 'none'}]")
    parser.add_argument("--account", default=os.environ.get("PATCHY_ACCOUNT", ""),
                        help="SLURM account (default $PATCHY_ACCOUNT)" +
                             (f"; required on {c['name']}: {c.get('account_hint', '')}" if c["account_required"] else ""))
    parser.add_argument("--mem-per-cpu", default=c["mem_per_cpu"])


def git_commit():
    try:
        return subprocess.check_output(["git", "-C", io.REPO, "rev-parse", "HEAD"], text=True).strip()
    except Exception:
        return "unknown"


def git_dirty():
    try:
        out = subprocess.check_output(["git", "-C", io.REPO, "status", "--porcelain", "--", "src", "pipeline/patchy",
                                       "pipeline/models"], text=True)
        return bool(out.strip())
    except Exception:
        return None


def fmt(x):
    """Compact, deterministic number formatting for identifiers."""
    return ("%g" % x).replace("+", "")


def md_id(model_id, rho, n, dt, replica, tag="nve"):
    return f"{model_id}_rho{fmt(rho)}_N{n}_dt{fmt(dt)}_{tag}_r{replica}"


def mc_id(model_id, rho, n, replica):
    return f"{model_id}_rho{fmt(rho)}_N{n}_mc_r{replica}"


def sampling_for(m, overrides=None):
    s = {"bond_cutoffs": io.bond_cutoffs(m), "primary": 0}
    s.update(overrides or {})
    return s


def md_config(m, rho, n, dt, replica, stages, init=None, sampling=None, tag="nve", checkpoint=None,
              mechanics=None, model_params=None, model_id=None):
    mid = model_id or m["id"]
    rid = md_id(mid, rho, n, dt, replica, tag)
    cfg = {
        "id": rid,
        "model_id": mid,
        "model": model_params or io.model_params(m),
        "mechanics": mechanics or {"m_a": 0.5, "m_b": 0.5, "l": 1.0},
        "n": n,
        "density": rho,
        "temperature": 1.0,
        "seed": io.seed_of(rid),
        "dt": dt,
        "skin": 0.3,
        "init": init or {"from": "lattice"},
        "stages": stages,
        "sampling": sampling or (sampling_for(m) if m else {}),
        "checkpoint": checkpoint or {"every_steps": 2_000_000, "every_seconds": 1800.0, "max_wall_seconds": 0.0},
    }
    return cfg


def mc_config(m, rho, n, replica, equilibration_cycles, production_cycles, structure_every=20):
    rid = mc_id(m["id"], rho, n, replica)
    return {
        "id": rid,
        "model_id": m["id"],
        "model": io.model_params(m),
        "n": n,
        "density": rho,
        "temperature": 1.0,
        "seed": io.seed_of(rid),
        "dt": 0.0,
        "mc": {"equilibration_cycles": equilibration_cycles, "production_cycles": production_cycles,
               "sample_every": 1, "structure_every": structure_every,
               "bond_cutoffs": io.bond_cutoffs(m), "primary": 0},
        "checkpoint": {"every_steps": 1_000_000, "every_seconds": 1800.0, "max_wall_seconds": 0.0},
    }


def stage(name, kind, time_, sample=False, gamma=None, rescale=False):
    k = {"type": "nve"} if kind == "nve" else {"type": "langevin", "gamma": gamma}
    return {"name": name, "kind": k, "time": time_, "sample": sample, "rescale_at_start": rescale}


def min_n(rho, r_list=2.8):
    """Smallest N whose box holds twice the list radius."""
    return int(math.ceil((2 * r_list) ** 3 * rho))


# ------------------------------------------------------------------ tasks

def write_run(run_dir, cfg, name="config.json", provenance=None):
    """Write the input of a run (never overwrite a different input of a run
    that has started: that would mix two definitions in one directory)."""
    os.makedirs(run_dir, exist_ok=True)
    p = os.path.join(run_dir, name)
    if os.path.exists(p):
        with open(p) as f:
            old = json.load(f)
        if old != cfg and os.path.exists(os.path.join(run_dir, "status.json")):
            raise RuntimeError(f"{run_dir}: a different input already ran here; use a new id or remove it")
    with open(p, "w") as f:
        json.dump(cfg, f, indent=1)
    prov = {"schema": SCHEMA, "git_commit": git_commit(), "git_dirty": git_dirty(),
            "created": time.strftime("%Y-%m-%dT%H:%M:%S"), "database": os.path.relpath(io.DB_PATH, io.REPO)}
    prov.update(provenance or {})
    with open(os.path.join(run_dir, "provenance.json"), "w") as f:
        json.dump(prov, f, indent=1)
    return p


def write_tasks(stage_name, campaign, tasks):
    """tasks: list of dicts {kind, dir, input, hours}. Returns the .tsv path."""
    d = os.path.join(ROOT, stage_name, "tasks")
    os.makedirs(d, exist_ok=True)
    p = os.path.join(d, campaign + ".tsv")
    tasks = sorted(tasks, key=lambda t: -t["hours"])  # longest first: better packing
    with open(p, "w") as f:
        for t in tasks:
            f.write(f"{t['kind']}\t{os.path.abspath(t['dir'])}\t{t['input']}\t{t['hours']:.4f}\n")
    return p


def read_tasks(path):
    out = []
    with open(path) as f:
        for line in f:
            if not line.strip():
                continue
            kind, d, inp, hours = line.rstrip("\n").split("\t")
            out.append({"kind": kind, "dir": d, "input": inp, "hours": float(hours)})
    return out


def task_state(t, stale_hours=2.0):
    """completed | incomplete | failed | running | stale | pending."""
    d = t["dir"]
    if t["kind"] == "timestep":
        if os.path.exists(os.path.join(d, "timestep_results.json")):
            return "completed"
        if os.path.exists(os.path.join(d, "INTERRUPTED")):
            return "incomplete"
        if os.path.exists(os.path.join(d, "stderr.txt")) and os.path.getsize(os.path.join(d, "stderr.txt")) > 0 \
                and not os.path.exists(os.path.join(d, "RUNNING")):
            return "failed"
        return "running" if os.path.exists(os.path.join(d, "RUNNING")) else "pending"
    st = io.status(d)
    s = st.get("state", "missing")
    if s == "missing":
        return "pending"
    if s == "running":
        # status.json is written at the start and the end only; a running
        # patchy_md rewrites checkpoint.json (every 30 min) and appends to its series
        last = max(os.path.getmtime(p) for p in (os.path.join(d, f) for f in
                   ("status.json", "checkpoint.json", "thermo.bin", "bonds.bin")) if os.path.exists(p))
        age = time.time() - last
        return "stale" if age > stale_hours * 3600 else "running"
    if s == "completed":
        res = "results.json" if t["kind"] == "md" else "mc_results.json"
        return "completed" if os.path.exists(os.path.join(d, res)) else "failed"
    return s


def summarize(path):
    tasks = read_tasks(path)
    counts = {}
    bad = []
    for t in tasks:
        s = task_state(t)
        counts[s] = counts.get(s, 0) + 1
        if s in ("failed", "stale", "incomplete", "pending"):
            bad.append((s, t))
    return tasks, counts, bad


def resubmit_list(path):
    """A task file of the unfinished tasks (failed ones are listed too: a
    failure of a physical run, e.g. a blown-up step, is a result to inspect,
    so they are written to a separate file and NOT rerun automatically)."""
    tasks, counts, bad = summarize(path)
    rerun = [t for s, t in bad if s in ("stale", "incomplete", "pending")]
    failed = [t for s, t in bad if s == "failed"]
    base = path[:-4]
    for suffix, lst in [("_rerun.tsv", rerun), ("_failed.tsv", failed)]:
        with open(base + suffix, "w") as f:
            for t in lst:
                f.write(f"{t['kind']}\t{t['dir']}\t{t['input']}\t{t['hours']:.4f}\n")
    return base + "_rerun.tsv", len(rerun), base + "_failed.tsv", len(failed), counts


# ------------------------------------------------------------------ SLURM

SLURM_TEMPLATE = """#!/bin/bash
# Generated by pipeline/{driver}: {campaign} ({ntasks} tasks, {per} per array element).
# Each element runs its tasks side by side, one per core; every task is
# restartable: on the time limit SLURM sends TERM ({signal_minutes} min before),
# patchy_md checkpoints and exits 2, and the same script can be submitted
# again (completed tasks are skipped).
#SBATCH --job-name={jobname}
{partition}
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task={per}
#SBATCH --mem-per-cpu={mem}
#SBATCH --time={walltime}
#SBATCH --array=0-{last}{throttle}
#SBATCH --signal=B:TERM@{signal_seconds}
#SBATCH --output={logdir}/%x_%A_%a.out
{account}
set -u
source "{repo}/pipeline/slurm/env.sh"
TASKS="{tasks}"
PER={per}
start=$(( SLURM_ARRAY_TASK_ID * PER ))
pids=()
trap 'kill -TERM "${{pids[@]}}" 2> /dev/null; wait' TERM
for k in $(seq 0 $(( PER - 1 ))); do
    line=$(( start + k + 1 ))
    [ "$line" -le "$(wc -l < "$TASKS")" ] || break
    "{repo}/pipeline/slurm/run_task.sh" "$TASKS" "$line" &
    pids+=($!)
done
wait
"""


def render_sbatch(tasks_path, driver, cores_per_element=None, partition=None, mem=None, hours=None,
                  account="", throttle=0, signal_minutes=15, cluster=None):
    c = cluster or CLUSTER
    cores_per_element = cores_per_element or c["cores"]
    partition = c["partition"] if partition is None else partition
    mem = mem or c["mem_per_cpu"]
    if c.get("account_required") and not account:
        raise SystemExit(f"{c['name']}: a SLURM account is required: pass --account or set PATCHY_ACCOUNT "
                         f"({c.get('account_hint', '')})")
    tasks = read_tasks(tasks_path)
    if not tasks:
        raise RuntimeError(f"{tasks_path}: no tasks")
    n = len(tasks)
    per = min(cores_per_element, n)
    last = (n + per - 1) // per - 1
    longest = max(t["hours"] for t in tasks)
    h = hours or min(float(c.get("max_hours", 120)), max(1.0, 1.25 * longest + 0.25))  # >= 1 h: TERM comes 15 min early
    hh = int(h)
    mm = int(round((h - hh) * 60))
    campaign = os.path.basename(tasks_path)[:-4]
    logdir = os.path.join(os.path.dirname(tasks_path), "logs")
    os.makedirs(logdir, exist_ok=True)
    txt = SLURM_TEMPLATE.format(
        driver=driver, campaign=campaign, ntasks=n, per=per, jobname=f"patchy_{campaign}"[:40],
        partition=f"#SBATCH --partition={partition}" if partition else "", mem=mem, walltime=f"{hh}:{mm:02d}:00", last=last,
        throttle=f"%{throttle}" if throttle else "", signal_seconds=signal_minutes * 60,
        signal_minutes=signal_minutes, logdir=logdir, account=f"#SBATCH --account={account}" if account else "",
        repo=io.REPO, tasks=os.path.abspath(tasks_path))
    p = tasks_path[:-4] + ".sbatch"
    with open(p, "w") as f:
        f.write(txt)
    return p


def run_local(tasks_path, jobs=None, binary=None):
    """Run a task list on this machine (pilots, tests), `jobs` at a time."""
    import concurrent.futures as cf
    tasks = read_tasks(tasks_path)
    jobs = jobs or os.cpu_count() or 1
    script = os.path.join(io.PIPELINE, "slurm", "run_task.sh")
    env = dict(os.environ)
    if binary:
        env["PATCHY_MD"] = binary

    def one(k):
        return subprocess.call([script, tasks_path, str(k + 1)], env=env)

    with cf.ThreadPoolExecutor(jobs) as ex:
        codes = list(ex.map(one, range(len(tasks))))
    return codes


def print_status(path):
    tasks, counts, bad = summarize(path)
    print(f"{os.path.basename(path)}: {len(tasks)} tasks: " + ", ".join(f"{k} {v}" for k, v in sorted(counts.items())))
    for s, t in bad[:20]:
        msg = io.status(t["dir"]).get("message", "")
        print(f"  {s:10s} {t['dir']} {msg}")
    if len(bad) > 20:
        print(f"  ... {len(bad) - 20} more")
    return counts


def bench_seconds_per_step(n, rho, detail_fraction=0.1):
    """Seconds per MD step from the local benchmark table (pipeline/models/benchmarks.json,
    written by `stage2.py bench`), or a conservative scaling estimate."""
    p = os.path.join(io.PIPELINE, "models", "benchmarks.json")
    if os.path.exists(p):
        with open(p) as f:
            b = json.load(f)
        rows = b.get("rows", [])
        if rows:
            # nearest density, then the nearest N (the cost grows faster than N), linear in N from there
            d = min(abs(math.log(x["density"] / rho)) for x in rows)
            near = [x for x in rows if abs(abs(math.log(x["density"] / rho)) - d) < 1e-12]
            r = min(near, key=lambda x: abs(math.log(x["n"] / n)))
            per = r["seconds_per_step"] * (1 - detail_fraction) + r["seconds_per_step_detailed"] * detail_fraction
            return per * n / r["n"] * b.get("cluster_factor", 1.0)
    return 4e-8 * n * (1 + 10 * rho)
