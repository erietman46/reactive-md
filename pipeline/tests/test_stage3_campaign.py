"""A small Stage-3 campaign end to end with the engine: the Stage-2 pilots
are copied (the originals stay untouched) and continued, new replicas get the
pilots' input with only id, seed and initial state changed, and extend,
collect and the report run on the result. prepare refuses without an
approved plan."""

import json
import os
import subprocess
import sys

import pytest

from patchy import io, plan3, workflow as wf

pytestmark = pytest.mark.skipif(not os.path.exists(io.BINARY), reason="patchy_md not built")
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def sh(args, env):
    p = subprocess.run([sys.executable] + args, cwd=HERE, env=env, capture_output=True, text=True)
    assert p.returncode == 0, p.stderr[-3000:]
    return p


def test_toy_campaign(tmp_path):
    R = str(tmp_path)
    env = {**os.environ, "PATCHY_RUNS": R, "PATCHY_CLUSTER": "local", "PYTHONWARNINGS": "ignore"}
    db = io.load_db()
    m = io.model(db, "D3_dW7")
    for rep in range(3):  # Stage-1 MC states
        cfg = wf.mc_config(m, 0.05, 64, rep, 300, 600)
        d = os.path.join(R, "stage1", "mc", cfg["id"])
        wf.write_run(d, cfg)
        assert subprocess.call([io.BINARY, "mc", "config.json", "--out", d], cwd=d, stdout=subprocess.DEVNULL) == 0
    sh(["stage2.py", "prepare", "--states", "D3_dW7:0.05:64", "--size-models", "--replicas", "2", "--dt", "2e-4",
        "--t-max", "20", "--allow-ungated"], env)
    sh(["stage2.py", "run-local", "pilot"], env)
    sh(["stage2.py", "collect"], env)
    c = json.loads(json.dumps(plan3.CRITERIA3))
    c.update({"rho": 0.05, "dt": 2e-4, "N_production": 64, "models": ["D3_dW7"], "replicas": 3, "min_replicas": 3,
              "size_models": [], "size_trend_N": [], "max_core_hours_per_replica": 0.05, "max_rounds_per_phase": 1})
    with open(os.path.join(R, "criteria.json"), "w") as f:
        json.dump(c, f)
    O = ["--summary", os.path.join(R, "stage2", "summary.json"), "--criteria", os.path.join(R, "criteria.json"),
         "--plan", os.path.join(R, "plan.json"), "--results", os.path.join(R, "results")]
    sh(["stage3.py", "plan"] + O + ["--write-gate"], env)
    p = subprocess.run([sys.executable, "stage3.py", "prepare"] + O, cwd=HERE, env=env, capture_output=True,
                       text=True)
    assert p.returncode != 0  # local overrides need --allow-unapproved
    g = io.read_json(os.path.join(R, "plan.json"))
    assert g["approved"] is False
    g["t_phase1"] = {k: 30.0 for k in g["t_phase1"]}
    with open(os.path.join(R, "plan.json"), "w") as f:
        json.dump(g, f)
    sh(["stage3.py", "prepare"] + O + ["--allow-unapproved"], env)
    pilot = os.path.join(R, "stage2", "pilot", "D3_dW7_rho0.05_N64_dt0.0002_nve_r0")
    prod = os.path.join(R, "stage3", "production")
    assert io.read_json(os.path.join(pilot, "config.json"))["stages"][-1]["time"] == 20.0
    c0 = io.read_json(os.path.join(prod, "D3_dW7_rho0.05_N64_dt0.0002_nve_r0", "config.json"))
    c2 = io.read_json(os.path.join(prod, "D3_dW7_rho0.05_N64_dt0.0002_nve_r2", "config.json"))
    assert c0["stages"][-1]["time"] == 30.0 and c2["stages"][-1]["time"] == 30.0
    for k in ("id", "seed", "init"):
        c0.pop(k)
        c2.pop(k)
    assert c0 == c2  # identical protocol
    sh(["stage3.py", "run-local", "p1"], env)
    r0 = io.read_json(os.path.join(prod, "D3_dW7_rho0.05_N64_dt0.0002_nve_r0", "results.json"))
    assert r0["production_time"] == pytest.approx(30.0)
    assert io.read_json(os.path.join(pilot, "results.json"))["production_time"] == pytest.approx(20.0)
    sh(["stage3.py", "extend"] + O + ["--allow-unapproved", "--phase", "1", "--campaign", "p1r1", "--dry-run"], env)
    sh(["stage3.py", "collect"] + O, env)
    s = io.read_json(os.path.join(R, "stage3", "summary.json"))
    (e,) = s["states"]
    assert e["replicas"] == 3 and e["t_per_replica"] == pytest.approx(30.0)
    assert 0.8 < e["T_range"][0] <= e["T_range"][1] < 1.25
    assert "D3_dW7" in open(os.path.join(R, "stage3", "report.md")).read()
