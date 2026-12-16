"""Transport window selection, Helfand machinery, time-step criteria, the
Stage-1 gate logic and the workflow helpers, on synthetic data with known
answers."""

import json
import math
import os

import numpy as np
import pytest

from patchy import transport as tr, numerics, workflow as wf, io


def test_window_selection_recovers_an_exponential_integral():
    rng = np.random.default_rng(2)
    lags = np.concatenate([np.arange(0, 2, 0.01), np.arange(2, 200, 0.5)])
    true = 3.0 * np.exp(-lags / 4.0)  # integral 12
    reps = np.array([true + rng.normal(scale=0.02, size=lags.size) * np.sqrt(1 + lags) for _ in range(5)])
    w = tr.select_window(lags, reps)
    assert w["converged"]
    assert w["value"] == pytest.approx(12.0, rel=0.05)
    assert abs(w["value"] - 12.0) < 3 * w["ci95"] + 0.2
    assert 10 < w["t_cut"] < 70


def test_an_unresolved_integral_is_reported_as_unresolved():
    lags = np.linspace(0, 100, 501)
    slow = np.exp(-lags / 200.0)  # decays far beyond the data
    reps = np.array([slow + 1e-4 * k for k in range(5)])
    w = tr.select_window(lags, reps)
    assert not w["converged"]
    assert math.isnan(w["value"])


def test_helfand_of_an_ou_process_matches_its_gk_integral():
    # x: Ornstein-Uhlenbeck with <x^2> = 1, tau = 2: GK integral 2
    rng = np.random.default_rng(3)
    dt, n, tau = 0.05, 400000, 2.0
    a = math.exp(-dt / tau)
    x = np.empty(n)
    x[0] = 0
    e = rng.normal(scale=math.sqrt(1 - a * a), size=n)
    for k in range(1, n):
        x[k] = a * x[k - 1] + e[k]
    G = np.concatenate([[0.0], np.cumsum(0.5 * (x[1:] + x[:-1]) * dt)])
    m = tr._msd_fft(G)
    t = np.arange(len(m)) * dt
    k = int(40 / dt)
    est = m[k] / (2 * t[k])
    expect = tau * (1 - tau / t[k] * (1 - math.exp(-t[k] / tau)))
    assert est == pytest.approx(expect, rel=0.1)
    lags = np.arange(0, 60, dt)
    c = np.exp(-lags / tau)
    assert tr.running_integral(lags, c)[-1] == pytest.approx(2.0, rel=1e-3)


def _scan(dts, de):
    runs = []
    for dt in dts:
        for sc in ["monomer", "dimer", "fluid"]:
            n = 1000 if sc == "fluid" else 2
            runs.append({"scenario": sc, "replica": 0, "dt": dt, "n": n, "e0": 0, "max_abs_de": de(dt) * (n if sc == "fluid" else 1),
                         "final_de": 0, "drift": de(dt) * 1e-5 * n, "rms": 1e-7 * n, "constraint": [1e-14, 1e-14],
                         "mean_t": 1.0, "momentum": 0, "formations": 3, "dissociations": 3, "bound_start": 0,
                         "bound_end": 0, "failed": None, "max_lambda": 0, "max_edge_energy": 0, "wall_seconds": 0})
    return {"config": {"dts": dts, "duration": 50, "fluid_duration": 50, "model_id": "X"}, "runs": runs}


def test_timestep_selection_is_monotone_and_common():
    dts = [5e-5, 1e-4, 2e-4, 3e-4]
    a = numerics.analyse(_scan(dts, lambda dt: (dt / 1e-4) ** 2 * 0.0049))
    assert a["largest_passing"] == 2e-4  # 0.0196 at 2e-4 passes, 0.044 at 3e-4 fails
    b = numerics.analyse(_scan(dts, lambda dt: (dt / 1e-4) ** 2 * 0.012))
    assert b["largest_passing"] == 1e-4
    c = numerics.common_dt([a, b])
    assert c["dt"] == 1e-4 and c["limiting"] == ["X"]
    s = _scan(dts, lambda dt: 0.001)
    s["runs"][3]["failed"] = "SHAKE"  # a failure at 1e-4 blocks every larger dt as well
    assert numerics.analyse(s)["largest_passing"] == 5e-5


def test_identifiers_and_seeds_are_deterministic_and_distinct():
    a = wf.md_id("D3_dW7", 0.01, 1000, 1e-4, 0)
    assert a == "D3_dW7_rho0.01_N1000_dt0.0001_nve_r0"
    seeds = {io.seed_of(wf.md_id("D3_dW7", 0.01, 1000, 1e-4, r)) for r in range(100)}
    assert len(seeds) == 100
    assert io.seed_of(a) == io.seed_of(a)


def test_run_inputs_are_never_silently_replaced(tmp_path):
    m = io.model(io.load_db(), "D3_dW7")
    cfg = wf.mc_config(m, 0.01, 1000, 0, 10, 10)
    d = tmp_path / "run"
    wf.write_run(str(d), cfg)
    wf.write_run(str(d), cfg)  # identical: fine
    (d / "status.json").write_text(json.dumps({"state": "running"}))
    cfg2 = dict(cfg, seed=cfg["seed"] + 1)
    with pytest.raises(RuntimeError):
        wf.write_run(str(d), cfg2)


def test_task_states_and_resubmission_lists(tmp_path, monkeypatch):
    monkeypatch.setattr(wf, "ROOT", str(tmp_path))
    dirs = []
    for k, state in enumerate(["completed", "incomplete", "failed", None]):
        d = tmp_path / f"r{k}"
        d.mkdir()
        if state:
            (d / "status.json").write_text(json.dumps({"state": state}))
        if state == "completed":
            (d / "results.json").write_text("{}")
        dirs.append({"kind": "md", "dir": str(d), "input": "config.json", "hours": 1.0})
    p = wf.write_tasks("s", "c", dirs)
    rr, nr, ff, nf, counts = wf.resubmit_list(p)
    assert counts == {"completed": 1, "incomplete": 1, "failed": 1, "pending": 1}
    assert nr == 2 and nf == 1
    sb = wf.render_sbatch(rr, "test", cores_per_element=16)
    txt = open(sb).read()
    assert "#SBATCH --array=0-0" in txt and "--signal=B:TERM@" in txt


def test_stage1_gate_rejects_bad_states():
    import importlib.util
    spec = importlib.util.spec_from_file_location("stage1", os.path.join(io.PIPELINE, "stage1.py"))
    s1 = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(s1)
    db = io.load_db()
    good = {"run": "a", "model": "D3_dW7", "rho": 0.01, "N": 1000, "K_rel_dev": 0.01, "K_comb_sem": 0.05,
            "K_db": 2.69, "plateau": True, "n_eff": 1000, "trimer_upper95_per_unit": 1e-5, "multi_bonded_mean": 0,
            "S_kmin": 1.1, "S_ideal": 1.05, "dispersion": 1.0}
    bad = dict(good, run="b", rho=0.05, S_kmin=3.0, K_rel_dev=0.2)
    summary = {"equilibrium": [good, bad], "timestep": [{"model_id": "D3_dW7", "largest_passing": 1e-4}],
               "common_dt": {"dt": 1e-4}}
    g = s1.evaluate_gate(summary, db, s1.CRITERIA)
    assert [e["rho"] for e in g["approved"]] == [0.01]
    assert g["rejected"][0]["rho"] == 0.05
    assert any("inhomogeneous" in r for r in g["rejected"][0]["reasons"])
    assert g["dt"] == 1e-4
