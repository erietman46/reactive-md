"""Short end-to-end runs of the engine binary: restart after a signal gives
the same trajectory and the same series as an uninterrupted run (nothing
duplicated, nothing dropped), and NVE stages run at zero total momentum."""

import json
import shutil
import os
import signal
import subprocess
import time

import numpy as np
import pytest

from patchy import io, workflow as wf

pytestmark = pytest.mark.skipif(not os.path.exists(io.BINARY), reason="patchy_md not built")


def config():
    m = io.model(io.load_db(), "D3_dW6.5")
    stages = [wf.stage("prep", "langevin", 2.0, gamma=1.0), wf.stage("eq", "nve", 2.0),
              wf.stage("prod", "nve", 12.0, sample=True)]
    s = wf.sampling_for(m, {"thermo_every": 50, "currents_every": 5, "series_every": 4, "bonds_every": 50,
                            "kinetics_every": 5, "structure_every": 500, "diffusion_every": 100})
    cfg = wf.md_config(m, 0.05, 216, 2e-4, 0, stages, sampling=s)
    cfg["checkpoint"] = {"every_steps": 5000, "every_seconds": 0.0, "max_wall_seconds": 0.0}
    return cfg


def run(d, cfg, interrupt_after=None, interrupt_past=None):
    """interrupt_after: SIGTERM after that many seconds; interrupt_past:
    SIGTERM once results.json is past that simulated time (independent of
    the speed of the machine; at most 300 s)."""
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, "config.json"), "w") as f:
        json.dump(cfg, f)
    if interrupt_after is None and interrupt_past is None:
        return subprocess.call([io.BINARY, "md", "config.json", "--out", d], cwd=d)
    p = subprocess.Popen([io.BINARY, "md", "config.json", "--out", d], cwd=d)
    if interrupt_past is None:
        time.sleep(interrupt_after)
    else:
        t0 = time.time()
        while time.time() - t0 < 300 and p.poll() is None:
            time.sleep(0.5)
            try:
                if io.read_json(os.path.join(d, "results.json"))["time"] > interrupt_past:
                    break
            except (OSError, ValueError, KeyError):
                pass
    p.send_signal(signal.SIGTERM)
    code = p.wait()
    return code


def test_restart_reproduces_the_uninterrupted_run(tmp_path):
    cfg = config()
    a = str(tmp_path / "a")
    b = str(tmp_path / "b")
    assert run(a, cfg) == 0
    code = run(b, cfg, interrupt_after=1.0)
    assert code in (0, 2)
    if code == 2:
        assert io.status(b)["state"] == "incomplete"
        assert run(b, cfg) == 0
    for name in ["thermo", "currents", "bonds", "events"]:
        xa, ca = io.series(a, name)
        xb, cb = io.series(b, name)
        assert ca == cb
        assert xa.shape == xb.shape, name
        if len(xa):
            assert np.array_equal(xa, xb), name
            t = xa[:, 0]
            assert np.all(np.diff(t) > 0), name
    sa = io.read_json(os.path.join(a, "state.json"))
    sb = io.read_json(os.path.join(b, "state.json"))
    assert sa["pos_a"] == sb["pos_a"] and sa["vel_b"] == sb["vel_b"]
    ra = io.read_json(os.path.join(a, "results.json"))
    rb = io.read_json(os.path.join(b, "results.json"))
    assert ra["multitau"]["values"] == rb["multitau"]["values"]


def test_nve_runs_at_zero_momentum_and_conserves_energy(tmp_path):
    cfg = config()
    d = str(tmp_path / "c")
    assert run(d, cfg) == 0
    x, c = io.series(d, "thermo")
    nve = x[:, c.index("stage")] >= 1
    p = x[nve][:, [c.index("p_x"), c.index("p_y"), c.index("p_z")]]
    assert np.abs(p).max() < 1e-9
    e = x[nve][:, c.index("E_tot")]
    assert np.abs(e - e[0]).max() / cfg["n"] < 1e-3
    assert x[:, c.index("constraint_pos")].max() < 1e-10
    # the stored Helfand moments are the running integrals of the stored currents
    cur, cc = io.series(d, "currents")
    g = cur[:, cc.index("G_J_x")]
    j = cur[:, cc.index("J_x")]
    t = cur[:, 0]
    approx = np.concatenate([[0], np.cumsum(0.5 * (j[1:] + j[:-1]) * np.diff(t))])
    # coarse (stored every 4th sample) vs fine trapezoid: agree to O(dt^2) on smooth parts
    assert np.corrcoef(np.diff(g), np.diff(approx))[0, 1] > 0.95


def test_a_longer_last_stage_extends_a_completed_run_exactly(tmp_path):
    """A completed run whose production stage is lengthened continues from its
    checkpoint: series, events (open bonds censored only at the new end),
    accumulators and final state equal those of a run planned that long.
    Any other change of the configuration is refused."""
    cfg = config()
    longer = json.loads(json.dumps(cfg))
    longer["stages"][-1]["time"] = 20.0
    a, b = str(tmp_path / "a"), str(tmp_path / "b")
    assert run(a, cfg) == 0
    assert io.status(a)["state"] == "completed"
    assert run(a, longer) == 0
    assert run(b, longer) == 0
    for name in ["thermo", "currents", "bonds", "events"]:
        xa, _ = io.series(a, name)
        xb, _ = io.series(b, name)
        assert xa.shape == xb.shape and np.array_equal(xa, xb), name
    sa = io.read_json(os.path.join(a, "state.json"))
    sb = io.read_json(os.path.join(b, "state.json"))
    assert sa == sb
    ra = io.read_json(os.path.join(a, "results.json"))
    rb = io.read_json(os.path.join(b, "results.json"))
    ra.pop("wall_seconds", None), rb.pop("wall_seconds", None)
    for k in ra:
        if "wall" not in k and "seconds" not in k and k != "segments":
            assert ra[k] == rb[k], k
    # running the completed configuration again changes nothing
    ev = io.series(a, "events")[0]
    assert run(a, longer) == 0
    assert np.array_equal(io.series(a, "events")[0], ev)
    # a shorter stage, or another change, is not an extension
    shorter = json.loads(json.dumps(longer))
    shorter["stages"][-1]["time"] = 15.0
    assert run(a, shorter) != 0
    other = json.loads(json.dumps(longer))
    other["stages"][-1]["time"] = 30.0
    other["temperature"] = other["temperature"] * 1.01
    assert run(a, other) != 0


def test_a_run_whose_continuation_did_not_finish_is_analysed_at_its_last_results(tmp_path):
    """After an extension the series run on past the time of the previous
    results.json, and the restart dropped the rows that censored the bonds
    open at that time. Cut there (kinetics.events_at), the rates, the stable-
    bond counts at every lag, the composition and the thermo summary equal
    those of the run as it was before it was extended."""
    from patchy import equilibrium as eq, kinetics as kin
    m = io.model(io.load_db(), "D4_dW6.5")
    c0 = config()
    cfg = wf.md_config(m, 0.3, 216, 2e-4, 0, c0["stages"], sampling=c0["sampling"])
    cfg["checkpoint"] = c0["checkpoint"]
    cfg["stages"][-1]["time"] = 20.0
    longer = json.loads(json.dumps(cfg))
    longer["stages"][-1]["time"] = 50.0
    a = str(tmp_path / "a")
    assert run(a, cfg) == 0
    before = kin.rates(a, m, collision_time=0.5)
    comp, th = eq.composition(a, m), eq.thermo_summary(a)
    ev = kin.load_events(a)
    assert (ev["kind"] == 0).sum() >= 3 and (ev["left_censored"] > 0.5).any()  # open bonds, one from before t0
    shutil.copy(os.path.join(a, "results.json"), os.path.join(a, "results.round1.json"))
    assert run(a, longer) == 0
    shutil.copy(os.path.join(a, "results.round1.json"), os.path.join(a, "results.json"))
    after = kin.rates(a, m, collision_time=0.5)
    t1 = io.read_json(os.path.join(a, "results.json"))["time"]
    assert after["cut_at"] == t1 and after["left_open_at_end"] >= 1
    assert io.series(a, "bonds")[0][:, 0].max() > t1 + 20  # the series did run on
    for k in ("formations", "dissociations", "bound_time", "pair_time", "kb", "kf", "K_eq_rt", "K_eq_committed",
              "lifetime_rmean", "tau_chem_rates"):
        assert after[k] == before[k], k
    assert after["survival"] == before["survival"]
    for x, y in zip(before["stable"]["rows"], after["stable"]["rows"], strict=True):
        for k in ("lag", "nf", "nd", "P"):
            assert x[k] == y[k], k
        assert x["B"] == pytest.approx(y["B"], rel=1e-12, abs=1e-9)
    assert eq.composition(a, m)["by_cutoff"] == comp["by_cutoff"]
    assert eq.thermo_summary(a) == th


def test_a_cancelled_run_is_analysed_at_its_last_checkpoint(tmp_path):
    """A run stopped by a signal (time limit, scancel) has results.json and
    checkpoint.json of the same save and an event table without the rows that
    censor its open bonds. Censored from the checkpoint (exact) or
    reconstructed from the events, the rates are the same."""
    from patchy import kinetics as kin
    m = io.model(io.load_db(), "D4_dW6.5")
    c0 = config()
    cfg = wf.md_config(m, 0.3, 216, 2e-4, 0, c0["stages"], sampling=c0["sampling"])
    cfg["checkpoint"] = c0["checkpoint"]
    cfg["stages"][-1]["time"] = 1000.0
    a = str(tmp_path / "a")
    assert run(a, cfg, interrupt_past=31.0) == 2
    assert io.status(a)["state"] == "incomplete"
    t_end = io.read_json(os.path.join(a, "results.json"))["time"]
    assert t_end > 30.0 and not np.any(kin.load_events(a)["kind"] == 0)
    exact = kin.rates(a, m, collision_time=0.5)
    assert exact["open_bonds_from"] == "checkpoint" and exact["cut_at"] == t_end
    os.rename(os.path.join(a, "checkpoint.json"), os.path.join(a, "checkpoint.hidden"))
    rec = kin.rates(a, m, collision_time=0.5)
    assert rec["open_bonds_from"] == "reconstructed"
    assert rec["left_open_at_end"] == exact["left_open_at_end"]
    for k in ("formations", "dissociations", "bound_time", "kb", "kf", "lifetime_rmean"):
        assert rec[k] == exact[k], k
    assert rec["survival"] == exact["survival"]
    for x, y in zip(exact["stable"]["rows"], rec["stable"]["rows"], strict=True):
        assert (x["lag"], x["nf"], x["nd"], x["P"]) == (y["lag"], y["nf"], y["nd"], y["P"])
        assert x["B"] == pytest.approx(y["B"], rel=1e-12, abs=1e-9)
