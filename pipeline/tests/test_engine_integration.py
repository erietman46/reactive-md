"""Short end-to-end runs of the engine binary: restart after a signal gives
the same trajectory and the same series as an uninterrupted run (nothing
duplicated, nothing dropped), and NVE stages run at zero total momentum."""

import json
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


def run(d, cfg, interrupt_after=None):
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, "config.json"), "w") as f:
        json.dump(cfg, f)
    if interrupt_after is None:
        return subprocess.call([io.BINARY, "md", "config.json", "--out", d], cwd=d)
    p = subprocess.Popen([io.BINARY, "md", "config.json", "--out", d], cwd=d)
    time.sleep(interrupt_after)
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
