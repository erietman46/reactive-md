"""Einstein-Helfand analysis (patchy/helfand.py) on synthetic stress with a
known viscosity: recovery, offset detection, restart-artefact detection."""

import json
import os

import numpy as np

from patchy import helfand as hf

H = 0.1          # storage interval
TAU = 1.0        # OU correlation time
T_RUN = 20000.0


def _ou(rng, n, h=H, tau=TAU, var=1.0):
    a = np.exp(-h / tau)
    x = np.empty(n)
    x[0] = rng.normal(0, np.sqrt(var))
    e = rng.normal(0, np.sqrt(var * (1 - a * a)), n)
    for i in range(1, n):
        x[i] = a * x[i - 1] + e[i]
    return x


def _write_run(d, rng, offset_xy=0.0, jump=False):
    """Traceless stress: xx = a, yy = b, zz = -a - b, off-diagonal OU; V = T = 1, so
    eta = (sum w int C) / 10 = (4 + 6) sigma^2 tau / 10 = 1."""
    os.makedirs(d, exist_ok=True)
    n = int(T_RUN / H) + 1
    t = np.arange(n) * H
    a, b = _ou(rng, n), _ou(rng, n)
    comp = {"xx": a, "yy": b, "zz": -a - b, "xy": _ou(rng, n) + offset_xy, "xz": _ou(rng, n), "yz": _ou(rng, n)}
    cols = ["t", "E_tot"] + [f"PVmol_{p}{q}" for p in "xyz" for q in "xyz"] + [f"G_Pmol_{k}" for k, _ in hf.SHEAR_COMPONENTS]
    X = np.zeros((n, len(cols)))
    X[:, 0] = t
    X[:, 1] = 1e-3 * rng.normal(size=n)
    for p in "xyz":
        for q in "xyz":
            k = p + q if p + q in comp else q + p
            X[:, cols.index(f"PVmol_{p}{q}")] = comp[k]
    for k, _ in hf.SHEAR_COMPONENTS:
        g = np.concatenate([[0.0], np.cumsum(0.5 * H * (comp[k][1:] + comp[k][:-1]))])
        if jump and k == "xz":
            g[n // 2:] += 5.0
        X[:, cols.index(f"G_Pmol_{k}")] = g
    X.astype("<f8").tofile(os.path.join(d, "currents.bin"))
    json.dump({"ncols": len(cols), "columns": cols}, open(os.path.join(d, "currents.json"), "w"))
    json.dump({"volume": 1.0, "temperature_target": 1.0}, open(os.path.join(d, "results.json"), "w"))
    json.dump({"n": 1}, open(os.path.join(d, "config.json"), "w"))


def test_recovers_known_viscosity_and_passes_checks(tmp_path):
    rng = np.random.default_rng(11)
    win = [(10.0, 30.0), (30.0, 100.0)]
    out = []
    for k in range(4):
        d = str(tmp_path / f"r{k}")
        _write_run(d, rng)
        out.append(hf.replica(d, win, 200.0, block_windows=[(10.0, 30.0)]))
    for j in range(2):
        v = np.array([r["windows"][j]["raw"] for r in out])
        vm = np.array([r["windows"][j]["mr"] for r in out])
        se = v.std(ddof=1) / 2
        assert abs(v.mean() - 1.0) < 4 * se + 0.01, (j, v)
        assert abs(vm.mean() - 1.0) < 4 * se + 0.01, (j, vm)
    tau = np.array(out[0]["curve"]["tau"])
    coef = np.mean([r["curve"]["coef_raw"] for r in out], axis=0)
    k = np.argmin(abs(tau - 100))
    assert abs(coef[k] - (1 - TAU / tau[k])) < 0.06     # MSD/2t -> eta (1 - tau_c / t)
    chi2 = sum(r["offsets"]["chi2_offdiag"] for r in out)
    assert hf.chi2_sf(chi2, 12) > 1e-3
    assert all(r["integrity"]["non_uniform_steps"] == 0 for r in out)
    assert all(len(r["blocks"]) == 4 for r in out)


def test_detects_offset_and_restart_jump(tmp_path):
    rng = np.random.default_rng(5)
    d = str(tmp_path / "off")
    _write_run(d, rng, offset_xy=0.05)          # about 5 expected standard deviations of the mean
    r = hf.replica(d, [(10.0, 30.0)], 100.0, blocks=0)
    assert hf.chi2_sf(r["offsets"]["chi2_offdiag"], 3) < 1e-3
    d = str(tmp_path / "jump")
    _write_run(d, rng, jump=True)
    r = hf.replica(d, [(10.0, 30.0)], 100.0, blocks=0)
    assert r["integrity"]["increment_outlier_z_max"] > 30


def test_chi2_sf():
    assert abs(hf.chi2_sf(12.0, 12) - 0.4457) < 1e-3
    assert abs(hf.chi2_sf(26.2, 12) - 0.0101) < 1e-3


def test_barrier9_predictions_pending_then_evaluated():
    import copy
    import gk_check
    here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    doc = json.load(open(os.path.join(here, "results", "stage3", "gkcheck", "gkcheck.json")))
    p = gk_check.barrier9_predictions(doc["states"])
    assert p["P1"]["status"] == "pending" and p["P2"]["status"] == "pending"
    states = copy.deepcopy(doc["states"])
    for f in ("D2", "D3", "D4"):                       # mock barrier-9 states: copies of barrier 8
        s = copy.deepcopy(next(x for x in states if x["model"] == f"{f}_dW8"))
        s["model"] = f"{f}_dW9"
        states.append(s)
    p = gk_check.barrier9_predictions(states)
    assert p["P1"]["status"] == "evaluated" and p["P1"]["holds"] in (True, False)
    assert p["P2"]["status"].startswith("provisional")   # D4_dW7 has 6 of 8 replicas
    text = "\n".join(gk_check.predictions_markdown(p))
    assert "P1" in text and "P2" in text
    assert gk_check.PREDICTIONS["P1"].startswith("at 10 t_cut")   # the recorded wording is frozen
