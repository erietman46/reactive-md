"""Stage-3 plan (scope A): the frozen criteria, the estimators and the
budget computed from the committed Stage-2 summary."""

import json
import math
import os

import numpy as np
import pytest

from patchy import io, plan3

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SUMMARY2 = os.path.join(HERE, "results", "stage2", "summary.json")


def test_criteria_are_the_proposed_scope_a_values():
    """Pinned: a change of the Stage-3 criteria must be deliberate (and is
    refused by stage3.py once the plan is approved: require_plan compares
    them with the approved gate)."""
    c = plan3.CRITERIA3
    assert c["version"] == "2026-12-30 scope A, option B"
    assert (c["rho"], c["temperature"], c["dt"], c["N_production"]) == (0.005, 1.0, 5e-5, 1000)
    assert c["models"] == [f"D{d}_dW{w}" for d in (2, 3, 4) for w in ("6.5", "7", "8", "9")]
    assert c["observables"] == ["D", "eta", "lambda"] and "eta_bulk" not in c["observables"]
    assert c["precision"] == [0.05, 0.015] and c["kinetics_precision"] == [0.05, 0.05]
    assert (c["power_z"], c["size_power_z"]) == (1.2816, 0.84)
    assert (c["replicas"], c["min_replicas"], c["size_replicas"]) == (8, 6, 8)
    assert c["size_models"] == ["D2_dW7", "D3_dW7", "D4_dW7"] and c["size_test_N"] == 8000
    assert c["size_margin"] == {"D": 0.05, "kf_all": 0.05, "eta": 0.10, "lambda": 0.10, "kf_stable": 0.10,
                                "kb_stable": 0.10, "p_stable": 0.10, "K": 0.10}
    assert (c["barrier_margin"], c["composition_margin"], c["family_alpha"]) == (0.05, 0.05, 0.05)
    assert c["tail"] == {"factor": 10.0, "min_lag": 1000.0, "max_run_fraction": 0.05, "z": 2.576,
                         "fraction_of_target": 0.5}
    assert c["extension"] == {"safety": 1.2, "min_factor": 1.25, "max_factor": 4.0}
    assert (c["max_core_hours_per_replica"], c["max_rounds_per_phase"]) == (600.0, 4)


def test_the_gate_file_carries_the_same_criteria_and_is_not_approved_by_the_code():
    g = io.read_json(os.path.join(HERE, "gates", "stage3_plan.json"))
    assert g["criteria"] == json.loads(json.dumps(plan3.CRITERIA3))
    assert isinstance(g["approved"], bool)


def test_stage2_is_closed_unresolved_with_its_original_gate():
    g = io.read_json(os.path.join(HERE, "gates", "stage2.json"))
    assert g["status"] == "closed-unresolved"
    ev = g["gate_evaluation"]
    assert ev["production_states"] == 0 and (ev["unresolved"] == 12 or len(ev["unresolved"]) == 12)
    assert g["criteria"]["min_tau"] == 20
    keys = {f["id"] for f in g["findings"]}
    assert {"run_over_tau_chem", "size", "md_vs_mc_composition", "bulk_viscosity"} <= keys
    assert all(f["status"] != "resolved" for f in g["findings"] if f["id"] in ("run_over_tau_chem", "size"))
    comp = next(f for f in g["findings"] if f["id"] == "replica_temperature")
    assert "NOT resolved" in comp["text"]


# ------------------------------------------------------------------ control variates

def test_temperature_control_variate_is_unbiased_for_any_slope_and_reduces_the_error():
    """ybar - b (Tbar - 1) with E[T] = 1: unbiased whatever b; with the true
    coefficient its scatter is the residual scatter only."""
    rng = np.random.default_rng(1)
    est, raw, fixed_wrong = [], [], []
    for _ in range(4000):
        T = 1 + 0.02 * rng.standard_normal(8)
        y = 10 * (1 + 1.5 * (T - 1)) + 0.02 * rng.standard_normal(8)
        e = plan3.cv_fixed(y, {"T": T - 1}, {"T": 15.0})
        w = plan3.cv_fixed(y, {"T": T - 1}, {"T": 40.0})  # a wrong coefficient
        est.append(e["value"])
        raw.append(e["raw"])
        fixed_wrong.append(w["value"])
    for v in (est, raw, fixed_wrong):
        assert np.mean(v) == pytest.approx(10.0, abs=4 * np.std(v) / math.sqrt(len(v)))
    assert np.std(est) < 0.25 * np.std(raw)


def test_common_slopes_recovers_a_shared_coefficient_with_one_intercept_per_state():
    rng = np.random.default_rng(2)
    groups = {}
    for k, level in enumerate((1.0, 5.0, 20.0, 50.0)):
        T = 1 + 0.02 * rng.standard_normal(8)
        groups[k] = (level * np.exp(-5.0 * (T - 1) + 0.01 * rng.standard_normal(8)), {"T": T - 1})
    slopes, dof = plan3.common_slopes(groups, ["T"], log=True)
    b, se = slopes["T"]
    assert dof == 32 - 4 - 1
    assert b == pytest.approx(-5.0, abs=4 * se) and se < 0.5


def test_ou_variance_factor_limits():
    assert plan3.ou_h(1e-9, 100.0) == 1.0
    assert plan3.ou_h(1e5, 100.0) == pytest.approx(2 * 100 / 1e5, rel=2e-3)
    xs = [plan3.ou_h(t, 100.0) for t in (1, 10, 100, 1000, 1e4)]
    assert all(a > b for a, b in zip(xs, xs[1:]))


def test_extension_does_not_count_on_time_alone_for_the_slow_part():
    """With a large slow fraction and runs much shorter than tau_chem,
    lengthening helps little, and the requirement may be unreachable."""
    fast = plan3.predicted_rel(0.05, 1000, 4000, 1e6, 0.0)
    slow = plan3.predicted_rel(0.05, 1000, 4000, 1e6, 0.9)
    assert fast == pytest.approx(0.025)
    assert slow > 0.045
    assert plan3.time_for(0.05, 0.025, 1000, 1e6, 0.9, 4000) is None
    t = plan3.time_for(0.05, 0.025, 1000, 10.0, 0.5, 40000)
    assert plan3.predicted_rel(0.05, 1000, t, 10.0, 0.5) == pytest.approx(0.025, rel=1e-6)


def test_extended_time_is_bounded_and_rounded():
    x = plan3.CRITERIA3["extension"]
    # at least min_factor x T (125), rounded up to two significant digits
    assert plan3.extended_time(100.0, [("a", 101.0)]) == pytest.approx(130.0)
    assert plan3.extended_time(1000.0, [("a", 1001.0)]) >= x["min_factor"] * 1000
    assert plan3.extended_time(100.0, [("a", None)]) == pytest.approx(x["max_factor"] * 100)
    assert plan3.extended_time(1000.0, [("a", 2000.0)]) == pytest.approx(2400.0)


def test_slow_tail_flags_only_a_significant_and_relevant_change():
    lags = np.linspace(0, 2000, 2001)
    rng = np.random.default_rng(3)
    flat = np.array([1 - np.exp(-lags / 5) + 0.001 * rng.standard_normal() for _ in range(8)])
    drift = flat + lags / 2000 * 0.2
    run = 1e5
    a = plan3.slow_tail(lags, flat, 50.0, 1.0, run, 0.025)
    b = plan3.slow_tail(lags, drift, 50.0, 1.0, run, 0.025)
    assert a["tested"] and not a["flag"]
    assert b["tested"] and b["flag"] and b["t_long"] == 1000.0
    # 5 % of a run of 1000 is 50, not beyond 1.5 t_cut: not tested
    assert not plan3.slow_tail(lags, drift, 50.0, 1.0, 1000.0, 0.025)["tested"]


# ------------------------------------------------------------------ tests of differences and equivalence

def test_holm_step_down():
    r = plan3.holm({"a": 0.001, "b": 0.02, "c": 0.04, "d": float("nan")}, 0.05)
    assert r == {"a": True, "b": True, "c": True, "d": False}  # 0.001<0.05/3, 0.02<0.05/2, 0.04<0.05
    r = plan3.holm({"a": 0.014, **{f"x{i}": 0.5 for i in range(20)}}, 0.05)
    assert not r["a"]  # the Stage-2 D3_dW7 case: one of 21


def test_p_two_sided_matches_known_t_quantiles():
    assert plan3.p_two_sided(2.776, 4) == pytest.approx(0.05, abs=0.002)
    assert plan3.p_two_sided(2.365, 7) == pytest.approx(0.05, abs=0.002)
    assert plan3.p_two_sided(1.96, 100) == pytest.approx(0.05, abs=1e-3)


def test_composition_tests_pool_and_never_call_insignificance_agreement():
    st = {f"D3_dW{w}": {"K": {"value": 1.0 + d, "sem": 0.1, "log_se": 0.1, "dof": 7}, "K_mc": 1.0, "K_mc_se": 0.0}
          for w, d in (("6.5", 0.01), ("7", -0.02), ("8", 0.0), ("9", 0.03))}
    r = plan3.composition_tests(st)
    for iv in r["states"].values():
        assert iv["verdict"] == "not shown within the margin"  # 10 % errors: neither different nor equivalent
    tight = {k: {**v, "K": {**v["K"], "log_se": 0.01, "sem": 0.01}} for k, v in st.items()}
    r2 = plan3.composition_tests(tight)
    assert r2["pooled"]["verdict"] == "equivalent" and r2["families"]["D3"]["verdict"] == "equivalent"


def test_barrier_test_verdicts():
    def pts(vals, se, dof=7):
        return [(w, {"value": v, "sem": se * v, "dof": dof}) for w, v in zip(plan3.BARRIERS, vals)]
    flat = plan3.barrier_test(pts([1.0, 1.0, 1.0, 1.0], 0.005))
    assert flat["verdict"] == "equivalent" and flat["primary"] == "trend"
    noisy = plan3.barrier_test(pts([1.0, 1.0, 1.0, 1.0], 0.05))
    assert noisy["verdict"] == "inconclusive"  # not significant, and not equivalence either
    assert noisy["trend"]["supported_margin"] > 0.05
    rising = plan3.barrier_test(pts([1.0, 1.02, 1.06, 1.10], 0.005))
    assert rising["verdict"] == "different"
    assert plan3.barrier_test(pts([1.0, float("nan"), float("nan"), 1.0], 0.01))["verdict"] == "inconclusive"
    three = plan3.barrier_test([p for p in pts([1.0, 1.0, 1.0, 1.0], 0.005) if p[0] != 9.0])
    assert three["range"] == [6.5, 8.0] and three["barriers"] == [6.5, 7.0, 8.0]


def test_barrier_precision_for_80pct_power():
    """Two one-sided tests: 80 % power at zero true change needs z = 1.28,
    i.e. ~1.27 % per state (normal approximation); 1.5 % gives ~59 %."""
    assert plan3.barrier_se_needed(0.05) == pytest.approx(0.0127, abs=2e-4)
    assert plan3.barrier_power(plan3.barrier_se_needed(0.05)) == pytest.approx(0.80, abs=0.005)
    assert plan3.barrier_power(0.015) == pytest.approx(0.59, abs=0.01)
    assert plan3.barrier_power(0.015, delta=0.02) < plan3.barrier_power(0.015)


def test_simulated_power_of_the_barrier_test_itself():
    """barrier_test with 8 replicas per barrier and errors estimated from the
    replicas, true change 0: ~59 % equivalent at 1.5 % per state, ~80 % at
    1.24 % (the numbers quoted in the plan)."""
    rng = np.random.default_rng(11)

    def power(sigma, sims=3000, n=8):
        ok = 0
        for _ in range(sims):
            pts = []
            for w in plan3.BARRIERS:
                y = 1 + sigma * math.sqrt(n) * rng.standard_normal(n)
                pts.append((w, {"value": y.mean(), "sem": y.std(ddof=1) / math.sqrt(n), "dof": n - 1}))
            ok += plan3.barrier_test(pts, 0.05)["verdict"] == "equivalent"
        return ok / sims

    assert power(0.015) == pytest.approx(0.59, abs=0.035)
    assert power(0.0124) == pytest.approx(0.80, abs=0.03)


def test_size_targets_split_the_pair_error_at_least_cost():
    tg = plan3.size_targets()
    assert "K" not in tg and "kb_all" not in tg
    for q, (s, b) in tg.items():
        pair = plan3.pair_se_needed(plan3.CRITERIA3["size_margin"][q], dof=14, z=0.84)
        assert math.hypot(s, b) == pytest.approx(pair)
        if q in plan3.COLLECTIVE:
            assert b ** 2 / s ** 2 == pytest.approx(math.sqrt(8))
        else:
            assert s == pytest.approx(b)


# ------------------------------------------------------------------ kinetics

def test_kinetics_estimates_temperature_adjust_and_take_the_larger_error():
    rows = [{"lag": 0.0, "nf": 1000, "nd": 900, "P": 1e6, "B": 1e4},
            {"lag": 50.0, "nf": 60, "nd": 55, "P": 1e6, "B": 1e4}]
    counts = {"V": 1.0, "rows": rows}
    per = [plan3.replica_kinetics(counts, 50.0) for _ in range(8)]
    assert per[0]["p_stable"] == pytest.approx(0.06)
    T = [1.01] * 8
    pooled = {"stable": {"plateau_lag": 50.0, "kf": 6e-5, "kb": 5.5e-3, "kf_rel": 0.045, "kb_rel": 0.047,
                         "stabilised_fraction": 0.06, "rows": rows}}
    k = plan3.kinetics_estimates(per, T, pooled, {"kb_stable": 20.0}, rho_M=0.004)
    assert k["resolved"]
    assert k["kb_stable"]["value"] == pytest.approx(5.5e-3 * math.exp(-20.0 * 0.01))
    assert k["kf_stable"]["value"] == pytest.approx(6e-5)
    assert plan3.rel(k["kb_stable"]) == pytest.approx(0.047)  # replicas identical: the counting error
    assert k["tau_chem"]["value"] == pytest.approx(1 / (k["kb_stable"]["value"] + 4 * 6e-5 * 0.004))
    # intervals of the derived quantities use the replica dof (not 1)
    assert k["tau_chem"]["dof"] == k["lifetime_stable"]["dof"] == k["kb_stable"]["dof"] == 7
    assert plan3.kinetics_estimates(per, T, {"stable": {"plateau_lag": None}}, {})["resolved"] is False


# ------------------------------------------------------------------ budget

@pytest.mark.skipif(not os.path.exists(SUMMARY2), reason="no committed Stage-2 summary")
def test_budget_from_the_committed_stage2_summary():
    s = io.read_json(SUMMARY2)
    b = plan3.plan_budget(s)
    t = plan3.budget_totals(b)
    assert len(b["rows"]) == 12 and len(b["size_rows"]) == 3
    assert t["campaign"] == pytest.approx(t["production_phase2"] + t["size"])
    assert 9000 < t["campaign"] < 12000  # 10,488 for option B (1.5 % in phase 2) when approved
    for r in b["rows"]:
        assert r["phase2"]["t"] >= r["phase1"]["t"] >= r["t_pilot"]
        assert r["replicas"] == (6 if r["model"] == "D4_dW7" else 8)
    up = plan3.budget_totals(plan3.plan_budget(s, inflate=plan3.UPPER_FACTOR))
    assert up["campaign"] > t["campaign"]


def test_a_phase_that_is_not_approved_is_refused(tmp_path, monkeypatch):
    import argparse
    import stage3
    g = {"criteria": json.loads(json.dumps(plan3.CRITERIA3)), "approved": True, "approved_phases": [1]}
    p = tmp_path / "plan.json"
    p.write_text(json.dumps(g))
    monkeypatch.setitem(stage3._OVERRIDE, "plan", str(p))
    a = argparse.Namespace(allow_unapproved=False)
    assert stage3.require_plan(a, 1)["approved"]
    with pytest.raises(SystemExit, match="phase 2 is not approved"):
        stage3.require_plan(a, 2)
    g["criteria"]["precision"] = [0.05, 0.025]
    p.write_text(json.dumps(g))
    with pytest.raises(SystemExit, match="frozen"):
        stage3.require_plan(a, 1)
