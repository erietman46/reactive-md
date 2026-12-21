"""The revised Stage-1 validation: statistics helpers, the two-part gate on
synthetic data with known answers, and the second-virial theory of the
associating monomer-dimer gas."""
import json
import math
import os

import numpy as np
import pytest

from patchy import gate1, io, virial

HERE = os.path.dirname(os.path.abspath(__file__))
PIPE = os.path.dirname(HERE)


def test_t_quantiles_and_chi2():
    assert gate1.t_quantile(0.975, 3) == pytest.approx(3.182)
    assert gate1.t_quantile(0.95, 10) == pytest.approx(1.812)
    assert gate1.t_quantile(0.95, 1e9) == pytest.approx(1.645, abs=1e-6)
    assert 1.645 < gate1.t_quantile(0.95, 45) < 1.697
    # chi-squared survival: known values
    assert gate1.chi2_sf(7.815, 3) == pytest.approx(0.05, abs=2e-4)
    assert gate1.chi2_sf(3.841, 1) == pytest.approx(0.05, abs=2e-4)
    assert gate1.chi2_sf(0.0, 4) == 1.0
    assert gate1.chi2_sf(40.0, 3) < 1e-7


def test_equivalence_is_not_the_absence_of_a_difference():
    wide = gate1.interval(0.0, 0.03, 3)  # no significant difference, but no equivalence either
    assert gate1.verdict(wide, 0.03) == "inconclusive"
    narrow = gate1.interval(0.01, 0.004, 10)
    assert gate1.verdict(narrow, 0.03) == "equivalent"
    far = gate1.interval(0.08, 0.01, 10)
    assert gate1.verdict(far, 0.03) == "different"
    assert gate1.dilute_verdict(gate1.interval(0.043, 0.005, 10), 0.05) == "inconclusive"
    assert gate1.dilute_verdict(gate1.interval(0.020, 0.005, 10), 0.05) == "within"
    assert gate1.dilute_verdict(gate1.interval(-0.06, 0.001, 10), 0.05) == "outside"


def _rows(model, D, dW, K, slope, se, rhos=(0.005, 0.01, 0.02), reps=4, N=1000, seed=0, offset=0.0, neff=500.0):
    """Synthetic collected MC rows: K_app/K - 1 = offset + slope rho + noise."""
    rng = np.random.default_rng(seed)
    out = []
    for rho in rhos:
        for r in range(reps):
            y = offset + slope * rho + rng.normal(0, se * math.sqrt(reps))
            f = 0.02
            out.append({"run": f"{model}_rho{rho}_N{N}_mc_r{r}", "model": model, "D": D, "dW": dW, "rho": rho, "N": N,
                        "K_db": K, "K_comb": K * (1 + y), "K_rel_dev": y, "K_comb_sem": K * se * math.sqrt(reps),
                        "n_eff": neff, "n_eff_block": neff, "plateau": True, "equil_z": 0.1, "sem_ratio": 1.0,
                        "P": rho * (1 - 4.4 * rho), "P_ideal_mixture": rho * (1 - f / 2), "S_kmin": 1 + f,
                        "S_ideal": 1 + f, "f_units": f, "homogeneous": True})
    return out


def test_design_extrapolation_recovers_the_intercept():
    rows = _rows("D3_dW7", 3, 7.0, 2.69, slope=4.5, se=0.003, offset=0.0, seed=1)
    pooled = gate1.pool_all(rows)
    d = gate1.extrapolate("D3_dW7", pooled, {})
    assert abs(d["intercept"]["est"]) < 4 * d["intercept"]["se"]
    assert d["slope"]["est"] == pytest.approx(4.5, abs=4 * d["slope"]["se"])
    assert d["verdict"] == "equivalent"
    # a model whose realised K is 6 % off is not accepted
    bad = gate1.pool_all(_rows("D3_dW9", 3, 9.0, 2.69, slope=4.5, se=0.003, offset=0.06, seed=2))
    assert gate1.extrapolate("D3_dW9", bad, {})["verdict"] == "different"


def test_barrier_matching_needs_every_pair_equivalent():
    rows = []
    for k, b in enumerate(gate1.BARRIERS):
        rows += _rows(f"D2_dW{b:g}", 2, b, 1.056, slope=4.0, se=0.003, seed=10 + k)
    m = gate1.barrier_matching(gate1.pool_all(rows), 2, 0.01)
    assert len(m["pairs"]) == 6 and m["passed"]
    # one barrier 8 % off: chi-squared rejects, and its pairs are not equivalent
    rows = [r for r in rows if r["model"] != "D2_dW9"] + _rows("D2_dW9", 2, 9.0, 1.056, 4.0, 0.003, seed=20, offset=0.08)
    m = gate1.barrier_matching(gate1.pool_all(rows), 2, 0.01)
    assert not m["passed"] and m["chi2_p"] < 1e-3
    # noisy data: no significant difference, yet matching is NOT shown
    rows = []
    for k, b in enumerate(gate1.BARRIERS):
        rows += _rows(f"D2_dW{b:g}", 2, b, 1.056, slope=4.0, se=0.02, seed=30 + k)
    m = gate1.barrier_matching(gate1.pool_all(rows), 2, 0.01)
    assert not m["passed"]


def test_convergence_flags():
    r = _rows("D4_dW9", 4, 9.0, 6.9, 4.0, 0.003, rhos=(0.01,), reps=2)[0]
    assert gate1.convergence_of(r)["passed"]
    assert not gate1.convergence_of(dict(r, n_eff=150))["passed"]
    assert not gate1.convergence_of(dict(r, n_eff_block=150))["passed"]
    assert not gate1.convergence_of(dict(r, equil_z=4.0))["passed"]
    assert not gate1.convergence_of(dict(r, sem_ratio=3.0))["passed"]
    old = {k: v for k, v in r.items() if k not in ("equil_z", "sem_ratio")}
    assert "equilibration not evaluated" in gate1.convergence_of(old)["reasons"]


def test_the_whole_evaluation_on_synthetic_families():
    """Every family exact and well sampled: design and matching pass; rho*
    0.005 is dilute, 0.02 is not (its expected deviation is ~8 %), and the
    recommendation waits for a finite-size series."""
    coeffs = json.load(open(os.path.join(PIPE, "models", "virial_mixture.json")))["models"]
    rows = []
    k = 0
    for D in gate1.FAMILIES:
        for b in gate1.BARRIERS:
            mid = f"D{D}_dW{b:g}"
            B = coeffs[mid]
            K = B["K_design"]
            for rho in gate1.FIT_DENSITIES:
                th = virial.associating_gas(K, B, rho)
                rr = _rows(mid, D, b, K, 0.0, 0.002, rhos=(rho,), seed=k, offset=th["K_app_over_K"] - 1)
                for r in rr:
                    zi = r["P_ideal_mixture"] / rho
                    r["P"] = rho * zi * th["Z_over_ideal"]
                    r["S_kmin"] = th["S0"]
                rows += rr
                k += 1
    g = gate1.evaluate(rows, {}, coeffs, {"dt": 5e-5}, True)
    assert all(d["verdict"] == "equivalent" for d in g["design"].values())
    assert all(m["passed"] for m in g["matching"].values())
    v = {(sp["D"], sp["rho"]): sp["verdict"] for sp in g["statepoints"]}
    assert v[(3, 0.005)] == "accepted (dilute)"
    assert v[(3, 0.02)] == "accepted (finite-density sensitivity)"
    assert g["recommendation"]["D3"]["density"] in (0.01, 0.005)
    assert not g["recommendation"]["D3"]["size_validated"]
    assert not g["ready_for_stage2"]  # no finite-size series yet


def test_associating_gas_ideal_limit_and_slope():
    zero = {"B_MM": 0.0, "B_MD": 0.0, "B_DD": 0.0}
    K, rho = 2.7, 0.01
    a = virial.associating_gas(K, zero, rho)
    assert a["K_app_over_K"] == pytest.approx(1, abs=1e-10)
    assert a["Z_over_ideal"] == pytest.approx(1, abs=1e-10)
    assert a["S0"] == pytest.approx(1 + a["f_units"], rel=1e-6)  # ideal mixture: S(0) = 1 + f_units
    B = {"B_MM": -4.17, "B_MD": -10.2, "B_DD": -28.3}
    s = virial.species(K, B, rho)
    assert s["rho_M"] + 2 * s["rho_D"] == pytest.approx(rho, rel=1e-12)
    lhs = math.log(s["rho_D"] / s["rho_M"] ** 2)
    rhs = math.log(K) + s["rho_M"] * (4 * B["B_MM"] - 2 * B["B_MD"]) + s["rho_D"] * (4 * B["B_MD"] - 2 * B["B_DD"])
    assert lhs == pytest.approx(rhs, abs=1e-10)
    # the limiting slope of K_app/K
    h = 1e-5
    slope = (virial.associating_gas(K, B, h)["K_app_over_K"] - 1) / h
    assert slope == pytest.approx(4 * B["B_MM"] - 2 * B["B_MD"], rel=2e-3)


def test_virial_monte_carlo_checks_the_quadrature():
    """The bound-pair sampler reproduces the design K and B_MM by an
    independent route (Monte Carlo against quadrature, within 4 SE)."""
    m = io.model(io.load_db(), "D3_dW7")
    r = virial.mixture_virials(m, n=200_000, n_dimers=20_000, seed=3)
    assert abs(r["K_mc"] - r["K_design"]) < 4 * r["K_mc_se"]
    assert abs(r["B_MM_mc"] - r["B_MM"]) < 4 * r["B_MM_mc_se"]
    assert r["B_MD"] < 0 and r["B_DD"] < r["B_MD"]


def test_committed_virial_coefficients_cover_the_models():
    v = json.load(open(os.path.join(PIPE, "models", "virial_mixture.json")))["models"]
    for D in gate1.FAMILIES:
        for b in gate1.BARRIERS:
            c = v[f"D{D}_dW{b:g}"]
            assert c["K_quadrature"] == pytest.approx(c["K_design"], rel=1e-9)
            assert abs(c["K_mc"] - c["K_design"]) < 4 * c["K_mc_se"]
            assert 3.6 < 4 * c["B_MM"] - 2 * c["B_MD"] < 3.9


def test_replica_consistency_is_calibrated_for_estimated_errors():
    """Consistent replicas whose errors are 15-dof estimates: the simulated
    p-values are ~uniform (about 1 % below 0.01), the naive chi-squared ones
    are not; a shifted replica is still detected."""
    rng = np.random.default_rng(5)
    p_sim, p_chi = [], []
    for _ in range(300):
        sig = rng.uniform(0.008, 0.02, 12)
        y = rng.normal(0.02, sig)
        s = sig * np.sqrt(rng.chisquare(15, 12) / 15)
        q, p = gate1.replica_consistency(y, s, samples=4000)
        p_sim.append(p)
        p_chi.append(gate1.chi2_sf(q, 11))
    assert np.mean(np.array(p_sim) < 0.05) < 0.09
    assert np.mean(np.array(p_chi) < 0.05) > np.mean(np.array(p_sim) < 0.05)
    y = np.full(8, 0.02)
    y[0] += 0.1
    assert gate1.replica_consistency(y, np.full(8, 0.01), samples=4000)[1] < 1e-3


def test_density_policies():
    sp = []
    for D, ok01 in [(2, True), (3, True), (4, False)]:
        for rho in (0.005, 0.01, 0.02):
            acc = rho == 0.005 or (rho == 0.01 and ok01)
            sp.append({"D": D, "rho": rho, "verdict": "accepted (dilute)" if acc else "not dilute", "design": True,
                       "matching": True, "converged": True, "homogeneous": True})
    per = gate1.recommend(sp, {}, "per-family")
    com = gate1.recommend(sp, {}, "common")
    assert [per[f]["density"] for f in ("D2", "D3", "D4")] == [0.01, 0.01, 0.005]
    assert [com[f]["density"] for f in ("D2", "D3", "D4")] == [0.005, 0.005, 0.005]
    assert com["D4"]["sensitivity_densities"] == [0.01, 0.02]
    assert not com["D2"]["size_validated"]  # no finite-size series given
    # the common density is fixed: a family not accepted at rho* = 0.005 gets none, the others keep 0.005
    sp[3]["verdict"] = "rejected"  # D3 at 0.005
    com = gate1.recommend(sp, {}, "common")
    assert [com[f]["density"] for f in ("D2", "D3", "D4")] == [0.005, None, 0.005]
    assert gate1.roles_for("common")[0.01] == "finite-density sensitivity"
    assert gate1.roles_for("per-family")[0.01] == "primary candidate"


def test_matching_targets_plan_replicas_without_changing_the_margin():
    import importlib.util
    spec = importlib.util.spec_from_file_location("stage1", os.path.join(io.PIPELINE, "stage1.py"))
    s1 = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(s1)
    val = {"matching": {"D4_rho0.005": {"rho": 0.005, "pairs": [
        {"a": "D4_dW7", "b": "D4_dW8", "est": -0.0088, "se": 0.011, "verdict": "inconclusive"},
        {"a": "D4_dW7", "b": "D4_dW9", "est": -0.01, "se": 0.008, "verdict": "equivalent"},
        {"a": "D4_dW6.5", "b": "D4_dW9", "est": 0.031, "se": 0.008, "verdict": "inconclusive"}]}}}
    t = s1.matching_targets(val)
    assert set(t) == {("D4_dW7", 0.005), ("D4_dW8", 0.005)}  # |d| beyond the margin: no target
    se = t[("D4_dW7", 0.005)]
    # with that error per state the expected upper bound sits below the unchanged margin with ~80 % power
    assert abs(0.0088 + (gate1.t_quantile(0.95, 15) + 0.84) * se * math.sqrt(2) - gate1.MARGINS["match"]) < 1e-12


def test_the_validation_methodology_is_frozen():
    """Frozen on 2026-12-21 (final Stage-1 gate): any change of a criterion,
    margin, the block-error inflation or the production density must be a
    deliberate, documented change that also updates this test."""
    assert gate1.METHODOLOGY == "2026-12-21 final (frozen)"
    assert gate1.FIXED_INFLATION == 1.0926
    assert gate1.MARGINS == {"design": 0.03, "match": 0.03, "dilute": 0.05, "finite_size": 0.03}
    assert gate1.CONVERGENCE == {"min_neff": 200, "equil_z": 3.0, "replica_p": 0.01, "sem_ratio": 2.0}
    assert gate1.HOMOGENEITY == {"factor": 2.0, "s_virial_tol": 0.15}
    assert gate1.PRODUCTION_DENSITY == 0.005
    assert gate1.FIT_DENSITIES == (0.005, 0.01, 0.02)


def test_the_fixed_inflation_is_used_and_the_recomputed_one_reported():
    rows = _rows("D2_dW7", 2, 7, 1.05, 3.7, 0.004, rhos=(0.005,), reps=6, seed=3)
    raw = gate1.pool_all(rows)[("D2_dW7", 0.005, 1000)]
    fixed = gate1.pool_all(rows, gate1.FIXED_INFLATION)[("D2_dW7", 0.005, 1000)]
    # the larger errors make the replica test more lenient and the pooled interval wider
    assert fixed["replica_p"] >= raw["replica_p"]
    assert fixed["y"]["se"] >= raw["y"]["se"]
