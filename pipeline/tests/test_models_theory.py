"""Model database, equilibrium theory, statistics and the scattering
collision integrals."""

import math

import numpy as np
import pytest

from patchy import io, models, potential as P, theory, stats, collision

DB = io.load_db()


def test_every_model_is_valid_and_K_is_constant_within_each_family():
    fams = {}
    for m in DB["models"]:
        assert m["checks"]["valid"], m["id"]
        assert abs(m["K"] / m["K_target"] - 1) < 1e-6, m["id"]
        assert m["checks"]["quadrature_rel_dK"] < 1e-7
        fams.setdefault(m["family_D"], []).append(m)
    assert len(fams) == 6
    for D, ms in fams.items():
        K = [m["K"] for m in ms]
        assert max(K) / min(K) - 1 < 2e-6, D
        assert sorted(m["dW_target"] for m in ms) == [6.5, 7.0, 8.0, 9.0]
        for m in ms:
            assert abs(m["dW_assoc"] - m["dW_target"]) < 1e-6


def test_reference_K_values_of_the_plan():
    plan = {1: 0.4187, 2: 1.0561, 3: 2.6921, 4: 6.9162, 5: 17.8759, 6: 46.4263}
    for D, K in plan.items():
        assert DB["families"][f"D{D}"]["K"] == pytest.approx(K, abs=6e-5)


def test_the_database_K_is_reproduced_from_its_parameters():
    m = io.model(DB, "D3_dW8")
    p = P.Params(eps_b=m["params"]["eps_b"], u_h=m["params"]["u_h"])
    o = models.observables(p)
    assert o.K == pytest.approx(m["K"], rel=1e-9)
    assert o.dW == pytest.approx(8.0, abs=1e-8)


def test_ideal_composition_identities():
    for K in [0.4, 2.7, 46]:
        for rho in [0.005, 0.05]:
            c = theory.composition(K, rho)
            assert c["rho_M"] + 2 * c["rho_D"] == pytest.approx(rho, rel=1e-12)
            assert c["rho_D"] == pytest.approx(K * c["rho_M"] ** 2, rel=1e-10)
    # the plan's example: D = 5, rho = 0.01 -> 21.84 % of the units in dimers
    assert theory.composition(17.8759, 0.01)["f_units_in_dimers"] == pytest.approx(0.2184, abs=5e-5)


def test_finite_N_combinatorial_estimator_is_exact_for_the_ideal_mixture():
    K, N, V = 2.692, 1000, 1000 / 0.01
    f = theory.composition_finite_n(K, N, V)
    est = theory.K_estimators(N, V, f["N_D"], f["N_M"], f["N(N_M-1)"] if "N(N_M-1)" in f else f["N_M(N_M-1)"])
    assert est["K_comb"] == pytest.approx(K, rel=1e-10)
    assert est["K_naive"] != pytest.approx(K, rel=1e-4)  # the naive estimator is biased at finite N
    # small systems: the finite-N fraction differs from the thermodynamic limit
    f8 = theory.composition_finite_n(K, 8, 8 / 0.01)
    assert f8["f_units_in_dimers"] < theory.composition(K, 0.01)["f_units_in_dimers"]


def test_relaxation_and_bulk_moduli():
    m = io.model(DB, "D3_dW7")
    mix = theory.mixture_thermo(m["K"], 0.01, m["thermo"]["dU_rxn"], m["thermo"]["dCv_rxn"])
    assert mix["KS_frozen"] > mix["KS_equilibrium"] > 0
    assert mix["cv_equilibrium"] > mix["cv_frozen"]
    kf, kb = 0.006, 0.006 / m["K"]
    tT = theory.relaxation_isothermal(kf, kb, mix["rho_M"])
    assert tT == pytest.approx(1 / (kb + 4 * kf * mix["rho_M"]))
    # NVE: the released bond energy heats the gas, which favours dissociation: faster relaxation
    assert theory.relaxation_nve(tT, mix, m["thermo"]["dU_rxn"]) < tT


def test_block_average_on_an_ar1_series():
    rng = np.random.default_rng(0)
    phi, n = 0.95, 400000
    e = rng.normal(size=n)
    x = np.empty(n)
    x[0] = 0
    for k in range(1, n):
        x[k] = phi * x[k - 1] + e[k]
    exact = math.sqrt((1 / (1 - phi ** 2)) * (1 + phi) / (1 - phi) / n)
    b = stats.block_average(x)
    assert b["plateau_found"]
    assert b["sem"] == pytest.approx(exact, rel=0.2)
    g = stats.statistical_inefficiency(x)
    assert g == pytest.approx((1 + phi) / (1 - phi), rel=0.15)


def test_kaplan_meier_and_poisson_bound():
    rng = np.random.default_rng(1)
    life = rng.exponential(2.0, size=20000)
    cens = rng.uniform(0, 6, size=life.size)
    obs = life <= cens
    t, S = stats.kaplan_meier(np.minimum(life, cens), obs)
    for tt in [0.5, 1, 2, 3]:
        k = np.searchsorted(t, tt) - 1
        assert S[k] == pytest.approx(math.exp(-tt / 2), abs=0.02)
    assert stats.poisson_upper(0) == pytest.approx(2.9957, rel=1e-4)
    assert stats.poisson_upper(10) == pytest.approx(17.0, rel=0.02)


def test_collision_integrals_of_full_LJ_match_the_neufeld_fits():
    om, red = collision.omega_integrals(collision.lj, 1.0, 1.0, b_max=6.0, ng=32, nb=300)
    assert red[(2, 2)] == pytest.approx(theory.omega22(1.0), rel=2e-3)
    assert red[(1, 1)] == pytest.approx(theory.omega11(1.0), rel=3e-3)


def test_hard_sphere_limit_of_the_collision_integrals():
    # a steep repulsive power law approaches the hard sphere: Omega* -> 1
    phi = lambda r: np.where(r < 1.5, (1.0 / r) ** 96 - 1.5 ** -96, 0.0)  # noqa: E731
    om, red = collision.omega_integrals(phi, 1.0, 1.0, b_max=1.5, ng=24, nb=300)
    assert red[(2, 2)] == pytest.approx(1.0, abs=0.03)
    assert red[(1, 1)] == pytest.approx(1.0, abs=0.03)


def test_monatomic_eucken_relation_of_the_reference():
    t = collision.transport(collision.lj, 1.0, 1.0, b_max=6.0, ng=24, nb=200)
    assert t["lambda_1"] == pytest.approx(15 / 4 * t["eta_1"], rel=1e-12)
    ce = theory.chapman_enskog_lj(1.0)
    assert ce["lambda_trans"] == pytest.approx(15 / 4 * ce["eta0"], rel=1e-12)
