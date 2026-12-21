"""The Stage-2 pilot planning (patchy/pilot2.py): tiling of MC states for
larger boxes, the extension rule, the finite-size comparison and the
production size."""

import math

import numpy as np

from patchy import pilot2

CRIT = {"min_events": 50, "min_tau": 20}


def test_tiling_copies_the_state_into_a_box_twice_as_long():
    rng = np.random.default_rng(1)
    L = 10.0
    s = {"box_l": L, "pos_a": (rng.random((5, 3)) * L).tolist(), "image": [[1, 0, -1]] * 5,
         "bond": rng.normal(size=(5, 3)).tolist(), "vel_a": [[1.0, 2.0, 3.0]] * 5, "vel_b": [[1.0, 2.0, 3.0]] * 5,
         "mech": {"m_a": 0.5}, "time": 12.0, "step": 7}
    t = pilot2.tile_state(s, 2)
    assert t["box_l"] == 2 * L and len(t["pos_a"]) == 40
    p = np.array(t["pos_a"])
    assert p.min() >= 0 and p.max() < 2 * L
    # every copy is the original shifted by a lattice vector of the small box
    q = np.array(s["pos_a"])
    for c in range(8):
        d = p[5 * c:5 * c + 5] - q
        assert np.allclose(d, d[0]) and np.allclose(d[0] / L, np.round(d[0] / L))
    assert t["bond"][:5] == s["bond"] and t["bond"][35:] == s["bond"]
    assert t["time"] == 0.0 and t["step"] == 0 and not np.any(t["vel_a"]) and t["mech"] == s["mech"]
    # the density is unchanged: (8 N / rho)^(1/3) = 2 (N / rho)^(1/3)
    rho = 5 / L ** 3
    assert abs((40 / rho) ** (1 / 3) - t["box_l"]) < 1e-12 * t["box_l"]


def test_tiling_prefers_an_mc_state_of_the_same_size():
    assert pilot2.tiling(1000, {1000: ["a"], 125: ["b"]}) == (1000, 1)
    assert pilot2.tiling(8000, {1000: ["a"]}) == (1000, 2)
    assert pilot2.tiling(4096, {512: ["a"], 1000: ["b"]}) == (512, 2)
    assert pilot2.tiling(3000, {1000: ["a"]}) is None


def test_equilibration_does_not_scale_with_tau_chem():
    t_eq, t_prod = pilot2.durations(4582.0, 28.2, tiled=False)
    assert t_eq == max(200.0, 282.0) and t_prod == 5 * 4582.0
    t_eq, t_prod = pilot2.durations(100.0, 28.2, tiled=True)
    assert t_eq == 1000.0 and t_prod == 2000.0


def state(T=2000.0, reps=4, nf=80, nd=80, lag=1.0, tau=50.0, eta=(1.0, 0.05), lam=(2.0, 0.1)):
    return {"duration_total": T * reps, "replicas": reps, "stable_lag": lag, "stable_events": [nf, nd],
            "tau_chem_stable": tau, "kinetics": {"tau_chem_resolved": False},
            "transport": {"eta": {"value": eta[0], "sem": eta[1], "converged": True},
                          "lambda": {"value": lam[0], "sem": lam[1], "converged": True}}}


def test_a_resolved_state_is_not_extended():
    needs, T = pilot2.extension_needs(state(), CRIT)
    assert needs == [] and T == 2000.0


def test_each_unmet_requirement_asks_for_its_own_length():
    needs, T = pilot2.extension_needs(state(nf=20, tau=200.0, eta=(1.0, 0.2)), CRIT)
    got = dict((r.split()[0], t) for r, t in needs)
    assert math.isclose(got["stable"], T * 50 / 20)
    assert math.isclose(got["run/tau_chem"], 20 * 200.0)
    assert math.isclose(got["eta:"], T * (0.2 / 0.10) ** 2)
    new = pilot2.extended_production(T, needs)
    assert new == math.ceil(min(8 * T, 1.3 * max(t for _, t in needs)) / 100) * 100
    assert pilot2.extended_production(30.0, [("x", 1e6)]) == 240.0  # max_factor, not exceeded by rounding
    # no plateau of the rates, no tau_chem, no Green-Kubo plateau: doubling
    e = state(lag=None, tau=float("nan"))
    e["transport"]["eta"]["converged"] = False
    needs, T = pilot2.extension_needs(e, CRIT)
    assert len(needs) == 3 and all(t == 2 * T for _, t in needs)
    assert pilot2.extended_production(T, needs) == math.ceil(1.3 * 2 * T / 100) * 100


def test_the_size_series_is_held_to_the_precision_of_its_comparison():
    e = state(eta=(1.0, 0.05))
    assert pilot2.extension_needs(e, CRIT)[0] == []
    needs, _ = pilot2.extension_needs(e, CRIT, size_state=True)
    assert [r.split()[0] for r, _ in needs] == ["eta:", "lambda:"]
    assert 0.02 < pilot2.size_rel_target() < 0.04


def test_size_comparison_and_production_size():
    def q(v, rel, n=4):
        return {"value": v, "sem": v * rel, "n": n}
    ref = {k: q(1.0, 0.01) for k in pilot2.SIZE_QUANTITIES}
    same = {k: q(1.01, 0.01) for k in pilot2.SIZE_QUANTITIES}
    noisy = {k: q(1.0, 0.2) for k in pilot2.SIZE_QUANTITIES}
    off = dict(same, eta=q(1.3, 0.01))
    states = {("D2_dW7", 1000): ref, ("D2_dW7", 2000): same, ("D3_dW7", 1000): ref, ("D3_dW7", 2000): noisy,
              ("D4_dW7", 1000): ref, ("D4_dW7", 8000): off}
    c = pilot2.size_comparison(states, 1000)
    assert c["D2_dW7"]["verdict"] == "equivalent"
    assert c["D3_dW7"]["verdict"] == "inconclusive"
    assert c["D4_dW7"]["verdict"] == "different"
    assert c["D4_dW7"]["sizes"][8000]["eta"]["verdict"] == "different"
    assert pilot2.production_size(c, 2, 1000)[0] == 1000
    assert pilot2.production_size(c, 3, 1000)[0] is None
    assert pilot2.production_size(c, 4, 1000)[0] is None
    assert pilot2.production_size(c, 5, 1000) == (None, "no size series for D5")


def test_unresolved_pilots_are_not_compared():
    ref = {k: {"value": 1.0, "sem": 0.01, "n": 4} for k in pilot2.SIZE_QUANTITIES}
    off = {k: {"value": 2.0, "sem": 0.01, "n": 4} for k in pilot2.SIZE_QUANTITIES}
    states = {("D2_dW7", 1000): ref, ("D2_dW7", 8000): off}
    assert pilot2.size_comparison(states, 1000)["D2_dW7"]["verdict"] == "different"
    c = pilot2.size_comparison(states, 1000, resolved={("D2_dW7", 1000)})
    assert c["D2_dW7"]["verdict"] == "inconclusive" and c["D2_dW7"]["unresolved_pilots"] == [8000]
