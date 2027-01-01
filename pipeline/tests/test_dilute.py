"""The dilute-gas check (patchy/dilute.py): scattering, the trajectory Monte
Carlo first approximation and the mixture formula."""

import math

import numpy as np
import pytest

from patchy import collision, dilute as dl


def test_two_independent_scattering_codes_agree_on_the_cross_sections():
    # adaptive quadrature (dilute) vs a fine fixed grid (collision); at E = 0.5
    # (orbiting) the production grid nb = 600 of collision.py is 0.45 % off
    for E in (0.5, 2.0):
        q1, q2 = dl.cross_sections(dl.lj_ts(2.5), E)
        c1, c2 = collision.cross_sections(lambda r: collision.lj(r, 2.5), E, 2.5, nb=2400)
        assert q1 == pytest.approx(c1, rel=1e-3) and q2 == pytest.approx(c2, rel=1e-3)


def test_deflection_limits():
    phi = dl.lj_ts(2.5)
    assert dl.deflection(phi, 0.0, 1.0) == math.pi
    assert dl.deflection(phi, 2.6, 1.0) == 0.0  # outside the cutoff
    # high energy, small b: nearly hard-sphere backscattering
    assert dl.deflection(phi, 0.05, 200.0) > 2.9


def test_orbiting_only_below_the_critical_energy():
    assert dl.orbiting_b(dl.lj_full, 0.5) is not None
    assert dl.orbiting_b(dl.lj_full, 0.9) is None  # above E_c ~ 0.8 of LJ


def test_trajectory_monte_carlo_reproduces_the_sphere_result():
    # for spheres k = 8 T Omega11 / m exactly; Omega11* of the truncated LJ at T = 1
    r = dl.collision_mc(dl.point_body(), dl.point_body(), n_traj=6000, dt=1e-3, rng=np.random.default_rng(11))
    exact = 8 * 1.426227 * dl.hard_sphere_omega(1, 1, 1.0, 0.5)
    assert abs(r["k"] - exact) < 4 * r["k_se"]
    assert r["energy_error_max"] < 1e-3 and r["n_capped"] == 0


def test_first_approximation_formula_for_spheres():
    om11 = 1.4 * dl.hard_sphere_omega(1, 1, 1.0, 0.5)
    k = 8 * om11  # T = M = 1
    assert dl.first_approx_D({"m": k}, 1.0, {"m": 0.005}) == pytest.approx(3 / (8 * 0.005 * om11))


def test_mixture_formula():
    import dilute_check as dc
    pure = dc.mixture_D(17.0, 30.0, 40.0, 0.005, 0.0)
    assert pure["D_units"] == pytest.approx(3 / (0.005 * 17.0))
    dl_mix = dc.mixture_D(17.0, 30.0, 40.0, 0.005, 0.06)
    assert dl_mix["D_D"] < dl_mix["D_M"] and dl_mix["D_units"] < pure["D_units"]


def test_bodies():
    m = dl.monomer_body()
    assert m.M == 1.0 and m.I == pytest.approx(0.25) and m.sites.tolist() == [-0.5]
    d = dl.dimer_body()
    assert d.M == 2.0 and d.sites.tolist() == pytest.approx([-0.3, 0.3]) and d.I == pytest.approx(0.58)
