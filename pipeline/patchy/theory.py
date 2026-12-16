"""Dilute-gas theory of the reacting monomer-dimer gas 2M <=> D.

Reduced units: sigma_0 = epsilon_0 = m = k_B = 1; m is the mass of a
monomer unit (two sites of m/2), tau = sigma sqrt(m/epsilon).

Contents
--------
* Equilibrium composition (ideal) and its finite-N combinatorial form.
* Kinetics conventions: d rho_D/dt = k_f rho_M^2 - k_b rho_D, K = k_f/k_b,
  isothermal relaxation 1/tau_T = k_b + 4 k_f rho_M, and the relaxation at
  constant (U, V) (the NVE ensemble), where the reaction heat changes T.
* Ideal-mixture thermodynamics with the reaction (frozen and equilibrium
  heat capacities and adiabatic bulk moduli).
* Transport baselines: Chapman-Enskog for the Lennard-Jones monomer core
  (Neufeld et al. collision integrals; the patch is ignored), the
  Butler-Brokaw reactive thermal conductivity, and the chemical
  (Mandelstam-Leontovich) bulk viscosity.

The project's own derivations of the reactive transport coefficients were
not supplied with the implementation request: `reactive_transport_theory`
is the single place to put them; it currently returns the baselines
above, clearly labelled.
"""

from __future__ import annotations

import math

# -------------------------------------------------------------- composition


def composition(K: float, rho: float) -> dict:
    """Ideal dilute equilibrium. rho = rho_M + 2 rho_D; K = rho_D / rho_M^2.

    f_units_in_dimers = 2 rho_D / rho = 1 - 2 / (1 + sqrt(1 + 8 K rho)):
    the fraction of monomer UNITS incorporated in dimers.
    x_dimer_particles = rho_D / (rho_M + rho_D): the mole fraction of dimers
    among the particles (monomers + dimers).
    """
    if rho <= 0:
        return {"rho_M": 0.0, "rho_D": 0.0, "f_units_in_dimers": 0.0, "x_dimer_particles": 0.0, "n_particles": 0.0}
    f = 1.0 - 2.0 / (1.0 + math.sqrt(1.0 + 8.0 * K * rho))
    rd = 0.5 * f * rho
    rm = rho - 2 * rd
    return {"rho_M": rm, "rho_D": rd, "f_units_in_dimers": f,
            "x_dimer_particles": rd / (rm + rd), "n_particles": rm + rd}


def composition_finite_n(K: float, N: int, V: float, prob: bool = False):
    """Exact canonical distribution of the number of dimers N_D for N units
    in volume V in the ideal monomer-dimer model.

    Q(N_D) ~ (V K)^{N_D} / (N_M! N_D!) * V^{N_M}, N_M = N - 2 N_D, i.e.
    P(N_D) ∝ (K/V)^{N_D} / ((N - 2 N_D)! N_D!) (up to a common factor).
    Ratios: P(N_D+1)/P(N_D) = (K/V) N_M (N_M - 1) / (N_D + 1), so
    <N_D>/V = K <N_M (N_M - 1)>/V^2 in equilibrium: the combinatorial
    estimator of K for a finite system is K_n = V <N_D> / <N_M (N_M - 1)>.
    Returns <N_D>, <N_M>, <N_M (N_M-1)> (and P if prob).
    """
    logp = [0.0]
    nmax = N // 2
    for nd in range(nmax):
        nm = N - 2 * nd
        logp.append(logp[-1] + math.log(K / V) + math.log(nm * (nm - 1)) - math.log(nd + 1))
    m = max(logp)
    w = [math.exp(x - m) for x in logp]
    z = sum(w)
    P = [x / z for x in w]
    nd_mean = sum(i * p for i, p in enumerate(P))
    nm_mean = N - 2 * nd_mean
    nmm = sum((N - 2 * i) * (N - 2 * i - 1) * p for i, p in enumerate(P))
    out = {"N_D": nd_mean, "N_M": nm_mean, "N_M(N_M-1)": nmm,
           "f_units_in_dimers": 2 * nd_mean / N}
    if prob:
        out["P"] = P
    return out


def K_estimators(N: int, V: float, nd_mean: float, nm_mean: float, nmm_mean: float | None = None):
    """K from simulation averages: the naive V<N_D>/<N_M>^2 and the
    finite-system combinatorial estimator V<N_D>/<N_M(N_M-1)>."""
    out = {"K_naive": V * nd_mean / nm_mean ** 2}
    if nmm_mean is not None and nmm_mean > 0:
        out["K_comb"] = V * nd_mean / nmm_mean
    return out


# --------------------------------------------------------------- kinetics


def relaxation_isothermal(kf: float, kb: float, rho_M_eq: float) -> float:
    """tau_T: linearised relaxation of rho_D at constant T and V."""
    return 1.0 / (kb + 4.0 * kf * rho_M_eq)


def mixture_thermo(K: float, rho: float, dU_rxn: float, dCv_rxn: float = 0.0, T: float = 1.0,
                   cv_M: float = 2.5) -> dict:
    """Ideal reacting mixture thermodynamics per unit volume.

    cv_M: heat capacity per monomer (3/2 translational + 1 rotational for a
    rigid linear two-site monomer). The dimer heat capacity is 2 cv_M +
    dCv_rxn (dCv_rxn = d dU_rxn/dT from K(T)). dU_rxn < 0 for association.

    The extent variable is rho_D (dimers per volume); at constant (T, V)
    d rho_D/d ln K = rho_D rho_M / (rho_M + 4 rho_D) (from rho_D = K rho_M^2
    with rho fixed). The van 't Hoff relation gives d ln K/dT = dU/T^2.
    """
    c = composition(K, rho)
    rm, rd = c["rho_M"], c["rho_D"]
    n = rm + rd
    dxi_dlnK = rd * rm / (rm + 4 * rd) if rm + 4 * rd > 0 else 0.0
    dxi_dT_V = dxi_dlnK * dU_rxn / T ** 2
    cv_frozen = rm * cv_M + rd * (2 * cv_M + dCv_rxn)   # per volume
    cv_eq = cv_frozen + dU_rxn * dxi_dT_V
    # pressure p = (rho_M + rho_D) T: dp/dT|_V,xi = n ; dp/dxi|_T,V = -T
    # adiabatic bulk moduli K_S = rho (dp/drho)_S. For the frozen mixture:
    #   K_S,f = n T (1 + n / cv_frozen)   [ideal gas with cv_f per volume]
    ks_frozen = n * T * (1.0 + n / cv_frozen)
    # equilibrium: at constant N (units), compression rho -> rho(1+e)
    ks_eq = _ks_equilibrium(K, rho, dU_rxn, dCv_rxn, T, cv_M)
    return {"rho_M": rm, "rho_D": rd, "n_particles": n, "cv_frozen": cv_frozen, "cv_equilibrium": cv_eq,
            "dxi_dT_V": dxi_dT_V, "dxi_dlnK": dxi_dlnK, "KS_frozen": ks_frozen, "KS_equilibrium": ks_eq,
            "cv_M": cv_M}


def _ks_equilibrium(K, rho, dU, dCv, T, cv_M, eps=1e-6):
    """Equilibrium adiabatic bulk modulus by numerical differentiation of the
    ideal reacting mixture: compress isentropically with the composition
    re-equilibrating (entropy per unit computed from the ideal mixture)."""

    def state(r, t):
        # K(t) from van 't Hoff with constant dCv: ln K(t) = ln K(T) + int dU(t')/t'^2
        dU_t = dU + dCv * (t - T)
        lnK = math.log(K) + (dU - dCv * T) * (1 / T - 1 / t) + dCv * math.log(t / T)
        c = composition(math.exp(lnK), r)
        return c, dU_t

    # The identity K_S = K_T + T (dp/dT)^2_V / cv (all equilibrium).
    def p_of(r, t):
        c, _ = state(r, t)
        return (c["rho_M"] + c["rho_D"]) * t

    h = eps
    kt = rho * (p_of(rho * (1 + h), T) - p_of(rho * (1 - h), T)) / (2 * h * rho)
    dpdT = (p_of(rho, T * (1 + h)) - p_of(rho, T * (1 - h))) / (2 * h * T)
    c = composition(K, rho)
    rm, rd = c["rho_M"], c["rho_D"]
    dxi_dlnK = rd * rm / (rm + 4 * rd)
    cv_eq = rm * cv_M + rd * (2 * cv_M + dCv) + dU * dxi_dlnK * dU / T ** 2
    return kt + T * dpdT ** 2 / cv_eq


def relaxation_nve(tau_T: float, mix: dict, dU_rxn: float) -> float:
    """Chemical relaxation time at constant (U, V): energy conservation
    turns the reaction heat into a temperature change,
    cv_frozen dT = -dU_rxn d rho_D, which shifts the equilibrium:
    1/tau_UV = (1/tau_T) [1 + (d rho_D,eq/dT)_V dU_rxn / cv_frozen]."""
    return tau_T / (1.0 + mix["dxi_dT_V"] * dU_rxn / mix["cv_frozen"])


# ------------------------------------------------------ Chapman-Enskog (LJ)


def omega22(Ts: float) -> float:
    """Neufeld, Janzen & Aziz (1972) fit of Omega^(2,2)* for the 12-6 LJ potential."""
    return (1.16145 * Ts ** -0.14874 + 0.52487 * math.exp(-0.77320 * Ts)
            + 2.16178 * math.exp(-2.43787 * Ts) - 6.435e-4 * Ts ** 0.14874 * math.sin(18.0323 * Ts ** -0.76830 - 7.27371))


def omega11(Ts: float) -> float:
    """Neufeld et al. (1972) fit of Omega^(1,1)*."""
    return (1.06036 * Ts ** -0.15610 + 0.19300 * math.exp(-0.47635 * Ts)
            + 1.03587 * math.exp(-1.52996 * Ts) + 1.76474 * math.exp(-3.89411 * Ts))


def chapman_enskog_lj(T: float = 1.0, m: float = 1.0, sigma: float = 1.0, rho: float | None = None) -> dict:
    """First Chapman-Enskog approximations for a dilute LJ gas (untruncated
    LJ collision integrals; the cut at 2.5 sigma changes them by ~1%).
    eta0 = (5/16) sqrt(pi m T) / (pi sigma^2 Omega22); lambda_tr = (15/4) eta0 / m;
    rho D = (3/8) sqrt(pi m T) ... -> D0 = (3/8) sqrt(pi T / m) / (pi sigma^2 n Omega11).
    The Eucken-type rotational contribution for the two-site monomer
    (2 rotational DOF) is lambda_rot ~ (rho D_self) c_rot = (n D0) * 1.
    """
    o22, o11 = omega22(T), omega11(T)
    eta0 = 5.0 / 16.0 * math.sqrt(math.pi * m * T) / (math.pi * sigma ** 2 * o22)
    lam_tr = 15.0 / 4.0 * eta0 / m
    out = {"eta0": eta0, "lambda_trans": lam_tr, "Omega22": o22, "Omega11": o11}
    nD = 3.0 / 8.0 * math.sqrt(math.pi * T / m) / (math.pi * sigma ** 2 * o11)  # n * D
    out["nD0"] = nD
    out["lambda_rot_eucken"] = nD * 1.0  # c_rot = k_B per monomer (2 rotational DOF / 2)
    if rho:
        out["D0"] = nD / rho
    return out


def butler_brokaw(dH: float, D_MD: float, n: float, x_M: float, x_D: float, T: float = 1.0) -> float:
    """Reactive (equilibrium-chemistry) thermal conductivity for 2M <=> D:
    lambda_R = (dH^2 / T^2) n D_MD x_M x_D / (x_M + 2 x_D)^2 (k_B = 1)."""
    return dH ** 2 / T ** 2 * n * D_MD * x_M * x_D / (x_M + 2 * x_D) ** 2


def chemical_bulk_viscosity(mix: dict, tau_UV: float) -> float:
    """Mandelstam-Leontovich: eta_V,chem = (K_S,frozen - K_S,equilibrium) tau,
    tau the chemical relaxation time at constant (S, V) ~ (U, V) to first order."""
    return (mix["KS_frozen"] - mix["KS_equilibrium"]) * tau_UV


def chemical_bulk_viscosity_omega(mix: dict, tau_UV: float, omega):
    """Frequency-dependent chemical bulk viscosity, Debye form
    eta_V(omega) = eta_V(0) / (1 + (omega tau)^2) (real part)."""
    e0 = chemical_bulk_viscosity(mix, tau_UV)
    return [e0 / (1.0 + (w * tau_UV) ** 2) for w in omega]


def reactive_transport_theory(model: dict, rho: float, kinetics: dict | None = None, D_MD: float | None = None,
                              T: float = 1.0) -> dict:
    """Theoretical predictions for one state point.

    model: an entry of the model database (needs K, dU_rxn, dCv_rxn).
    kinetics: measured {'kf','kb'} (else the database TST estimate with the
    transmission coefficient assumption is used and flagged).
    D_MD: monomer-dimer mutual diffusion coefficient (else the CE monomer value).
    """
    K = model["K"]
    th = model["thermo"]
    c = composition(K, rho)
    mix = mixture_thermo(K, rho, th["dU_rxn"], th["dCv_rxn"], T)
    ce = chapman_enskog_lj(T, rho=rho)
    if kinetics is None:
        kf = model["kinetics_estimate"]["kf_assumed"]
        src = "TST x assumed transmission (flagged)"
    else:
        kf = kinetics["kf"]
        src = "measured"
    kb = kf / K
    tauT = relaxation_isothermal(kf, kb, c["rho_M"])
    tauUV = relaxation_nve(tauT, mix, th["dU_rxn"])
    n = c["n_particles"]
    xM, xD = c["rho_M"] / n, c["rho_D"] / n
    Dmd = D_MD if D_MD is not None else ce["D0"] * rho / n
    lamR = butler_brokaw(th["dH_rxn"], Dmd, n, xM, xD, T)
    etaV = chemical_bulk_viscosity(mix, tauUV)
    return {"composition": c, "kinetics_source": src, "kf": kf, "kb": kb, "tau_T": tauT, "tau_UV": tauUV,
            "lambda_reactive_equilibrium": lamR, "eta_V_chemical": etaV, "mixture": mix,
            "chapman_enskog_monomer": ce,
            "note": "baseline theory (CE for LJ monomers, Butler-Brokaw, Mandelstam-Leontovich); "
                    "replace with the project's reactive-gas derivations when available"}
