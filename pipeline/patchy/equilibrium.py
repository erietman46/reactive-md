"""Equilibrium composition, structure and dilute-gas checks (MC and MD runs).

Composition: N_D = number of bonded pairs at a cutoff (the primary cutoff is
the PMF barrier top r_t, the same boundary as K = 2 pi int_0^{r_t} r^2 e^{-w});
N_M = N - 2 N_D when no unit has more than one partner (checked: multi_bonded).
Two dimer measures are reported separately:
  * f_units = 2 N_D / N          (fraction of monomer UNITS in dimers),
  * x_D = N_D / (N_M + N_D)      (dimer fraction of the PARTICLES).
K estimators: naive V<N_D>/<N_M>^2 and combinatorial V<N_D>/<N_M(N_M-1)>
(exact for the finite canonical ideal monomer-dimer mixture).

Bond-definition sensitivity: for each cutoff r_c the measured K(r_c) is
compared with the PMF integral 2 pi int_0^{r_c} r^2 e^{-w} dr of the
database profile. Inside the barrier region the dependence on r_c is weak
(e^{-w} is small at the barrier top); beyond r_h, open-pair contacts enter.
"""

from __future__ import annotations

import math
import os

import numpy as np

from . import io
from .stats import block_average, poisson_upper, statistical_inefficiency


def _samples(run_dir):
    """(array, columns, kind) from mc_samples.bin or bonds.bin."""
    x, cols = io.series(run_dir, "mc_samples")
    if x is not None:
        return x, cols, "mc"
    x, cols = io.series(run_dir, "bonds")
    return x, cols, "md"


def k_profile(model, cutoffs, T=1.0):
    """K(r_c) = 2 pi int_0^{r_c} r^2 e^{-w} dr of the model for each cutoff
    (the same orientation quadrature as the database)."""
    from . import models, potential
    p = model["params"]
    pp = potential.Params(eps_b=p["eps_b"], u_h=p["u_h"], r_b=p["r_b"], r_h=p["r_h"], r_c=p["r_c"],
                          theta_in_deg=p["theta_in_deg"], theta_out_deg=p["theta_out_deg"])
    return [float(models.K_at(pp, T, rc)) for rc in cutoffs]


def composition(run_dir, model=None, skip_fraction=0.0):
    x, cols, kind = _samples(run_dir)
    if x is None:
        return {"error": "no samples"}
    cfg = io.read_json(os.path.join(run_dir, "config.json"))
    N = cfg["n"]
    V = N / cfg["density"]
    if kind == "md":
        res = io.read_json(os.path.join(run_dir, "results.json"))
        t0 = res["time"] - res["production_time"]
        x = x[(x[:, 0] >= t0 - 1e-12) & (x[:, 0] <= res["time"] + 1e-9)]  # rows of an unfinished continuation: out
    else:
        x = x[int(skip_fraction * len(x)):]
    cut_cols = [c for c in cols if c.startswith("pairs_r<")]
    cutoffs = [float(c.split("<")[1]) for c in cut_cols]
    out = {"run": run_dir, "kind": kind, "N": N, "V": V, "samples": len(x), "cutoffs": cutoffs, "by_cutoff": []}
    if len(x) < 2:
        out["error"] = "too few samples"
        return out
    for c, rc in zip(cut_cols, cutoffs):
        nd = io.column(x, cols, c)
        nm = N - 2 * nd
        ba = block_average(nd)
        g = statistical_inefficiency(nd)
        nmm = nm * (nm - 1)
        Kn = V * nd.mean() / nm.mean() ** 2
        Kc = V * nd.mean() / nmm.mean()
        # error of K_comb from blocks of the ratio estimator
        kb = _block_ratio(nd, nmm, V)
        row = {
            "cutoff": rc, "N_D": ba["mean"], "N_D_sem": ba["sem"], "g": g, "n_eff": len(nd) / g,
            "n_eff_block": ba["n_eff"],
            "f_units": 2 * ba["mean"] / N, "x_D": ba["mean"] / (N - ba["mean"]),
            "K_naive": Kn, "K_comb": Kc, "K_comb_sem": kb, "plateau": ba["plateau_found"]}
        row.update(_convergence(nd, nmm, V, N, Kc, kb, ba))
        out["by_cutoff"].append(row)
    clus = [io.column(x, cols, f"clusters_{k}") for k in range(1, 9)]
    multi = io.column(x, cols, "multi_bonded")
    big = sum(clus[2:])
    n_eff = out["by_cutoff"][0]["n_eff"]
    out["clusters_mean"] = [float(c.mean()) for c in clus]
    out["multi_bonded_mean"] = float(multi.mean())
    out["frames_with_trimer_or_larger"] = int(np.sum(big > 0))
    # upper bound on the mean number of clusters > 2 per configuration: Poisson on the
    # count observed in n_eff independent configurations
    k_obs = int(round(float(big.sum()) * n_eff / len(big)))
    out["trimer_upper95_per_config"] = poisson_upper(k_obs) / n_eff
    out["trimer_upper95_per_unit"] = out["trimer_upper95_per_config"] / N
    out["single_bond_ok"] = bool(big.sum() == 0 and multi.sum() == 0)
    if model is not None:
        Kp = k_profile(model, cutoffs)
        for row, k in zip(out["by_cutoff"], Kp):
            row["K_pmf"] = k
            row["K_rel_dev"] = row["K_comb"] / k - 1
            row["K_z"] = (row["K_comb"] - k) / row["K_comb_sem"] if row["K_comb_sem"] > 0 else float("nan")
        out["K_database"] = model["K"]
    return out


def _convergence(nd, nmm, V, N, Kc, kb, ba):
    """Equilibration and error-stability diagnostics of K_comb:
    * equil_z: K_comb of the first against the second half of the production,
      in units of their combined (8-block ratio) error; a drift of the
      composition during production (incomplete equilibration) shows as
      |z| > 3;
    * sem_ratio: the 16-block ratio error of K_comb divided by the error that
      follows from the Flyvbjerg-Petersen plateau of N_D (delta method,
      dlnK/dN_D = 1/N_D + 2(2N_M - 1)/(N_M(N_M - 1))); two independent error
      estimates agree within a factor 2 when the blocks are long enough."""
    out = {"K_first": float("nan"), "K_second": float("nan"), "equil_z": float("nan"), "sem_ratio": float("nan")}
    h = len(nd) // 2
    if h >= 16:
        k1 = V * nd[:h].mean() / nmm[:h].mean()
        k2 = V * nd[h:2 * h].mean() / nmm[h:2 * h].mean()
        s1 = _block_ratio(nd[:h], nmm[:h], V, nblocks=8)
        s2 = _block_ratio(nd[h:2 * h], nmm[h:2 * h], V, nblocks=8)
        se = math.hypot(s1, s2)
        out.update({"K_first": float(k1), "K_second": float(k2),
                    "equil_z": float((k1 - k2) / se) if se > 0 else float("nan")})
    nd_m = ba["mean"]
    nm = N - 2 * nd_m
    if nd_m > 0 and nm > 1 and ba["sem"] > 0 and kb == kb:
        dl = 1 / nd_m + 2 * (2 * nm - 1) / (nm * (nm - 1))
        out["sem_ratio"] = float(kb / (Kc * dl * ba["sem"]))
    return out


def _block_ratio(nd, nmm, V, nblocks=16):
    n = len(nd) // nblocks
    if n < 2:
        return float("nan")
    vals = [V * nd[i * n:(i + 1) * n].mean() / nmm[i * n:(i + 1) * n].mean() for i in range(nblocks)]
    return float(np.std(vals, ddof=1) / math.sqrt(nblocks))


def structure(run_dir):
    """g(R) of the A sites, bonded-pair angle distributions, low-k S(k) and dispersion index."""
    p = os.path.join(run_dir, "results.json")
    if not os.path.exists(p):
        p = os.path.join(run_dir, "mc_results.json")
    res = io.read_json(p)
    st = res["structure"]
    if st["frames"] == 0:
        return {"error": "no structure frames"}
    N, L = st["n"], st["box_l"]
    rho = N / L ** 3
    dr = st["dr"]
    cnt = np.asarray(st["rdf_counts"], float)
    r = (np.arange(len(cnt)) + 0.5) * dr
    shell = 4 / 3 * math.pi * ((r + dr / 2) ** 3 - (r - dr / 2) ** 3)
    g = cnt / (st["frames"] * 0.5 * N * rho * shell)
    xi = np.asarray(st["xi_counts"], float)
    xb = -1 + (np.arange(len(xi)) + 0.5) * st["dxi"]
    nn = np.asarray(st["n1n2_counts"], float)
    sk = np.asarray(st["sk_sum"], float) / st["frames"]
    k = 2 * math.pi * np.arange(1, len(sk) + 1) / L
    return {"r": r.tolist(), "g": g.tolist(), "xi": xb.tolist(),
            "xi_pdf": (xi / max(xi.sum(), 1) / st["dxi"]).tolist(),
            "n1n2_pdf": (nn / max(nn.sum(), 1) / st["dxi"]).tolist(),
            "k": k.tolist(), "S_k": sk.tolist(), "dispersion_index": st["dispersion_sum"] / st["frames"],
            "frames": st["frames"]}


def homogeneity(struct, comp, theory_f_units=None):
    """Homogeneity test of a dilute monomer-dimer gas.

    Ideal mixture expectation for the centre-of-mass structure factor at low k:
    S(0) = <dN^2>/N over unit COMs. A dimer contributes two correlated units,
    so S(0) = 1 + f_units for an ideal mixture (unit counting). A droplet or
    condensation shows up as S(k_min) >> 1 + f_units and a dispersion index of
    sub-cell counts far above the ideal value. Flags are conservative and
    reported with the measured numbers for inspection."""
    f = comp["by_cutoff"][0]["f_units"] if theory_f_units is None else theory_f_units
    ideal = 1 + f
    sk = struct["S_k"]
    d = struct["dispersion_index"]
    return {"S_kmin": sk[0], "S_ideal": ideal, "S_ratio": sk[0] / ideal, "dispersion_index": d,
            "dispersion_ideal": ideal, "homogeneous": bool(sk[0] < 2.0 * ideal and d < 2.0 * ideal)}


def thermo_summary(run_dir):
    """Block-averaged energy, temperature, pressure and conservation diagnostics of an MD run."""
    x, cols = io.series(run_dir, "thermo")
    if x is None:
        return {"error": "no thermo"}
    res = io.read_json(os.path.join(run_dir, "results.json"))
    t0 = res["time"] - res["production_time"]
    x = x[(x[:, 0] >= t0 - 1e-12) & (x[:, 0] <= res["time"] + 1e-9)]
    if len(x) < 4:
        return {"error": "too few production rows"}
    c = lambda n: io.column(x, cols, n)  # noqa: E731
    E = c("E_tot")
    t = c("t")
    fit = np.polyfit(t - t[0], E, 1)
    out = {"rows": len(x), "duration": float(t[-1] - t[0])}
    for nm in ["E_pot", "T", "T_trans", "T_rot", "P_mol", "N_bonds"]:
        b = block_average(c(nm))
        out[nm] = {"mean": b["mean"], "sem": b["sem"]}
    N = res["n"]
    out["E_drift_per_unit_time_per_particle"] = float(fit[0] / N)
    out["E_fluct_rms_per_particle"] = float(np.std(E - np.polyval(fit, t - t[0])) / N)
    out["max_constraint_pos"] = float(np.max(c("constraint_pos")))
    out["max_constraint_vel"] = float(np.max(c("constraint_vel")))
    out["max_momentum"] = float(np.max(np.abs(x[:, [cols.index("p_x"), cols.index("p_y"), cols.index("p_z")]])))
    out["max_edge_energy"] = float(np.max(c("max_edge_energy")))
    return out
