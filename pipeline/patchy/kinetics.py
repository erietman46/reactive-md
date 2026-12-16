"""Reaction kinetics from MD runs (events.bin, bonds.bin, results.json).

Convention (stated once, used everywhere):
    d rho_D / dt = k_f rho_M^2 - k_b rho_D,   K = k_f / k_b,
    rho_D = K rho_M^2 in equilibrium, isothermal relaxation 1/tau = k_b + 4 k_f rho_M.
The formation rate per unit volume is k_f rho_M^2 (pairs counted once, the
factor 2 of the identical-species pair count absorbed in K = 2 pi int r^2 e^{-w}).

Committed states (r_in, r_out) define events; the equilibrium bond (r < r_t)
defines composition. Estimators:

* k_b = (number of committed dissociations) / int N_bound dt;
* k_f = V (number of committed formations) / int N_M (N_M - 1) dt with
  N_M = N - 2 N_bound (finite-N pair counting);
* survival S(t) of bonds formed during the run (Kaplan-Meier, right-censored
  at the end; left-censored bonds excluded from S but counted in k_b);
* tau_chem from the N_D autocorrelation (integral and single-exponential fit);
* TST: the inward crossing flux of r_t per unit pair density; the
  transmission coefficient kappa = formations / inward crossings is an upper
  estimate of the dynamical correction (crossings are counted at the sampling
  interval and miss fast recrossings, so it is reported together with its
  sampling interval and compared with the analytic TST rate of the database).
"""

from __future__ import annotations

import math
import os

import numpy as np

from . import io
from .stats import acf_fft, kaplan_meier, poisson_upper, replica_ci


def load_events(run_dir):
    x, cols = io.series(run_dir, "events")
    if x is None:
        return None
    return {c: x[:, k] for k, c in enumerate(cols)}


def rates(run_dir, model=None):
    res = io.read_json(os.path.join(run_dir, "results.json"))
    b, bc = io.series(run_dir, "bonds")
    ev = load_events(run_dir)
    N = res["n"]
    V = res["volume"]
    out = {"run": run_dir, "N": N, "V": V}
    k = res["kinetics"]
    t = io.column(b, bc, "t")
    nb = io.column(b, bc, "committed_bound")
    # production part only: times after the start of the production stage
    t0 = res["time"] - res["production_time"]
    sel = t >= t0 - 1e-12
    t, nb = t[sel], nb[sel]
    if len(t) < 2:
        out["error"] = "no production samples"
        return out
    T = t[-1] - t[0]
    nm = N - 2 * nb
    bound_time = float(np.trapezoid(nb, t))
    pair_time = float(np.trapezoid(nm * (nm - 1), t))
    m_ev = (ev["t"] >= t0 - 1e-12) if ev is not None else None
    nf = int(np.sum(ev["kind"][m_ev] == 1)) if ev is not None else 0
    nd = int(np.sum(ev["kind"][m_ev] == -1)) if ev is not None else 0
    out.update({"duration": T, "formations": nf, "dissociations": nd, "bound_time": bound_time,
                "mean_bound": bound_time / T})
    out["kb"] = nd / bound_time if bound_time > 0 else float("nan")
    out["kf"] = V * nf / pair_time if pair_time > 0 else float("nan")
    # Poisson relative errors (events are nearly independent for well separated reactions)
    out["kb_rel_err"] = 1 / math.sqrt(nd) if nd else float("inf")
    out["kf_rel_err"] = 1 / math.sqrt(nf) if nf else float("inf")
    if nd == 0:
        out["kb_upper95"] = poisson_upper(0) / bound_time if bound_time > 0 else float("inf")
    out["K_kin"] = out["kf"] / out["kb"] if out["kb"] > 0 else float("nan")
    # equilibrium composition at the primary (r_t) definition
    pairs = b[sel][:, 1]
    nm_eq = N - 2 * pairs
    out["K_eq_rt"] = float(V * pairs.mean() / np.mean(nm_eq * (nm_eq - 1)))
    out["K_eq_committed"] = float(V * nb.mean() / np.mean(nm * (nm - 1)))
    # detailed balance: formations ~ dissociations in a stationary run
    out["detailed_balance"] = {"formations": nf, "dissociations": nd,
                               "z": (nf - nd) / math.sqrt(nf + nd) if nf + nd else 0.0}
    # survival of bonds formed in the run
    if ev is not None:
        kind = ev["kind"][m_ev]
        life = ev["lifetime"][m_ev]
        left = ev["left_censored"][m_ev] > 0.5
        rows = ((kind == -1) | (kind == 0)) & ~left
        if rows.sum():
            ts, S = kaplan_meier(life[rows], kind[rows] == -1)
            out["survival"] = {"t": ts.tolist(), "S": S.tolist()}
            # restricted mean lifetime
            out["lifetime_rmean"] = float(np.sum(np.diff(np.concatenate([ts, [ts[-1]]])) * S))
            obs = life[rows & (kind == -1)]
            if len(obs):
                out["lifetime_mean_observed"] = float(obs.mean())
                out["lifetime_cv"] = float(obs.std() / obs.mean()) if obs.mean() > 0 else float("nan")
            rec = ev["recrossings"][m_ev][rows]
            out["recrossings_per_bond"] = float(rec.mean())
    # barrier-top crossing flux and transmission
    tt = k["tracked_time"]
    out["crossings_in"] = k["crossings_in"]
    out["crossings_out"] = k["crossings_out"]
    if pair_time > 0:
        out["kf_crossing"] = V * k["crossings_in"] / pair_time
        out["crossing_tracked_time"] = tt
    out["kappa_upper"] = nf / k["crossings_in"] if k["crossings_in"] else float("nan")
    out["kinetics_sampling_interval"] = res["dt"] * io.read_json(os.path.join(run_dir, "config.json"))["sampling"]["kinetics_every"]
    # relaxation time from the N_D autocorrelation (primary definition)
    out["tau_chem"] = tau_chem(t, pairs)
    out["tau_chem_committed"] = tau_chem(t, nb)
    rhoM = nm_eq.mean() / V
    if np.isfinite(out["kf"]) and np.isfinite(out["kb"]):
        out["tau_chem_rates"] = 1.0 / (out["kb"] + 4 * out["kf"] * rhoM)
    if model is not None:
        out["kf_tst_site"] = model["tst"]["kf_tst_site"]
        out["kappa_vs_tst"] = out["kf"] / model["tst"]["kf_tst_site"] if np.isfinite(out["kf"]) else float("nan")
        out["K_database"] = model["K"]
    return out


def tau_chem(t, n):
    """Integral and exponential-fit relaxation time of the composition fluctuations."""
    n = np.asarray(n, float)
    if len(n) < 16 or n.var() == 0:
        return {"integral": float("nan"), "fit": float("nan"), "resolved": False}
    dt = float(np.median(np.diff(t)))
    c = acf_fft(n)
    first_neg = np.argmax(c <= 0) if np.any(c <= 0) else len(c)
    integral = float(np.trapezoid(c[:first_neg], dx=dt))
    m = (c > 0.05) & (c < 0.9)
    m[first_neg:] = False
    if m.sum() >= 3:
        lags = np.arange(len(c))[m] * dt
        slope = np.polyfit(lags, np.log(c[m]), 1)[0]
        fit = float(-1 / slope) if slope < 0 else float("nan")
    else:
        fit = float("nan")
    T = t[-1] - t[0]
    return {"integral": integral, "fit": fit, "run_over_tau": T / integral if integral > 0 else 0.0,
            "resolved": bool(integral > 0 and T / integral >= 20)}


def combine(rate_list):
    """Pool replicas: total events over total exposure, plus the replica spread."""
    tot = {k: sum(r.get(k, 0) for r in rate_list) for k in ["formations", "dissociations", "bound_time"]}
    out = {"replicas": len(rate_list), **tot}
    for key in ["kf", "kb", "K_kin", "K_eq_rt", "K_eq_committed", "kappa_vs_tst", "lifetime_rmean"]:
        out[key] = replica_ci([r.get(key) for r in rate_list])
    out["tau_chem"] = replica_ci([r["tau_chem"]["integral"] for r in rate_list if "tau_chem" in r])
    out["tau_chem_rates"] = replica_ci([r.get("tau_chem_rates") for r in rate_list])
    out["tau_chem_resolved"] = all(r.get("tau_chem", {}).get("resolved", False) for r in rate_list)
    out["kb_pooled"] = tot["dissociations"] / tot["bound_time"] if tot["bound_time"] else float("nan")
    out["detailed_balance_z"] = ((tot["formations"] - tot["dissociations"]) /
                                 math.sqrt(tot["formations"] + tot["dissociations"])
                                 if tot["formations"] + tot["dissociations"] else 0.0)
    return out


def intermittent(res):
    it = res["intermittent"]
    o = np.asarray(it["overlap"], float)
    nrm = np.asarray(it["norm"], float)
    with np.errstate(invalid="ignore", divide="ignore"):
        c = np.where(nrm > 0, o / nrm, np.nan)
    return np.arange(len(c)) * it["spacing"], c


def classify(model_rates, min_events=50, min_run_over_tau=20):
    """Stage-2 resolution class of a model/state."""
    ev = min(model_rates.get("formations", 0), model_rates.get("dissociations", 0))
    tau_ok = model_rates.get("tau_chem_resolved", False)
    if ev >= min_events and tau_ok:
        return "resolved"
    if ev >= 10:
        return "marginal"
    if ev > 0:
        return "rare-events"
    return "unresolved"

