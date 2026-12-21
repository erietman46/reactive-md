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
    out.update({"duration": T, "formations": nf, "dissociations": nd, "bound_time": bound_time, "pair_time": pair_time,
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
    # rates of stable bonds: bonds that survive at least a lag L
    if ev is not None:
        out["stable"] = stable_counts(ev, m_ev, t0, t[-1], t, nm, V)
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
    out["rho_M"] = float(rhoM)
    if np.isfinite(out["kf"]) and np.isfinite(out["kb"]):
        out["tau_chem_rates"] = 1.0 / (out["kb"] + 4 * out["kf"] * rhoM)
    if model is not None:
        out["kf_tst_site"] = model["tst"]["kf_tst_site"]
        out["kappa_vs_tst"] = out["kf"] / model["tst"]["kf_tst_site"] if np.isfinite(out["kf"]) else float("nan")
        out["K_database"] = model["K"]
    return out


STABLE_LAGS = (0.0, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 50.0, 100.0)


def stable_counts(ev, m_ev, t0, te, t, nm, V, lags=STABLE_LAGS):
    """Event counts and exposures of bonds that survive at least a lag L.

    Committed bonds formed in a dilute gas are of two kinds: collision
    complexes that break again within a few time units (a two-body encounter
    cannot lose the energy it gains in the well, except to rotation), and
    stabilised dimers that live for >> the collision time. The composition
    relaxes on the time scale of the second kind. For every lag L:
      n_f(L)  bonds formed in [t0, te - L] that survive >= L
      P(L)    integral over [t0, te - L] of N_M (N_M - 1)   (k_f(L) = V n_f / P)
      n_d(L)  dissociations of bonds older than L (bonds present at t0 count
              as old: their age is unknown but the run began >= 2 tau_UV after
              the start of the NVE equilibration)
      B(L)    time spent bound at an age >= L                (k_b(L) = n_d / B)
    K_kin(L) = k_f/k_b is compared with K_eq(L) = V (B/T) / <N_M (N_M - 1)>."""
    kind = ev["kind"][m_ev]
    life = ev["lifetime"][m_ev]
    tev = ev["t"][m_ev]
    left = ev["left_censored"][m_ev] > 0.5
    bonds = (kind == -1) | (kind == 0)
    inrun = bonds & ~left
    t_form = tev - life
    T = te - t0
    nmm = nm * (nm - 1.0)
    rows = []
    for L in lags:
        if L >= 0.5 * T:
            break
        nf = int(np.sum(inrun & (life >= L) & (t_form <= te - L + 1e-9)))
        cut = t <= te - L + 1e-9
        P = float(np.trapezoid(nmm[cut], t[cut])) if cut.sum() > 1 else 0.0
        nd = int(np.sum((kind == -1) & ((life >= L) | left)))
        B = float(np.sum(np.maximum(life[inrun] - L, 0.0)) + np.sum(life[bonds & left]))
        rows.append({"lag": float(L), "nf": nf, "P": P, "nd": nd, "B": B, "T": float(T),
                     "nmm_mean": float(np.trapezoid(nmm, t) / T)})
    return {"V": float(V), "rows": rows}


def stable_from_counts(c, rho_M=None):
    """Rates per lag from (pooled) counts, Poisson errors, and the plateau lag:
    the smallest lag beyond which k_f and k_b stay within max(10 %, 2 sigma)
    of their value at that lag up to 4 L."""
    V = c["V"]
    rows = []
    for r in c["rows"]:
        kf = V * r["nf"] / r["P"] if r["P"] > 0 else float("nan")
        kb = r["nd"] / r["B"] if r["B"] > 0 else float("nan")
        row = dict(r, kf=kf, kb=kb, kf_rel=1 / math.sqrt(r["nf"]) if r["nf"] else float("inf"),
                   kb_rel=1 / math.sqrt(r["nd"]) if r["nd"] else float("inf"))
        if r["nd"] == 0 and r["B"] > 0:
            row["kb_upper95"] = poisson_upper(0) / r["B"]
        if r["nf"] == 0 and r["P"] > 0:
            row["kf_upper95"] = V * poisson_upper(0) / r["P"]
        row["K_kin"] = kf / kb if kb and kb == kb and kb > 0 else float("nan")
        row["K_eq"] = V * (r["B"] / r["T"]) / r["nmm_mean"] if r["nmm_mean"] > 0 else float("nan")
        if rho_M is not None and kf == kf and kb == kb:
            rate = kb + 4 * kf * rho_M
            row["tau_chem"] = 1.0 / rate if rate > 0 else float("inf")  # no events at all: unbounded
        rows.append(row)
    # plateau: no excess young dissociations beyond L. The dissociations at
    # ages in [L, L') are nested in n_d(L); under a plateau they are Poisson
    # with mean k_b(L) (B(L) - B(L')), for every grid lag L' <= 4 L (at least
    # the next one). One-sided test at 5 %.
    plateau = None
    for i, r in enumerate(rows):
        if r["lag"] <= 0 or not (r["nf"] and r["nd"]):
            continue
        later = [q for q in rows[i + 1:] if q["lag"] <= 4 * r["lag"]] or rows[i + 1:i + 2]
        if not later:
            break
        ok = True
        for q in later:
            lost = r["nd"] - q["nd"]
            mu = r["kb"] * max(r["B"] - q["B"], 0.0)
            if poisson_sf(lost, mu) < 0.05:
                ok = False
            row_test = {"lag_to": q["lag"], "young_dissociations": lost, "expected": mu,
                        "p": poisson_sf(lost, mu)}
            r.setdefault("plateau_tests", []).append(row_test)
        if ok:
            plateau = i
            break
    out = {"rows": rows, "plateau_lag": rows[plateau]["lag"] if plateau is not None else None}
    if plateau is not None:
        p = rows[plateau]
        out.update({k: p.get(k) for k in ("kf", "kb", "kf_rel", "kb_rel", "nf", "nd", "K_kin", "K_eq", "tau_chem")})
        out["lifetime"] = 1 / p["kb"] if p["kb"] > 0 else float("inf")
        if rows[0]["lag"] == 0 and rows[0]["kf"] > 0:
            out["stabilised_fraction"] = p["kf"] / rows[0]["kf"]
    return out


def poisson_sf(k, mu):
    """P(X >= k) for X ~ Poisson(mu)."""
    if k <= 0:
        return 1.0
    if mu <= 0:
        return 0.0
    term = math.exp(-mu)
    cdf = term
    for j in range(1, k):
        term *= mu / j
        cdf += term
    return max(0.0, 1.0 - cdf)


def pool_stable(count_list):
    """Sum the counts of independent replicas (rare events: pooled Poisson)."""
    count_list = [c for c in count_list if c]
    if not count_list:
        return None
    n = min(len(c["rows"]) for c in count_list)
    rows = []
    for i in range(n):
        rs = [c["rows"][i] for c in count_list]
        Ts = sum(r["T"] for r in rs)
        rows.append({"lag": rs[0]["lag"], "nf": sum(r["nf"] for r in rs), "P": sum(r["P"] for r in rs),
                     "nd": sum(r["nd"] for r in rs), "B": sum(r["B"] for r in rs), "T": Ts,
                     "nmm_mean": sum(r["nmm_mean"] * r["T"] for r in rs) / Ts})
    return {"V": count_list[0]["V"], "rows": rows}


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
    ptot = sum(r.get("pair_time", 0.0) for r in rate_list)
    V = rate_list[0].get("V") if rate_list else None
    out["kf_pooled"] = V * tot["formations"] / ptot if ptot and V else float("nan")
    out["kf_pooled_rel"] = 1 / math.sqrt(tot["formations"]) if tot["formations"] else float("inf")
    out["kb_pooled_rel"] = 1 / math.sqrt(tot["dissociations"]) if tot["dissociations"] else float("inf")
    pooled = pool_stable([r.get("stable") for r in rate_list])
    if pooled:
        rhoM = [r.get("rho_M") for r in rate_list if r.get("rho_M")]
        out["stable"] = stable_from_counts(pooled, float(np.mean(rhoM)) if rhoM else None)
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


def classify(model_rates, min_events=50, min_run_over_tau=20, run_per_replica=None):
    """Stage-2 resolution class of a model/state, judged on the stable bonds
    (the plateau of the lag-filtered rates): resolved needs min_events stable
    formations and dissociations and a run >= min_run_over_tau tau_chem."""
    st = model_rates.get("stable") or {}
    if st.get("plateau_lag") is None:
        n_any = min(model_rates.get("formations", 0), model_rates.get("dissociations", 0))
        return "rare-events" if n_any > 0 else "unresolved"
    ev = min(st["nf"], st["nd"])
    tau = st.get("tau_chem")
    tau_ok = bool(run_per_replica and tau and tau == tau and run_per_replica >= min_run_over_tau * tau)
    if ev >= min_events and tau_ok:
        return "resolved"
    if ev >= 10:
        return "marginal"
    if ev > 0:
        return "rare-events"
    return "unresolved"

