"""Stage 3, scope A (decided 2026-12-28): production of the self-diffusion
coefficient D, the shear viscosity eta and the thermal conductivity lambda,
and of the physical reaction kinetics, for all 12 validated models at
rho* = 0.005, T* = 1, dt* = 5e-5, with the potentials unchanged. Bulk
viscosity is not a production observable (bulk_assessment: desk study only).

CRITERIA3 holds every criterion; it is proposed here, frozen into
gates/stage3_plan.json when the campaign is launched, and pinned by
tests/test_stage3_plan.py.

Estimation (why it accounts for the slow chemistry)
---------------------------------------------------
Every replica starts from its own Stage-1 MC state: an equilibrium sample of
the same Hamiltonian at T = 1, composition included, with Maxwell
velocities and a Langevin preparation. The replica ensemble is therefore
canonical at T = 1 and stays canonical under the NVE dynamics, whatever the
run length relative to the chemical relaxation time tau_chem. So

* the replica mean of any observable is unbiased for run << tau_chem, and the
  scatter of independent replicas contains every slow (chemical) fluctuation;
  errors come only from that scatter, never from time blocks or from the
  short current-correlation times;
* each replica runs at its own energy, hence at its own temperature (Stage 2:
  0.957-1.033 at N = 1000), and the composition, rates and transport follow
  it. The canonical mean of the replica temperature is exactly 1, so T - 1 is
  a control variate: ybar - b (Tbar - 1) is unbiased for any coefficient b,
  which is therefore estimated in common over the four barriers of a family
  (common_slopes; a per-state fit would cost 2 of 7 dof) and the error comes
  from the scatter of the adjusted replica values (dof n - 1) (Stage 2: the
  D error falls 2-5 fold);
* a second control variate, the replica-mean composition minus the Stage-1
  MC value, gives the composition-adjusted estimate and the size of the slow
  composition part of each error (secondary; it presumes MD = MC, which is
  tested separately);
* adaptive extension predicts the error after lengthening the runs with the
  fast part falling as 1 / t and the slow composition part as the variance of
  an Ornstein-Uhlenbeck time average with the measured tau_chem;
* Green-Kubo integrals are tested for a slow tail beyond the plateau cut up to
  max(10 t_cut, 1000), at most 5 % of the run.
"""

from __future__ import annotations

import math

import numpy as np

from . import gate1, pilot2

MODELS = tuple(f"D{d}_dW{w}" for d in (2, 3, 4) for w in ("6.5", "7", "8", "9"))
FAMILIES = (2, 3, 4)
BARRIERS = (6.5, 7.0, 8.0, 9.0)
OBSERVABLES = ("D", "eta", "lambda")
KINETICS = ("kf_stable", "kb_stable", "p_stable")
# size comparison: transport, lasting-dimer rates, the formation rate of all
# committed bonds (a local binary-collision quantity; the all-bond
# dissociation rate is not local: its bound time is dominated by the lasting
# dimers, so it follows the slow composition) and the MD composition
SIZE_QUANTITIES = OBSERVABLES + KINETICS + ("kf_all", "K")
# quantities whose error per unit of total simulated time does not fall with
# N (collective currents): their cost grows as N
COLLECTIVE = ("eta", "lambda")
# power of T in the Green-Kubo prefactor (1/(V T) eta, 1/(V T^2) lambda)
GK_T_POWER = {"eta": 1, "lambda": 2, "eta_V": 1}

CRITERIA3 = {
    "version": "2026-12-30 scope A, option B",
    "rho": 0.005, "temperature": 1.0, "dt": 5e-5, "N_production": 1000, "models": list(MODELS),
    "observables": list(OBSERVABLES), "bulk_viscosity": "not produced (desk assessment only)",
    # relative standard error of the T = 1 estimate: phase 1, phase 2
    # (option B, approved 2026-12-30: 1.5 % in phase 2; the barrier test then
    # has ~59 % power at +-5 %, 80 % needs ~1.24 %: decided at the phase-1 review)
    "precision": [0.05, 0.015],
    # lasting-dimer kinetics (rates of all committed bonds come with < 1 %)
    "kinetics": list(KINETICS), "kinetics_precision": [0.05, 0.05],
    "replicas": 8, "min_replicas": 6,
    "protocol": "as the Stage-2 pilots (Langevin prep gamma 1, NVE equilibration, NVE production; "
                "no velocity rescaling, which would break the canonical replica ensemble)",
    # targeted size comparison: N = 1000 against size_test_N for one barrier
    # per family; 2000 and 4096 (Stage-2 pilots, not extended) enter the trend
    "size_models": ["D2_dW7", "D3_dW7", "D4_dW7"], "size_test_N": 8000, "size_trend_N": [2000, 4096],
    "size_replicas": 8,
    # D and the formation rate of all committed bonds are cheap at both sizes
    # (+-5 %);
    # collective transport, lasting-dimer kinetics and the MD composition
    # keep the Stage-2 size margin (+-10 %): a +-5 % test of lambda at
    # N = 8000 would cost ~14,500 core-hours instead of ~2,900 (plan section 5)
    "size_margin": {"D": 0.05, "kf_all": 0.05, "eta": 0.10, "lambda": 0.10,
                    "kf_stable": 0.10, "kb_stable": 0.10, "p_stable": 0.10, "K": 0.10},
    # barrier dependence within a family: total change over dW 6.5 -> 9
    "barrier_margin": 0.05,
    "composition_margin": 0.05, "family_alpha": 0.05,
    # 80 % power of a two one-sided equivalence test at zero true difference
    # needs margin = (t_0.95 + z_0.90) SE: z = 1.2816. The 0.84 used until
    # 2026-12-30 (Stage 1, Stage 2 and the first Stage-3 plan) is the one-sided
    # value and gives ~60 % (checked by simulation of barrier_test).
    "power_z": 1.2816,
    # the size comparison keeps its budgeted lengths (z 0.84, ~60 % power
    # within its margins): the project lead put precision of the barrier
    # comparison before an extensive finite-size campaign; persisting size
    # effects lead to targeted proposals after phase 1
    "size_power_z": 0.84,
    "tail": {"factor": 10.0, "min_lag": 1000.0, "max_run_fraction": 0.05, "z": 2.576, "fraction_of_target": 0.5},
    "extension": {"safety": 1.2, "min_factor": 1.25, "max_factor": 4.0},
    "max_core_hours_per_replica": 600.0, "max_rounds_per_phase": 4,
}


# ------------------------------------------------------------------ helpers

def _fin(x):
    return x is not None and isinstance(x, (int, float, np.floating)) and math.isfinite(x)


def rel(x):
    """Relative standard error of {value, sem}."""
    if not x or not _fin(x.get("value")) or not _fin(x.get("sem")) or x["value"] == 0:
        return float("nan")
    return abs(x["sem"] / x["value"])


def cv_estimate(y, covariates=None, w=None, log=False):
    """Control-variate (analysis of covariance) estimate from independent
    replica values y. covariates: {name: values whose expectation is 0}
    (e.g. T - 1). Weighted least squares y = a + sum_k b_k x_k; the estimate
    is a with the standard error of the residual scatter (dof n - 1 - k).
    A covariate is dropped when n < k + 3 or when it does not vary. log: ln y
    is regressed and exp(a) returned (relative error log_se)."""
    y = np.asarray(y, float)
    covariates = {k: np.asarray(v, float) for k, v in (covariates or {}).items()}
    w = np.ones_like(y) if w is None else np.asarray(w, float)
    ok = np.isfinite(y) & np.isfinite(w) & (w > 0)
    for v in covariates.values():
        ok &= np.isfinite(v)
    if log:
        ok &= y > 0
    y, w = y[ok], w[ok]
    covariates = {k: v[ok] for k, v in covariates.items()}
    n = len(y)
    if n == 0:
        return {"value": float("nan"), "sem": float("nan"), "n": 0, "dof": 0, "covariates": []}
    z = np.log(y) if log else y
    w = w / w.mean()
    names = [k for k, v in covariates.items() if np.ptp(v) > 0]
    while names and n < len(names) + 3:
        names.pop()
    X = np.column_stack([np.ones(n)] + [covariates[k] for k in names])
    p = X.shape[1]
    XtW = X.T * w
    cov0 = np.linalg.pinv(XtW @ X)
    beta = cov0 @ (XtW @ z)
    r = z - X @ beta
    dof = n - p
    if dof > 0:
        s2 = float(np.sum(w * r * r) / dof)
        se = np.sqrt(np.diag(cov0) * s2)
    else:
        se = np.full(p, float("nan"))
    raw = float(np.average(z, weights=w))
    raw_se = float(np.std(z, ddof=1) / math.sqrt(n)) if n > 1 else float("nan")
    out = {"n": n, "dof": dof, "covariates": names,
           "slopes": {k: float(beta[i + 1]) for i, k in enumerate(names)},
           "slopes_se": {k: float(se[i + 1]) for i, k in enumerate(names)}}
    a, a_se = float(beta[0]), float(se[0])
    if log:
        out.update({"value": math.exp(a), "sem": math.exp(a) * a_se, "log_se": a_se,
                    "raw": math.exp(raw), "raw_rel_se": raw_se})
    else:
        out.update({"value": a, "sem": a_se, "raw": raw, "raw_rel_se": raw_se / abs(raw) if raw else float("nan")})
    return out


def common_slopes(groups, names, log=False):
    """Control-variate coefficients common to several states: groups =
    {state: (y, {name: covariate values with expectation 0})}; least squares
    of y on the covariates with one intercept per state. Returns {name:
    (coefficient, se)} and the dof. An estimator ybar - b xbar stays unbiased
    whatever b is (E[x] = 0); pooling b over states keeps n - 1 dof per state
    (with 4-8 replicas a per-state slope costs 1-2 of 3-7 dof)."""
    rows, ys, keys = [], [], [k for k, (y, _) in groups.items() if len(y) >= 2]
    for gi, k in enumerate(keys):
        y, cov = groups[k]
        y = np.asarray(y, float)
        xs = [np.asarray(cov[n], float) for n in names]
        ok = np.isfinite(y) & ((y > 0) if log else True)
        for x in xs:
            ok &= np.isfinite(x)
        z = np.log(y[ok]) if log else y[ok]
        xs = [x[ok] for x in xs]
        if len(z) < 2:
            continue
        ys.append(z - z.mean())
        rows.append(np.column_stack([x - x.mean() for x in xs]))
    if not rows:
        return {n: (0.0, float("nan")) for n in names}, 0
    X, z = np.vstack(rows), np.concatenate(ys)
    dof = len(z) - len(rows) - len(names)
    if dof <= 0 or np.linalg.matrix_rank(X) < len(names):
        return {n: (0.0, float("nan")) for n in names}, 0
    cov0 = np.linalg.inv(X.T @ X)
    b = cov0 @ (X.T @ z)
    r = z - X @ b
    se = np.sqrt(np.diag(cov0) * float(r @ r) / dof)
    return {n: (float(b[i]), float(se[i])) for i, n in enumerate(names)}, dof


def cv_fixed(y, covariates, slopes, log=False):
    """Control-variate estimate with given coefficients: mean of y - sum_k
    b_k x_k over the replicas, its standard error from their scatter (dof
    n - 1); raw: the plain replica mean."""
    y = np.asarray(y, float)
    xs = {k: np.asarray(v, float) for k, v in covariates.items()}
    ok = np.isfinite(y) & ((y > 0) if log else True)
    for v in xs.values():
        ok &= np.isfinite(v)
    n = int(ok.sum())
    if n == 0:
        return {"value": float("nan"), "sem": float("nan"), "n": 0, "dof": 0}
    z = np.log(y[ok]) if log else y[ok]
    raw = float(z.mean())
    raw_se = float(z.std(ddof=1) / math.sqrt(n)) if n > 1 else float("nan")
    for k, v in xs.items():
        z = z - slopes.get(k, 0.0) * v[ok]
    a = float(z.mean())
    a_se = float(z.std(ddof=1) / math.sqrt(n)) if n > 1 else float("nan")
    out = {"n": n, "dof": n - 1, "slopes": {k: slopes.get(k, 0.0) for k in xs}}
    if log:
        out.update({"value": math.exp(a), "sem": math.exp(a) * a_se, "log_se": a_se, "raw": math.exp(raw),
                    "raw_rel_se": raw_se})
    else:
        out.update({"value": a, "sem": a_se, "raw": raw, "raw_rel_se": raw_se / abs(raw) if raw else float("nan")})
    return out


def t_adjusted(y, T, w=None, log=False, T0=1.0):
    """The value at T0 of replica values y at replica temperatures T."""
    return cv_estimate(y, {"T": np.asarray(T, float) - T0}, w=w, log=log)


def compare(a, b, margin):
    """Relative difference a/b - 1 of two estimates, with the Welch dof, the
    90 % and 95 % intervals and the verdict equivalent | different |
    inconclusive."""
    if not a or not b:
        return None
    return pilot2.rel_compare({"value": a["value"], "sem": a["sem"], "n": a.get("dof", 1) + 1},
                              {"value": b["value"], "sem": b["sem"], "n": b.get("dof", 1) + 1}, margin)


def pair_se_needed(margin, dof=10, z=None):
    """Combined relative SE of a pair for which a two one-sided test shows
    equivalence within margin with power 2 Phi(z) - 1 when the true
    difference is 0 (z = power_z 1.2816: 80 %; z = 0.84: ~60 %)."""
    z = CRITERIA3["power_z"] if z is None else z
    return margin / (gate1.t_quantile(0.95, dof) + z)


def ou_h(t, tau):
    """Variance of the time average over t of a stationary process with
    exponential correlation (time tau), relative to its variance: 1 for
    t << tau, 2 tau / t for t >> tau."""
    if not (_fin(tau) and tau > 0):
        return 0.0
    x = t / tau
    if x < 1e-6:
        return 1.0
    return 2.0 / x ** 2 * (x - 1.0 + math.exp(-x))


# ------------------------------------------------------------------ Green-Kubo slow tail

def slow_tail(lags, I_reps, t_cut, value, t_run, target, crit=None):
    """Change of the per-replica running integrals I_reps (replicas x lags)
    between t_cut and t_long = max(factor t_cut, min_lag), at most
    max_run_fraction t_run. Flagged when it differs from 0 at the z level AND
    exceeds fraction_of_target x target relative to the value. Not tested
    (and not flagged) when the run is too short."""
    c = (crit or CRITERIA3)["tail"]
    lags = np.asarray(lags, float)
    t_long = min(max(c["factor"] * t_cut, c["min_lag"]), c["max_run_fraction"] * t_run)
    if not (_fin(t_cut) and t_long > 1.5 * t_cut and lags[-1] >= t_long):
        return {"tested": False, "t_long": float(t_long), "reason": "run too short for the tail test"}
    I_reps = np.atleast_2d(np.asarray(I_reps, float))
    d = np.array([np.interp(t_long, lags, I) - np.interp(t_cut, lags, I) for I in I_reps])
    m = float(d.mean())
    se = float(d.std(ddof=1) / math.sqrt(len(d))) if len(d) > 1 else float("nan")
    z = m / se if se and se > 0 else float("nan")
    r = m / value if value else float("nan")
    flag = bool(_fin(z) and abs(z) > c["z"] and abs(r) > c["fraction_of_target"] * target)
    return {"tested": True, "t_cut": float(t_cut), "t_long": float(t_long), "change": m, "change_se": se,
            "relative_change": r, "z": z, "flag": flag}


# ------------------------------------------------------------------ composition (MD vs MC)

def holm(pvalues, alpha):
    """Holm step-down: {key: rejected}."""
    items = sorted((p, k) for k, p in pvalues.items() if _fin(p))
    m, out = len(items), {k: False for k in pvalues}
    for i, (p, k) in enumerate(items):
        if p > alpha / (m - i):
            break
        out[k] = True
    return out


def p_two_sided(t, dof):
    """Two-sided p of a Student t statistic (Hill 1970 normalising
    transformation; normal tail above 30 dof)."""
    t = abs(t)
    if not _fin(t):
        return float("nan")
    if dof > 30:
        return math.erfc(t / math.sqrt(2))
    a = dof - 0.5
    b = 48 * a * a
    zz = a * math.log1p(t * t / dof)
    z = math.sqrt(zz) * (1 + (zz + 3) / b - (4 * zz ** 2 + 33 * zz + 240) / (10 * b * (b + 0.8 * zz ** 4 + 100)))
    return math.erfc(z / math.sqrt(2))


def composition_tests(states, crit=None):
    """states: {key: {"K": cv_estimate(..., log=True), "K_mc": value,
    "K_mc_se": se}}. MD/MC - 1 at T = 1 per state with Holm-corrected
    'different' (family_alpha over all states), the per-state equivalence
    within composition_margin, and the inverse-variance pooled ratio over all
    states and per family (equivalence within the margin)."""
    crit = crit or CRITERIA3
    margin = crit["composition_margin"]
    out, pv = {}, {}
    for k, s in states.items():
        K, kmc = s.get("K"), s.get("K_mc")
        if not K or not _fin(K.get("value")) or not kmc or not _fin(K.get("log_se")):
            out[k] = None
            continue
        lr = math.log(K["value"] / kmc)
        lse = math.hypot(K["log_se"], s.get("K_mc_se", 0.0) / kmc)
        dof = max(1, K.get("dof", 1))
        iv = gate1.interval(math.expm1(lr), math.exp(lr) * lse, dof)
        iv.update({"log_ratio": lr, "log_se": lse, "p": p_two_sided(lr / lse, dof) if lse > 0 else float("nan")})
        iv["equivalent"] = gate1.equivalent(iv, margin)
        out[k] = iv
        pv[k] = iv["p"]
    rej = holm(pv, crit["family_alpha"])
    for k, iv in out.items():
        if iv is None:
            continue
        iv["different_holm"] = rej.get(k, False)
        iv["verdict"] = ("different" if iv["different_holm"] else
                         f"within {margin:.0%}" if iv["equivalent"] else "not shown within the margin")

    def pooled(keys):
        keys = [k for k in keys if out.get(k)]
        if not keys:
            return None
        lr_ = np.array([out[k]["log_ratio"] for k in keys])
        w = np.array([1 / out[k]["log_se"] ** 2 for k in keys])
        lr = float(np.sum(w * lr_) / w.sum())
        se = float(1 / math.sqrt(w.sum()))
        chi2 = float(np.sum(w * (lr_ - lr) ** 2))
        dof = sum(min(states[k]["K"].get("dof", 1), 30) for k in keys)
        iv = gate1.interval(math.expm1(lr), math.exp(lr) * se, dof)
        iv["verdict"] = gate1.verdict(iv, margin)
        iv.update({"states": len(keys), "chi2": chi2, "chi2_dof": len(keys) - 1})
        return iv

    fam = {f"D{f}": pooled([k for k in out if str(k).startswith(f"D{f}_")]) for f in FAMILIES}
    return {"states": out, "pooled": pooled(list(out)), "families": fam, "margin": margin}


# ------------------------------------------------------------------ system size

def size_test(est_ref, est_big, margin):
    """N_production against size_test_N: the relative difference with its
    verdict (equivalent | different | inconclusive) within margin."""
    c = compare(est_ref, est_big, margin)
    return c if c else {"verdict": "inconclusive", "reason": "missing estimate"}


def size_trend(points):
    """Weighted fit X(N) = X_inf (1 + a N^(-1/3)) over [(N, estimate)]: the
    relative size effect a N^(-1/3) at each N with its error (supporting
    evidence; size_test decides)."""
    pts = [(n, e) for n, e in points if e and _fin(e.get("value")) and _fin(e.get("sem")) and e["sem"] > 0]
    if len(pts) < 3:
        return None
    x = np.array([n ** (-1 / 3) for n, _ in pts])
    y = np.array([e["value"] for _, e in pts])
    s = np.array([e["sem"] for _, e in pts])
    w = 1 / s ** 2
    X = np.vstack([np.ones_like(x), x]).T
    cov = np.linalg.inv((X.T * w) @ X)
    a0, a1 = cov @ ((X.T * w) @ y)
    chi2 = float(np.sum(w * (y - X @ np.array([a0, a1])) ** 2))
    return {"X_inf": float(a0), "X_inf_se": float(math.sqrt(cov[0, 0])), "slope_rel": float(a1 / a0),
            "slope_rel_se": float(math.sqrt(cov[1, 1]) / abs(a0)), "chi2": chi2, "dof": len(pts) - 2,
            "effect_at": {int(n): float(a1 * n ** (-1 / 3) / a0) for n, _ in pts}}


def size_decision(tests, crit=None):
    """Production N of a family per observable from the size_test verdicts:
    N_production where equivalent; where different, a larger box is needed
    (contingency: size_test_N); None (undecided) where inconclusive."""
    crit = crit or CRITERIA3
    out = {}
    for q, t in tests.items():
        v = t.get("verdict") if t else "inconclusive"
        out[q] = {"verdict": v, "N": (crit["N_production"] if v == "equivalent" else
                                      crit["size_test_N"] if v == "different" else None)}
    return out


# ------------------------------------------------------------------ barrier dependence

def welch_dof(se, dof):
    """Satterthwaite dof of a linear combination with term errors se and
    dof per term."""
    num = sum(s ** 2 for s in se) ** 2
    den = sum(s ** 4 / max(d, 1) for s, d in zip(se, dof))
    return num / den if den > 0 else 30.0


def barrier_test(points, margin=None):
    """points: [(dW, estimate {value, sem, dof})] of one observable in one
    family (K is the same for every barrier of a family). Primary: the
    weighted linear trend as the total change over the barrier range relative
    to the weighted mean, with its TOST verdict within margin; when the
    nonlinearity is significant at 1 % the pairwise differences decide
    (intersection-union: equivalent only if every pair is). A non-significant
    trend is never read as equivalence. supported_margin: the largest |bound|
    of the 90 % interval, the smallest margin the data support."""
    margin = CRITERIA3["barrier_margin"] if margin is None else margin
    pts = [(float(w), e) for w, e in points if e and _fin(e.get("value")) and _fin(e.get("sem")) and e["sem"] > 0]
    if len(pts) < 3:
        return {"verdict": "inconclusive", "reason": "fewer than three barriers with estimates", "margin": margin}
    x = np.array([p[0] for p in pts])
    y = np.array([p[1]["value"] for p in pts])
    s = np.array([p[1]["sem"] for p in pts])
    w = 1 / s ** 2
    ybar = float(np.sum(w * y) / np.sum(w))
    xc = x - np.sum(w * x) / np.sum(w)
    sxx = float(np.sum(w * xc * xc))
    b = float(np.sum(w * xc * y) / sxx)
    span = float(x.max() - x.min())
    chi2 = float(np.sum(w * (y - ybar - b * xc) ** 2))
    k = len(pts) - 2
    p_nonlin = math.exp(-chi2 / 2) if k == 2 else math.erfc(math.sqrt(chi2 / 2)) if k == 1 else float("nan")
    c = w * xc / sxx
    dof = welch_dof(list(np.abs(c) * s), [p[1].get("dof", 30) for p in pts])
    change = b * span / ybar
    se_change = math.sqrt(1 / sxx) * span / abs(ybar)
    iv = gate1.interval(change, se_change, dof)
    iv["verdict"] = gate1.verdict(iv, margin)
    iv["supported_margin"] = max(abs(iv["ci90"][0]), abs(iv["ci90"][1]))
    pairs = {}
    for i in range(len(pts)):
        for j in range(i + 1, len(pts)):
            pairs[f"{pts[j][0]:g} vs {pts[i][0]:g}"] = compare(pts[j][1], pts[i][1], margin)
    pv = [q["verdict"] if q else "inconclusive" for q in pairs.values()]
    pair_verdict = ("different" if "different" in pv else "equivalent" if all(v == "equivalent" for v in pv)
                    else "inconclusive")
    nonlinear = _fin(p_nonlin) and p_nonlin < 0.01
    return {"trend": iv, "range": [float(x.min()), float(x.max())], "barriers": [float(v) for v in x],
            "slope_rel_per_unit_dW": b / ybar, "mean": ybar, "chi2": chi2, "p_nonlinear": p_nonlin,
            "pairs": pairs, "pairwise_verdict": pair_verdict, "primary": "pairwise" if nonlinear else "trend",
            "verdict": pair_verdict if nonlinear else iv["verdict"], "margin": margin}


def barrier_se_needed(margin, barriers=BARRIERS, dof=18, z=None):
    """Per-state relative SE that gives the trend test (TOST on the total
    change) power 2 Phi(z) - 1 at zero true change; dof 18 is the
    Satterthwaite dof of the trend with 8 replicas per barrier (17.8)."""
    z = CRITERIA3["power_z"] if z is None else z
    x = np.asarray(barriers, float)
    lever = (x.max() - x.min()) / math.sqrt(np.sum((x - x.mean()) ** 2))
    return margin / ((gate1.t_quantile(0.95, dof) + z) * lever)


def barrier_power(sigma, margin=None, delta=0.0, barriers=BARRIERS, dof=18):
    """Normal-approximation power of the trend equivalence test with a
    per-state relative SE sigma, true total change delta (relative)."""
    margin = CRITERIA3["barrier_margin"] if margin is None else margin
    x = np.asarray(barriers, float)
    se = sigma * (x.max() - x.min()) / math.sqrt(np.sum((x - x.mean()) ** 2))
    t = gate1.t_quantile(0.95, dof)
    phi = lambda z: 0.5 * (1 + math.erf(z / math.sqrt(2)))  # noqa: E731
    return max(0.0, phi((margin - delta) / se - t) + phi((margin + delta) / se - t) - 1)


# ------------------------------------------------------------------ adaptive extension

def predicted_rel(r, t, t_new, tau_chem, slow_fraction):
    """Relative error after lengthening every replica from t to t_new: the
    fast part of the variance falls as t / t_new, the slow (composition) part
    as the Ornstein-Uhlenbeck time average with tau_chem."""
    if not (_fin(r) and t > 0):
        return float("nan")
    f = min(max(slow_fraction if _fin(slow_fraction) else 0.0, 0.0), 1.0)
    h0, h1 = ou_h(t, tau_chem), ou_h(t_new, tau_chem)
    slow = f * (h1 / h0 if h0 > 0 else 0.0)
    return r * math.sqrt((1 - f) * t / t_new + slow)


def time_for(r, target, t, tau_chem, slow_fraction, t_max):
    """Smallest production per replica (<= t_max) with predicted_rel <= target,
    or None when even t_max is not enough."""
    if not _fin(r) or r <= target:
        return t
    if predicted_rel(r, t, t_max, tau_chem, slow_fraction) > target:
        return None
    lo, hi = t, t_max
    for _ in range(60):
        mid = math.sqrt(lo * hi)
        if predicted_rel(r, t, mid, tau_chem, slow_fraction) > target:
            lo = mid
        else:
            hi = mid
    return hi


def needs(e, phase, crit=None):
    """[(reason, production per replica required, or None when lengthening
    within max_factor cannot reach it)] of a Stage-3 state e
    (stage3.state_estimates) in phase 1 | 2."""
    crit = crit or CRITERIA3
    target = crit["precision"][phase - 1]
    ktarget = crit["kinetics_precision"][phase - 1]
    T = e["t_per_replica"]
    tmax = crit["extension"]["max_factor"] * T
    tau = e.get("tau_chem") or float("nan")
    out = []
    for q in OBSERVABLES:
        x = (e.get("transport") or {}).get(q)
        if not x or not _fin(x.get("value")):
            why = "no diffusive MSD window" if q == "D" else (x or {}).get("reason") or "no Green-Kubo plateau"
            out.append((f"{q}: no estimate ({why})", 2 * T))
            continue
        r = rel(x)
        if _fin(r) and r > target:
            out.append((f"{q}: relative error {r:.4f} > {target:.4f}",
                        time_for(r, target, T, tau, x.get("slow_fraction"), tmax)))
        tail = x.get("tail") or {}
        if tail.get("flag"):
            out.append((f"{q}: slow Green-Kubo tail beyond the cut ({tail['relative_change']:+.3f})", 2 * T))
    k = e.get("kinetics") or {}
    if not k.get("resolved"):
        out.append(("kinetics: no plateau of the lasting-dimer rates", 2 * T))
    else:
        for q in KINETICS:
            r = rel(k.get(q))
            if _fin(r) and r > ktarget:
                # counting errors fall as 1 / sqrt(events), events grow with t
                out.append((f"{q}: relative error {r:.4f} > {ktarget:.4f}", T * (r / ktarget) ** 2))
    comp = e.get("composition") or {}
    if comp.get("different_holm"):
        out.append(("MD composition differs from the Stage-1 K_app at T = 1 (Holm): retest with twice the data",
                    2 * T))
    return [(r, t) for r, t in out if t is None or t > T * (1 + 1e-9)]


def extended_time(T, reqs, crit=None):
    """New production per replica: safety x the largest requirement within
    [min_factor, max_factor] x T (a requirement that lengthening cannot meet
    counts as max_factor), rounded up to two significant digits."""
    x = (crit or CRITERIA3)["extension"]
    want = max(x["max_factor"] * T if t is None else x["safety"] * t for _, t in reqs)
    new = min(x["max_factor"] * T, max(x["min_factor"] * T, want))
    step = 10.0 ** math.floor(math.log10(new)) / 10
    return math.ceil(new / step - 1e-9) * step


# ------------------------------------------------------------------ budget from the Stage-2 pilots

# sigma_true / sigma_hat at 80 % confidence for a family rms of 4 states x 3 dof
UPPER_FACTOR = math.sqrt(12 / 7.807)


def core_hours(t, dt, s_per_step):
    return t / dt * s_per_step / 3600.0


def error_constants(e):
    """c = relative error x sqrt(replicas x production per replica) of one
    Stage-2 pilot state (an error falls as 1 / sqrt of the total time):
    transport and lasting-dimer kinetics."""
    tot = e["duration_total"]
    tr = e["transport"]
    c = {q: rel(tr.get(q)) * math.sqrt(tot) for q in OBSERVABLES}
    p, nf0 = e.get("stabilised_fraction"), e["kinetics"]["formations"]
    c["kf_stable"] = e["kf_stable_rel"] * math.sqrt(tot)
    c["kb_stable"] = e["kb_stable_rel"] * math.sqrt(tot)
    c["p_stable"] = (math.sqrt((1 - p) / (p * nf0)) * math.sqrt(tot) if p and nf0 and 0 < p < 1
                     else float("nan"))
    k = e["kinetics"]
    for q, key in (("kf_all", "kf"), ("kb_all", "kb")):
        rep = k[key]["sem"] / k[key]["mean"] if k[key]["mean"] else float("nan")
        c[q] = max(k[f"{key}_pooled_rel"], rep) * math.sqrt(tot)
    return c


def pooled_constants(summary, n=1000):
    """Root-mean-square transport error constants per family: the 4-replica
    error of one state is itself uncertain by ~40 %, the 4 states of a family
    pool 12 dof (the kinetics constants depend on the barrier and stay per
    state)."""
    st = {(e["model"], e["N"]): e for e in summary["states"]}
    out = {}
    for f in FAMILIES:
        cs = [error_constants(st[(f"D{f}_dW{w:g}", n)]) for w in BARRIERS if (f"D{f}_dW{w:g}", n) in st]
        out[f] = {q: math.sqrt(np.mean([c[q] ** 2 for c in cs if _fin(c[q])])) for q in OBSERVABLES}
    return out


def plan_budget(summary, crit=None, constants="pooled", inflate=1.0):
    """Stage-3 budget from the Stage-2 pilot errors. Per state and phase:
    production per replica t = max over observables of (c / target)^2 / R
    (at least the pilot production), the core-hours of the R replicas beyond
    what the pilots already ran, and the wall time of one replica.
    constants: "pooled" (family rms for transport, default) | "own" (the
    state's own 4-replica errors). The control-variate adjustment is NOT
    assumed (it reduced the Stage-2 D errors 2-5 fold; phase 1 measures it
    for eta and lambda): an upper estimate of the statistics part.
    inflate: factor on the transport error constants (UPPER_FACTOR: the 80 %
    upper bound of a family rms with 12 dof)."""
    crit = crit or CRITERIA3
    st = {(e["model"], e["N"]): e for e in summary["states"]}
    pool = pooled_constants(summary)
    rows = []
    for mid in crit["models"]:
        e = st.get((mid, crit["N_production"]))
        if not e:
            continue
        c = error_constants(e)
        if constants == "pooled":
            c.update(pool[int(mid[1])])
        for q in OBSERVABLES:
            c[q] *= inflate
        R = crit["replicas"] if mid != "D4_dW7" else 6
        extra = ({q: v[0] for q, v in size_targets(crit).items()} if mid in crit["size_models"] else None)
        rows.append(_rows(e, c, R, crit["precision"], crit["kinetics_precision"], extra=extra))
    size = []
    for mid in crit["size_models"]:
        e8 = st.get((mid, crit["size_test_N"]))
        if not e8:
            continue
        c8 = error_constants(e8)
        if constants == "pooled":
            # collective errors per unit of total time do not depend on N
            for q in ("eta", "lambda"):
                c8[q] = max(c8[q], pool[int(mid[1])][q])
        for q in OBSERVABLES:
            c8[q] *= inflate
        R8 = min(crit["size_replicas"], 6) if mid == "D4_dW7" else crit["size_replicas"]
        size.append(_rows(e8, c8, R8, None, None, targets={q: v[1] for q, v in size_targets(crit).items()}))
    return {"rows": rows, "size_rows": size, "constants": constants}


def size_targets(crit=None, n_small=None, n_big=None):
    """Relative SEs (at N_production, at size_test_N) for each size quantity:
    the pair error that gives 80 % power within its size margin, split at the
    least cost - variance ratio big / small = sqrt(cost ratio per unit of
    precision), i.e. sqrt(N_big / N_small) for the collective currents and 1
    for the rest (their error per core-hour does not depend on N)."""
    crit = crit or CRITERIA3
    n_small = n_small or crit["N_production"]
    n_big = n_big or crit["size_test_N"]
    tg = {}
    for q in SIZE_QUANTITIES:
        if q == "K":
            continue  # MC (Stage 1) settles the N dependence of K; MD reported
        pair = pair_se_needed(crit["size_margin"][q], dof=2 * crit["size_replicas"] - 2,
                              z=crit.get("size_power_z", crit["power_z"]))
        r = math.sqrt(n_big / n_small) if q in COLLECTIVE else 1.0
        tg[q] = (pair / math.sqrt(1 + r), pair * math.sqrt(r / (1 + r)))
    return tg


def _rows(e, c, R, prec, kprec, targets=None, extra=None):
    """extra: tighter targets of the size comparison, applied in the last
    phase of a production state of a size model."""
    T0, R0 = e["duration_total"] / e["replicas"], e["replicas"]
    sps, dt = e["seconds_per_step"], e["dt"]
    out = {"model": e["model"], "N": e["N"], "replicas": R, "pilot_replicas": R0, "t_pilot": T0,
           "seconds_per_step": sps, "c": c, "tau_chem": e.get("tau_chem_measured"),
           "pilot_core_hours": core_hours(R0 * T0, dt, sps)}
    if targets is None:
        phases = [(i + 1, {**{q: prec[i] for q in OBSERVABLES}, **{q: kprec[i] for q in KINETICS}})
                  for i in range(len(prec))]
        if extra:
            last = phases[-1][1]
            for q, v in extra.items():
                last[q] = min(last.get(q, v), v)
    else:
        phases = [(1, targets)]
    for ph, tg in phases:
        need = {q: (c[q] / tg[q]) ** 2 / R for q in tg if _fin(c.get(q))}
        t = max(list(need.values()) + [T0])
        out[f"phase{ph}"] = {"t": t, "driver": max(need, key=need.get) if need else None, "need": need,
                             "targets": tg, "core_hours_new": core_hours(R * t - R0 * T0, dt, sps),
                             "wall_hours_replica": core_hours(t, dt, sps),
                             "t_over_tau_chem": t / e["tau_chem_measured"] if e.get("tau_chem_measured") else None}
    return out


def budget_totals(b):
    tot = {"production_phase1": sum(r["phase1"]["core_hours_new"] for r in b["rows"]),
           "production_phase2": sum(r["phase2"]["core_hours_new"] for r in b["rows"]),
           "size": sum(r["phase1"]["core_hours_new"] for r in b["size_rows"]),
           "pilots_reused": sum(r["pilot_core_hours"] for r in b["rows"] + b["size_rows"])}
    tot["campaign"] = tot["production_phase2"] + tot["size"]
    return tot


# ------------------------------------------------------------------ bulk viscosity (desk assessment)

def bulk_assessment(summary, db, theory, model_of):
    """Mandelstam-Leontovich chemical bulk viscosity from the measured stable
    rates and the database thermodynamics, against the preliminary Stage-2
    Green-Kubo values. A Green-Kubo integral cut at t_cut contains only the
    part of a Debye relaxation that has decayed by then, 1 - exp(-t_cut /
    tau_UV): that truncated prediction is what the preliminary values can be
    compared with. Returns rows and the weighted fit GK = a + b x prediction."""
    rows = []
    for e in summary["states"]:
        m = model_of(db, e["model"])
        t = theory.reactive_transport_theory(m, e["rho"], {"kf": e["kf_stable"]})
        b = e["transport"].get("eta_bulk") or {}
        full = t["eta_V_chemical"]
        tc = b.get("t_cut")
        frac = 1 - math.exp(-tc / t["tau_UV"]) if _fin(tc) else float("nan")
        rows.append({"model": e["model"], "N": e["N"], "tau_UV": t["tau_UV"], "eta_V_ML": full,
                     "gk": b.get("value"), "gk_sem": b.get("sem"), "t_cut": tc, "fraction_decayed": frac,
                     "eta_V_ML_truncated": full * frac if _fin(frac) else float("nan"),
                     "gk_converged": bool(b.get("converged"))})
    ok = [r for r in rows if r["gk_converged"] and _fin(r["gk_sem"]) and r["gk_sem"] > 0]
    fit = None
    if len(ok) >= 3:
        y = np.array([r["gk"] for r in ok])
        s = np.array([r["gk_sem"] for r in ok])
        p = np.array([r["eta_V_ML_truncated"] for r in ok])
        W = 1 / s ** 2
        A = np.vstack([np.ones_like(p), p]).T
        cov = np.linalg.inv(A.T @ (A * W[:, None]))
        co = cov @ (A.T @ (W * y))
        fit = {"a": float(co[0]), "a_se": float(math.sqrt(cov[0, 0])), "b": float(co[1]),
               "b_se": float(math.sqrt(cov[1, 1])), "chi2": float(((y - A @ co) ** 2 * W).sum()),
               "dof": len(ok) - 2}
    return {"rows": rows, "fit": fit}


# ------------------------------------------------------------------ kinetics per replica

def stable_row(counts, lag):
    """The row of a replica's lasting-dimer counts (kinetics.stable_counts)
    at a lag."""
    if not counts:
        return None
    return next((q for q in counts["rows"] if abs(q["lag"] - lag) <= 1e-9 * max(1.0, lag)), None)


def replica_kinetics(counts, lag):
    """kf, kb and the lasting probability of one replica at the plateau lag,
    with its exposures (pair time P, bound time B, formations nf0)."""
    r, r0 = stable_row(counts, lag), stable_row(counts, 0.0)
    if r is None or r0 is None:
        return None
    V = counts["V"]
    return {"kf_stable": V * r["nf"] / r["P"] if r["P"] > 0 and r["nf"] > 0 else float("nan"),
            "kb_stable": r["nd"] / r["B"] if r["B"] > 0 and r["nd"] > 0 else float("nan"),
            # as the Stage-2 stabilised fraction: k_f(L) / k_f(0) (a count ratio can exceed 1:
            # bonds formed before the window reach age L inside it)
            "p_stable": ((r["nf"] / r["P"]) / (r0["nf"] / r0["P"]) if r["P"] > 0 and r0["P"] > 0 and r0["nf"] and
                         r["nf"] > 0 else float("nan")),
            "w": {"kf_stable": r["P"], "kb_stable": r["B"], "p_stable": r0["nf"]},
            "n": {"kf_stable": r["nf"], "kb_stable": r["nd"], "p_stable": r["nf"]}}


def kinetics_estimates(per, T, pooled, slopes, rho_M=None):
    """Lasting-dimer kinetics of one state at T = 1. per: replica_kinetics
    rows, T: replica temperatures, pooled: kinetics.combine of the replicas,
    slopes: {quantity: dln q / dT} (common per family). Value: the pooled
    estimate (events over exposure) times exp(-b (Tw - 1)), Tw the
    exposure-weighted replica temperature; relative error: the larger of the
    counting error and the scatter of the adjusted replica log values."""
    st = pooled.get("stable") or {}
    L = st.get("plateau_lag")
    out = {"plateau_lag": L, "resolved": L is not None}
    if L is None:
        return out
    p_pool = st.get("stabilised_fraction", float("nan"))
    nf0 = (st.get("rows") or [{}])[0].get("nf", 0)
    pooled_v = {"kf_stable": st.get("kf"), "kb_stable": st.get("kb"), "p_stable": p_pool}
    count_rel = {"kf_stable": st.get("kf_rel", float("inf")), "kb_stable": st.get("kb_rel", float("inf")),
                 "p_stable": (math.sqrt(max(1 - p_pool, 0.0) / (p_pool * nf0)) if nf0 and _fin(p_pool) and p_pool > 0
                              else float("inf"))}
    rows = [(p, t) for p, t in zip(per, T) if p]
    for q in KINETICS:
        b = slopes.get(q, 0.0) if _fin(slopes.get(q)) else 0.0
        w = np.array([p["w"][q] for p, _ in rows], float)
        Tw = float(np.sum(w * [t for _, t in rows]) / w.sum()) if w.sum() > 0 else 1.0
        v = pooled_v[q] * math.exp(-b * (Tw - 1.0)) if _fin(pooled_v[q]) else float("nan")
        est = cv_fixed([p[q] for p, _ in rows], {"T": [t - 1 for _, t in rows]}, {"T": b}, log=True)
        r_rep = est.get("log_se", float("nan"))
        r = max(count_rel[q], r_rep if _fin(r_rep) else 0.0)
        out[q] = {"value": v, "sem": v * r if _fin(v) else float("nan"), "rel_count": count_rel[q],
                  "rel_replicas": r_rep, "dof": est.get("dof", 0), "slope_T": b, "T_weighted": Tw,
                  "pooled": pooled_v[q], "events": sum(p["n"][q] for p, _ in rows)}
    kb, kf = out["kb_stable"], out["kf_stable"]
    if _fin(kb["value"]) and kb["value"] > 0:
        out["lifetime_stable"] = {"value": 1 / kb["value"], "sem": kb["sem"] / kb["value"] ** 2, "dof": kb["dof"],
                                  "note": "mean residual lifetime of a lasting dimer beyond the plateau lag"}
        out["lifetime_from_formation"] = {"value": L + 1 / kb["value"], "sem": kb["sem"] / kb["value"] ** 2,
                                          "dof": kb["dof"]}
    if rho_M and _fin(kf["value"]) and _fin(kb["value"]):
        rate = kb["value"] + 4 * kf["value"] * rho_M
        out["tau_chem"] = {"value": 1 / rate, "sem": math.hypot(kb["sem"], 4 * rho_M * kf["sem"]) / rate ** 2,
                           "dof": min(kb["dof"], kf["dof"])}
    return out
