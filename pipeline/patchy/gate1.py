"""Stage-1 validation, in two separate parts (criteria revised 2026-12-20 after
the first DelftBlue campaign; the original single criterion is kept as
`legacy` in the gate file and documented in the report):

1. Potential-design validation (does the realised model have the designed
   equilibrium, and the same equilibrium for every barrier of a family?)
   * K/K_design - 1 extrapolated to zero density per model (weighted linear
     fit over the dilute and finite-density states, replica level), with a
     cross-check that divides out the second-virial density dependence;
     accepted when the 90 % CI lies within +-MARGINS["design"] (equivalence,
     two one-sided tests at 5 %).
   * At each density, the four barriers of a family: every pairwise difference
     of K_app/K_design with its 90 % CI within +-MARGINS["match"] (all six must
     pass: intersection-union test, no multiplicity correction needed); the
     chi-squared homogeneity test is reported alongside but is not sufficient
     on its own.

2. Dilute-gas validation (is a state point close enough to the ideal
   associating gas that dilute-limit theory applies?)
   * K_app/K_design - 1 and Z/Z_ideal - 1 (compressibility factor against the
     ideal associating gas of the same K) with their 90 % CI within
     +-MARGINS["dilute"].
   * Nonideality is quantified against the second-virial theory of the
     associating monomer-dimer gas (patchy/virial.py): K_app, Z and S(0).
   * rho* = 0.005 dilute reference, 0.01 primary candidate, 0.02 optional
     finite-density sensitivity, 0.05 excluded from Stages 2 and 3.

Plus statistical convergence (per replica and across replicas), homogeneity
and finite size. Everything here is a pure function of the collected summary
rows (stage1.py collect) and the virial coefficients (models/virial_mixture.json).
"""
from __future__ import annotations

import math

import numpy as np

from . import virial

MARGINS = {"design": 0.03, "match": 0.03, "dilute": 0.05, "finite_size": 0.03}
CONVERGENCE = {"min_neff": 200, "equil_z": 3.0, "replica_p": 0.01, "sem_ratio": 2.0}
HOMOGENEITY = {"factor": 2.0, "s_virial_tol": 0.15}
ROLES = {0.005: "dilute reference", 0.01: "primary candidate", 0.02: "finite-density sensitivity", 0.05: "excluded"}
# the roles under the common-density policy (2026-12-21): 0.005 is the production density of every family,
# 0.01 and 0.02 are optional finite-density sensitivity studies
COMMON_ROLES = {0.005: "common production density", 0.01: "finite-density sensitivity",
                0.02: "finite-density sensitivity", 0.05: "excluded"}


def roles_for(policy, density=None):
    if policy != "common":
        return ROLES
    r = dict(COMMON_ROLES)
    if density is not None and density not in r:
        r[density] = "common production density"
    if density is not None and density != 0.005:
        r[0.005] = "dilute reference"
        r[density] = "common production density"
    return r
FIT_DENSITIES = (0.005, 0.01, 0.02)
# The block-error inflation, frozen (decision of 2026-12-21, taken before extension rounds 5-7): the global
# calibration of the extended campaign (commit e2a523a; variance ratio 1.1938, sqrt = 1.09263) rounded to
# four decimals. It is no longer recomputed at each evaluation; the recomputed calibration is reported as a
# diagnostic with the sensitivity of every verdict to it (inflation_sensitivity). A larger inflation widens
# the intervals of the design, matching, dilute-gas and finite-size tests (stricter) but makes the replica-
# consistency test more lenient (the replicas are compared with larger errors).
FIXED_INFLATION = 1.0926
METHODOLOGY = "2026-12-21 final (frozen)"
FAMILIES = (2, 3, 4)
BARRIERS = (6.5, 7.0, 8.0, 9.0)
N_REF = 1000
BLOCKS = 16  # blocks of the K_comb error estimate (patchy/equilibrium.py)

# one-sided t quantiles t_{0.95} and t_{0.975} for dof 1..30 (Student)
_T95 = [6.314, 2.920, 2.353, 2.132, 2.015, 1.943, 1.895, 1.860, 1.833, 1.812, 1.796, 1.782, 1.771, 1.761, 1.753,
        1.746, 1.740, 1.734, 1.729, 1.725, 1.721, 1.717, 1.714, 1.711, 1.708, 1.706, 1.703, 1.701, 1.699, 1.697]
_T975 = [12.706, 4.303, 3.182, 2.776, 2.571, 2.447, 2.365, 2.306, 2.262, 2.228, 2.201, 2.179, 2.160, 2.145, 2.131,
         2.120, 2.110, 2.101, 2.093, 2.086, 2.080, 2.074, 2.069, 2.064, 2.060, 2.056, 2.052, 2.048, 2.045, 2.042]


PRODUCTION_DENSITY = 0.005  # the common production density (decision of 2026-12-21)


def t_quantile(p, dof):
    """Student t quantile for p = 0.95 or 0.975 (dof > 30: normal-limit interpolation)."""
    tab, z = {0.95: (_T95, 1.645), 0.975: (_T975, 1.960)}[p]
    if dof is None or not math.isfinite(dof) or dof > 30:
        return z if dof is None or not math.isfinite(dof) else z + (tab[-1] - z) * 30 / dof
    d = max(1.0, dof)
    lo = int(math.floor(d))
    if lo >= 30:
        return tab[-1]
    frac = d - lo
    return tab[lo - 1] + frac * (tab[lo] - tab[lo - 1])


def chi2_sf(x, k):
    """P(chi^2_k > x) by the regularized incomplete gamma function."""
    if x <= 0:
        return 1.0
    a, z = k / 2.0, x / 2.0
    if z < a + 1:  # series for P
        term = s = 1.0 / a
        for n in range(1, 500):
            term *= z / (a + n)
            s += term
            if term < s * 1e-15:
                break
        return max(0.0, 1.0 - s * math.exp(-z + a * math.log(z) - math.lgamma(a)))
    b, c, d = z + 1 - a, 1e300, 1 / (z + 1 - a)  # continued fraction for Q
    h = d
    for i in range(1, 500):
        an = -i * (i - a)
        b += 2
        d = an * d + b
        d = 1e-300 if abs(d) < 1e-300 else d
        c = b + an / c
        c = 1e-300 if abs(c) < 1e-300 else c
        d = 1 / d
        delta = d * c
        h *= delta
        if abs(delta - 1) < 1e-15:
            break
    return min(1.0, math.exp(-z + a * math.log(z) - math.lgamma(a)) * h)


def interval(est, se, dof):
    """90 % and 95 % two-sided confidence intervals."""
    h90, h95 = t_quantile(0.95, dof) * se, t_quantile(0.975, dof) * se
    return {"est": est, "se": se, "dof": dof, "ci90": [est - h90, est + h90], "ci95": [est - h95, est + h95]}


def equivalent(iv, margin):
    """TOST at 5 %: the 90 % CI lies inside (-margin, +margin)."""
    return bool(-margin < iv["ci90"][0] and iv["ci90"][1] < margin)


def verdict(iv, margin):
    """equivalent | different (95 % CI excludes 0 and is not equivalent) | inconclusive."""
    if equivalent(iv, margin):
        return "equivalent"
    if iv["ci95"][0] > 0 or iv["ci95"][1] < 0:
        return "different"
    return "inconclusive"


def _fin(x):
    return x is not None and isinstance(x, (int, float)) and math.isfinite(x)


# ------------------------------------------------------------------ per state point

def pool(rows, inflate=1.0):
    """Pool the replicas of one (model, rho, N): K_app/K_design - 1 with an
    uncertainty that is the larger of the replica scatter and the combined
    within-run (block) errors (times `inflate`, the global calibration of the
    block errors against the replica scatter, when it exceeds 1); t with the
    degrees of freedom of the error used; the replica consistency test; Z and
    S(k_min) with their replica errors."""
    n = len(rows)
    y = np.array([r["K_rel_dev"] for r in rows])
    s = np.array([r["K_comb_sem"] / r["K_db"] if _fin(r.get("K_comb_sem")) else np.nan for r in rows])
    mean = float(y.mean())
    se_rep = float(y.std(ddof=1) / math.sqrt(n)) if n > 1 else float("nan")
    se_sem = inflate * float(math.sqrt(np.nansum(s * s)) / n) if np.isfinite(s).any() else float("nan")
    cands = [v for v in (se_rep, se_sem) if math.isfinite(v)]
    se = max(cands) if cands else float("nan")
    # degrees of freedom of the error estimate that is used: n - 1 for the
    # replica scatter; for the block errors (16 blocks of the ratio estimator
    # per replica) n (16 - 1)
    dof = n * (BLOCKS - 1) if math.isfinite(se_sem) and se == se_sem and (n < 2 or se_sem >= se_rep) else max(n - 1, 1)
    out = {"model": rows[0]["model"], "D": int(round(rows[0]["D"])), "dW": rows[0]["dW"], "rho": rows[0]["rho"],
           "N": rows[0]["N"], "replicas": n, "runs": [r["run"] for r in rows], "y": interval(mean, se, dof),
           "y_replicas": y.tolist(), "se_replica": se_rep, "se_blocks": se_sem, "K_db": rows[0]["K_db"]}
    if n > 1 and np.isfinite(s).all() and (s > 0).all():
        q, p_sim = replica_consistency(y, s * inflate)
        out["replica_chi2"] = q
        out["replica_p"] = p_sim
        out["replica_p_chi2"] = chi2_sf(q, n - 1)  # the naive reference (too small: see replica_consistency)
    else:
        out["replica_chi2"], out["replica_p"], out["replica_p_chi2"] = float("nan"), float("nan"), float("nan")
    rho = rows[0]["rho"]
    if all(_fin(r.get("P")) for r in rows):
        z = np.array([r["P"] / rho for r in rows])
        zi = rows[0]["P_ideal_mixture"] / rho
        zr = z / zi - 1
        out["Z"] = float(z.mean())
        out["Z_ideal"] = zi
        out["z"] = interval(float(zr.mean()), float(zr.std(ddof=1) / math.sqrt(n)) if n > 1 else float("nan"),
                            max(n - 1, 1))
    sk = np.array([r["S_kmin"] for r in rows])
    out["S_kmin"] = float(sk.mean())
    out["S_kmin_se"] = float(sk.std(ddof=1) / math.sqrt(n)) if n > 1 else float("nan")
    out["S_ideal_assoc"] = float(np.mean([r["S_ideal"] for r in rows]))
    out["f_units"] = float(np.mean([r["f_units"] for r in rows]))
    out["f_units_se"] = float(np.std([r["f_units"] for r in rows], ddof=1) / math.sqrt(n)) if n > 1 else float("nan")
    out["homogeneous_flags"] = all(r["homogeneous"] for r in rows)
    out["convergence"] = [convergence_of(r) for r in rows]
    return out


def replica_consistency(y, s, samples=20000, seed=20261221):
    """Cochran's Q = sum (y_i - y_w)^2 / s_i^2 (y_w the inverse-variance mean)
    of the replicas of one state and its p-value.

    The s_i are themselves estimates (BLOCKS - 1 = 15 degrees of freedom each),
    so Q is NOT chi-squared with n - 1 degrees of freedom: its null mean is
    ~15/13 times larger and its tail heavier, and the chi-squared p-value
    rejects consistent replicas far too often (corrected 2026-12-21, see the
    report). The null distribution is simulated with true errors s_i and
    error estimates s_i^2 chi2_15 / 15 (fixed seed: reproducible)."""
    y = np.asarray(y, float)
    s = np.asarray(s, float)
    w = 1 / s ** 2
    q = float(np.sum(w * (y - np.sum(w * y) / w.sum()) ** 2))
    rng = np.random.default_rng(seed)
    nu = BLOCKS - 1
    ys = rng.normal(0.0, 1.0, (samples, len(y))) * s
    ws = 1 / (s ** 2 * rng.chisquare(nu, (samples, len(y))) / nu)
    mu = np.sum(ws * ys, axis=1) / ws.sum(axis=1)
    qs = np.sum(ws * (ys - mu[:, None]) ** 2, axis=1)
    return q, float((np.sum(qs >= q) + 1) / (samples + 1))


def global_replica_calibration(pooled, samples=4000, seed=20261221):
    """All states together: the summed Q over its simulated null (does the
    replica scatter exceed the per-run block errors overall?). Returns the
    ratio of the observed to the null mean and the global p-value."""
    rng = np.random.default_rng(seed)
    nu = BLOCKS - 1
    q_obs, q_null, dof = 0.0, np.zeros(samples), 0
    for p in pooled.values():
        if p["rho"] > max(FIT_DENSITIES) or not _fin(p.get("replica_chi2")):
            continue
        s = np.array([c["sem_rel"] for c in p["convergence"]])
        q_obs += p["replica_chi2"]
        dof += p["replicas"] - 1
        ys = rng.normal(0.0, 1.0, (samples, len(s))) * s
        ws = 1 / (s ** 2 * rng.chisquare(nu, (samples, len(s))) / nu)
        mu = np.sum(ws * ys, axis=1) / ws.sum(axis=1)
        q_null += np.sum(ws * (ys - mu[:, None]) ** 2, axis=1)
    if dof == 0:
        return {}
    return {"dof": dof, "q_over_dof": q_obs / dof, "null_q_over_dof": float(q_null.mean() / dof),
            "variance_ratio": q_obs / float(q_null.mean()), "p": float((np.sum(q_null >= q_obs) + 1) / (samples + 1))}


def convergence_of(r):
    """Per replica: effective samples (the smaller of the autocorrelation and
    the blocking estimates where both exist), blocking plateau, equilibration
    (first against second half of production, |z| <= 3) and the agreement of
    the two error estimates (within a factor 2). Diagnostics that a summary
    predates are 'not evaluated' and count as not passed."""
    neff = r["n_eff"]
    if _fin(r.get("n_eff_block")):
        neff = min(neff, r["n_eff_block"])
    c = {"run": r["run"], "n_eff": neff, "plateau": bool(r["plateau"]), "reasons": [],
         "sem_rel": r["K_comb_sem"] / r["K_db"] if _fin(r.get("K_comb_sem")) else float("nan")}
    if neff < CONVERGENCE["min_neff"]:
        c["reasons"].append(f"n_eff {neff:.0f} < {CONVERGENCE['min_neff']}")
    if not r["plateau"]:
        c["reasons"].append("no blocking plateau")
    if _fin(r.get("equil_z")):
        c["equil_z"] = r["equil_z"]
        if abs(r["equil_z"]) > CONVERGENCE["equil_z"]:
            c["reasons"].append(f"halves differ (z = {r['equil_z']:+.1f})")
    else:
        c["reasons"].append("equilibration not evaluated")
    if _fin(r.get("sem_ratio")):
        c["sem_ratio"] = r["sem_ratio"]
        if not 1 / CONVERGENCE["sem_ratio"] <= r["sem_ratio"] <= CONVERGENCE["sem_ratio"]:
            c["reasons"].append(f"error estimates disagree (ratio {r['sem_ratio']:.2f})")
    else:
        c["reasons"].append("error-estimate agreement not evaluated")
    c["passed"] = not c["reasons"]
    return c


def pool_all(rows, inflate=1.0):
    keyed = {}
    for r in rows:
        keyed.setdefault((r["model"], r["rho"], r["N"]), []).append(r)
    return {k: pool(v, inflate) for k, v in sorted(keyed.items())}


# ------------------------------------------------------------------ 1. design

def extrapolate(model_id, rows, coeffs, densities=FIT_DENSITIES):
    """K/K_design - 1 at zero density for one model (N = N_REF).

    Primary: weighted least squares y = a + b rho on the replica values at the
    densities given (weights from each state's pooled variance per replica),
    covariance scaled by max(1, chi^2/dof), t with (points - 2) dof.
    Cross-check: (1 + y)/g(rho) - 1 with g = K_app/K of the second-virial
    theory, weighted mean over rho <= 0.01 (where that theory is adequate)."""
    pts = [p for (m, rho, n), p in rows.items() if m == model_id and n == N_REF and rho in densities]
    xs, ys, ws = [], [], []
    for p in pts:
        var = p["y"]["se"] ** 2 * p["replicas"]
        for v in p["y_replicas"]:
            xs.append(p["rho"])
            ys.append(v)
            ws.append(1 / var)
    out = {"model": model_id, "densities": sorted(p["rho"] for p in pts)}
    if len(set(xs)) < 2:
        out["error"] = "fewer than two densities"
        return out
    X = np.vstack([np.ones(len(xs)), xs]).T
    W = np.diag(ws)
    cov = np.linalg.inv(X.T @ W @ X)
    beta = cov @ X.T @ W @ np.array(ys)
    res = np.array(ys) - X @ beta
    dof = len(xs) - 2
    chi2 = float(res @ W @ res)
    scale = max(1.0, chi2 / dof) if dof > 0 else 1.0
    cov = cov * scale
    out["intercept"] = interval(float(beta[0]), float(math.sqrt(cov[0, 0])), dof)
    out["slope"] = interval(float(beta[1]), float(math.sqrt(cov[1, 1])), dof)
    out["fit_chi2"], out["fit_dof"] = chi2, dof
    B = coeffs.get(model_id)
    if B:
        zs, zw, dmin = [], [], []
        for p in pts:
            if p["rho"] > 0.01:
                continue
            g = virial.associating_gas(p["K_db"], B, p["rho"])["K_app_over_K"]
            zs.append((1 + p["y"]["est"]) / g - 1)
            zw.append(1 / (p["y"]["se"] / g) ** 2)
            dmin.append(p["y"]["dof"])
        if zs:
            w = np.array(zw)
            est = float(np.sum(w * np.array(zs)) / w.sum())
            out["virial_corrected"] = interval(est, float(1 / math.sqrt(w.sum())), min(dmin))
        # the theory's slope on the same densities and weights (a straight line
        # through a slightly curved prediction)
        ty = []
        for x in xs:
            ty.append(virial.associating_gas(pts[0]["K_db"], B, x)["K_app_over_K"] - 1)
        tb = np.linalg.inv(X.T @ W @ X) @ X.T @ W @ np.array(ty)
        out["virial_slope_same_fit"] = float(tb[1])
        out["virial_slope_limit"] = 4 * B["B_MM"] - 2 * B["B_MD"]
    iv = out["intercept"]
    out["verdict"] = verdict(iv, MARGINS["design"])
    out["passed"] = out["verdict"] == "equivalent"
    if "virial_corrected" in out:
        a, b = out["intercept"], out["virial_corrected"]
        out["estimators_agree"] = bool(abs(a["est"] - b["est"]) <= 2 * math.hypot(a["se"], b["se"]))
    return out


def barrier_matching(pooled, D, rho):
    """Pairwise differences of K_app/K_design between the barriers of family D
    at density rho (N = N_REF), Welch dof, 90/95 % CIs, equivalence within
    +-MARGINS['match'], and the chi-squared homogeneity test."""
    ps = [pooled.get((f"D{D}_dW{_fmt(b)}", rho, N_REF)) for b in BARRIERS]
    ps = [p for p in ps if p]
    out = {"D": D, "rho": rho, "models": [p["model"] for p in ps], "pairs": []}
    if len(ps) < 2:
        out["error"] = "fewer than two barriers"
        out["passed"] = False
        return out
    for i in range(len(ps)):
        for j in range(i + 1, len(ps)):
            a, b = ps[i]["y"], ps[j]["y"]
            se = math.hypot(a["se"], b["se"])
            num = se ** 4
            den = a["se"] ** 4 / a["dof"] + b["se"] ** 4 / b["dof"]
            dof = num / den if den > 0 else a["dof"] + b["dof"]
            iv = interval(a["est"] - b["est"], se, dof)
            iv.update({"a": ps[i]["model"], "b": ps[j]["model"], "verdict": verdict(iv, MARGINS["match"])})
            out["pairs"].append(iv)
    y = np.array([p["y"]["est"] for p in ps])
    w = 1 / np.array([p["y"]["se"] for p in ps]) ** 2
    mu = float(np.sum(w * y) / w.sum())
    chi2 = float(np.sum(w * (y - mu) ** 2))
    out["chi2"], out["chi2_dof"], out["chi2_p"] = chi2, len(ps) - 1, chi2_sf(chi2, len(ps) - 1)
    out["max_abs_diff"] = float(y.max() - y.min())
    out["passed"] = len(ps) == len(BARRIERS) and all(pr["verdict"] == "equivalent" for pr in out["pairs"])
    return out


def _fmt(b):
    return f"{b:g}"


# ------------------------------------------------------------------ 2. dilute gas

def dilute(p, B):
    """Ideal-gas deviations of one pooled state point and the second-virial
    predictions for it."""
    out = {"model": p["model"], "rho": p["rho"], "N": p["N"], "y": p["y"], "z": p.get("z")}
    reasons = []
    mg = MARGINS["dilute"]
    out["verdict_K"] = dilute_verdict(p["y"], mg)
    if out["verdict_K"] != "within":
        reasons.append(f"K_app/K - 1 = {p['y']['est']:+.3f}, 90% CI [{p['y']['ci90'][0]:+.3f}, {p['y']['ci90'][1]:+.3f}]"
                       f" ({out['verdict_K']})")
    if p.get("z") is None:
        out["verdict_Z"] = "not measured"
        reasons.append("no pressure")
    else:
        out["verdict_Z"] = dilute_verdict(p["z"], mg)
        if out["verdict_Z"] != "within":
            reasons.append(f"Z/Z_ideal - 1 = {p['z']['est']:+.3f}, 90% CI [{p['z']['ci90'][0]:+.3f}, "
                           f"{p['z']['ci90'][1]:+.3f}] ({out['verdict_Z']})")
    out["S_over_ideal"] = p["S_kmin"] / p["S_ideal_assoc"] if p["S_ideal_assoc"] else float("nan")
    if B:
        th = virial.associating_gas(p["K_db"], B, p["rho"])
        out["virial"] = {"K_app_over_K": th["K_app_over_K"], "Z_over_ideal": th["Z_over_ideal"],
                         "S0": th["S0"], "S0_over_ideal": th["S0_over_ideal"], "f_units": th["f_units"]}
        out["S_over_virial"] = p["S_kmin"] / th["S0"]
        se = p["y"]["se"]
        out["K_vs_virial_z"] = (1 + p["y"]["est"] - th["K_app_over_K"]) / se if se > 0 else float("nan")
        if p.get("z"):
            zse = p["z"]["se"]
            out["Z_vs_virial_z"] = (1 + p["z"]["est"] - th["Z_over_ideal"]) / zse if zse > 0 else float("nan")
        # can more sampling ever demonstrate the margin? (the second-virial
        # deviation, which the measurements follow at rho* <= 0.01, against it)
        th_dev = max(abs(th["K_app_over_K"] - 1), abs(th["Z_over_ideal"] - 1))
        out["virial_fraction_of_margin"] = th_dev / mg
    out["reasons"] = reasons
    out["passed"] = not reasons
    if out["passed"]:
        out["verdict"] = "dilute"
    elif "outside" in (out["verdict_K"], out["verdict_Z"]):
        out["verdict"] = "not dilute"
    else:
        out["verdict"] = "inconclusive"
    return out


def dilute_verdict(iv, margin):
    """within: 90 % CI inside +-margin (equivalence); outside: the point
    estimate beyond the margin; inconclusive: estimate inside, CI not."""
    if equivalent(iv, margin):
        return "within"
    if abs(iv["est"]) >= margin:
        return "outside"
    return "inconclusive"


def homogeneity(p, dil):
    """Homogeneous associating gas: the conservative flags of the collect (S(k_min)
    and the sub-cell dispersion below twice the ideal value) and S(k_min)
    within HOMOGENEITY['s_virial_tol'] of the second-virial S(0)."""
    reasons = []
    if not p["homogeneous_flags"]:
        reasons.append("S(k_min) or dispersion above twice the ideal value")
    sv = dil.get("S_over_virial")
    if sv is not None and abs(sv - 1) > HOMOGENEITY["s_virial_tol"]:
        reasons.append(f"S(k_min)/S_virial(0) = {sv:.2f}")
    return {"passed": not reasons, "reasons": reasons}


# ------------------------------------------------------------------ finite size

def finite_size(pooled, model_id, rho):
    ref = pooled.get((model_id, rho, N_REF))
    if not ref:
        return None
    out = {"model": model_id, "rho": rho, "reference_N": N_REF, "y_ref": ref["y"], "sizes": []}
    for (m, r, n), p in sorted(pooled.items()):
        if m != model_id or r != rho or n == N_REF:
            continue
        a, b = p["y"], ref["y"]
        se = math.hypot(a["se"], b["se"])
        den = a["se"] ** 4 / a["dof"] + b["se"] ** 4 / b["dof"]
        iv = interval(a["est"] - b["est"], se, se ** 4 / den if den > 0 else a["dof"] + b["dof"])
        iv.update({"N": n, "verdict": verdict(iv, MARGINS["finite_size"])})
        out["sizes"].append(iv)
    out["any_different"] = any(s["verdict"] == "different" for s in out["sizes"])
    out["larger_equivalent"] = all(s["verdict"] == "equivalent" for s in out["sizes"] if s["N"] > N_REF) and \
        any(s["N"] > N_REF for s in out["sizes"])
    return out


# ------------------------------------------------------------------ the whole evaluation

def evaluate(rows, db_models, coeffs, timestep_summary=None, verification_passed=False, policy="common",
             density=PRODUCTION_DENSITY, inflation=FIXED_INFLATION):
    """rows: summary['equilibrium']; db_models: {id: model}; coeffs: {id: virial
    coefficients}. Returns the design and state-point tables, the equilibrium
    reference, the finite-size checks, the production recommendation and the
    readiness for Stage 2. inflation: the factor on every block error (the
    frozen FIXED_INFLATION; None: recomputed from these data, the procedure
    until the freeze, kept for the sensitivity analysis)."""
    pooled = pool_all(rows)
    # the block errors of single runs against the scatter of the replicas,
    # over all states (reported in every evaluation as a diagnostic)
    calib = global_replica_calibration(pooled)
    recomputed = math.sqrt(max(1.0, calib.get("variance_ratio", 1.0)))
    inflate = recomputed if inflation is None else float(inflation)
    if inflate != 1.0:
        pooled = pool_all(rows, inflate)
    models_in = sorted({m for (m, _, _) in pooled}, key=lambda s: (int(s[1:s.index('_')]), float(s.split('dW')[1])))
    design = {m: extrapolate(m, pooled, coeffs) for m in models_in}
    densities = sorted({rho for (_, rho, n) in pooled if n == N_REF})
    matching = {f"D{D}_rho{rho:g}": barrier_matching(pooled, D, rho) for D in FAMILIES for rho in densities
                if ROLES.get(rho) != "excluded"}
    dil, pconv = {}, {}
    for (m, rho, n), p in pooled.items():
        if n == N_REF:
            d = dilute(p, coeffs.get(m))
            d["homogeneity"] = homogeneity(p, d)
            conv_reasons = [f"{c['run']}: {', '.join(c['reasons'])}" for c in p["convergence"] if not c["passed"]]
            if _fin(p["replica_p"]) and p["replica_p"] < CONVERGENCE["replica_p"]:
                conv_reasons.append(f"replicas inconsistent (p = {p['replica_p']:.3g})")
            d["convergence"] = {"passed": not conv_reasons, "reasons": conv_reasons}
            dil[f"{m}_rho{rho:g}"] = d
            cs = p["convergence"]
            ratios = [c["sem_ratio"] for c in cs if _fin(c.get("sem_ratio"))]
            zs = [abs(c["equil_z"]) for c in cs if _fin(c.get("equil_z"))]
            pconv[f"{m}_rho{rho:g}"] = {
                "min_neff": min(c["n_eff"] for c in cs), "max_equil_z": max(zs) if zs else float("nan"),
                "sem_ratio_range": f"{min(ratios):.2f}-{max(ratios):.2f}" if ratios else "-",
                "replica_p": p["replica_p"]}
    fs = {}
    for (m, rho, n) in pooled:
        if n != N_REF and f"{m}_rho{rho:g}" not in fs:
            r = finite_size(pooled, m, rho)
            if r:
                fs[f"{m}_rho{rho:g}"] = r
    roles = roles_for(policy, density)
    statepoints = []
    for D in FAMILIES:
        fam = [m for m in models_in if m.startswith(f"D{D}_")]
        if not fam:
            continue
        design_ok = len(fam) == len(BARRIERS) and all(design[m].get("passed") for m in fam)
        for rho in densities:
            role = roles.get(rho, "not planned")
            sp = {"D": D, "rho": rho, "role": role, "design": design_ok,
                  "matching": matching.get(f"D{D}_rho{rho:g}", {}).get("passed", False)}
            ds = [dil.get(f"{m}_rho{rho:g}") for m in fam]
            ds = [d for d in ds if d]
            sp["dilute"] = len(ds) == len(BARRIERS) and all(d["passed"] for d in ds)
            sp["converged"] = len(ds) == len(BARRIERS) and all(d["convergence"]["passed"] for d in ds)
            sp["homogeneous"] = len(ds) == len(BARRIERS) and all(d["homogeneity"]["passed"] for d in ds)
            sp["dilute_verdicts"] = [d["verdict"] for d in ds]
            sp["max_virial_fraction_of_margin"] = max((d.get("virial_fraction_of_margin", float("nan")) for d in ds),
                                                      default=float("nan"))
            core = sp["design"] and sp["matching"] and sp["converged"] and sp["homogeneous"]
            if role == "excluded":
                sp["verdict"] = "excluded"
            elif core and sp["dilute"]:
                sp["verdict"] = "accepted (dilute)"
            elif core and role == "finite-density sensitivity":
                sp["verdict"] = "accepted (finite-density sensitivity)"
            elif not core:
                sp["verdict"] = "rejected"
            else:
                sp["verdict"] = "not dilute" if "not dilute" in sp["dilute_verdicts"] else "dilute-gas test inconclusive"
            sp["blocking"] = [k for k in ("design", "matching", "converged", "homogeneous", "dilute") if not sp[k]] \
                if sp["verdict"] != "excluded" else []
            statepoints.append(sp)
    reference = equilibrium_reference(pooled, coeffs, roles)
    rec = recommend(statepoints, fs, policy, density)
    ts_ok = bool(timestep_summary and timestep_summary.get("dt"))
    ready = bool(verification_passed and ts_ok and all(d.get("passed") for d in design.values())
                 and len(design) == len(FAMILIES) * len(BARRIERS)
                 and all(r["density"] is not None and r["size_validated"] for r in rec.values()))
    return {"margins": MARGINS, "convergence_criteria": CONVERGENCE, "homogeneity_criteria": HOMOGENEITY,
            "roles": {str(k): v for k, v in roles.items()}, "density_policy": policy,
            "production_density": density if policy == "common" else None, "design": design, "matching": matching, "dilute": dil,
            "pooled_convergence": pconv, "replica_calibration": dict(calib, block_error_inflation=inflate, recomputed_inflation=recomputed,
                                         inflation_policy="recomputed" if inflation is None else "fixed"),
            "methodology": METHODOLOGY, "finite_size": fs, "statepoints": statepoints, "equilibrium_reference": reference,
            "recommendation": rec, "dt": timestep_summary.get("dt") if timestep_summary else None,
            "verification_passed": verification_passed, "ready_for_stage2": ready}


def equilibrium_reference(pooled, coeffs, roles=ROLES):
    """Measured K_app(rho) = K_design (1 + y) with its CI per model and density
    (N = N_REF): the equilibrium reference for the MD validation of Stage 2."""
    ref = {}
    for (m, rho, n), p in pooled.items():
        if n != N_REF:
            continue
        K = p["K_db"]
        y = p["y"]
        e = {"rho": rho, "role": roles.get(rho, ""), "K_design": K, "K_app": K * (1 + y["est"]),
             "K_app_se": K * y["se"], "K_app_ci95": [K * (1 + y["ci95"][0]), K * (1 + y["ci95"][1])],
             "f_units": p["f_units"], "f_units_se": p["f_units_se"], "Z": p.get("Z"), "replicas": p["replicas"]}
        B = coeffs.get(m)
        if B:
            e["K_app_virial"] = K * virial.associating_gas(K, B, rho)["K_app_over_K"]
        ref.setdefault(m, []).append(e)
    for m in ref:
        ref[m].sort(key=lambda e: e["rho"])
    return ref


DENSITY_POLICIES = ("per-family", "common")


def recommend(statepoints, fs, policy="common", density=PRODUCTION_DENSITY):
    """The production density and size of each family.

    per-family: the primary candidate rho* = 0.01 if that family's state
    point is accepted as dilute, else the dilute reference 0.005, else none.
    common (the default since 2026-12-21): one fixed density for every family
    (`density`, rho* = 0.005), so that transport is compared across barriers
    and well depths without density as a confounding variable; a family
    whose state point at that density is not accepted as dilute gets none. The size is N_REF when no finite-size series of the family at
    that density differs and N > N_REF is equivalent. Sensitivity densities:
    the larger densities whose state points pass every check but the dilute
    gas (design, matching, convergence, homogeneity), i.e. accepted for the
    finite-density sensitivity study."""
    if policy not in DENSITY_POLICIES:
        raise ValueError(f"density policy {policy!r}: one of {DENSITY_POLICIES}")
    by = {D: {sp["rho"]: sp for sp in statepoints if sp["D"] == D} for D in FAMILIES}
    by = {D: v for D, v in by.items() if v}

    def dilute_ok(D, rho):
        return by[D].get(rho, {}).get("verdict") == "accepted (dilute)"

    out = {}
    for D, sps in by.items():
        if policy == "common":
            dens = density if dilute_ok(D, density) else None
        else:
            dens = next((rho for rho in (0.01, 0.005) if dilute_ok(D, rho)), None)
        series = [v for v in fs.values() if v["model"].startswith(f"D{D}_") and dens is not None and v["rho"] == dens]
        if dens is None:
            sp = by[D].get(density) if policy == "common" else None
            if sp is None:
                why = (f"no state point at rho* = {density}" if policy == "common"
                       else "no accepted dilute state point")
            elif sp["verdict"] == "rejected":
                words = {"design": "potential design", "matching": "barrier matching", "converged": "convergence",
                         "homogeneous": "homogeneity", "dilute": "dilute gas"}
                why = (f"rho* = {density} rejected: {', '.join(words.get(b, b) for b in sp.get('blocking') or [])} "
                       "not shown (state-point table); not a dilute-gas failure" if "dilute" not in
                       (sp.get("blocking") or []) else
                       f"rho* = {density} rejected: {', '.join(words.get(b, b) for b in sp.get('blocking') or [])} "
                       "not shown (state-point table)")
            else:
                why = f"rho* = {density}: {sp['verdict']}"
            size, ok = None, False
        elif not series:
            size, ok, why = N_REF, False, f"no finite-size series for D{D} at rho* = {dens}"
        elif any(x["any_different"] for x in series):
            size, ok, why = 2000, False, "N dependence detected: rerun the comparison at N = 2000 and beyond"
        elif all(x["larger_equivalent"] for x in series):
            size, ok, why = N_REF, True, f"N > {N_REF} equivalent within {MARGINS['finite_size']:.0%}"
        else:
            size, ok, why = N_REF, False, "finite-size comparison inconclusive: more sampling needed"
        sens = [rho for rho, sp in sorted(sps.items()) if dens is not None and rho > dens
                and sp["verdict"] != "excluded" and sp["design"] and sp["matching"] and sp["converged"]
                and sp["homogeneous"]]
        out[f"D{D}"] = {"density": dens, "N": size, "size_validated": ok, "note": why, "policy": policy,
                        "sensitivity_densities": sens}
    return out


def inflation_sensitivity(fixed, recomputed):
    """The verdicts of two evaluations of the same data, with the frozen and
    the recomputed block-error inflation: per state the replica-consistency
    p-value under each, and every state-point verdict, recommendation and the
    readiness that differ."""
    def rp(v):
        return {k: c.get("replica_p") for k, c in v["pooled_convergence"].items()}
    pf, pr = rp(fixed), rp(recomputed)
    thr = CONVERGENCE["replica_p"]
    states = []
    for k in sorted(pf):
        a, b = pf[k], pr.get(k)
        if a is None or b is None:
            continue
        states.append({"state": k, "p_fixed": a, "p_recomputed": b,
                       "passes_fixed": bool(a >= thr), "passes_recomputed": bool(b >= thr)})
    sp = {(x["D"], x["rho"]): x["verdict"] for x in recomputed["statepoints"]}
    diff_sp = [{"D": x["D"], "rho": x["rho"], "fixed": x["verdict"], "recomputed": sp.get((x["D"], x["rho"]))}
               for x in fixed["statepoints"] if sp.get((x["D"], x["rho"])) != x["verdict"]]
    diff_rec = {f: {"fixed": r["density"], "recomputed": recomputed["recommendation"].get(f, {}).get("density")}
                for f, r in fixed["recommendation"].items()
                if recomputed["recommendation"].get(f, {}).get("density") != r["density"]}
    return {"fixed_inflation": fixed["replica_calibration"]["block_error_inflation"],
            "recomputed_inflation": recomputed["replica_calibration"]["block_error_inflation"],
            "variance_ratio": fixed["replica_calibration"].get("variance_ratio"),
            "calibration_p": fixed["replica_calibration"].get("p"),
            "replica_tests": states,
            "replica_verdicts_changed": [x["state"] for x in states if x["passes_fixed"] != x["passes_recomputed"]],
            "statepoints_changed": diff_sp, "recommendation_changed": diff_rec,
            "ready_fixed": fixed["ready_for_stage2"], "ready_recomputed": recomputed["ready_for_stage2"]}
