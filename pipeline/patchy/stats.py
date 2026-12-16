"""Statistics: block averaging with an automatic plateau, statistical
inefficiency and effective sample size, bootstrap, replica confidence
intervals, and upper bounds for events that were never observed."""

from __future__ import annotations

import math

import numpy as np

# two-sided 95 % Student t quantiles for df = 1..30
_T95 = [12.706, 4.303, 3.182, 2.776, 2.571, 2.447, 2.365, 2.306, 2.262, 2.228, 2.201, 2.179, 2.160, 2.145,
        2.131, 2.120, 2.110, 2.101, 2.093, 2.086, 2.080, 2.074, 2.069, 2.064, 2.060, 2.056, 2.052, 2.048,
        2.045, 2.042]


def t95(df: int) -> float:
    if df <= 0:
        return float("inf")
    return _T95[df - 1] if df <= 30 else 1.96


def block_average(x, min_blocks: int = 8):
    """Flyvbjerg-Petersen blocking: the standard error of the mean at each
    blocking level, and the plateau estimate (the first level where the
    error stops growing within its own uncertainty). Returns dict with
    mean, sem, plateau_found, n_eff, levels."""
    x = np.asarray(x, dtype=float)
    n = len(x)
    if n < 2:
        return {"mean": float(x.mean()) if n else float("nan"), "sem": float("nan"), "plateau_found": False,
                "n_eff": n, "levels": []}
    mean = x.mean()
    levels = []
    y = x.copy()
    while len(y) >= min_blocks:
        m = len(y)
        var = y.var(ddof=1) / m
        err = math.sqrt(var)
        levels.append((m, err, err / math.sqrt(2 * (m - 1))))
        y = 0.5 * (y[: m // 2 * 2 : 2] + y[1 : m // 2 * 2 : 2])
    sem = levels[-1][1]
    found = False
    for k in range(len(levels) - 2):
        e0, d0 = levels[k][1], levels[k][2]
        e1, e2 = levels[k + 1][1], levels[k + 2][1]
        if abs(e1 - e0) < 2 * d0 and abs(e2 - e1) < 2 * levels[k + 1][2]:
            sem = max(e0, e1, e2)
            found = True
            break
    var0 = x.var(ddof=1) / n
    n_eff = n * var0 / sem ** 2 if sem > 0 else n
    return {"mean": float(mean), "sem": float(sem), "plateau_found": found, "n_eff": float(min(n_eff, n)),
            "levels": [(int(a), float(b)) for a, b, _ in levels]}


def statistical_inefficiency(x, max_lag=None):
    """g = 1 + 2 sum_{t>=1} (1 - t/N) C(t), summed until C first crosses zero."""
    x = np.asarray(x, dtype=float) - np.mean(x)
    n = len(x)
    if n < 4 or np.var(x) == 0:
        return 1.0
    c = acf_fft(x)
    g = 1.0
    max_lag = max_lag or n // 2
    for t in range(1, max_lag):
        if c[t] <= 0:
            break
        g += 2 * (1 - t / n) * c[t]
    return max(g, 1.0)


def acf_fft(x, normalize=True):
    """Unbiased multi-origin autocorrelation by FFT (mean removed)."""
    x = np.asarray(x, dtype=float)
    x = x - x.mean()
    n = len(x)
    f = np.fft.rfft(x, 2 * n)
    c = np.fft.irfft(f * np.conj(f))[:n] / (n - np.arange(n))
    return c / c[0] if normalize and c[0] != 0 else c


def ccf_fft(x, y):
    """<x(t0) y(t0 + t)> (unbiased, means removed), t >= 0."""
    x = np.asarray(x, float) - np.mean(x)
    y = np.asarray(y, float) - np.mean(y)
    n = len(x)
    fx = np.fft.rfft(x, 2 * n)
    fy = np.fft.rfft(y, 2 * n)
    return np.fft.irfft(np.conj(fx) * fy)[:n] / (n - np.arange(n))


def replica_ci(values, weights=None):
    """Mean over independent replicas with a 95 % t interval."""
    v = np.asarray([x for x in values if x is not None and np.isfinite(x)], dtype=float)
    k = len(v)
    if k == 0:
        return {"mean": float("nan"), "sem": float("nan"), "ci95": float("nan"), "n": 0}
    m = float(v.mean())
    if k == 1:
        return {"mean": m, "sem": float("nan"), "ci95": float("nan"), "n": 1}
    sem = float(v.std(ddof=1) / math.sqrt(k))
    return {"mean": m, "sem": sem, "ci95": t95(k - 1) * sem, "n": k}


def bootstrap(values, stat=np.mean, n=2000, seed=0):
    v = np.asarray(values, dtype=float)
    rng = np.random.default_rng(seed)
    if len(v) < 2:
        return {"mean": float(stat(v)) if len(v) else float("nan"), "lo": float("nan"), "hi": float("nan")}
    bs = np.array([stat(v[rng.integers(0, len(v), len(v))]) for _ in range(n)])
    return {"mean": float(stat(v)), "lo": float(np.percentile(bs, 2.5)), "hi": float(np.percentile(bs, 97.5)),
            "sd": float(bs.std(ddof=1))}


def poisson_upper(k: int, conf: float = 0.95) -> float:
    """Upper confidence bound on a Poisson mean after observing k events
    (k = 0: -ln(1 - conf) = 3.0 at 95 %)."""
    if k == 0:
        return -math.log(1 - conf)
    # Wilson-Hilferty approximation of the chi-square quantile 2(k+1) dof
    nu = 2 * (k + 1)
    z = 1.6448536 if conf == 0.95 else 2.3263479
    q = nu * (1 - 2 / (9 * nu) + z * math.sqrt(2 / (9 * nu))) ** 3
    return q / 2


def kaplan_meier(durations, observed):
    """Kaplan-Meier survival with right censoring. Returns (times, S)."""
    d = np.asarray(durations, float)
    e = np.asarray(observed, bool)
    order = np.argsort(d)
    d, e = d[order], e[order]
    n = len(d)
    times, surv = [0.0], [1.0]
    s = 1.0
    at_risk = n
    i = 0
    while i < n:
        t = d[i]
        j = i
        deaths = 0
        while j < n and d[j] == t:
            deaths += int(e[j])
            j += 1
        if deaths:
            s *= 1 - deaths / at_risk
            times.append(float(t))
            surv.append(s)
        at_risk -= j - i
        i = j
    return np.array(times), np.array(surv)
