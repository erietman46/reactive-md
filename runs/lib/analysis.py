"""The analysis shared by the collect.py scripts: reading the tables of
a run, block averages, autocorrelation times, Green-Kubo integrals and
the units. Needs numpy (`module load` the SciPy-bundle on Snellius, see
config.sh).
"""

import json
import math
import re
from pathlib import Path

import numpy as np

from common import EPSILON_K, MASS_AMU, SIGMA_A, tau_fs

KB = 1.380649e-23
AMU = 1.66053906660e-27
#: Reduced pressure p* = p sigma^3 / epsilon, from Pa.
P_STAR_PER_PA = (SIGMA_A * 1e-10) ** 3 / (EPSILON_K * KB)
#: Reduced viscosity eta* = eta sigma^2 / sqrt(m epsilon), from Pa s.
ETA_STAR_PER_PA_S = (SIGMA_A * 1e-10) ** 2 / math.sqrt(MASS_AMU * AMU * EPSILON_K * KB)
#: Reduced thermal conductivity lambda* = lambda sigma^2 sqrt(m/epsilon) / k_B.
LAMBDA_STAR_PER_W_M_K = (SIGMA_A * 1e-10) ** 2 * math.sqrt(MASS_AMU * AMU / (EPSILON_K * KB)) / KB
#: Reduced self-diffusion D* = D sqrt(m/epsilon) / sigma, from m^2/s.
D_STAR_PER_M2_S = math.sqrt(MASS_AMU * AMU / (EPSILON_K * KB)) / (SIGMA_A * 1e-10)


def manifest(campaign):
    return json.loads((Path(campaign) / "manifest.json").read_text())


def table(path):
    """A CSV table of `mc` as {column: numpy array}; None if missing."""
    path = Path(path)
    if not path.exists():
        return None
    with path.open() as f:
        header = f.readline().strip().split(",")
    if path.stat().st_size == 0:
        return None
    data = np.genfromtxt(path, delimiter=",", skip_header=1, dtype=float, ndmin=2, invalid_raise=False)
    if data.size == 0:
        return {h: np.array([]) for h in header}
    return {h: data[:, k] for k, h in enumerate(header)}


def text_table(path):
    """A CSV table with text columns as a list of dicts (str values)."""
    path = Path(path)
    if not path.exists():
        return []
    lines = path.read_text().splitlines()
    header = lines[0].split(",")
    return [dict(zip(header, line.split(","))) for line in lines[1:] if line]


def status(run_dir):
    """The `status` of stdout.txt: completed, interrupted, failed, or missing."""
    p = Path(run_dir) / "stdout.txt"
    if not p.exists():
        return "missing"
    m = re.search(r"status\s*:\s*(\w+)", p.read_text())
    return m.group(1) if m else "running"


def report_rows(run_dir, name):
    """The rows of a named block of the stdout report (e.g. the moves of
    Monte Carlo) as lists of strings, or []."""
    p = Path(run_dir) / "stdout.txt"
    if not p.exists():
        return []
    rows = []
    for line in p.read_text().splitlines():
        cells = line.split()
        if cells and cells[0] == name:
            rows.append(cells[1:])
    return rows


def block_average(x, blocks=10):
    """The mean and its standard error from `blocks` block means."""
    x = np.asarray(x, dtype=float)
    x = x[np.isfinite(x)]
    if len(x) < blocks:
        return (float(np.mean(x)) if len(x) else float("nan")), float("nan")
    n = len(x) // blocks
    means = x[: n * blocks].reshape(blocks, n).mean(axis=1)
    return float(means.mean()), float(means.std(ddof=1) / math.sqrt(blocks))


def mean_sem(values):
    """The mean and standard error of independent values (replicas)."""
    v = np.asarray([x for x in values if x is not None and np.isfinite(x)], dtype=float)
    if len(v) == 0:
        return float("nan"), float("nan")
    if len(v) == 1:
        return float(v[0]), float("nan")
    return float(v.mean()), float(v.std(ddof=1) / math.sqrt(len(v)))


def autocorrelation(x, max_lag=None):
    """The normalised autocorrelation of x (FFT, mean removed)."""
    x = np.asarray(x, dtype=float)
    x = x - x.mean()
    n = len(x)
    if n < 2 or not np.any(x):
        return np.array([1.0])
    f = np.fft.rfft(x, 2 * n)
    acf = np.fft.irfft(f * np.conjugate(f))[:n]
    acf /= np.arange(n, 0, -1)
    acf /= acf[0]
    return acf[: max_lag or n // 2]


def integrated_time(x, c=5.0):
    """The integrated autocorrelation time in samples (Sokal's window
    M >= c tau) and the effective sample size."""
    acf = autocorrelation(x)
    tau = 0.5
    for m in range(1, len(acf)):
        tau += acf[m]
        if m >= c * tau:
            break
    tau = max(tau, 0.5)
    return float(tau), float(len(x) / (2 * tau))


def correlation(x, y=None, max_lag=None):
    """The unnormalised cross-correlation <x(0) y(t)> over lags (FFT),
    mean removed: for the Green-Kubo integrals."""
    x = np.asarray(x, dtype=float) - np.mean(x)
    y = x if y is None else np.asarray(y, dtype=float) - np.mean(y)
    n = len(x)
    fx = np.fft.rfft(x, 2 * n)
    fy = fx if y is x else np.fft.rfft(y, 2 * n)
    c = np.fft.irfft(np.conjugate(fx) * fy)[:n] / np.arange(n, 0, -1)
    return c[: max_lag or n // 2]


def running_integral(c, dt):
    """The trapezoid running integral of c sampled every dt."""
    out = np.zeros_like(c)
    out[1:] = np.cumsum(0.5 * (c[1:] + c[:-1])) * dt
    return out


def plateau(running, t, start, end):
    """The mean of a running integral over [start, end] (its plateau)."""
    sel = (t >= start) & (t <= end)
    return float(np.mean(running[sel])) if np.any(sel) else float("nan")


def linear_fit(t, y, start, end):
    """The slope and intercept of y(t) over [start, end] (least squares)."""
    t, y = np.asarray(t), np.asarray(y)
    sel = (t >= start) & (t <= end) & np.isfinite(y)
    if np.count_nonzero(sel) < 2:
        return float("nan"), float("nan")
    slope, intercept = np.polyfit(t[sel], y[sel], 1)
    return float(slope), float(intercept)


SHEAR = ("xy", "xz", "yz")


def stress_series(t, terms=("kinetic", "core", "patch", "constraint")):
    """The site pressure tensor components (Pa) of a stress_tensor table
    as {component: series}: the sum of `terms` (default the full site
    tensor kinetic + core + patch + constraint; the molecular one is
    ("kinetic_com", "molecular_virial"))."""
    comps = ("xx", "xy", "xz", "yx", "yy", "yz", "zx", "zy", "zz")
    return {c: sum(t[f"{term}_{c}_Pa"] for term in terms) for c in comps}


def green_kubo_viscosity(stress, dt_fs, volume_a3, temperature_k, max_lag_fs, window_fs):
    """The shear viscosity in Pa s from the site pressure tensor series:
    eta = V / kT int <dP_ab(0) dP_ab(t)> dt for ab = xy, xz, yz (the
    symmetrised off-diagonals) and the two traceless normal differences
    (xx - yy)/2, (yy - zz)/2 (weighted as in the isotropic average).

    Returns per component the running integral (Pa s) over lags, the
    lags (fs), and the plateau mean over `window_fs` = (start, end)."""
    v = volume_a3 * 1e-30
    pref = v / (KB * temperature_k)
    lags = int(max_lag_fs / dt_fs)
    out = {}
    series = {ab: 0.5 * (stress[ab] + stress[ab[::-1]]) for ab in SHEAR}
    series["xx-yy"] = 0.5 * (stress["xx"] - stress["yy"])
    series["yy-zz"] = 0.5 * (stress["yy"] - stress["zz"])
    t = np.arange(lags) * dt_fs
    for name, x in series.items():
        c = correlation(x, max_lag=lags)
        run = pref * running_integral(c, dt_fs * 1e-15)
        out[name] = {"running": run, "plateau": plateau(run, t[: len(run)], *window_fs)}
    shear = [out[ab]["plateau"] for ab in SHEAR]
    return out, t, float(np.mean(shear))


def write_csv(path, header, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as f:
        f.write(",".join(header) + "\n")
        for row in rows:
            f.write(",".join(fmt(x) for x in row) + "\n")


def fmt(x, digits=6):
    if isinstance(x, str):
        return x
    if x is None or (isinstance(x, float) and not math.isfinite(x)):
        return "nan"
    if isinstance(x, (int, np.integer)):
        return str(int(x))
    return f"{x:.{digits}g}"


def pm(mean, err, digits=3):
    """'mean +- err' or 'mean' when the error is unknown."""
    if mean is None or not math.isfinite(mean):
        return "n/a"
    if err is None or not math.isfinite(err):
        return f"{mean:.{digits}g}"
    return f"{mean:.{digits}g} +- {err:.2g}"


def maybe_pyplot():
    """matplotlib.pyplot with the Agg backend, or None when missing."""
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        return plt
    except ImportError:
        return None


__all__ = ["tau_fs"]
