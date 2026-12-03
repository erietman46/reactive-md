"""The orientation-averaged pair PMF of the anchor model from a saved
patch-distance histogram (histogram.hpp), for any switch parameters.

fit_radial fixes k0, s_lo, z_hi and s_hi in its source; this script
evaluates a given parameter set without changing it. For each radial
point R_i the histogram gives P(s | R_i), so

    g0(R) = sum over s bins of P(s | R) exp(-U(R, s) / T*),   W(R) = -ln g0(R),

with U = 4 eps(s) [(k(s)/R)^12 - (k(s)/R)^6], k and eps switched by the
quintic smoothstep, all in units of sigma and epsilon. It prints the
well, the barrier top, the mean bonded separation and K_n for the bond
criterion R < Rc, and writes the PMF in the column layout of fit_radial.

Usage:
    python3 pmf_from_histogram.py HISTOGRAM T_K k0 delta s_lo s_hi z_lo z_hi [Rc] [out.dat]
"""

import math
import sys

import numpy as np

SIGMA_ANGSTROM = 3.727
EPSILON_K = 262.17


def read_histogram(path):
    """The spec and the per-radial-point (bin, count) arrays of a histogram file."""
    with open(path, "rb") as f:
        def take(dtype, count=1):
            item = np.dtype(dtype)
            return np.frombuffer(f.read(item.itemsize * count), dtype)

        spec = {
            "anchor": take("<f8")[0],
            "nr": int(take("<i4")[0]),
            "r_step": take("<f8")[0],
            "max_bin": int(take("<i4")[0]),
            "bin_size": take("<f8")[0],
            "samples": int(take("<i8")[0]),
        }
        rows = []
        for _ in range(spec["nr"]):
            n = int(take("<i8")[0])
            rows.append(take("<i4", 2 * n).reshape(-1, 2))
    return spec, rows


def smoothstep(y):
    """S(y) = 6y^5 - 15y^4 + 10y^3, flat outside [0, 1]."""
    y = np.clip(y, 0.0, 1.0)
    return y**3 * (10.0 + y * (-15.0 + 6.0 * y))


def boltzmann_average(spec, rows, t_star, k0, delta, s_lo, s_hi, z_lo, z_hi):
    """R_i and g0(R_i) on the radial grid of the histogram."""
    r = np.arange(1, spec["nr"] + 1) * spec["r_step"]
    g = np.zeros(spec["nr"])
    for i, counts in enumerate(rows):
        s = (counts[:, 0] + 0.5) * spec["bin_size"]
        k = k0 + (1.0 - k0) * smoothstep((s - s_lo) / (s_hi - s_lo))
        eps = delta + (1.0 - delta) * smoothstep((s - z_lo) / (z_hi - z_lo))
        q6 = (k / r[i]) ** 6
        u = 4.0 * eps * q6 * (q6 - 1.0) / t_star
        keep = u < 700.0
        g[i] = np.sum(counts[keep, 1] * np.exp(-u[keep])) / spec["samples"]
    return r, g


def main():
    if len(sys.argv) < 9:
        sys.exit(__doc__)
    path = sys.argv[1]
    temperature, k0, delta, s_lo, s_hi, z_lo, z_hi = map(float, sys.argv[2:9])
    rc = float(sys.argv[9]) if len(sys.argv) > 9 else 0.70
    out = sys.argv[10] if len(sys.argv) > 10 else None

    spec, rows = read_histogram(path)
    t_star = temperature / EPSILON_K
    r, g = boltzmann_average(spec, rows, t_star, k0, delta, s_lo, s_hi, z_lo, z_hi)
    w = -np.log(np.where(g > 0, g, np.nan))  # in kT

    # The well and the barrier top below the LJ minimum 2^(1/6).
    window = (r > 2.0 * spec["anchor"] - 0.1) & (r < 2.0 ** (1.0 / 6.0))
    rw, ww = r[window], w[window]
    i_well = int(np.nanargmin(ww))
    i_top = i_well + int(np.nanargmax(ww[i_well:]))
    bonded = r < rc
    weight = r[bonded] ** 2 * g[bonded]
    k_n = 2.0 * math.pi * np.sum(weight) * spec["r_step"]
    mean_bonded = np.sum(r[bonded] * weight) / np.sum(weight)

    print(f"well    W = {ww[i_well]:.3f} kT at R = {rw[i_well]:.3f} sigma")
    print(f"barrier W = {ww[i_top]:.3f} kT at R = {rw[i_top]:.3f} sigma")
    print(f"mean bonded separation (R < {rc} sigma) = {mean_bonded * SIGMA_ANGSTROM:.4f} A")
    print(f"K_n = {k_n:.6g} sigma^3")

    if out:
        with open(out, "w") as f:
            f.write("# R/sigma g(R) F/epsilon F/(kBT) log(g)\n")
            for ri, gi, wi in zip(r, g, w):
                log_g = math.log(gi) if gi > 0 else -math.inf
                f.write(f"{ri:.6g} {gi:.12g} {wi * t_star:.12g} {wi:.12g} {log_g:.12g}\n")


if __name__ == "__main__":
    main()
