# Fit 7: anchor-model optimization

The final parameters from fitting the anchor/patch model of NO2 dimerization
(2 NO2 <-> N2O4) to the NIST JANAF ln Kp(T) and dH(T) values for 250-500 K.
The fitting program is `fit_radial.cpp`.

## Model

Each particle carries one site at `anchor` (in units of sigma) from its centre.
The two sites interact through a Lennard-Jones potential whose size and depth
both depend on the site-site distance `s`:

```text
u(r, s) = 4 eps(s) [ (k(s)/r)^12 - (k(s)/r)^6 ]
k(s)    = k0 + (1 - k0) S(s; s_lo, s_hi)
eps(s)  = Delta + (1 - Delta) S(s; z_lo, z_hi)
S(s; lo, hi) = smoothstep of clamp((s - lo)/(hi - lo), 0, 1)
```

The reference LJ values are sigma = 3.727 A and eps/kB = 262.17 K (Polat et al.).
A pair counts as a dimer when its centre distance R < Rb.

## Final parameters (`fit_parameters.dat`)

| Parameter | Value | Meaning |
|-----------|-------|---------|
| `Delta`   | 26.8048542326 | well depth at the site contact, in units of eps |
| `s_lo`    | 0.0104905096054 | lower bound of the size switch (sigma) |
| `s_hi`    | 0.55 | upper bound of the size switch (sigma), fixed |
| `z_lo`    | 0.0104905096054 | lower bound of the depth switch (sigma), tied to `s_lo` |
| `z_hi`    | 0.0698544968279 | upper bound of the depth switch (sigma) |
| `Rb`      | 0.7 | dimer cut-off on R (sigma) |
| `anchor`  | 0.325 | site offset from the centre (sigma) |
| `k0`      | 0.5904 | contact size factor |
| `E`       | 0.000911286206602 | final objective (mean squared ln Kp and dH/RT error) |

## Fit quality

From `Kp_fit.dat` and `dimer_distance.dat`:

- ln Kp is within 0.005 of JANAF and dH is within 0.14 kJ/mol of JANAF over 250-500 K.
- The mean dimer separation at 298.15 K is 2.4139 A. The target was 2.4136 A, so the
  geometry loop finished after its first iteration with k0 = 0.5904.

## Files

| File | Contents |
|------|----------|
| `fit_radial.cpp`, `Makefile` | fitting program (`make run`, `make plot`) |
| `fit_parameters.dat` | final parameters |
| `fit_error.dat` | simplex history: iteration, E, Delta, z_lo, z_hi |
| `geometry_fit.dat` | outer k0 loop: iteration, k0, mean R (A), E |
| `Kp_fit.dat` | T, JANAF ln K, model ln K, JANAF dH, model dH |
| `dimer_distance.dat` | T, mean R/sigma, mean R (A) |
| `radial_pmf.dat` | orientation-averaged g(R) and PMF at 298.15 K |
| `plots.gp` | gnuplot script for the PMF and g(R) plots |

## Running it again

The starting values hard-coded in `fit_radial.cpp` (`Delta` 26.8057,
`s_lo = z_lo` 0.010779, `z_hi` 0.069422) are the starting point of this run,
not the final result. Use the values above. Usage:

```bash
./fit_radial [Delta] [T in K] [Rb/sigma] [samples per R]
```

The default sampling is 1e8 site pairs per radial point. That takes a long time
and a lot of memory.
