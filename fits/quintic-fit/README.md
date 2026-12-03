# Quintic fit (parallel histogram)

`fit_radial.cpp` from Fit 7 with two changes:

1. The size and depth switches use the quintic smoothstep
   `S(y) = 6y^5 - 15y^4 + 10y^3` (roadmap Eq. 3) instead of the cubic `y^2 (3 - 2y)`.
2. The Monte Carlo histogram of the patch distance `s` runs in parallel with OpenMP.
   The sampling method is unchanged. Each radial point now has its own
   `std::mt19937` seeded from `(42, i)`, so the histogram is identical for any
   thread count. It is statistically the same as the old single global
   generator, but not the same random stream.

Set the thread count with `OMP_NUM_THREADS`. On 4 cores the histogram builds
4.2x faster than on one. At the default 1e8 samples per radial point this
should take about 45 min on 4 cores.

The thermodynamic fit after the histogram is still single-threaded and unchanged.

The starting values hard-coded in `fit_radial.cpp` are still the cubic Fit 7
ones. For the quintic model, start from the roadmap Table 1 values:

```bash
./fit_radial 26.9750 298.15 0.70
```

(`s_lo`, `z_hi` and `k0` are set in the source, not on the command line.)
