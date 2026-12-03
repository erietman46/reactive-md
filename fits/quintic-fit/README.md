# Quintic fit and the patch-distance histogram

`fit_radial.cpp` is the Fit 7 fitting program with four changes:

1. The size and depth switches use the quintic smoothstep
   `S(y) = 6y^5 - 15y^4 + 10y^3` (roadmap Eq. 3) instead of the cubic `y^2 (3 - 2y)`.
2. The Monte Carlo histogram of the patch distance `s` is sampled in parallel
   with OpenMP. The sampling method is unchanged. Each radial point has its own
   `std::mt19937` seeded from `(42, i)`, so the histogram is identical for any
   thread count. It is statistically the same as the old single global
   generator, but not the same random stream.
3. The histogram is saved and reused (`histogram.hpp`). It depends only on the
   geometry (anchor, radial grid, `s` bins) and the sample count, not on the
   potential, so it is sampled once and every later fit or model with the same
   anchor loads it. The file name records the geometry and the sample count,
   for example `histogram_a0.325_dr0.005_nr1160_ds0.0001_n100000000.bin`.
   A saved file gives exactly the same results as sampling again.
4. `s_hi` and the starting `k0`, `s_lo = z_lo` and `z_hi` can be given on the
   command line (arguments 5 to 8). Without them the values in the source are
   used, so the fit runs exactly as before.

Set the thread count with `OMP_NUM_THREADS`. On 4 cores the histogram builds
4.2x faster than on one. The thermodynamic fit after it is unchanged and
single-threaded.

The starting values hard-coded in `fit_radial.cpp` are still the cubic Fit 7
ones. For the quintic model, start from the roadmap Table 1 values:

```bash
./fit_radial 26.9750 298.15 0.70 100000000 0.55 0.5906 0.005397 0.072561
```

The arguments are `Delta T Rb samples s_hi k0 s_lo z_hi`. With `Rb = 0` the
program only writes the PMF for the given parameters. All outputs go to the
current directory, so run each fit of a sweep in its own directory with a
link to the saved histogram:

```bash
mkdir shi_0.40 && cd shi_0.40
ln -s ../histogram_a0.325_dr0.005_nr1160_ds0.0001_n100000000.bin .
../fit_radial 26.9750 298.15 0.70 100000000 0.40
```

`pmf_from_histogram.py` evaluates the PMF of any parameter set from the saved
histogram without fitting.

## Toy models with the histogram

`toy_eval.cpp` re-evaluates the 12,764 toy models of `Toy_model_generator_2.html`
(exported to `toy_models.tsv`) with the Monte Carlo histogram instead of the page's
Gauss-Legendre quadrature. The observables follow the page's `observables()`
exactly: `R_b`, `D`, `R_h`, `B` (relative to the outer minimum, `W(R_h) + 1`) and
`K_n = 2 pi int_0^{R_h} R^2 g0 dR`. Reduced units, `T* = 1`, `a = 0.2`, radial grid
0.005 up to `R = 1.3`.

```bash
./toy_eval toy_models.tsv 100000000 toy_histogram.tsv
```

It writes both methods' values side by side and prints the median and largest
differences.

### Results with 1e8 samples (`results/toy_histogram_n1e8.tsv`)

Every one of the 12,764 models finds its barrier. Histogram against quadrature:

| Quantity | Median difference | Largest difference |
|---|---|---|
| D (epsilon) | 0.0017 | 1.08 |
| B (epsilon) | 0.0029 | 0.43 |
| R_h (sigma) | 0.0003 | 0.004 |
| K_n (relative) | 9e-5 | 0.036 |

Only 256 models (2%) differ in B by more than 0.05 epsilon. The large
differences have two causes:

* **A depth switch narrower than the bins.** 340 models have
  `z_hi - z_lo < 0.002 sigma` (as little as 0.001 sigma, ten bins of 1e-4 over
  which the depth changes by about 22 epsilon). Evaluating `U` at the bin
  centre is then poor, and `D` is off by up to 1.08 epsilon (mean 0.15). For all
  other models the mean `|dD|` is 0.007. Finer `s` bins would fix this.
* **The highest barriers (B >= 18).** `exp(-B)` comes from rare orientations,
  and the barrier height is still noisy at the 0.4 epsilon level.

The histogram `histogram_a0.2_dr0.005_nr260_ds0.0001_n100000000.bin` (15 MB) is
committed, so `toy_eval` loads it instead of spending about 20 minutes sampling.

### Too few samples

The Monte Carlo histogram cannot resolve the highest barriers. At the barrier top
`g0 ~ exp(-B)`, which comes from rare orientations whose `s` bins stay empty when
the sample count is too low. `W` is then infinite there and no barrier is found.
With 1e6 samples this happens for 561 of the 12,764 models (all with `D = 1` and
`B >= 13.5`). The quadrature integrates those tails exactly.

`toy_models.tsv` was exported from the page's embedded database with:

```bash
sed -n 255p Toy_model_generator_2.html | sed 's/^<script[^>]*>//; s/<\/script>$//' |
  jq -r '["switching","D_target","B_target","k0","delta","s_lo","s_hi","z_lo","z_hi","D","B","R_h","K_n","source"],
         (.[] | [.switching_bounds,.D_target,.B_target,.k0,.delta,.s_lo,.s_hi,.z_lo,.z_hi,.D,.B,.R_h,.K_n,.source]) | @tsv'
```
