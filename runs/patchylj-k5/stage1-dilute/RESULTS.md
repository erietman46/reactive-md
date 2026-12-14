# Stage 1, dilute (PatchyLJ, constant-K family K = 5 sigma^3): results

NVT Monte Carlo with AVBMC of the five members of models/patchy_lj/K5
(B = 1.5, 3, 5, 7, 10 kT) in the dilute gas, T* = 1: rho* = 0.005, 0.01,
0.02, 0.03 and 0.04 at N = 256 with 2 replicas and 100 000 + 1 000 000
cycles (stage1-grid-dilute); rho* = 0.05 reused from stage1-grid (N = 256,
2 replicas, 50 000 + 200 000 cycles) and stage1-size (N = 1024); and
N = 1024 checks of the selected densities (stage1-size-dilute). The
chemical bond criterion of stage 1 (R < r_top and U < -3 eps).

The questions: does the measured K converge to the pair K (K_chem of the
family table, 4.971 ... 4.999 sigma^3) as the density falls; which
deviations are genuine nonideality and which are sampling; and which
densities are a homogeneous, dilute, matched and populated gas for the
MD of stages 2 and 3? The method and every criterion:
runs/patchylj/stage1-screening/dilute.py. `./full.sh collect-dilute`
fills in the block below, dilute_database.json and plots/; the
conclusions follow it.

<!-- auto:dilute:begin -->
<!-- auto:dilute:end -->

## Conclusions

To be written from the block above once the cluster results are in.
