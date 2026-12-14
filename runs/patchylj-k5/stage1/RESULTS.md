# Stage 1 (PatchyLJ, constant-K family K = 5 sigma^3): results

NVT Monte Carlo with AVBMC of the five members of models/patchy_lj/K5
(B = 1.5, 3, 5, 7, 10 kT) at rho* = 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6
and T* = 1: the grid (N = 256, 2 replicas) and the size check (N = 1024,
1 replica), 50 000 equilibration and 200 000 production cycles, the
chemical bond criterion (R < r_top and U < -3 eps). The questions: is
each point one homogeneous fluid, is the composition the same for every
barrier (matched K), and is it useful (0.1 <= f_d <= 0.9, few
aggregates)? `collect.py --update-results --results-dir` fills in the
table below and writes screening_database.json next to it; the
conclusions follow it.

<!-- auto:screening:begin -->
<!-- auto:screening:end -->
