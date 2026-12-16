# Stage 1: the equilibrium of the K5 family (Tasks 1.3, 1.4)

NVT Monte Carlo with AVBMC (`mc`, the Rust Monte Carlo) of every member of
the K5 family ($K = 5\,\sigma^3$, $\Delta W$ = 6.5-10 $k_BT$, ShiftedForce
core) at $\rho^*$ = 0.005, 0.01, 0.02, 0.05, $T^* = 1$: `make_inputs.py`,
`collect.py` ([../README.md](../README.md)).

The columns: $f_d$ the fraction of molecules in dimers (replica mean and
standard error), $f_d$ ideal that of the ideal associating gas with the
quadrature $K$, $K_n = f_d / (2\rho(1 - f_d)^2)$, $Z = P/(\rho k_BT)$
against $1 - f_d/2$ (ideal association) and with the second virial
coefficient $B_\text{rest}$ of the pairs that are not dimers (from the PMF
beyond $\bar r$: $-3.26\,\sigma^3$, the core's attraction), the mean bond
length against the quadrature, the molecules in clusters of three or more
(and how many of their bonds are patch bonds), and the homogeneity of the
trajectory frames (S at the smallest wavevector, the dispersion of the
cell counts; 1 for an ideal gas).

<!-- auto:equilibrium:begin -->
<!-- auto:equilibrium:end -->

$K_n(\rho) = K_0 + K_1\rho$ per member, a weighted fit over the four
densities: $K_0$ is the sampled $K$ of the model.

<!-- auto:k-limit:begin -->
<!-- auto:k-limit:end -->
