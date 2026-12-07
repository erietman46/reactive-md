# Task 11 results: pressure and shear viscosity

**Status: not yet run.** The table between the `auto` markers is written
by `collect.py --update-results`.

## Benchmark

The Lennard-Jones fluid at T* = 0.722, rho* = 0.8442 (argon, cut-off 2.5
sigma): eta* = 3.24 for the full potential (Meier, Laesecke and Kabelac,
J. Chem. Phys. 121, 3671 (2004)); the truncated potential may differ by a
few percent.

## Pressure and viscosity

Per point the mean +- standard error over the replicas. The Green-Kubo
and Helfand columns must agree within their errors; so must xy, xz, yz
and the normal differences (isotropy), the sizes N = 256 ... 1024 and the
two time steps.

<!-- auto:viscosity:begin -->
(pending: `python3 collect.py $RUNS_ROOT/task11-viscosity --update-results --plots`)
<!-- auto:viscosity:end -->

## Choices to document

- stress sampling every 10 fs (every step in `short`), correlation window
  and plateau window (from the running integrals);
- trajectory length 2 ns NVE per replica, 5 replicas;
- the short-time constraint and rotational contribution (series `short`).

## Conclusions

(to be written: benchmark agreement; eta and p of NO2 and the toys at
matched T, rho and composition)
