# Task 8 results: chemical equilibrium and trimer formation

**Status: not yet run.** The tables between the `auto` markers are written
by `collect.py --update-results`; the text outside them is to be written
when the numbers are in.

Definitions: a pair is bonded when its centres lie closer than R_c
(0.86 sigma = 3.20522 A for NO2, the top of the barrier in F(R); 0.78
sigma = 2.90706 A, the barrier top R_h, for every toy). With N_M monomers and N_D dimers (connected components of
the bond graph of size 1 and 2) in the volume V,

    f_d = 2 N_D / N,   K_n = <N_D> V / <N_M>^2,   K_p = K_n p0 / (k_B T),  p0 = 1 bar,

and Delta H = k_B T^2 d ln K_p / dT (van 't Hoff, a quadratic fit in 1/T,
per mole), Delta C_p = d Delta H / dT. The dilute NO2 runs use the Lennard-Jones
truncated and shifted at 2.5 sigma, as the Monte Carlo of the model
description (controlled-barrier NO2).

## Targets

- NO2: ln K_p against NIST-JANAF and the model description (Table 2:
  model column within -0.054/+0.076 of JANAF from 250 to 500 K, 1.881 at
  298.15 K) and against its Monte Carlo (Table 3, ln K_p = 1.873 +- 0.008 at
  298.15 K); Delta H = -57.98 kJ/mol at 298.15 K; <R>_b = 2.4136 A at
  298.15 K; trimers about one sample in 1e5.
- Toys: K_n at the design temperature T* = 1 against the K of the
  generator (toy_observables.json; it depends on D only, B sets the
  kinetics); the toy-table series checks all 190.
- Finite densities: Monte Carlo and molecular dynamics (from the Monte Carlo
  state) agree on f_d; trimers are reported, with how many of their bonds
  are chemical (anchors in the bonded basin) and snapshots of their
  geometries (`cluster_snapshots.production.xyz` of the runs).

## Dilute limit: K_n, ln K_p, Delta H

<!-- auto:dilute:begin -->
(pending: `python3 collect.py $RUNS_ROOT/task08-equilibrium --update-results`)
<!-- auto:dilute:end -->

## Finite densities: f_d, clusters, MC against MD

<!-- auto:density:begin -->
(pending)
<!-- auto:density:end -->

## Trimers: chemical bonds per cluster of three

<!-- auto:trimers:begin -->
(pending)
<!-- auto:trimers:end -->

## Every toy against the generator (toy-table)

<!-- auto:toy-table:begin -->
(pending: `python3 make_inputs.py --series toy-table`, then collect.py)
<!-- auto:toy-table:end -->

## The bond criterion

<!-- auto:rc:begin -->
(pending)
<!-- auto:rc:end -->

## Conclusions

(to be written: agreement with JANAF and the note, the bonded-basin
criterion per toy, whether trimers are significant at liquid densities and
whether they are false positives of the radial criterion)
