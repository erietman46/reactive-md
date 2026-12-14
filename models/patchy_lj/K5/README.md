# PatchyLJ family K = 5 sigma^3

Five PatchyLJ models with the same association constant K = 5 sigma^3
at T* = 1 and the PMF barriers dW = 1.5, 3, 5, 7 and 10 kT. They keep
the dimer geometry and the core of the toys of the table one level up
(r_b = 0.85 sigma, theta_max = 25 deg, dtheta = 8 deg; shifted-force core
at 2.5 sigma). Only eps_b and w_b differ between them.

| file | holds |
|---|---|
| `patchyLJ_K5_family.csv` | the members: parameters, K, the PMF extrema, the diagnostics (read by `scripts/patchylj_model.py`, specs `patchy:K=5,B=3`) |
| `diagnostics.json` | the same with the verification of the old table, the flags and the depth scan |
| `REPORT.md` | the generated report: why the old K is ~1e7, the family, the bonded well, forces and torques, trimer suppression, composition, flags |
| `plots/` | the PMFs, the facing energy and force, the torque of the patch switch, the composition against density |
| `temperature/` | K(T), the PMF barrier and the association thermodynamics at T* = 0.95 … 1.05, the members as tabled (no refit): `K_of_T.csv`, `REPORT.md`, `K_of_T.png` |

Made by

```bash
python3 scripts/patchylj_family.py solve --K 5 --barriers 1.5 3 5 7 10
```

which refuses to overwrite this folder (`--force` rebuilds it). The
table of the toys (`../toy_patchyLJ_controlled_barrier_D1-10_B1-10.csv`)
and its results are unchanged. Runs: `runs/patchylj-k5`.

## The temperature dependence (no refit)

```bash
python3 scripts/patchylj_family.py temperature   # T* = 0.95, 0.975, 1, 1.025, 1.05 -> temperature/
```

Pair quadrature, with the bond criterion of the runs held fixed
(R < r_top(T* = 1), U < −3 ε). Energies are in ε (= kT at T* = 1), with
the standard state 1 σ⁻³:

| B (kT) | K_chem at T* 0.95 / 1 / 1.05 (σ³) | ΔU_assoc (ε) | ΔS_assoc (k) | ΔW at 0.95 / 1.05 (kT) | barrier energy part (ε) |
|---|---|---|---|---|---|
| 1.5 | 7.92 / 4.97 / 3.27 | −8.83 | −7.22 | 1.52 / 1.48 | 0.46 |
| 3 | 8.09 / 4.99 / 3.23 | −9.15 | −7.54 | 3.20 / 2.83 | 3.72 |
| 5 | 8.20 / 5.00 / 3.20 | −9.40 | −7.79 | 5.43 / 4.63 | 8.01 |
| 7 | 8.28 / 5.00 / 3.17 | −9.56 | −7.96 | 7.66 / 6.43 | 12.31 |
| 10 | 8.35 / 5.00 / 3.15 | −9.73 | −8.12 | 11.01 / 9.13 | 18.79 |

- **K is matched at T* = 1 only.** All five share K at T* = 1 by
  construction, but their association energies differ: ΔU runs from
  −8.8 to −9.7 ε, and a 0.9 kT larger entropy loss compensates. The
  higher barriers therefore have a steeper van 't Hoff slope:
  K(0.95)/K(1.05) is 2.42 at B = 1.5 and 2.65 at B = 10. At ±5 % in T the
  barriers still agree within 5.4 % (T* = 0.95) and 3.9 % (T* = 1.05),
  inside the 10 % matching tolerance of stage 1.
- **K is very sensitive to temperature.** d ln K / d ln T = ΔU/kT ≈ −9.4:
  a 1 % error in the mean temperature changes K by about 9 % and f_d
  by 5–9 % (ρ* = 0.05 … 0.01). The MD of stages 2 and 3 must hold the mean
  temperature to a few tenths of a percent (NVE after a long SVR
  equilibration, with the mean temperature checked) for the
  composition to stay matched.
- **The barriers are mostly energetic.** The free-energy barrier ΔW is
  largely an energy barrier: its energy part is 0.46–18.8 ε. A negative
  entropy part partly compensates it (−T ΔS‡ from +1.0 to −8.8 ε). The
  barriers therefore fall with temperature: B = 10 runs from 11.0 kT at
  T* = 0.95 to 9.1 kT at 1.05, while B = 1.5 hardly changes. Their
  ordering, and their spacing in kT, hold across the range.
- Every value is checked twice: the van 't Hoff ΔU agrees with the
  Boltzmann-weighted bond energy within 0.002 ε at every T, and K
  (R < R_c) stays within 0.4 % of the PMF integral at the PMF's own
  r_top(T).

