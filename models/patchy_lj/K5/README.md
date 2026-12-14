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

Made by

```bash
python3 scripts/patchylj_family.py solve --K 5 --barriers 1.5 3 5 7 10
```

which refuses to overwrite this folder (`--force` rebuilds it). The
table of the toys (`../toy_patchyLJ_controlled_barrier_D1-10_B1-10.csv`)
and its results are unchanged. Runs: `runs/patchylj-k5`.
