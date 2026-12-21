# Gate files

`stage1.json` and `stage2.json` are written by `stage1.py gate --write` and
`stage2.py gate --write` from the collected cluster results. They hold the
approved and rejected model-state combinations with the reasons, the
criteria used, the time step and (Stage 2) the production matrix with its
cost. Stage 2 refuses to prepare runs without an approved Stage-1 gate, and
Stage 3 refuses a Stage-2 matrix that has not been marked `"reviewed": true`
by a person. Commit these files: they are the provenance of every later run.

No gate file is committed yet: the local pilots of this repository are not
a substitute for the Stage-1 cluster campaign, and the first DelftBlue
campaign (archived in `results/stage1/archive/2026-12-19_initial/`) did not
pass the revised validation before its MC extension.

Since 2026-12-20 `stage1.json` records the revised two-part validation
(`criteria_version`), the approved production states with their density,
size and role (`approved`: every barrier of a family at the recommended
density, and ρ* = 0.02 as sensitivity study when accepted), the path of
the equilibrium reference K_app(ρ), and the result of the superseded single
criterion for comparison. `approved` is empty unless `ready_for_stage2`.

Since 2026-12-21 the default density policy is `common`: `stage1.json`
records `density_policy` and `production_density` (ρ* = 0.005 for all 12
models); `approved` lists every model at that density with role
`production` (and the sensitivity densities with role `finite-density
sensitivity`). `stage2.py prepare` takes only the production entries unless
`--include-sensitivity` is given. `stage2.json` additionally records the
size series and their verdicts, and the production N of each family.
