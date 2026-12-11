# Task 10: the complete stress tensor

The pressure tensor of the constrained rods (positive compression; the
Cauchy stress is its negative), recorded term by term every sample by
`Sampling.StressTensor` (table `stress_tensor`, all nine components in
Pa; docs/molecules.md, "The stress tensor"):

    P_site = P_kin + P_core + P_patch + P_constr       (beads)
    P_mol  = P_kin,com + W_mol / V                     (centres of mass)

with P_core = -sum R (x) f_c / V (Lennard-Jones on the centres, the
cut-off modification included), P_patch = -sum s (x) f_a / V (the bond
correction w(s) on the anchors), P_constr = -sum lambda D (x) D / V with
the multiplier of the continuous dynamics (no double counting: the site
forces exclude the constraint). The two formulations are not mixed: their
traces agree at every instant and their shear parts have the same
Green-Kubo integral.

Unit tests (src/md/anchor_forces/tests.rs, src/md/pressure.rs): the
virials are minus the strain derivatives of the energy (unconstrained,
rods scaled; rigid, rods fixed), the bead forces minus its gradient, the
brute force over all pairs, the site and molecular pressure equal at
every sample of NVE and NVT; the e2e test checks the trace identity and
the symmetry in the written table.

| series | runs |
|---|---|
| fluid | each model at rho* = 0.1, 0.4, 0.6, N = 256: SVR 100 ps, NVE 50 ps, the tensor every step |
| ideal | NO2 rods with all energies x 1e-8 (Epsilon scaled), rho* = 0.1, 300 K |
| lj | argon at T* = 0.722, rho* = 0.8442 by NVE MD and NVT MC |

## Run

```bash
cd runs/kickanchored/task10-stress
python3 make_inputs.py --pilot && ../../submit.sh $RUNS_ROOT/task10-stress-pilot   # N <= 128, one seed
python3 collect.py $RUNS_ROOT/task10-stress-pilot
python3 make_inputs.py
../../submit.sh $RUNS_ROOT/task10-stress
python3 collect.py $RUNS_ROOT/task10-stress --update-results
```

About 3 core-hours. The stress table of a fluid run is some 50 MB.

## Check without the cluster

```bash
T=/tmp/$USER-t10; MC=../../../target/release/mc
python3 make_inputs.py --test --root $T && ../../run_local.sh $MC 4 $T/task10-stress
python3 collect.py $T/task10-stress
```
