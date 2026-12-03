# Task 8: chemical equilibrium and trimers (Monte Carlo)

Roadmap section 9: the equilibrium composition of the NO2 anchor model
(quintic switches, the model of `examples/mc-nvt-anchor-no2.json`, task 5
site masses) across the seven JANAF temperatures and from the dilute gas
to the liquid, the trimer check of 9.2 and the dilute equilibrium
constant against the exact orientational integral. The bond criterion
is the roadmap's, R < Rc = 0.70 sigma = 2.6089 A between the cores.

```sh
cd ~/reactive_wf_test/runs/task08-equilibrium
./submit.sh pilot             # ../config.sh first; 300 K, rho* 0.05 and 0.4, 2 replicas: ~3 core-hours
python3 collect.py /scratch/$USER/no2-runs/task08-equilibrium-pilot
./submit.sh full              # the campaign, about 45 core-hours
squeue --me
python3 collect.py /scratch/$USER/no2-runs/task08-equilibrium
```

| file | what |
|------|------|
| `make_inputs.py` | writes every run directory and `tasks_<series>.txt` |
| `submit.sh` | one Slurm array per series, the dependencies, the time limits |
| `collect.py` | per state point the mean +- standard error over the replicas; the dilute check and the start and MD checks |
| `kn_exact.py` | the exact dilute K_n(T) of the model, ln K_p against JANAF |

## The series

| series | runs | what |
|--------|------|------|
| `grid` | 7 T x 5 rho* x 4 replicas = 140 | AVBMC Monte Carlo of 256 molecules from a random (all-monomer) start: 2e5 cycles of equilibration, 1e6 of production |
| `prepare` | 8 | the all-dimer start at (300 K, rho* 0.4) and (300 K, rho* 0.05): Monte Carlo at 200 K, where f_d > 0.99 |
| `dimers` | 8 | the `grid` run of those state points, started from the `prepare` state |
| `dilute` | 7 T x 8 replicas = 56 | 128 molecules at rho*(T) = min(1 / K_n*(T), 2e-3), at least 2.6e-5; 1e5 + 2e6 cycles |
| `md` | 4 | the MD cross-check: NVT (SVR, 100 fs) at dt = 0.21402559 fs (dt* = 1.25e-4) from the final state of `grid/T300_rho0.4_r0k`, 1 ps + 2 ns |

Temperatures: 250, 298.15, 300, 350, 400, 450, 500 K (the JANAF points of
the fit). Densities rho* = N sigma^3 / V: 0.01 and 0.05 are gases where
the ideal mass action is close (B2 rho of a few per cent), 0.2 a dense
gas, 0.4 the transport state point of tasks 8 and 11, 0.8 the liquid.
The `dilute` densities put f_d near 1/2 where the box allows (K_n* spans
3e5 sigma^3 at 250 K to 0.9 sigma^3 at 500 K, so at 250 K the box edge
caps the dilution and at 400-500 K the 2e-3 cap leaves f_d at 1e-2 to
1e-3: long runs, 8 replicas).

Every run samples `Sampling.Clusters` every 10 cycles (MD: 100 steps,
21 fs) with `PatchContacts` and 5 `ClusterSnapshots`: the cluster-size
distribution, the bond lengths, the patch contacts of every bond (the
false-positive table) and the first clusters of 3 or more as
`cluster_snapshots.<stage>.xyz` (see `docs/cluster-sampling.md`, section 3).

## What collect.py reports

Per state point (series, T, rho*), mean +- sem over the replicas:
the monomer, dimer, trimer and larger-cluster fractions of the molecules
(`x_monomer`, `f_dimer` = 2 N_2 / N, `f_trimer` = 3 N_3 / N, `f_larger`),
the mean bond length, `fp_bonds` (the bonds of clusters of 3 or more
without a chemical patch contact: radial false positives),
`trimer_2chem` (trimers that are doubly bonded units), the potential
energy (kJ/mol), the pressure (bar), the AVBMC moves accepted in the
production, the drift of the dimer fraction over the production, and
K_n from eq. (19). `contacts.csv` is the false-positive table: per
state point, cluster size and contact class the bonds per sample and
their mean R, s and pair energy. Then

- the dilute check (`dilute.csv`): sampled f_d and K_n (eq. 19) against
  the exact K_n of `kn_exact.py` and the f_d an ideal monomer-dimer
  mixture of the same N and V has in the canonical ensemble (z-score),
  ln K_p sampled, of the model and of JANAF (p0 = 1 bar), and the trimer
  fraction;
- the start check: `grid` against `dimers` (z of f_d, f_trimer,
  x_monomer and U);
- the MD check: `md` against `grid` at 300 K, rho* 0.4.

## The exact dilute K_n

`kn_exact.py` evaluates roadmap eq. (6) without sampling: the patch
distance of two random orientations at core distance R has the closed
form p(s | R) (docstring), so g0(R; T) is a quadrature over s. With the
fitted potential without the cut-off shift it reproduces JANAF and the
reported fit:

| T (K) | K_n (A^3) | ln K_p model | without tail | JANAF | <R> (A) |
|-------|-----------|--------------|--------------|-------|---------|
| 250 | 1.795e7 | 6.254 | 6.347 | 6.349 | 2.4165 |
| 298.15 | 2.556e5 | 1.826 | 1.904 | 1.908 | 2.4136 |
| 300 | 2.233e5 | 1.685 | 1.762 | 1.766 | 2.4135 |
| 350 | 1.012e4 | -1.564 | -1.497 | -1.499 | 2.4108 |
| 400 | 1.024e3 | -3.988 | -3.929 | -3.934 | 2.4083 |
| 450 | 1.768e2 | -5.862 | -5.811 | -5.815 | 2.4060 |
| 500 | 4.429e1 | -7.352 | -7.305 | -7.307 | 2.4039 |

The mean bonded separation 2.4136 A at 298.15 K and the barrier of
the PMF, -ln g0 = 4.41 at 0.875 sigma, are those the roadmap reports for
the fit. The simulations use the ShiftedForce tail at 2.5 sigma, which
lifts U by about 0.05-0.09 kT inside the bond: the Monte Carlo must
match the "model" column; the difference to JANAF is the tail's.
(The sampled `g(R)` of `results/no2_pmf_quintic_n1e8_298K.dat` on
fit7-optimization is up to 1.7 times this g0 in the well and gives a
barrier of 4.37 kT; we did not trace the difference.)

## Expectations from the input checks

Short local runs (not the campaign) at 300 K and rho* 0.4: from a
random start f_d reaches 0.983 within 5e4 cycles (ideal mass action
would give about 0.98), no cluster of 3 or more was seen in 1e4 samples,
every bond was chemical (mean s = 0.057 A, mean pair energy -6534 K),
mean bond length 2.4128 A. In the liquid AVBMC accepts about 1 in 2e5
attempts (26 bond changes in 1e5 cycles of 256 molecules): the
composition changes rarely, so the production is 1e6 cycles and the
start check (`dimers`) tests that both starts meet. Trimers need a third
core within 0.7 sigma of a bonded one, deep in its Lennard-Jones core
(a radial false positive costs tens of thousands of K), so they are
expected to be very rare at every state point; the campaign measures
how rare, and `contacts.csv` shows whether any that occur are chemical.

## Cost

Measured locally (one core, 256 molecules, a clusters sample every 10
cycles): about 0.3 ms per cycle at rho* 0.01 and 1 ms at 0.4, 0.3 ms
for the 128 dilute molecules; MD about 8000 steps per second.

| series | per run | runs | core-hours |
|--------|---------|------|------------|
| `grid` | 6-35 min (rho*) | 140 | about 37 |
| `prepare` + `dimers` | 1 + 8-20 min | 8 + 8 | about 2 |
| `dilute` | about 10 min | 56 | about 10 |
| `md` | about 20 min | 4 | about 1.3 |
| all | | 216 | about 50 |

The time limit of each array is 2.5 times its longest expected run (at
least an hour); the account is charged for the time used.

## Checking the inputs without the cluster

```sh
python3 make_inputs.py /tmp/$USER-t8eq --test     # a few hundred cycles each
for s in grid prepare dilute dimers md; do
    ../run_local.sh "$MC" 4 /tmp/$USER-t8eq/$s ../tasks_$s.txt
done
python3 collect.py /tmp/$USER-t8eq                # numbers meaningless
```

The series run in that order: `dimers` restarts from `prepare/`, `md`
from `grid/`.
