# Coordination numbers in Monte Carlo with the Kick potential

> **Deprecated.** The Kick potentials and everything built on them will
> be removed in a later version. They still work and are still tested.
> See [potential.md](potential.md).

The Kick potentials (`KickMorse`, `KickWF`, `KickQuintic`) add a
many-body coordination penalty to the pair potential. This document explains how the
coordination numbers and the penalty energy are kept up to date during a
Monte Carlo run. The code lives in `src/coordination/mod.rs`; the moves
call it from `src/moves/`.

## The energy

```text
s(r)  = smooth5((r - r_s)/W + 1)     1 below r_s - W, 0 beyond r_s (C²)
n_i   = sum_{j != i} s(r_ij)          coordination number of particle i
E_c   = lambda sum_i [P(n_i) - P(0)]
P(n)  = (n - 1)^2 (1 + tanh((n - 1)/delta)) / 2
```

This is the default switch (`SwitchVariable` R, linear in r) and gate
(`PenaltyGate` Tanh). `SwitchVariable` R2 makes the switch linear in
`r^2`, and the gates Smoothstep and CubicHinge are exactly zero up to
`n = 1`; [potential.md](potential.md) gives their formulas. The bookkeeping below is the
same for all of them.

| Symbol   | Input key              |
|----------|------------------------|
| `lambda` | `CoordinationStrength` |
| `r_s`    | `SwitchCutoff`         |
| `W`      | `SwitchWidth`          |
| `delta`  | `PenaltyWidth`         |

`P` is (nearly) zero for `n <= 1` and grows like `(n - 1)^2` above it. A
particle with one bond pays nothing, and every extra bond costs about
`lambda`. Subtracting `P(0)` makes an isolated particle contribute
exactly zero. That is why inserting a particle with no neighbors does not
change `E_c`.

The total energy of a box is `U = U_pair + E_c`. `System::etotal` is the
running value of this sum.

## Why a single-particle move is non-local

With a pair potential, moving particle `i` only changes the pair terms
`u(r_ij)` that involve `i`. You compute the energy of `i` with its
neighbors before and after the move, and the difference is the whole
change.

`E_c` does not split into pair terms like that, because `P` is
non-linear. The distance `r_ij` appears in **two** coordination numbers,
`n_i` and `n_j`. Moving `i` therefore changes:

1. `n_i`, the coordination of the moved particle, and
2. `n_j` for every neighbor `j` whose switch value `s(r_ij)` changes.

The penalty of each neighbor `j` is `P(n_j)`, which depends on **all**
of `j`'s neighbors, including particles `k` that are nowhere near `i`.
So you cannot write the change as a sum over pairs `(i, j)`. You need
the full count `n_j` of each affected neighbor, before and after the
move.

The change of the penalty energy is a sum over the affected
**particles**, not over pairs:

```text
dE_c = lambda sum_{k in A} [P(n_k') - P(n_k)]
A    = {i} ∪ {j : s(|r_j - r_i^old|) != s(|r_j - r_i^new|)}
```

Here `n_k` is the count before the move and `n_k'` the count after it.
Particles outside `A` keep their count, so their penalty does not
change.

### Example: the cost lands on the neighbor

Take a bonded dimer A–B (`n_A = n_B = 1`) and a free particle C
(`n_C = 0`). Move C to bond distance from B, out of A's switch range:

| Particle | `n` before | `n` after | change of `lambda (P(n) - P(0))` |
|----------|-----------:|----------:|----------------------------------|
| A        | 1          | 1         | 0 (not in `A`)                   |
| B        | 1          | 2         | `lambda (P(2) - P(1))` ≈ `lambda` |
| C        | 0          | 1         | `lambda (P(1) - P(0))` ≈ 0        |

C is the particle that moved, but its own penalty stays (almost) zero.
The whole cost of about `lambda` is booked on B, which became
over-coordinated. The pair energy only sees the new B–C bond
(about `-BondDepth`). The trial is therefore accepted with
`dU = dU_pair + dE_c ≈ -BondDepth + lambda` (plus the dispersion
changes).

If the moved particle were the only one considered, the move would look
like a free bond, and trimers would form without any penalty.

## Bookkeeping: committed and trial counts

Every particle stores two numbers (`src/system/particle_store.rs`):

- `cn_old`: the committed coordination number of the current
  configuration;
- `cn_new`: the trial coordination number of the move in progress.
  Outside a move, `cn_new == cn_old`.

`System::cn_touched` lists the particles whose `cn_new` the current
trial has set.

Each move follows the same three steps:

```text
1. trial    coordination_trial_*  -> sets cn_new of the affected particles,
                                     pushes them to cn_touched,
                                     returns dE_c
2. accept   acceptance rule on dU_pair + dE_c
3. coordination_finish(accepted):
   accepted: cn_old = cn_new for cn_touched
   rejected: cn_new = cn_old for cn_touched
```

Either way `cn_touched` is cleared. Only the touched particles
are visited, so finishing a move costs O(number of affected particles),
not O(N).

`coordination_set_trial(j, n)` sets `cn_new` of `j` to `n` and returns
`lambda (P(n) - P(cn_old))`, the energy change of that one particle. The
trial functions sum these values.

## The moves

### Translation (`coordination_trial_move`)

Particle `i` moves from `old` to `new`. The move first makes sure the
neighbor list is valid. One walk over the candidate neighbors `j` of `i`
on the coordination list then does the following:

```text
for each candidate j of i:
    s_old = s(|r_j - old|)
    s_new = s(|r_j - new|)
    n_i  += s_new                       # n_i' is counted from scratch
    if s_new != s_old:                  # j's count changes
        n_j' = cn_old[j] - s_old + s_new
        record (j, n_j')
dE_c = sum over recorded j of set_trial(j, n_j')
     + set_trial(i, n_i')
```

Details:

- **The neighbors are updated incrementally.** `n_j' = n_j - s_old + s_new`
  replaces only `j`'s contact with `i`. `j`'s other neighbors are not
  visited, because their contribution to `n_j` does not change. This is
  how the code gets the full `n_j'`, which the non-linear `P` needs,
  without walking the second shell of neighbors.
- **The moved particle is recounted.** All of `i`'s contacts change, so
  `n_i'` is the sum of `s_new` over the candidates.
- **The comparison is exact.** `s` is exactly 0 or 1 outside its
  switching window. A neighbor that is beyond `r_s` (or inside
  `r_s - W`) at both positions gives `s_new == s_old` and is skipped.
  Only neighbors that cross or sit inside the window of either position
  join `A`.
- **The candidate walk must cover both positions.** One walk (on the
  coordination Verlet list, the cell grid or all particles, see
  `src/neighbors/walk.rs`) must reach every neighbor within `r_s` of
  the old *and* of the new position. Otherwise a neighbor that lost
  its contact with `i` would keep a stale count. The coordination list is
  built for trial displacements up to the maximum displacement
  (`ensure_neighbor_list`) for this reason. The test
  `moves_through_the_lists_and_the_grids_keep_the_counts_exact` checks
  that the running counts equal a full recount at all three walk
  levels.

The translation is accepted with `exp(-beta (u_new - u_old + dE_c))`.
On acceptance, `etotal += u_new - u_old + dE_c`.

### Insertion (`coordination_trial_insert`)

A probe goes to `position`. Each neighbor `j` within the switch gains
`s(r_j)`, so `n_j' = cn_old[j] + s`. The new particle's coordination is
`n_new = sum s`. The function returns

```text
dE_c = sum_j lambda [P(n_j') - P(n_j)] + lambda [P(n_new) - P(0)]
```

together with `n_new`. The caller stores `n_new` as both `cn_old` and
`cn_new` of the inserted particle once the insertion is accepted. The
particle does not exist in the box yet, so it is not in `cn_touched`.

Widom insertion (`src/sampling/widom.rs`) calls the same trial and
always restores afterwards.

### Removal (`coordination_trial_remove`)

The opposite of insertion. Each neighbor `j` loses `s(r_ij)`, and the
removed particle's own term `lambda (P(cn_old[i]) - P(0))` drops out:

```text
dE_c = -lambda [P(n_i) - P(0)] + sum_j lambda [P(n_j - s_ij) - P(n_j)]
```

### Regrow (`coordination_trial_regrow`)

Particle `i` jumps from `old` to `new` anywhere in the box. One walk
around `old` (the lists) and one around `new` (`WalkMode::Relocated`)
collect the contacts `(j, s_old, s_new)` of either position; every
neighbor whose switch changes gets `cn_old - s_old + s_new`, and `i` is
counted afresh at `new`.

### Gibbs swap (`src/moves/gibbs_swap.rs`)

A removal trial in the donor box plus an insertion trial in the
receiving box. Each box has its own `cn_touched`. Both boxes are
committed, or both restored, together. On acceptance, the moved particle
takes the `n_new` of the insertion trial.

### Volume moves (`coordination_trial_volume`)

A volume change rescales every distance, so every count can change. The
trial recounts all particles at the rescaled positions. It writes
`cn_new` for all of them, marks all of them as touched, and returns the
new **total** `E_c` (not the change). That matches the volume moves,
which recompute the total energy anyway.

## The virial

The penalty contributes to the pressure through

```text
dE_c/dr_ij = lambda (P'(n_i) + P'(n_j)) s'(r_ij)
W_c        = -sum_{i<j} r_ij dE_c/dr_ij
```

The derivative of one pair depends on `P'(n_i)` and `P'(n_j)`, so it
depends on the coordination numbers of both partners. A move that
changes `n_j` changes the virial of **every** pair of `j`, including
pairs that do not involve the moved particle. Updating `W_c` per move
would require that second shell of neighbors. Instead, `System::vcoord`
is recomputed from the committed counts at every observed cycle
(`coordination_virial`, through `refresh_coordination_virials` in
`src/simulation/mod.rs`). Volume moves need no virial: they use the
energy difference directly.

## Consistency checks

The counts are handled like the running energy:

- **Start (or restart):** `coordination_reset` counts all pairs from
  scratch. It sets `cn_old = cn_new` and refreshes `vcoord`. It returns
  `E_c`, which goes into `etotal`.
- **During the run:** only the incremental trial and finish updates
  described above.
- **End:** a fresh full count is compared with the running `cn_old`. The
  largest deviation per box is written as `coordination_max_diff` in the
  report. `coordination.production.csv` (and the `production/coordination`
  group of `output.h5`, at full precision) lists the running count, the full
  count and their difference for every particle. The full recount of the energy (`etot` plus
  `coordination_energy`) checks `etotal` the same way.

The tests in `src/coordination/mod.rs` exercise exactly this: thousands
of translations, swaps and volume changes, each cycle followed by a check that
the incremental counts equal a full recount through the neighbor list,
the cell grid and all pairs, and that no trial count was left behind.
