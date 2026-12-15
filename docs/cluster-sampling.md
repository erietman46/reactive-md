# Bonded clusters: counts, bond lengths, lifetimes, events, relaxation

The `Sampling.Clusters` block finds the bonded clusters of every box at
every sample. Two molecules are bonded when their centres lie closer than
`BondCutoff` (minimum image); the connected components of the bonds are
the clusters: a monomer is a cluster of one, a dimer (N2O4 for
`2 NO2 <-> N2O4`) a cluster of two. The criterion looks only at the centre
positions, so the sampler works with any potential. From the clusters it
samples

1. the cluster-size counts, the dimer fraction and the bonds of every box
   (every run: Monte Carlo, molecular dynamics, NEMD), table `clusters`;
2. the bond-length distribution of box 1, table `cluster_bond_lengths`;
3. for patchy monomers with `PatchContacts`, the patch contacts of the
   bonds of box 1 (the trimer check): tables `cluster_contacts`,
   `cluster_chemical_bonds`, `cluster_patch_angles` and
   `cluster_bond_energies`, and with `ClusterSnapshots` the geometries
   of the first clusters of 3 or more;
4. in molecular dynamics, for box 1: the dimer lifetime correlation
   functions (`cluster_lifetime`), the committed association and
   dissociation events with their rate constants (`cluster_events`), the
   distributions of the dimer lifetimes and monomer waiting times
   (`cluster_waiting_times`), the state-gated mean squared displacements
   of monomers and dimers (`cluster_diffusion`) and the relaxation of the
   dimer fraction (`cluster_fraction_correlation`, summarized with a
   check of the run length in `cluster_relaxation`).

The code lives in `src/sampling/clusters/`. The time correlations follow
lionanalysis (M. Hellström, `TResidenceTime`, `TResidenceTimeSSP`, `TMSD`
with membership escapes), computed on the fly.

## Point particles and patchy monomers

The sampler reads a box through one interface (`ClusterSites`,
`sites.rs`): the number of molecules, the pairs of centres within a reach
with their squared minimum-image distance, and the point whose
displacement is a molecule's diffusion. It serves two kinds of run with
the same tables:

| | Point particles | Patchy monomers (`Monomer`, NVT Monte Carlo, NVE or NVT MD) |
|-|-----------------|-------------------------------------------|
| node of the bond graph | a particle | a monomer |
| centre | the particle | the monomer centre (its Lennard-Jones centre) |
| pairs | the pair list the moves keep | the half list of the centres of the force pass (`PatchyForces`) |
| reach of the pairs | the largest pair cut-off | the PatchyLJ `Cutoff` |
| diffusion point | the particle | the monomer centre (its centre of mass) |

For patchy monomers the bonds are the centre-centre distances (the
orientations play no part), and the sampler reuses the half Verlet list the force
pass built at the end of the time step: right after a pass it holds
every pair of centres within its radius less twice the drift bound of the
centres, at least the potential cut-off. When it does not reach (no list in a
box too small for one, or a reach asked beyond it) the sampler walks
every pair instead, so the graph is always exact. The time step does not
see the sampler: it reads the list without refreshing it. In Monte
Carlo a clusters cycle is an observed cycle, whose force pass (for the
virial) builds a fresh list just before the sample.

Parts 1, 2 and the patch contacts are static: they sample Monte Carlo
and molecular dynamics alike. The time correlations (`Lifetime`,
`Diffusion`, `FractionCorrelation`) need time, and a Monte Carlo input
with one of them is refused.

The displacements follow the monomer centres, which are the centres of
mass, with their exact image counts. The
centre of a dimer is the midpoint of the two centres, the dimer's COM.

## Input

```json
"Clusters": {
  "Frequency": 1,
  "BondCutoff": 3.20522,
  "MaxClusterSize": 4,
  "BondLengthBins": 100,
  "DimerCutoff": 3.20522,
  "MonomerCutoff": 3.846264,
  "PatchContacts": true,
  "ClusterSnapshots": 5,
  "Lifetime": true,
  "Diffusion": false,
  "FractionCorrelation": true,
  "Correlator": "OrderN",
  "OrderNBlocks": 10,
  "OrderNBlockElements": 10,
  "MaxLag": 1000,
  "OriginInterval": 10
}
```

| Key | Default | Meaning |
|-----|---------|---------|
| `Frequency` | 1 | sample every N cycles (time steps); the shortest lag |
| `BondCutoff` | 3.20522 | a centre-centre distance below this (Angstrom) is a bond (0.86 sigma); for a PatchyLJ model take its $R_c = \bar r$, the PMF barrier top (0.835 ... 0.841 sigma) |
| `BondEnergy` | none | patchy monomers (PatchyLJ): the chemical bond criterion, a pair within `BondCutoff` is bonded only when its pair energy is below this (K); see below |
| `MaxClusterSize` | 4 | the largest size counted on its own, the larger clusters with it (at least 3) |
| `BondLengthBins` | 100 | the bins of the bond-length histogram over `[0, BondCutoff)` |
| `DimerCutoff` | `BondCutoff` | stable states: a bond shorter than this is a stable dimer |
| `MonomerCutoff` | 1.2 `BondCutoff` | stable states: no neighbor within this is a stable monomer |
| `PatchContacts` | false | patchy monomers: the patch contacts of the bonds of box 1 (section 3) |
| `ClusterSnapshots` | 0 | with `PatchContacts`: the first this many clusters of 3 or more of box 1 per stage to `cluster_snapshots.<stage>.xyz` |
| `Lifetime` | false | `cluster_lifetime`, `cluster_events` and `cluster_waiting_times` (molecular dynamics) |
| `Diffusion` | false | `cluster_diffusion` (molecular dynamics without `Nemd`) |
| `FractionCorrelation` | false | `cluster_fraction_correlation` and `cluster_relaxation` (molecular dynamics) |
| `Correlator` | `OrderN` | the time origins and lags of the time correlations: `OrderN` or `Linear` |
| `OrderNBlocks`, `OrderNBlockElements` | 10, 10 | `OrderN`: lags from 1 to `OrderNBlockElements^OrderNBlocks` samples, spaced logarithmically |
| `MaxLag`, `OriginInterval` | 1000, 10 | `Linear`: every lag from 1 to `MaxLag` samples, a time origin every `OriginInterval` samples |

`BondCutoff` and, when a time correlation uses them, `MonomerCutoff` must
lie within the largest pair cut-off (patchy monomers: the PatchyLJ
`Cutoff`): the bonds are searched in the pair list the moves or the
force pass keep (no list of its own), about ten neighbors per molecule
in a liquid. `DimerCutoff` must lie below `MonomerCutoff`. The defaults
of the stable states are starting points: set them from the bond-length
histogram and the free energy along the bond, `DimerCutoff` where the
dimer well ends and `MonomerCutoff` past the barrier.

### The chemical bond criterion: `BondEnergy`

The distance criterion counts every pair inside $R_c$, whatever the
orientations. A PatchyLJ pair inside $R_c = \bar r$ without its
patches facing feels the repulsive core ($U > 0$) and is not chemically
bonded; a bonded pair lies near $-\epsilon_b$ ($-8.2 \dots -16.2\,\epsilon$
for the models of Table 2). With `BondEnergy` (in K; for example $-3\,\epsilon$ =
−786.51 K), a pair within `BondCutoff` is a bond only when its PatchyLJ
pair energy is below `BondEnergy`. The pair energy is read from the same patch-pair
evaluation as `PatchContacts`.

Everything built on the bonds follows the criterion:
- the cluster counts;
- the dimer fraction and the bond-length histogram;
- the stable states: a stable dimer needs its one near neighbor to be its
  chemical partner;
- the lifetimes, events and rate constants;
- the relaxation;
- the stable-state diffusion;
- the dimer current of `ThermalConductivity`.

It needs patchy monomers (`Monomer`). A value of `f64::MAX` reproduces the
distance criterion. `scripts/patchylj_model.py pmf` gives the facing pair
energy and the PMF that motivate the threshold.

## 1. Clusters

One walk over the pairs of the pair list finds every bond `R < BondCutoff`
(a pair exactly at the cut-off is not bonded). Each bond joins the sets of
its two molecules in a union-find (union by size, full path compression),
so the clusters cost O(N) per sample; the buffers are kept from sample to
sample, so the search allocates nothing once the first sample has sized
them.

The `clusters` table holds per box the block-averaged mean and standard
error (`src/sampling/blocks.rs`) of

| Column | Meaning |
|--------|---------|
| `molecules` | the molecules `N` |
| `clusters_of_1` ... `clusters_of_<max>_or_more` | the clusters per size: monomers, dimers, trimers, ..., the last also counting the larger ones |
| `dimer_fraction` | `f_d = 2 N_d / N`, `N_d` the clusters of two, from the summed counts |
| `overbonded_molecules` | the molecules with more than one bonded neighbor (every cluster of three or more holds at least one) |
| `bonds` | the bonds |
| `mean_bond_length_A` | the summed bond lengths over the summed bonds (NaN without a bond) |

## 2. Bond lengths

`cluster_bond_lengths` holds one row per bin of box 1: `r_A` (the bin
centre), `bonds` (counted over the stage) and `probability_density_per_A`
(normalized to 1 over `[0, BondCutoff)`). The bonded pairs of a PatchyLJ
model sit near $r_b = 0.6\,\sigma$ = 2.236 A, to compare with
`mean_bond_length_A`.

## 3. Patch contacts: the trimer check (patchy monomers, box 1)

The bond criterion is radial: a third molecule whose centre merely comes
within `BondCutoff` of a dimer makes a "trimer", whether or not its
patch touches anything. `PatchContacts` classes every bond by the bond
weight $\phi = g(c_i)\,g(c_j)$ of the pair within $r_0 = 2^{1/6}\sigma$
(0 beyond; `contacts.rs`), so the
classes need no threshold of their own:

| Class | Bond weight | The pair |
|-------|-------------|----------|
| `chemical` | $\phi \ge 1/2$ | the patches face and the bond acts: a chemical bond |
| `outer` | $0 < \phi < 1/2$ | the bond acts in part: the patches at the edge of their switch |
| `apart` | $\phi = 0$ | plain Lennard-Jones: the centres close, no patch contact |

The patch angle of a bond is the larger of its two patch angles,
$\theta = \max(\theta_i, \theta_j)$, with $\cos\theta_i = \mathbf
n_i\cdot\hat{\mathbf R}$ and $\cos\theta_j = -\mathbf n_j\cdot\hat{\mathbf
R}$: 0 for patches that point along the bond at each other, at most
$\theta_\max - \Delta\theta$ (24° for the models) where $g = 1$ on both
sides, beyond $\theta_\max + \Delta\theta$ (30°) where a patch is off.

A trimer of two chemical bonds is a doubly bonded unit; one of a single
chemical bond is a dimer with a false-positive third molecule. The
sums run over the stage (box 1):

- `cluster_contacts`: per `cluster_size` (2, 3, ..., `MaxClusterSize`,
  the last also counting the larger clusters) and `contact` class (the
  row label): `bonds`, `bonds_per_sample`, `mean_r_A`, `mean_patch_angle_deg`,
  `mean_energy_K` (the PatchyLJ pair energy of the bonded pair, NaN
  without a bond). The dimer rows are the reference.
- `cluster_chemical_bonds`: per `cluster_size` from 3 on the `clusters`
  and those with 0, 1, 2 and 3 or more chemical bonds.
- `cluster_patch_angles` (`patch_angle_deg` over `[0, 180)`) and
  `cluster_bond_energies` (`energy_K` from 5% below the bonded minimum
  to a quarter of its depth above zero; the end bins also count the
  energies beyond), `BondLengthBins` bins each: the bonds of the dimers
  (`dimer_bonds`, `dimer_density`) and of the larger clusters
  (`cluster_bonds`, `cluster_density`), each density normalized to 1.
- `ClusterSnapshots`: the first clusters of 3 or more as extended-XYZ
  frames (one line `N x y z nx ny nz` per monomer: its centre, placed
  around the centre of the first member by the minimum image, and its
  orientation, `Properties=species:S:1:pos:R:3:orientation:R:3`); the
  comment line holds the sample, the monomers and per bond
  `i-j:R=...,theta=...,U_K=...,<class>` (members numbered in the frame,
  `theta` in degrees).

## 4. Time correlations (molecular dynamics, box 1)

### Classification

Every molecule is labelled by two criteria:

| Criterion | Dimer | Monomer | Neither |
|-----------|-------|---------|---------|
| hard | a cluster of two (exactly one bonded neighbor, which has only it) | a cluster of one | a cluster of three or more |
| stable states | exactly one neighbor within `MonomerCutoff`, which has only it, closer than `DimerCutoff` | no neighbor within `MonomerCutoff` | `unassigned`: the window between the two states |

A molecule commits to a state when it enters one. By the stable states it
keeps its last stable state while it passes through the window, so a bond
that stretches into the window and comes back (a rapid recrossing) is no
event; by the hard cut-off every change of label is a change of state.
Every molecule keeps the sample `since_i` at which its committed state
last changed: "in the same state throughout `[t0, t]`" is `since_i <= t0`,
an end-point test the order-n correlator can use without the samples in
between. `Frequency` must resolve the shortest event that should break a
state.

### Lifetimes: `cluster_lifetime`

The lifetime is the integral of a correlation function that decays from 1
to 0, usually from a fit to one or two decaying exponentials; the lags are
therefore spaced logarithmically by default (the order-n algorithm of
`src/sampling/emd/order_n.rs`). A molecule in a dimer at the time origin
`t0` stores its partner `p`.

| Column | Function | lionanalysis |
|--------|----------|--------------|
| `hard_intermittent` | `<h(t0) h(t)> / <h(t0)>`, `h = 1` while the molecule is in a hard dimer with `p` | `TResidenceTime` |
| `hard_continuous` | as above, and `h = 1` at every sample in between | `TResidenceTime`, `NewMemberEscape1 -1 0 -1 VR` |
| `stable_states` | a stable dimer at `t0` that has not reached another stable state by `t` | `TResidenceTimeSSP` with absorbing products |

`Linear` correlates every sample with every open origin, at a cost of
`MaxLag / OriginInterval` origins per sample; it is there to check
`OrderN` against.

### Events: `cluster_events`

A committed pair is two molecules committed (by the stable states) to each
other. A pair that becomes committed associates; a committed pair that one
of the two leaves (for a stable monomer or another partner) dissociates.
Each event is counted once per pair, and a molecule's first commitment,
where the run starts observing it, is no event. The table holds one row:

The rates follow the rate law of `2 M <-> D` with number densities,

    d[D]/dt = k_a [M]^2 - k_d [D],

`[M]` the free molecules (those in no committed pair: `N - 2 N_pairs`,
monomers and the molecules of larger clusters alike) and `[D]` the
committed pairs per volume. With this convention `k_a / k_d = [D] /
[M]^2` at equilibrium, the dilute association constant `K_n` of the
roadmap (Eq. 6: `2 pi int R^2 g0 dR`, half the spherical integral for
identical monomers). The estimators are ratios of event counts to time
integrals over the stage (left-point rule over the sample intervals):

    k_d = dissociations / int N_pairs dt
    k_a = associations / int N_free^2 / V dt

so neither assumes equilibrium. Near equilibrium the dimer fraction
relaxes with `1 / tau_r = k_d + 4 k_a [M]` (linearize the rate law with
`[M] + 2 [D]` fixed), a cross-check of `cluster_relaxation`; the two
need not agree exactly, as `C_f` follows the hard dimer fraction and the
events the stable states. The table holds one row:

| Column | Meaning |
|--------|---------|
| `time_fs` | the time from the first sample to the last |
| `associations`, `dissociations` | the events |
| `association_rate_per_ps`, `dissociation_rate_per_ps` | the events per ps in box 1 |
| `association_rate_per_molecule_per_ps`, `dissociation_rate_per_molecule_per_ps` | the same per molecule of the box |
| `committed_dimers` | the mean number of committed pairs |
| `free_molecule_density_per_A3` | the mean `[M]` |
| `dimer_lifetime_fs` | the time spent in committed pairs per dissociation: the mean lifetime of a stable dimer, `1 / k_d` |
| `dissociation_rate_constant_per_ps` | `k_d` |
| `association_rate_constant_A3_per_ps` | `k_a`, a volume per time |
| `association_rate_constant_L_per_mol_s` | `k_a` in L mol^-1 s^-1 (1 A^3/ps = 6.02214076e8 L/(mol s)); in reduced units divide `k_a` by `sigma^3 / tau` |
| `kinetic_equilibrium_constant_A3` | `k_a / k_d`, to compare with `K_n sigma^3` |
| `rate_relaxation_time_fs` | `1 / (k_d + 4 k_a [M])` with the mean `[M]` |
| `completed_lifetimes`, `open_pairs` | the dimer lifetimes seen whole (formed and broken in the stage), and the pairs still committed at the end (censored) |
| `mean_completed_lifetime_fs` | the mean of the completed lifetimes |
| `completed_waits`, `open_waits` | the monomer waiting times seen whole (freed by a dissociation and taken by an association in the stage), and the molecules still waiting at the end |
| `mean_monomer_wait_fs` | the mean of the completed waits; for free molecules it estimates `1 / (2 k_a [M])` |

**Events in a dilute gas.** The stable states remove the recrossings of
the barrier top, but not the transient complexes. In a dilute gas a
colliding pair can cross the barrier, reach the bottom of the well and
leave again within one bond vibration, or after a few ps as an
energized complex, before any collision takes its excess energy (the
low-pressure regime of a unimolecular reaction). Each such pair is one
association and one dissociation with almost no pair time, so `k_a` and
`k_d` rise together (`k_a / k_d` is unchanged) and
`rate_relaxation_time_fs` falls far below the time on which the
composition really relaxes. The PatchyLJ gas at rho* = 0.01 has over
95 % such events. The completed lifetimes of `cluster_waiting_times`
separate them: dropping, pair by pair, the pairs formed and broken
within a dwell time t_c gives the reactive rate constants, which reach a
plateau in t_c (`runs/lib/reacting.py`, `reactive_rates`).

### Lifetime and waiting-time distributions: `cluster_waiting_times`

A dimer lifetime runs from the association of a committed pair to its
dissociation; a monomer waiting time from the dissociation that frees a
molecule to the association that takes it (a molecule that changes
partner between two samples has no wait). Only durations seen whole are
kept: the pairs committed at the first sample, and the molecules first
seen free, began before the run could time them, and those open at the
end are not over. Those censored durations are counted in
`cluster_events`; when the run is not much longer than the lifetimes,
the long durations are missing from the distribution and its mean is
biased short, while `dimer_lifetime_fs` (pair time per dissociation)
counts the censored pair time too.

The bins are in whole samples, `[lower, upper)`, one sample wide for
the shortest durations and then widening by 20% per bin, so a
distribution that spans decades has a few dozen bins. One row per bin:
`lower_fs`, `upper_fs`, and per kind the completed durations in the bin
(`dimer_lifetimes`, `monomer_waits`), their probability density
(`..._density_per_fs`, normalized to 1 over the completed durations)
and the survival function at the lower edge (`dimer_survival`,
`monomer_survival`: the fraction of the completed durations at least
`lower_fs` long, exact at those times). A first-order reaction has an
exponential survival, `exp(-k_d t)` for the dimers.

### State-gated diffusion: `cluster_diffusion`

As lionanalysis' `TMSD` with `OldMemberEscape1 0 0 0 UR` and
`NewMemberEscape1 -1 0 -1 UR`: a molecule contributes to lag `t` only when
it was in the state at `t0` and stayed in it up to `t0 + t`; afterwards it
drops out of that origin (it is not counted as zero).

- Monomers: `|r_i(t) - r_i(t0)|^2` of the unwrapped lattice points (the
  image count above the 64-bit lattice point, in `i128`) of the particles,
  or of the centres of patchy monomers: the displacement is exact until its
  one conversion to Angstrom.
- Dimers: the centre of mass `r_i + (r_p - r_i)/2` (minimum image of the
  bond, so a dimer across the boundary is whole), counted once per pair,
  while the same pair stays a dimer.

Per criterion (`hard`, `stable`) the table holds
`<criterion>_msd_monomer_A2`, `<criterion>_monomers` (the contributors per
time origin), and the same for dimers. The diffusion coefficient is
`slope / 6` in the diffusive regime. At lags beyond the lifetime of a state
only its long-lived members remain, so the tail is biased towards them;
the contributor columns show where the statistics run out.

### Relaxation of the dimer fraction: `cluster_fraction_correlation`

`C_f(t) = <df(0) df(t)> / <df^2>`, `df = f_d - <f_d>` with the hard dimer
fraction `f_d = 2 N_d / N` and its mean over the stage. The mean is not
known while sampling, so every lag keeps the sums of `f(t0)`,
`f(t0 + t)` and their product, and the end of the stage expands the
product of the deviations with the final mean. One row per lag:
`time_fs`, `correlations` (the time origins), `dimer_fraction_correlation`
(`C_f`) and `relaxation_time_fs`, the running trapezoidal integral
`tau_r(t) = int_0^t C_f` from `C_f(0) = 1`; its plateau is the relaxation
time. Near equilibrium, with `d[N2O4]/dt = k_a [NO2]^2 - k_d [N2O4]`, the
fraction relaxes as `exp(-t / tau_r)` with `1 / tau_r = k_d + 4 k_a
[NO2]_eq`.

### Run length against the relaxation: `cluster_relaxation`

The noise of the tail of `C_f` makes the running integral wander once
`C_f` has decayed, so the summary takes `tau_r` where `C_f` first
reaches zero (the piecewise-linear `C_f` integrated to its zero between
the last positive lag and the next). One row: `time_fs` (the stage), `relaxation_time_fs`
(`tau_r`), `integration_cutoff_fs` (the lag it stops at), `decayed` (1
when `C_f` reached zero; 0: it did not within the longest lag, and
`tau_r` is a lower bound) and `stage_over_relaxation_time`. At the
end of the production the run prints a warning to stderr when `C_f` did
not decay, or when the stage
lasted fewer than 20 relaxation times: below that `C_f`, the mean dimer
fraction and the event rates of a slow reaction are not converged. The
logarithmic lags of `OrderN` are coarse at long times, where a noisy lag
weighs as much as its spacing; for a precise `tau_r` fit `C_f` (one
exponential, or two) rather than rely on the cut-off.
