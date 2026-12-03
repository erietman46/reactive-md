//! The committed states of the molecules of box 1 over time, and the
//! association and dissociation events of the stable states (the
//! `cluster_events` table, `docs/cluster-sampling.md`).
//!
//! A molecule commits to a state when it enters one. By the stable
//! states it keeps its last stable state while it passes through the
//! window between them, so a bond that stretches into the window and
//! comes back is not an event; by the hard cut-off every change of label
//! is a change of state. Every molecule keeps the sample `since` at
//! which its committed state last changed: "in the same state throughout
//! `[t0, t]`" is `since <= t0`, an end-point test the order-n correlator
//! can use without the samples in between.

use super::durations::{self, Durations};
use super::states::NEITHER;
use crate::io::table::Table;

/// The committed state of every molecule by one criterion.
pub struct Commitment {
    /// Whether a molecule in neither state keeps its committed state
    /// (the stable states) rather than committing to neither (hard).
    keep_through_window: bool,
    /// Per molecule: the committed label ([`NEITHER`] before the first
    /// state) and the sample at which it last changed.
    committed: Vec<u32>,
    since: Vec<usize>,
}

impl Commitment {
    /// `n` molecules, none committed yet.
    pub fn new(n: usize, keep_through_window: bool) -> Commitment {
        Commitment {
            keep_through_window,
            committed: vec![NEITHER; n],
            since: vec![0; n],
        }
    }

    /// Commit every molecule to its label `labels` of sample `sample`.
    pub fn update(&mut self, labels: &[u32], sample: usize) {
        for (i, &label) in labels.iter().enumerate() {
            let in_window = self.keep_through_window && label == NEITHER;
            if !in_window && label != self.committed[i] {
                self.committed[i] = label;
                self.since[i] = sample;
            }
        }
    }

    /// The committed label of every molecule.
    pub fn committed(&self) -> &[u32] {
        &self.committed
    }

    /// The sample at which every molecule's committed state last
    /// changed.
    pub fn since(&self) -> &[usize] {
        &self.since
    }
}

/// The partner of molecule `i` when the two are committed to each other.
fn mutual_partner(committed: &[u32], i: usize) -> Option<usize> {
    let p = committed[i];
    (p < NEITHER && committed[p as usize] == i as u32).then_some(p as usize)
}

/// Cubic Angstrom per ps in litres per mole per second: `1e-27 L` times
/// Avogadro's number, per `1e-12 s`.
const A3_PER_PS_IN_L_PER_MOL_S: f64 = 6.022_140_76e8;

/// The events of the committed stable dimers: a pair whose molecules
/// commit to each other associates, a committed pair that one of them
/// leaves dissociates. Also the time integrals that normalize them into
/// rate constants, and the completed dimer lifetimes and monomer waiting
/// times ([`Durations`]).
pub struct Events {
    /// The committed labels before the current sample.
    previous: Vec<u32>,
    associations: usize,
    dissociations: usize,
    /// The committed pairs after the last sample.
    pairs: usize,
    /// The molecules in no committed pair, over the box volume (per
    /// cubic Angstrom), after the last sample.
    free_density: f64,
    /// Over the sample intervals so far, left-point rule, in units of the
    /// interval: the committed pairs (the time spent in committed
    /// dimers), the free-molecule density and the free molecules times
    /// the free-molecule density (`N_free^2 / V`, the integral that
    /// normalizes the association events into `k_a`).
    pair_intervals: usize,
    free_density_intervals: f64,
    free_squared_intervals: f64,
    samples: usize,
    /// Per molecule: the sample its committed pair formed (`None` when
    /// it is in no pair, or in one the run did not see form), and the
    /// sample a dissociation freed it (`None` unless it is free since a
    /// dissociation the run saw).
    formed: Vec<Option<usize>>,
    freed: Vec<Option<usize>>,
    lifetimes: Durations,
    waits: Durations,
}

impl Events {
    /// The events of `n` molecules.
    pub fn new(n: usize) -> Events {
        Events {
            previous: vec![NEITHER; n],
            associations: 0,
            dissociations: 0,
            pairs: 0,
            free_density: 0.0,
            pair_intervals: 0,
            free_density_intervals: 0.0,
            free_squared_intervals: 0.0,
            samples: 0,
            formed: vec![None; n],
            freed: vec![None; n],
            lifetimes: Durations::default(),
            waits: Durations::default(),
        }
    }

    /// Commit the stable states `stable` to the `labels` of sample
    /// `sample` of a box of `volume` cubic Angstrom and count the events
    /// between the committed pairs before and after.
    pub fn record(&mut self, stable: &mut Commitment, labels: &[u32], sample: usize, volume: f64) {
        self.previous.copy_from_slice(stable.committed());
        stable.update(labels, sample);
        self.count(stable.committed(), sample, volume);
    }

    /// Count the pairs committed in `previous` and not in `committed`
    /// (dissociations) and the other way round (associations), each pair
    /// once from its lower index. A molecule's first commitment (from
    /// [`NEITHER`]) is where the run starts observing it, not an event.
    /// The dissociations go first, so a molecule that changes partner
    /// between two samples is freed and taken again at the same sample
    /// (no waiting time).
    fn count(&mut self, committed: &[u32], sample: usize, volume: f64) {
        if self.samples > 0 {
            let free = self.free_density * volume;
            self.pair_intervals += self.pairs;
            self.free_density_intervals += self.free_density;
            self.free_squared_intervals += free * self.free_density;
        }
        for i in 0..committed.len() {
            let was = mutual_partner(&self.previous, i);
            if let Some(p) = was.filter(|&p| p > i && mutual_partner(committed, i) != Some(p)) {
                self.dissociations += 1;
                if let Some(formed) = self.formed[i] {
                    self.lifetimes.push(sample - formed);
                }
                for m in [i, p] {
                    self.formed[m] = None;
                    self.freed[m] = Some(sample);
                }
            }
        }
        self.pairs = 0;
        for i in 0..committed.len() {
            let Some(q) = mutual_partner(committed, i).filter(|&q| q > i) else {
                continue;
            };
            self.pairs += 1;
            if mutual_partner(&self.previous, i) == Some(q) {
                continue;
            }
            let observed = self.previous[i] != NEITHER && self.previous[q] != NEITHER;
            if observed {
                self.associations += 1;
            }
            for m in [i, q] {
                self.formed[m] = observed.then_some(sample);
                let freed = self.freed[m].take();
                if let Some(freed) = freed.filter(|&s| observed && s < sample) {
                    self.waits.push(sample - freed);
                }
            }
        }
        self.free_density = (committed.len() - 2 * self.pairs) as f64 / volume;
        self.samples += 1;
    }

    /// One row, `interval` fs per sample (the rates per ps, the times in
    /// fs; `docs/cluster-sampling.md` defines every column): the stage length,
    /// the events and their rates in the box and per molecule, the mean
    /// committed pairs and free molecules, the rate constants `k_d` and
    /// `k_a` of `d[D]/dt = k_a [M]^2 - k_d [D]` with their ratio and the
    /// relaxation time they predict, and the completed and censored dimer
    /// lifetimes and monomer waiting times with their means. NaN where a
    /// denominator is 0.
    pub fn table(&self, interval: f64) -> Table {
        let ratio = |a: f64, b: f64| if b > 0.0 { a / b } else { f64::NAN };
        let intervals = self.samples.saturating_sub(1) as f64;
        let time_fs = intervals * interval;
        let molecules = self.formed.len() as f64;
        let (associations, dissociations) = (self.associations as f64, self.dissociations as f64);
        let pair_time_fs = self.pair_intervals as f64 * interval;
        // k_d per fs, k_a in A^3 per fs, the mean free density per A^3.
        let k_d = ratio(dissociations, pair_time_fs);
        let k_a = ratio(associations, self.free_squared_intervals * interval);
        let free_density = ratio(self.free_density_intervals, intervals);
        let open_pairs = self.formed.iter().flatten().count() / 2;
        let open_waits = self.freed.iter().flatten().count();
        let columns = [
            ("time_fs", time_fs),
            ("associations", associations),
            ("dissociations", dissociations),
            (
                "association_rate_per_ps",
                ratio(1000.0 * associations, time_fs),
            ),
            (
                "dissociation_rate_per_ps",
                ratio(1000.0 * dissociations, time_fs),
            ),
            (
                "association_rate_per_molecule_per_ps",
                ratio(1000.0 * associations, molecules * time_fs),
            ),
            (
                "dissociation_rate_per_molecule_per_ps",
                ratio(1000.0 * dissociations, molecules * time_fs),
            ),
            (
                "committed_dimers",
                ratio(self.pair_intervals as f64, intervals),
            ),
            ("free_molecule_density_per_A3", free_density),
            ("dimer_lifetime_fs", ratio(pair_time_fs, dissociations)),
            ("dissociation_rate_constant_per_ps", 1000.0 * k_d),
            ("association_rate_constant_A3_per_ps", 1000.0 * k_a),
            (
                "association_rate_constant_L_per_mol_s",
                1000.0 * k_a * A3_PER_PS_IN_L_PER_MOL_S,
            ),
            ("kinetic_equilibrium_constant_A3", k_a / k_d),
            (
                "rate_relaxation_time_fs",
                1.0 / (k_d + 4.0 * k_a * free_density),
            ),
            ("completed_lifetimes", self.lifetimes.len() as f64),
            ("open_pairs", open_pairs as f64),
            (
                "mean_completed_lifetime_fs",
                self.lifetimes.mean() * interval,
            ),
            ("completed_waits", self.waits.len() as f64),
            ("open_waits", open_waits as f64),
            ("mean_monomer_wait_fs", self.waits.mean() * interval),
        ];
        let names: Vec<&str> = columns.iter().map(|c| c.0).collect();
        let mut table = Table::new(
            &names,
            &[
                "associations",
                "dissociations",
                "completed_lifetimes",
                "open_pairs",
                "completed_waits",
                "open_waits",
            ],
        );
        table.push_row(&columns.map(|c| c.1));
        table
    }

    /// The `cluster_waiting_times` table of the completed dimer lifetimes
    /// and monomer waiting times, `interval` fs per sample
    /// ([`durations::table`]).
    pub fn durations_table(&self, interval: f64) -> Table {
        durations::table(&self.lifetimes, &self.waits, interval)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::sampling::clusters::states::MONOMER;

    const M: u32 = MONOMER;
    const N: u32 = NEITHER;

    /// The volume of the box of the scripted tests: 1000 A^3.
    const VOLUME: f64 = 1000.0;

    /// The events of the stable-state labels `script`, one sample each.
    fn events_of(script: &[&[u32]]) -> Events {
        let n = script[0].len();
        let mut stable = Commitment::new(n, true);
        let mut events = Events::new(n);
        for (sample, labels) in script.iter().enumerate() {
            events.record(&mut stable, labels, sample, VOLUME);
        }
        events
    }

    /// The single row of `table` by column name.
    fn row(table: &Table) -> std::collections::HashMap<String, f64> {
        let values = table.columns.iter().map(|c| c[0]);
        table.names.iter().cloned().zip(values).collect()
    }

    #[test]
    fn the_stable_states_keep_their_state_through_the_window() {
        let script: [&[u32]; 4] = [&[1, 0], &[N, N], &[M, M], &[N, N]];
        let mut hard = Commitment::new(2, false);
        let mut stable = Commitment::new(2, true);
        for (sample, labels) in script.iter().enumerate() {
            hard.update(labels, sample);
            stable.update(labels, sample);
        }
        assert_eq!((hard.committed(), hard.since()), (&[N, N][..], &[3, 3][..]));
        assert_eq!(
            (stable.committed(), stable.since()),
            (&[M, M][..], &[2, 2][..])
        );
    }

    #[test]
    fn recrossings_inside_the_window_are_not_events() {
        let events = events_of(&[
            // A dimer from the start: observed, not formed.
            &[1, 0],
            // Into the window and back, twice.
            &[N, N],
            &[1, 0],
            &[N, N],
            // Two stable monomers: one dissociation.
            &[M, M],
            &[N, N],
            &[M, M],
            &[N, N],
            // A stable dimer again: one association.
            &[1, 0],
        ]);
        assert_eq!((events.associations, events.dissociations), (1, 1));
        // The pair is committed over the intervals ending at samples 1
        // to 4.
        assert_eq!((events.pairs, events.pair_intervals), (1, 4));
        let table = events.table(2.0);
        let got = row(&table);
        let a3_per_ps = 31_250.0;
        let want = [
            ("time_fs", 16.0),
            ("associations", 1.0),
            ("dissociations", 1.0),
            ("association_rate_per_ps", 62.5),
            ("dissociation_rate_per_ps", 62.5),
            ("association_rate_per_molecule_per_ps", 31.25),
            ("dissociation_rate_per_molecule_per_ps", 31.25),
            ("committed_dimers", 0.5),
            // Two free molecules in 1000 A^3 over half the intervals.
            ("free_molecule_density_per_A3", 0.001),
            ("dimer_lifetime_fs", 8.0),
            // k_d: one dissociation in 8 fs of pair time.
            ("dissociation_rate_constant_per_ps", 125.0),
            // k_a: one association over int N_free^2 / V dt = 4 intervals
            // of 2 fs times 2^2 / 1000 A^3.
            ("association_rate_constant_A3_per_ps", a3_per_ps),
            (
                "association_rate_constant_L_per_mol_s",
                a3_per_ps * A3_PER_PS_IN_L_PER_MOL_S,
            ),
            ("kinetic_equilibrium_constant_A3", 250.0),
            // 1 / (k_d + 4 k_a [M]) = 1 / (0.125 + 0.125) per fs.
            ("rate_relaxation_time_fs", 4.0),
            // The pair of sample 0 formed before the run: no lifetime.
            ("completed_lifetimes", 0.0),
            ("open_pairs", 1.0),
            ("completed_waits", 2.0),
            ("open_waits", 0.0),
            ("mean_monomer_wait_fs", 8.0),
        ];
        for (name, value) in want {
            let g = got[name];
            assert!(
                (g - value).abs() <= 1e-12 * value.abs(),
                "{name}: {g} != {value}"
            );
        }
        assert!(got["mean_completed_lifetime_fs"].is_nan());
    }

    #[test]
    fn a_change_of_partner_is_one_dissociation_and_one_association() {
        // 1 leaves 0 for 2 while 0 is in the window, then 0 becomes a
        // monomer: the pair 0-1 ended when 1 left.
        let events = events_of(&[&[1, 0, M], &[N, 2, 1], &[M, 2, 1]]);
        assert_eq!((events.associations, events.dissociations), (1, 1));
        assert_eq!(events.pairs, 1);
    }

    #[test]
    fn the_first_commitment_is_not_an_event() {
        // 0 and 1 start in the window and commit later.
        let events = events_of(&[&[N, N, M], &[1, 0, M]]);
        assert_eq!((events.associations, events.dissociations), (0, 0));
        assert_eq!(events.pairs, 1);
    }

    #[test]
    fn lifetimes_and_waits_are_kept_only_when_seen_whole() {
        // 0-1 a dimer from the start; it breaks at sample 1, forms again
        // at 3 and breaks at 6, forms at 7; 2 stays a monomer. A partner change
        // (sample 8: 0 leaves 1 for 2) frees 1 and takes 0 at once.
        let events = events_of(&[
            &[1, 0, M],
            &[M, M, M],
            &[M, M, M],
            &[1, 0, M],
            &[N, N, M],
            &[1, 0, M],
            &[M, M, M],
            &[1, 0, M],
            &[2, M, 0],
        ]);
        // Lifetimes: 3 -> 6 (3 samples) and 7 -> 8 (1); not 0 -> 1.
        assert_eq!(events.lifetimes.samples, [3, 1]);
        // Waits: 1 -> 3 twice, 6 -> 7 twice; 0 changes partner at 8 (no
        // wait) and 1 is left waiting.
        assert_eq!(events.waits.samples, [2, 2, 1, 1]);
        let got = row(&events.table(1.0));
        assert_eq!(got["open_pairs"], 1.0);
        assert_eq!(got["open_waits"], 1.0);
        assert_eq!(got["mean_completed_lifetime_fs"], 2.0);
        assert_eq!(got["mean_monomer_wait_fs"], 1.5);
    }

    /// A random telegraph: per pair `(2k, 2k + 1)` of `molecules`, a
    /// committed dimer breaks with probability `off` per sample and two
    /// monomers bond with probability `on`.
    fn telegraph(molecules: usize, samples: usize, on: f64, off: f64) -> Events {
        use rand::SeedableRng;
        let mut rng = rand_pcg::Pcg64::seed_from_u64(12);
        let mut stable = Commitment::new(molecules, true);
        let mut events = Events::new(molecules);
        let mut bonded = vec![false; molecules / 2];
        let mut labels = vec![M; molecules];
        for sample in 0..samples {
            for (k, b) in bonded.iter_mut().enumerate() {
                let flip = if *b { off } else { on };
                *b ^= crate::random::uniform(&mut rng) < flip;
                let (i, j) = (2 * k, 2 * k + 1);
                (labels[i], labels[j]) = if *b { (j as u32, i as u32) } else { (M, M) };
            }
            events.record(&mut stable, &labels, sample, VOLUME);
        }
        events
    }

    #[test]
    fn a_telegraph_of_known_rates_gives_them_back() {
        let (on, off) = (0.02, 0.05);
        let events = telegraph(80, 20_000, on, off);
        let got = row(&events.table(1.0));
        let close = |name: &str, want: f64, tolerance: f64| {
            let g = got[name];
            assert!((g / want - 1.0).abs() < tolerance, "{name}: {g} vs {want}");
        };
        // Geometric durations: mean 1 / p samples, 1 fs per sample.
        close("dimer_lifetime_fs", 1.0 / off, 0.03);
        close("dissociation_rate_constant_per_ps", 1000.0 * off, 0.03);
        close("mean_completed_lifetime_fs", 1.0 / off, 0.03);
        close("mean_monomer_wait_fs", 1.0 / on, 0.03);
        // The dimers occupy on / (on + off) of the pairs: 2 per pair.
        close("committed_dimers", 40.0 * on / (on + off), 0.03);
        // The survival at the lower edge e of a bin: (1 - p)^(e - 1).
        let table = events.durations_table(1.0);
        for (k, &lower) in table.columns[0].iter().enumerate() {
            for (column, p) in [(4, off), (7, on)] {
                let want = (1.0 - p).powf(lower - 1.0);
                if want > 0.1 {
                    let g = table.columns[column][k];
                    assert!(
                        (g - want).abs() < 0.02,
                        "survival {column} at {lower}: {g} vs {want}"
                    );
                }
            }
        }
    }
}
