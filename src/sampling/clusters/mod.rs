//! The bonded clusters of every box (`Sampling.Clusters`,
//! `docs/cluster-sampling.md`). Two molecules are bonded when their cores lie
//! closer than `BondCutoff`; the connected components of the bonds are
//! the clusters. Every sample builds the bond graph of every box
//! ([`graph`]) and adds the cluster sizes, the dimer fraction and the
//! bonds to the `clusters` table, and the bond lengths of box 1 to the
//! `cluster_bond_lengths` table ([`bond_lengths`]). The analysis only
//! looks at the core positions, whatever the potential, and reads them
//! through [`ClusterSites`] ([`sites`]): the point particles of the boxes
//! of an [`Ensemble`] (the [`Sampler`]), or the centres of the patchy
//! monomers of a monomer run ([`sites::MoleculeCores`], which
//! `crate::simulation::molecular` hands to [`Clusters::sample_box`]).
//!
//! With `PatchContacts` (patchy monomers) every bond of box 1 is also
//! classed by its bond weight, patch angle and pair energy ([`contacts`]): the
//! trimer check of whether a cluster of 3 or more is chemically bonded or
//! a radial false positive. These, the counts and the bond lengths are
//! static and sample Monte Carlo and molecular dynamics alike.
//!
//! In molecular dynamics the samples of box 1 can also go to a
//! [`Correlator`]: the dimer lifetimes ([`lifetime`]) and the
//! association and dissociation events ([`commitment`]) with
//! `Lifetime`, the state-gated displacements ([`diffusion`]) with
//! `Diffusion`, and the relaxation of the dimer fraction ([`fraction`])
//! with `FractionCorrelation`.

pub mod bond_lengths;
pub mod commitment;
pub mod contacts;
pub mod correlator;
pub mod diffusion;
pub mod durations;
pub mod fraction;
pub mod graph;
pub mod lifetime;
pub mod sites;
pub mod states;
pub mod union_find;

use crate::input::ClustersInput;
use crate::io::table::Table;
use crate::sampling::Sampler;
use crate::sampling::blocks::{Blocks, box_statistics_table};
use crate::system::Ensemble;
use bond_lengths::BondLengths;
use commitment::{Commitment, Events};
use contacts::{ContactSpec, PatchContacts};
use correlator::Correlator;
use diffusion::Diffusion;
use fraction::FractionCorrelation;
use graph::BondGraph;
use lifetime::Lifetime;
use sites::ClusterSites;
use states::{Criterion, Snapshot};

/// One sample of box 1 for the correlator: the classification and the
/// dimer fraction.
#[derive(Debug)]
struct Origin {
    states: Snapshot,
    dimer_fraction: f64,
}

// By hand rather than derived: `clone_from` reuses the buffers of the
// stored origin it overwrites (see `Snapshot`).
impl Clone for Origin {
    fn clone(&self) -> Origin {
        Origin {
            states: self.states.clone(),
            dimer_fraction: self.dimer_fraction,
        }
    }

    fn clone_from(&mut self, source: &Origin) {
        self.states.clone_from(&source.states);
        self.dimer_fraction = source.dimer_fraction;
    }
}

/// The time evolution of box 1 (molecular dynamics).
struct Dynamics {
    correlator: Correlator<Origin>,
    /// The time between two samples in fs.
    interval: f64,
    samples: usize,
    /// The current sample (a buffer, refilled every sample).
    now: Origin,
    /// The committed states, in the order of [`Criterion::ALL`].
    commitments: [Commitment; 2],
    events: Option<Events>,
    lifetime: Option<Lifetime>,
    diffusion: Option<Diffusion>,
    fraction: Option<FractionCorrelation>,
}

impl Dynamics {
    /// The correlations of `input` for `n` molecules, `interval` fs
    /// apart.
    fn new(input: &ClustersInput, n: usize, interval: f64) -> Dynamics {
        let correlator = Correlator::new(
            input.correlator,
            input.order_n_blocks,
            input.order_n_block_elements,
            input.max_lag,
            input.origin_interval,
        );
        let bins = correlator.bins();
        let criteria = Criterion::ALL.iter().map(|&c| (c.index(), c)).collect();
        Dynamics {
            interval,
            samples: 0,
            now: Origin {
                states: Snapshot {
                    labels: vec![Vec::new(); Criterion::ALL.len()],
                    ..Snapshot::default()
                },
                dimer_fraction: 0.0,
            },
            commitments: [Commitment::new(n, false), Commitment::new(n, true)],
            events: input.lifetime.then(|| Events::new(n)),
            lifetime: input.lifetime.then(|| Lifetime::new(bins)),
            diffusion: input.diffusion.then(|| Diffusion::new(criteria, bins)),
            fraction: input
                .fraction_correlation
                .then(|| FractionCorrelation::new(bins)),
            correlator,
        }
    }

    /// Whether the molecules are classified (the lifetimes and the
    /// displacements need the labels, the dimer fraction does not).
    fn classifies(&self) -> bool {
        self.lifetime.is_some() || self.diffusion.is_some()
    }

    /// Correlate box 1, read through `sites`, with its bond graph `graph`
    /// and dimer fraction `dimer_fraction`, with the stored time origins,
    /// after updating the committed states.
    fn sample(&mut self, sites: &impl ClusterSites, graph: &BondGraph, dimer_fraction: f64) {
        assert_eq!(
            sites.molecules(),
            self.commitments[0].committed().len(),
            "Clusters time correlations require a constant molecule count"
        );
        self.now.states.sample = self.samples;
        self.now.dimer_fraction = dimer_fraction;
        if self.classifies() {
            self.classify(sites, graph);
        }
        let spacing = sites.spacing();
        let Dynamics {
            correlator,
            now,
            commitments,
            lifetime,
            diffusion,
            fraction,
            ..
        } = self;
        correlator.sample(now, |bin, origin| {
            if let Some(lifetime) = lifetime.as_mut() {
                lifetime.add(bin, &origin.states, &now.states, commitments);
            }
            if let Some(diffusion) = diffusion.as_mut() {
                diffusion.add(bin, &origin.states, &now.states, commitments, spacing);
            }
            if let Some(fraction) = fraction.as_mut() {
                fraction.add(bin, origin.dimer_fraction, now.dimer_fraction);
            }
        });
        if let Some(fraction) = fraction {
            fraction.record(now.dimer_fraction);
        }
        self.samples += 1;
    }

    /// Label the molecules of `sites` by both criteria from `graph` and
    /// commit them (counting the events of the stable states).
    fn classify(&mut self, sites: &impl ClusterSites, graph: &BondGraph) {
        if self.diffusion.is_some() {
            sites.diffusion_points(&mut self.now.states.lattice);
        }
        let (hard, stable) = (Criterion::Hard.index(), Criterion::StableStates.index());
        let labels = &mut self.now.states.labels;
        graph.hard_labels(&mut labels[hard]);
        graph.stable_labels(&mut labels[stable]);
        let [hard_commitment, stable_commitment] = &mut self.commitments;
        hard_commitment.update(&labels[hard], self.samples);
        match &mut self.events {
            Some(events) => events.record(
                stable_commitment,
                &labels[stable],
                self.samples,
                sites.volume(),
            ),
            None => stable_commitment.update(&labels[stable], self.samples),
        }
    }

    /// The tables of the correlations that are on.
    fn tables(&self) -> Vec<(&'static str, Table)> {
        let lags = self.correlator.lags();
        let mut tables = Vec::new();
        if let Some(lifetime) = &self.lifetime {
            tables.push(("cluster_lifetime", lifetime.table(&lags, self.interval)));
        }
        if let Some(events) = &self.events {
            tables.push(("cluster_events", events.table(self.interval)));
            tables.push((
                "cluster_waiting_times",
                events.durations_table(self.interval),
            ));
        }
        if let Some(diffusion) = &self.diffusion {
            tables.push(("cluster_diffusion", diffusion.table(&lags, self.interval)));
        }
        if let Some(fraction) = &self.fraction {
            tables.push((
                "cluster_fraction_correlation",
                fraction.table(&lags, self.interval),
            ));
            let relaxation = fraction.relaxation(&lags, self.interval);
            tables.push(("cluster_relaxation", relaxation.table()));
        }
        tables
    }

    /// The warnings of the stage: a run too short for the relaxation of
    /// its dimer fraction.
    fn warnings(&self) -> Vec<String> {
        let lags = self.correlator.lags();
        let relaxation = self
            .fraction
            .as_ref()
            .map(|f| f.relaxation(&lags, self.interval));
        relaxation.and_then(|r| r.warning()).into_iter().collect()
    }
}

/// The clusters sampler.
pub struct Clusters {
    graph: BondGraph,
    /// The largest cluster size counted on its own; the larger clusters
    /// count with it.
    max_size: usize,
    /// Per box, per sample: the molecules, the clusters of every size
    /// (`1..=max_size`), the overbonded molecules, the bonds and their
    /// summed length.
    blocks: Vec<Blocks>,
    /// The values of one sample (a buffer).
    values: Vec<f64>,
    /// Box 1.
    bond_lengths: BondLengths,
    /// Box 1, patchy monomers: the patch contacts of the bonds.
    contacts: Option<PatchContacts>,
    dynamics: Option<Dynamics>,
}

impl Clusters {
    /// The sampler of `input` on `ens`, one sample every `interval` fs
    /// (molecular dynamics; `None`: no time correlations).
    ///
    /// # Panics
    ///
    /// With time correlations but no `interval` (validation keeps them to
    /// molecular dynamics).
    pub fn new(ens: &Ensemble, input: &ClustersInput, interval: Option<f64>) -> Clusters {
        Clusters::for_boxes(input, ens.nbox(), ens.systems[0].npart(), interval)
    }

    /// The sampler of `input` on `nbox` boxes, `molecules` molecules in
    /// box 1, one sample every `interval` fs (see [`Clusters::new`]).
    ///
    /// # Panics
    ///
    /// With time correlations but no `interval`.
    pub fn for_boxes(
        input: &ClustersInput,
        nbox: usize,
        molecules: usize,
        interval: Option<f64>,
    ) -> Clusters {
        let cutoffs = input.cutoffs();
        let len = input.max_cluster_size + 4;
        let dynamics = input.time_correlations().then(|| {
            let interval = interval.expect("validation: time correlations need molecular dynamics");
            Dynamics::new(input, molecules, interval)
        });
        let stable_states = dynamics.as_ref().is_some_and(Dynamics::classifies);
        Clusters {
            graph: BondGraph::new(cutoffs, stable_states).with_bond_energy(input.bond_energy),
            max_size: input.max_cluster_size,
            blocks: (0..nbox).map(|_| Blocks::new(len)).collect(),
            values: vec![0.0; len],
            bond_lengths: BondLengths::new(cutoffs.bond, input.bond_length_bins),
            contacts: None,
            dynamics,
        }
    }

    /// This sampler with the patch contacts of the bonds of box 1 when
    /// `input` asks for them (`PatchContacts`), classed by `spec`; the
    /// sites sampled must then be patchy monomers.
    #[must_use]
    pub fn with_patch_contacts(mut self, input: &ClustersInput, spec: ContactSpec) -> Clusters {
        if input.patch_contacts {
            self.contacts = Some(PatchContacts::new(
                spec,
                self.max_size,
                input.bond_length_bins,
                input.cluster_snapshots,
            ));
        }
        self
    }

    /// Add the counts of the graph of box `b`, `n` molecules, to its
    /// blocks; returns the dimer fraction.
    fn record_counts(&mut self, b: usize, n: usize) -> f64 {
        let max = self.max_size;
        let values = &mut self.values;
        values.fill(0.0);
        values[0] = n as f64;
        self.graph.add_cluster_sizes(&mut values[1..=max]);
        values[max + 1] = self.graph.overbonded() as f64;
        values[max + 2] = self.graph.bonds() as f64;
        values[max + 3] = self.graph.bond_length_sum();
        self.blocks[b].add(values);
        dimer_fraction(values[2], values[0])
    }

    /// Two rows per box, `mean` and `std` (block averages): `box`,
    /// `molecules`, `clusters_of_1` (the monomers), `clusters_of_2` (the
    /// dimers), ..., `clusters_of_<max>_or_more`, `dimer_fraction` (`2
    /// N_d / N` from the summed counts), `overbonded_molecules` (more than
    /// one bonded neighbor), `bonds` and `mean_bond_length_A` (the summed
    /// lengths over the summed bonds; NaN without a bond).
    pub fn table(&self) -> Table {
        let max = self.max_size;
        let mut names = vec!["box".to_string(), "molecules".to_string()];
        names.extend((1..max).map(|k| format!("clusters_of_{k}")));
        names.push(format!("clusters_of_{max}_or_more"));
        names.extend(
            [
                "dimer_fraction",
                "overbonded_molecules",
                "bonds",
                "mean_bond_length_A",
            ]
            .map(String::from),
        );
        box_statistics_table(&names, &self.blocks, move |n, sums| {
            let mut values: Vec<f64> = sums[..=max].iter().map(|s| s / n).collect();
            values.push(dimer_fraction(sums[2], sums[0]));
            values.push(sums[max + 1] / n);
            values.push(sums[max + 2] / n);
            values.push(if sums[max + 2] > 0.0 {
                sums[max + 3] / sums[max + 2]
            } else {
                f64::NAN
            });
            values
        })
    }

    /// Sample box `b`, its molecules read through `sites`: the counts,
    /// and for box 1 the bond lengths and the time correlations.
    pub fn sample_box(&mut self, b: usize, sites: &mut impl ClusterSites) {
        let lengths = (b == 0).then_some(&mut self.bond_lengths);
        self.graph.build(sites, lengths);
        let fraction = self.record_counts(b, sites.molecules());
        if let Some(contacts) = self.contacts.as_mut().filter(|_| b == 0) {
            contacts.sample(sites, &mut self.graph);
        }
        if let Some(dynamics) = self.dynamics.as_mut().filter(|_| b == 0) {
            dynamics.sample(sites, &self.graph, fraction);
        }
    }

    /// The warnings of the stage (box 1, molecular dynamics): a run
    /// shorter than [`fraction::MIN_RUNS_OVER_TAU`] relaxation times of
    /// the dimer fraction, or one whose dimer-fraction correlation never
    /// decays (`docs/cluster-sampling.md`).
    pub fn warnings(&self) -> Vec<String> {
        self.dynamics
            .as_ref()
            .map(Dynamics::warnings)
            .unwrap_or_default()
    }

    /// Every table of the sampler: `clusters`, `cluster_bond_lengths`,
    /// those of the patch contacts and those of the time correlations
    /// that are on.
    pub fn stage_tables(&self) -> Vec<(&'static str, Table)> {
        let mut tables = vec![
            ("clusters", self.table()),
            ("cluster_bond_lengths", self.bond_lengths.table()),
        ];
        if let Some(contacts) = &self.contacts {
            tables.extend(contacts.tables());
        }
        if let Some(dynamics) = &self.dynamics {
            tables.extend(dynamics.tables());
        }
        tables
    }

    /// The extended-XYZ frames of the first clusters of 3 or more
    /// molecules of box 1 (`ClusterSnapshots`; none without the patch
    /// contacts).
    pub fn snapshots(&self) -> &[String] {
        self.contacts.as_ref().map_or(&[], PatchContacts::snapshots)
    }
}

/// The fraction of the `molecules` bound in the `dimers`: `2 N_d / N`
/// (0 without a molecule).
fn dimer_fraction(dimers: f64, molecules: f64) -> f64 {
    if molecules > 0.0 {
        2.0 * dimers / molecules
    } else {
        0.0
    }
}

impl Sampler for Clusters {
    fn sample(&mut self, ens: &mut Ensemble) {
        for (b, sys) in ens.systems.iter_mut().enumerate() {
            self.sample_box(b, sys);
        }
    }

    fn tables(&self, _ens: &Ensemble) -> Vec<(&'static str, Table)> {
        self.stage_tables()
    }

    fn warnings(&self) -> Vec<String> {
        Clusters::warnings(self)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::system::testing::{argon, ensemble};

    /// The cut-offs of the tests: bonds below 2.6 A, stable dimers below
    /// 1.8 A, stable monomers beyond 2.8 A.
    const CUTOFFS: &str = r#""BondCutoff": 2.6, "DimerCutoff": 1.8, "MonomerCutoff": 2.8"#;

    /// The sampler of the JSON keys `keys` (with [`CUTOFFS`]) on argon
    /// molecules at `sites` in a 30 A box, one sample every 2 fs.
    fn sampler(keys: &str, sites: &[[f64; 3]]) -> (Ensemble, Clusters) {
        let mut ens = ensemble(&[argon()], &[&[sites.len()]], 30.0, 300.0, 1);
        place(&mut ens, sites);
        let input: ClustersInput = serde_json::from_str(&format!("{{ {CUTOFFS}{keys} }}")).unwrap();
        let clusters = Clusters::new(&ens, &input, Some(2.0));
        (ens, clusters)
    }

    /// Move the molecules of box 1 to `sites`.
    fn place(ens: &mut Ensemble, sites: &[[f64; 3]]) {
        for (i, &r) in sites.iter().enumerate() {
            ens.systems[0].particles.get_mut(i).move_to(r);
        }
        ens.systems[0].invalidate_neighbor_list();
    }

    /// Molecules 2 and 3 far apart, molecule 1 at the distances `r` from
    /// molecule 0 along x, one sample each.
    fn scripted(keys: &str, r: &[f64]) -> Clusters {
        let mut sites = [
            [5.0, 5.0, 5.0],
            [5.0, 5.0, 5.0],
            [15.0, 15.0, 15.0],
            [25.0, 25.0, 25.0],
        ];
        let (mut ens, mut clusters) = sampler(keys, &sites);
        for &d in r {
            sites[1][0] = 5.0 + d;
            place(&mut ens, &sites);
            clusters.sample(&mut ens);
        }
        clusters
    }

    /// The table `name` of `clusters`.
    fn table(clusters: &Clusters, name: &str) -> Table {
        let ens = Ensemble::new(&[[1.0; 3]], 1.0, 1, &[]);
        let tables = clusters.tables(&ens);
        let found = tables.into_iter().find(|(n, _)| *n == name);
        found.unwrap_or_else(|| panic!("no table {name}")).1
    }

    /// Per column the value of row `row`.
    fn row(table: &Table, row: usize) -> Vec<f64> {
        table.columns.iter().map(|c| c[row]).collect()
    }

    /// Assert that `got` equals `want` up to rounding, NaN equal to NaN.
    fn assert_close(got: &[f64], want: &[f64], what: &str) {
        assert_eq!(got.len(), want.len(), "{what}");
        for (k, (g, w)) in got.iter().zip(want).enumerate() {
            let same = (g - w).abs() < 1e-9 || (g.is_nan() && w.is_nan());
            assert!(same, "{what}[{k}]: {g} != {w}");
        }
    }

    #[test]
    fn the_table_averages_the_cluster_counts() {
        let (mut ens, mut clusters) = sampler(
            "",
            &[
                // Two dimers, 1.5 and 2.5 A long.
                [2.0, 2.0, 2.0],
                [3.5, 2.0, 2.0],
                [12.0, 12.0, 2.0],
                [12.0, 14.5, 2.0],
                // A linear trimer, 2 A bonds.
                [5.0, 20.0, 5.0],
                [7.0, 20.0, 5.0],
                [9.0, 20.0, 5.0],
                // A monomer.
                [22.0, 22.0, 22.0],
            ],
        );
        for _ in 0..3 {
            clusters.sample(&mut ens);
        }
        let states = clusters.table();
        assert_eq!(
            states.names,
            [
                "box",
                "molecules",
                "clusters_of_1",
                "clusters_of_2",
                "clusters_of_3",
                "clusters_of_4_or_more",
                "dimer_fraction",
                "overbonded_molecules",
                "bonds",
                "mean_bond_length_A"
            ]
        );
        let mean = [1.0, 8.0, 1.0, 2.0, 1.0, 0.0, 0.5, 1.0, 4.0, 2.0];
        assert_close(&row(&states, 0), &mean, "mean");
        // The same configuration in every sample: no spread.
        assert_close(&row(&states, 1)[1..], &[0.0; 9], "std");
        let lengths = table(&clusters, "cluster_bond_lengths");
        assert_eq!(lengths.columns[1].iter().sum::<f64>(), 12.0);
    }

    #[test]
    fn the_lifetimes_and_events_follow_the_bond_of_a_scripted_pair() {
        // Hard (cut-off 2.6): bonded, bonded, broken, bonded, broken,
        // bonded. Stable states (1.8, 2.8): dimer, window, window, dimer,
        // monomer (absorbing), dimer.
        let r = [1.7, 2.2, 2.7, 1.7, 3.0, 1.7];
        let linear =
            r#", "Lifetime": true, "Correlator": "Linear", "MaxLag": 5, "OriginInterval": 1"#;
        let clusters = scripted(linear, &r);
        let lifetime = table(&clusters, "cluster_lifetime");
        assert_eq!(
            lifetime.names,
            [
                "time_fs",
                "correlations",
                "hard_intermittent",
                "hard_continuous",
                "stable_states"
            ]
        );
        assert_eq!(lifetime.columns[0], [2.0, 4.0, 6.0, 8.0, 10.0]);
        assert_eq!(lifetime.columns[2], [1.0 / 3.0, 2.0 / 3.0, 0.5, 0.5, 1.0]);
        assert_eq!(lifetime.columns[3], [1.0 / 3.0, 0.0, 0.0, 0.0, 0.0]);
        // The excursion into the window keeps the stable dimer of origin
        // 0 up to lag 3; the monomer at sample 4 ends it.
        assert_eq!(lifetime.columns[4], [0.5, 0.5, 1.0, 0.0, 0.0]);
        // One order-n block of 5 elements holds every origin of the last
        // 5 samples: the same lags and values.
        let order_n = scripted(
            r#", "Lifetime": true, "OrderNBlocks": 1, "OrderNBlockElements": 5"#,
            &r,
        );
        assert_eq!(
            table(&order_n, "cluster_lifetime").columns,
            lifetime.columns
        );
        // The window is no event: one dissociation (sample 4) and one
        // association (sample 5) in 10 fs, the pair committed for 8 fs.
        let events = table(&clusters, "cluster_events");
        let want = [10.0, 1.0, 1.0, 100.0, 100.0, 25.0, 25.0, 0.8];
        assert_close(&row(&events, 0)[..8], &want, "events");
        assert_eq!(events.names[9], "dimer_lifetime_fs");
        assert_close(&[events.columns[9][0]], &[8.0], "lifetime");
        // The monomer between the break and the bond waits one sample.
        let waits = table(&clusters, "cluster_waiting_times");
        assert_eq!(waits.columns[5][0], 2.0, "both molecules wait one sample");
    }

    #[test]
    fn an_alternating_bond_anticorrelates_the_dimer_fraction() {
        // 4 molecules, one pair bonded every other sample: f_d = 0.5, 0.
        let r = [1.7, 3.0, 1.7, 3.0, 1.7, 3.0, 1.7, 3.0];
        let linear = r#", "FractionCorrelation": true, "Correlator": "Linear", "MaxLag": 3, "OriginInterval": 1"#;
        let clusters = scripted(linear, &r);
        let fraction = table(&clusters, "cluster_fraction_correlation");
        assert_close(&fraction.columns[2], &[-1.0, 1.0, -1.0], "C_f");
        assert_close(&fraction.columns[3], &[0.0, 0.0, 0.0], "tau_r");
        let dimer_fraction = row(&clusters.table(), 0)[6];
        assert!((dimer_fraction - 0.25).abs() < 1e-12, "{dimer_fraction}");
    }

    #[test]
    fn the_displacements_count_only_while_the_state_lasts() {
        // Molecule 2: a monomer moving 3 A per sample along y, across the
        // boundary. Molecules 0 and 1: a dimer across the x boundary
        // moving 2 A per sample along z for samples 0 to 2, then broken
        // (3.2 A apart) and at rest: two monomers from sample 3 on.
        let linear =
            r#", "Diffusion": true, "Correlator": "Linear", "MaxLag": 5, "OriginInterval": 1"#;
        let sites = [[29.5, 5.0, 5.0], [1.2, 5.0, 5.0], [15.0, 15.0, 15.0]];
        let (mut ens, mut clusters) = sampler(linear, &sites);
        for t in 0..6 {
            let z = 5.0 + 2.0 * f64::from(t.min(2));
            let x1 = if t < 3 { 1.2 } else { 2.7 };
            let sys = &mut ens.systems[0];
            sys.particles.get_mut(0).move_to([29.5, 5.0, z]);
            sys.particles.get_mut(1).move_to([x1, 5.0, z]);
            if t > 0 {
                let mut r = sys.particles.get(2).position();
                r[1] += 3.0;
                sys.particles.get_mut(2).move_to(r);
            }
            sys.invalidate_neighbor_list();
            clusters.sample(&mut ens);
        }
        let diffusion = table(&clusters, "cluster_diffusion");
        assert_eq!(
            diffusion.names[2..],
            [
                "hard_msd_monomer_A2",
                "hard_monomers",
                "hard_msd_dimer_A2",
                "hard_dimers",
                "stable_msd_monomer_A2",
                "stable_monomers",
                "stable_msd_dimer_A2",
                "stable_dimers"
            ]
        );
        let nan = f64::NAN;
        // Lag L: molecule 2 from 6 - L origins at (3 L)^2, molecules 0
        // and 1 at rest from the max(0, 3 - L) origins after the break.
        let expected = [
            [5.0, 9.0 / 5.0, 4.0, 2.0 / 5.0],
            [24.0, 6.0 / 4.0, 16.0, 1.0 / 4.0],
            [81.0, 1.0, nan, 0.0],
            [144.0, 1.0, nan, 0.0],
            [225.0, 1.0, nan, 0.0],
        ];
        for (lag, want) in expected.iter().enumerate() {
            let got = row(&diffusion, lag);
            assert_close(&got[2..6], want, "hard");
            assert_close(&got[6..], want, "stable");
        }
    }
}
