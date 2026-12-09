//! The bond graph of one configuration: molecules whose cores lie closer
//! than `BondCutoff` (minimum image) are bonded, and the connected
//! components of the bonds are the clusters (`docs/cluster-sampling.md`). One
//! walk over the pairs of cores near enough ([`ClusterSites`]) finds
//! the bonds, a [`UnionFind`] the clusters; the buffers are kept from
//! sample to sample. With a bond energy ([`BondGraph::with_bond_energy`],
//! `Clusters.BondEnergy`) a pair within the cut-off is bonded only when
//! its pair energy lies below it: the chemical bond criterion of rigid
//! molecules.

use super::bond_lengths::BondLengths;
use super::sites::ClusterSites;
use super::states::{Cutoffs, Within, pair_label};
use super::union_find::UnionFind;

/// The bonds and clusters of the last configuration built.
pub struct BondGraph {
    cutoffs: Cutoffs,
    /// Whether the build also finds the neighbors of the stable states.
    stable_states: bool,
    clusters: UnionFind,
    /// Per molecule: its bonded neighbors.
    bonded: Vec<Within>,
    /// Per molecule: its neighbors within `MonomerCutoff`, and the
    /// squared distance to the last one found.
    near: Vec<Within>,
    near_r2: Vec<f64>,
    /// The bonds: the two molecules and their core distance in Angstrom.
    bonds: Vec<(usize, usize, f64)>,
    /// The sum of the bond lengths in Angstrom.
    bond_length_sum: f64,
    /// The chemical criterion: the largest pair energy of a bond in
    /// Kelvin (`None`: the distance alone).
    bond_energy: Option<f64>,
    /// The pairs within the bond cut-off, awaiting the energy test.
    candidates: Vec<(usize, usize, f64)>,
}

impl BondGraph {
    /// The graph of the bonds shorter than `cutoffs.bond`; with
    /// `stable_states` also the neighbors of [`BondGraph::stable_labels`].
    pub fn new(cutoffs: Cutoffs, stable_states: bool) -> BondGraph {
        BondGraph {
            cutoffs,
            stable_states,
            clusters: UnionFind::default(),
            bonded: Vec::new(),
            near: Vec::new(),
            near_r2: Vec::new(),
            bonds: Vec::new(),
            bond_length_sum: 0.0,
            bond_energy: None,
            candidates: Vec::new(),
        }
    }

    /// Bond only the pairs whose pair energy lies below `energy` Kelvin
    /// (read through [`ClusterSites::patch_pair`]; sites without a pair
    /// energy bond by the distance alone). `None` keeps the distance
    /// criterion.
    #[must_use]
    pub fn with_bond_energy(mut self, energy: Option<f64>) -> Self {
        self.bond_energy = energy;
        self
    }

    /// The chemical criterion, if any: the largest pair energy of a bond
    /// in Kelvin.
    pub fn bond_energy(&self) -> Option<f64> {
        self.bond_energy
    }

    /// Find the bonds and the clusters of `sites`, adding every bond
    /// length to `lengths` when given, in one pass over the pairs of
    /// cores within the cut-offs (see [`ClusterSites::for_each_pair`]).
    pub fn build(&mut self, sites: &mut impl ClusterSites, mut lengths: Option<&mut BondLengths>) {
        self.reset(sites.molecules());
        let bond2 = self.cutoffs.bond * self.cutoffs.bond;
        let monomer2 = self.cutoffs.monomer * self.cutoffs.monomer;
        let reach = if self.stable_states {
            self.cutoffs.bond.max(self.cutoffs.monomer)
        } else {
            self.cutoffs.bond
        };
        let chemical = self.bond_energy.is_some();
        sites.for_each_pair(reach, |i, j, r2| {
            if r2 < bond2 {
                if chemical {
                    self.candidates.push((i, j, r2));
                } else {
                    self.add_bond(i, j, r2.sqrt(), lengths.as_deref_mut());
                }
            }
            if self.stable_states && r2 < monomer2 {
                for (a, b) in [(i, j), (j, i)] {
                    self.near[a].add(b);
                    self.near_r2[a] = r2;
                }
            }
        });
        if let Some(limit) = self.bond_energy {
            let candidates = std::mem::take(&mut self.candidates);
            for &(i, j, r2) in &candidates {
                if sites.patch_pair(i, j).is_none_or(|p| p.energy < limit) {
                    self.add_bond(i, j, r2.sqrt(), lengths.as_deref_mut());
                }
            }
            self.candidates = candidates;
            self.candidates.clear();
        }
    }

    /// Clear the graph for `n` molecules, reusing the buffers.
    fn reset(&mut self, n: usize) {
        self.clusters.reset(n);
        self.bonded.clear();
        self.bonded.resize(n, Within::default());
        if self.stable_states {
            self.near.clear();
            self.near.resize(n, Within::default());
            self.near_r2.clear();
            self.near_r2.resize(n, f64::INFINITY);
        }
        self.bonds.clear();
        self.bond_length_sum = 0.0;
    }

    /// Bond `i` and `j`, `r` Angstrom apart.
    fn add_bond(&mut self, i: usize, j: usize, r: f64, lengths: Option<&mut BondLengths>) {
        self.bonded[i].add(j);
        self.bonded[j].add(i);
        self.clusters.union(i, j);
        self.bonds.push((i, j, r));
        self.bond_length_sum += r;
        if let Some(lengths) = lengths {
            lengths.add(r);
        }
    }

    /// The number of bonds.
    pub fn bonds(&self) -> usize {
        self.bonds.len()
    }

    /// The bonds: the two molecules and their core distance in
    /// Angstrom, in the order found.
    pub fn bond_list(&self) -> &[(usize, usize, f64)] {
        &self.bonds
    }

    /// The summed length of the bonds in Angstrom.
    pub fn bond_length_sum(&self) -> f64 {
        self.bond_length_sum
    }

    /// The molecules with more than one bonded neighbor.
    pub fn overbonded(&self) -> usize {
        self.bonded.iter().filter(|w| w.count > 1).count()
    }

    /// Add one to `histogram[k - 1]` for every cluster of `k` molecules;
    /// the last element also counts the larger clusters.
    pub fn add_cluster_sizes(&self, histogram: &mut [f64]) {
        let last = histogram.len() - 1;
        for size in self.clusters.set_sizes() {
            histogram[(size - 1).min(last)] += 1.0;
        }
    }

    /// The labels by [`Criterion::Hard`](super::states::Criterion::Hard)
    /// into `labels`: a molecule with exactly one bonded neighbor that has
    /// only it (a cluster of two) is a dimer.
    pub fn hard_labels(&self, labels: &mut Vec<u32>) {
        labels.clear();
        labels.extend((0..self.bonded.len()).map(|i| pair_label(&self.bonded, i, true)));
    }

    /// The labels by
    /// [`Criterion::StableStates`](super::states::Criterion::StableStates)
    /// into `labels`: a molecule with exactly one neighbor within
    /// `MonomerCutoff`, which has only it, closer than `DimerCutoff` is a
    /// stable dimer; one without a neighbor within `MonomerCutoff` a stable
    /// monomer.
    ///
    /// # Panics
    ///
    /// If the graph was made without the stable states.
    pub fn stable_labels(&self, labels: &mut Vec<u32>) {
        assert!(self.stable_states, "a BondGraph without the stable states");
        let dimer2 = self.cutoffs.dimer * self.cutoffs.dimer;
        // With the chemical criterion a stable dimer is also a chemical
        // bond: its one near neighbor is its one bonded neighbor.
        let chemical = |i: usize| {
            self.bond_energy.is_none()
                || (self.bonded[i].count == 1 && self.bonded[i].last == self.near[i].last)
        };
        labels.clear();
        labels.extend(
            (0..self.near.len())
                .map(|i| pair_label(&self.near, i, self.near_r2[i] < dimer2 && chemical(i))),
        );
    }

    /// The root of the cluster of molecule `i`: the same for every
    /// molecule of the cluster.
    pub fn cluster_of(&mut self, i: usize) -> usize {
        self.clusters.find(i)
    }

    /// The number of molecules in the cluster of molecule `i`.
    pub fn cluster_size(&mut self, i: usize) -> usize {
        self.clusters.size_of(i)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::sampling::clusters::states::{MONOMER, NEITHER};
    use crate::system::System;
    use crate::system::testing::{argon, ensemble};
    use rand::RngExt;
    use rand_mt::Mt;

    /// The edge of the test box: a power of two, so that the positions
    /// and distances below are exact on the lattice.
    const BOX: f64 = 32.0;

    /// A bond cut-off that is exact in binary, and the stable states
    /// around it.
    const CUTOFFS: Cutoffs = Cutoffs {
        bond: 2.5,
        dimer: 2.0,
        monomer: 3.0,
    };

    /// Argon molecules (pair cut-off 8.5 A) at `positions` in the test
    /// box.
    fn placed(positions: &[[f64; 3]]) -> System {
        let mut ens = ensemble(&[argon()], &[&[positions.len()]], BOX, 300.0, 1);
        let sys = &mut ens.systems[0];
        for (i, &r) in positions.iter().enumerate() {
            sys.particles.get_mut(i).move_to(r);
        }
        sys.invalidate_neighbor_list();
        ens.systems.swap_remove(0)
    }

    /// The graph of `positions`, with the stable states.
    fn graph_of(positions: &[[f64; 3]]) -> BondGraph {
        let mut graph = BondGraph::new(CUTOFFS, true);
        graph.build(&mut placed(positions), None);
        graph
    }

    /// The clusters of 1, 2, 3 and 4 or more molecules.
    fn sizes(graph: &BondGraph) -> [f64; 4] {
        let mut histogram = [0.0; 4];
        graph.add_cluster_sizes(&mut histogram);
        histogram
    }

    /// `n` molecules along x, `step` A apart, from `start`.
    fn row(start: [f64; 3], step: f64, n: usize) -> Vec<[f64; 3]> {
        (0..n)
            .map(|k| [start[0] + step * k as f64, start[1], start[2]])
            .collect()
    }

    #[test]
    fn far_molecules_are_all_monomers() {
        let graph = graph_of(&[[2.0; 3], [10.0; 3], [20.0; 3], [2.0, 20.0, 10.0]]);
        assert_eq!(sizes(&graph), [4.0, 0.0, 0.0, 0.0]);
        assert_eq!((graph.bonds(), graph.overbonded()), (0, 0));
    }

    #[test]
    fn isolated_pairs_are_dimers() {
        let graph = graph_of(&[
            [2.0, 2.0, 2.0],
            [4.0, 2.0, 2.0],
            [12.0, 12.0, 2.0],
            [12.0, 14.25, 2.0],
            [22.0, 22.0, 22.0],
        ]);
        assert_eq!(sizes(&graph), [1.0, 2.0, 0.0, 0.0]);
        assert_eq!((graph.bonds(), graph.overbonded()), (2, 0));
        assert_eq!(graph.bond_length_sum(), 2.0 + 2.25);
    }

    #[test]
    fn a_linear_trimer_is_one_cluster_with_one_overbonded_molecule() {
        let graph = graph_of(&row([5.0; 3], 2.0, 3));
        assert_eq!(sizes(&graph), [0.0, 0.0, 1.0, 0.0]);
        assert_eq!((graph.bonds(), graph.overbonded()), (2, 1));
    }

    #[test]
    fn a_triangle_is_one_cluster_of_three_bonds() {
        let graph = graph_of(&[[5.0, 5.0, 5.0], [7.0, 5.0, 5.0], [6.0, 6.5, 5.0]]);
        assert_eq!(sizes(&graph), [0.0, 0.0, 1.0, 0.0]);
        assert_eq!((graph.bonds(), graph.overbonded()), (3, 3));
    }

    #[test]
    fn a_chain_across_the_boundary_is_one_cluster_in_the_last_bin() {
        // Five molecules 2 A apart from x = 28 on, wrapping past x = 32.
        let mut graph = graph_of(&row([28.0, 5.0, 5.0], 2.0, 5));
        assert_eq!(sizes(&graph), [0.0, 0.0, 0.0, 1.0]);
        assert_eq!(graph.bonds(), 4);
        let root = graph.cluster_of(0);
        assert!((1..5).all(|i| graph.cluster_of(i) == root));
    }

    #[test]
    fn a_pair_at_the_cutoff_is_not_bonded() {
        let at = graph_of(&[[5.0; 3], [7.5, 5.0, 5.0]]);
        assert_eq!((sizes(&at), at.bonds()), ([2.0, 0.0, 0.0, 0.0], 0));
        let inside = graph_of(&[[5.0; 3], [7.499, 5.0, 5.0]]);
        assert_eq!((sizes(&inside), inside.bonds()), ([0.0, 1.0, 0.0, 0.0], 1));
    }

    #[test]
    fn the_labels_follow_each_criterion() {
        let graph = graph_of(&[
            // 0-1: a stable dimer.
            [5.0, 5.0, 5.0],
            [6.5, 5.0, 5.0],
            // 2: a monomer.
            [15.0, 15.0, 15.0],
            // 3-4: bonded, but in the window of the stable states.
            [5.0, 20.0, 5.0],
            [7.25, 20.0, 5.0],
            // 5-6: not bonded, but within MonomerCutoff: the window.
            [20.0, 5.0, 25.0],
            [22.75, 5.0, 25.0],
        ]);
        let (m, n) = (MONOMER, NEITHER);
        let mut labels = Vec::new();
        graph.hard_labels(&mut labels);
        assert_eq!(labels, [1, 0, m, 4, 3, m, m]);
        graph.stable_labels(&mut labels);
        assert_eq!(labels, [1, 0, m, n, n, n, n]);
    }

    /// The clusters by a search over all pairs: per molecule the
    /// smallest index of its cluster.
    fn brute_force_clusters(sys: &System, cutoff: f64) -> Vec<usize> {
        let n = sys.npart();
        let positions: Vec<[f64; 3]> = sys.particles.iter().map(|p| p.position()).collect();
        let bonded = |a: usize, b: usize| {
            let r2: f64 = (0..3)
                .map(|k| {
                    let d = positions[a][k] - positions[b][k];
                    (d - BOX * (d / BOX).round()).powi(2)
                })
                .sum();
            r2 < cutoff * cutoff
        };
        let mut cluster = vec![usize::MAX; n];
        for start in 0..n {
            if cluster[start] != usize::MAX {
                continue;
            }
            cluster[start] = start;
            let mut stack = vec![start];
            while let Some(a) = stack.pop() {
                for (b, of_b) in cluster.iter_mut().enumerate() {
                    if *of_b == usize::MAX && bonded(a, b) {
                        *of_b = start;
                        stack.push(b);
                    }
                }
            }
        }
        cluster
    }

    #[test]
    fn the_clusters_match_a_brute_force_search_on_random_configurations() {
        let mut rng = Mt::new(7);
        for (n, cutoff) in [(50, 3.0), (200, 3.5), (400, 4.0)] {
            let positions: Vec<[f64; 3]> = (0..n)
                .map(|_| std::array::from_fn(|_| rng.random::<f64>() * BOX))
                .collect();
            let mut sys = placed(&positions);
            let cutoffs = Cutoffs {
                bond: cutoff,
                ..CUTOFFS
            };
            let mut graph = BondGraph::new(cutoffs, false);
            graph.build(&mut sys, None);
            let expected = brute_force_clusters(&sys, cutoff);
            for a in 0..n {
                for b in a + 1..n {
                    assert_eq!(
                        graph.cluster_of(a) == graph.cluster_of(b),
                        expected[a] == expected[b],
                        "{n} molecules: {a} and {b}"
                    );
                }
            }
        }
    }
}
