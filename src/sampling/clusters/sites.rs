//! What the clusters sampler reads of a configuration
//! (`docs/cluster-sampling.md`): the molecules, the nodes of the bond graph;
//! the pairs of their cores near enough to bond; and the points whose
//! displacements are their diffusion. [`ClusterSites`] hands these over,
//! so one sampler serves both kinds of run:
//!
//! - the point particles of a [`System`] are their own cores: the pairs
//!   come from the pair list the moves keep, the displacements are those
//!   of the particles;
//! - the rigid molecules of a molecular run ([`MoleculeCores`]) bond by
//!   their cores: the pairs come from the half list of the cores the
//!   force pass keeps ([`AnchorForces`]), and the displacements are
//!   those of the molecular centres of mass, as the diffusion of a
//!   molecule is that of its COM (the core also turns with the
//!   molecule, which adds a bounded wobble of up to `2 (m_p / m) a` to
//!   its displacement but nothing to the slope).

use super::contacts::PatchPair;
use crate::md::{AnchorForces, MoleculeStore};
use crate::neighbors::{WalkMode, walk_pairs};
use crate::system::{Fixed, System, fixed_distance2, norm2};

/// The lattice point and image counts of one point.
pub type LatticeImage = ([Fixed; 3], [isize; 3]);

/// A configuration as the clusters sampler reads it.
pub trait ClusterSites {
    /// The number of molecules.
    fn molecules(&self) -> usize;

    /// The lattice spacing per axis in Angstrom of the points of
    /// [`ClusterSites::diffusion_points`].
    fn spacing(&self) -> [f64; 3];

    /// The volume of the box in cubic Angstrom.
    fn volume(&self) -> f64;

    /// Call `pair(i, j, r2)` once for every pair of molecules `i != j`
    /// whose cores lie closer than `reach` Angstrom, `r2` their squared
    /// minimum-image distance; pairs further apart may be passed too.
    fn for_each_pair(&mut self, reach: f64, pair: impl FnMut(usize, usize, f64));

    /// Set `points` to the lattice point and image counts of every
    /// molecule whose unwrapped displacement is its diffusion, reusing
    /// the buffer.
    fn diffusion_points(&self, points: &mut Vec<LatticeImage>);

    /// The patch distance and the pair energy of molecules `i` and `j`:
    /// rigid molecules only, point particles have no patches (`None`, the
    /// default).
    fn patch_pair(&self, _i: usize, _j: usize) -> Option<PatchPair> {
        None
    }

    /// The core and the patch of molecule `i` in Angstrom, placed by the
    /// minimum image next to the core of molecule `origin` (inside the
    /// box): rigid molecules only (`None`, the default).
    fn sites_near(&self, _i: usize, _origin: usize) -> Option<[[f64; 3]; 2]> {
        None
    }
}

impl ClusterSites for System {
    fn molecules(&self) -> usize {
        self.npart()
    }

    fn spacing(&self) -> [f64; 3] {
        self.particles.spacing()
    }

    fn volume(&self) -> f64 {
        self.box_.volume()
    }

    /// The walk runs over the pair list the moves keep, so it is O(N)
    /// and rebuilds nothing of its own; validation keeps `reach` within
    /// the pair cut-off, the reach of that list.
    fn for_each_pair(&mut self, reach: f64, mut pair: impl FnMut(usize, usize, f64)) {
        debug_assert!(reach <= self.max_cutoff(), "{reach} A beyond the pair list");
        let delta = self.list_delta();
        self.ensure_neighbor_list(delta);
        let sys = &*self;
        let s = sys.particles.spacing();
        walk_pairs!(sys, WalkMode::Auto, 1.0, |i, j, pi, pj| {
            pair(i, j, fixed_distance2(pi.fixed(), pj.fixed(), s));
        });
    }

    fn diffusion_points(&self, points: &mut Vec<LatticeImage>) {
        points.clear();
        points.extend(self.particles.iter().map(|p| (p.fixed(), p.image())));
    }
}

/// The rigid molecules of a molecular run, read by their cores, with the
/// force pass whose neighbor list of the cores finds the pairs.
pub struct MoleculeCores<'a> {
    store: &'a MoleculeStore,
    forces: &'a AnchorForces,
}

impl<'a> MoleculeCores<'a> {
    /// The molecules of `store` and the force pass `forces` that last
    /// computed their forces.
    pub fn new(store: &'a MoleculeStore, forces: &'a AnchorForces) -> MoleculeCores<'a> {
        MoleculeCores { store, forces }
    }
}

impl ClusterSites for MoleculeCores<'_> {
    fn molecules(&self) -> usize {
        self.store.len()
    }

    fn spacing(&self) -> [f64; 3] {
        self.store.spacing()
    }

    fn volume(&self) -> f64 {
        self.store.length().iter().product()
    }

    /// The pairs of the half list of the force pass while it reaches
    /// `reach` (validation keeps the cut-offs of the sampler within the
    /// cut-off of the anchor potential, which the list covers right after
    /// a pass), else every pair: O(N) per sample in a run, and correct
    /// whatever the state of the list.
    fn for_each_pair(&mut self, reach: f64, mut pair: impl FnMut(usize, usize, f64)) {
        let (cores, s) = (self.store.cores(), self.store.spacing());
        let mut visit = |i: usize, j: usize| pair(i, j, fixed_distance2(cores[i], cores[j], s));
        if self.forces.list_reach(self.store) >= reach {
            self.forces.for_each_listed_pair(visit);
        } else {
            for i in 0..cores.len() {
                for j in i + 1..cores.len() {
                    visit(i, j);
                }
            }
        }
    }

    /// The centres of mass.
    fn diffusion_points(&self, points: &mut Vec<LatticeImage>) {
        points.clear();
        points.extend((0..self.store.len()).map(|i| centre_of_mass_point(self.store, i)));
    }

    /// The patch-site distance `|c_j + p e_j - c_i - p e_i|` (minimum
    /// image of the centres; `p` the patch offset: the KickAnchored anchor
    /// offset, half the PatchyLJ bond length), the pair energy of the
    /// potential of the force pass and the PatchyLJ bond weight.
    fn patch_pair(&self, i: usize, j: usize) -> Option<PatchPair> {
        let (_, s) = self.forces.pair_displacements(self.store, i, j);
        Some(PatchPair {
            s: norm2(s).sqrt(),
            energy: self.forces.pair_energy(self.store, i, j),
            weight: self.forces.pair_bond_weight(self.store, i, j),
        })
    }

    fn sites_near(&self, i: usize, origin: usize) -> Option<[[f64; 3]; 2]> {
        let (centre, r) = (
            self.store.core_position(origin),
            self.store.core_displacement(i, origin),
        );
        let core: [f64; 3] = std::array::from_fn(|k| centre[k] + r[k]);
        let anchor = self
            .store
            .orientation(i)
            .map(|x| x * self.forces.kernel().patch_offset());
        Some([core, std::array::from_fn(|k| core[k] + anchor[k])])
    }
}

/// The COM of molecule `i` of `store` as a lattice point and image
/// counts: its centre, exactly (the beads have equal masses).
fn centre_of_mass_point(store: &MoleculeStore, i: usize) -> LatticeImage {
    (store.cores()[i], store.core_image(i))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::md::SiteModel;
    use crate::md::molecule_testing::{no2, no2_fluid};
    use crate::potentials::KickAnchored;
    use crate::sampling::clusters::graph::BondGraph;
    use crate::sampling::clusters::states::Cutoffs;
    use crate::system::{from_lattice, unwrap_position};

    /// The edge of the test box in Angstrom: a power of two, so that the
    /// cores below are exact on the lattice, and large enough for the
    /// list of the anchor potential (cut-off 9.3175 A, skin 2 A).
    const BOX: f64 = 32.0;

    /// The bond cut-off of the tests: 0.70 sigma of NO2 (below the model R_c = 0.86 sigma), the stable states
    /// around it.
    const CUTOFFS: Cutoffs = Cutoffs {
        bond: 2.6089,
        dimer: 2.4,
        monomer: 3.2,
    };

    /// NO2 molecules with their cores at `cores` (bonds along z) in the
    /// test box.
    fn store_of(cores: &[[f64; 3]]) -> MoleculeStore {
        let mut store = MoleculeStore::new([BOX; 3], vec![no2()]);
        for &core in cores {
            store.push(core, [0.0, 0.0, no2().rod_length], 0);
        }
        store
    }

    /// The force pass of the NO2 anchor potential after its pass over
    /// `store`: its list covers the cores.
    fn listed(store: &mut MoleculeStore) -> AnchorForces {
        let mut forces = AnchorForces::new(KickAnchored::no2_baseline(), 2.0);
        store.compute_site_forces(&mut forces.force_field());
        forces
    }

    /// The clusters of 1, 2, 3 and 4 or more molecules of `store` read
    /// through `forces`, and the bonds.
    fn counts(store: &MoleculeStore, forces: &AnchorForces) -> ([f64; 4], usize) {
        let mut graph = BondGraph::new(CUTOFFS, true);
        graph.build(&mut MoleculeCores::new(store, forces), None);
        let mut sizes = [0.0; 4];
        graph.add_cluster_sizes(&mut sizes);
        (sizes, graph.bonds())
    }

    #[test]
    fn hand_built_molecules_bond_by_their_cores_across_the_faces() {
        let mut store = store_of(&[
            // A dimer across the x face, 2.5 A apart.
            [31.0, 5.0, 5.0],
            [1.5, 5.0, 5.0],
            // A linear trimer across the y and z faces, 2 A bonds.
            [10.0, 31.0, 31.5],
            [10.0, 1.0, 31.5],
            [10.0, 3.0, 31.5],
            // A dimer across the edge of the x and z faces.
            [0.5, 16.0, 0.5],
            [31.0, 16.0, 31.5],
            // Monomers: one just beyond the cut-off of another, one far
            // away.
            [20.0, 20.0, 10.0],
            [22.75, 20.0, 10.0],
            [16.0, 10.0, 20.0],
        ]);
        // The patches sit 1.2 A above their cores: a patch-core distance
        // below the cut-off is no bond.
        let forces = listed(&mut store);
        assert!(forces.list_reach(&store) >= CUTOFFS.monomer);
        let expected = ([3.0, 2.0, 1.0, 0.0], 4);
        assert_eq!(counts(&store, &forces), expected, "the list");
        // A pass that never ran has no list: every pair, the same graph.
        let unlisted = AnchorForces::new(KickAnchored::no2_baseline(), 2.0);
        assert_eq!(unlisted.list_reach(&store), 0.0);
        assert_eq!(counts(&store, &unlisted), expected, "every pair");
    }

    #[test]
    fn a_reach_beyond_the_list_walks_every_pair() {
        // Molecule 2 lies beyond the list radius of the other two.
        let mut store = store_of(&[[5.0; 3], [7.0, 5.0, 5.0], [20.0; 3]]);
        let forces = listed(&mut store);
        let mut cores = MoleculeCores::new(&store, &forces);
        let mut pairs = Vec::new();
        cores.for_each_pair(CUTOFFS.bond, |i, j, r2| {
            pairs.push((i.min(j), i.max(j), r2));
        });
        assert_eq!(pairs, [(0, 1, 4.0)], "the list");
        pairs.clear();
        cores.for_each_pair(f64::INFINITY, |i, j, r2| pairs.push((i, j, r2.sqrt())));
        let far = 15.0 * 3.0_f64.sqrt();
        assert_eq!(pairs.len(), 3, "every pair");
        assert!((pairs[1].2 - far).abs() < 1e-12, "{pairs:?}");
    }

    /// The clusters of the cores of `store` by a search over all pairs:
    /// per molecule the smallest index of its cluster.
    fn brute_force_clusters(store: &MoleculeStore, cutoff: f64) -> Vec<usize> {
        let n = store.len();
        let length = store.length();
        let bonded = |a: usize, b: usize| {
            let (ra, rb) = (store.core_position(a), store.core_position(b));
            let r2: f64 = (0..3)
                .map(|k| {
                    let d = ra[k] - rb[k];
                    (d - length[k] * (d / length[k]).round()).powi(2)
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
    fn the_clusters_of_a_molecular_run_match_a_brute_force_search_on_its_snapshots() {
        // 256 NO2 molecules at rho* = 0.4 and 300 K, 5 fs per snapshot;
        // the bond cut-off of the first shell gives clusters of every
        // size.
        let (mut store, mut forces) = no2_fluid(256, 0.4, 300.0, 3);
        let mut graph = BondGraph::new(
            Cutoffs {
                bond: 4.2,
                ..CUTOFFS
            },
            false,
        );
        for snapshot in 0..10 {
            for _ in 0..10 {
                store.rattle_step(0.5, &mut forces.force_field());
            }
            assert!(forces.list_reach(&store) >= 4.2, "the list serves");
            graph.build(&mut MoleculeCores::new(&store, &forces), None);
            let expected = brute_force_clusters(&store, 4.2);
            let mut sizes = [0.0; 4];
            graph.add_cluster_sizes(&mut sizes);
            assert!(sizes[3] > 0.0, "snapshot {snapshot}: {sizes:?}");
            for a in 0..store.len() {
                for b in a + 1..store.len() {
                    assert_eq!(
                        graph.cluster_of(a) == graph.cluster_of(b),
                        expected[a] == expected[b],
                        "snapshot {snapshot}: {a} and {b}"
                    );
                }
            }
        }
    }

    #[test]
    fn the_chemical_criterion_bonds_the_pairs_within_the_cutoff_below_the_bond_energy() {
        // A dense NO2 fluid with a cut-off at the first shell. The median
        // pair energy of the pairs within it as the bond energy: the
        // criterion keeps exactly the pairs within the cut-off whose pair
        // energy lies below it.
        let (mut store, mut forces) = no2_fluid(256, 0.4, 300.0, 3);
        for _ in 0..20 {
            store.rattle_step(0.5, &mut forces.force_field());
        }
        let cutoffs = Cutoffs {
            bond: 4.2,
            ..CUTOFFS
        };
        let mut cores = MoleculeCores::new(&store, &forces);
        let mut expected = Vec::new();
        let mut within = 0;
        cores.for_each_pair(f64::INFINITY, |i, j, r2| {
            if r2 < 4.2 * 4.2 {
                within += 1;
                expected.push((i.min(j), i.max(j)));
            }
        });
        let mut energies: Vec<f64> = expected
            .iter()
            .map(|&(i, j)| cores.patch_pair(i, j).unwrap().energy)
            .collect();
        energies.sort_by(f64::total_cmp);
        let limit = energies[energies.len() / 2];
        let mut chemical = BondGraph::new(cutoffs, true).with_bond_energy(Some(limit));
        chemical.build(&mut cores, None);
        expected.retain(|&(i, j)| cores.patch_pair(i, j).unwrap().energy < limit);
        expected.sort_unstable();
        let mut found: Vec<(usize, usize)> = chemical
            .bond_list()
            .iter()
            .map(|&(i, j, _)| (i.min(j), i.max(j)))
            .collect();
        found.sort_unstable();
        assert_eq!(found, expected);
        assert!(
            !found.is_empty() && found.len() < within,
            "{} of {within}",
            found.len()
        );
        // A stable dimer of the chemical criterion is a chemical bond.
        let mut labels = Vec::new();
        chemical.stable_labels(&mut labels);
        for (i, &label) in labels.iter().enumerate() {
            if (label as usize) < labels.len() {
                let pair = (i.min(label as usize), i.max(label as usize));
                assert!(found.binary_search(&pair).is_ok(), "{pair:?}");
            }
        }
        // An energy above every pair energy is the distance criterion.
        let mut distance = BondGraph::new(cutoffs, false);
        distance.build(&mut cores, None);
        let mut loose = BondGraph::new(cutoffs, false).with_bond_energy(Some(f64::MAX));
        loose.build(&mut cores, None);
        assert_eq!(loose.bonds(), distance.bonds());
        assert_eq!(distance.bonds(), within);
    }

    #[test]
    fn the_diffusion_points_are_the_unwrapped_centres_of_mass() {
        // The COM is the centre of the rod. The first molecule was pushed
        // across the x face, the second from two boxes away.
        let model = SiteModel::rod(40.0, 1.0);
        let mut store = MoleculeStore::new([BOX; 3], vec![model]);
        store.push([32.25, 4.0, 4.0], [2.0, 0.0, 0.0], 0);
        store.push([-2.5, 8.0, 40.0], [0.0, -2.0, 0.0], 0);
        let forces = AnchorForces::new(KickAnchored::no2_baseline(), 2.0);
        let mut points = Vec::new();
        MoleculeCores::new(&store, &forces).diffusion_points(&mut points);
        let spacing = store.spacing();
        for (i, &(q, image)) in points.iter().enumerate() {
            let x = std::array::from_fn(|k| from_lattice(q[k], spacing[k], BOX));
            let com = unwrap_position(x, image, [BOX; 3]);
            let want = store.centre_of_mass_unwrapped(i);
            for k in 0..3 {
                assert!((com[k] - want[k]).abs() < 1e-12, "{i}: {com:?} {want:?}");
            }
        }
        assert_eq!(points[0].1, [1, 0, 0], "the COM crossed the x face");
        assert_eq!(points[1].1, [-1, 0, 1]);
    }
}
