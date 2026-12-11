//! The patch contacts of the bonds (`Clusters.PatchContacts`, the trimer
//! check of the roadmap, 9.2): whether a bond of the radial criterion
//! `R < BondCutoff` is a chemical bond of the patches or only two cores
//! close together. Rigid molecules only, read through
//! [`ClusterSites::patch_pair`].
//!
//! Every bond of box 1 is classed by its anchor distance `s` with the
//! on-axis double well of the KickAnchored potential ([`Contact`]): below
//! `R_c - 2d` (the bond criterion, on axis) the anchors sit in the bonded
//! basin (a chemical bond); between `R_c - 2d` and `s_c = 2^(1/6) sigma -
//! 2d` the bond correction acts but the anchors are outside the barrier;
//! beyond, the pair is plain Lennard-Jones. A PatchyLJ bond is classed by
//! its bond weight `phi = g_i g_j B(r)` instead: chemical for `phi >=
//! 1/2` (the patches face each other within the bond range), outer for
//! `0 < phi < 1/2` (the bond term acts in part), apart for `phi = 0`
//! (plain Lennard-Jones); its `s` is the distance of the patch sites half
//! a bond length out on the axes, 0 for facing patches at `r_b`. A trimer is then a
//! doubly bonded unit when two of its bonds are chemical, and a dimer
//! with a third molecule merely inside the cut-off when one is. The
//! sampler writes, over the stage:
//!
//! - `cluster_contacts`: per cluster size (2, 3, ..., `MaxClusterSize`
//!   or more) and contact class the bonds and their mean `R`, `s` and
//!   pair energy;
//! - `cluster_chemical_bonds`: per cluster size from 3 on the clusters
//!   with 0, 1, 2 and 3 or more chemical bonds;
//! - `cluster_patch_distances` and `cluster_bond_energies`: the
//!   histograms of `s` and of the pair energy of the bonds in dimers and
//!   in larger clusters;
//! - with `ClusterSnapshots`, the first clusters of 3 or more molecules
//!   as extended-XYZ frames ([`PatchContacts::snapshots`]).

use super::graph::BondGraph;
use super::sites::ClusterSites;
use crate::io::table::Table;
use crate::potentials::RodPotential;
use std::fmt::Write;

/// The patch distance and the pair energy of two molecules.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PatchPair {
    /// The patch distance `s` in Angstrom.
    pub s: f64,
    /// The pair energy in Kelvin.
    pub energy: f64,
    /// The PatchyLJ bond weight `phi` in `[0, 1]`; `None` for
    /// KickAnchored.
    pub weight: Option<f64>,
}

/// What the anchors of a bond do, by the on-axis double well of the
/// KickAnchored potential.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Contact {
    /// `s < R_c - 2d`: the anchors inside the bonded basin, a chemical
    /// bond.
    Chemical,
    /// `R_c - 2d <= s < s_c`: the bond correction acts, the anchors are
    /// beyond the bond criterion.
    Outer,
    /// `s >= s_c`: plain Lennard-Jones, the anchors apart.
    Apart,
}

impl Contact {
    /// Every class, in the order of the rows.
    pub const ALL: [Contact; 3] = [Contact::Chemical, Contact::Outer, Contact::Apart];

    /// The row label.
    pub fn name(self) -> &'static str {
        match self {
            Contact::Chemical => "chemical",
            Contact::Outer => "outer",
            Contact::Apart => "apart",
        }
    }

    fn index(self) -> usize {
        self as usize
    }
}

/// The thresholds of the classes and the ranges of the histograms, from
/// the rod potential.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ContactSpec {
    /// Class by the bond weight (PatchyLJ) rather than by `s`.
    pub by_weight: bool,
    /// `R_c - 2d` in Angstrom: the facing anchors of a pair at the bond
    /// criterion `R_c` (`BondCutoff`).
    pub depth_switch_end: f64,
    /// `s_c` in Angstrom.
    pub patch_reach: f64,
    /// The top of the `s` histogram in Angstrom: `BondCutoff + 2d`, the
    /// largest anchor distance of a bond.
    pub max_patch_distance: f64,
    /// The range of the energy histogram in Kelvin: from 5% below the
    /// bonded minimum to a quarter of its depth above zero; the end bins
    /// also count the energies beyond.
    pub energy_range: (f64, f64),
}

impl ContactSpec {
    /// The classes and ranges of `potential` for bonds shorter than
    /// `bond_cutoff` Angstrom.
    pub fn of(potential: &RodPotential, bond_cutoff: f64) -> ContactSpec {
        let minimum = potential.bond_minimum();
        let p = potential.patch_offset();
        match potential {
            RodPotential::KickAnchored(anchor) => ContactSpec {
                by_weight: false,
                depth_switch_end: bond_cutoff - 2.0 * p,
                patch_reach: anchor.anchor_reach(),
                max_patch_distance: bond_cutoff + 2.0 * p,
                energy_range: (1.05 * minimum, -0.25 * minimum),
            },
            RodPotential::PatchyLj(patchy) => ContactSpec {
                by_weight: true,
                depth_switch_end: 0.0,
                patch_reach: patchy.bond_reach(),
                max_patch_distance: bond_cutoff + 2.0 * p,
                energy_range: (1.05 * minimum, -0.25 * minimum),
            },
        }
    }

    /// The class of the bond `pair`: by its bond weight or by its patch
    /// distance.
    pub fn classify(&self, pair: &PatchPair) -> Contact {
        match pair.weight {
            Some(w) if self.by_weight => {
                if w >= 0.5 {
                    Contact::Chemical
                } else if w > 0.0 {
                    Contact::Outer
                } else {
                    Contact::Apart
                }
            }
            _ => self.contact(pair.s),
        }
    }

    /// The class of a bond whose patches are `s` Angstrom apart (by the
    /// KickAnchored anchor distance).
    pub fn contact(&self, s: f64) -> Contact {
        if s < self.depth_switch_end {
            Contact::Chemical
        } else if s < self.patch_reach {
            Contact::Outer
        } else {
            Contact::Apart
        }
    }
}

/// A histogram over `[lo, hi)` of two columns, the bonds in dimers and
/// in larger clusters; the end bins also count the values beyond.
struct Histogram {
    lo: f64,
    width: f64,
    /// Per bin: the dimer bonds and the bonds of larger clusters.
    counts: Vec<[f64; 2]>,
}

impl Histogram {
    fn new((lo, hi): (f64, f64), bins: usize) -> Histogram {
        Histogram {
            lo,
            width: (hi - lo) / bins as f64,
            counts: vec![[0.0; 2]; bins],
        }
    }

    /// Count `x` in column 0 (`dimer`) or 1.
    fn add(&mut self, x: f64, dimer: bool) {
        let last = self.counts.len() - 1;
        let bin = ((x - self.lo) / self.width).max(0.0) as usize;
        self.counts[bin.min(last)][usize::from(!dimer)] += 1.0;
    }

    /// One row per bin: the bin centre `x`, the counts and the
    /// probability densities of both columns (0 without a count).
    fn table(&self, x: &str) -> Table {
        let mut table = Table::new(
            &[
                x,
                "dimer_bonds",
                "cluster_bonds",
                "dimer_density",
                "cluster_density",
            ],
            &["dimer_bonds", "cluster_bonds"],
        );
        let totals: [f64; 2] =
            std::array::from_fn(|c| self.counts.iter().map(|row| row[c]).sum::<f64>());
        let density = |c: usize, count: f64| {
            if totals[c] > 0.0 {
                count / (totals[c] * self.width)
            } else {
                0.0
            }
        };
        for (k, &[dimer, cluster]) in self.counts.iter().enumerate() {
            let centre = self.lo + (k as f64 + 0.5) * self.width;
            table.push_row(&[
                centre,
                dimer,
                cluster,
                density(0, dimer),
                density(1, cluster),
            ]);
        }
        table
    }
}

/// The sums of the bonds of one cluster size and contact class.
#[derive(Debug, Clone, Copy, Default)]
struct BondSums {
    bonds: f64,
    r: f64,
    s: f64,
    energy: f64,
}

/// The patch contacts of the bonds of box 1 over a stage.
pub struct PatchContacts {
    spec: ContactSpec,
    /// The largest cluster size counted on its own.
    max_size: usize,
    /// Per cluster size `2..=max_size`, per [`Contact`]: the bonds.
    sums: Vec<[BondSums; 3]>,
    /// Per cluster size `3..=max_size`: the clusters with 0, 1, 2 and 3
    /// or more chemical bonds.
    chemical: Vec<[f64; 4]>,
    patch_distances: Histogram,
    energies: Histogram,
    /// The extended-XYZ frames of the clusters of 3 or more and how many
    /// to keep.
    snapshots: Vec<String>,
    max_snapshots: usize,
    samples: usize,
    /// Per molecule (a buffer): the chemical bonds of the cluster whose
    /// root it is.
    chemical_of_root: Vec<usize>,
}

impl PatchContacts {
    /// The contacts of `spec` for clusters counted up to `max_size`,
    /// `bins` bins per histogram, keeping the first `max_snapshots`
    /// clusters of 3 or more.
    pub fn new(
        spec: ContactSpec,
        max_size: usize,
        bins: usize,
        max_snapshots: usize,
    ) -> PatchContacts {
        PatchContacts {
            spec,
            max_size,
            sums: vec![[BondSums::default(); 3]; max_size - 1],
            chemical: vec![[0.0; 4]; max_size - 2],
            patch_distances: Histogram::new((0.0, spec.max_patch_distance), bins),
            energies: Histogram::new(spec.energy_range, bins),
            snapshots: Vec::new(),
            max_snapshots,
            samples: 0,
            chemical_of_root: Vec::new(),
        }
    }

    /// Add the bonds of `graph`, just built from `sites`.
    ///
    /// # Panics
    ///
    /// If `sites` are point particles, which have no patches (validation
    /// keeps `PatchContacts` to rigid molecules).
    pub fn sample(&mut self, sites: &impl ClusterSites, graph: &mut BondGraph) {
        self.chemical_of_root.clear();
        self.chemical_of_root.resize(sites.molecules(), 0);
        for k in 0..graph.bonds() {
            let (i, j, r) = graph.bond_list()[k];
            let pair = sites
                .patch_pair(i, j)
                .expect("validation: patch contacts need rigid molecules");
            let size = graph.cluster_size(i);
            let contact = self.spec.classify(&pair);
            let sums = &mut self.sums[size.min(self.max_size) - 2][contact.index()];
            sums.bonds += 1.0;
            sums.r += r;
            sums.s += pair.s;
            sums.energy += pair.energy;
            let dimer = size == 2;
            self.patch_distances.add(pair.s, dimer);
            self.energies.add(pair.energy, dimer);
            if contact == Contact::Chemical {
                self.chemical_of_root[graph.cluster_of(i)] += 1;
            }
        }
        for i in 0..sites.molecules() {
            let size = graph.cluster_size(i);
            if size >= 3 && graph.cluster_of(i) == i {
                let chemical = self.chemical_of_root[i].min(3);
                self.chemical[size.min(self.max_size) - 3][chemical] += 1.0;
            }
        }
        if self.snapshots.len() < self.max_snapshots {
            self.add_snapshots(sites, graph);
        }
        self.samples += 1;
    }

    /// Keep the clusters of 3 or more molecules of this sample as
    /// frames, while fewer than `max_snapshots` are kept.
    fn add_snapshots(&mut self, sites: &impl ClusterSites, graph: &mut BondGraph) {
        let n = sites.molecules();
        for root in 0..n {
            if self.snapshots.len() == self.max_snapshots {
                return;
            }
            if graph.cluster_of(root) != root || graph.cluster_size(root) < 3 {
                continue;
            }
            let members: Vec<usize> = (0..n).filter(|&i| graph.cluster_of(i) == root).collect();
            let bonds: Vec<(usize, usize, f64)> = graph
                .bond_list()
                .iter()
                .copied()
                .filter(|&(i, _, _)| members.contains(&i))
                .collect();
            let frame = self.frame(sites, &members, &bonds);
            self.snapshots.push(frame);
        }
    }

    /// The extended-XYZ frame of the cluster of `members` (molecule
    /// indices) with its `bonds`: per molecule its core (`N`) and patch
    /// (`X`), placed around the core of the first; the comment holds the
    /// sample and per bond the two members, `R`, `s`, the pair energy
    /// and the contact class.
    fn frame(
        &self,
        sites: &impl ClusterSites,
        members: &[usize],
        bonds: &[(usize, usize, f64)],
    ) -> String {
        let mut frame = format!("{}\n", 2 * members.len());
        let position = |i| members.iter().position(|&m| m == i).unwrap_or(usize::MAX);
        let described: Vec<String> = bonds
            .iter()
            .map(|&(i, j, r)| {
                let pair = sites.patch_pair(i, j).expect("rigid molecules");
                let contact = self.spec.classify(&pair);
                format!(
                    "{}-{}:R={r:.4},s={:.4},U_K={:.1},{}",
                    position(i),
                    position(j),
                    pair.s,
                    pair.energy,
                    contact.name()
                )
            })
            .collect();
        let _ = writeln!(
            frame,
            "Properties=species:S:1:pos:R:3 sample={} molecules=\"{}\" bonds=\"{}\"",
            self.samples,
            members
                .iter()
                .map(ToString::to_string)
                .collect::<Vec<_>>()
                .join(","),
            described.join(" ")
        );
        for &i in members {
            let [core, patch] = sites.sites_near(i, members[0]).expect("rigid molecules");
            for (name, x) in [("N", core), ("X", patch)] {
                let _ = writeln!(frame, "{name} {:.6} {:.6} {:.6}", x[0], x[1], x[2]);
            }
        }
        frame
    }

    /// The frames kept: the first clusters of 3 or more molecules.
    pub fn snapshots(&self) -> &[String] {
        &self.snapshots
    }

    /// One labelled row (the contact class) per cluster size and class:
    /// `cluster_size` (the last one also counts the larger clusters),
    /// `bonds` (over the stage), `bonds_per_sample`, `mean_r_A`,
    /// `mean_s_A` and `mean_energy_K` (NaN without a bond).
    pub fn contacts_table(&self) -> Table {
        let mut table = Table::new(
            &[
                "cluster_size",
                "bonds",
                "bonds_per_sample",
                "mean_r_A",
                "mean_s_A",
                "mean_energy_K",
            ],
            &["cluster_size", "bonds"],
        )
        .labelled("contact");
        let samples = self.samples.max(1) as f64;
        for (k, classes) in self.sums.iter().enumerate() {
            for contact in Contact::ALL {
                let sums = classes[contact.index()];
                let mean = |x: f64| {
                    if sums.bonds > 0.0 {
                        x / sums.bonds
                    } else {
                        f64::NAN
                    }
                };
                table.push_labelled_row(
                    contact.name(),
                    &[
                        (k + 2) as f64,
                        sums.bonds,
                        sums.bonds / samples,
                        mean(sums.r),
                        mean(sums.s),
                        mean(sums.energy),
                    ],
                );
            }
        }
        table
    }

    /// One row per cluster size from 3 on: `cluster_size`, `clusters`
    /// (over the stage) and those with 0, 1, 2 and 3 or more chemical
    /// bonds.
    pub fn chemical_table(&self) -> Table {
        let names = [
            "cluster_size",
            "clusters",
            "chemical_bonds_0",
            "chemical_bonds_1",
            "chemical_bonds_2",
            "chemical_bonds_3_or_more",
        ];
        let mut table = Table::new(&names, &names);
        for (k, counts) in self.chemical.iter().enumerate() {
            let mut row = vec![(k + 3) as f64, counts.iter().sum()];
            row.extend_from_slice(counts);
            table.push_row(&row);
        }
        table
    }

    /// Every table: `cluster_contacts`, `cluster_chemical_bonds`,
    /// `cluster_patch_distances` and `cluster_bond_energies`.
    pub fn tables(&self) -> Vec<(&'static str, Table)> {
        vec![
            ("cluster_contacts", self.contacts_table()),
            ("cluster_chemical_bonds", self.chemical_table()),
            ("cluster_patch_distances", self.patch_distances.table("s_A")),
            ("cluster_bond_energies", self.energies.table("energy_K")),
        ]
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::md::molecule_testing::{no2, no2_fluid};
    use crate::md::{AnchorForces, MoleculeStore};
    use crate::potentials::KickAnchored;
    use crate::sampling::clusters::sites::MoleculeCores;
    use crate::sampling::clusters::states::Cutoffs;
    use crate::system::norm2;

    /// The edge of the test box in Angstrom.
    const BOX: f64 = 32.0;

    /// A bond cut-off near the NO2 R_c (0.70 sigma here; the model R_c is 0.86 sigma).
    const RC: f64 = 2.6089;

    /// The contacts of `store` sampled once with the bond cut-off
    /// `cutoff`, keeping up to 5 snapshots.
    fn sampled(store: &mut MoleculeStore, cutoff: f64) -> PatchContacts {
        let mut forces = AnchorForces::new(KickAnchored::no2_baseline(), 2.0);
        store.compute_site_forces(&mut forces.force_field());
        let spec = ContactSpec::of(forces.kernel(), cutoff);
        let mut contacts = PatchContacts::new(spec, 4, 50, 5);
        let mut sites = MoleculeCores::new(store, &forces);
        let mut graph = BondGraph::new(
            Cutoffs {
                bond: cutoff,
                dimer: cutoff,
                monomer: cutoff,
            },
            false,
        );
        graph.build(&mut sites, None);
        contacts.sample(&sites, &mut graph);
        contacts
    }

    /// The row of `table` labelled `label` with the `cluster_size` `size`.
    fn row(table: &Table, label: &str, size: usize) -> Vec<f64> {
        let (_, labels) = table.labels.as_ref().expect("labelled");
        let k = (0..table.rows())
            .find(|&k| labels[k] == label && table.columns[0][k] == size as f64)
            .unwrap_or_else(|| panic!("no row {label} {size}"));
        table.columns.iter().map(|c| c[k]).collect()
    }

    fn norm(v: [f64; 3]) -> f64 {
        norm2(v).sqrt()
    }

    #[test]
    fn the_classes_follow_the_switches_of_the_potential() {
        let spec = ContactSpec::of(&KickAnchored::no2_baseline().into(), RC);
        let (z_hi, reach) = (spec.depth_switch_end, spec.patch_reach);
        assert_eq!(spec.contact(0.0), Contact::Chemical);
        assert_eq!(spec.contact(z_hi.next_down()), Contact::Chemical);
        assert_eq!(spec.contact(z_hi), Contact::Outer);
        assert_eq!(spec.contact(reach), Contact::Apart);
        let top = RC + 2.0 * KickAnchored::no2_baseline().anchor_offset();
        assert!((spec.max_patch_distance - top).abs() < 1e-12);
    }

    #[test]
    fn a_third_molecule_without_patch_contact_is_a_false_positive_trimer() {
        let a = no2().rod_length;
        let d = KickAnchored::no2_baseline().anchor_offset();
        let r = 2.41;
        let mut store = MoleculeStore::new([BOX; 3], vec![no2()]);
        // A chemical dimer, the anchors facing along x at the bond
        // minimum `R = r_b` (U = U_axis(R) = -delta).
        store.push([5.0, 5.0, 5.0], [a, 0.0, 0.0], 0);
        store.push([5.0 + r, 5.0, 5.0], [-a, 0.0, 0.0], 0);
        // A third molecule within the cut-off of both centres, its anchor
        // turned away: a radial trimer of one chemical bond and two
        // outer contacts (the anchors beyond `R_c - 2d`, but
        // within the reach `s_c` of the bond correction).
        store.push([5.0 + r / 2.0, 7.3, 5.0], [0.0, a, 0.0], 0);
        // A chemical dimer across the x face.
        store.push([31.0, 20.0, 20.0], [a, 0.0, 0.0], 0);
        store.push([31.0 + r - BOX, 20.0, 20.0], [-a, 0.0, 0.0], 0);
        // A monomer.
        store.push([20.0, 5.0, 25.0], [0.0, 0.0, a], 0);
        let contacts = sampled(&mut store, RC);
        let table = contacts.contacts_table();
        assert_eq!(table.rows(), 9, "3 sizes, 3 classes");
        let dimer = row(&table, "chemical", 2);
        assert_eq!(dimer[1], 1.0);
        assert!((dimer[3] - r).abs() < 1e-6, "{dimer:?}");
        assert!((dimer[4] - (r - 2.0 * d)).abs() < 1e-6, "{dimer:?}");
        assert!(dimer[5] < -6000.0, "a bond about delta deep: {dimer:?}");
        assert_eq!(row(&table, "chemical", 3)[1], 1.0);
        let outer = row(&table, "outer", 3);
        assert_eq!(outer[1], 2.0);
        assert!(outer[5] > 0.0, "centres pressed together: {outer:?}");
        assert_eq!(row(&table, "apart", 3)[1], 0.0);
        assert!(row(&table, "apart", 3)[3].is_nan());
        let chemical = contacts.chemical_table();
        assert_eq!(chemical.columns[0], [3.0, 4.0]);
        assert_eq!(chemical.columns[1], [1.0, 0.0]);
        assert_eq!(chemical.columns[3], [1.0, 0.0], "one chemical bond");
        // Both histograms hold every bond: the bond of the dimer and the 3
        // of the trimer.
        for (name, histogram) in contacts.tables().into_iter().skip(2) {
            let sum = |c: usize| histogram.columns[c].iter().sum::<f64>();
            assert_eq!((sum(1), sum(2)), (1.0, 3.0), "{name}");
        }
        // One snapshot: the trimer, its 6 sites around the first core.
        let frames = contacts.snapshots();
        assert_eq!(frames.len(), 1);
        let lines: Vec<&str> = frames[0].lines().collect();
        assert_eq!((lines[0], lines.len()), ("6", 8));
        assert!(lines[1].contains("molecules=\"0,1,2\""), "{}", lines[1]);
        assert_eq!(lines[1].matches("chemical").count(), 1, "{}", lines[1]);
        assert_eq!(lines[1].matches("outer").count(), 2, "{}", lines[1]);
        assert!(lines[4].starts_with("N 7.410000 5.000000"), "{}", lines[4]);
    }

    #[test]
    fn the_contacts_of_a_fluid_match_a_search_over_all_pairs() {
        // A dense fluid and the cut-off of its first shell: clusters of
        // every size.
        let cutoff = 4.2;
        let (mut store, mut forces) = no2_fluid(256, 0.4, 300.0, 5);
        for _ in 0..20 {
            store.rattle_step(0.5, &mut forces.force_field());
        }
        let contacts = sampled(&mut store, cutoff);
        let kernel = KickAnchored::no2_baseline();
        let spec = ContactSpec::of(&kernel.into(), cutoff);
        // The clusters by relabelling until no bond joins two labels.
        let n = store.len();
        let r_of = |i: usize, j: usize| store.core_displacement(j, i);
        let bonded = |i: usize, j: usize| norm(r_of(i, j)) < cutoff;
        let mut label: Vec<usize> = (0..n).collect();
        let mut changed = true;
        while changed {
            changed = false;
            for i in 0..n {
                for j in 0..n {
                    if i != j && bonded(i, j) && label[j] < label[i] {
                        label[i] = label[j];
                        changed = true;
                    }
                }
            }
        }
        let size = |i: usize| label.iter().filter(|&&l| l == label[i]).count();
        // Per size class and contact: the bonds and their summed energy.
        let mut want = [[(0.0, 0.0); 3]; 3];
        for i in 0..n {
            for j in i + 1..n {
                if !bonded(i, j) {
                    continue;
                }
                let r = r_of(i, j);
                let s = kernel.anchor_displacement(r, store.orientation(i), store.orientation(j));
                let cell = &mut want[size(i).min(4) - 2][spec.contact(norm(s)).index()];
                cell.0 += 1.0;
                cell.1 += kernel.energy_sites(r, s);
            }
        }
        assert!(want[2].iter().any(|c| c.0 > 0.0), "{want:?}");
        let table = contacts.contacts_table();
        for (k, classes) in want.iter().enumerate() {
            for contact in Contact::ALL {
                let got = row(&table, contact.name(), k + 2);
                let (bonds, energy) = classes[contact.index()];
                assert_eq!(got[1], bonds, "size {} {}", k + 2, contact.name());
                if bonds > 0.0 {
                    let mean = energy / bonds;
                    assert!((got[5] - mean).abs() < 1e-9 * mean.abs().max(1.0));
                }
            }
        }
    }
}
