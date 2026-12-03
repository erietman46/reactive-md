//! The monomers and dimers of a configuration by the two criteria of
//! [`Criterion`] (`cluster-sampling.md`): every molecule gets a label,
//! its partner when it is in a dimer, else [`MONOMER`] or [`NEITHER`].

use crate::system::{Fixed, System};

/// The label of a monomer (a dimer's label is its partner).
pub const MONOMER: u32 = u32::MAX;
/// The label of a molecule in neither state.
pub const NEITHER: u32 = u32::MAX - 1;

/// How a molecule is classified as a monomer or a dimer.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Criterion {
    /// The bond cut-off (`BondCutoff`): a dimer is a cluster of two, a
    /// monomer a cluster of one, the rest (larger clusters) neither.
    Hard,
    /// Stable dimers (`DimerCutoff`) and stable monomers
    /// (`MonomerCutoff`), the window between them unassigned.
    StableStates,
}

impl Criterion {
    /// Both criteria, in the order of the labels of a `Clusters`
    /// [`Snapshot`].
    pub const ALL: [Criterion; 2] = [Criterion::Hard, Criterion::StableStates];

    /// The index of the criterion in [`Criterion::ALL`].
    pub fn index(self) -> usize {
        match self {
            Criterion::Hard => 0,
            Criterion::StableStates => 1,
        }
    }

    /// The prefix of the criterion's table columns.
    pub fn prefix(self) -> &'static str {
        match self {
            Criterion::Hard => "hard",
            Criterion::StableStates => "stable",
        }
    }
}

/// The distances of the classification in Angstrom.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Cutoffs {
    /// Hard: a pair closer than this is bonded.
    pub bond: f64,
    /// StableStates: a bond shorter than this is a stable dimer.
    pub dimer: f64,
    /// StableStates: no neighbor within this is a stable monomer.
    pub monomer: f64,
}

/// The neighbors of one molecule within a cut-off: how many, and the
/// last one found (the only one when there is one).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Within {
    pub count: u32,
    pub last: u32,
}

impl Within {
    /// Count the neighbor `j`.
    pub fn add(&mut self, j: usize) {
        self.count += 1;
        self.last = j as u32;
    }
}

/// The label of molecule `i` from the neighbors `within` a cut-off of
/// every molecule: no neighbor is a monomer; exactly one neighbor, which
/// has only `i`, is a dimer when the pair is `close`; anything else is
/// neither.
pub fn pair_label(within: &[Within], i: usize, close: bool) -> u32 {
    match within[i] {
        Within { count: 0, .. } => MONOMER,
        Within { count: 1, last } if close && within[last as usize].count == 1 => last,
        _ => NEITHER,
    }
}

/// The monomers, dimers and molecules in neither state of `labels`.
pub fn counts(labels: &[u32]) -> [f64; 3] {
    let mut counts = [0.0; 3];
    for &label in labels {
        match label {
            MONOMER => counts[0] += 1.0,
            NEITHER => counts[2] += 1.0,
            _ => counts[1] += 0.5,
        }
    }
    counts
}

/// The classification of box 1 at one sample: a time origin of the
/// correlator, or the sample it is correlated with.
#[derive(Debug, Default)]
pub struct Snapshot {
    /// The sample (counted from 0 in the stage).
    pub sample: usize,
    /// Per criterion the label of every molecule.
    pub labels: Vec<Vec<u32>>,
    /// The lattice points and image counts of the molecules (empty when
    /// no displacement is sampled).
    pub lattice: Vec<([Fixed; 3], [isize; 3])>,
}

impl Snapshot {
    /// Set the lattice points and image counts to those of `sys`,
    /// reusing the buffer.
    pub fn record_lattice(&mut self, sys: &System) {
        self.lattice.clear();
        self.lattice
            .extend(sys.particles.iter().map(|p| (p.fixed(), p.image())));
    }
}

// By hand rather than derived: the derived `clone_from` allocates anew,
// this one reuses the buffers of the stored origin it overwrites.
impl Clone for Snapshot {
    fn clone(&self) -> Snapshot {
        Snapshot {
            sample: self.sample,
            labels: self.labels.clone(),
            lattice: self.lattice.clone(),
        }
    }

    fn clone_from(&mut self, source: &Snapshot) {
        self.sample = source.sample;
        self.labels.clone_from(&source.labels);
        self.lattice.clone_from(&source.lattice);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The neighbors of every molecule from its neighbor list.
    fn within(lists: &[&[usize]]) -> Vec<Within> {
        lists
            .iter()
            .map(|list| {
                let mut w = Within::default();
                for &j in *list {
                    w.add(j);
                }
                w
            })
            .collect()
    }

    #[test]
    fn a_dimer_is_a_mutual_single_neighbor() {
        // 0-1 a pair, 2 alone, 3-4-5 a chain.
        let w = within(&[&[1], &[0], &[], &[4], &[3, 5], &[4]]);
        let labels: Vec<u32> = (0..6).map(|i| pair_label(&w, i, true)).collect();
        assert_eq!(labels, [1, 0, MONOMER, NEITHER, NEITHER, NEITHER]);
        assert_eq!(pair_label(&w, 0, false), NEITHER, "a pair not close");
        assert_eq!(counts(&labels), [1.0, 1.0, 3.0]);
    }
}
