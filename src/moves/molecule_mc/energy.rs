//! The potential energies of the molecules: one molecule with all the
//! others (the energy change of a one-molecule move) and the box. The
//! PatchyLJ kernel [`PatchyLj::energy`](crate::potentials::PatchyLj::energy)
//! takes the centre displacement `r = c_j - c_i` (minimum image) and the
//! patch directions `n_i`, `n_j`.

use super::MoleculeMc;
use crate::md::MoleculeStore;
use crate::system::{Fixed, fixed_displacement};

impl MoleculeMc {
    /// The energy in Kelvin of the pair of the monomers with the centres
    /// `core_i`, `core_j` and the patch directions `n_i`, `n_j`.
    #[inline]
    fn pair_energy(
        &self,
        (core_i, n_i): ([Fixed; 3], [f64; 3]),
        (core_j, n_j): ([Fixed; 3], [f64; 3]),
        spacing: [f64; 3],
    ) -> f64 {
        let r = fixed_displacement(core_j, core_i, spacing);
        self.kernel.energy(r, n_i, n_j)
    }

    /// The energy in Kelvin of monomer `i` with all the others were its
    /// centre at `core` and its patch direction `orientation` (the
    /// others where they are).
    pub(super) fn energy_at(
        &self,
        store: &MoleculeStore,
        i: usize,
        core: [Fixed; 3],
        orientation: [f64; 3],
    ) -> f64 {
        let (cores, orientations, spacing) = (store.cores(), store.orientations(), store.spacing());
        let mut energy = 0.0;
        self.for_each_candidate(store, core, |j| {
            if j != i {
                energy +=
                    self.pair_energy((core, orientation), (cores[j], orientations[j]), spacing);
            }
        });
        energy
    }

    /// The energy in Kelvin of monomer `i` with all the others.
    pub fn molecule_energy(&self, store: &MoleculeStore, i: usize) -> f64 {
        self.energy_at(store, i, store.cores()[i], store.orientation(i))
    }

    /// The potential energy in Kelvin of the box: every pair once.
    pub fn total_energy(&self, store: &MoleculeStore) -> f64 {
        let (cores, orientations, spacing) = (store.cores(), store.orientations(), store.spacing());
        (0..store.len())
            .map(|i| {
                (i + 1..store.len())
                    .map(|j| {
                        self.pair_energy(
                            (cores[i], orientations[i]),
                            (cores[j], orientations[j]),
                            spacing,
                        )
                    })
                    .sum::<f64>()
            })
            .sum()
    }
}

#[cfg(test)]
mod tests {
    use super::super::tests::{monomer_mc, random_store};

    #[test]
    fn the_molecule_energies_sum_to_twice_the_total() {
        // A dense random fluid: many pairs in the patch region and in the
        // Lennard-Jones tail, and some deep overlaps.
        let store = random_store(64, 15.0, 3);
        let mc = monomer_mc(&store, 300.0);
        let total = mc.total_energy(&store);
        let sum: f64 = (0..store.len())
            .map(|i| mc.molecule_energy(&store, i))
            .sum();
        assert!(total.abs() > 1.0, "the test needs interactions: {total}");
        assert!(
            (sum - 2.0 * total).abs() <= 1e-10 * sum.abs(),
            "{sum} vs {total}"
        );
        assert_eq!(mc.energy(), total);
    }

    #[test]
    fn a_pair_energy_is_the_kernel_of_its_centres_and_orientations() {
        let store = random_store(2, 15.0, 5);
        let mc = monomer_mc(&store, 300.0);
        let r = store.core_displacement(1, 0);
        let (e0, e1) = (store.orientation(0), store.orientation(1));
        let want = mc.kernel().energy(r, e0, e1);
        assert!((mc.total_energy(&store) - want).abs() <= 1e-12 * want.abs().max(1.0));
        assert_eq!(mc.molecule_energy(&store, 0), mc.molecule_energy(&store, 1));
    }
}
