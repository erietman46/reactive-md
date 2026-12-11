//! The potential energies of the molecules: one molecule with all the
//! others (the energy change of a one-molecule move) and the box. The
//! KickAnchored kernel is the energy-only [`KickAnchored::energy_sites`](crate::potentials::KickAnchored::energy_sites)
//! of the centre displacement `r = c_j - c_i` (minimum image) and the
//! anchor displacement `s = r + (d / 2l) (D_j - D_i)` (`D` the rod
//! vectors), so the anchors need no wrap; the PatchyLJ kernel
//! [`PatchyLj::energy`](crate::potentials::PatchyLj::energy) takes `r`
//! and the orientations `e = D / 2l`.

use super::MoleculeMc;
use crate::md::MoleculeStore;
use crate::potentials::RodPotential;
use crate::system::{Fixed, fixed_displacement};

impl MoleculeMc {
    /// The energy in Kelvin of the pair of the molecules with the cores
    /// `core_i`, `core_j` and the bond vectors `bond_i`, `bond_j`.
    #[inline]
    fn pair_energy(
        &self,
        (core_i, bond_i): ([Fixed; 3], [f64; 3]),
        (core_j, bond_j): ([Fixed; 3], [f64; 3]),
        spacing: [f64; 3],
    ) -> f64 {
        let r = fixed_displacement(core_j, core_i, spacing);
        match &self.kernel {
            RodPotential::KickAnchored(k) => {
                let s = std::array::from_fn(|q| r[q] + self.anchor_scale * (bond_j[q] - bond_i[q]));
                k.energy_sites(r, s)
            }
            RodPotential::PatchyLj(k) => {
                let c = self.orientation_scale;
                k.energy(r, bond_i.map(|x| c * x), bond_j.map(|x| c * x))
            }
        }
    }

    /// The energy in Kelvin of molecule `i` with all the others were its
    /// core at `core` and its bond vector `bond` (the others where they
    /// are).
    pub(super) fn energy_at(
        &self,
        store: &MoleculeStore,
        i: usize,
        core: [Fixed; 3],
        bond: [f64; 3],
    ) -> f64 {
        let (cores, bonds, spacing) = (store.cores(), store.bonds(), store.spacing());
        let mut energy = 0.0;
        self.for_each_candidate(store, core, |j| {
            if j != i {
                energy += self.pair_energy((core, bond), (cores[j], bonds[j]), spacing);
            }
        });
        energy
    }

    /// The energy in Kelvin of molecule `i` with all the others.
    pub fn molecule_energy(&self, store: &MoleculeStore, i: usize) -> f64 {
        self.energy_at(store, i, store.cores()[i], store.bonds()[i])
    }

    /// The potential energy in Kelvin of the box: every pair once.
    pub fn total_energy(&self, store: &MoleculeStore) -> f64 {
        let (cores, bonds, spacing) = (store.cores(), store.bonds(), store.spacing());
        (0..store.len())
            .map(|i| {
                (i + 1..store.len())
                    .map(|j| self.pair_energy((cores[i], bonds[i]), (cores[j], bonds[j]), spacing))
                    .sum::<f64>()
            })
            .sum()
    }
}

#[cfg(test)]
mod tests {
    use super::super::tests::{no2_mc, random_store};
    use crate::system::norm2;

    #[test]
    fn the_molecule_energies_sum_to_twice_the_total() {
        // A dense random fluid: many pairs in the patch region and in the
        // Lennard-Jones tail, and some deep overlaps.
        let store = random_store(64, 15.0, 3);
        let mc = no2_mc(&store, 300.0);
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
    fn a_pair_energy_is_the_kernel_of_its_core_and_patch_displacements() {
        let store = random_store(2, 15.0, 5);
        let mc = no2_mc(&store, 300.0);
        let r = store.core_displacement(1, 0);
        let d = mc.kernel().anchor_offset();
        let (e0, e1) = (store.orientation(0), store.orientation(1));
        let s: [f64; 3] = std::array::from_fn(|k| r[k] + d * (e1[k] - e0[k]));
        let want = mc
            .kernel()
            .kick_anchored()
            .unwrap()
            .energy_rs(norm2(r).sqrt(), norm2(s).sqrt());
        assert!((mc.total_energy(&store) - want).abs() <= 1e-12 * want.abs().max(1.0));
        assert_eq!(mc.molecule_energy(&store, 0), mc.molecule_energy(&store, 1));
    }
}
