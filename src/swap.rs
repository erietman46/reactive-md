//! Port of `FORTRAN/Source/swap_add.f`, `swap_rem.f` and `swap_gibbs.f`:
//! particle swap moves for the grand-canonical (muVT) and Gibbs ensembles.
//!
//! muVT disabled: the grand-canonical moves (`swap_add`, `swap_rem`) are
//! commented out below; only the Gibbs swap is active.
//!
//! The probes run through the Verlet machinery of `crate::verlet`: the
//! removal and Gibbs-deletion probes are existing particles (gathered over
//! their neighbor list), the insertion probes test arbitrary positions
//! (the cell grid). Every accepted insertion or removal reorders the
//! packed particle array, so the lists of the affected systems are
//! invalidated and rebuilt on the next probe.

use crate::accept::accept;
// muVT disabled: selectint was only used by the muVT moves.
// use crate::selectint::selectint;
use crate::system::Ensemble;

impl Ensemble {
    // muVT disabled: the species choice of the muVT insertion (only swap_add used it).
    // /// The species of a trial: 0 for a single-component system (no
    // /// random number drawn, preserving the FORTRAN stream), a random
    // /// species for a mixture.
    // fn select_species(&mut self) -> usize {
    //     if self.components.len() == 1 {
    //         return 0;
    //     }
    //     selectint(&mut self.rng, self.components.len())
    // }

    /// Ensure a fresh neighbor list of system `isys` for a swap probe.
    fn ensure_list(&mut self, isys: usize) {
        self.systems[isys].ensure_neighbor_list(self.max_displacement);
    }

    // muVT disabled: the grand-canonical insertion and removal moves (FORTRAN swap_add.f / swap_rem.f).
    // /// Add a particle in the grand-canonical ensemble
    // /// (FORTRAN `Subroutine Swap_Add(Av1,Av2,Press)`). `fugacity[s]` is
    // /// the fugacity of species `s` in the internal unit
    // /// `Kelvin / Angstrom^3` (convert a Pascal pressure with
    // /// [`crate::units::pressure_pa_to_kelvin_per_a3`]).
    // pub fn swap_add(&mut self, av: &mut [f64; 2], fugacity: &[f64]) {
    //     let species = self.select_species();

    //     let bl = self.systems[0].box_.length();
    //     let position = [
    //         self.random() * bl,
    //         self.random() * bl,
    //         self.random() * bl,
    //     ];

    //     // The probe is the particle to be inserted, of species `species`,
    //     // at an arbitrary position: served by the cell grid.
    //     self.ensure_list(0);
    //     let (virnew, unew) = self.systems[0].epart_cells(position, species);

    //     // FORTRAN: Dexp(-Beta*Unew)*Beta*Press*(Box(1)**3)/Dble(1+Npart)
    //     // In a mixture the fugacity and the particle count are those of
    //     // the inserted species.
    //     let factor = (-self.beta * unew).exp()
    //         * self.beta
    //         * fugacity[species]
    //         * self.systems[0].box_.volume()
    //         / (self.systems[0].npart_of_species(species) + 1) as f64;
    //     let laccept = accept(&mut self.rng, factor);

    //     av[1] += 1.0;

    //     // Accept or reject.
    //     if laccept {
    //         av[0] += 1.0;

    //         let particle = self.components[species].make_particle(position, species);
    //         let sys = &mut self.systems[0];

    //         sys.etotal += unew;
    //         sys.vtotal += virnew;

    //         sys.add_particle(particle);
    //     }
    // }

    // /// Remove a particle in the grand-canonical ensemble
    // /// (FORTRAN `Subroutine Swap_Rem(Av1,Av2,Press)`). `fugacity[s]` is
    // /// the fugacity of species `s` in the internal unit `Kelvin /
    // /// Angstrom^3`. The removed particle is drawn from all particles, so
    // /// in a mixture its species is found afterwards.
    // pub fn swap_rem(&mut self, av: &mut [f64; 2], fugacity: &[f64]) {
    //     let npart = self.systems[0].npart();
    //     if npart == 0 {
    //         return;
    //     }

    //     let ipart = selectint(&mut self.rng, npart);

    //     let position = self.systems[0].particles[ipart].position;

    //     av[1] += 1.0;

    //     // The probe is the removed particle, of its own species:
    //     // gathered over its Verlet-list neighbors.
    //     let species = self.systems[0].particles[ipart].species;
    //     self.ensure_list(0);
    //     let (virold, uold) = self.systems[0].epart_list(ipart, position, species);

    //     // FORTRAN: Dble(Npart)/((Box(1)**3)*Press*Beta*Dexp(-Beta*Uold))
    //     let factor = self.systems[0].npart_of_species(species) as f64
    //         / (self.systems[0].box_.volume()
    //             * fugacity[species]
    //             * self.beta
    //             * (-self.beta * uold).exp());
    //     let laccept = accept(&mut self.rng, factor);

    //     // Accept or reject.
    //     if laccept {
    //         av[0] += 1.0;

    //         let sys = &mut self.systems[0];
    //         sys.etotal -= uold;
    //         sys.vtotal -= virold;

    //         // Move the last particle into the removed slot.
    //         sys.remove_particle(ipart);
    //     }
    // }

    /// Particle swap in the Gibbs ensemble
    /// (FORTRAN `Subroutine Swap_Gibbs(Av1,Av2)`).
    pub fn swap_gibbs(&mut self, av: &mut [f64; 2]) {
        // Select at random which box to add to / remove from.
        let (iadd, idel) = if self.random() < 0.5 { (0, 1) } else { (1, 0) };

        if self.systems[idel].npart() == 0 {
            return;
        }

        // Select a particle at random from box `idel`.
        // FORTRAN: 1    Continue ... If(Ibox(Ipart).Ne.Idel) Goto 1
        let ipart = loop {
            let (isys, local) = self.select_particle();
            if isys == idel {
                break local;
            }
        };

        let position = self.systems[idel].particles[ipart].position;

        // The probe is the swapped particle, of its own species, which it
        // keeps in the receiving box: the deletion probe is gathered over
        // its Verlet-list neighbors in the donor box, the insertion probe
        // tests an arbitrary position of the receiving box (cell grid).
        let species = self.systems[idel].particles[ipart].species;
        self.ensure_list(idel);
        self.ensure_list(iadd);
        let (virdel, upotdel) = self.systems[idel].epart_list(ipart, position, species);

        let bl = self.systems[iadd].box_.length();
        let new_position = [
            self.random() * bl,
            self.random() * bl,
            self.random() * bl,
        ];

        let (viradd, upotadd) = self.systems[iadd].epart_cells(new_position, species);

        // FORTRAN acceptance factor; in a mixture the particle counts are
        // those of the swapped species.
        let factor = (self.systems[idel].npart_of_species(species) as f64
            * self.systems[iadd].box_.volume()
            / (self.systems[idel].box_.volume()
                * (self.systems[iadd].npart_of_species(species) + 1) as f64))
            * (-self.beta * (upotadd - upotdel)).exp();
        let laccept = accept(&mut self.rng, factor);

        av[1] += 1.0;

        // Accept or reject.
        if laccept {
            av[0] += 1.0;

            // Move the particle from box `idel` to box `iadd`; it keeps
            // its name and mass.
            let mut particle = self.systems[idel].remove_particle(ipart);
            particle.position = new_position;
            self.systems[iadd].add_particle(particle);

            self.systems[iadd].etotal += upotadd;
            self.systems[idel].etotal -= upotdel;

            self.systems[iadd].vtotal += viradd;
            self.systems[idel].vtotal -= virdel;
        }
    }
}

#[cfg(test)]
mod tests {
    // muVT disabled: test_ensemble and ForceField were only used by the muVT tests.
    // use crate::system::testing::{test_ensemble, test_gibbs_ensemble, test_mixture_ensemble};
    // use crate::forcefields::ForceField;
    use crate::system::testing::{test_gibbs_ensemble, test_mixture_ensemble};
    use crate::system::Ensemble;

    fn refresh(ens: &mut Ensemble) {
        for sys in &mut ens.systems {
            let (v, e) = sys.etot();
            sys.vtotal = v;
            sys.etotal = e;
        }
    }

    // muVT disabled: test of the muVT moves.
    // #[test]
    // fn swap_add_grows_the_system_and_keeps_bookkeeping() {
    //     let mut s = test_ensemble(0, 8.0, 2.0, 1);
    //     refresh(&mut s);
    //     let mut av = [0.0; 2];
    //     for _ in 0..200 {
    //         s.swap_add(&mut av, &[10.0]);
    //     }
    //     assert_eq!(av[1], 200.0);
    //     assert!(av[0] > 0.0, "with high fugacity particles must be added");
    //     assert_eq!(s.systems[0].npart(), s.npart());
    //     assert!(s.npart() > 0);
    //     for p in &s.systems[0].particles {
    //         assert_eq!(p.name, "LJ");
    //         assert_eq!(p.force_field, ForceField::default());
    //         for c in p.position {
    //             assert!((0.0..=8.0).contains(&c));
    //         }
    //     }
    //     let (v, e) = s.systems[0].etot();
    //     assert!((e - s.systems[0].etotal).abs() < 1e-8 * (1.0 + e.abs()));
    //     assert!((v - s.systems[0].vtotal).abs() < 1e-8 * (1.0 + v.abs()));
    // }

    // muVT disabled: test of the muVT moves.
    // #[test]
    // fn swap_add_grows_beyond_the_old_fortran_maxpart() {
    //     // The particle array is heap-dynamic: there is no fixed limit
    //     // anymore (the FORTRAN code had Maxpart = 512).
    //     let mut s = test_ensemble(600, 40.0, 2.0, 1);
    //     let mut av = [0.0; 2];
    //     s.swap_add(&mut av, &[1.0]);
    //     assert!(s.npart() > 600, "the 601st particle must be insertable");
    //     assert!(s.systems[0].npart() > 600);
    // }

    // muVT disabled: test of the muVT moves.
    // #[test]
    // fn swap_rem_on_empty_system_is_a_no_op() {
    //     let mut s = test_ensemble(0, 8.0, 2.0, 1);
    //     let mut av = [0.0; 2];
    //     s.swap_rem(&mut av, &[10.0]);
    //     assert_eq!(av, [0.0, 0.0]);
    //     assert_eq!(s.npart(), 0);
    // }

    // muVT disabled: test of the muVT moves.
    // #[test]
    // fn swap_rem_shrinks_the_system_and_keeps_bookkeeping() {
    //     let mut s = test_ensemble(6, 8.0, 2.0, 7);
    //     refresh(&mut s);
    //     let mut av = [0.0; 2];
    //     let npart0 = s.npart();
    //     for _ in 0..200 {
    //         s.swap_rem(&mut av, &[10.0]);
    //     }
    //     assert_eq!(av[1], 200.0);
    //     assert!(av[0] > 0.0, "with high fugacity particles must be removed");
    //     assert_eq!(s.npart() + 0, npart0 - (av[0] as usize));
    //     assert_eq!(s.systems[0].npart(), s.npart());
    //     let (v, e) = s.systems[0].etot();
    //     assert!((e - s.systems[0].etotal).abs() < 1e-8 * (1.0 + e.abs()));
    //     assert!((v - s.systems[0].vtotal).abs() < 1e-8 * (1.0 + v.abs()));
    // }

    // muVT disabled: test of the muVT moves.
    // #[test]
    // fn muvt_insertion_removal_cycle_is_consistent() {
    //     let mut s = test_ensemble(20, 8.0, 0.7, 42);
    //     refresh(&mut s);
    //     let mut av = [0.0; 2];
    //     for _ in 0..500 {
    //         if s.npart() % 2 == 0 {
    //             s.swap_add(&mut av, &[1.0]);
    //         } else {
    //             s.swap_rem(&mut av, &[1.0]);
    //         }
    //     }
    //     assert_eq!(av[1], 500.0);
    //     assert_eq!(s.systems[0].npart(), s.npart());
    //     let (v, e) = s.systems[0].etot();
    //     assert!((e - s.systems[0].etotal).abs() < 1e-8 * (1.0 + e.abs()));
    //     assert!((v - s.systems[0].vtotal).abs() < 1e-8 * (1.0 + v.abs()));
    // }

    #[test]
    fn swap_gibbs_conserves_particles_and_stays_consistent() {
        let mut s = test_gibbs_ensemble(4, 4, 8.0, 0.7, 11);
        refresh(&mut s);
        let mut av = [0.0; 2];
        for _ in 0..500 {
            s.swap_gibbs(&mut av);
        }
        // A swap attempt with an empty donor box returns without counting.
        assert!(av[1] <= 500.0);
        assert!(av[0] > 0.0, "some swaps must be accepted");
        assert_eq!(s.npart(), 8);
        for sys in &s.systems {
            let (v, e) = sys.etot();
            assert!((e - sys.etotal).abs() < 1e-8 * (1.0 + e.abs()), "box {}", sys.id);
            assert!((v - sys.vtotal).abs() < 1e-8 * (1.0 + v.abs()), "box {}", sys.id);
        }
    }

    #[test]
    fn swap_gibbs_moves_the_particle_with_its_properties() {
        let mut s = test_gibbs_ensemble(1, 0, 8.0, 0.7, 1);
        refresh(&mut s);
        let mut av = [0.0; 2];
        // The only particle starts in box 0; force a swap towards box 1 by
        // trying until it has moved.
        for _ in 0..1000 {
            s.swap_gibbs(&mut av);
            if s.systems[1].npart() == 1 {
                break;
            }
        }
        assert_eq!(s.npart(), 1);
        let p = &s.systems[0].particles.iter().chain(s.systems[1].particles.iter()).next().unwrap();
        assert_eq!(p.name, "LJ");
        assert_eq!(p.mass, 1.0);
    }

    #[test]
    fn swap_gibbs_on_empty_box_returns() {
        let mut s = test_gibbs_ensemble(8, 0, 8.0, 0.7, 3);
        let mut av = [0.0; 2];
        for _ in 0..10 {
            s.swap_gibbs(&mut av);
        }
        // Attempts only fail when the donor box is empty; with all particles
        // in box 0, at most the draws with Idel = 1 return immediately.
        assert!(av[1] <= 10.0);
    }

    // muVT disabled: test of the muVT moves.
    // #[test]
    // fn muvt_mixture_insertions_carry_their_species() {
    //     // 4 Ar + 4 Xe at 200 K in a dilute box; a high fugacity for both
    //     // species inserts both.
    //     let mut s = test_mixture_ensemble(&[(4, 4)], 20.0, 200.0, 5);
    //     refresh(&mut s);
    //     let mut av = [0.0; 2];
    //     for _ in 0..400 {
    //         s.swap_add(&mut av, &[100.0, 100.0]);
    //     }
    //     assert!(av[0] > 0.0, "insertions must be accepted");
    //     assert!(
    //         s.systems[0].npart_of_species(0) > 4,
    //         "Ar must be inserted"
    //     );
    //     assert!(
    //         s.systems[0].npart_of_species(1) > 4,
    //         "Xe must be inserted"
    //     );
    //     // Every inserted particle carries the name of its species.
    //     for p in &s.systems[0].particles {
    //         assert!(p.name == "Ar" || p.name == "Xe");
    //     }
    //     let (v, e) = s.systems[0].etot();
    //     assert!((e - s.systems[0].etotal).abs() < 1e-8 * (1.0 + e.abs()));
    //     assert!((v - s.systems[0].vtotal).abs() < 1e-8 * (1.0 + v.abs()));
    // }

    // muVT disabled: test of the muVT moves.
    // #[test]
    // fn muvt_mixture_removal_uses_the_species_fugacity() {
    //     // An Ar-only box at 200 K with a huge Ar fugacity: removals of Ar
    //     // (whose acceptance is proportional to 1/f_Ar) must all be
    //     // rejected.
    //     let mut s = test_mixture_ensemble(&[(4, 0)], 8.0, 200.0, 7);
    //     refresh(&mut s);
    //     let mut av = [0.0; 2];
    //     for _ in 0..200 {
    //         s.swap_rem(&mut av, &[1.0e20, 10.0]);
    //     }
    //     assert_eq!(av[1], 200.0);
    //     assert_eq!(av[0], 0.0, "no Ar removal can be accepted at f_Ar = 1e20");
    //     assert_eq!(s.systems[0].npart(), 4);
    // }

    #[test]
    fn gibbs_mixture_swaps_conserve_the_species_counts() {
        let mut s = test_mixture_ensemble(&[(4, 2), (2, 4)], 8.0, 2.0, 11);
        refresh(&mut s);
        let mut av = [0.0; 2];
        for _ in 0..500 {
            s.swap_gibbs(&mut av);
        }
        // Every species is conserved over the two boxes.
        assert_eq!(s.systems[0].npart_of_species(0) + s.systems[1].npart_of_species(0), 6);
        assert_eq!(s.systems[0].npart_of_species(1) + s.systems[1].npart_of_species(1), 6);
        for sys in &s.systems {
            let (v, e) = sys.etot();
            assert!((e - sys.etotal).abs() < 1e-8 * (1.0 + e.abs()), "box {}", sys.id);
            assert!((v - sys.vtotal).abs() < 1e-8 * (1.0 + v.abs()), "box {}", sys.id);
        }
    }
}
