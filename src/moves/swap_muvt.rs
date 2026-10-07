//! Port of `FORTRAN_SMIT_VLUGT/Source/swap_add.f` and `swap_rem.f`: particle
//! insertion and removal in the grand-canonical (muVT) ensemble. Only
//! compiled with the cargo feature `muvt` (off by default).
//!
//! The insertion probe tests an arbitrary position (the cell grid), the
//! removal probe is an existing particle (gathered over its Verlet list).
//! Every accepted insertion or removal reorders the packed particle
//! array, so the list is invalidated and rebuilt on the next probe.

use crate::moves::accept::accept;
use crate::neighbors::WalkMode;
use crate::random::selectint;
use crate::system::Ensemble;

// Detailed balance of the pair: the insertion picks the species first
// (1/S) and places it uniformly (1/V); the removal picks uniformly over
// ALL N particles of the box (1/N). So the factors carry the box total N
// and the number of species S - not the species count N_s, which would
// need a species-first removal pick. For one species (S = 1, N_s = N)
// both are the FORTRAN factors, bit for bit.

/// Acceptance rule of a muVT insertion of a particle of species `s`
/// (fugacity `fugacity`, in Kelvin / Angstrom^3) into a box of volume
/// `volume` holding `npart` particles in total, `nspecies` species:
/// `exp(-beta U_new) beta f_s V S / (N + 1)`.
#[inline]
pub fn muvt_insertion_factor(
    beta: f64,
    unew: f64,
    fugacity: f64,
    volume: f64,
    npart: usize,
    nspecies: usize,
) -> f64 {
    (-beta * unew).exp() * beta * fugacity * volume * nspecies as f64 / (npart + 1) as f64
}

/// Acceptance rule of a muVT removal of a particle of species `s` from a
/// box holding `npart` particles in total, `nspecies` species:
/// `N / (S V f_s beta exp(-beta U_old))`.
#[inline]
pub fn muvt_removal_factor(
    beta: f64,
    uold: f64,
    fugacity: f64,
    volume: f64,
    npart: usize,
    nspecies: usize,
) -> f64 {
    npart as f64 / (nspecies as f64 * volume * fugacity * beta * (-beta * uold).exp())
}

impl Ensemble {
    /// The species of a trial: 0 for a single-component system (no
    /// random number drawn, preserving the FORTRAN stream), a random
    /// species for a mixture.
    fn select_species(&mut self) -> usize {
        if self.components.len() == 1 {
            return 0;
        }
        selectint(&mut self.rng, self.components.len())
    }

    /// Add a particle in the grand-canonical ensemble
    /// (FORTRAN `Subroutine Swap_Add(Av1,Av2,Press)`). `fugacity[s]` is
    /// the fugacity of species `s` in the internal unit
    /// `Kelvin / Angstrom^3` (convert a Pascal pressure with
    /// [`crate::units::pressure_pa_to_kelvin_per_a3`]).
    pub fn swap_add(&mut self, av: &mut [f64; 2], fugacity: &[f64]) {
        let species = self.select_species();

        let bl = self.systems[0].box_.length();
        let position = [self.random() * bl, self.random() * bl, self.random() * bl];

        // The probe is the particle to be inserted, of species `species`,
        // at an arbitrary position: served by the cell grid.
        self.ensure_list(0);
        let (virnew, unew) = self.systems[0].epart(position, None, species, WalkMode::Auto);

        // The coordination penalty (Kick potentials, 0 otherwise) joins
        // the insertion energy.
        let (dcoord, cn_new) = self.systems[0].coordination_trial_insert(position);
        let unew = unew + dcoord;

        // FORTRAN: Dexp(-Beta*Unew)*Beta*Press*(Box(1)**3)/Dble(1+Npart)
        let factor = muvt_insertion_factor(
            self.beta,
            unew,
            fugacity[species],
            self.systems[0].box_.volume(),
            self.systems[0].npart(),
            self.components.len(),
        );
        let laccept = accept(&mut self.rng, factor);

        av[1] += 1.0;
        self.systems[0].stats.insertion[1] += 1.0;

        // Accept or reject.
        if laccept {
            av[0] += 1.0;
            self.systems[0].stats.insertion[0] += 1.0;

            let mut particle = self.components[species].make_particle(position, species);
            particle.cn_old = cn_new;
            particle.cn_new = cn_new;
            let sys = &mut self.systems[0];

            sys.etotal += unew;
            sys.vtotal += virnew;

            sys.coordination_commit();
            sys.add_particle(particle);
        } else {
            self.systems[0].coordination_restore();
        }
    }

    /// Remove a particle in the grand-canonical ensemble
    /// (FORTRAN `Subroutine Swap_Rem(Av1,Av2,Press)`). `fugacity[s]` is
    /// the fugacity of species `s` in the internal unit `Kelvin /
    /// Angstrom^3`. The removed particle is drawn from all particles, so
    /// in a mixture its species is found afterwards.
    pub fn swap_rem(&mut self, av: &mut [f64; 2], fugacity: &[f64]) {
        let npart = self.systems[0].npart();
        if npart == 0 {
            return;
        }

        let ipart = selectint(&mut self.rng, npart);

        let position = self.systems[0].particles[ipart].position;

        av[1] += 1.0;
        self.systems[0].stats.removal[1] += 1.0;

        // The probe is the removed particle, of its own species:
        // gathered over its Verlet-list neighbors.
        let species = self.systems[0].particles[ipart].species;
        self.ensure_list(0);
        let (virold, uold) = self.systems[0].epart(position, Some(ipart), species, WalkMode::Auto);

        // The coordination penalty (Kick potentials, 0 otherwise): the
        // removal changes E_c by dcoord, i.e. the energy by -(uold - dcoord).
        let dcoord = self.systems[0].coordination_trial_remove(ipart);
        let uold = uold - dcoord;

        // FORTRAN: Dble(Npart)/((Box(1)**3)*Press*Beta*Dexp(-Beta*Uold))
        let factor = muvt_removal_factor(
            self.beta,
            uold,
            fugacity[species],
            self.systems[0].box_.volume(),
            self.systems[0].npart(),
            self.components.len(),
        );
        let laccept = accept(&mut self.rng, factor);

        // Accept or reject.
        if laccept {
            av[0] += 1.0;
            self.systems[0].stats.removal[0] += 1.0;

            let sys = &mut self.systems[0];
            sys.etotal -= uold;
            sys.vtotal -= virold;

            // Commit the neighbor counts while the indices still hold, then
            // move the last particle into the removed slot.
            sys.coordination_commit();
            sys.remove_particle(ipart);
        } else {
            self.systems[0].coordination_restore();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{muvt_insertion_factor, muvt_removal_factor};
    use crate::moves::testing::refresh;
    use crate::potentials::ForceField;
    use crate::system::testing::{
        check_kick_running_state, check_running_energy, test_kick_ensemble,
    };
    use crate::system::testing::{test_ensemble, test_mixture_ensemble};

    #[test]
    fn acceptance_rules_use_the_box_total_and_the_species_count() {
        // beta 1, U 0, f 2, V 10, N 4, S 2: 2 * 10 * 2 / 5 = 8 and
        // 4 / (2 * 10 * 2) = 0.1.
        assert_eq!(muvt_insertion_factor(1.0, 0.0, 2.0, 10.0, 4, 2), 8.0);
        assert_eq!(muvt_removal_factor(1.0, 0.0, 2.0, 10.0, 4, 2), 0.1);
        // One species: exactly the FORTRAN expressions of swap_add.f and
        // swap_rem.f, bit for bit.
        let (beta, u, f, v, n) = (0.5, 1.3, 3.0, 100.0, 9);
        assert_eq!(
            muvt_insertion_factor(beta, u, f, v, n, 1),
            (-beta * u).exp() * beta * f * v / (n + 1) as f64
        );
        assert_eq!(
            muvt_removal_factor(beta, u, f, v, n, 1),
            n as f64 / (v * f * beta * (-beta * u).exp())
        );
    }

    #[test]
    fn swap_add_grows_the_system_and_keeps_bookkeeping() {
        let mut s = test_ensemble(0, 8.0, 2.0, 1);
        refresh(&mut s);
        let mut av = [0.0; 2];
        for _ in 0..200 {
            s.swap_add(&mut av, &[10.0]);
        }
        assert_eq!(av[1], 200.0);
        assert!(av[0] > 0.0, "with high fugacity particles must be added");
        assert_eq!(s.systems[0].npart(), s.npart());
        assert!(s.npart() > 0);
        for p in &s.systems[0].particles {
            assert_eq!(p.name, "LJ");
            assert_eq!(p.force_field, ForceField::default());
            for c in p.position {
                assert!((0.0..=8.0).contains(&c));
            }
        }
        check_running_energy(&s, 1e-8, "muVT");
    }

    #[test]
    fn swap_add_grows_beyond_the_old_fortran_maxpart() {
        // The particle array is heap-dynamic: there is no fixed limit
        // anymore (the FORTRAN code had Maxpart = 512).
        let mut s = test_ensemble(600, 40.0, 2.0, 1);
        let mut av = [0.0; 2];
        s.swap_add(&mut av, &[1.0]);
        assert!(s.npart() > 600, "the 601st particle must be insertable");
        assert!(s.systems[0].npart() > 600);
    }

    #[test]
    fn swap_rem_on_empty_system_is_a_no_op() {
        let mut s = test_ensemble(0, 8.0, 2.0, 1);
        let mut av = [0.0; 2];
        s.swap_rem(&mut av, &[10.0]);
        assert_eq!(av, [0.0, 0.0]);
        assert_eq!(s.npart(), 0);
    }

    #[test]
    fn swap_rem_shrinks_the_system_and_keeps_bookkeeping() {
        let mut s = test_ensemble(6, 8.0, 2.0, 7);
        refresh(&mut s);
        let mut av = [0.0; 2];
        let npart0 = s.npart();
        for _ in 0..200 {
            s.swap_rem(&mut av, &[10.0]);
        }
        assert_eq!(av[1], 200.0);
        assert!(av[0] > 0.0, "with high fugacity particles must be removed");
        assert_eq!(s.npart(), npart0 - (av[0] as usize));
        assert_eq!(s.systems[0].npart(), s.npart());
        check_running_energy(&s, 1e-8, "muVT");
    }

    #[test]
    fn muvt_insertion_removal_cycle_is_consistent() {
        let mut s = test_ensemble(20, 8.0, 0.7, 42);
        refresh(&mut s);
        let mut av = [0.0; 2];
        for _ in 0..500 {
            if s.npart().is_multiple_of(2) {
                s.swap_add(&mut av, &[1.0]);
            } else {
                s.swap_rem(&mut av, &[1.0]);
            }
        }
        assert_eq!(av[1], 500.0);
        assert_eq!(s.systems[0].npart(), s.npart());
        check_running_energy(&s, 1e-8, "muVT");
    }

    #[test]
    fn muvt_counts_insertions_and_removals_separately() {
        // The per-box statistics split the swap moves into their
        // insertion and removal counts; their sum is the swap total.
        let mut s = test_ensemble(20, 8.0, 0.7, 42);
        refresh(&mut s);
        let mut avi = [0.0; 2];
        let mut avr = [0.0; 2];
        for _ in 0..500 {
            if s.npart().is_multiple_of(2) {
                s.swap_add(&mut avi, &[1.0]);
            } else {
                s.swap_rem(&mut avr, &[1.0]);
            }
        }
        assert_eq!(s.systems[0].stats.insertion, avi);
        assert_eq!(s.systems[0].stats.removal, avr);
        assert!(
            avi[1] > 0.0 && avr[1] > 0.0,
            "both move types must have run"
        );
    }

    #[test]
    fn muvt_mixture_insertions_carry_their_species() {
        // 4 Ar + 4 Xe at 200 K in a dilute box; a high fugacity for both
        // species inserts both.
        let mut s = test_mixture_ensemble(&[(4, 4)], 20.0, 200.0, 5);
        refresh(&mut s);
        let mut av = [0.0; 2];
        for _ in 0..400 {
            s.swap_add(&mut av, &[100.0, 100.0]);
        }
        assert!(av[0] > 0.0, "insertions must be accepted");
        assert!(s.systems[0].npart_of_species(0) > 4, "Ar must be inserted");
        assert!(s.systems[0].npart_of_species(1) > 4, "Xe must be inserted");
        // Every inserted particle carries the name of its species.
        for p in &s.systems[0].particles {
            assert!(p.name == "Ar" || p.name == "Xe");
        }
        check_running_energy(&s, 1e-8, "muVT");
    }

    #[test]
    fn muvt_mixture_removal_uses_the_species_fugacity() {
        // An Ar-only box at 200 K with a huge Ar fugacity: removals of Ar
        // (whose acceptance is proportional to 1/f_Ar) must all be
        // rejected.
        let mut s = test_mixture_ensemble(&[(4, 0)], 8.0, 200.0, 7);
        refresh(&mut s);
        let mut av = [0.0; 2];
        for _ in 0..200 {
            s.swap_rem(&mut av, &[1.0e20, 10.0]);
        }
        assert_eq!(av[1], 200.0);
        assert_eq!(av[0], 0.0, "no Ar removal can be accepted at f_Ar = 1e20");
        assert_eq!(s.systems[0].npart(), 4);
    }

    #[test]
    fn muvt_mixture_moves_sample_the_ideal_gas_counts() {
        // Detailed balance check. Dilute and hot: an ideal-gas mixture,
        // where each species is Poisson distributed with
        // <N_s> = beta f_s V, independent of the other species. Here
        // <N_Ar> = 40 and <N_Xe> = 8 in a 100 A box at 1e6 K.
        let (temp, volume) = (1.0e6, 1.0e6);
        let fugacity = [40.0 * temp / volume, 8.0 * temp / volume];
        let mut s = test_mixture_ensemble(&[(0, 0)], 100.0, temp, 5);
        refresh(&mut s);
        let mut av = [0.0; 2];
        let (mut ar, mut xe, mut n) = (0.0, 0.0, 0.0);
        for step in 0..400_000 {
            if s.random() < 0.5 {
                s.swap_add(&mut av, &fugacity);
            } else {
                s.swap_rem(&mut av, &fugacity);
            }
            if step >= 20_000 {
                ar += s.systems[0].npart_of_species(0) as f64;
                xe += s.systems[0].npart_of_species(1) as f64;
                n += 1.0;
            }
        }
        let (ar, xe) = (ar / n, xe / n);
        assert!((ar / 40.0 - 1.0).abs() < 0.03, "<N_Ar> = {ar}, exact 40");
        assert!((xe / 8.0 - 1.0).abs() < 0.05, "<N_Xe> = {xe}, exact 8");
    }

    #[test]
    fn kick_muvt_moves_keep_energy_and_coordination_exact() {
        let mut s = test_kick_ensemble(&[20], 14.0, 300.0, 4);
        // An ideal-gas <N> of 20 in the 14 A box: f = 20 T / V.
        let fugacity = [20.0 * 300.0 / 14f64.powi(3)];
        let (mut avd, mut avs) = ([0.0; 2], [0.0; 2]);
        for _ in 0..600 {
            for _ in 0..5 {
                s.translation(&mut avd, 0.8);
            }
            if s.random() < 0.5 {
                s.swap_add(&mut avs, &fugacity);
            } else {
                s.swap_rem(&mut avs, &fugacity);
            }
        }
        assert!(avs[0] > 0.0 && avs[0] < avs[1], "{avs:?}");
        check_kick_running_state(&s, "muVT");
    }
}
