//! Port of `FORTRAN_SMIT_VLUGT/Source/swap_add.f` and `swap_rem.f`: the
//! insertion and removal of a particle in the grand-canonical (MuVT)
//! ensemble, at the fugacity of its component. Only compiled with the
//! cargo feature `muvt`.
//!
//! Detailed balance of the pair: the insertion picks the species first
//! (1/S) and places it uniformly (1/V); the removal picks over all N
//! particles of the box (1/N). So the factors carry the box total N and
//! the species count S; for one species they are the FORTRAN factors.

use crate::moves::accept::accept;
use crate::neighbors::WalkMode;
use crate::random::selectint;
use crate::system::Ensemble;

/// Acceptance rule of an insertion at fugacity `fugacity` (Kelvin /
/// Angstrom^3) into a box of volume `volume` with `npart` particles and
/// `nspecies` species: `exp(-beta U_new) beta f V S / (N + 1)`.
#[inline]
pub fn insertion_factor(
    beta: f64,
    unew: f64,
    fugacity: f64,
    volume: f64,
    npart: usize,
    nspecies: usize,
) -> f64 {
    (-beta * unew).exp() * beta * fugacity * volume * nspecies as f64 / (npart + 1) as f64
}

/// Acceptance rule of a removal: `N / (S V f beta exp(-beta U_old))`.
#[inline]
pub fn removal_factor(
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
    /// Insert a particle of a random species into box `isys` (FORTRAN
    /// `Subroutine Swap_Add`).
    pub fn insertion(&mut self, isys: usize) {
        // A single species draws no random number (the FORTRAN stream).
        let nspecies = self.components.len();
        let species = if nspecies == 1 {
            0
        } else {
            selectint(&mut self.rng, nspecies)
        };
        let bl = self.systems[isys].box_.length();
        let position = [self.random() * bl, self.random() * bl, self.random() * bl];
        self.ensure_list(isys);
        let sys = &mut self.systems[isys];
        let (virnew, unew) = sys.epart(position, None, species, WalkMode::Auto);
        let (dcoord, cn) = sys.coordination_trial_insert(position);
        let unew = unew + dcoord;
        let factor = insertion_factor(
            self.beta,
            unew,
            self.components[species].fugacity,
            sys.box_.volume(),
            sys.npart(),
            nspecies,
        );

        let accepted = accept(&mut self.rng, factor);
        let sys = &mut self.systems[isys];
        sys.insertion.record(accepted);
        if accepted {
            let mut particle = self.components[species].make_particle(position, species);
            (particle.cn_old, particle.cn_new) = (cn, cn);
            sys.etotal += unew;
            sys.vtotal += virnew;
            sys.coordination_commit();
            sys.add_particle(particle);
        } else {
            sys.coordination_restore();
        }
    }

    /// Remove a random particle of box `isys` (FORTRAN `Subroutine
    /// Swap_Rem`). An empty box is a rejected trial.
    pub fn removal(&mut self, isys: usize) {
        let npart = self.systems[isys].npart();
        if npart == 0 {
            self.systems[isys].removal.record(false);
            return;
        }
        let ipart = selectint(&mut self.rng, npart);
        self.ensure_list(isys);
        let sys = &mut self.systems[isys];
        let position = sys.particles[ipart].position;
        let species = sys.particles[ipart].species;
        let (virold, uold) = sys.epart(position, Some(ipart), species, WalkMode::Auto);
        let uold = uold - sys.coordination_trial_remove(ipart);
        let factor = removal_factor(
            self.beta,
            uold,
            self.components[species].fugacity,
            sys.box_.volume(),
            npart,
            self.components.len(),
        );

        let accepted = accept(&mut self.rng, factor);
        let sys = &mut self.systems[isys];
        sys.removal.record(accepted);
        if accepted {
            sys.etotal -= uold;
            sys.vtotal -= virold;
            sys.coordination_commit();
            sys.remove_particle(ipart);
        } else {
            sys.coordination_restore();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{insertion_factor, removal_factor};
    use crate::system::testing::{all_potentials, argon, check_running_state, ensemble, lj, xenon};

    #[test]
    fn the_rules_use_the_box_total_and_the_species_count() {
        assert_eq!(insertion_factor(1.0, 0.0, 2.0, 10.0, 4, 2), 8.0);
        assert_eq!(removal_factor(1.0, 0.0, 2.0, 10.0, 4, 2), 0.1);
        // One species: the FORTRAN expressions, bit for bit.
        let (beta, u, f, v, n) = (0.5, 1.3, 3.0, 100.0, 9);
        assert_eq!(
            insertion_factor(beta, u, f, v, n, 1),
            (-beta * u).exp() * beta * f * v / (n + 1) as f64
        );
        assert_eq!(
            removal_factor(beta, u, f, v, n, 1),
            n as f64 / (v * f * beta * (-beta * u).exp())
        );
    }

    #[test]
    fn the_bookkeeping_counts_every_trial() {
        let mut s = ensemble(&[lj()], &[&[20]], 8.0, 0.7, 42);
        s.components[0].fugacity = 1.0;
        for _ in 0..500 {
            if s.npart().is_multiple_of(2) {
                s.insertion(0);
            } else {
                s.removal(0);
            }
        }
        let (ins, rem) = (s.systems[0].insertion, s.systems[0].removal);
        assert_eq!(ins.attempted + rem.attempted, 500);
        assert_eq!(s.npart() as u64, 20 + ins.accepted - rem.accepted);
        check_running_state(&s, 1e-8, "MuVT");
        // An empty box: a rejected removal.
        let mut s = ensemble(&[lj()], &[&[0]], 8.0, 2.0, 1);
        s.removal(0);
        assert_eq!((s.systems[0].removal.attempted, s.npart()), (1, 0));
        // No upper limit on the particle count.
        let mut s = ensemble(&[lj()], &[&[600]], 40.0, 2.0, 1);
        s.components[0].fugacity = 1.0;
        s.insertion(0);
        assert!(s.npart() > 600);
    }

    #[test]
    fn mixtures_use_the_fugacity_of_the_species() {
        // A huge argon fugacity: no argon removal is accepted.
        let mut s = ensemble(&[argon(), xenon()], &[&[4, 0]], 8.0, 200.0, 7);
        s.components[0].fugacity = 1.0e20;
        s.components[1].fugacity = 10.0;
        for _ in 0..200 {
            s.removal(0);
        }
        assert_eq!((s.systems[0].removal.accepted, s.npart()), (0, 4));
    }

    #[test]
    fn the_running_state_stays_exact_for_every_potential() {
        for (name, component, temp) in all_potentials() {
            let mut s = ensemble(&[component], &[&[20]], 14.0, temp, 4);
            // An ideal-gas <N> of 20 in the 14 A box.
            s.components[0].fugacity = 20.0 * temp / 14f64.powi(3);
            s.systems[0].translation.max_step = 0.8;
            for _ in 0..600 {
                for _ in 0..5 {
                    s.translation();
                }
                if s.random() < 0.5 {
                    s.insertion(0);
                } else {
                    s.removal(0);
                }
            }
            for m in [s.systems[0].insertion, s.systems[0].removal] {
                assert!(m.accepted > 0 && m.accepted < m.attempted, "{name}: {m:?}");
            }
            check_running_state(&s, 1e-7, name);
        }
    }

    #[test]
    fn insertions_and_removals_sample_the_ideal_gas_counts() {
        // An ideal-gas mixture: each species is Poisson distributed with
        // <N_s> = beta f_s V; here 40 Ar and 8 Xe in a 100 A box at 1e6 K.
        let (temp, volume) = (1.0e6, 1.0e6);
        let mut s = ensemble(&[argon(), xenon()], &[&[0, 0]], 100.0, temp, 5);
        s.components[0].fugacity = 40.0 * temp / volume;
        s.components[1].fugacity = 8.0 * temp / volume;
        let (mut ar, mut xe, mut n) = (0.0, 0.0, 0.0);
        for step in 0..400_000 {
            if s.random() < 0.5 {
                s.insertion(0);
            } else {
                s.removal(0);
            }
            if step >= 20_000 {
                ar += s.systems[0].npart_of_species(0) as f64;
                xe += s.systems[0].npart_of_species(1) as f64;
                n += 1.0;
            }
        }
        assert!((ar / n / 40.0 - 1.0).abs() < 0.03, "<N_Ar> = {}", ar / n);
        assert!((xe / n / 8.0 - 1.0).abs() < 0.05, "<N_Xe> = {}", xe / n);
    }
}
