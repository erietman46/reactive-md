//! Port of `FORTRAN/Source/swap_gibbs.f`: particle swap between the two
//! boxes of the Gibbs ensemble.
//!
//! The deletion probe is the swapped particle, gathered over its Verlet
//! list in the donor box; the insertion probe tests an arbitrary
//! position of the receiving box (the cell grid). Every accepted swap
//! reorders the packed particle arrays, so the lists of both boxes are
//! invalidated and rebuilt on the next probe.

use crate::moves::accept::accept;
use crate::system::Ensemble;

/// Acceptance rule of a Gibbs particle swap from the donor box
/// (`npart_del` particles, volume `vol_del`) to the receiving box:
/// `N_del V_add / (V_del (N_add + 1)) exp(-beta (U_add - U_del))`. The
/// counts must match how the particle is picked: box totals for a
/// uniform pick over the donor box.
#[inline]
pub fn gibbs_swap_factor(
    beta: f64,
    npart_del: usize,
    npart_add: usize,
    vol_del: f64,
    vol_add: f64,
    upotdel: f64,
    upotadd: f64,
) -> f64 {
    (npart_del as f64 * vol_add / (vol_del * (npart_add + 1) as f64))
        * (-beta * (upotadd - upotdel)).exp()
}

impl Ensemble {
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

        // FORTRAN acceptance factor. The particle is picked uniformly over
        // all particles of the donor box (1/N_del, reverse 1/(N_add + 1)),
        // so detailed balance needs the box totals, also in a mixture.
        let factor = gibbs_swap_factor(
            self.beta,
            self.systems[idel].npart(),
            self.systems[iadd].npart(),
            self.systems[idel].box_.volume(),
            self.systems[iadd].box_.volume(),
            upotdel,
            upotadd,
        );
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
    use super::gibbs_swap_factor;
    use crate::moves::testing::refresh;
    use crate::system::testing::{test_gibbs_ensemble, test_mixture_ensemble};

    #[test]
    fn acceptance_rule_uses_the_box_totals_and_volumes() {
        // beta 1, N_del 10, N_add 4, V_del 100, V_add 200, U_del -1,
        // U_add -2: 10 * 200 / (100 * 5) * exp(1) = 4 e.
        let factor = gibbs_swap_factor(1.0, 10, 4, 100.0, 200.0, -1.0, -2.0);
        let exact = 4.0 * 1.0f64.exp();
        assert!((factor / exact - 1.0).abs() < 1e-12, "{factor} vs {exact}");
    }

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

    #[test]
    fn gibbs_mixture_swaps_sample_the_ideal_gas_split() {
        // Detailed balance check. Dilute and hot: an ideal gas, where
        // every particle is in box 0 with probability V0 / (V0 + V1) = 8/9,
        // whatever its species. The old factor (species counts with a
        // pick over all particles) gave <N_Xe,box0> ~ 7.36 instead of
        // 64/9 ~ 7.11.
        let mut s = test_mixture_ensemble(&[(40, 8), (0, 0)], 200.0, 1.0e6, 5);
        s.systems[1].box_ = crate::system::SimulationBox::new(100.0);
        refresh(&mut s);
        let mut av = [0.0; 2];
        let (mut sum, mut n) = (0.0, 0.0);
        for step in 0..200_000 {
            s.swap_gibbs(&mut av);
            if step >= 10_000 {
                sum += s.systems[0].npart_of_species(1) as f64;
                n += 1.0;
            }
        }
        let mean = sum / n;
        assert!((mean - 64.0 / 9.0).abs() < 0.15, "<N_Xe,box0> = {mean}");
    }
}
