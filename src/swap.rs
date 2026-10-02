//! Port of `FORTRAN/Source/swap_add.f`, `swap_rem.f` and `swap_gibbs.f`:
//! particle swap moves for the grand-canonical (muVT) and Gibbs ensembles.

use crate::accept::accept;
use crate::selectint::selectint;
use crate::system::{System, MAXPART};

impl System {
    /// Add a particle in the grand-canonical ensemble
    /// (FORTRAN `Subroutine Swap_Add(Av1,Av2,Press)`).
    pub fn swap_add(&mut self, av: &mut [f64; 2], press: f64) {
        if self.npart + 1 > MAXPART {
            panic!("Error Swapadd, Maxpart !!!");
        }

        let xi = self.random() * self.box_[0];
        let yi = self.random() * self.box_[0];
        let zi = self.random() * self.box_[0];

        let (virnew, unew) = self.epart(0, xi, yi, zi, None);

        // FORTRAN: Dexp(-Beta*Unew)*Beta*Press*(Box(1)**3)/Dble(1+Npart)
        let factor = (-self.beta * unew).exp() * self.beta * press * self.box_[0].powi(3)
            / (self.npart + 1) as f64;
        let laccept = accept(&mut self.rng, factor);

        av[1] += 1.0;

        // Accept or reject.
        if laccept {
            av[0] += 1.0;

            self.etotal[0] += unew;
            self.vtotal[0] += virnew;

            self.npart += 1;

            let i = self.npart - 1;
            self.rx[i] = xi;
            self.ry[i] = yi;
            self.rz[i] = zi;
            self.ibox[i] = 0;

            self.npbox[0] += 1;
        }
    }

    /// Remove a particle in the grand-canonical ensemble
    /// (FORTRAN `Subroutine Swap_Rem(Av1,Av2,Press)`).
    pub fn swap_rem(&mut self, av: &mut [f64; 2], press: f64) {
        if self.npart == 0 {
            return;
        }

        let ipart = selectint(&mut self.rng, self.npart);

        let xi = self.rx[ipart];
        let yi = self.ry[ipart];
        let zi = self.rz[ipart];

        av[1] += 1.0;

        let (virold, uold) = self.epart(0, xi, yi, zi, Some(ipart));

        // FORTRAN: Dble(Npart)/((Box(1)**3)*Press*Beta*Dexp(-Beta*Uold))
        let factor = self.npart as f64
            / (self.box_[0].powi(3) * press * self.beta * (-self.beta * uold).exp());
        let laccept = accept(&mut self.rng, factor);

        // Accept or reject.
        if laccept {
            av[0] += 1.0;

            self.etotal[0] -= uold;
            self.vtotal[0] -= virold;

            self.npart -= 1;
            self.npbox[0] -= 1;

            // Move the last particle into the removed slot.
            self.rx[ipart] = self.rx[self.npart];
            self.ry[ipart] = self.ry[self.npart];
            self.rz[ipart] = self.rz[self.npart];
            self.ibox[ipart] = self.ibox[self.npart];
        }
    }

    /// Particle swap in the Gibbs ensemble
    /// (FORTRAN `Subroutine Swap_Gibbs(Av1,Av2)`).
    pub fn swap_gibbs(&mut self, av: &mut [f64; 2]) {
        // Select at random which box to add to / remove from.
        let (iadd, idel) = if self.random() < 0.5 { (0, 1) } else { (1, 0) };

        if self.npbox[idel] == 0 {
            return;
        }

        // Select a particle at random from box `idel`.
        // FORTRAN: 1    Continue ... If(Ibox(Ipart).Ne.Idel) Goto 1
        let ipart = loop {
            let p = selectint(&mut self.rng, self.npart);
            if self.ibox[p] == idel {
                break p;
            }
        };

        let xi = self.rx[ipart];
        let yi = self.ry[ipart];
        let zi = self.rz[ipart];

        let (virdel, upotdel) = self.epart(idel, xi, yi, zi, Some(ipart));

        let xi = self.random() * self.box_[iadd];
        let yi = self.random() * self.box_[iadd];
        let zi = self.random() * self.box_[iadd];

        let (viradd, upotadd) = self.epart(iadd, xi, yi, zi, None);

        // FORTRAN acceptance factor.
        let factor = (self.npbox[idel] as f64 * self.box_[iadd].powi(3)
            / (self.box_[idel].powi(3) * (self.npbox[iadd] + 1) as f64))
            * (-self.beta * (upotadd - upotdel)).exp();
        let laccept = accept(&mut self.rng, factor);

        av[1] += 1.0;

        // Accept or reject.
        if laccept {
            av[0] += 1.0;

            self.npbox[iadd] += 1;
            self.npbox[idel] -= 1;

            self.rx[ipart] = xi;
            self.ry[ipart] = yi;
            self.rz[ipart] = zi;
            self.ibox[ipart] = iadd;

            self.etotal[iadd] += upotadd;
            self.etotal[idel] -= upotdel;

            self.vtotal[iadd] += viradd;
            self.vtotal[idel] -= virdel;
        }
    }
}

#[cfg(test)]
mod tests {
    use crate::system::testing::test_system;
    use crate::system::{System, MAXPART};

    fn refresh(sys: &mut System) {
        for b in 0..2 {
            let (v, e) = sys.etot(b);
            sys.vtotal[b] = v;
            sys.etotal[b] = e;
        }
    }

    #[test]
    fn swap_add_grows_the_system_and_keeps_bookkeeping() {
        let mut s = test_system(0, 8.0, 2.0, 1);
        s.npart = 0;
        s.npbox = [0, 0];
        refresh(&mut s);
        let mut av = [0.0; 2];
        for _ in 0..200 {
            s.swap_add(&mut av, 10.0);
        }
        assert_eq!(av[1], 200.0);
        assert!(av[0] > 0.0, "with high fugacity particles must be added");
        assert_eq!(s.npbox[0], s.npart);
        assert!(s.npart > 0);
        for i in 0..s.npart {
            assert_eq!(s.ibox[i], 0);
            assert!((0.0..=8.0).contains(&s.rx[i]));
        }
        let (v, e) = s.etot(0);
        assert!((e - s.etotal[0]).abs() < 1e-8 * (1.0 + e.abs()));
        assert!((v - s.vtotal[0]).abs() < 1e-8 * (1.0 + v.abs()));
    }

    #[test]
    fn swap_add_panics_at_maxpart() {
        let mut s = test_system(MAXPART, 8.0, 2.0, 1);
        let mut av = [0.0; 2];
        let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            s.swap_add(&mut av, 10.0);
        }));
        assert!(result.is_err());
    }

    #[test]
    fn swap_rem_on_empty_system_is_a_no_op() {
        let mut s = test_system(0, 8.0, 2.0, 1);
        s.npbox = [0, 0];
        let mut av = [0.0; 2];
        s.swap_rem(&mut av, 10.0);
        assert_eq!(av, [0.0, 0.0]);
        assert_eq!(s.npart, 0);
    }

    #[test]
    fn swap_rem_shrinks_the_system_and_keeps_bookkeeping() {
        let mut s = test_system(6, 8.0, 2.0, 7);
        refresh(&mut s);
        let mut av = [0.0; 2];
        let npart0 = s.npart;
        for _ in 0..200 {
            s.swap_rem(&mut av, 10.0);
        }
        assert_eq!(av[1], 200.0);
        assert!(av[0] > 0.0, "with high fugacity particles must be removed");
        assert_eq!(s.npart + 0, npart0 - (av[0] as usize));
        assert_eq!(s.npbox[0], s.npart);
        let (v, e) = s.etot(0);
        assert!((e - s.etotal[0]).abs() < 1e-8 * (1.0 + e.abs()));
        assert!((v - s.vtotal[0]).abs() < 1e-8 * (1.0 + v.abs()));
    }

    #[test]
    fn muvt_insertion_removal_cycle_is_consistent() {
        let mut s = test_system(20, 8.0, 0.7, 42);
        s.npbox = [20, 0];
        refresh(&mut s);
        let mut av = [0.0; 2];
        for _ in 0..500 {
            if s.npart % 2 == 0 {
                s.swap_add(&mut av, 1.0);
            } else {
                s.swap_rem(&mut av, 1.0);
            }
        }
        assert_eq!(av[1], 500.0);
        assert_eq!(s.npbox[0], s.npart);
        let (v, e) = s.etot(0);
        assert!((e - s.etotal[0]).abs() < 1e-8 * (1.0 + e.abs()));
        assert!((v - s.vtotal[0]).abs() < 1e-8 * (1.0 + v.abs()));
    }

    fn gibbs_system(seed: u32) -> System {
        let mut s = test_system(8, 8.0, 0.7, seed);
        s.nbox = 2;
        s.npbox = [4, 4];
        for i in 0..4 {
            s.ibox[i] = 0;
        }
        for i in 4..8 {
            s.ibox[i] = 1;
        }
        s
    }

    #[test]
    fn swap_gibbs_conserves_particles_and_stays_consistent() {
        let mut s = gibbs_system(11);
        refresh(&mut s);
        let mut av = [0.0; 2];
        for _ in 0..500 {
            s.swap_gibbs(&mut av);
        }
        // A swap attempt with an empty donor box returns without counting.
        assert!(av[1] <= 500.0);
        assert!(av[0] > 0.0, "some swaps must be accepted");
        assert_eq!(s.npart, 8);
        assert_eq!(s.npbox[0] + s.npbox[1], 8);
        // ibox must agree with npbox.
        let mut dd = [0usize; 2];
        for i in 0..s.npart {
            assert!(s.ibox[i] < 2);
            dd[s.ibox[i]] += 1;
        }
        assert_eq!(dd, s.npbox);
        for b in 0..2 {
            let (v, e) = s.etot(b);
            assert!((e - s.etotal[b]).abs() < 1e-8 * (1.0 + e.abs()), "box {b}");
            assert!((v - s.vtotal[b]).abs() < 1e-8 * (1.0 + v.abs()), "box {b}");
        }
    }

    #[test]
    fn swap_gibbs_on_empty_box_returns() {
        let mut s = gibbs_system(3);
        s.npbox = [8, 0];
        for i in 0..8 {
            s.ibox[i] = 0;
        }
        let mut av = [0.0; 2];
        for _ in 0..10 {
            s.swap_gibbs(&mut av);
        }
        // Attempts only fail when the donor box is empty; with all particles
        // in box 0, at most the draws with Idel = 1 return immediately.
        assert!(av[1] <= 10.0);
    }
}
