//! Port of `FORTRAN/Source/volume_npt.f` and `volume_gibbs.f`: volume moves.

use crate::accept::accept;
use crate::system::System;

impl System {
    /// Volume change in the NpT ensemble
    /// (FORTRAN `Subroutine Volume_Npt(Av1,Av2,Delta,Press)`).
    pub fn volume_npt(&mut self, av: &mut [f64; 2], delta: f64, press: f64) {
        let boxold = self.box_[0];
        let volold = boxold.powi(3);
        let volnew = volold + (2.0 * self.random() - 1.0) * delta;

        // Reject negative volume.
        if volnew <= 0.0 {
            return;
        }

        // Scale box length.
        self.box_[0] = volnew.powf(1.0 / 3.0);
        let df = self.box_[0] / boxold;

        if self.rcutsq.sqrt() > 0.5 * self.box_[0] {
            panic!("Error Volume; Rcut Is Too Smal !!!");
        }

        // Transform coordinates.
        let (rxo, ryo, rzo) = (self.rx.clone(), self.ry.clone(), self.rz.clone());
        for i in 0..self.npart {
            self.rx[i] *= df;
            self.ry[i] *= df;
            self.rz[i] *= df;
        }

        // Compute new energy.
        let (virnew, unew) = self.etot(0);

        let factor = (-self.beta
            * (unew - self.etotal[0]
                + press * (volnew - volold)
                - self.npart as f64 * (volnew / volold).ln() / self.beta))
        .exp();
        let laccept = accept(&mut self.rng, factor);

        av[1] += 1.0;

        // Accept or reject.
        if laccept {
            av[0] += 1.0;

            self.etotal[0] = unew;
            self.vtotal[0] = virnew;
        } else {
            // Reject, restore coordinates.
            self.box_[0] = boxold;
            for i in 0..self.npart {
                self.rx[i] = rxo[i];
                self.ry[i] = ryo[i];
                self.rz[i] = rzo[i];
            }
        }
    }

    /// Volume change in the Gibbs ensemble
    /// (FORTRAN `Subroutine Volume_Gibbs(Av1,Av2,Delta)`).
    pub fn volume_gibbs(&mut self, av: &mut [f64; 2], delta: f64) {
        let boxold = self.box_;
        let volold = [self.box_[0].powi(3), self.box_[1].powi(3)];

        let volnew1 = volold[0] + (2.0 * self.random() - 1.0) * delta;

        // Reject negative volume.
        if volnew1 <= 0.0 {
            return;
        }

        // Total volume is conserved.
        let volnew = [volnew1, volold[0] + volold[1] - volnew1];

        if volnew[1] <= 0.0 {
            return;
        }

        let mut df = [0.0; 2];
        for i in 0..2 {
            df[i] = (volnew[i] / volold[i]).powf(1.0 / 3.0);
            self.box_[i] = volnew[i].powf(1.0 / 3.0);
        }

        if self.rcutsq.sqrt() > 0.5 * self.box_[0].min(self.box_[1]) {
            panic!("Error Volume; Rcut Is Too Smal !!!");
        }

        // Transform coordinates.
        let (rxo, ryo, rzo) = (self.rx.clone(), self.ry.clone(), self.rz.clone());
        for i in 0..self.npart {
            let f = df[self.ibox[i]];
            self.rx[i] *= f;
            self.ry[i] *= f;
            self.rz[i] *= f;
        }

        // Compute new energies.
        let (virnew1, unew1) = self.etot(0);
        let (virnew2, unew2) = self.etot(1);

        let factor = (-self.beta
            * (unew1 + unew2 - self.etotal[0] - self.etotal[1])
            + self.npbox[0] as f64 * (volnew[0] / volold[0]).ln()
            + self.npbox[1] as f64 * (volnew[1] / volold[1]).ln())
        .exp();
        let laccept = accept(&mut self.rng, factor);

        av[1] += 1.0;

        // Accept or reject.
        if laccept {
            av[0] += 1.0;

            self.etotal[0] = unew1;
            self.vtotal[0] = virnew1;

            self.etotal[1] = unew2;
            self.vtotal[1] = virnew2;
        } else {
            // Reject, restore coordinates.
            self.box_ = boxold;
            for i in 0..self.npart {
                self.rx[i] = rxo[i];
                self.ry[i] = ryo[i];
                self.rz[i] = rzo[i];
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use crate::system::testing::test_system;
    use crate::system::System;
    use rand::RngExt;
    use rand_mt::Mt;

    fn refresh(sys: &mut System) {
        for b in 0..2 {
            let (v, e) = sys.etot(b);
            sys.vtotal[b] = v;
            sys.etotal[b] = e;
        }
    }

    /// The first uniform draw of a freshly seeded system.
    fn first_draw(seed: u32) -> f64 {
        Mt::new(seed).random::<f64>()
    }

    /// Find a seed whose first draw lies below `limit`.
    fn seed_with_first_draw_below(limit: f64) -> u32 {
        let mut seed = 1;
        while first_draw(seed) >= limit {
            seed += 1;
        }
        seed
    }

    #[test]
    fn npt_zero_volume_change_is_always_accepted() {
        let mut s = test_system(8, 8.0, 0.7, 1);
        refresh(&mut s);
        let (rx, ry, rz) = (s.rx.clone(), s.ry.clone(), s.rz.clone());
        let mut av = [0.0; 2];
        for _ in 0..20 {
            s.volume_npt(&mut av, 0.0, 1.0);
        }
        assert_eq!(av, [20.0, 20.0]);
        // Volnew**(1/3) of an exact cube has rounding of order 1e-14.
        assert!((s.box_[0] - 8.0).abs() < 1e-12);
        for i in 0..s.npart {
            assert!((s.rx[i] - rx[i]).abs() < 1e-12);
            assert!((s.ry[i] - ry[i]).abs() < 1e-12);
            assert!((s.rz[i] - rz[i]).abs() < 1e-12);
        }
    }

    #[test]
    fn npt_rejects_negative_volume_without_counting() {
        // Choose a seed and Delta such that the very first volume move
        // produces Volnew <= 0.
        let seed = seed_with_first_draw_below(0.5);
        let r = first_draw(seed);
        let delta = 513.0 / (1.0 - 2.0 * r); // Volnew = 512 - (1-2r)*Delta <= -1
        let mut s = test_system(4, 8.0, 0.7, seed);
        refresh(&mut s);
        let mut av = [0.0; 2];
        s.volume_npt(&mut av, delta, 1.0);
        assert_eq!(av, [0.0, 0.0]);
        assert_eq!(s.box_[0], 8.0);
    }

    #[test]
    fn npt_bookkeeping_stays_consistent() {
        // 64 particles in a box of 8 (rho = 0.125) at pressure 0.1 are
        // close to equilibrium, so the volume walk stays well above the
        // cut-off bound (box > 5).
        let mut s = test_system(64, 8.0, 0.7, 42);
        refresh(&mut s);
        let mut av = [0.0; 2];
        for _ in 0..200 {
            s.volume_npt(&mut av, 5.0, 0.1);
        }
        assert_eq!(av[1], 200.0);
        assert!(av[0] > 0.0);
        assert!(s.box_[0] > 5.0);
        let (v, e) = s.etot(0);
        assert!((e - s.etotal[0]).abs() < 1e-8 * (1.0 + e.abs()));
        assert!((v - s.vtotal[0]).abs() < 1e-8 * (1.0 + v.abs()));
    }

    #[test]
    fn npt_panics_when_box_becomes_smaller_than_twice_rcut() {
        // Shrink the box below 5.0 (twice the cut-off radius 2.5).
        let seed = seed_with_first_draw_below(0.5);
        let r = first_draw(seed);
        // Volnew = 512 - (1-2r)*Delta < 125  =>  box < 5.
        let delta = 388.0 / (1.0 - 2.0 * r);
        let mut s = test_system(2, 8.0, 0.7, seed);
        refresh(&mut s);
        let mut av = [0.0; 2];
        let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            s.volume_npt(&mut av, delta, 0.0);
        }));
        assert!(result.is_err());
    }

    fn gibbs_system(seed: u32) -> System {
        let mut s = test_system(64, 8.0, 0.7, seed);
        s.nbox = 2;
        s.npbox = [32, 32];
        for i in 0..32 {
            s.ibox[i] = 0;
        }
        for i in 32..64 {
            s.ibox[i] = 1;
        }
        s
    }

    #[test]
    fn gibbs_conserves_total_volume_and_stays_consistent() {
        let mut s = gibbs_system(42);
        refresh(&mut s);
        let vtot0 = s.box_[0].powi(3) + s.box_[1].powi(3);
        let mut av = [0.0; 2];
        for _ in 0..200 {
            s.volume_gibbs(&mut av, 10.0);
        }
        assert_eq!(av[1], 200.0);
        assert!(av[0] > 0.0);
        let vtot = s.box_[0].powi(3) + s.box_[1].powi(3);
        assert!((vtot - vtot0).abs() < 1e-8 * vtot0);
        for b in 0..2 {
            assert!(s.box_[b] > 5.0);
            let (v, e) = s.etot(b);
            assert!((e - s.etotal[b]).abs() < 1e-8 * (1.0 + e.abs()), "box {b}");
            assert!((v - s.vtotal[b]).abs() < 1e-8 * (1.0 + v.abs()), "box {b}");
        }
    }

    #[test]
    fn gibbs_rejects_when_second_volume_becomes_negative() {
        // Volnew(1) = 512 + (2r-1)*Delta > 1024 makes Volnew(2) < 0.
        // Pick a seed with r > 0.5 and compute the required Delta.
        let mut seed = 1;
        while first_draw(seed) <= 0.5 {
            seed += 1;
        }
        let r = first_draw(seed);
        let delta = 513.0 / (2.0 * r - 1.0); // Volnew(1) >= 1025
        let mut s = gibbs_system(seed);
        refresh(&mut s);
        let mut av = [0.0; 2];
        s.volume_gibbs(&mut av, delta);
        assert_eq!(av, [0.0, 0.0]);
        assert_eq!(s.box_, [8.0, 8.0]);
    }
}
