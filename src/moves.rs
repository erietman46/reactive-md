//! Port of `FORTRAN/Source/move.f`: displace a randomly selected particle.

use crate::accept::accept;
use crate::selectint::selectint;
use crate::system::System;

impl System {
    /// Displace a randomly selected particle. `av` accumulates the
    /// acceptance statistics: `av[0]` accepted, `av[1]` attempted
    /// (FORTRAN arguments `Av1`, `Av2`).
    pub fn move_particle(&mut self, av: &mut [f64; 2], delta: f64) {
        if self.npart == 0 {
            return;
        }

        // FORTRAN: Ipart = 1 + Int(Dble(Npart)*Randomnumber())
        let ipart = selectint(&mut self.rng, self.npart);
        let ib = self.ibox[ipart];

        let mut rxn = self.rx[ipart] + (2.0 * self.random() - 1.0) * delta;
        let mut ryn = self.ry[ipart] + (2.0 * self.random() - 1.0) * delta;
        let mut rzn = self.rz[ipart] + (2.0 * self.random() - 1.0) * delta;

        // Put back in the box.
        if rxn < 0.0 {
            rxn += self.box_[ib];
        } else if rxn > self.box_[ib] {
            rxn -= self.box_[ib];
        }
        if ryn < 0.0 {
            ryn += self.box_[ib];
        } else if ryn > self.box_[ib] {
            ryn -= self.box_[ib];
        }
        if rzn < 0.0 {
            rzn += self.box_[ib];
        } else if rzn > self.box_[ib] {
            rzn -= self.box_[ib];
        }

        let xi = self.rx[ipart];
        let yi = self.ry[ipart];
        let zi = self.rz[ipart];

        let (virold, uold) = self.epart(ib, xi, yi, zi, Some(ipart));
        let (virnew, unew) = self.epart(ib, rxn, ryn, rzn, Some(ipart));

        let laccept = accept(&mut self.rng, (-self.beta * (unew - uold)).exp());

        av[1] += 1.0;

        // Accept or reject.
        if laccept {
            av[0] += 1.0;

            self.etotal[ib] += unew - uold;
            self.vtotal[ib] += virnew - virold;

            self.rx[ipart] = rxn;
            self.ry[ipart] = ryn;
            self.rz[ipart] = rzn;
        }
    }
}

#[cfg(test)]
mod tests {
    use crate::system::testing::test_system;

    /// Fill etotal/vtotal from a fresh etot calculation.
    fn refresh(sys: &mut crate::system::System) {
        for b in 0..2 {
            let (v, e) = sys.etot(b);
            sys.vtotal[b] = v;
            sys.etotal[b] = e;
        }
    }

    #[test]
    fn zero_particles_is_a_no_op() {
        let mut s = test_system(0, 8.0, 1.0, 1);
        let mut av = [0.0; 2];
        s.move_particle(&mut av, 0.5);
        assert_eq!(av, [0.0, 0.0]);
    }

    #[test]
    fn zero_delta_changes_nothing() {
        let mut s = test_system(8, 8.0, 0.7, 1);
        refresh(&mut s);
        let before = (s.rx.clone(), s.ry.clone(), s.rz.clone());
        let etotal = s.etotal;
        let mut av = [0.0; 2];
        for _ in 0..50 {
            s.move_particle(&mut av, 0.0);
        }
        assert_eq!(av, [50.0, 50.0]); // factor exp(0) = 1 is always accepted
        assert_eq!(s.rx, before.0);
        assert_eq!(s.ry, before.1);
        assert_eq!(s.rz, before.2);
        assert_eq!(s.etotal, etotal);
    }

    #[test]
    fn bookkeeping_stays_consistent() {
        let mut s = test_system(10, 8.0, 0.7, 42);
        refresh(&mut s);
        let mut av = [0.0; 2];
        for _ in 0..500 {
            s.move_particle(&mut av, 0.5);
        }
        assert_eq!(av[1], 500.0);
        assert!(av[0] > 0.0);
        // Incrementally updated energies must match a full recomputation.
        let (v, e) = s.etot(0);
        assert!(
            (e - s.etotal[0]).abs() < 1e-8 * (1.0 + e.abs()),
            "etotal {} vs recomputed {e}",
            s.etotal[0]
        );
        assert!(
            (v - s.vtotal[0]).abs() < 1e-8 * (1.0 + v.abs()),
            "vtotal {} vs recomputed {v}",
            s.vtotal[0]
        );
        // Coordinates stay inside the box.
        for i in 0..s.npart {
            assert!((0.0..=s.box_[0]).contains(&s.rx[i]));
            assert!((0.0..=s.box_[0]).contains(&s.ry[i]));
            assert!((0.0..=s.box_[0]).contains(&s.rz[i]));
        }
    }

    #[test]
    fn attempts_counter_counts_every_call() {
        let mut s = test_system(4, 8.0, 0.7, 9);
        let mut av = [0.0; 2];
        for n in 1..=100 {
            s.move_particle(&mut av, 2.0);
            assert_eq!(av[1], n as f64);
        }
    }
}
