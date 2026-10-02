//! Port of `FORTRAN/Source/init.f`: generate an initial configuration.

use crate::accept::accept;
use crate::selectint::selectint;
use crate::system::System;

impl System {
    /// Generate an initial configuration: random particle positions
    /// followed by Monte Carlo displacements to remove initial overlaps
    /// (FORTRAN `Subroutine Init`).
    pub fn init(&mut self) {
        // Fraction of the total volume of box 1.
        let fac = self.box_[0].powi(3) / (self.box_[0].powi(3) + self.box_[1].powi(3));

        self.npbox = [0, 0];

        // Generate random coordinates and place particles in a box.
        for i in 0..self.npart {
            self.ibox[i] = if self.nbox == 1 {
                0
            } else if self.random() < fac {
                0
            } else {
                1
            };

            let b = self.ibox[i];
            self.npbox[b] += 1;

            self.rx[i] = self.box_[b] * self.random();
            self.ry[i] = self.box_[b] * self.random();
            self.rz[i] = self.box_[b] * self.random();
        }

        // Monte Carlo displacements to remove initial overlaps.
        // Note: like init.f, these moves are accepted with
        // exp(-0.5*(Unew-Uold)) (temperature 2).
        for _ in 0..self.npart * 50 {
            let ipart = selectint(&mut self.rng, self.npart);
            let ib = self.ibox[ipart];

            let mut rxn = self.rx[ipart] + self.random() - 0.5;
            let mut ryn = self.ry[ipart] + self.random() - 0.5;
            let mut rzn = self.rz[ipart] + self.random() - 0.5;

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

            let (_virold, uold) = self.epart(ib, xi, yi, zi, Some(ipart));
            let (_virnew, unew) = self.epart(ib, rxn, ryn, rzn, Some(ipart));

            let laccept = accept(&mut self.rng, (-0.5 * (unew - uold)).exp());

            if laccept {
                self.rx[ipart] = rxn;
                self.ry[ipart] = ryn;
                self.rz[ipart] = rzn;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use crate::system::testing::test_system;
    use crate::system::System;

    #[test]
    fn single_box_places_all_particles_in_box_zero() {
        let mut s = test_system(27, 8.0, 1.0, 42);
        s.rx.fill(0.0); // forget the lattice: init overwrites everything
        s.init();
        assert_eq!(s.npbox, [27, 0]);
        for i in 0..s.npart {
            assert_eq!(s.ibox[i], 0);
            assert!((0.0..=8.0).contains(&s.rx[i]), "rx[{}]={}", i, s.rx[i]);
            assert!((0.0..=8.0).contains(&s.ry[i]));
            assert!((0.0..=8.0).contains(&s.rz[i]));
        }
    }

    #[test]
    fn two_boxes_split_the_particles() {
        let mut s = test_system(40, 8.0, 1.0, 7);
        s.nbox = 2;
        s.init();
        assert_eq!(s.npbox[0] + s.npbox[1], 40);
        let mut dd = [0usize; 2];
        for i in 0..s.npart {
            assert!(s.ibox[i] < 2);
            dd[s.ibox[i]] += 1;
            let b = s.ibox[i];
            assert!((0.0..=8.0).contains(&s.rx[i]));
            let _ = b;
        }
        assert_eq!(dd, s.npbox);
        // Both boxes are roughly equally likely (equal sizes).
        assert!(s.npbox[0] > 0 && s.npbox[1] > 0);
    }

    #[test]
    fn deterministic_for_fixed_seed() {
        let mut a = test_system(8, 8.0, 1.0, 99);
        let mut b = test_system(8, 8.0, 1.0, 99);
        a.init();
        b.init();
        assert_eq!(a.rx, b.rx);
        assert_eq!(a.ry, b.ry);
        assert_eq!(a.rz, b.rz);
        assert_eq!(a.ibox, b.ibox);
        assert_eq!(a.npbox, b.npbox);
    }

    #[test]
    fn overlaps_are_reduced_by_the_equilibration_moves() {
        let mut s = test_system(32, 8.0, 1.0, 42);
        s.init();
        // After 50*Npart equilibration moves at effective temperature 2,
        // no two particles may sit on top of each other.
        for i in 0..s.npart {
            for j in i + 1..s.npart {
                let d2 = (s.rx[i] - s.rx[j]).powi(2)
                    + (s.ry[i] - s.ry[j]).powi(2)
                    + (s.rz[i] - s.rz[j]).powi(2);
                assert!(d2 > 0.25, "particles {i} and {j} overlap");
            }
        }
    }

    #[test]
    fn empty_system_initializes_cleanly() {
        let mut s = System::new(1, 1.0, 1);
        s.set_lj_cutoff();
        s.box_ = [8.0, 8.0];
        s.npart = 0;
        s.init();
        assert_eq!(s.npart, 0);
        assert_eq!(s.npbox, [0, 0]);
    }
}
