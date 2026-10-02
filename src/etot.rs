//! Port of `FORTRAN/Source/etot.f`: total energy of a box.

use crate::system::System;

impl System {
    /// Compute the total energy and virial of box `ib`.
    /// Returns `(vir, upot)`.
    pub fn etot(&self, ib: usize) -> (f64, f64) {
        let mut upot = 0.0;
        let mut vir = 0.0;

        let bx = self.box_[ib];
        let hbx = 0.5 * bx;

        for i in 0..self.npart {
            if self.ibox[i] == ib {
                for j in i + 1..self.npart {
                    if self.ibox[j] == ib {
                        let mut dx = self.rx[i] - self.rx[j];
                        let mut dy = self.ry[i] - self.ry[j];
                        let mut dz = self.rz[i] - self.rz[j];

                        // Minimum image convention.
                        if dx > hbx {
                            dx -= bx;
                        } else if dx < -hbx {
                            dx += bx;
                        }
                        if dy > hbx {
                            dy -= bx;
                        } else if dy < -hbx {
                            dy += bx;
                        }
                        if dz > hbx {
                            dz -= bx;
                        } else if dz < -hbx {
                            dz += bx;
                        }

                        let mut r2 = dx * dx + dy * dy + dz * dz;

                        if r2 < self.rcutsq {
                            r2 = 1.0 / r2;
                            r2 = r2 * r2 * r2; // 1/r^6
                            upot += 4.0 * r2 * (r2 - 1.0) - self.ecut;
                            vir += 48.0 * r2 * (r2 - 0.5);
                        }
                    }
                }
            }
        }

        (vir, upot)
    }
}

#[cfg(test)]
mod tests {
    use crate::system::testing::test_system;

    #[test]
    fn single_pair() {
        let mut s = test_system(2, 8.0, 1.0, 1);
        s.rx[0] = 1.0;
        s.rx[1] = 2.0;
        s.ry[0] = 1.0;
        s.ry[1] = 1.0;
        s.rz[0] = 1.0;
        s.rz[1] = 1.0;
        let (vir, upot) = s.etot(0);
        let x = 1.0f64; // r = 1: 1/r^6 = 1
        assert!((upot - (4.0 * x * (x - 1.0) - s.ecut)).abs() < 1e-12);
        assert!((vir - 48.0 * x * (x - 0.5)).abs() < 1e-12);
    }

    #[test]
    fn empty_system_has_zero_energy() {
        let s = test_system(0, 8.0, 1.0, 1);
        assert_eq!(s.etot(0), (0.0, 0.0));
        let s = test_system(1, 8.0, 1.0, 1);
        assert_eq!(s.etot(0), (0.0, 0.0));
    }

    #[test]
    fn etot_is_half_the_sum_of_epart() {
        let mut s = test_system(8, 8.0, 1.0, 5);
        // Jitter the lattice so not all distances are the same.
        for i in 0..s.npart {
            s.rx[i] += 0.13 * (i as f64 % 3.0) - 0.1;
        }
        let (vir_tot, upot_tot) = s.etot(0);
        let mut sum_u = 0.0;
        let mut sum_v = 0.0;
        for i in 0..s.npart {
            let (v, u) = s.epart(0, s.rx[i], s.ry[i], s.rz[i], Some(i));
            sum_u += u;
            sum_v += v;
        }
        assert!((upot_tot - 0.5 * sum_u).abs() < 1e-9 * (1.0 + upot_tot.abs()));
        assert!((vir_tot - 0.5 * sum_v).abs() < 1e-9 * (1.0 + vir_tot.abs()));
    }

    #[test]
    fn two_boxes_are_independent() {
        let mut s = test_system(4, 8.0, 1.0, 1);
        s.nbox = 2;
        s.npbox = [2, 2];
        s.ibox[2] = 1;
        s.ibox[3] = 1;
        // Move box-1 particles far from each other.
        s.rx[2] = 0.0;
        s.rx[3] = 7.0;
        let (_, u0) = s.etot(0);
        let (_, u1) = s.etot(1);
        // Both boxes contain one close pair; energies must match.
        assert!((u0 - u1).abs() < 1e-9 * (1.0 + u0.abs()));
        // And the box-1 pair is far: negligible energy.
        assert!(u1.abs() < 1e-3);
    }
}
