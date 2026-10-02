//! Port of `FORTRAN/Source/sample.f`: sample simple averages.
//!
//! The FORTRAN subroutine `Sample(Ic, Iensemble)` uses a `Save`d block of
//! static state; here that state lives in the [`Sampler`] struct. The `Ic`
//! selector maps onto methods:
//!
//! - `Ic = 1` -> [`Sampler::reset`]
//! - `Ic = 2` -> [`Sampler::sample`]
//! - `Ic = 3` -> [`Sampler::sample_mu`]
//! - `Ic = 4` -> [`Sampler::write`]

use crate::fortran_io::fmt_e20;
use crate::system::System;
use std::io::Write;

/// `Parameter (Maxbin = 2000)`
pub const MAXBIN: usize = 2000;
/// `Parameter (Delta = 0.001d0)` (bin size of the density histogram)
pub const DELTA: f64 = 0.001;
/// `Parameter (Idelta = 1.0d0/Delta)`
pub const IDELTA: f64 = 1.0 / DELTA;

/// Accumulators for the simple averages (the `Save`d variables of sample.f).
pub struct Sampler {
    /// Running sums, `av1[k][j]` with `k`: 0 = E, 1 = P, 2 = Rho, 3 = V,
    /// 4 = N, and `j` the box (FORTRAN `Av1(5,2)`).
    av1: [[f64; 2]; 5],
    /// Number of samples (FORTRAN `Av2`).
    av2: f64,
    /// Widom insertion sums per box (FORTRAN `Avmu1(2)`).
    avmu1: [f64; 2],
    /// Number of Widom insertions per box (FORTRAN `Avmu2(2)`).
    avmu2: [f64; 2],
    /// Density histogram (FORTRAN `Avrho1(Maxbin,2)`).
    avrho1: [[f64; MAXBIN]; 2],
    /// Number of density samples (FORTRAN `Avrho2`).
    avrho2: f64,
}

impl Sampler {
    pub fn new() -> Sampler {
        Sampler {
            av1: [[0.0; 2]; 5],
            av2: 0.0,
            avmu1: [0.0; 2],
            avmu2: [0.0; 2],
            avrho1: [[0.0; MAXBIN]; 2],
            avrho2: 0.0,
        }
    }

    /// `Ic = 1`: set counters to zero.
    pub fn reset(&mut self) {
        self.av2 = 0.0;
        self.avrho2 = 0.0;
        self.av1 = [[0.0; 2]; 5];
        self.avmu1 = [0.0; 2];
        self.avmu2 = [0.0; 2];
        self.avrho1 = [[0.0; MAXBIN]; 2];
    }

    /// `Ic = 2`: sample ensemble averages.
    pub fn sample(&mut self, sys: &System, iensemble: usize) {
        self.av2 += 1.0;

        for j in 0..2 {
            self.av1[0][j] += sys.etotal[j];
            if iensemble != 3 {
                self.av1[1][j] += sys.npbox[j] as f64 / (sys.beta * sys.box_[j].powi(3))
                    + sys.vtotal[j] / (3.0 * sys.box_[j].powi(3));
            }
            self.av1[2][j] += sys.npbox[j] as f64 / sys.box_[j].powi(3);
            self.av1[3][j] += sys.box_[j].powi(3);
            self.av1[4][j] += sys.npbox[j] as f64;
        }
    }

    /// `Ic = 3`: sample the chemical potential (Widom insertions) and,
    /// for the NpT and Gibbs ensembles, the density distribution.
    pub fn sample_mu(&mut self, sys: &mut System, iensemble: usize) {
        // Sample chemical potential.
        if iensemble != 3 {
            let nb = if iensemble == 4 { 2 } else { 1 };
            for j in 0..nb {
                for _ in 0..sys.npart {
                    let xi = sys.random() * sys.box_[j];
                    let yi = sys.random() * sys.box_[j];
                    let zi = sys.random() * sys.box_[j];

                    let (_vir, up) = sys.epart(j, xi, yi, zi, None);

                    self.avmu1[j] += sys.box_[j].powi(3) / ((sys.npbox[j] + 1) as f64)
                        * (-sys.beta * up).exp();
                    self.avmu2[j] += 1.0;
                }
            }
        }

        // Sample density distribution.
        if iensemble == 4 || iensemble == 2 {
            self.avrho2 += 1.0;

            for j in 0..sys.nbox {
                let rho = sys.npbox[j] as f64 / sys.box_[j].powi(3);
                let i = (IDELTA * rho) as usize;
                if i < MAXBIN {
                    self.avrho1[j][i] += 1.0;
                }
            }
        }
    }

    /// `Ic = 4`: write the averages to `out` and, for the NpT and Gibbs
    /// ensembles, the density histogram to `rho_out`.
    pub fn write(
        &self,
        sys: &System,
        iensemble: usize,
        out: &mut dyn Write,
        mut rho_out: Option<&mut dyn Write>,
    ) {
        let av2 = self.av2;
        writeln!(out).unwrap();
        writeln!(out).unwrap();
        writeln!(out, "Averages Box 1").unwrap();
        writeln!(out).unwrap();
        writeln!(out, "<E>                  : {}", self.av1[0][0] / av2).unwrap();
        if iensemble != 3 {
            writeln!(out, "<P>                  : {}", self.av1[1][0] / av2).unwrap();
        }
        writeln!(out, "<Rho>                : {}", self.av1[2][0] / av2).unwrap();
        writeln!(out, "<V>                  : {}", self.av1[3][0] / av2).unwrap();
        writeln!(out, "<N>                  : {}", self.av1[4][0] / av2).unwrap();
        if iensemble != 3 {
            writeln!(
                out,
                "<Mu> (Widom)         : {}",
                -(self.avmu1[0] / self.avmu2[0]).ln() / sys.beta
            )
            .unwrap();
            writeln!(
                out,
                "<Mu>_Excess (Widom)  : {}",
                -(self.avmu1[0] / self.avmu2[0]).ln() / sys.beta
                    - (self.av1[2][0] / av2).ln() / sys.beta
            )
            .unwrap();
            writeln!(
                out,
                "<Mu>_IG              : {}",
                (self.av1[2][0] / av2).ln() / sys.beta
            )
            .unwrap();
        }
        writeln!(out).unwrap();
        writeln!(out).unwrap();

        if iensemble == 4 {
            writeln!(out, "Averages Box 2").unwrap();
            writeln!(out).unwrap();
            writeln!(out, "<E>                  : {}", self.av1[0][1] / av2).unwrap();
            writeln!(out, "<P>                  : {}", self.av1[1][1] / av2).unwrap();
            writeln!(out, "<Rho>                : {}", self.av1[2][1] / av2).unwrap();
            writeln!(out, "<V>                  : {}", self.av1[3][1] / av2).unwrap();
            writeln!(out, "<N>                  : {}", self.av1[4][1] / av2).unwrap();
            writeln!(
                out,
                "<Mu> (Widom)         : {}",
                -(self.avmu1[1] / self.avmu2[1]).ln() / sys.beta
            )
            .unwrap();
            writeln!(
                out,
                "<Mu>_Excess (Widom)  : {}",
                -(self.avmu1[1] / self.avmu2[1]).ln() / sys.beta
                    - (self.av1[2][1] / av2).ln() / sys.beta
            )
            .unwrap();
            writeln!(
                out,
                "<Mu>_IG              : {}",
                (self.av1[2][1] / av2).ln() / sys.beta
            )
            .unwrap();
            writeln!(out).unwrap();
            writeln!(out).unwrap();
        }

        if iensemble == 4 || iensemble == 2 {
            if let Some(rho) = rho_out.as_deref_mut() {
                for i in 0..MAXBIN {
                    writeln!(
                        rho,
                        "{}{}{}",
                        fmt_e20((i as f64 + 0.5) * DELTA),
                        fmt_e20(self.avrho1[0][i] / self.avrho2),
                        fmt_e20(self.avrho1[1][i] / self.avrho2)
                    )
                    .unwrap();
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::system::testing::test_system;

    #[test]
    fn reset_zeroes_all_counters() {
        let mut s = Sampler::new();
        let sys = test_system(4, 8.0, 1.0, 1);
        s.sample(&sys, 1);
        s.sample_mu(&mut test_system(4, 8.0, 1.0, 1), 2);
        s.reset();
        s.write(&sys, 2, &mut std::io::sink(), Some(&mut std::io::sink()));
        // Nothing panicked and the counters are zero again.
        assert_eq!(s.av2, 0.0);
        assert_eq!(s.avrho2, 0.0);
        assert_eq!(s.av1, [[0.0; 2]; 5]);
    }

    #[test]
    fn sample_accumulates_ensemble_averages() {
        let mut s = Sampler::new();
        let mut sys = test_system(4, 8.0, 2.0, 1);
        sys.npbox = [4, 0];
        let e = [sys.etotal[0], 0.0];
        for k in 1..=10 {
            s.sample(&sys, 1);
            assert_eq!(s.av2, k as f64);
        }
        assert!((s.av1[0][0] - 10.0 * e[0]).abs() < 1e-12);
        assert_eq!(s.av1[4][0], 40.0);
        let p = 4.0 / (sys.beta * 512.0) + sys.vtotal[0] / (3.0 * 512.0);
        assert!((s.av1[1][0] - 10.0 * p).abs() < 1e-12);
        assert!((s.av1[2][0] - 10.0 * 4.0 / 512.0).abs() < 1e-12);
        assert!((s.av1[3][0] - 10.0 * 512.0).abs() < 1e-12);
    }

    #[test]
    fn pressure_is_not_sampled_in_muvt() {
        let mut s = Sampler::new();
        let sys = test_system(4, 8.0, 2.0, 1);
        s.sample(&sys, 3);
        assert_eq!(s.av1[1][0], 0.0);
        assert_eq!(s.av1[1][1], 0.0);
    }

    #[test]
    fn widom_sampling_inserts_npart_times() {
        let mut s = Sampler::new();
        let mut sys = test_system(3, 8.0, 2.0, 1);
        sys.npbox = [3, 0];
        s.sample_mu(&mut sys, 1);
        assert_eq!(s.avmu2[0], 3.0);
        assert_eq!(s.avmu2[1], 0.0);
        assert!(s.avmu1[0] > 0.0);
        assert!(s.avmu1[0].is_finite());
    }

    #[test]
    fn widom_sampling_in_gibbs_samples_both_boxes() {
        let mut s = Sampler::new();
        let mut sys = test_system(6, 8.0, 2.0, 1);
        sys.nbox = 2;
        sys.npbox = [3, 3];
        for i in 0..3 {
            sys.ibox[i] = 0;
        }
        for i in 3..6 {
            sys.ibox[i] = 1;
        }
        s.sample_mu(&mut sys, 4);
        // One insertion attempt per particle, per box.
        assert_eq!(s.avmu2[0], 6.0);
        assert_eq!(s.avmu2[1], 6.0);
    }

    #[test]
    fn density_histogram_bins_the_density() {
        let mut s = Sampler::new();
        let mut sys = test_system(4, 8.0, 2.0, 1);
        sys.nbox = 2;
        sys.npbox = [4, 0];
        s.sample_mu(&mut sys, 2);
        assert_eq!(s.avrho2, 1.0);
        let rho = 4.0 / 512.0;
        let bin = (IDELTA * rho) as usize;
        assert_eq!(s.avrho1[0][bin], 1.0);
        // All other bins empty.
        let total: f64 = s.avrho1[0].iter().sum();
        assert_eq!(total, 1.0);
    }

    #[test]
    fn write_reports_the_averages() {
        let mut s = Sampler::new();
        let mut sys = test_system(4, 8.0, 2.0, 1);
        sys.npbox = [4, 0];
        for _ in 0..5 {
            s.sample(&sys, 1);
            s.sample_mu(&mut sys, 1);
        }
        let mut out = Vec::new();
        s.write(&sys, 1, &mut out, None);
        let text = String::from_utf8(out).unwrap();
        assert!(text.contains("Averages Box 1"));
        assert!(text.contains("<E>                  : "));
        assert!(text.contains("<Mu> (Widom)"));
        assert!(!text.contains("Averages Box 2"));
    }

    #[test]
    fn write_gibbs_reports_both_boxes_and_rho_histogram() {
        let mut s = Sampler::new();
        let mut sys = test_system(8, 8.0, 2.0, 1);
        sys.nbox = 2;
        sys.npbox = [4, 4];
        for i in 4..8 {
            sys.ibox[i] = 1;
        }
        s.sample(&sys, 4);
        s.sample_mu(&mut sys, 4);
        let mut out = Vec::new();
        let mut rho = Vec::new();
        s.write(&sys, 4, &mut out, Some(&mut rho));
        let text = String::from_utf8(out).unwrap();
        assert!(text.contains("Averages Box 2"));
        let rho_text = String::from_utf8(rho).unwrap();
        let lines: Vec<&str> = rho_text.lines().collect();
        assert_eq!(lines.len(), MAXBIN);
        // First bin center is 0.5*Delta.
        assert!(lines[0].contains("0.5000000000E-03"));
        // The sampled density 4/512 = 0.0078125 lands in bin 7 (0.007..0.008).
        let fields: Vec<f64> = lines[7]
            .split_whitespace()
            .map(|t| t.parse().unwrap())
            .collect();
        assert_eq!(fields[0], 7.5e-3);
        assert_eq!(fields[1], 1.0);
    }
}
