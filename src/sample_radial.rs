//! Port of `FORTRAN/Source/sample_radial.f`: radial distribution function.
//!
//! The FORTRAN subroutine `Sample_Radial(Ichoise)` uses `Save`d static state;
//! here that state lives in the [`RadialSampler`] struct. The selector maps
//! onto methods: 1 -> [`RadialSampler::reset`], 2 -> [`RadialSampler::sample`],
//! 3 -> [`RadialSampler::write`].

use crate::system::Ensemble;
use std::io::Write;

/// `Parameter(Maxx = 500)`: number of bins.
pub const MAXX: usize = 500;

/// Radial distribution function accumulator (the `Save`d variables of
/// sample_radial.f: `Ggt`, `Gg(Maxx)` and `Delta`).
pub struct RadialSampler {
    /// Histogram of pair distances (`Gg`).
    gg: [f64; MAXX],
    /// Number of samples (`Ggt`).
    ggt: f64,
    /// 1 / bin size (`Delta` in sample_radial.f is 1/binsize until the
    /// write phase, where it is inverted).
    delta: f64,
}

impl RadialSampler {
    pub fn new() -> RadialSampler {
        RadialSampler {
            gg: [0.0; MAXX],
            ggt: 0.0,
            delta: 0.0,
        }
    }

    /// `Ichoise = 1`: reset the histogram; the bins cover `0..box/2`
    /// with `Maxx - 1` bins (with respect to the first system).
    pub fn reset(&mut self, ens: &Ensemble) {
        self.gg = [0.0; MAXX];
        self.ggt = 0.0;
        let hbx = 0.5 * ens.systems[0].box_.length();
        self.delta = (MAXX as f64 - 1.0) / hbx;
    }

    /// `Ichoise = 2`: histogram all pairs of the current configuration
    /// (minimum image with respect to the first system).
    pub fn sample(&mut self, ens: &Ensemble) {
        self.ggt += 1.0;

        let sys = &ens.systems[0];
        let bx = sys.box_.length();
        let hbx = 0.5 * bx;

        for i in 0..sys.npart() {
            for j in i + 1..sys.npart() {
                let mut dx = sys.particles[i].position[0] - sys.particles[j].position[0];
                let mut dy = sys.particles[i].position[1] - sys.particles[j].position[1];
                let mut dz = sys.particles[i].position[2] - sys.particles[j].position[2];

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

                let r2 = (dx * dx + dy * dy + dz * dz).sqrt();

                // Calculate in which bin this interaction is.
                // Delta = 1/binsize, Maxx = number of bins.
                if r2 < hbx {
                    let a = (r2 * self.delta) as usize;
                    self.gg[a] += 2.0;
                }
            }
        }
    }

    /// `Ichoise = 3`: write the radial distribution function to `out`.
    pub fn write(&self, ens: &Ensemble, out: &mut dyn Write) {
        let sys = &ens.systems[0];
        let npart = sys.npart() as f64;
        let ggt = 1.0 / (self.ggt * npart);
        let binsize = 1.0 / self.delta;

        let bx = sys.box_.length();
        // 16*atan(1)/3 = 4*pi/3 as in sample_radial.f.
        let norm_pref =
            16.0 * f64::atan(1.0) / 3.0 * ((npart - 1.0) / bx.powi(3)) * binsize.powi(3);

        writeln!(out, "# r[A] | g(r)").unwrap();
        for i in 1..MAXX {
            let norm = norm_pref * ((i as f64).powi(3) - ((i - 1) as f64).powi(3));
            writeln!(
                out,
                "{} {}",
                (i as f64 - 0.5) * binsize,
                self.gg[i - 1] * ggt / norm
            )
            .unwrap();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::system::testing::test_ensemble;

    #[test]
    fn reset_computes_bin_size_from_box() {
        let mut r = RadialSampler::new();
        let ens = test_ensemble(2, 8.0, 1.0, 1);
        r.reset(&ens);
        assert_eq!(r.delta, 499.0 / 4.0);
        assert_eq!(r.ggt, 0.0);
        assert_eq!(r.gg, [0.0; MAXX]);
    }

    #[test]
    fn single_pair_lands_in_expected_bin() {
        let mut r = RadialSampler::new();
        let mut ens = test_ensemble(2, 8.0, 1.0, 1);
        ens.systems[0].particles[0].position = [1.0, 1.0, 1.0];
        ens.systems[0].particles[1].position = [2.0, 1.0, 1.0]; // distance 1.0
        r.reset(&ens);
        r.sample(&ens);
        assert_eq!(r.ggt, 1.0);
        let binsize = 1.0 / r.delta;
        let a = (1.0 * r.delta) as usize;
        assert_eq!(r.gg[a], 2.0);
        // All other bins are empty.
        let total: f64 = r.gg.iter().sum();
        assert_eq!(total, 2.0);
        let _ = binsize;
    }

    #[test]
    fn pairs_at_half_the_box_length_are_ignored() {
        let mut r = RadialSampler::new();
        let mut ens = test_ensemble(2, 8.0, 1.0, 1);
        ens.systems[0].particles[0].position = [0.0; 3];
        ens.systems[0].particles[1].position = [4.0, 0.0, 0.0]; // minimum image distance 4.0 == hbx
        r.reset(&ens);
        r.sample(&ens);
        // The count condition is R2.Lt.Hbx (strictly), so this is zero.
        assert_eq!(r.gg.iter().sum::<f64>(), 0.0);
    }

    #[test]
    fn write_produces_expected_normalised_value() {
        let mut r = RadialSampler::new();
        let mut ens = test_ensemble(2, 8.0, 1.0, 1);
        ens.systems[0].particles[0].position = [1.0, 1.0, 1.0];
        ens.systems[0].particles[1].position = [2.0, 1.0, 1.0];
        r.reset(&ens);
        r.sample(&ens);

        let mut out = Vec::new();
        r.write(&ens, &mut out);
        let text = String::from_utf8(out).unwrap();
        assert!(text.starts_with("# r[A] | g(r)"));
        let lines: Vec<&str> = text
            .lines()
            .filter(|l| !l.starts_with('#'))
            .collect();
        assert_eq!(lines.len(), MAXX - 1);

        // Expected value for the bin containing r = 1.0.
        let binsize = 1.0 / r.delta;
        let a = (1.0 * r.delta) as usize;
        let norm = 16.0 * f64::atan(1.0) / 3.0 * (1.0 / 512.0) * binsize.powi(3)
            * (((a + 1) as f64).powi(3) - (a as f64).powi(3));
        let expected = 2.0 * (1.0 / (1.0 * 2.0)) / norm;

        let (r_written, g_written): (f64, f64) = {
            let mut it = lines[a].split_whitespace();
            (
                it.next().unwrap().parse().unwrap(),
                it.next().unwrap().parse().unwrap(),
            )
        };
        assert!((r_written - (a as f64 + 0.5) * binsize).abs() < 1e-12);
        assert!((g_written - expected).abs() < 1e-9 * expected.abs());

        // Bins without pairs are zero.
        let zero_line = lines[0].split_whitespace().nth(1).unwrap();
        assert_eq!(zero_line.parse::<f64>().unwrap(), 0.0);
    }
}
