//! The velocity autocorrelation function of box 1 and its Green-Kubo
//! self-diffusion coefficient, per species:
//!
//! ```text
//! C_a(t) = < sum_{k in a} v_k(t) . v_k(0) > / N_a,      D_a = 1/3 int_0^inf C_a(t) dt,
//! ```
//!
//! the independent check of the Einstein slope of [`super::Diffusion`]
//! (the two are the same integral: `<|dr(t)|^2> = 2 int_0^t (t - t')
//! C(t') dt'`, but the one is read off the long-time slope of the
//! displacements, the other integrates the velocities over the decay of
//! their correlation). The velocities are those of the point particles,
//! or the centre-of-mass velocities of rigid molecules.
//!
//! The lags are linear (`MaxLag` samples, an origin every
//! `OriginInterval` samples; the linear origins of
//! `crate::sampling::clusters::correlator`), as the time integral needs
//! every lag; lag 0 averages every sample. The running integral is the
//! trapezoidal rule over the lags, `D_a(t) = 1/3 int_0^t C_a dt'`, whose
//! plateau is the diffusion coefficient: it stops at the first lag
//! without a correlation (a run shorter than `MaxLag` samples). The long
//! tail of `C(t)` in a liquid (`t^(-3/2)`) makes the plateau creep up
//! slowly; take `MaxLag` some picoseconds.

use crate::io::table::Table;
use crate::sampling::Sampler;
use crate::sampling::clusters::correlator::{Correlator, Linear};
use crate::system::{Ensemble, dot, norm2};

/// The velocity autocorrelation of box 1 with linear origins.
pub struct VelocityAutocorrelation {
    correlator: Correlator<Vec<[f64; 3]>>,
    /// The species of every particle and the particles per species.
    species: Vec<usize>,
    npart: Vec<usize>,
    names: Vec<String>,
    /// The time between two samples in fs.
    interval: f64,
    /// Per lag `1..=max_lag` (bin `lag - 1`), per species: the summed
    /// `v(t) . v(0)`.
    sums: Vec<Vec<f64>>,
    /// Per species: the summed `|v|^2` of every sample (lag 0).
    zero: Vec<f64>,
    samples: usize,
    /// The velocities of the sample being taken.
    current: Vec<[f64; 3]>,
}

impl VelocityAutocorrelation {
    /// The correlation of the particles of box 1 of `ens` up to `max_lag`
    /// samples with an origin every `origin_interval` samples, one sample
    /// every `interval` fs.
    pub fn new(
        ens: &Ensemble,
        max_lag: usize,
        origin_interval: usize,
        interval: f64,
    ) -> VelocityAutocorrelation {
        let species = ens.systems[0]
            .particles
            .iter()
            .map(|p| p.species())
            .collect();
        let names = ens.component_names();
        VelocityAutocorrelation::of_species(species, names, max_lag, origin_interval, interval)
    }

    /// The correlation of velocities of the species `species` (indices
    /// into `names`), as [`VelocityAutocorrelation::new`]: the molecules
    /// of a run of rigid molecules.
    pub fn of_species(
        species: Vec<usize>,
        names: Vec<String>,
        max_lag: usize,
        origin_interval: usize,
        interval: f64,
    ) -> VelocityAutocorrelation {
        let nspecies = names.len();
        let mut npart = vec![0; nspecies];
        for &s in &species {
            npart[s] += 1;
        }
        VelocityAutocorrelation {
            correlator: Correlator::Linear(Linear::new(max_lag, origin_interval)),
            npart,
            names,
            interval,
            sums: vec![vec![0.0; nspecies]; max_lag],
            zero: vec![0.0; nspecies],
            samples: 0,
            current: vec![[0.0; 3]; species.len()],
            species,
        }
    }

    /// Take the sample of the velocities `velocities` in Angstrom/fs, one
    /// per particle in the order of the species given to the
    /// constructor.
    pub fn add(&mut self, velocities: impl IntoIterator<Item = [f64; 3]>) {
        for (v, new) in self.current.iter_mut().zip(velocities) {
            *v = new;
        }
        self.samples += 1;
        let VelocityAutocorrelation {
            correlator,
            species,
            sums,
            zero,
            current,
            ..
        } = self;
        for (v, &s) in current.iter().zip(species.iter()) {
            zero[s] += norm2(*v);
        }
        correlator.sample(current, |bin, origin| {
            let sum = &mut sums[bin];
            for ((v, v0), &s) in current.iter().zip(origin).zip(species.iter()) {
                sum[s] += dot(*v, *v0);
            }
        });
    }

    /// One row per lag from 0, shortest first, up to the first lag
    /// without a correlation: `time_fs`, `correlations` (the time origins;
    /// at lag 0 every sample), per species `vacf_<name>_A2_per_fs2` and
    /// the running Green-Kubo integral `diffusion_<name>_A2_per_fs` (1
    /// A^2/fs is 1e-5 m^2/s).
    pub fn table(&self) -> Table {
        let mut names = vec!["time_fs".to_string(), "correlations".to_string()];
        for name in &self.names {
            names.push(format!("vacf_{name}_A2_per_fs2"));
            names.push(format!("diffusion_{name}_A2_per_fs"));
        }
        let mut table = Table::new(&names, &["correlations"]);
        let per_species = |sums: &[f64], n: f64| -> Vec<f64> {
            sums.iter()
                .zip(&self.npart)
                .map(|(sum, &na)| sum / (n * na.max(1) as f64))
                .collect()
        };
        let samples = self.samples as f64;
        let mut last = per_species(&self.zero, samples);
        let mut integral = vec![0.0; last.len()];
        let push = |table: &mut Table, time: f64, n: f64, vacf: &[f64], integral: &[f64]| {
            let mut row = vec![time, n];
            for (c, d) in vacf.iter().zip(integral) {
                row.extend([*c, d / 3.0]);
            }
            table.push_row(&row);
        };
        push(&mut table, 0.0, samples, &last, &integral);
        for (expected, (bin, lag, n)) in (1..).zip(self.correlator.lags()) {
            if lag != expected {
                break;
            }
            let vacf = per_species(&self.sums[bin], n);
            for ((d, c0), c1) in integral.iter_mut().zip(&last).zip(&vacf) {
                *d += 0.5 * self.interval * (c0 + c1);
            }
            push(&mut table, lag as f64 * self.interval, n, &vacf, &integral);
            last = vacf;
        }
        table
    }
}

impl Sampler for VelocityAutocorrelation {
    /// Add the current velocities.
    fn sample(&mut self, ens: &mut Ensemble) {
        let sys = &ens.systems[0];
        self.add(sys.particles.iter().map(|p| p.velocity()));
    }

    fn tables(&self, _ens: &Ensemble) -> Vec<(&'static str, Table)> {
        vec![("velocity_autocorrelation", self.table())]
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::random::standard_normal;
    use rand_mt::Mt;

    #[test]
    fn constant_velocities_correlate_fully_and_integrate_linearly() {
        // Two species with constant velocities: C(t) = |v|^2 at every lag
        // and D(t) = |v|^2 t / 3; the lags stop where the run does.
        let names = vec!["A".to_string(), "B".to_string()];
        let mut vacf = VelocityAutocorrelation::of_species(vec![0, 1, 1], names, 10, 2, 5.0);
        let v = [[0.1, 0.0, 0.0], [0.0, 0.2, 0.0], [0.0, 0.2, 0.0]];
        for _ in 0..8 {
            vacf.add(v);
        }
        let table = vacf.table();
        assert_eq!(
            table.names,
            [
                "time_fs",
                "correlations",
                "vacf_A_A2_per_fs2",
                "diffusion_A_A2_per_fs",
                "vacf_B_A2_per_fs2",
                "diffusion_B_A2_per_fs"
            ]
        );
        // Lags 0 to 7 samples: origins at 0, 2, 4, 6.
        assert_eq!(table.rows(), 8);
        for r in 0..table.rows() {
            let t = table.columns[0][r];
            assert_eq!(t, 5.0 * r as f64);
            let close = |a: f64, b: f64| (a - b).abs() < 1e-12;
            assert!(close(table.columns[2][r], 0.01));
            assert!(close(table.columns[3][r], 0.01 * t / 3.0));
            assert!(close(table.columns[4][r], 0.04));
            assert!(close(table.columns[5][r], 0.04 * t / 3.0));
        }
        assert_eq!(table.columns[1][..3], [8.0, 4.0, 3.0]);
    }

    #[test]
    fn ornstein_uhlenbeck_velocities_give_their_diffusion_coefficient() {
        // 200 particles with independent Ornstein-Uhlenbeck velocities of
        // variance s2 per component and correlation time tau: C(t) = 3 s2
        // exp(-t / tau) and D = s2 tau. 4000 samples of 5 fs, lags to 15
        // tau: C(0) within 2%, D(15 tau) within 5% (the trapezoid adds
        // (dt / tau)^2 / 12, 0.2%).
        let (s2, tau, dt) = (1e-4_f64, 50.0_f64, 5.0_f64);
        let decay = (-dt / tau).exp();
        let kick = (s2 * (1.0 - decay * decay)).sqrt();
        let mut rng = Mt::new(3);
        let n = 200;
        let mut v: Vec<[f64; 3]> = (0..n)
            .map(|_| std::array::from_fn(|_| s2.sqrt() * standard_normal(&mut rng)))
            .collect();
        let mut vacf =
            VelocityAutocorrelation::of_species(vec![0; n], vec!["A".into()], 150, 5, dt);
        for _ in 0..4000 {
            vacf.add(v.iter().copied());
            for x in v.iter_mut().flatten() {
                *x = decay * *x + kick * standard_normal(&mut rng);
            }
        }
        let table = vacf.table();
        assert!((table.columns[2][0] / (3.0 * s2) - 1.0).abs() < 0.02);
        let d = *table.columns[3].last().unwrap();
        assert!(
            (d / (s2 * tau) - 1.0).abs() < 0.05,
            "D = {d} vs {}",
            s2 * tau
        );
    }
}
