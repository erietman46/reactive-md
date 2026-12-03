//! The shear viscosity of box 1 from the Einstein-Helfand relation,
//! over the lags of the order-n correlator ([`super::order_n`]) as in
//! RASPA (Dubbeldam, Ford, Ellis and Snurr, Mol. Simul. 35, 1084
//! (2009)). The Helfand moment of a shear stress `p` is its time
//! integral `G(t) = int_0^t p dt'`, and
//!
//! ```text
//! eta = lim_{t -> inf} V / (2 kB T t) < (G(t) - G(0))^2 >,
//! ```
//!
//! the Einstein form of the Green-Kubo integral `V / (kB T) int_0^inf
//! <p(t) p(0)> dt`. An isotropic fluid has five independent shear
//! stresses with that same integral, the components of the symmetric
//! traceless pressure tensor `Pxy, Pxz, Pyz, (Pxx - Pyy) / 2, (Pyy -
//! Pzz) / 2` ([`shear_stresses`]); the mean squared displacement is
//! averaged over the five (Daivis and Evans, J. Chem. Phys. 100, 541
//! (1994)). The trace and the isotropic tail virial drop out.
//!
//! The moments are integrated with the trapezoidal rule over the
//! samples, one every `Frequency` time steps: the interval must stay
//! well below the decay time of the stress correlation (some 100 fs in
//! a simple liquid), unlike the positions of [`super::Diffusion`],
//! which are sampled exactly. The table holds the running `eta(t)` per
//! lag; it rises to a plateau once `t` passes the decay of the
//! correlation. The slope of `V / (2 kB T) <dG^2>` between two lags of
//! the linear regime is the better estimate: `eta(t)` approaches the
//! plateau as `1 / t`.
//!
//! **Point particles** take the pressure tensor of the pairs
//! (`System::md_pressure_tensor`); a Kick potential is refused, its
//! coordination penalty has no virial tensor. **Rigid molecules** take
//! the molecular (centre-of-mass) pressure tensor `P_mol` of
//! `crate::md::pressure`, not the site one: the two differ by the time
//! derivative of a bounded quantity, so their Helfand moments differ
//! by a bounded amount and give the same viscosity, but `P_mol` holds
//! no constraint forces and its moment is the smoother. Its virial is
//! not symmetric (the site forces exert torques on the molecules); the
//! symmetric part enters, the antisymmetric one belongs to the
//! rotational viscosity.

use super::order_n::OrderN;
use crate::io::table::Table;
use crate::md::Tensor;
use crate::sampling::Sampler;
use crate::system::Ensemble;
use crate::units;

/// The number of independent shear stresses of an isotropic fluid.
const SHEARS: usize = 5;

/// The five independent shear stresses of the pressure tensor `p`: the
/// off-diagonal components of its symmetric part and the two
/// differences of its diagonal, `Pxy, Pxz, Pyz, (Pxx - Pyy) / 2, (Pyy -
/// Pzz) / 2`, each with the same Green-Kubo integral in an isotropic
/// fluid.
pub fn shear_stresses(p: &Tensor) -> [f64; SHEARS] {
    let symmetric = |a: usize, b: usize| 0.5 * (p[a][b] + p[b][a]);
    [
        symmetric(0, 1),
        symmetric(0, 2),
        symmetric(1, 2),
        0.5 * (p[0][0] - p[1][1]),
        0.5 * (p[1][1] - p[2][2]),
    ]
}

/// The order-n correlations of the Helfand moments of box 1.
pub struct Viscosity {
    order: OrderN<[f64; SHEARS]>,
    /// The volume of the box in Angstrom^3 (NVE or NVT: fixed).
    volume: f64,
    /// The time between two samples in fs.
    interval: f64,
    /// The Helfand moments in Kelvin fs / Angstrom^3.
    moments: [f64; SHEARS],
    /// The shear stresses of the last sample (none before the first).
    last: Option<[f64; SHEARS]>,
    /// The instantaneous temperatures of the samples, summed.
    temperatures: f64,
    samples: usize,
    /// Per block and element: the summed `|dG|^2` of the five moments.
    sums: Vec<Vec<f64>>,
}

impl Viscosity {
    /// The correlations of a box of `volume` Angstrom^3 with `blocks`
    /// blocks of `elements` elements, one sample every `interval` fs.
    pub fn new(volume: f64, blocks: usize, elements: usize, interval: f64) -> Viscosity {
        Viscosity {
            order: OrderN::new(blocks, elements),
            volume,
            interval,
            moments: [0.0; SHEARS],
            last: None,
            temperatures: 0.0,
            samples: 0,
            sums: vec![vec![0.0; elements]; blocks],
        }
    }

    /// The samples taken.
    pub fn samples(&self) -> usize {
        self.samples
    }

    /// Take the sample of the pressure tensor `pressure` (Kelvin /
    /// Angstrom^3) at the instantaneous temperature `temperature`
    /// (Kelvin): advance the moments by the trapezoid since the last
    /// sample and correlate them.
    pub fn add(&mut self, pressure: &Tensor, temperature: f64) {
        let stresses = shear_stresses(pressure);
        if let Some(last) = self.last {
            for ((g, p0), p1) in self.moments.iter_mut().zip(last).zip(stresses) {
                *g += 0.5 * self.interval * (p0 + p1);
            }
        }
        self.last = Some(stresses);
        self.temperatures += temperature;
        self.samples += 1;
        let Viscosity {
            order,
            moments,
            sums,
            ..
        } = self;
        order.sample(moments, |i, j, origin| {
            sums[i][j] += moments
                .iter()
                .zip(origin)
                .map(|(g, g0)| (g - g0).powi(2))
                .sum::<f64>();
        });
    }

    /// One row per lag: `time_fs`, the `correlations` behind it,
    /// `einstein_mPa_s_fs` (`V / (2 kB T) <dG^2>` averaged over the five
    /// shear stresses, whose slope is the viscosity) and the running
    /// viscosity `viscosity_mPa_s` (that over the lag). `T` is the mean
    /// temperature of the samples.
    pub fn table(&self) -> Table {
        let names = [
            "time_fs",
            "correlations",
            "einstein_mPa_s_fs",
            "viscosity_mPa_s",
        ];
        let temperature = self.temperatures / self.samples.max(1) as f64;
        // V <dG^2> / (2 T) is in Kelvin fs^2 / Angstrom^3: a pressure
        // times fs^2, in mPa s fs.
        let to_mpa_s_fs = units::kelvin_per_a3_to_pressure_pa(1.0) * units::FS * 1e3;
        let scale = self.volume / (2.0 * temperature) * to_mpa_s_fs / SHEARS as f64;
        let mut table = Table::new(&names, &["correlations"]);
        for (i, j, lag, n) in self.order.lags() {
            let time = lag as f64 * self.interval;
            let einstein = scale * self.sums[i][j] / n;
            table.push_row(&[time, n, einstein, einstein / time]);
        }
        table
    }
}

impl Sampler for Viscosity {
    /// Add the pressure tensor of box 1 (a pass over the pairs) and its
    /// temperature.
    fn sample(&mut self, ens: &mut Ensemble) {
        let sys = &ens.systems[0];
        self.add(&sys.md_pressure_tensor(), sys.temperature());
    }

    fn tables(&self, _ens: &Ensemble) -> Vec<(&'static str, Table)> {
        vec![("viscosity", self.table())]
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::random::standard_normal;
    use rand_mt::Mt;

    /// The pressure tensor whose shear stresses are `s`: the symmetric
    /// off-diagonal components and a diagonal with the two differences
    /// (`Pyy = 0`), over an arbitrary isotropic pressure `p`.
    fn tensor_of(s: [f64; SHEARS], p: f64) -> Tensor {
        [
            [p + 2.0 * s[3], s[0], s[1]],
            [s[0], p, s[2]],
            [s[1], s[2], p - 2.0 * s[4]],
        ]
    }

    /// The `einstein_mPa_s_fs` column of `v` in K fs^2 / A^3, per
    /// lag in fs: `V <dG^2> / (2 T)` undone of its unit.
    fn einstein(v: &Viscosity) -> Vec<(f64, f64)> {
        let table = v.table();
        let unit = units::kelvin_per_a3_to_pressure_pa(1.0) * units::FS * 1e3;
        (0..table.rows())
            .map(|r| (table.columns[0][r], table.columns[2][r] / unit))
            .collect()
    }

    #[test]
    fn the_shear_stresses_are_the_symmetric_traceless_components() {
        let p = [[7.0, 1.0, 2.0], [3.0, 5.0, 4.0], [6.0, 8.0, 2.0]];
        assert_eq!(shear_stresses(&p), [2.0, 4.0, 6.0, 1.0, 1.5]);
        // An isotropic pressure has no shear stress.
        let s = [0.3, -1.2, 0.7, 2.0, -0.4];
        for (x, y) in shear_stresses(&tensor_of(s, 123.0)).into_iter().zip(s) {
            assert!((x - y).abs() < 1e-12, "{x} vs {y}");
        }
    }

    #[test]
    fn a_constant_stress_gives_the_ballistic_moment_at_every_lag() {
        // dG = p t exactly (the trapezoid is exact on a constant), so
        // V <dG^2> / (2 T) = V |p|^2 t^2 / (2 T SHEARS) at every lag; the
        // table header and the lags of 2 blocks of 4 elements.
        let s = [0.5, -1.0, 2.0, 0.25, -0.75];
        let (volume, temperature, dt) = (1000.0, 100.0, 5.0);
        let mut v = Viscosity::new(volume, 2, 4, dt);
        for _ in 0..40 {
            v.add(&tensor_of(s, 3.0), temperature);
        }
        assert_eq!(
            v.table().names,
            [
                "time_fs",
                "correlations",
                "einstein_mPa_s_fs",
                "viscosity_mPa_s"
            ]
        );
        let p2: f64 = s.iter().map(|x| x * x).sum();
        let mut lags = Vec::new();
        for (t, msd) in einstein(&v) {
            lags.push(t / dt);
            let expected = volume / (2.0 * temperature) * p2 * t * t / SHEARS as f64;
            assert!(
                (msd - expected).abs() < 1e-9 * expected,
                "{t}: {msd} vs {expected}"
            );
        }
        assert_eq!(lags, [1.0, 2.0, 3.0, 4.0, 8.0, 12.0, 16.0]);
    }

    /// The expected `<dG^2>` of the trapezoidal integral over `n`
    /// intervals of `dt` of a stationary stress with the correlations
    /// `s2 q^k` at a lag of `k` samples: `dt^2 sum_ab w_a w_b s2
    /// q^|a - b|`, the end points weighing a half.
    fn trapezoid_msd(n: usize, q: f64, s2: f64, dt: f64) -> f64 {
        let w = |a: usize| if a == 0 || a == n { 0.5 } else { 1.0 };
        let mut sum = 0.0;
        for a in 0..=n {
            for b in 0..=n {
                sum += w(a) * w(b) * q.powi(a.abs_diff(b) as i32);
            }
        }
        dt * dt * s2 * sum
    }

    #[test]
    fn an_ornstein_uhlenbeck_stress_gives_its_green_kubo_integral() {
        // Five independent Ornstein-Uhlenbeck stresses of variance s2
        // and correlation time tau: <p(t) p(0)> = s2 exp(-t / tau), whose
        // Green-Kubo integral is s2 tau, so eta = V s2 tau / (kB T); the
        // continuous mean squared moment is 2 s2 tau (t - tau (1 -
        // exp(-t / tau))), its trapezoidal integral over the samples
        // [`trapezoid_msd`] (0.8% lower at one sample, the same slope to
        // 0.02%). 400 000 exact OU steps of 5 fs at tau = 100 fs: the
        // moment at the lags up to tau within 2% of the trapezoidal
        // expectation, up to 20 tau within 6% (a few standard errors),
        // and the slope between 10 and 20 tau within 10% of the
        // Green-Kubo viscosity.
        let (s2, tau, dt) = (4.0_f64, 100.0_f64, 5.0_f64);
        let (volume, temperature) = (2000.0, 120.0);
        let decay = (-dt / tau).exp();
        let kick = (s2 * (1.0 - decay * decay)).sqrt();
        let mut rng = Mt::new(11);
        let mut s: [f64; SHEARS] = std::array::from_fn(|_| s2.sqrt() * standard_normal(&mut rng));
        let mut v = Viscosity::new(volume, 3, 20, dt);
        for _ in 0..400_000 {
            v.add(&tensor_of(s, 0.0), temperature);
            for x in &mut s {
                *x = decay * *x + kick * standard_normal(&mut rng);
            }
        }
        let scale = volume / (2.0 * temperature);
        for (t, msd) in einstein(&v) {
            if t > 20.0 * tau {
                break;
            }
            let expected = scale * trapezoid_msd((t / dt) as usize, decay, s2, dt);
            let continuous = scale * 2.0 * s2 * tau * (t - tau * (1.0 - (-t / tau).exp()));
            assert!((expected / continuous - 1.0).abs() < 0.01, "lag {t} fs");
            let tolerance = if t <= tau { 0.02 } else { 0.06 };
            assert!(
                (msd / expected - 1.0).abs() < tolerance,
                "lag {t} fs: {msd} vs {expected}"
            );
        }
        // The long-time slope is the Green-Kubo viscosity V s2 tau / T,
        // here in K fs / A^3.
        let rows = einstein(&v);
        let at = |lag: f64| rows.iter().find(|r| r.0 == lag).unwrap().1;
        let slope = (at(2000.0) - at(1000.0)) / 1000.0;
        let eta = volume * s2 * tau / temperature;
        assert!((slope / eta - 1.0).abs() < 0.1, "slope {slope} vs {eta}");
    }
}
