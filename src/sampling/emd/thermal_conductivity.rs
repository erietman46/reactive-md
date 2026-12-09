//! The thermal conductivity of box 1 from the Einstein-Helfand form of
//! its Green-Kubo integral ([`super::helfand`]), as the viscosity
//! ([`super::Viscosity`]). With `J = V j_q` the extensive heat current
//! of `crate::md::heat_current` (the microscopic heat flux times the
//! volume) and its Helfand moment `G(t) = int_0^t J dt'`,
//!
//! ```text
//! lambda = 1 / (3 V kB T^2) int_0^inf <J(t) . J(0)> dt
//!        = lim_{t -> inf} 1 / (2 V kB T^2 t) < (G_a(t) - G_a(0))^2 >,
//! ```
//!
//! averaged over the three components `a = x, y, z`. The table holds
//! `kB <dG^2> / (2 V T^2)` per lag (energies in Kelvin: the real moment
//! is `kB G`), whose slope in its linear regime is the conductivity, and
//! the running conductivity, that over the lag, which approaches the
//! slope as `1 / t`. The heat current decorrelates within a few hundred
//! fs in a simple liquid: the samples must lie well within that, as the
//! moments are trapezoidal integrals of the sampled currents.
//!
//! **Point particles** take the heat current of the pairs
//! (`System::md_heat_current`, a pass over the pairs per sample); a
//! mixture is refused, its heat current
//! needs the partial enthalpies of its components. **Rigid molecules**
//! take the molecular heat current of `AnchorForces::heat_current` (the
//! derivation, with the constraint forces, is in
//! `crate::md::heat_current`). The thermostat of an NVT run acts on the
//! energy itself: prefer NVE production, as the examples do.

use super::helfand::HelfandMoments;
use crate::io::table::Table;
use crate::sampling::Sampler;
use crate::system::Ensemble;
use crate::units;

/// The order-n correlations of the Helfand moments of the heat current
/// of box 1.
pub struct ThermalConductivity {
    moments: HelfandMoments<3>,
    /// The volume of the box in Angstrom^3 (NVE or NVT: fixed).
    volume: f64,
    /// The dimer current and its coupling to the heat current (rigid
    /// molecules with `Sampling.Clusters`): the Onsager split of the
    /// conductivity into its frozen and reactive parts.
    pub dimers: Option<DimerFlux>,
}

/// The weight of the dimer moment in the combined moment
/// `G_e + CROSS_WEIGHT G_d` (Kelvin), whose mean square less those of the
/// two gives their cross correlation.
const CROSS_WEIGHT: f64 = 1.0e3;

/// The Helfand moments of the dimer current `J_d = sum over dimers of the
/// centre-of-mass velocity of the dimer` (Angstrom / fs; the number
/// current of the dimers in the frame of zero total momentum) and of
/// `J_e + CROSS_WEIGHT J_d`, for the Onsager coefficients `L_dd` and
/// `L_ed`.
pub struct DimerFlux {
    /// The bond cut-off of the dimers in Angstrom (`Clusters.BondCutoff`).
    pub bond_cutoff: f64,
    /// The chemical bond criterion in Kelvin (`Clusters.BondEnergy`).
    pub bond_energy: Option<f64>,
    dimer: HelfandMoments<3>,
    combined: HelfandMoments<3>,
}

impl DimerFlux {
    pub fn new(bond_cutoff: f64, blocks: usize, elements: usize, interval: f64) -> DimerFlux {
        DimerFlux {
            bond_cutoff,
            bond_energy: None,
            dimer: HelfandMoments::new(blocks, elements, interval),
            combined: HelfandMoments::new(blocks, elements, interval),
        }
    }
}

impl ThermalConductivity {
    /// The correlations of a box of `volume` Angstrom^3 with `blocks`
    /// blocks of `elements` elements, one sample every `interval` fs.
    pub fn new(volume: f64, blocks: usize, elements: usize, interval: f64) -> ThermalConductivity {
        ThermalConductivity {
            moments: HelfandMoments::new(blocks, elements, interval),
            volume,
            dimers: None,
        }
    }

    /// Also sample the dimer current of the hard dimers of `bond_cutoff`
    /// Angstrom (see [`ThermalConductivity::add_coupled`]).
    #[must_use]
    pub fn with_dimer_flux(
        mut self,
        bond_cutoff: f64,
        blocks: usize,
        elements: usize,
        interval: f64,
    ) -> Self {
        self.dimers = Some(DimerFlux::new(bond_cutoff, blocks, elements, interval));
        self
    }

    /// Take the sample of the heat current `current` and the dimer current
    /// `dimer_current` (Angstrom / fs).
    pub fn add_coupled(&mut self, current: [f64; 3], dimer_current: [f64; 3], temperature: f64) {
        self.moments.add(current, temperature);
        if let Some(d) = &mut self.dimers {
            d.dimer.add(dimer_current, temperature);
            let combined = std::array::from_fn(|a| current[a] + CROSS_WEIGHT * dimer_current[a]);
            d.combined.add(combined, temperature);
        }
    }

    /// The samples taken.
    pub fn samples(&self) -> usize {
        self.moments.samples()
    }

    /// Take the sample of the extensive heat current `current` (Kelvin
    /// Angstrom / fs) at the instantaneous temperature `temperature`
    /// (Kelvin).
    pub fn add(&mut self, current: [f64; 3], temperature: f64) {
        self.moments.add(current, temperature);
    }

    /// One row per lag: `time_fs`, the `correlations` behind it,
    /// `einstein_W_per_m_K_fs` (`kB <dG^2> / (2 V T^2)` averaged over the
    /// three components, whose slope is the conductivity) and the running
    /// conductivity `thermal_conductivity_W_per_m_K` (that over the lag).
    /// `T` is the mean temperature of the samples.
    pub fn table(&self) -> Table {
        let names = [
            "time_fs",
            "correlations",
            "einstein_W_per_m_K_fs",
            "thermal_conductivity_W_per_m_K",
        ];
        let temperature = self.moments.mean_temperature();
        // <dG^2> / (V T^2) is in Kelvin^2 Angstrom^2 / (Angstrom^3
        // Kelvin^2) with G in Kelvin Angstrom; times kB it is J / (K m)
        // per Angstrom, a conductivity times seconds: in W/(m K) fs.
        let to_w_per_m_k_fs = units::KB / (units::ANGSTROM * units::FS);
        let scale = to_w_per_m_k_fs / (2.0 * self.volume * temperature * temperature);
        let Some(d) = &self.dimers else {
            let mut table = Table::new(&names, &["correlations"]);
            for (time, n, msd) in self.moments.mean_squared_moments() {
                let einstein = scale * msd;
                table.push_row(&[time, n, einstein, einstein / time]);
            }
            return table;
        };
        // With the dimer current: the mean squared dimer moment <dG_d^2>
        // (Angstrom^2, per component) and the cross moment <dG_e dG_d>
        // (Kelvin Angstrom^2), from which, with the slopes s_ee, s_ed and
        // s_dd, the frozen conductivity is lambda (1 - s_ed^2 / (s_ee
        // s_dd)) (Onsager: lambda_J=0 = (L_ee - L_ed^2 / L_dd) / T^2).
        let names = [
            "time_fs",
            "correlations",
            "einstein_W_per_m_K_fs",
            "thermal_conductivity_W_per_m_K",
            "dimer_moment_A2",
            "cross_moment_K_A2",
            "frozen_thermal_conductivity_W_per_m_K",
        ];
        let mut table = Table::new(&names, &["correlations"]);
        let ee = self.moments.mean_squared_moments();
        let dd = d.dimer.mean_squared_moments();
        let cc = d.combined.mean_squared_moments();
        for ((&(time, n, e), &(_, _, dm)), &(_, _, c)) in ee.iter().zip(&dd).zip(&cc) {
            let cross = (c - e - CROSS_WEIGHT * CROSS_WEIGHT * dm) / (2.0 * CROSS_WEIGHT);
            let einstein = scale * e;
            let frozen = if dm > 0.0 {
                scale * (e - cross * cross / dm)
            } else {
                f64::NAN
            };
            table.push_row(&[time, n, einstein, einstein / time, dm, cross, frozen / time]);
        }
        table
    }
}

impl Sampler for ThermalConductivity {
    /// Add the heat current of box 1 (a pass over the pairs) and its
    /// temperature.
    fn sample(&mut self, ens: &mut Ensemble) {
        let sys = &ens.systems[0];
        self.add(sys.md_heat_current(), sys.temperature());
    }

    fn tables(&self, _ens: &Ensemble) -> Vec<(&'static str, Table)> {
        vec![("thermal_conductivity", self.table())]
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::random::standard_normal;
    use rand_mt::Mt;

    #[test]
    fn an_ornstein_uhlenbeck_heat_current_gives_its_green_kubo_conductivity() {
        // Three independent Ornstein-Uhlenbeck components of variance s2
        // (K A / fs)^2 and correlation time tau: the Green-Kubo integral
        // of one is s2 tau, so lambda = s2 tau / (V kB T^2) in energies
        // of Kelvin, i.e. kB s2 tau / (V T^2) in SI. The slope of the
        // table's moment between 10 and 20 tau within 10% of it, and the
        // running conductivity at 20 tau within 15% (it approaches the
        // slope as 1 / t: 1 - tau / t short of it).
        let (s2, tau, dt) = (2.5e4_f64, 100.0_f64, 5.0_f64);
        let (volume, temperature) = (15_000.0, 90.0);
        let decay = (-dt / tau).exp();
        let kick = (s2 * (1.0 - decay * decay)).sqrt();
        let mut rng = Mt::new(5);
        let mut j: [f64; 3] = std::array::from_fn(|_| s2.sqrt() * standard_normal(&mut rng));
        let mut lambda = ThermalConductivity::new(volume, 3, 20, dt);
        for _ in 0..300_000 {
            lambda.add(j, temperature);
            for x in &mut j {
                *x = decay * *x + kick * standard_normal(&mut rng);
            }
        }
        let table = lambda.table();
        assert_eq!(
            table.names,
            [
                "time_fs",
                "correlations",
                "einstein_W_per_m_K_fs",
                "thermal_conductivity_W_per_m_K"
            ]
        );
        let at = |t: f64, column: usize| {
            let row = (0..table.rows())
                .find(|&r| table.columns[0][r] == t)
                .unwrap();
            table.columns[column][row]
        };
        let expected = units::KB * s2 * tau
            / (volume * temperature * temperature)
            / (units::ANGSTROM * units::FS);
        let slope = (at(2000.0, 2) - at(1000.0, 2)) / 1000.0;
        assert!(
            (slope / expected - 1.0).abs() < 0.1,
            "{slope} vs {expected}"
        );
        let running = at(2000.0, 3);
        assert!(
            (running / (expected * (1.0 - tau / 2000.0)) - 1.0).abs() < 0.15,
            "{running} vs {expected}"
        );
    }
}
