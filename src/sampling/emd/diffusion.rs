//! The mean squared displacements of self-diffusion and of the Onsager
//! coefficients of box 1 (OCTP `fix ordern diffusivity`; Jamali et al.,
//! J. Chem. Theory Comput. 14, 2667 (2018)), over the lags of the
//! order-n correlator ([`super::order_n`]) on the unwrapped positions.
//! Per lag `t` and species `a`, `b`:
//!
//! ```text
//! msd_a(t)       = < sum_{k in a} |r_k(t) - r_k(0)|^2 > / N_a
//! onsager_ab(t)  = < (sum_{k in a} dr_k(t)) . (sum_{l in b} dr_l(t)) > / N
//! ```
//!
//! with `N_a` the particles of species `a` and `N` all particles. In
//! the diffusive regime both grow linearly in `t`: the self-diffusion
//! coefficient is `D_a = slope(msd_a) / 6` and the Onsager coefficient
//! `Lambda_ab = slope(onsager_ab) / 6`, from which the Maxwell-Stefan
//! diffusivities of a mixture follow. A pure component's
//! `onsager_aa` is the displacement of the centre of mass, zero while
//! the total momentum is.

use super::order_n::OrderN;
use crate::io::table::Table;
use crate::sampling::Sampler;
use crate::system::{Ensemble, dot, norm2};

/// The order-n displacement correlations of box 1.
pub struct Diffusion {
    order: OrderN<Vec<[f64; 3]>>,
    /// The species of every particle and the particles per species.
    species: Vec<usize>,
    npart: Vec<usize>,
    names: Vec<String>,
    /// The time between two samples in fs.
    interval: f64,
    /// Per block and element: per species the summed `|dr|^2`, per
    /// species pair `a * nspecies + b` the summed product of the
    /// species' displacement sums.
    self_sums: Vec<Vec<Vec<f64>>>,
    cross_sums: Vec<Vec<Vec<f64>>>,
    /// The unwrapped positions of the sample being taken.
    current: Vec<[f64; 3]>,
}

impl Diffusion {
    /// The correlations of box 1 with `blocks` blocks of `elements`
    /// elements, one sample every `interval` fs.
    pub fn new(ens: &Ensemble, blocks: usize, elements: usize, interval: f64) -> Diffusion {
        let sys = &ens.systems[0];
        let nspecies = ens.components.len();
        let species: Vec<usize> = sys
            .particles
            .iter()
            .map(crate::system::ParticleRef::species)
            .collect();
        let mut npart = vec![0; nspecies];
        for &s in &species {
            npart[s] += 1;
        }
        Diffusion {
            order: OrderN::new(blocks, elements),
            npart,
            names: ens.component_names(),
            interval,
            self_sums: vec![vec![vec![0.0; nspecies]; elements]; blocks],
            cross_sums: vec![vec![vec![0.0; nspecies * nspecies]; elements]; blocks],
            current: vec![[0.0; 3]; species.len()],
            species,
        }
    }

    /// One row per lag: `time_fs`, the `correlations` behind it, per
    /// species `msd_<name>_A2`, per species pair `a <= b`
    /// `onsager_<a>_<b>_A2`.
    pub fn table(&self) -> Table {
        let nspecies = self.npart.len();
        let mut names = vec!["time_fs".to_string(), "correlations".to_string()];
        names.extend(self.names.iter().map(|n| format!("msd_{n}_A2")));
        for a in 0..nspecies {
            for b in a..nspecies {
                names.push(format!("onsager_{}_{}_A2", self.names[a], self.names[b]));
            }
        }
        let total = self.species.len().max(1) as f64;
        let mut table = Table::new(&names, &["correlations"]);
        for (i, j, lag, n) in self.order.lags() {
            let mut row = vec![lag as f64 * self.interval, n];
            row.extend(
                self.self_sums[i][j]
                    .iter()
                    .zip(&self.npart)
                    .map(|(sum, &na)| sum / (n * na.max(1) as f64)),
            );
            for a in 0..nspecies {
                for b in a..nspecies {
                    row.push(self.cross_sums[i][j][a * nspecies + b] / (n * total));
                }
            }
            table.push_row(&row);
        }
        table
    }
}

impl Sampler for Diffusion {
    /// Add the current positions (unwrapped) to the correlators.
    fn sample(&mut self, ens: &mut Ensemble) {
        let sys = &ens.systems[0];
        let bl = sys.box_.length();
        for (r, p) in self.current.iter_mut().zip(sys.particles.iter()) {
            *r = p.unwrapped(bl);
        }
        let nspecies = self.npart.len();
        let Diffusion {
            order,
            species,
            self_sums,
            cross_sums,
            current,
            ..
        } = self;
        let mut sums = vec![[0.0; 3]; nspecies];
        order.sample(current, |i, j, stored| {
            sums.fill([0.0; 3]);
            let msd = &mut self_sums[i][j];
            for ((r, r0), &s) in current.iter().zip(stored).zip(species.iter()) {
                let d: [f64; 3] = std::array::from_fn(|k| r[k] - r0[k]);
                msd[s] += norm2(d);
                for (sum, dk) in sums[s].iter_mut().zip(d) {
                    *sum += dk;
                }
            }
            let cross = &mut cross_sums[i][j];
            // The table reads the pairs a <= b.
            for a in 0..nspecies {
                for b in a..nspecies {
                    cross[a * nspecies + b] += dot(sums[a], sums[b]);
                }
            }
        });
    }

    fn tables(&self, _ens: &Ensemble) -> Vec<(&'static str, Table)> {
        vec![("diffusion", self.table())]
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::neighbors::MD_SKIN;
    use crate::system::testing::{argon, assert_close, ensemble, xenon};

    /// Two species, two particles each; species 0 moves along x at
    /// `v0`, species 1 along y at `v1` (A per sample), by hand.
    fn drifting(v0: f64, v1: f64, samples: usize) -> (Diffusion, Ensemble) {
        let mut ens = ensemble(&[argon(), xenon()], &[&[2, 2]], 40.0, 87.3, 1);
        let mut d = Diffusion::new(&ens, 2, 4, 5.0);
        for _ in 0..samples {
            d.sample(&mut ens);
            for i in 0..ens.systems[0].npart() {
                let mut p = ens.systems[0].particles.get_mut(i);
                let step = if p.species() == 0 {
                    [v0, 0.0, 0.0]
                } else {
                    [0.0, v1, 0.0]
                };
                let mut position = p.position();
                for (x, dx) in position.iter_mut().zip(step) {
                    *x += dx;
                }
                p.move_to(position);
            }
        }
        (d, ens)
    }

    #[test]
    fn ballistic_motion_gives_the_squared_displacement_at_every_lag() {
        // Uniform motion: |dr|^2 = (v lag)^2 per particle, also across
        // the periodic boundaries (the steps add up to many boxes).
        let (v0, v1) = (3.0, 7.0);
        let (d, _) = drifting(v0, v1, 40);
        let table = d.table();
        assert_eq!(
            table.names,
            [
                "time_fs",
                "correlations",
                "msd_Ar_A2",
                "msd_Xe_A2",
                "onsager_Ar_Ar_A2",
                "onsager_Ar_Xe_A2",
                "onsager_Xe_Xe_A2"
            ]
        );
        let mut lags = Vec::new();
        for r in 0..table.rows() {
            let row: Vec<f64> = table.columns.iter().map(|c| c[r]).collect();
            let lag = row[0] / 5.0;
            lags.push(lag);
            let close = |a: f64, b: f64| (a - b).abs() < 1e-9 * (1.0 + b.abs());
            assert!(close(row[2], (v0 * lag).powi(2)), "{row:?}");
            assert!(close(row[3], (v1 * lag).powi(2)), "{row:?}");
            // Two particles each, four in all: (2 v lag)^2 / 4.
            assert!(close(row[4], (v0 * lag).powi(2)), "{row:?}");
            assert!(close(row[6], (v1 * lag).powi(2)), "{row:?}");
            // x and y displacements: no cross correlation.
            assert!(close(row[5], 0.0), "{row:?}");
        }
        assert_eq!(lags, [1.0, 2.0, 3.0, 4.0, 8.0, 12.0, 16.0]);
    }

    #[test]
    fn momentum_conservation_ties_the_onsager_coefficients_of_a_binary_mixture() {
        // Without a drift of the centre of mass, `m_Ar S_Ar = -m_Xe S_Xe`
        // for the summed displacements `S` of the two species at every
        // lag, so `m_Ar^2 onsager_Ar_Ar = m_Xe^2 onsager_Xe_Xe = -m_Ar
        // m_Xe onsager_Ar_Xe` (the binary Onsager relation behind the
        // single Maxwell-Stefan diffusivity; Krishna and Wesselingh,
        // Chem. Eng. Sci. 52, 861 (1997)). NVE dynamics of a liquid
        // argon-xenon mixture, which conserves the zero momentum the
        // velocities start with.
        let mut ens = ensemble(&[argon(), xenon()], &[&[96, 32]], 21.0, 120.0, 3);
        ens.md = true;
        ens.systems[0].md_skin = Some(MD_SKIN);
        ens.init_velocities();
        ens.systems[0].compute_forces();
        let mut d = Diffusion::new(&ens, 2, 5, 4.0);
        for _ in 0..200 {
            ens.systems[0].nve_verlet_step(4.0);
            d.sample(&mut ens);
        }
        let (m_ar, m_xe) = (ens.components[0].mass, ens.components[1].mass);
        let table = d.table();
        for r in 0..table.rows() {
            let [ar_ar, ar_xe, xe_xe] = [4, 5, 6].map(|c| table.columns[c][r]);
            assert!(ar_ar > 0.0, "lag {r}: no displacement");
            let scale = m_ar * m_ar * ar_ar;
            assert_close(m_xe * m_xe * xe_xe / scale, 1.0, 1e-8, "Xe-Xe");
            assert_close(-m_ar * m_xe * ar_xe / scale, 1.0, 1e-8, "Ar-Xe");
        }
    }
}
