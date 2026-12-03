//! The AVBMC moves: a molecule moved into or out of the bonded region
//! of a target, with the orientation bias of the in-move (the
//! acceptance rules and their derivation are in the module
//! documentation).

use super::{MoleculeMc, Trial};
use crate::md::MoleculeStore;
use crate::md::molecules::random_orientation;
use crate::random::{select_int, uniform};
use crate::system::{Fixed, dot, fixed_distance2, norm2};
use rand::RngExt;

/// The von Mises-Fisher directions of the in-move with the
/// concentration `kappa` (uniform for `kappa = 0`), with the constants
/// of the draw and of the density ratio computed once.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct DirectionBias {
    kappa: f64,
    /// `exp(-2 kappa)`, the low end of the inverted distribution.
    exp_minus_2kappa: f64,
    /// `2 kappa / (1 - exp(-2 kappa))`, the density ratio `B(1)` along
    /// the mean direction (1 for `kappa = 0`).
    peak: f64,
}

impl DirectionBias {
    pub(super) fn new(kappa: f64) -> DirectionBias {
        let exp_minus_2kappa = (-2.0 * kappa).exp();
        DirectionBias {
            kappa,
            exp_minus_2kappa,
            // The limit 1 of 2 kappa / (1 - exp(-2 kappa)) at kappa = 0,
            // where the formula is 0 / 0.
            peak: if kappa > 0.0 {
                2.0 * kappa / -(-2.0 * kappa).exp_m1()
            } else {
                1.0
            },
        }
    }

    /// The cosine `c` of the angle to the mean direction (one draw): the
    /// inverse of the distribution `(exp(kappa c) - exp(-kappa)) / (2
    /// sinh kappa)` of the von Mises-Fisher density, uniform in (-1, 1)
    /// for `kappa = 0`.
    fn cosine<R: RngExt + ?Sized>(&self, rng: &mut R) -> f64 {
        let u = uniform(rng);
        if self.kappa > 0.0 {
            1.0 + (u + (1.0 - u) * self.exp_minus_2kappa).ln() / self.kappa
        } else {
            2.0 * u - 1.0
        }
    }

    /// A unit vector drawn about the unit vector `mean` (two draws: the
    /// cosine, then the azimuth).
    pub(super) fn sample<R: RngExt + ?Sized>(&self, mean: [f64; 3], rng: &mut R) -> [f64; 3] {
        let c = self.cosine(rng);
        let phi = 2.0 * std::f64::consts::PI * uniform(rng);
        let (e1, e2) = orthonormal_basis(mean);
        let (sin_phi, cos_phi) = phi.sin_cos();
        let transverse = (1.0 - c * c).max(0.0).sqrt();
        std::array::from_fn(|k| c * mean[k] + transverse * (cos_phi * e1[k] + sin_phi * e2[k]))
    }

    /// `B(c)`: the density of [`DirectionBias::sample`] at the cosine `c`
    /// to the mean direction over the uniform density `1 / (4 pi)`.
    pub(super) fn density_ratio(&self, c: f64) -> f64 {
        self.peak * (self.kappa * (c - 1.0)).exp()
    }
}

/// Two unit vectors that make a right-handed orthonormal basis with the
/// unit vector `n`, without a branch on its direction (T. Duff et al.,
/// J. Comput. Graph. Tech. 6, 1 (2017)).
fn orthonormal_basis(n: [f64; 3]) -> ([f64; 3], [f64; 3]) {
    let sign = 1.0_f64.copysign(n[2]);
    let a = -1.0 / (sign + n[2]);
    let b = n[0] * n[1] * a;
    (
        [1.0 + sign * n[0] * n[0] * a, sign * b, -sign * n[0]],
        [b, sign + n[1] * n[1] * a, -n[1]],
    )
}

impl MoleculeMc {
    /// Collect the molecules in the bonded region of `j` into
    /// `self.partners`, in index order.
    fn find_partners(&mut self, store: &MoleculeStore, j: usize) {
        let mut partners = std::mem::take(&mut self.partners);
        partners.clear();
        self.for_each_candidate(store, store.cores()[j], |k| {
            if k != j && self.is_bonded(store, j, k) {
                partners.push(k);
            }
        });
        partners.sort_unstable();
        self.partners = partners;
    }

    /// The `nth` molecule (in index order) outside the bonded region of
    /// the target `j` whose partners [`MoleculeMc::find_partners`]
    /// collected: the `nth` index of `0..N` that is neither `j` nor a
    /// partner.
    fn nth_outside(&self, j: usize, nth: usize) -> usize {
        let at = self.partners.partition_point(|&k| k < j);
        let (below, above) = self.partners.split_at(at);
        // Every skipped index at or below the candidate pushes it up by
        // one; the skipped indices ascend.
        let mut k = nth;
        for &skipped in below.iter().chain([&j]).chain(above) {
            if skipped > k {
                break;
            }
            k += 1;
        }
        k
    }

    /// The bias factor `b_r b_n` of the core of `i` at the unit
    /// direction `u` from the core of `j` with the orientation `n_i`.
    fn bias_factor(&self, n_j: [f64; 3], u: [f64; 3], n_i: [f64; 3]) -> f64 {
        self.bias.density_ratio(dot(u, n_j)) * self.bias.density_ratio(-dot(u, n_i))
    }

    /// The target and the counts `(j, N_in, N_out)` of an AVBMC move,
    /// with the partners of `j` collected; `None` with fewer than two
    /// molecules.
    fn target<R: RngExt + ?Sized>(
        &mut self,
        store: &MoleculeStore,
        rng: &mut R,
    ) -> Option<(usize, usize, usize)> {
        let n = store.len();
        if n < 2 {
            return None;
        }
        let j = select_int(rng, n);
        self.find_partners(store, j);
        let n_in = self.partners.len();
        Some((j, n_in, n - 1 - n_in))
    }

    /// Move a molecule outside the bonded region of a random target into
    /// it: the core at the biased direction from the core of the target,
    /// uniform in volume, the orientation biased to face the target.
    pub fn move_in<R: RngExt + ?Sized>(&mut self, store: &mut MoleculeStore, rng: &mut R) {
        let Some((j, n_in, n_out)) = self.target(store, rng) else {
            return;
        };
        if n_out == 0 {
            self.avbmc_in.record(false);
            return;
        }
        let i = self.nth_outside(j, select_int(rng, n_out));
        let n_j = store.orientation(j);
        let u = self.bias.sample(n_j, rng);
        // U^(1/3) < 1 - 1e-11, so the core lands inside far beyond the
        // rounding of the lattice point.
        let distance = self.bonded_radius * uniform(rng).cbrt();
        let core_j = store.core_position(j);
        let core = store.lattice_point(std::array::from_fn(|k| core_j[k] + distance * u[k]));
        let n_i = self.bias.sample(u.map(|x| -x), rng);
        let a = store.model(i).bond_length;
        let trial = Trial {
            core,
            crossings: [0; 3],
            bond: n_i.map(|x| a * x),
        };
        let ratio = self.avbmc_out.weight * self.in_volume_ratio * n_out as f64
            / (self.avbmc_in.weight * (n_in + 1) as f64 * self.bias_factor(n_j, u, n_i));
        let accepted = self.try_move(store, rng, i, trial, ratio);
        self.avbmc_in.record(accepted);
    }

    /// Move a molecule inside the bonded region of a random target out of
    /// it: the core uniform in the rest of the box, the orientation
    /// uniform.
    pub fn move_out<R: RngExt + ?Sized>(&mut self, store: &mut MoleculeStore, rng: &mut R) {
        let Some((j, n_in, n_out)) = self.target(store, rng) else {
            return;
        };
        if n_in == 0 {
            self.avbmc_out.record(false);
            return;
        }
        let i = self.partners[select_int(rng, n_in)];
        // The bias of the in-move that would put `i` back where it is.
        let r = store.core_displacement(i, j);
        let u = r.map(|x| x / norm2(r).sqrt());
        let bias = self.bias_factor(store.orientation(j), u, store.orientation(i));
        let a = store.model(i).bond_length;
        let trial = Trial {
            core: self.outside_point(store, j, rng),
            crossings: [0; 3],
            bond: random_orientation(rng).map(|x| a * x),
        };
        let ratio = self.avbmc_in.weight * n_in as f64 * bias
            / (self.avbmc_out.weight * self.in_volume_ratio * (n_out + 1) as f64);
        let accepted = self.try_move(store, rng, i, trial, ratio);
        self.avbmc_out.record(accepted);
    }

    /// A lattice point uniform in the box outside the bonded region of
    /// `j`: uniform points in the box (three draws each) until one lies
    /// outside.
    fn outside_point<R: RngExt + ?Sized>(
        &self,
        store: &MoleculeStore,
        j: usize,
        rng: &mut R,
    ) -> [Fixed; 3] {
        let core_j = store.cores()[j];
        loop {
            let core = store.lattice_point(store.length().map(|l| uniform(rng) * l));
            if fixed_distance2(core, core_j, store.spacing()) >= self.bonded_radius2 {
                return core;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::md::molecule_testing::random;

    #[test]
    fn the_basis_is_orthonormal_for_every_direction() {
        let mut rng = random(1);
        let poles = [[0.0, 0.0, 1.0], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]];
        let draws: Vec<[f64; 3]> = (0..200).map(|_| random_orientation(&mut rng)).collect();
        for n in poles.into_iter().chain(draws) {
            let (e1, e2) = orthonormal_basis(n);
            for (x, y, want) in [
                (e1, e1, 1.0),
                (e2, e2, 1.0),
                (e1, e2, 0.0),
                (e1, n, 0.0),
                (e2, n, 0.0),
            ] {
                assert!((dot(x, y) - want).abs() < 1e-14, "{n:?}");
            }
        }
    }

    /// The histogram of the cosine to `mean` of `draws` directions of
    /// `directions` in `bins` equal bins of (-1, 1), as fractions, and the
    /// average direction.
    fn cosine_histogram(
        directions: &DirectionBias,
        mean: [f64; 3],
        draws: u32,
        bins: usize,
    ) -> (Vec<f64>, [f64; 3]) {
        let mut rng = random(2);
        let mut histogram = vec![0.0; bins];
        let mut average = [0.0; 3];
        for _ in 0..draws {
            let n = directions.sample(mean, &mut rng);
            assert!((norm2(n) - 1.0).abs() < 1e-14);
            let bin = ((dot(n, mean) + 1.0) * 0.5 * bins as f64) as usize;
            histogram[bin.min(bins - 1)] += 1.0 / f64::from(draws);
            for (x, y) in average.iter_mut().zip(n) {
                *x += y / f64::from(draws);
            }
        }
        (histogram, average)
    }

    #[test]
    fn the_directions_follow_their_density_ratio() {
        // The probability of a cosine bin is the integral of B(c) / 2
        // over it (the uniform density of c is 1/2), checked against the
        // draws for a strong and no bias about an oblique mean (a unit
        // vector).
        let mean = [0.48, -0.6, 0.64];
        let bins = 40;
        for kappa in [0.0, 10.0] {
            let directions = DirectionBias::new(kappa);
            let (sampled, average) = cosine_histogram(&directions, mean, 1_000_000, bins);
            // The azimuth is uniform: the average direction lies along
            // the mean.
            let along = dot(average, mean);
            for (x, m) in average.iter().zip(mean) {
                assert!((x - along * m).abs() < 2e-3, "kappa {kappa}: {average:?}");
            }
            let width = 2.0 / bins as f64;
            for (b, p) in sampled.iter().enumerate() {
                // Midpoint rule on 100 points per bin.
                let lo = -1.0 + b as f64 * width;
                let exact: f64 = (0..100)
                    .map(|k| directions.density_ratio(lo + (f64::from(k) + 0.5) * width / 100.0))
                    .sum::<f64>()
                    * 0.5
                    * width
                    / 100.0;
                assert!(
                    (p - exact).abs() < 4.0 * (exact / 1e6).sqrt() + 1e-6,
                    "kappa {kappa} bin {b}: {p} vs {exact}"
                );
            }
        }
    }
}
