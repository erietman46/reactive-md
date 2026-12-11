//! The local moves of one monomer: the translation of its centre, the
//! rotation of its patch about a lab axis and its reorientation, both
//! about the centre (the proposals and their symmetry are in the module
//! documentation).

use super::{MoleculeMc, Trial};
use crate::md::MoleculeStore;
use crate::md::molecules::{cross, random_orientation};
use crate::random::{select_int, uniform};
use crate::system::{dot, norm2};
use rand::RngExt;

/// The unit vector `n` turned by `angle` about the unit vector `axis`
/// (Rodrigues' formula), renormalized.
fn rotated(n: [f64; 3], axis: [f64; 3], angle: f64) -> [f64; 3] {
    let (sin, cos) = angle.sin_cos();
    let along = dot(axis, n) * (1.0 - cos);
    let normal = cross(axis, n);
    let turned: [f64; 3] = std::array::from_fn(|k| n[k] * cos + normal[k] * sin + axis[k] * along);
    let scale = 1.0 / norm2(turned).sqrt();
    turned.map(|x| scale * x)
}

impl MoleculeMc {
    /// Translate a random monomer by up to the maximum displacement per
    /// axis (its patch direction kept).
    pub fn translate<R: RngExt + ?Sized>(&mut self, store: &mut MoleculeStore, rng: &mut R) {
        if store.is_empty() {
            return;
        }
        let i = select_int(rng, store.len());
        let max = self.translation.max_step;
        let d = [0; 3].map(|_| (2.0 * uniform(rng) - 1.0) * max);
        let (core, crossings) = store.displaced_core(i, d);
        let trial = Trial {
            core,
            crossings,
            orientation: store.orientation(i),
        };
        let accepted = self.try_move(store, rng, i, trial, 1.0);
        self.translation.record(accepted);
    }

    /// Rotate the patch of a random monomer about a random lab axis (x,
    /// y or z) by an angle up to the maximum angle (Cassandra
    /// `Rotate_Molecule_Axis`); the centre stays.
    pub fn rotate<R: RngExt + ?Sized>(&mut self, store: &mut MoleculeStore, rng: &mut R) {
        if store.is_empty() {
            return;
        }
        let i = select_int(rng, store.len());
        let mut axis = [0.0; 3];
        axis[select_int(rng, 3)] = 1.0;
        let angle = (2.0 * uniform(rng) - 1.0) * self.rotation.max_step;
        let trial = turned(store, i, rotated(store.orientation(i), axis, angle));
        let accepted = self.try_move(store, rng, i, trial, 1.0);
        self.rotation.record(accepted);
    }

    /// Give a random monomer a patch direction uniform on the sphere
    /// (Cassandra `Rotate_Molecule_Eulerian` for a linear molecule); the
    /// centre stays.
    pub fn reorient<R: RngExt + ?Sized>(&mut self, store: &mut MoleculeStore, rng: &mut R) {
        if store.is_empty() {
            return;
        }
        let i = select_int(rng, store.len());
        let trial = turned(store, i, random_orientation(rng));
        let accepted = self.try_move(store, rng, i, trial, 1.0);
        self.reorientation.record(accepted);
    }
}

/// Monomer `i` of `store` with the patch direction `orientation` in
/// place of its own, its centre kept.
fn turned(store: &MoleculeStore, i: usize, orientation: [f64; 3]) -> Trial {
    Trial {
        core: store.cores()[i],
        crossings: [0; 3],
        orientation,
    }
}

#[cfg(test)]
mod tests {
    use super::super::tests::{monomer_mc, random_store};
    use super::*;
    use crate::md::molecule_testing::{monomer, random};
    use crate::random::Generator;
    use std::f64::consts::PI;

    #[test]
    fn rodrigues_turns_about_the_axis_and_the_opposite_angle_undoes_it() {
        let d = crate::md::molecules::unit([0.3, -1.1, 0.4]);
        // A quarter turn about z takes x to y.
        let quarter = rotated([1.0, 0.0, 0.0], [0.0, 0.0, 1.0], 0.5 * std::f64::consts::PI);
        for (got, want) in quarter.iter().zip([0.0, 1.0, 0.0]) {
            assert!((got - want).abs() < 1e-15, "{quarter:?}");
        }
        let mut rng = random(3);
        for _ in 0..100 {
            let axis = random_orientation(&mut rng);
            let angle = 3.0 * uniform(&mut rng);
            let there = rotated(d, axis, angle);
            let back = rotated(there, axis, -angle);
            // The angle to the axis is kept, the length is 1.
            assert!((dot(there, axis) - dot(d, axis)).abs() < 1e-14);
            assert!((norm2(there) - 1.0).abs() < 1e-14);
            for (b, x) in back.iter().zip(d) {
                assert!((b - x).abs() < 1e-14, "{back:?} vs {d:?}");
            }
        }
    }

    #[test]
    fn local_moves_count_every_trial_and_keep_the_orientations_unit() {
        let mut store = random_store(30, 15.0, 9);
        let mut mc = monomer_mc(&store, 300.0);
        let mut rng = random(4);
        let centres: Vec<_> = (0..store.len())
            .map(|i| store.centre_of_mass_unwrapped(i))
            .collect();
        for _ in 0..2000 {
            mc.rotate(&mut store, &mut rng);
            mc.reorient(&mut store, &mut rng);
        }
        // Both turns keep every centre.
        for (i, centre) in centres.iter().enumerate() {
            let now = store.centre_of_mass_unwrapped(i);
            for (x, y) in now.iter().zip(centre) {
                assert!((x - y).abs() < 1e-12, "{now:?} vs {centre:?}");
            }
        }
        for _ in 0..1000 {
            mc.translate(&mut store, &mut rng);
        }
        assert_eq!(mc.rotation.attempted, 2000);
        assert_eq!(mc.reorientation.attempted, 2000);
        assert_eq!(mc.translation.attempted, 1000);
        for m in [mc.rotation, mc.reorientation, mc.translation] {
            assert!(m.accepted > 100, "{m:?}");
        }
        assert!(store.orientation_residual() < 1e-13);
    }

    /// The chi-square statistic of `counts` against equal expected counts.
    fn chi_square(counts: &[f64]) -> f64 {
        let expected = counts.iter().sum::<f64>() / counts.len() as f64;
        counts
            .iter()
            .map(|c| (c - expected).powi(2) / expected)
            .sum()
    }

    #[test]
    fn each_turn_alone_samples_a_free_molecule_uniformly_on_the_sphere() {
        // One monomer (no energy) starting along x, the move applied
        // `stride` times between samples: far enough for the axis
        // rotation of up to 1 rad to forget, one step for the
        // reorientation. The histograms of cos(theta) and phi have 20
        // bins each; chi-square with 19 degrees of freedom is above 45
        // with a probability of 7e-4.
        type Turn = fn(&mut MoleculeMc, &mut MoleculeStore, &mut Generator);
        let moves: [(Turn, usize, &str); 2] = [
            (MoleculeMc::rotate, 50, "axis rotation"),
            (MoleculeMc::reorient, 1, "reorientation"),
        ];
        let bins = 20;
        for (turn, stride, what) in moves {
            let mut store = MoleculeStore::new([12.0; 3], vec![monomer()]);
            store.push([6.0; 3], [1.0, 0.0, 0.0], 0);
            let mut mc = monomer_mc(&store, 300.0);
            mc.rotation.max_step = 1.0;
            let mut rng = random(13);
            let (mut cos_theta, mut phi) = (vec![0.0; bins], vec![0.0; bins]);
            for _ in 0..50_000 {
                for _ in 0..stride {
                    turn(&mut mc, &mut store, &mut rng);
                }
                let n = store.orientation(0);
                let bin = |x: f64| ((x * bins as f64) as usize).min(bins - 1);
                cos_theta[bin(0.5 * (n[2] + 1.0))] += 1.0;
                phi[bin(n[1].atan2(n[0]) / (2.0 * PI) + 0.5)] += 1.0;
            }
            for (counts, name) in [(&cos_theta, "cos theta"), (&phi, "phi")] {
                let chi2 = chi_square(counts);
                assert!(chi2 < 45.0, "{what}, {name}: chi-square {chi2}, {counts:?}");
            }
        }
    }
}
