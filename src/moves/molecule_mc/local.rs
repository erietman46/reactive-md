//! The local moves of one molecule: the translation of the whole
//! molecule, its rotation about a lab axis and its reorientation, both
//! about the centre of mass (the proposals and their symmetry are in the
//! module documentation).

use super::{MoleculeMc, Trial};
use crate::md::MoleculeStore;
use crate::md::molecules::random_orientation;
use crate::random::{select_int, uniform};
use crate::system::{dot, norm2};
use rand::RngExt;

/// `a x b`.
fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// The vector `d` turned by `angle` about the unit vector `axis`
/// (Rodrigues' formula), rescaled to the length `length`.
fn rotated(d: [f64; 3], axis: [f64; 3], angle: f64, length: f64) -> [f64; 3] {
    let (sin, cos) = angle.sin_cos();
    let along = dot(axis, d) * (1.0 - cos);
    let normal = cross(axis, d);
    let turned: [f64; 3] = std::array::from_fn(|k| d[k] * cos + normal[k] * sin + axis[k] * along);
    let scale = length / norm2(turned).sqrt();
    turned.map(|x| scale * x)
}

impl MoleculeMc {
    /// Translate a random molecule by up to the maximum displacement per
    /// axis (core and patch together).
    pub fn translate<R: RngExt + ?Sized>(&mut self, store: &mut MoleculeStore, rng: &mut R) {
        if store.is_empty() {
            return;
        }
        let i = select_int(rng, store.len());
        let max = self.translation.max_step;
        let d = [0; 3].map(|_| (2.0 * uniform(rng) - 1.0) * max);
        let (core, crossings) = store.displaced_core(i, d);
        let bond = store.bonds()[i];
        let trial = Trial {
            core,
            crossings,
            bond,
        };
        let accepted = self.try_move(store, rng, i, trial, 1.0);
        self.translation.record(accepted);
    }

    /// Rotate a random molecule about a random lab axis (x, y or z)
    /// through its centre of mass by an angle up to the maximum angle
    /// (Cassandra `Rotate_Molecule_Axis`).
    pub fn rotate<R: RngExt + ?Sized>(&mut self, store: &mut MoleculeStore, rng: &mut R) {
        if store.is_empty() {
            return;
        }
        let i = select_int(rng, store.len());
        let mut axis = [0.0; 3];
        axis[select_int(rng, 3)] = 1.0;
        let angle = (2.0 * uniform(rng) - 1.0) * self.rotation.max_step;
        let a = store.model(i).bond_length;
        let bond = rotated(store.bonds()[i], axis, angle, a);
        let trial = turned_about_centre_of_mass(store, i, bond);
        let accepted = self.try_move(store, rng, i, trial, 1.0);
        self.rotation.record(accepted);
    }

    /// Give a random molecule an orientation uniform on the sphere,
    /// about its centre of mass (Cassandra `Rotate_Molecule_Eulerian`
    /// for a linear molecule).
    pub fn reorient<R: RngExt + ?Sized>(&mut self, store: &mut MoleculeStore, rng: &mut R) {
        if store.is_empty() {
            return;
        }
        let i = select_int(rng, store.len());
        let a = store.model(i).bond_length;
        let bond = random_orientation(rng).map(|x| a * x);
        let trial = turned_about_centre_of_mass(store, i, bond);
        let accepted = self.try_move(store, rng, i, trial, 1.0);
        self.reorientation.record(accepted);
    }
}

/// Molecule `i` of `store` with the bond vector `bond` in place of its
/// own `d`, its centre of mass kept: the core moves by `(m_p / m) (d -
/// bond)`.
fn turned_about_centre_of_mass(store: &MoleculeStore, i: usize, bond: [f64; 3]) -> Trial {
    let model = store.model(i);
    let patch_fraction = model.patch_mass / model.mass();
    let old = store.bonds()[i];
    let shift = std::array::from_fn(|k| patch_fraction * (old[k] - bond[k]));
    let (core, crossings) = store.displaced_core(i, shift);
    Trial {
        core,
        crossings,
        bond,
    }
}

#[cfg(test)]
mod tests {
    use super::super::tests::{no2_mc, random_store};
    use super::*;
    use crate::md::molecule_testing::{no2, random};
    use crate::random::Generator;
    use std::f64::consts::PI;

    #[test]
    fn rodrigues_turns_about_the_axis_and_the_opposite_angle_undoes_it() {
        let d = [0.3, -1.1, 0.4];
        let length = norm2(d).sqrt();
        // A quarter turn about z takes x to y.
        let quarter = rotated(
            [1.0, 0.0, 0.0],
            [0.0, 0.0, 1.0],
            0.5 * std::f64::consts::PI,
            1.0,
        );
        for (got, want) in quarter.iter().zip([0.0, 1.0, 0.0]) {
            assert!((got - want).abs() < 1e-15, "{quarter:?}");
        }
        let mut rng = random(3);
        for _ in 0..100 {
            let axis = random_orientation(&mut rng);
            let angle = 3.0 * uniform(&mut rng);
            let there = rotated(d, axis, angle, length);
            let back = rotated(there, axis, -angle, length);
            // The angle to the axis is kept, the length is `length`.
            assert!((dot(there, axis) - dot(d, axis)).abs() < 1e-14);
            assert!((norm2(there) - length * length).abs() < 1e-14);
            for (b, x) in back.iter().zip(d) {
                assert!((b - x).abs() < 1e-14, "{back:?} vs {d:?}");
            }
        }
    }

    #[test]
    fn local_moves_count_every_trial_and_keep_the_bond_length() {
        let mut store = random_store(30, 15.0, 9);
        let mut mc = no2_mc(&store, 300.0);
        let mut rng = random(4);
        let a = store.model(0).bond_length;
        let centres: Vec<_> = (0..store.len())
            .map(|i| store.centre_of_mass_unwrapped(i))
            .collect();
        for _ in 0..2000 {
            mc.rotate(&mut store, &mut rng);
            mc.reorient(&mut store, &mut rng);
        }
        // Both turns keep every centre of mass.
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
        for d in store.bonds() {
            assert!((norm2(*d).sqrt() - a).abs() < 1e-13 * a);
        }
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
        // One molecule (no energy) starting along x, the move applied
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
            let mut store = MoleculeStore::new([12.0; 3], vec![no2()]);
            let a = no2().bond_length;
            store.push([6.0; 3], [a, 0.0, 0.0], 0);
            let mut mc = no2_mc(&store, 300.0);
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
