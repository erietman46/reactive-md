//! Random numbers from the ensemble's MT19937 generator: `selectint`
//! (port of `FORTRAN_SMIT_VLUGT/selectint.f`), `Ensemble::random` (the
//! role of `ran_uniform.f`) and the Gaussian `standard_normal`.

use crate::system::Ensemble;
use rand::RngExt;

/// A random integer in `0..j` (FORTRAN: 1 to J); the retry guards the
/// rounding of `j * u` to `j`. Returns 0 for `j == 0`.
pub fn selectint<R: RngExt + ?Sized>(rng: &mut R, j: usize) -> usize {
    if j == 0 {
        return 0;
    }
    loop {
        // FORTRAN: Selectint = 1 + Int(Dble(J)*Ran_Uniform())
        let i = (j as f64 * rng.random::<f64>()) as usize;
        // FORTRAN: If (Selectint.Gt.J) Goto 1
        if i < j {
            return i;
        }
    }
}

/// A standard normal random number (Box-Muller on two uniform draws:
/// `sqrt(-2 ln u1) cos(2 pi u2)`; `1 - u1` keeps the logarithm finite).
pub fn standard_normal<R: RngExt + ?Sized>(rng: &mut R) -> f64 {
    let u1 = 1.0 - rng.random::<f64>();
    let u2 = rng.random::<f64>();
    (-2.0 * u1.ln()).sqrt() * (2.0 * std::f64::consts::PI * u2).cos()
}

impl Ensemble {
    /// A uniform random number in [0, 1) (FORTRAN `Ran_Uniform()`).
    pub fn random(&mut self) -> f64 {
        self.rng.random()
    }

    /// A standard normal random number (see [`standard_normal`]).
    pub fn gaussian(&mut self) -> f64 {
        standard_normal(&mut self.rng)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::system::testing::*;
    use rand_mt::Mt;

    #[test]
    fn always_in_range() {
        let mut rng = Mt::new(1);
        for j in 1..64usize {
            for _ in 0..200 {
                let i = selectint(&mut rng, j);
                assert!(i < j, "selectint({j}) returned {i}");
            }
        }
    }

    #[test]
    fn j_one_always_returns_zero() {
        let mut rng = Mt::new(2);
        for _ in 0..100 {
            assert_eq!(selectint(&mut rng, 1), 0);
        }
    }

    #[test]
    fn covers_whole_range() {
        let mut rng = Mt::new(3);
        let j = 5;
        let mut seen = [false; 5];
        for _ in 0..1000 {
            seen[selectint(&mut rng, j)] = true;
        }
        assert!(seen.iter().all(|&b| b), "every value must be selected");
    }

    #[test]
    fn deterministic_for_fixed_seed() {
        let mut a = Mt::new(10);
        let mut b = Mt::new(10);
        for _ in 0..100 {
            assert_eq!(selectint(&mut a, 7), selectint(&mut b, 7));
        }
    }

    #[test]
    fn zero_returns_zero_instead_of_looping() {
        let mut rng = Mt::new(4);
        assert_eq!(selectint(&mut rng, 0), 0);
    }

    #[test]
    fn random_is_in_unit_interval_and_reproducible() {
        let mut a = ensemble(&[lj()], &[&[0]], 8.0, 1.0, 123);
        let mut b = ensemble(&[lj()], &[&[0]], 8.0, 1.0, 123);
        for _ in 0..1000 {
            let x = a.random();
            let y = b.random();
            assert_eq!(x, y);
            assert!((0.0..1.0).contains(&x));
        }
        let mut c = ensemble(&[lj()], &[&[0]], 8.0, 1.0, 124);
        assert_ne!(a.random(), c.random());
    }

    #[test]
    fn random_matches_direct_mt19937_stream() {
        let mut e = ensemble(&[lj()], &[&[0]], 8.0, 2.0, 7);
        let mut mt = Mt::new(7);
        for _ in 0..10 {
            let direct: f64 = mt.random();
            assert_eq!(e.random(), direct);
        }
    }

    #[test]
    fn gaussians_are_standard_normal_and_reproducible() {
        let moments = |seed: u32| {
            let mut rng = Mt::new(seed);
            let n = 100_000;
            let (mut mean, mut m2) = (0.0, 0.0);
            for _ in 0..n {
                let x = standard_normal(&mut rng);
                mean += x;
                m2 += x * x;
            }
            (mean / f64::from(n), m2 / f64::from(n))
        };
        for seed in [1, 42] {
            let (mean, m2) = moments(seed);
            assert!(mean.abs() < 0.01, "mean {mean}");
            assert!((m2 - 1.0).abs() < 0.02, "second moment {m2}");
        }
        let (mut a, mut b) = (Mt::new(9), Mt::new(9));
        for _ in 0..100 {
            assert_eq!(standard_normal(&mut a), standard_normal(&mut b));
        }
        // Deterministic draws through the ensemble as well.
        let (mut a, mut b) = (
            ensemble(&[lj()], &[&[0]], 8.0, 1.0, 11),
            ensemble(&[lj()], &[&[0]], 8.0, 1.0, 11),
        );
        for _ in 0..100 {
            assert_eq!(a.gaussian(), b.gaussian());
        }
    }
}
