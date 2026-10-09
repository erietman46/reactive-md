//! Random numbers: `selectint` (port of `FORTRAN_SMIT_VLUGT/selectint.f`, a random
//! integer) and `Ensemble::random` (a uniform draw, the role of the
//! FORTRAN `ran_uniform.f`), both from the ensemble's MT19937 generator.

use crate::system::Ensemble;
use rand::RngExt;

/// Select a random integer from the range `0..j` (FORTRAN: 1 to J, inclusive).
///
/// The retry loop avoids numerical roundoff errors that could otherwise
/// produce a value equal to `j`. A `j` of 0 has no valid result; like the
/// FORTRAN routine (which would return the invalid value 1), the caller
/// must not call this with `j == 0`. We return 0 rather than loop forever.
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

impl Ensemble {
    /// Uniform random number in [0, 1): the port of `Randomnumber()` /
    /// `Ran_Uniform()`, now backed by MT19937.
    pub fn random(&mut self) -> f64 {
        self.rng.random()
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
}
