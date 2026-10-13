//! Port of `FORTRAN_SMIT_VLUGT/Source/accept.f`: Metropolis acceptance test.

use rand::RngExt;

/// Test acceptance of a trial move; draw a random number for this.
///
/// Returns true when the trial move with Boltzmann `factor` is accepted.
/// A factor above 1 is accepted and one below `1e-10` rejected without
/// a draw, as in `accept.f`: the random stream stays that of the
/// FORTRAN code.
pub fn accept<R: RngExt + ?Sized>(rng: &mut R, factor: f64) -> bool {
    if factor > 1.0 {
        true
    } else if factor < 1.0e-10 {
        false
    } else {
        rng.random::<f64>() < factor
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand_mt::Mt;

    #[test]
    fn factor_above_one_is_always_accepted() {
        let mut rng = Mt::new(1);
        for factor in [1.0 + 1e-12, 1.5, 10.0, f64::INFINITY] {
            assert!(accept(&mut rng, factor));
        }
    }

    #[test]
    fn factor_below_threshold_is_never_accepted() {
        let mut rng = Mt::new(2);
        for factor in [0.0, 1e-11, 1e-10 - 1e-15] {
            assert!(!accept(&mut rng, factor));
        }
    }

    #[test]
    fn intermediate_factor_draws_a_random_number() {
        let mut rng = Mt::new(3);
        let mut accepted = 0;
        for _ in 0..1000 {
            if accept(&mut rng, 0.5) {
                accepted += 1;
            }
        }
        // The acceptance rate of factor 1/2 must be near 50%.
        assert!(accepted > 400 && accepted < 600, "accepted {accepted}");
    }

    #[test]
    fn acceptance_is_deterministic_for_fixed_seed() {
        let mut a = Mt::new(5);
        let mut b = Mt::new(5);
        for _ in 0..100 {
            assert_eq!(accept(&mut a, 0.3), accept(&mut b, 0.3));
        }
    }

    #[test]
    fn factor_of_one_is_accepted() {
        // factor == 1.0 falls through to the random-number test and
        // random numbers are strictly smaller than 1.
        let mut rng = Mt::new(6);
        for _ in 0..100 {
            assert!(accept(&mut rng, 1.0));
        }
    }
}
