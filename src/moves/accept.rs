//! Port of `FORTRAN_SMIT_VLUGT/Source/accept.f`: Metropolis acceptance test.

use crate::random::uniform;
use rand::RngExt;

/// The Boltzmann factor `exp(-beta (E_new - E_old))` of an energy change:
/// the acceptance rule of the moves with a symmetric proposal
/// (translation, regrow, hybrid MC with `E` the total energy).
#[inline]
pub fn boltzmann_factor(beta: f64, e_old: f64, e_new: f64) -> f64 {
    (-beta * (e_new - e_old)).exp()
}

/// Test acceptance of a trial move; draw a random number for this.
///
/// Returns true when the trial move with Boltzmann `factor` is accepted:
/// with probability `min(1, factor)`. A factor above 1 is accepted
/// without a draw, as in `accept.f`; every other factor draws (so the
/// random stream does not depend on the factor). `accept.f` rejected a
/// factor below `1e-10` without a draw. A floor remains here all the
/// same: the smallest [`uniform`] is `2^-33` (1.16e-10), so a factor
/// below it (`beta dE > 22.87`) is never accepted while its reverse
/// always is. Such a move has a chance below 1.2e-10, so the breach of
/// detailed balance is of that size.
pub fn accept<R: RngExt + ?Sized>(rng: &mut R, factor: f64) -> bool {
    factor > 1.0 || uniform(rng) < factor
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand_mt::Mt;

    #[test]
    fn the_boltzmann_factor_of_the_energy_change() {
        assert_eq!(boltzmann_factor(0.5, 1.0, 3.0), (-1.0f64).exp());
        assert_eq!(boltzmann_factor(0.5, 3.0, 1.0), 1.0f64.exp());
        assert_eq!(boltzmann_factor(2.0, -4.0, -4.0), 1.0);
    }

    #[test]
    fn factor_above_one_is_always_accepted() {
        let mut rng = Mt::new(1);
        for factor in [1.0 + 1e-12, 1.5, 10.0, f64::INFINITY] {
            assert!(accept(&mut rng, factor));
        }
    }

    #[test]
    fn a_tiny_factor_draws_but_is_never_accepted() {
        // Every factor up to 1 draws (the stream advances one number
        // each); below the smallest uniform, 2^-33, none is accepted.
        let (mut rng, mut twin) = (Mt::new(2), Mt::new(2));
        for factor in [0.0, 1e-11, 1e-10 - 1e-15] {
            assert!(!accept(&mut rng, factor));
            let _ = uniform(&mut twin);
        }
        assert_eq!(uniform(&mut rng), uniform(&mut twin));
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
    fn factor_of_one_is_accepted() {
        // factor == 1.0 falls through to the random-number test and
        // random numbers are strictly smaller than 1.
        let mut rng = Mt::new(6);
        for _ in 0..100 {
            assert!(accept(&mut rng, 1.0));
        }
    }
}
