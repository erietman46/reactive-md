//! Random numbers from the ensemble's generator: `uniform` (one 32-bit
//! draw in (0, 1), the `genrand_real3` of `ran_uniform.f`), `select_int`
//! (port of `FORTRAN_SMIT_VLUGT/selectint.f`), `Ensemble::random` (the
//! role of `ran_uniform.f`), the Gaussian `standard_normal` and the
//! chi-squared draws of the SVR thermostat. `Generator` is the
//! generator of the run, chosen by `RandomGenerator`; its state
//! (`Generator::state`) goes into `output.h5`, and a restart from that
//! file continues the stream (`Generator::resume`).

use crate::input::RandomGenerator;
use crate::system::Ensemble;
use rand::{Rng, RngExt, SeedableRng, TryRng};
use rand_mt::{Mt, Mt64};
use rand_pcg::Pcg64;
use rand_xoshiro::Xoshiro256PlusPlus;
use serde::{Deserialize, Serialize};
use std::convert::Infallible;

/// The random number generator of the ensemble: one of the generators
/// of [`RandomGenerator`]. A Mersenne Twister carries the outputs it
/// replays before its own (reversed, the next one last): those of a
/// stream resumed by [`Generator::resume`], none otherwise.
#[derive(Debug, Clone)]
pub enum Generator {
    /// MT19937.
    Mt19937(Mt, Vec<u32>),
    /// MT19937-64.
    Mt19937_64(Mt64, Vec<u64>),
    /// xoshiro256++.
    Xoshiro256PlusPlus(Xoshiro256PlusPlus),
    /// PCG64.
    Pcg64(Pcg64),
}

/// The saved state of a [`Generator`]: a Mersenne Twister the outputs
/// it had ahead (`recover` rebuilds the generator that follows them),
/// xoshiro256++ and PCG64 their state.
#[derive(Serialize, Deserialize)]
enum Saved {
    #[serde(rename = "MT19937")]
    Mt19937(Vec<u32>),
    #[serde(rename = "MT19937_64")]
    Mt19937_64(Vec<u64>),
    #[serde(rename = "Xoshiro256++")]
    Xoshiro256PlusPlus(Xoshiro256PlusPlus),
    #[serde(rename = "PCG64")]
    Pcg64(Pcg64),
}

impl Generator {
    /// The generator `kind` seeded with `seed`: the Mersenne Twisters
    /// with their own initialisation, xoshiro256++ and PCG64 through
    /// `SeedableRng::seed_from_u64`.
    pub fn new(kind: RandomGenerator, seed: u32) -> Generator {
        let seed64 = u64::from(seed);
        match kind {
            RandomGenerator::Mt19937 => Generator::Mt19937(Mt::new(seed), Vec::new()),
            RandomGenerator::Mt19937_64 => Generator::Mt19937_64(Mt64::new(seed64), Vec::new()),
            RandomGenerator::Xoshiro256PlusPlus => {
                Generator::Xoshiro256PlusPlus(Xoshiro256PlusPlus::seed_from_u64(seed64))
            }
            RandomGenerator::Pcg64 => Generator::Pcg64(Pcg64::seed_from_u64(seed64)),
        }
    }

    /// The kind of the generator.
    fn kind(&self) -> RandomGenerator {
        match self {
            Generator::Mt19937(..) => RandomGenerator::Mt19937,
            Generator::Mt19937_64(..) => RandomGenerator::Mt19937_64,
            Generator::Xoshiro256PlusPlus(_) => RandomGenerator::Xoshiro256PlusPlus,
            Generator::Pcg64(_) => RandomGenerator::Pcg64,
        }
    }

    /// The state of the generator as JSON, from which
    /// [`Generator::resume`] continues the stream: a Mersenne Twister
    /// the outputs it has ahead (624 of MT19937, 312 of MT19937-64, the
    /// state `recover` needs; drawn from a copy), xoshiro256++ and PCG64
    /// their state.
    ///
    /// # Panics
    ///
    /// If the state does not serialize (it always does).
    #[must_use]
    pub fn state(&self) -> String {
        let mut ahead = self.clone();
        let saved = match self {
            Generator::Mt19937(..) => Saved::Mt19937((0..624).map(|_| ahead.next_u32()).collect()),
            Generator::Mt19937_64(..) => {
                Saved::Mt19937_64((0..312).map(|_| ahead.next_u64()).collect())
            }
            Generator::Xoshiro256PlusPlus(r) => Saved::Xoshiro256PlusPlus(r.clone()),
            Generator::Pcg64(r) => Saved::Pcg64(r.clone()),
        };
        serde_json::to_string(&saved).expect("a generator state serializes")
    }

    /// The generator `kind` resumed from `state` ([`Generator::state`]):
    /// it draws the numbers the generator that saved `state` would have
    /// drawn next. A Mersenne Twister replays the outputs it had ahead,
    /// then continues with the generator `recover` rebuilds from them.
    ///
    /// # Errors
    ///
    /// The reason, when `state` is not a saved state or is that of
    /// another generator than `kind`.
    pub fn resume(kind: RandomGenerator, state: &str) -> Result<Generator, String> {
        let saved: Saved =
            serde_json::from_str(state).map_err(|e| format!("an unreadable random state ({e})"))?;
        let unrecoverable = |e| format!("an unrecoverable random state ({e:?})");
        let resumed = match saved {
            Saved::Mt19937(ahead) => Generator::Mt19937(
                Mt::recover(ahead.iter().copied()).map_err(unrecoverable)?,
                ahead.into_iter().rev().collect(),
            ),
            Saved::Mt19937_64(ahead) => Generator::Mt19937_64(
                Mt64::recover(ahead.iter().copied()).map_err(unrecoverable)?,
                ahead.into_iter().rev().collect(),
            ),
            Saved::Xoshiro256PlusPlus(r) => Generator::Xoshiro256PlusPlus(r),
            Saved::Pcg64(r) => Generator::Pcg64(r),
        };
        if resumed.kind() == kind {
            Ok(resumed)
        } else {
            Err(format!(
                "the random state of {}, not of {kind}",
                resumed.kind()
            ))
        }
    }
}

impl TryRng for Generator {
    type Error = Infallible;

    // The Mersenne Twisters draw as rand_mt does, the replayed outputs
    // first: MT19937-64 a 32-bit number as the low half of a 64-bit
    // output, MT19937 a 64-bit one from two outputs (the first the high
    // half), and both fill bytes one output per chunk, little-endian.
    #[allow(clippy::cast_possible_truncation)]
    fn try_next_u32(&mut self) -> Result<u32, Infallible> {
        match self {
            Generator::Mt19937(r, ahead) => Ok(ahead.pop().unwrap_or_else(|| r.next_u32())),
            Generator::Mt19937_64(r, ahead) => {
                Ok(ahead.pop().unwrap_or_else(|| r.next_u64()) as u32)
            }
            Generator::Xoshiro256PlusPlus(r) => r.try_next_u32(),
            Generator::Pcg64(r) => r.try_next_u32(),
        }
    }

    fn try_next_u64(&mut self) -> Result<u64, Infallible> {
        match self {
            Generator::Mt19937(r, ahead) => {
                let mut next = || u64::from(ahead.pop().unwrap_or_else(|| r.next_u32()));
                let high = next();
                Ok((high << 32) | next())
            }
            Generator::Mt19937_64(r, ahead) => Ok(ahead.pop().unwrap_or_else(|| r.next_u64())),
            Generator::Xoshiro256PlusPlus(r) => r.try_next_u64(),
            Generator::Pcg64(r) => r.try_next_u64(),
        }
    }

    fn try_fill_bytes(&mut self, dst: &mut [u8]) -> Result<(), Infallible> {
        match self {
            Generator::Mt19937(..) => {
                for chunk in dst.chunks_mut(4) {
                    let bytes = self.next_u32().to_le_bytes();
                    chunk.copy_from_slice(&bytes[..chunk.len()]);
                }
                Ok(())
            }
            Generator::Mt19937_64(..) => {
                for chunk in dst.chunks_mut(8) {
                    let bytes = self.next_u64().to_le_bytes();
                    chunk.copy_from_slice(&bytes[..chunk.len()]);
                }
                Ok(())
            }
            Generator::Xoshiro256PlusPlus(r) => r.try_fill_bytes(dst),
            Generator::Pcg64(r) => r.try_fill_bytes(dst),
        }
    }
}

/// A uniform random number in (0, 1) from one 32-bit draw, `(x + 0.5) /
/// 2^32` (MT19937 `genrand_real3`): never 0 (the logarithms of
/// `standard_normal` and `gamma`), never 1 (`accept(rng, 1.0)` always
/// accepts). Every uniform number of a run is drawn here.
pub fn uniform<R: RngExt + ?Sized>(rng: &mut R) -> f64 {
    (f64::from(rng.next_u32()) + 0.5) / 4_294_967_296.0
}

/// A random integer in `0..j` (FORTRAN: 1 to J); the retry guards the
/// rounding of `j * u` to `j`. Returns 0 for `j == 0`.
pub fn select_int<R: RngExt + ?Sized>(rng: &mut R, j: usize) -> usize {
    if j == 0 {
        return 0;
    }
    loop {
        // FORTRAN: Selectint = 1 + Int(Dble(J)*Ran_Uniform())
        let i = (j as f64 * uniform(rng)) as usize;
        // FORTRAN: If (Selectint.Gt.J) Goto 1
        if i < j {
            return i;
        }
    }
}

/// A standard normal random number (Box-Muller on two uniform draws:
/// `sqrt(-2 ln u1) cos(2 pi u2)`; `u1 > 0` keeps the logarithm finite).
pub fn standard_normal<R: RngExt + ?Sized>(rng: &mut R) -> f64 {
    let u1 = uniform(rng);
    let u2 = uniform(rng);
    (-2.0 * u1.ln()).sqrt() * (2.0 * std::f64::consts::PI * u2).cos()
}

/// A Gamma(`shape`, 1) random number for `shape >= 1` (Marsaglia and
/// Tsang, ACM Trans. Math. Softw. 26, 363 (2000)): a cubed shifted
/// normal, accepted by the squeeze-free log test.
fn gamma<R: RngExt + ?Sized>(rng: &mut R, shape: f64) -> f64 {
    debug_assert!(shape >= 1.0, "gamma needs shape >= 1, not {shape}");
    let d = shape - 1.0 / 3.0;
    let c = 1.0 / (9.0 * d).sqrt();
    loop {
        let x = standard_normal(rng);
        let v = 1.0 + c * x;
        if v <= 0.0 {
            continue;
        }
        let v = v * v * v;
        let u = uniform(rng);
        if u.ln() < 0.5 * x * x + d - d * v + d * v.ln() {
            return d * v;
        }
    }
}

/// The sum of `n` squared standard normal numbers (chi-squared with `n`
/// degrees of freedom): `2 Gamma(n / 2)`, with one squared normal added
/// for odd `n` so the Gamma shape stays a whole number (LAMMPS `fix
/// temp/csvr`).
pub fn sum_of_squared_normals<R: RngExt + ?Sized>(rng: &mut R, n: usize) -> f64 {
    match n {
        0 => 0.0,
        1 => standard_normal(rng).powi(2),
        _ if n.is_multiple_of(2) => 2.0 * gamma(rng, (n / 2) as f64),
        _ => 2.0 * gamma(rng, ((n - 1) / 2) as f64) + standard_normal(rng).powi(2),
    }
}

impl Ensemble {
    /// A uniform random number in (0, 1) (FORTRAN `Ran_Uniform()`).
    pub fn random(&mut self) -> f64 {
        uniform(&mut self.rng)
    }

    /// A uniform random step in `(-delta, delta)`: one draw.
    pub fn random_step(&mut self, delta: f64) -> f64 {
        (2.0 * self.random() - 1.0) * delta
    }

    /// A uniformly random position in box `b`: three draws, x then y
    /// then z.
    pub fn random_position(&mut self, b: usize) -> [f64; 3] {
        let bl = self.systems[b].box_.length();
        bl.map(|l| self.random() * l)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::moves::accept::accept;
    use crate::system::testing::*;
    use rand_mt::Mt;

    #[test]
    fn chi_squared_sums_have_their_mean_and_variance() {
        // Chi-squared with n degrees of freedom: mean n, variance 2n.
        let mut rng = Mt::new(5);
        for n in [1usize, 2, 3, 10, 191] {
            let draws: Vec<f64> = (0..40_000)
                .map(|_| sum_of_squared_normals(&mut rng, n))
                .collect();
            let m = draws.len() as f64;
            let mean = draws.iter().sum::<f64>() / m;
            let var = draws.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / m;
            let n = n as f64;
            assert!((mean - n).abs() < 0.03 * n + 0.03, "n {n}: mean {mean}");
            assert!(
                (var - 2.0 * n).abs() < 0.06 * 2.0 * n,
                "n {n}: variance {var}"
            );
        }
        assert_eq!(sum_of_squared_normals(&mut rng, 0), 0.0);
    }

    #[test]
    fn always_in_range() {
        let mut rng = Mt::new(1);
        for j in 1..64usize {
            for _ in 0..200 {
                let i = select_int(&mut rng, j);
                assert!(i < j, "select_int({j}) returned {i}");
            }
        }
    }

    #[test]
    fn covers_whole_range() {
        let mut rng = Mt::new(3);
        let j = 5;
        let mut seen = [false; 5];
        for _ in 0..1000 {
            seen[select_int(&mut rng, j)] = true;
        }
        assert!(seen.iter().all(|&b| b), "every value must be selected");
    }

    #[test]
    fn zero_returns_zero_instead_of_looping() {
        let mut rng = Mt::new(4);
        assert_eq!(select_int(&mut rng, 0), 0);
    }

    #[test]
    fn random_is_in_unit_interval_and_reproducible() {
        let mut a = ensemble(&[lj()], &[&[0]], 8.0, 1.0, 123);
        let mut b = ensemble(&[lj()], &[&[0]], 8.0, 1.0, 123);
        for _ in 0..1000 {
            let x = a.random();
            let y = b.random();
            assert_eq!(x, y);
            assert!(0.0 < x && x < 1.0, "{x}");
        }
        let mut c = ensemble(&[lj()], &[&[0]], 8.0, 1.0, 124);
        assert_ne!(a.random(), c.random());
    }

    const GENERATORS: [RandomGenerator; 4] = [
        RandomGenerator::Mt19937,
        RandomGenerator::Mt19937_64,
        RandomGenerator::Xoshiro256PlusPlus,
        RandomGenerator::Pcg64,
    ];

    #[test]
    fn generators_are_reproducible_and_distinct() {
        let draws = |kind, seed| {
            let mut rng = Generator::new(kind, seed);
            (0..8).map(|_| rng.random::<u64>()).collect::<Vec<_>>()
        };
        let streams: Vec<_> = GENERATORS.iter().map(|&k| draws(k, 3)).collect();
        for (i, &kind) in GENERATORS.iter().enumerate() {
            assert_eq!(streams[i], draws(kind, 3), "{kind}");
            assert_ne!(streams[i], draws(kind, 4), "{kind}");
            assert!(streams[i + 1..].iter().all(|s| *s != streams[i]), "{kind}");
        }
    }

    #[test]
    fn a_resumed_generator_continues_the_stream() {
        // The next numbers of a generator 1000 draws in (mid-block for the
        // Mersenne Twisters), through every way of drawing.
        fn draws(rng: &mut Generator) -> Vec<u64> {
            let mut out = Vec::new();
            for _ in 0..400 {
                out.push(u64::from(rng.next_u32()));
                out.push(rng.next_u64());
                let mut bytes = [0u8; 13];
                rng.fill_bytes(&mut bytes);
                out.extend(bytes.map(u64::from));
            }
            out
        }
        for kind in GENERATORS {
            let mut rng = Generator::new(kind, 11);
            for _ in 0..1000 {
                let _ = uniform(&mut rng);
            }
            let mut resumed = Generator::resume(kind, &rng.state()).unwrap();
            assert_eq!(draws(&mut resumed), draws(&mut rng), "{kind}");
            // A state saved while the outputs of a resume are replayed.
            let mut again = Generator::resume(kind, &Generator::new(kind, 5).state()).unwrap();
            let _ = again.next_u32();
            let mut twice = Generator::resume(kind, &again.state()).unwrap();
            assert_eq!(draws(&mut twice), draws(&mut again), "{kind}");
        }
        let other = Generator::new(RandomGenerator::Pcg64, 1).state();
        assert_eq!(
            Generator::resume(RandomGenerator::Mt19937, &other).unwrap_err(),
            "the random state of PCG64, not of MT19937"
        );
        assert!(Generator::resume(RandomGenerator::Mt19937, "{}").is_err());
    }

    #[test]
    fn generators_match_their_reference_streams() {
        let mut mt = Generator::new(RandomGenerator::Mt19937, 7);
        let mut direct = Mt::new(7);
        let mut mt64 = Generator::new(RandomGenerator::Mt19937_64, 7);
        let mut direct64 = Mt64::new(7);
        for _ in 0..100 {
            assert_eq!(mt.random::<f64>(), direct.random::<f64>());
            assert_eq!(mt64.random::<f64>(), direct64.random::<f64>());
        }
        // The first outputs of the reference implementation of MT19937-64
        // (mt19937-64.c) seeded by init_genrand64(5489).
        let mut mt64 = Generator::new(RandomGenerator::Mt19937_64, 5489);
        assert_eq!(mt64.random::<u64>(), 14_514_284_786_278_117_030);
    }

    /// A generator that draws the same 32-bit number every time.
    struct Constant(u32);

    impl TryRng for Constant {
        type Error = Infallible;
        fn try_next_u32(&mut self) -> Result<u32, Infallible> {
            Ok(self.0)
        }
        fn try_next_u64(&mut self) -> Result<u64, Infallible> {
            Ok(u64::from(self.0))
        }
        fn try_fill_bytes(&mut self, _: &mut [u8]) -> Result<(), Infallible> {
            Ok(())
        }
    }

    #[test]
    fn uniform_excludes_zero_and_one() {
        assert_eq!(uniform(&mut Constant(0)), 0.5 / 4_294_967_296.0);
        assert_eq!(
            uniform(&mut Constant(u32::MAX)),
            1.0 - 0.5 / 4_294_967_296.0
        );
        assert!(accept(&mut Constant(u32::MAX), 1.0));
        assert!(standard_normal(&mut Constant(0)).is_finite());
    }

    #[test]
    fn uniform_takes_one_32_bit_draw() {
        // The first output of the reference MT19937 seeded by
        // init_genrand(5489) is 3499211612 (genrand_real3 of it below);
        // the second uniform number is the second output.
        let (mut rng, mut direct) = (
            Generator::new(RandomGenerator::Mt19937, 5489),
            Mt::new(5489),
        );
        assert_eq!(uniform(&mut rng), (3_499_211_612.0 + 0.5) / 4_294_967_296.0);
        let _ = direct.next_u32();
        assert_eq!(
            uniform(&mut rng),
            (f64::from(direct.next_u32()) + 0.5) / 4_294_967_296.0
        );
    }

    #[test]
    fn every_generator_draws_uniform_numbers() {
        for kind in GENERATORS {
            let mut rng = Generator::new(kind, 1);
            let n = 100_000;
            let (mut mean, mut m2) = (0.0, 0.0);
            for _ in 0..n {
                let u = uniform(&mut rng);
                assert!(0.0 < u && u < 1.0, "{kind}: {u}");
                mean += u;
                m2 += u * u;
            }
            let (mean, m2) = (mean / f64::from(n), m2 / f64::from(n));
            assert!((mean - 0.5).abs() < 0.005, "{kind}: mean {mean}");
            assert!((m2 - 1.0 / 3.0).abs() < 0.005, "{kind}: second moment {m2}");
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
    }
}
