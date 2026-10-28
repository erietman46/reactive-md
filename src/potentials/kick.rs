//! The Kick bond–barrier–dispersion pair potential ("Potential 1" of the
//! pair potential explorer): a chemical bond well and a long-range
//! dispersion well joined through an energy barrier by two C² quintic
//! Hermite segments, plus a coordination penalty (the many-body part, see
//! `crate::coordination`) that lets every particle form one bond but not
//! more.
//!
//! | Region            | `u(r)`                                              |
//! |-------------------|-----------------------------------------------------|
//! | `r <= r_b`        | the bond well: Morse (KickMorse) or Wang-Frenkel (KickWF), minimum `-eps_b` at `r_b` |
//! | `r_b < r < r_h`   | quintic Hermite from `(r_b, -eps_b, k_b)` to `(r_h, E_h, -k_h)` |
//! | `r_h <= r < r_f`  | quintic Hermite from `(r_h, E_h, -k_h)` to `(r_f, -eps_f, k_f)` |
//! | `r >= r_f`        | the dispersion well: Wang-Frenkel (`eps_f`, `sigma_f`, cut-off `r_c`), minimum `-eps_f` at `r_f` |
//!
//! Each segment matches value, slope (zero: all four points are extrema)
//! and curvature at both ends, so `u` is C² everywhere. Energies are in
//! Kelvin, distances in Angstrom, the curvatures in Kelvin / Angstrom^2.
//! The two wells are the kernels of the pair potentials of their own
//! (the unshifted [`Morse`] or a [`WangFrenkel`] bond, the
//! [`WangFrenkel`] dispersion); the Kick kernel adds the two Hermite
//! segments between them.

use super::{Morse, MorseKernel, WangFrenkel, WfKernel};
use crate::coordination::CoordinationPenalty;

/// The bond-well function of a Kick potential.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum KickBond {
    /// Morse, `D (e^{-2 beta (r - r_b)} - 2 e^{-beta (r - r_b)})`: finite at
    /// `r = 0` (KickMorse). `beta` in 1/Angstrom.
    Morse {
        /// The well width `beta` in 1/Angstrom.
        beta: f64,
    },
    /// Wang-Frenkel with its minimum at `r_b` and `r_c / sigma =
    /// cutoff_ratio` (KickWF); diverges at `r = 0`.
    WangFrenkel {
        /// The cut-off over the size, `r_c / sigma`.
        cutoff_ratio: f64,
    },
}

/// The parameters of a Kick potential with its coordination penalty,
/// validated by [`Kick::new`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Kick {
    /// The bond-well function.
    pub bond: KickBond,
    /// `r_b`: the bond length (position of the bond minimum).
    pub bond_distance: f64,
    /// `eps_b`: the bond-well depth.
    pub bond_depth: f64,
    /// `r_h`: the position of the barrier top.
    pub barrier_distance: f64,
    /// `E_h`: the barrier height.
    pub barrier_height: f64,
    /// `k_h`: the curvature at the barrier top (positive).
    pub barrier_curvature: f64,
    /// The dispersion well: its depth is `eps_f`, its minimum `r_f`, its
    /// cut-off the cut-off of `u`.
    pub dispersion: WangFrenkel,
    /// The coordination penalty of the many-body term.
    pub coordination: CoordinationPenalty,
}

/// Kelvin per kJ/mol, the unit of the explorer page.
const KELVIN_PER_KJ_PER_MOL: f64 = 120.2722;

impl Kick {
    /// A validated Kick potential. `barrier_curvature: None` picks `k_h`
    /// like the explorer page: the middle of the range that keeps both
    /// Hermite segments monotonic (searched on the page's grid in kJ/mol,
    /// so the value matches the page).
    ///
    /// # Errors
    ///
    /// `Error Kick !!! ...`: a non-finite or non-positive parameter or an
    /// inconsistent geometry (a bond outside the switch, a cut-off not
    /// beyond sigma).
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        bond: KickBond,
        bond_distance: f64,
        bond_depth: f64,
        barrier_distance: f64,
        barrier_height: f64,
        barrier_curvature: Option<f64>,
        dispersion: WangFrenkel,
        coordination: CoordinationPenalty,
    ) -> Result<Kick, String> {
        let err = |msg: String| Err(format!("Error Kick !!! {msg}"));
        let bond_shape = match bond {
            KickBond::Morse { beta } => ("BondBeta", beta),
            KickBond::WangFrenkel { cutoff_ratio } => ("BondCutoffRatio", cutoff_ratio),
        };
        // Every input a number first: the checks below are then plain
        // comparisons (NaN passes every `<=`).
        for (name, value) in [
            ("BondDistance", bond_distance),
            ("BondDepth", bond_depth),
            bond_shape,
            ("BarrierSigma", barrier_distance),
            ("BarrierHeight", barrier_height),
            ("BarrierCurvature", barrier_curvature.unwrap_or(1.0)),
            ("Epsilon", dispersion.epsilon),
            ("Sigma", dispersion.sigma),
            ("Cutoff", dispersion.cutoff),
            ("CoordinationStrength", coordination.strength),
            ("SwitchCutoff", coordination.switch_cutoff),
            ("SwitchWidth", coordination.switch_width),
            ("PenaltyWidth", coordination.penalty_width),
        ] {
            if !value.is_finite() {
                return err(format!("{name} must be a finite number, not {value}"));
            }
        }
        for (name, value) in [
            ("BondDistance", bond_distance),
            ("BondDepth", bond_depth),
            ("Epsilon", dispersion.epsilon),
            ("Sigma", dispersion.sigma),
            ("SwitchWidth", coordination.switch_width),
            ("PenaltyWidth", coordination.penalty_width),
        ] {
            if value <= 0.0 {
                return err(format!("{name} must be positive"));
            }
        }
        match bond {
            KickBond::Morse { beta } if beta <= 0.0 => {
                return err("BondBeta must be positive".to_string());
            }
            KickBond::WangFrenkel { cutoff_ratio } if cutoff_ratio <= 1.0 => {
                return err("BondCutoffRatio must be larger than 1".to_string());
            }
            _ => {}
        }
        if coordination.strength < 0.0 {
            return err("CoordinationStrength must not be negative".to_string());
        }
        if let Err(e) = WangFrenkel::check_cutoff(dispersion.sigma, dispersion.cutoff) {
            return err(e);
        }
        let r_f = dispersion.r_min();
        if bond_distance >= barrier_distance || barrier_distance >= r_f {
            return err(format!(
                "Need BondDistance < BarrierSigma < {r_f} A (the dispersion minimum, from Sigma and Cutoff)"
            ));
        }
        if barrier_height <= -bond_depth || barrier_height <= -dispersion.epsilon {
            return err(
                "BarrierHeight must lie above both wells (> -BondDepth and > -Epsilon)".to_string(),
            );
        }

        Kick {
            bond,
            bond_distance,
            bond_depth,
            barrier_distance,
            barrier_height,
            barrier_curvature: 0.0,
            dispersion,
            coordination,
        }
        .with_barrier_curvature(barrier_curvature)
    }

    /// Set the barrier curvature (`None`: automatic) and check the
    /// geometry it completes.
    fn with_barrier_curvature(mut self, barrier_curvature: Option<f64>) -> Result<Kick, String> {
        let err = |msg: String| Err(format!("Error Kick !!! {msg}"));
        self.barrier_curvature = match barrier_curvature {
            Some(kh) => kh,
            None => match self.auto_barrier_curvature() {
                Some(kh) => kh,
                None => {
                    return err("No BarrierCurvature keeps both Hermite segments monotonic: move the barrier or the wells".to_string());
                }
            },
        };
        if self.barrier_curvature <= 0.0 {
            return err("BarrierCurvature must be positive".to_string());
        }
        if !self.monotonic(self.barrier_curvature) {
            return err(format!(
                "BarrierCurvature {} K/A^2 makes a Hermite segment non-monotonic (an extra extremum between the wells): omit it to pick one automatically",
                self.barrier_curvature
            ));
        }
        if self.coordination.switch_cutoff > self.cutoff() {
            return err(format!(
                "SwitchCutoff {} A lies beyond the Cutoff {} A",
                self.coordination.switch_cutoff,
                self.cutoff()
            ));
        }
        // A bonded pair counts fully: s(r_b) = 1.
        if self.coordination.start() < self.bond_distance {
            return err(format!(
                "SwitchCutoff - SwitchWidth = {} A lies inside the BondDistance {} A: a bond must count fully (s(r_b) = 1)",
                self.coordination.start(),
                self.bond_distance
            ));
        }
        Ok(self)
    }

    /// The cut-off radius: where the dispersion well reaches zero.
    pub fn cutoff(&self) -> f64 {
        self.dispersion.cutoff
    }

    /// The Wang-Frenkel bond well of KickWF.
    fn wf_bond_well(&self, cutoff_ratio: f64) -> WangFrenkel {
        WangFrenkel::with_minimum_at(self.bond_depth, self.bond_distance, cutoff_ratio)
    }

    /// The unshifted Morse bond well of KickMorse.
    fn morse_well(&self, beta: f64) -> Morse {
        Morse::unshifted(self.bond_depth, self.bond_distance, beta)
    }

    /// `k_b = u''(r_b)`.
    fn bond_curvature(&self) -> f64 {
        match self.bond {
            KickBond::Morse { beta } => self.morse_well(beta).curvature_at_minimum(),
            KickBond::WangFrenkel { cutoff_ratio } => self
                .wf_bond_well(cutoff_ratio)
                .curvature(self.bond_distance),
        }
    }

    /// The Hermite segments, rising (bond to barrier) and falling
    /// (barrier to dispersion), for the barrier curvature `kh`.
    fn segments(&self, kh: f64) -> [Quintic; 2] {
        let r_f = self.dispersion.r_min();
        [
            Quintic::new(
                (self.bond_distance, -self.bond_depth, self.bond_curvature()),
                (self.barrier_distance, self.barrier_height, -kh),
            ),
            Quintic::new(
                (self.barrier_distance, self.barrier_height, -kh),
                (
                    r_f,
                    -self.dispersion.epsilon,
                    self.dispersion.curvature(r_f),
                ),
            ),
        ]
    }

    /// Whether both segments are monotonic for the barrier curvature `kh`
    /// (the page's check: 400 points, rising then falling).
    fn monotonic(&self, kh: f64) -> bool {
        const N: usize = 400;
        self.segments(kh)
            .iter()
            .zip([1.0, -1.0])
            .all(|(seg, sign)| {
                let scale = seg.span().abs() * seg.inv_l;
                (1..N).all(|i| {
                    let r = seg.r1 + i as f64 / (N as f64 * seg.inv_l);
                    seg.eval(r).1 * sign >= -1e-9 * scale
                })
            })
    }

    /// The page's automatic `k_h`: scan `10^-3 .. 10^7` kJ/mol/A^2 on a
    /// 300-step log grid, take the first contiguous monotonic block and
    /// return its middle (in K/A^2).
    fn auto_barrier_curvature(&self) -> Option<f64> {
        const LO: f64 = -3.0;
        const HI: f64 = 7.0;
        const N: usize = 300;
        let (mut lo, mut hi) = (None, None);
        for i in 0..=N {
            let k = 10f64.powf(LO + (HI - LO) * i as f64 / N as f64) * KELVIN_PER_KJ_PER_MOL;
            if self.monotonic(k) {
                if lo.is_none() {
                    lo = Some(k);
                }
                hi = Some(k);
            } else if lo.is_some() {
                break;
            }
        }
        Some(f64::midpoint(lo?, hi?))
    }

    /// The precomputed pair kernel of this potential.
    pub fn kernel(&self) -> KickKernel {
        let bond = match self.bond {
            KickBond::Morse { beta } => BondKernel::Morse(self.morse_well(beta).kernel()),
            KickBond::WangFrenkel { cutoff_ratio } => {
                BondKernel::WangFrenkel(self.wf_bond_well(cutoff_ratio).kernel())
            }
        };
        let r_f = self.dispersion.r_min();
        let [rising, falling] = self.segments(self.barrier_curvature);
        KickKernel {
            bond,
            rb2: self.bond_distance * self.bond_distance,
            rh2: self.barrier_distance * self.barrier_distance,
            rf2: r_f * r_f,
            rising,
            falling,
            dispersion: self.dispersion.kernel(),
        }
    }
}

/// A quintic Hermite segment from `(r1, E1)` to `(r2, E2)` with zero
/// slope and the curvatures `c1`, `c2` at its ends, stored as the
/// polynomial `u(t) = sum_k coef[k] t^k` in `t = (r - r1) / (r2 - r1)`.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Quintic {
    r1: f64,
    /// `1 / (r2 - r1)`.
    inv_l: f64,
    coef: [f64; 6],
}

impl Quintic {
    /// The segment between the end points `(r, E, curvature)`.
    fn new((r1, e1, c1): (f64, f64, f64), (r2, e2, c2): (f64, f64, f64)) -> Quintic {
        let l = r2 - r1;
        let (de, h1, h2) = (e2 - e1, 0.5 * c1 * l * l, 0.5 * c2 * l * l);
        Quintic {
            r1,
            inv_l: 1.0 / l,
            coef: [
                e1,
                0.0,
                h1,
                10.0 * de - 3.0 * h1 + h2,
                -15.0 * de + 3.0 * h1 - 2.0 * h2,
                6.0 * de - h1 + h2,
            ],
        }
    }

    /// `E2 - E1`.
    fn span(&self) -> f64 {
        self.coef[1..].iter().sum()
    }

    /// `u(r)` and `du/dr`.
    #[inline]
    fn eval(&self, r: f64) -> (f64, f64) {
        let t = (r - self.r1) * self.inv_l;
        let c = &self.coef;
        let u = c[0] + t * (c[1] + t * (c[2] + t * (c[3] + t * (c[4] + t * c[5]))));
        let du = c[1] + t * (2.0 * c[2] + t * (3.0 * c[3] + t * (4.0 * c[4] + t * 5.0 * c[5])));
        (u, du * self.inv_l)
    }
}

/// The bond well of a [`KickKernel`].
#[derive(Debug, Clone, Copy, PartialEq)]
enum BondKernel {
    Morse(MorseKernel),
    WangFrenkel(WfKernel),
}

/// The precomputed Kick pair kernel (the pair part; the coordination
/// penalty is `crate::coordination`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct KickKernel {
    bond: BondKernel,
    /// The squared region bounds `r_b^2`, `r_h^2`, `r_f^2`.
    rb2: f64,
    rh2: f64,
    rf2: f64,
    rising: Quintic,
    falling: Quintic,
    dispersion: WfKernel,
}

impl KickKernel {
    /// The pair virial and energy `(vir, upot)` in Kelvin at the squared
    /// distance `r2`; the virial is `-r du/dr`. `(0, 0)` at and beyond
    /// the cut-off.
    pub fn virial_energy(&self, r2: f64) -> (f64, f64) {
        if r2 >= self.rf2 {
            return self.dispersion.virial_energy(r2);
        }
        if r2 <= self.rb2 {
            return match self.bond {
                BondKernel::WangFrenkel(wf) => wf.virial_energy(r2),
                BondKernel::Morse(morse) => morse.virial_energy(r2),
            };
        }
        let r = r2.sqrt();
        let (u, du) = if r2 < self.rh2 {
            self.rising.eval(r)
        } else {
            self.falling.eval(r)
        };
        (-r * du, u)
    }

    /// The cut-off radius in Angstrom.
    pub fn cutoff(&self) -> f64 {
        self.dispersion.cutoff()
    }

    /// The pair force coefficient, virial and energy (the shape of
    /// [`crate::potentials::LjKernel::forces_virial_energy`]); the
    /// Kick potentials have no force kernel.
    ///
    /// # Panics
    ///
    /// Always.
    pub fn forces_virial_energy(&self, _r2: f64) -> (f64, f64, f64) {
        unimplemented!("the Kick potentials have no force kernel");
    }
}

#[cfg(test)]
// The reference values (r, u, du/dr) are copied verbatim from the
// explorer page's JavaScript.
#[allow(clippy::unreadable_literal)]
pub(crate) mod tests {
    use super::*;
    use crate::coordination::{PenaltyGate, SwitchVariable};

    /// The explorer page's defaults (kJ/mol there) in Kelvin: the
    /// dispersion minimum at 3.5 A with r_c / sigma = 2. The switch runs
    /// from 1.8 A (beyond the bond length) to 2.8 A, delta = 0.05.
    pub(crate) fn page_kick(bond: KickBond, kh: Option<f64>) -> Kick {
        let k = KELVIN_PER_KJ_PER_MOL;
        Kick::new(
            bond,
            1.7,
            100.0 * k,
            2.6,
            10.0 * k,
            kh,
            WangFrenkel::with_minimum_at(1.0 * k, 3.5, 2.0),
            CoordinationPenalty {
                strength: 50.0 * k,
                switch_cutoff: 2.8,
                switch_width: 1.0,
                penalty_width: 0.05,
                gate: PenaltyGate::Tanh,
                switch_variable: SwitchVariable::R,
            },
        )
        .unwrap()
    }

    /// `u(r)` and `du/dr` through the kernel.
    fn u_du(kick: &Kick, r: f64) -> (f64, f64) {
        let (vir, u) = kick.kernel().virial_energy(r * r);
        (u, -vir / r)
    }

    /// `(r, u, du/dr)` in kJ/mol from the page's JavaScript (`U`, `dU`)
    /// at its defaults with k_h = 150 kJ/mol/A^2.
    const PAGE_MORSE: [(f64, f64, f64); 9] = [
        (0.9, 3982.003783528292, -23604.546967106784),
        (1.5, -57.91607129412113, -534.7802788794584),
        (1.7, -100.0, 0.0),
        (1.9, -80.23538078544938, 171.85439211502307),
        (2.2, -21.975816694609506, 173.4745719656554),
        (2.6, 10.0, 0.0),
        (3.0, 3.6271992717221027, -20.127390569091524),
        (3.8, -0.8682876460434714, 0.7062010614684361),
        (4.9, -0.17381363207507072, 0.36532050282394823),
    ];
    const PAGE_WF: [(f64, f64, f64); 6] = [
        (0.9, 15780.83117410964, -133358.2617825873),
        (1.5, -29.85220740740746, -938.2267259259262),
        (1.7, -100.00000000000001, 0.0),
        (1.9, -74.41508849520962, 205.11320520210748),
        (2.2, -15.188303819694312, 149.71827690345225),
        (3.3, -0.5212884214804533, -6.293532489965979),
    ];

    #[test]
    fn energies_match_the_explorer_page() {
        let k = KELVIN_PER_KJ_PER_MOL;
        for (bond, table) in [
            (KickBond::Morse { beta: 2.5 }, &PAGE_MORSE[..]),
            (KickBond::WangFrenkel { cutoff_ratio: 2.0 }, &PAGE_WF[..]),
        ] {
            let kick = page_kick(bond, Some(150.0 * k));
            for &(r, u, du) in table {
                let (ur, dur) = u_du(&kick, r);
                assert!(
                    (ur - u * k).abs() < 1e-10 * (1.0 + u.abs()) * k,
                    "{bond:?} u({r}) = {ur}, page {}",
                    u * k
                );
                assert!(
                    (dur - du * k).abs() < 1e-9 * (1.0 + du.abs()) * k,
                    "{bond:?} du({r})"
                );
            }
            // The page's curvatures and cut-off.
            let r_f = kick.dispersion.r_min();
            assert!((kick.dispersion.curvature(r_f) - 4.408163265306127 * k).abs() < 1e-9 * k);
            assert!((kick.cutoff() - 6.062177826491071).abs() < 1e-12);
        }
        assert_eq!(
            page_kick(KickBond::Morse { beta: 2.5 }, Some(1.0)).bond_curvature(),
            1250.0 * k
        );
        let wf = page_kick(KickBond::WangFrenkel { cutoff_ratio: 2.0 }, Some(150.0 * k));
        assert!((wf.bond_curvature() - 1868.5121107266455 * k).abs() < 1e-9 * k);
    }

    #[test]
    fn automatic_barrier_curvature_matches_the_explorer_page() {
        // The page's monotonic range at its defaults: 0.001 .. 316.2278 kJ/mol/A^2.
        let kick = page_kick(KickBond::Morse { beta: 2.5 }, None);
        let expected = f64::midpoint(0.001, 316.22776601683796) * KELVIN_PER_KJ_PER_MOL;
        assert!((kick.barrier_curvature / expected - 1.0).abs() < 1e-12);
    }

    #[test]
    fn the_potential_is_c2_and_has_the_requested_extrema() {
        for bond in [
            KickBond::Morse { beta: 2.5 },
            KickBond::WangFrenkel { cutoff_ratio: 2.0 },
        ] {
            let kick = page_kick(bond, None);
            let r_f = kick.dispersion.r_min();
            // Extrema: value and zero slope.
            for (r, u) in [
                (kick.bond_distance, -kick.bond_depth),
                (kick.barrier_distance, kick.barrier_height),
                (r_f, -kick.dispersion.epsilon),
            ] {
                let (ur, dur) = u_du(&kick, r);
                assert!((ur - u).abs() < 1e-9 * u.abs(), "{bond:?} u({r})");
                assert!(
                    dur.abs() < 1e-8 * kick.bond_depth,
                    "{bond:?} u'({r}) = {dur}"
                );
            }
            // Continuity of u, u' and u'' across the three joints: over a
            // step 2h, u' changes by at most ~2h |u''|, and u'' itself is
            // continuous (compared by central differences on both sides).
            let h = 1e-6;
            let kmax = kick.bond_curvature().max(kick.barrier_curvature);
            let du = |r: f64| u_du(&kick, r).1;
            for r in [kick.bond_distance, kick.barrier_distance, r_f] {
                let (a, da) = u_du(&kick, r - h);
                let (b, db) = u_du(&kick, r + h);
                assert!(
                    (a - b).abs() < 1e-6 * kick.bond_depth,
                    "{bond:?} u jumps at {r}"
                );
                assert!((da - db).abs() < 4.0 * h * kmax, "{bond:?} u' jumps at {r}");
                let left = (du(r - h) - du(r - 3.0 * h)) / (2.0 * h);
                let right = (du(r + 3.0 * h) - du(r + h)) / (2.0 * h);
                assert!(
                    (left - right).abs() < 1e-3 * kmax,
                    "{bond:?} u'' jumps at {r}: {left} vs {right}"
                );
            }
            // Zero at the cut-off; the virial is -r du/dr.
            let kernel = kick.kernel();
            assert_eq!(kernel.virial_energy(kick.cutoff().powi(2)), (0.0, 0.0));
            assert_eq!(kernel.cutoff(), kick.cutoff());
            for r in [1.0, 1.8, 2.4, 3.1, 4.0, 5.5] {
                let fd = -r * (u_du(&kick, r + h).0 - u_du(&kick, r - h).0) / (2.0 * h);
                let (vir, _) = kernel.virial_energy(r * r);
                assert!(
                    (vir - fd).abs() < 1e-5 * (1.0 + fd.abs()),
                    "{bond:?} virial at {r}"
                );
            }
        }
    }

    #[test]
    fn inconsistent_geometries_are_rejected() {
        let pen = CoordinationPenalty {
            strength: 1.0,
            switch_cutoff: 2.8,
            switch_width: 1.0,
            penalty_width: 0.05,
            gate: PenaltyGate::Tanh,
            switch_variable: SwitchVariable::R,
        };
        let morse = KickBond::Morse { beta: 2.5 };
        // The page's dispersion well: minimum at 3.5 A, cut-off 6.06 A.
        let wf = WangFrenkel::with_minimum_at(1.0, 3.5, 2.0);
        let new = |rb: f64, eb: f64, rh: f64, eh: f64, kh: Option<f64>, wf, pen| {
            Kick::new(morse, rb, eb, rh, eh, kh, wf, pen)
        };
        assert!(new(1.7, 100.0, 2.6, 10.0, None, wf, pen).is_ok());
        // Barrier outside the wells.
        assert!(new(1.7, 100.0, 3.6, 10.0, None, wf, pen).is_err());
        // Barrier below the bond well.
        assert!(new(1.7, 100.0, 2.6, -200.0, None, wf, pen).is_err());
        // A curvature that makes a segment non-monotonic.
        assert!(new(1.7, 100.0, 2.6, 10.0, Some(1.0e6), wf, pen).is_err());
        // A cut-off below sigma.
        let short = WangFrenkel::new(1.0, wf.sigma, 0.9 * wf.sigma);
        assert!(new(1.7, 100.0, 2.6, 10.0, None, short, pen).is_err());
        // A switch reaching beyond the cut-off.
        let wide = CoordinationPenalty {
            switch_cutoff: 7.0,
            ..pen
        };
        assert!(new(1.7, 100.0, 2.6, 10.0, None, wf, wide).is_err());
        // Not a number, anywhere.
        assert!(new(f64::NAN, 100.0, 2.6, 10.0, None, wf, pen).is_err());
        assert!(new(1.7, 100.0, 2.6, f64::NAN, None, wf, pen).is_err());
        assert!(new(1.7, 100.0, 2.6, 10.0, Some(f64::INFINITY), wf, pen).is_err());
        let nan = CoordinationPenalty {
            penalty_width: f64::NAN,
            ..pen
        };
        assert!(new(1.7, 100.0, 2.6, 10.0, None, wf, nan).is_err());
        // A switch starting inside the bond length: s(r_b) < 1.
        let early = CoordinationPenalty {
            switch_width: 1.2,
            ..pen
        };
        assert!(new(1.7, 100.0, 2.6, 10.0, None, wf, early).is_err());
    }
}
