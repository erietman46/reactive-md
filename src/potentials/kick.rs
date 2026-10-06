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
//! | `r >= r_f`        | the dispersion well: Wang-Frenkel (`eps_f`, `sigma_f`, cut-off `r_c`), minimum `-eps_f` at `r_f = r_c sqrt(3 / (1 + 2 (r_c/sigma_f)^2))`, zero (with zero force) at `r_c` |
//!
//! Each segment matches value, slope (zero: all four points are extrema)
//! and curvature at both ends, so `u` is C² everywhere. Energies are in
//! Kelvin, distances in Angstrom, the curvatures in Kelvin / Angstrom^2.

use super::WangFrenkel;
use crate::coordination::CoordinationPenalty;

/// The bond-well function of a Kick potential.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum KickBond {
    /// Morse, `D (e^{-2 beta (r - r_b)} - 2 e^{-beta (r - r_b)})`: finite at
    /// `r = 0` (KickMorse). `beta` in 1/Angstrom.
    Morse { beta: f64 },
    /// Wang-Frenkel with its minimum at `r_b` and `r_c / sigma =
    /// cutoff_ratio` (KickWF); diverges at `r = 0`.
    WangFrenkel { cutoff_ratio: f64 },
}

/// A Kick pair potential with its coordination penalty. Build it with
/// [`Kick::new`], which derives the Wang-Frenkel wells and the end
/// curvatures of the Hermite segments.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Kick {
    pub bond: KickBond,
    /// `r_b`: the bond length (position of the bond minimum), Angstrom.
    pub bond_distance: f64,
    /// `eps_b`: the bond-well depth, Kelvin.
    pub bond_depth: f64,
    /// `r_h`: the position of the barrier top, Angstrom.
    pub barrier_distance: f64,
    /// `E_h`: the barrier height, Kelvin.
    pub barrier_height: f64,
    /// `k_h`: the curvature at the barrier top (positive), K / Angstrom^2.
    pub barrier_curvature: f64,
    /// `r_f`: the position of the dispersion minimum (derived from the
    /// Wang-Frenkel well), Angstrom.
    pub dispersion_distance: f64,
    /// `eps_f`: the dispersion-well depth (the Wang-Frenkel epsilon), Kelvin.
    pub dispersion_depth: f64,
    /// The coordination penalty of the many-body term.
    pub coordination: CoordinationPenalty,
    // Derived by `new`:
    /// The bond Wang-Frenkel well (KickWF only, unused for KickMorse).
    bond_wf: WangFrenkel,
    /// The dispersion Wang-Frenkel well; its cut-off is the cut-off of `u`.
    pub dispersion_wf: WangFrenkel,
    /// `k_b = u''(r_b)` and `k_f = u''(r_f)`.
    bond_curvature: f64,
    dispersion_curvature: f64,
}

/// Kelvin per kJ/mol, the unit of the explorer page.
const KELVIN_PER_KJ_PER_MOL: f64 = 120.2722;

impl Kick {
    /// A Kick potential. `barrier_curvature: None` picks `k_h` like the
    /// explorer page: the middle of the range that keeps both Hermite
    /// segments monotonic (searched on the page's grid in kJ/mol, so the
    /// value matches the page). The dispersion well is the Wang-Frenkel
    /// well `(eps_f, sigma_f, r_c)`.
    ///
    /// # Errors
    ///
    /// `Error Kick !!! ...`: a non-positive parameter or an inconsistent
    /// geometry (a bond outside the switch, a cut-off not beyond sigma).
    #[allow(clippy::too_many_arguments)]
    #[allow(clippy::too_many_lines)]
    pub fn new(
        bond: KickBond,
        bond_distance: f64,
        bond_depth: f64,
        barrier_distance: f64,
        barrier_height: f64,
        barrier_curvature: Option<f64>,
        dispersion_depth: f64,
        dispersion_sigma: f64,
        dispersion_cutoff: f64,
        coordination: CoordinationPenalty,
    ) -> Result<Kick, String> {
        // First every input must be a number (not NaN, not infinite): all
        // checks below are then plain comparisons.
        let bond_shape = match bond {
            KickBond::Morse { beta } => ("BondBeta", beta),
            KickBond::WangFrenkel { cutoff_ratio } => ("BondCutoffRatio", cutoff_ratio),
        };
        let inputs = [
            ("BondDistance", bond_distance),
            ("BondDepth", bond_depth),
            bond_shape,
            ("BarrierSigma", barrier_distance),
            ("BarrierHeight", barrier_height),
            ("BarrierCurvature", barrier_curvature.unwrap_or(1.0)),
            ("Epsilon", dispersion_depth),
            ("Sigma", dispersion_sigma),
            ("Cutoff", dispersion_cutoff),
            ("CoordinationStrength", coordination.lambda),
            ("SwitchCutoff", coordination.cutoff),
            ("SwitchWidth", coordination.width),
            ("PenaltyWidth", coordination.delta),
        ];
        for (name, value) in inputs {
            if !value.is_finite() {
                return Err(format!(
                    "Error Kick !!! {name} must be a finite number, not {value}"
                ));
            }
        }
        // Then the signs and sizes of the single parameters.
        for (name, value) in [
            ("BondDistance", bond_distance),
            ("BondDepth", bond_depth),
            ("Epsilon", dispersion_depth),
            ("Sigma", dispersion_sigma),
        ] {
            if value <= 0.0 {
                return Err(format!("Error Kick !!! {name} must be positive"));
            }
        }
        match bond {
            KickBond::Morse { beta } if beta <= 0.0 => {
                return Err("Error Kick !!! BondBeta must be positive".to_string());
            }
            KickBond::WangFrenkel { cutoff_ratio } if cutoff_ratio <= 1.0 => {
                return Err("Error Kick !!! BondCutoffRatio must be larger than 1".to_string());
            }
            _ => {}
        }
        if coordination.lambda < 0.0 {
            return Err("Error Kick !!! CoordinationStrength must not be negative".to_string());
        }
        if coordination.width <= 0.0 || coordination.delta <= 0.0 {
            return Err("Error Kick !!! SwitchWidth and PenaltyWidth must be positive".to_string());
        }
        // Then how they relate: the wells and the barrier between them.
        if dispersion_cutoff <= dispersion_sigma {
            return Err("Error Kick !!! The Cutoff must be larger than Sigma".to_string());
        }
        let x = dispersion_cutoff / dispersion_sigma;
        let dispersion_distance = dispersion_cutoff * (3.0 / (1.0 + 2.0 * x * x)).sqrt();
        if bond_distance >= barrier_distance || barrier_distance >= dispersion_distance {
            return Err(format!(
                "Error Kick !!! Need BondDistance < BarrierSigma < {dispersion_distance} A (the dispersion minimum, from Sigma and Cutoff)"
            ));
        }
        if barrier_height <= -bond_depth || barrier_height <= -dispersion_depth {
            return Err(
                "Error Kick !!! The BarrierHeight must lie above both wells (> -BondDepth and > -Epsilon)".to_string(),
            );
        }

        let bond_wf = match bond {
            KickBond::WangFrenkel { cutoff_ratio } => {
                wf_at_minimum(bond_distance, bond_depth, cutoff_ratio)
            }
            // Unused for Morse: any valid well.
            KickBond::Morse { .. } => WangFrenkel::new(1.0, 1.0, 2.0),
        };
        let dispersion_wf = WangFrenkel::new(dispersion_depth, dispersion_sigma, dispersion_cutoff);
        let bond_curvature = match bond {
            KickBond::Morse { beta } => 2.0 * bond_depth * beta * beta,
            KickBond::WangFrenkel { .. } => wf_curvature(&bond_wf, bond_distance),
        };
        let dispersion_curvature = wf_curvature(&dispersion_wf, dispersion_distance);

        let mut kick = Kick {
            bond,
            bond_distance,
            bond_depth,
            barrier_distance,
            barrier_height,
            barrier_curvature: 0.0,
            dispersion_distance,
            dispersion_depth,
            coordination,
            bond_wf,
            dispersion_wf,
            bond_curvature,
            dispersion_curvature,
        };
        kick.barrier_curvature = match barrier_curvature {
            Some(kh) => kh,
            None => kick.auto_barrier_curvature().ok_or(
                "Error Kick !!! No BarrierCurvature keeps both Hermite segments monotonic: move the barrier or the wells",
            )?,
        };
        if kick.barrier_curvature <= 0.0 {
            return Err("Error Kick !!! BarrierCurvature must be positive".to_string());
        }
        if !kick.monotonic(kick.barrier_curvature) {
            return Err(format!(
                "Error Kick !!! BarrierCurvature {} K/A^2 makes a Hermite segment non-monotonic (an extra extremum between the wells): omit it to pick one automatically",
                kick.barrier_curvature
            ));
        }
        if coordination.reach() > kick.cutoff() {
            return Err(format!(
                "Error Kick !!! The SwitchCutoff {} A lies beyond the Cutoff {} A",
                coordination.reach(),
                kick.cutoff()
            ));
        }
        // A bonded pair counts fully: s(r_b) = 1.
        if coordination.start() < bond_distance {
            return Err(format!(
                "Error Kick !!! SwitchCutoff - SwitchWidth = {} A lies inside the BondDistance {bond_distance} A: a bond must count fully (s(r_b) = 1)",
                coordination.start()
            ));
        }
        Ok(kick)
    }

    /// The cut-off radius: where the dispersion well reaches zero.
    pub fn cutoff(&self) -> f64 {
        self.dispersion_wf.cutoff
    }

    /// The pair energy `u(r)` and its derivative `du/dr`.
    pub fn energy_derivative(&self, r: f64) -> (f64, f64) {
        if r <= self.bond_distance {
            match self.bond {
                KickBond::Morse { beta } => {
                    let e = (-beta * (r - self.bond_distance)).exp();
                    (
                        self.bond_depth * (e * e - 2.0 * e),
                        2.0 * self.bond_depth * beta * (e - e * e),
                    )
                }
                KickBond::WangFrenkel { .. } => wf_energy_derivative(&self.bond_wf, r),
            }
        } else if r >= self.dispersion_distance {
            wf_energy_derivative(&self.dispersion_wf, r)
        } else {
            let (r1, r2, e1, e2, c1, c2) =
                self.segment(r < self.barrier_distance, self.barrier_curvature);
            let l = r2 - r1;
            hermite((r - r1) / l, e1, e2, c1, c2, l)
        }
    }

    /// The pair energy and virial `(vir, upot)` at the squared distance
    /// `r2`, like the other potentials: the virial is `-r du/dr`, both
    /// are zero at the cut-off and beyond.
    pub fn energy_virial(&self, r2: f64) -> (f64, f64) {
        let rc = self.cutoff();
        if r2 >= rc * rc {
            return (0.0, 0.0);
        }
        let r = r2.sqrt();
        let (u, du) = self.energy_derivative(r);
        (-r * du, u)
    }

    /// The Hermite segment `(r1, r2, E1, E2, c1, c2)`: the rising one
    /// (bond to barrier) or the falling one (barrier to dispersion).
    fn segment(&self, rising: bool, kh: f64) -> (f64, f64, f64, f64, f64, f64) {
        if rising {
            (
                self.bond_distance,
                self.barrier_distance,
                -self.bond_depth,
                self.barrier_height,
                self.bond_curvature,
                -kh,
            )
        } else {
            (
                self.barrier_distance,
                self.dispersion_distance,
                self.barrier_height,
                -self.dispersion_depth,
                -kh,
                self.dispersion_curvature,
            )
        }
    }

    /// Whether both segments are monotonic for the barrier curvature `kh`
    /// (the page's check: 400 points, rising then falling).
    fn monotonic(&self, kh: f64) -> bool {
        const N: usize = 400;
        for (rising, sign) in [(true, 1.0), (false, -1.0)] {
            let (r1, r2, e1, e2, c1, c2) = self.segment(rising, kh);
            let l = r2 - r1;
            let scale = (e2 - e1).abs() / l;
            for i in 1..N {
                let (_, d) = hermite(i as f64 / N as f64, e1, e2, c1, c2, l);
                if d * sign < -1e-9 * scale {
                    return false;
                }
            }
        }
        true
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
}

/// The value and `d/dr` of the quintic Hermite segment at `t = (r - r1)/L`
/// from `(E1, curvature c1)` to `(E2, c2)`, zero slope at both ends.
fn hermite(t: f64, e1: f64, e2: f64, c1: f64, c2: f64, l: f64) -> (f64, f64) {
    let de = e2 - e1;
    let l2 = l * l;
    let (t2, t3) = (t * t, t * t * t);
    let (t4, t5) = (t3 * t, t3 * t2);
    let u = e1
        + de * (10.0 * t3 - 15.0 * t4 + 6.0 * t5)
        + l2 * (0.5 * c1 * (t2 - 3.0 * t3 + 3.0 * t4 - t5) + 0.5 * c2 * (t3 - 2.0 * t4 + t5));
    let du = (de * (30.0 * t2 - 60.0 * t3 + 30.0 * t4)
        + l2 * (0.5 * c1 * (2.0 * t - 9.0 * t2 + 12.0 * t3 - 5.0 * t4)
            + 0.5 * c2 * (3.0 * t2 - 8.0 * t3 + 5.0 * t4)))
        / l;
    (u, du)
}

/// The Wang-Frenkel well with its minimum `-eps` at `r_min` and
/// `r_c / sigma = x` (the page's `wfPar`).
pub(crate) fn wf_at_minimum(r_min: f64, eps: f64, x: f64) -> WangFrenkel {
    let sigma = r_min / (x * (3.0 / (1.0 + 2.0 * x * x)).sqrt());
    WangFrenkel::new(eps, sigma, x * sigma)
}

/// `u(r)` and `du/dr` of a Wang-Frenkel well (zero at the cut-off and beyond).
fn wf_energy_derivative(wf: &WangFrenkel, r: f64) -> (f64, f64) {
    if r >= wf.cutoff {
        return (0.0, 0.0);
    }
    let (vir, u) = wf.energy_virial(r * r);
    (u, -vir / r)
}

/// `u''(r)` of a Wang-Frenkel well (the page's `d2wf`).
fn wf_curvature(wf: &WangFrenkel, r: f64) -> f64 {
    let (a, b, r2) = (wf.sigma * wf.sigma, wf.cutoff * wf.cutoff, r * r);
    let (f, g) = (a / r2 - 1.0, b / r2 - 1.0);
    let (fp, gp) = (-2.0 * a / (r2 * r), -2.0 * b / (r2 * r));
    let (fpp, gpp) = (6.0 * a / (r2 * r2), 6.0 * b / (r2 * r2));
    wf.epsilon * wf.alpha() * (fpp * g * g + 4.0 * fp * g * gp + 2.0 * f * (gp * gp + g * gpp))
}

#[cfg(test)]
// The reference values (r, u, du/dr) are copied verbatim from the
// explorer page's JavaScript.
#[allow(clippy::unreadable_literal)]
pub(crate) mod tests {
    use super::*;

    /// The explorer page's defaults (kJ/mol there) in Kelvin: the
    /// dispersion minimum at 3.5 A with r_c / sigma = 2. The switch runs
    /// from 1.8 A (beyond the bond length) to 2.8 A, delta = 0.05.
    pub(crate) fn page_kick(bond: KickBond, kh: Option<f64>) -> Kick {
        let k = KELVIN_PER_KJ_PER_MOL;
        let wf = wf_at_minimum(3.5, 1.0 * k, 2.0);
        Kick::new(
            bond,
            1.7,
            100.0 * k,
            2.6,
            10.0 * k,
            kh,
            wf.epsilon,
            wf.sigma,
            wf.cutoff,
            CoordinationPenalty::new(50.0 * k, 2.8, 1.0, 0.05),
        )
        .unwrap()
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
                let (ur, dur) = kick.energy_derivative(r);
                let tol = 1e-10 * (1.0 + u.abs()) * k;
                assert!(
                    (ur - u * k).abs() < tol,
                    "{bond:?} u({r}) = {ur}, page {}",
                    u * k
                );
                assert!(
                    (dur - du * k).abs() < 1e-9 * (1.0 + du.abs()) * k,
                    "{bond:?} du({r})"
                );
            }
            // The page's curvatures and cut-off.
            assert!((kick.dispersion_curvature - 4.408163265306127 * k).abs() < 1e-9 * k);
            assert!((kick.cutoff() - 6.062177826491071).abs() < 1e-12);
        }
        assert_eq!(
            page_kick(KickBond::Morse { beta: 2.5 }, Some(1.0)).bond_curvature,
            1250.0 * k
        );
        let wf = page_kick(KickBond::WangFrenkel { cutoff_ratio: 2.0 }, Some(150.0 * k));
        assert!((wf.bond_curvature - 1868.5121107266455 * k).abs() < 1e-9 * k);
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
            // Extrema: value and zero slope.
            for (r, u) in [
                (kick.bond_distance, -kick.bond_depth),
                (kick.barrier_distance, kick.barrier_height),
                (kick.dispersion_distance, -kick.dispersion_depth),
            ] {
                let (ur, dur) = kick.energy_derivative(r);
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
            let kmax = kick.bond_curvature.max(kick.barrier_curvature);
            let du = |r: f64| kick.energy_derivative(r).1;
            for r in [
                kick.bond_distance,
                kick.barrier_distance,
                kick.dispersion_distance,
            ] {
                let (a, da) = kick.energy_derivative(r - h);
                let (b, db) = kick.energy_derivative(r + h);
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
            // Zero beyond the cut-off; the virial is -r du/dr.
            assert_eq!(kick.energy_virial(kick.cutoff().powi(2)), (0.0, 0.0));
            for r in [1.0, 1.8, 2.4, 3.1, 4.0, 5.5] {
                let h = 1e-6;
                let fd = -r * (kick.energy_derivative(r + h).0 - kick.energy_derivative(r - h).0)
                    / (2.0 * h);
                let (vir, _) = kick.energy_virial(r * r);
                assert!(
                    (vir - fd).abs() < 1e-5 * (1.0 + fd.abs()),
                    "{bond:?} virial at {r}"
                );
            }
        }
    }

    #[test]
    fn inconsistent_geometries_are_rejected() {
        let pen = CoordinationPenalty::new(1.0, 2.8, 1.0, 0.05);
        let morse = KickBond::Morse { beta: 2.5 };
        // The page's dispersion well: minimum at 3.5 A, cut-off 6.06 A.
        let wf = wf_at_minimum(3.5, 1.0, 2.0);
        let (s, c) = (wf.sigma, wf.cutoff);
        assert!(Kick::new(morse, 1.7, 100.0, 2.6, 10.0, None, 1.0, s, c, pen).is_ok());
        // Barrier outside the wells.
        assert!(Kick::new(morse, 1.7, 100.0, 3.6, 10.0, None, 1.0, s, c, pen).is_err());
        // Barrier below the bond well.
        assert!(Kick::new(morse, 1.7, 100.0, 2.6, -200.0, None, 1.0, s, c, pen).is_err());
        // A curvature that makes a segment non-monotonic.
        assert!(Kick::new(morse, 1.7, 100.0, 2.6, 10.0, Some(1.0e6), 1.0, s, c, pen).is_err());
        // A cut-off below sigma.
        assert!(Kick::new(morse, 1.7, 100.0, 2.6, 10.0, None, 1.0, s, 0.9 * s, pen).is_err());
        // A switch reaching beyond the cut-off.
        let wide = CoordinationPenalty::new(1.0, 7.0, 1.0, 0.05);
        assert!(Kick::new(morse, 1.7, 100.0, 2.6, 10.0, None, 1.0, s, c, wide).is_err());
        // Not a number, anywhere: NaN slips through every `<=` check,
        // so it is screened first.
        assert!(Kick::new(morse, f64::NAN, 100.0, 2.6, 10.0, None, 1.0, s, c, pen).is_err());
        assert!(Kick::new(morse, 1.7, 100.0, 2.6, f64::NAN, None, 1.0, s, c, pen).is_err());
        assert!(
            Kick::new(
                morse,
                1.7,
                100.0,
                2.6,
                10.0,
                Some(f64::INFINITY),
                1.0,
                s,
                c,
                pen
            )
            .is_err()
        );
        let nan = CoordinationPenalty::new(1.0, 2.8, 1.0, f64::NAN);
        assert!(Kick::new(morse, 1.7, 100.0, 2.6, 10.0, None, 1.0, s, c, nan).is_err());
        // A switch starting inside the bond length: s(r_b) < 1.
        let early = CoordinationPenalty::new(1.0, 2.8, 1.2, 0.05);
        assert!(Kick::new(morse, 1.7, 100.0, 2.6, 10.0, None, 1.0, s, c, early).is_err());
    }
}
