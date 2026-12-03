//! The dimers and monomers of a Kick potential (`Sampling.KickStates`,
//! `docs/kick/dimer-sampling.md`): every sample classifies the particles of
//! every box by each method of `Methods` ([`states`]) and adds the counts
//! to the `kick_states` table. With `Lifetime` or `Diffusion` the
//! samples of box 1 also go to a [`Correlator`] for the lifetimes
//! ([`lifetime`]) and the state-gated displacements ([`Diffusion`]). The
//! machinery that does not depend on the Kick potential lives in
//! [`crate::sampling::clusters`].

pub mod lifetime;
pub mod states;

use crate::coordination::CoordinationPenalty;
use crate::input::KickStatesInput;
use crate::io::table::Table;
use crate::potentials::ForceField;
use crate::sampling::Sampler;
use crate::sampling::blocks::{Blocks, box_statistics_table};
use crate::sampling::clusters::commitment::Commitment;
use crate::sampling::clusters::correlator::Correlator;
use crate::sampling::clusters::diffusion::Diffusion;
use crate::sampling::clusters::states::{Criterion, Cutoffs, Snapshot, counts};
use crate::system::{Ensemble, System};
use lifetime::Lifetime;
use states::{Neighbors, coordination_counts};

crate::input::input_enum! {
    /// How a particle is classified as a monomer or a dimer.
    pub enum KickMethod {
        /// A hard bond cut-off (`BondCutoff`).
        Hard = "Hard",
        /// The coordination number of the penalty's switch.
        Coordination = "Coordination",
        /// Stable dimers (`DimerCutoff`) and stable monomers
        /// (`MonomerCutoff`), the window between them unassigned.
        StableStates = "StableStates",
    }
}

impl KickMethod {
    /// Every method, the default of `Methods`.
    pub const ALL: [KickMethod; 3] = [
        KickMethod::Hard,
        KickMethod::Coordination,
        KickMethod::StableStates,
    ];

    /// The prefix of the method's table columns.
    fn prefix(self) -> &'static str {
        match self {
            KickMethod::Hard => "hard",
            KickMethod::Coordination => "coordination",
            KickMethod::StableStates => "stable",
        }
    }

    /// The name of the count of particles in neither state, if any.
    fn neither(self) -> Option<&'static str> {
        match self {
            KickMethod::Hard => Some("other"),
            KickMethod::Coordination => None,
            KickMethod::StableStates => Some("unassigned"),
        }
    }

    /// The whole-particle criterion of the method (not Coordination).
    fn criterion(self) -> Option<Criterion> {
        match self {
            KickMethod::Hard => Some(Criterion::Hard),
            KickMethod::Coordination => None,
            KickMethod::StableStates => Some(Criterion::StableStates),
        }
    }
}

/// The classification of box 1 at one sample: a time origin of the
/// correlator, or the sample it is correlated with.
#[derive(Debug, Clone)]
pub struct KickSnapshot {
    /// Per method the label of every particle ([`Neighbors::labels`])
    /// and the lattice points and image counts.
    pub states: Snapshot,
    /// Per particle the switch of its strongest neighbor (Coordination).
    pub weights: Vec<f64>,
}

/// The time evolution of box 1 (molecular dynamics).
struct Dynamics {
    correlator: Correlator<KickSnapshot>,
    /// The time between two samples in fs.
    interval: f64,
    samples: usize,
    /// Per method the committed states (StableStates keeps the last
    /// stable state through the unassigned window).
    commitments: Vec<Commitment>,
    lifetime: Option<Lifetime>,
    diffusion: Option<Diffusion>,
    switch: Option<CoordinationPenalty>,
}

/// The Kick states sampler.
pub struct KickStates {
    methods: Vec<KickMethod>,
    cutoffs: Cutoffs,
    /// Per box, per sample: the particles, then per method the monomers,
    /// dimers and particles in neither state.
    blocks: Vec<Blocks>,
    dynamics: Option<Dynamics>,
}

impl KickStates {
    /// The sampler of `input` on the Kick ensemble `ens`, one sample
    /// every `interval` fs (molecular dynamics; `None`: no time
    /// correlations).
    ///
    /// # Panics
    ///
    /// Without a Kick potential (validation requires one), or with
    /// time correlations but no `interval`.
    pub fn new(ens: &Ensemble, input: &KickStatesInput, interval: Option<f64>) -> KickStates {
        let ForceField::Kick(kick) = &ens.components[0].force_field else {
            panic!("KickStates needs a Kick potential");
        };
        let len = 1 + 3 * input.methods.len();
        let dynamics = input.time_correlations().then(|| {
            let correlator = Correlator::new(
                input.correlator,
                input.order_n_blocks,
                input.order_n_block_elements,
                input.max_lag,
                input.origin_interval,
            );
            let n = ens.systems[0].npart();
            let criteria = input
                .methods
                .iter()
                .enumerate()
                .filter_map(|(k, m)| m.criterion().map(|c| (k, c)))
                .collect();
            Dynamics {
                lifetime: input
                    .lifetime
                    .then(|| Lifetime::new(&input.methods, correlator.bins())),
                diffusion: input
                    .diffusion
                    .then(|| Diffusion::new(criteria, correlator.bins())),
                correlator,
                interval: interval.expect("validation: time correlations need molecular dynamics"),
                samples: 0,
                commitments: input
                    .methods
                    .iter()
                    .map(|&m| Commitment::new(n, m == KickMethod::StableStates))
                    .collect(),
                switch: ens.systems[0].coordination,
            }
        });
        KickStates {
            methods: input.methods.clone(),
            cutoffs: input.cutoffs(kick),
            blocks: (0..ens.nbox()).map(|_| Blocks::new(len)).collect(),
            dynamics,
        }
    }

    /// Two rows per box, `mean` and `std` (block averages): `box`,
    /// `particles`, per method `<method>_monomers`, `<method>_dimers`,
    /// `<method>_other` (Hard) or `<method>_unassigned` (StableStates),
    /// and `<method>_dimer_fraction` (twice the summed dimers over the
    /// summed particles).
    pub fn table(&self) -> Table {
        let mut names = vec!["box".to_string(), "particles".to_string()];
        for m in &self.methods {
            let p = m.prefix();
            names.push(format!("{p}_monomers"));
            names.push(format!("{p}_dimers"));
            if let Some(neither) = m.neither() {
                names.push(format!("{p}_{neither}"));
            }
            names.push(format!("{p}_dimer_fraction"));
        }
        let methods = self.methods.clone();
        box_statistics_table(&names, &self.blocks, move |n, sums| {
            let mut values = vec![sums[0] / n];
            for (m, c) in methods.iter().zip(sums[1..].chunks(3)) {
                values.extend([c[0] / n, c[1] / n]);
                if m.neither().is_some() {
                    values.push(c[2] / n);
                }
                values.push(if sums[0] > 0.0 {
                    2.0 * c[1] / sums[0]
                } else {
                    0.0
                });
            }
            values
        })
    }
}

impl Dynamics {
    /// Correlate box 1, `sys`, with its walk `nb` and per method its
    /// `labels`, with the stored time origins, after updating the
    /// committed states.
    fn sample(&mut self, sys: &System, nb: &Neighbors, labels: Vec<Vec<u32>>) {
        assert_eq!(
            sys.npart(),
            self.commitments[0].committed().len(),
            "KickStates time correlations require a constant particle count"
        );
        let now = KickSnapshot {
            states: Snapshot {
                sample: self.samples,
                labels,
                lattice: sys.particles.save_positions_images(),
            },
            weights: nb.strongest.iter().map(|s| s.1).collect(),
        };
        for (commitment, labels) in self.commitments.iter_mut().zip(&now.states.labels) {
            commitment.update(labels, self.samples);
        }
        let spacing = sys.particles.spacing();
        let Dynamics {
            correlator,
            commitments,
            lifetime,
            diffusion,
            switch,
            ..
        } = self;
        correlator.sample(&now, |bin, origin| {
            if let Some(lifetime) = lifetime {
                lifetime.add(bin, origin, &now, commitments, *switch, spacing);
            }
            if let Some(diffusion) = diffusion {
                diffusion.add(bin, &origin.states, &now.states, commitments, spacing);
            }
        });
        self.samples += 1;
    }
}

impl Sampler for KickStates {
    fn sample(&mut self, ens: &mut Ensemble) {
        for b in 0..ens.nbox() {
            let nb = Neighbors::of(&mut ens.systems[b], self.cutoffs);
            let sys = &ens.systems[b];
            let labels: Vec<Vec<u32>> = self
                .methods
                .iter()
                .map(|&m| nb.labels(m, self.cutoffs))
                .collect();
            let mut values = vec![sys.npart() as f64];
            for (&m, l) in self.methods.iter().zip(&labels) {
                values.extend(match m {
                    KickMethod::Coordination => coordination_counts(sys),
                    _ => counts(l),
                });
            }
            self.blocks[b].add(&values);
            if let Some(dynamics) = self.dynamics.as_mut().filter(|_| b == 0) {
                dynamics.sample(sys, &nb, labels);
            }
        }
    }

    fn tables(&self, _ens: &Ensemble) -> Vec<(&'static str, Table)> {
        let mut tables = vec![("kick_states", self.table())];
        if let Some(d) = &self.dynamics {
            let lags = d.correlator.lags();
            if let Some(lifetime) = &d.lifetime {
                tables.push(("kick_lifetime", lifetime.table(&lags, d.interval)));
            }
            if let Some(diffusion) = &d.diffusion {
                tables.push(("kick_diffusion", diffusion.table(&lags, d.interval)));
            }
        }
        tables
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::system::testing::{ensemble, kick_morse};

    #[test]
    fn the_table_averages_the_counts_of_every_method() {
        // Two dimers at the bond length and two monomers, unmoved.
        let mut ens = ensemble(&[kick_morse(300.0)], &[&[6]], 30.0, 300.0, 1);
        let sites = [
            [2.0, 2.0, 2.0],
            [3.7, 2.0, 2.0],
            [12.0, 12.0, 2.0],
            [12.0, 13.7, 2.0],
            [22.0, 22.0, 22.0],
            [2.0, 22.0, 12.0],
        ];
        for (i, r) in sites.into_iter().enumerate() {
            ens.systems[0].particles.get_mut(i).move_to(r);
        }
        ens.systems[0].invalidate_neighbor_list();
        ens.systems[0].coordination_reset();
        let input: KickStatesInput = serde_json::from_str("{}").unwrap();
        let mut states = KickStates::new(&ens, &input, None);
        for _ in 0..3 {
            states.sample(&mut ens);
        }
        let table = states.table();
        let mean: Vec<f64> = table.columns.iter().map(|c| c[0]).collect();
        // box, particles, then monomers, dimers, (neither), fraction.
        assert_eq!(
            mean,
            [
                1.0,
                6.0,
                2.0,
                2.0,
                0.0,
                2.0 / 3.0,
                2.0,
                2.0,
                2.0 / 3.0,
                2.0,
                2.0,
                0.0,
                2.0 / 3.0
            ]
        );
        assert_eq!(
            table.names[2..6],
            [
                "hard_monomers",
                "hard_dimers",
                "hard_other",
                "hard_dimer_fraction"
            ]
        );
    }

    /// Particles 2 and 3 far apart, particle 1 at the distances `r` from
    /// particle 0 along x, one sample each, 2 fs apart.
    fn scripted(input: &str, r: &[f64]) -> KickStates {
        let mut ens = ensemble(&[kick_morse(300.0)], &[&[4]], 30.0, 300.0, 1);
        let sites = [
            [5.0, 5.0, 5.0],
            [6.7, 5.0, 5.0],
            [15.0, 15.0, 15.0],
            [25.0, 25.0, 25.0],
        ];
        for (i, at) in sites.into_iter().enumerate() {
            ens.systems[0].particles.get_mut(i).move_to(at);
        }
        let input: KickStatesInput = serde_json::from_str(input).unwrap();
        let mut states = KickStates::new(&ens, &input, Some(2.0));
        for &d in r {
            ens.systems[0]
                .particles
                .get_mut(1)
                .move_to([5.0 + d, 5.0, 5.0]);
            ens.systems[0].invalidate_neighbor_list();
            states.sample(&mut ens);
        }
        states
    }

    #[test]
    fn the_lifetimes_follow_the_bond_of_a_scripted_pair() {
        // Hard (cut-off 2.6): bonded, bonded, broken, bonded, broken,
        // bonded. StableStates (1.8, 2.8): dimer, window, window, dimer,
        // monomer (absorbing), dimer.
        let r = [1.7, 2.2, 2.7, 1.7, 3.0, 1.7];
        let states = scripted(
            r#"{ "Lifetime": true, "Correlator": "Linear", "MaxLag": 5, "OriginInterval": 1 }"#,
            &r,
        );
        let tables = states.tables(&Ensemble::new(&[[1.0; 3]], 1.0, 1, &[]));
        let (name, table) = &tables[1];
        assert_eq!(*name, "kick_lifetime");
        assert_eq!(
            table.names,
            [
                "time_fs",
                "correlations",
                "hard_intermittent",
                "hard_continuous",
                "coordination",
                "stable_states"
            ]
        );
        let column = |c: usize| table.columns[c].clone();
        assert_eq!(column(0), [2.0, 4.0, 6.0, 8.0, 10.0]);
        assert_eq!(column(2), [1.0 / 3.0, 2.0 / 3.0, 0.5, 0.5, 1.0]);
        assert_eq!(column(3), [1.0 / 3.0, 0.0, 0.0, 0.0, 0.0]);
        // The excursion into the window keeps the stable dimer of origin
        // 0 up to lag 3; the monomer at sample 4 ends it.
        assert_eq!(column(5), [0.5, 0.5, 1.0, 0.0, 0.0]);
        // One order-n block of 5 elements holds every origin of the last
        // 5 samples: the same lags and values.
        let order_n = scripted(
            r#"{ "Lifetime": true, "OrderNBlocks": 1, "OrderNBlockElements": 5 }"#,
            &r,
        );
        let order_n = order_n.tables(&Ensemble::new(&[[1.0; 3]], 1.0, 1, &[]));
        assert_eq!(order_n[1].1.columns, table.columns);
        // Coordination: <w(t0) w(t0 + L)> / <w(t0)^2> of the pair's
        // switch (0 at 3.0 A).
        let ForceField::Kick(kick) = kick_morse(300.0).force_field else {
            unreachable!()
        };
        let w: Vec<f64> = r
            .iter()
            .map(|d| kick.coordination.switch(d * d).0)
            .collect();
        for lag in 1..=5 {
            let num: f64 = (0..=5 - lag).map(|t| w[t] * w[t + lag]).sum();
            let den: f64 = (0..=5 - lag).map(|t| w[t] * w[t]).sum();
            assert!((column(4)[lag - 1] - num / den).abs() < 1e-12, "lag {lag}");
        }
    }

    #[test]
    fn the_displacements_count_only_while_the_state_lasts() {
        // Particle 2: a monomer moving 3 A per sample along y, across the
        // boundary. Particles 0 and 1: a dimer across the x boundary
        // moving 2 A per sample along z for samples 0 to 2, then broken
        // (3.2 A apart) and at rest: two monomers from sample 3 on.
        let mut ens = ensemble(&[kick_morse(300.0)], &[&[3]], 30.0, 300.0, 1);
        let input: KickStatesInput = serde_json::from_str(
            r#"{ "Diffusion": true, "Correlator": "Linear", "MaxLag": 5, "OriginInterval": 1 }"#,
        )
        .unwrap();
        let mut states = KickStates::new(&ens, &input, Some(1.0));
        ens.systems[0]
            .particles
            .get_mut(2)
            .move_to([15.0, 15.0, 15.0]);
        for t in 0..6 {
            let z = 5.0 + 2.0 * f64::from(t.min(2));
            let x1 = if t < 3 { 1.2 } else { 2.7 };
            let sys = &mut ens.systems[0];
            sys.particles.get_mut(0).move_to([29.5, 5.0, z]);
            sys.particles.get_mut(1).move_to([x1, 5.0, z]);
            if t > 0 {
                let mut r = sys.particles.get(2).position();
                r[1] += 3.0;
                sys.particles.get_mut(2).move_to(r);
            }
            sys.invalidate_neighbor_list();
            states.sample(&mut ens);
        }
        let tables = states.tables(&Ensemble::new(&[[1.0; 3]], 1.0, 1, &[]));
        let (name, table) = &tables[1];
        assert_eq!(*name, "kick_diffusion");
        assert_eq!(
            table.names[2..6],
            [
                "hard_msd_monomer_A2",
                "hard_monomers",
                "hard_msd_dimer_A2",
                "hard_dimers"
            ]
        );
        assert_eq!(table.names[6], "stable_msd_monomer_A2");
        let nan = f64::NAN;
        // Lag L: particle 2 from 6 - L origins at (3 L)^2, particles 0 and
        // 1 at rest from the max(0, 3 - L) origins after the break.
        let expected = [
            [5.0, 9.0 / 5.0, 4.0, 2.0 / 5.0],
            [24.0, 6.0 / 4.0, 16.0, 1.0 / 4.0],
            [81.0, 1.0, nan, 0.0],
            [144.0, 1.0, nan, 0.0],
            [225.0, 1.0, nan, 0.0],
        ];
        for (row, want) in expected.iter().enumerate() {
            for method in [2, 6] {
                for (c, w) in want.iter().enumerate() {
                    let got = table.columns[method + c][row];
                    assert!(
                        (got - w).abs() < 1e-9 || (got.is_nan() && w.is_nan()),
                        "lag {} column {}: {got} != {w}",
                        row + 1,
                        table.names[method + c]
                    );
                }
            }
        }
    }
}
