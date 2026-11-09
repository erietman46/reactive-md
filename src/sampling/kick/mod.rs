//! The dimers and monomers of a Kick potential (`Sampling.KickStates`,
//! `kick-dimer-sampling.md`): every sample classifies the particles of
//! every box by each method of `Methods` ([`states`]) and adds the counts
//! to the `kick_states` table.

pub mod states;

use crate::input::KickStatesInput;
use crate::io::table::Table;
use crate::potentials::ForceField;
use crate::sampling::Sampler;
use crate::sampling::blocks::{Blocks, box_statistics_table};
use crate::system::Ensemble;
use states::{Cutoffs, Neighbors};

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
}

/// The Kick states sampler.
pub struct KickStates {
    methods: Vec<KickMethod>,
    cutoffs: Cutoffs,
    /// Per box, per sample: the particles, then per method the monomers,
    /// dimers and particles in neither state.
    blocks: Vec<Blocks>,
}

impl KickStates {
    /// The sampler of `input` on the Kick ensemble `ens`.
    ///
    /// # Panics
    ///
    /// Without a Kick potential (validation requires one).
    pub fn new(ens: &Ensemble, input: &KickStatesInput) -> KickStates {
        let ForceField::Kick(kick) = &ens.components[0].force_field else {
            panic!("KickStates needs a Kick potential");
        };
        let len = 1 + 3 * input.methods.len();
        KickStates {
            methods: input.methods.clone(),
            cutoffs: input.cutoffs(kick),
            blocks: (0..ens.nbox()).map(|_| Blocks::new(len)).collect(),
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

impl Sampler for KickStates {
    fn sample(&mut self, ens: &mut Ensemble) {
        for (sys, blocks) in ens.systems.iter_mut().zip(&mut self.blocks) {
            let nb = Neighbors::of(sys, self.cutoffs);
            let mut values = vec![sys.npart() as f64];
            for &m in &self.methods {
                values.extend(nb.counts(m, self.cutoffs));
            }
            blocks.add(&values);
        }
    }

    fn tables(&self, _ens: &Ensemble) -> Vec<(&'static str, Table)> {
        vec![("kick_states", self.table())]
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
        let input: KickStatesInput = serde_json::from_str("{}").unwrap();
        let mut states = KickStates::new(&ens, &input);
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
}
