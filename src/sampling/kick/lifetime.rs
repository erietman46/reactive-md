//! The dimer lifetime correlation functions of box 1 (the
//! `kick_lifetime` table, `docs/kick/dimer-sampling.md`): per method, the
//! dimers of a time origin that are still dimers a lag later.

use super::{KickMethod, KickSnapshot};
use crate::coordination::CoordinationPenalty;
use crate::io::table::Table;
use crate::sampling::clusters::commitment::Commitment;
use crate::sampling::clusters::lifetime::survival;
use crate::sampling::clusters::states::NEITHER;
use crate::system::fixed_distance2;

/// The sums of the correlation functions per bin of the correlator.
pub struct Lifetime {
    methods: Vec<KickMethod>,
    /// Per bin, per column: the summed correlation and its summed
    /// normalization.
    sums: Vec<Vec<[f64; 2]>>,
}

impl Lifetime {
    /// The correlation functions of `methods` over `bins` bins.
    pub fn new(methods: &[KickMethod], bins: usize) -> Lifetime {
        let columns = Lifetime::names(methods).len();
        Lifetime {
            methods: methods.to_vec(),
            sums: vec![vec![[0.0; 2]; columns]; bins],
        }
    }

    /// The column names per method: `hard_intermittent`,
    /// `hard_continuous`, `coordination`, `stable_states`.
    fn names(methods: &[KickMethod]) -> Vec<&'static str> {
        methods
            .iter()
            .flat_map(|m| match m {
                KickMethod::Hard => &["hard_intermittent", "hard_continuous"][..],
                KickMethod::Coordination => &["coordination"][..],
                KickMethod::StableStates => &["stable_states"][..],
            })
            .copied()
            .collect()
    }

    /// Correlate the time origin `origin` with the current sample `now`
    /// into `bin` (lattice spacing `spacing`); `commitments` hold per
    /// method the sample at which every particle's committed state last
    /// changed.
    ///
    /// # Panics
    ///
    /// With a Coordination method and no `switch` (a Kick potential
    /// always has one).
    pub fn add(
        &mut self,
        bin: usize,
        origin: &KickSnapshot,
        now: &KickSnapshot,
        commitments: &[Commitment],
        switch: Option<CoordinationPenalty>,
        spacing: [f64; 3],
    ) {
        let (states0, states) = (&origin.states, &now.states);
        let mut sums = self.sums[bin].iter_mut();
        for (k, m) in self.methods.iter().enumerate() {
            let (labels0, labels) = (&states0.labels[k], &states.labels[k]);
            let survived = || survival(labels0, labels, commitments[k].since(), states0.sample);
            match m {
                KickMethod::Hard => {
                    let s = survived();
                    for c in [s.same_partner, s.unbroken] {
                        let sum = sums.next().unwrap();
                        sum[0] += c;
                        sum[1] += s.dimers;
                    }
                }
                KickMethod::StableStates => {
                    let s = survived();
                    let sum = sums.next().unwrap();
                    sum[0] += s.unbroken;
                    sum[1] += s.dimers;
                }
                KickMethod::Coordination => {
                    let pen = switch.expect("validation: a Kick potential has the switch");
                    let s = sums.next().unwrap();
                    // Particles in a dimer at the origin: labels below NEITHER.
                    for i in (0..labels0.len()).filter(|&i| labels0[i] < NEITHER) {
                        let (w0, p) = (origin.weights[i], labels0[i] as usize);
                        let lattice = &states.lattice;
                        let r2 = fixed_distance2(lattice[p].0, lattice[i].0, spacing);
                        s[0] += w0 * pen.switch(r2).0;
                        s[1] += w0 * w0;
                    }
                }
            }
        }
    }

    /// One row per lag `(bin, lag, correlations)` of `lags`: `time_fs`
    /// (`interval` fs per sample), `correlations` (the time origins), then
    /// per column the summed correlation over its summed normalization
    /// (NaN without a dimer at any origin).
    pub fn table(&self, lags: &[(usize, usize, f64)], interval: f64) -> Table {
        let mut names = vec!["time_fs", "correlations"];
        names.extend(Lifetime::names(&self.methods));
        let mut table = Table::new(&names, &["correlations"]);
        for &(bin, lag, n) in lags {
            let mut row = vec![lag as f64 * interval, n];
            row.extend(self.sums[bin].iter().map(
                |[c, norm]| {
                    if *norm > 0.0 { c / norm } else { f64::NAN }
                },
            ));
            table.push_row(&row);
        }
        table
    }
}
