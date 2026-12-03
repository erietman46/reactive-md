//! The dimer lifetime correlation functions of box 1 (the
//! `kick_lifetime` table, `docs/kick/dimer-sampling.md`): per method, the
//! dimers of a time origin that are still dimers a lag later.

use super::states::NEITHER;
use super::{KickMethod, Snapshot};
use crate::coordination::CoordinationPenalty;
use crate::io::table::Table;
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
    /// into `bin` (lattice spacing `spacing`); `since` holds per method
    /// the sample at which every particle's (committed) state last
    /// changed.
    ///
    /// # Panics
    ///
    /// With a Coordination method and no `switch` (a Kick potential
    /// always has one).
    pub fn add(
        &mut self,
        bin: usize,
        origin: &Snapshot,
        now: &Snapshot,
        since: &[Vec<usize>],
        switch: Option<CoordinationPenalty>,
        spacing: [f64; 3],
    ) {
        let t0 = origin.sample;
        let mut sums = self.sums[bin].iter_mut();
        for (k, m) in self.methods.iter().enumerate() {
            let (labels0, labels, since) = (&origin.labels[k], &now.labels[k], &since[k]);
            // Particles in a dimer at the origin: labels below NEITHER.
            let dimers = (0..labels0.len()).filter(|&i| labels0[i] < NEITHER);
            match m {
                KickMethod::Hard => {
                    let (mut same, mut kept, mut n) = (0.0, 0.0, 0.0);
                    for i in dimers {
                        n += 1.0;
                        same += f64::from(u8::from(labels[i] == labels0[i]));
                        kept += f64::from(u8::from(since[i] <= t0));
                    }
                    for c in [same, kept] {
                        let s = sums.next().unwrap();
                        s[0] += c;
                        s[1] += n;
                    }
                }
                KickMethod::StableStates => {
                    let (mut kept, mut n) = (0.0, 0.0);
                    for i in dimers {
                        n += 1.0;
                        kept += f64::from(u8::from(since[i] <= t0));
                    }
                    let s = sums.next().unwrap();
                    s[0] += kept;
                    s[1] += n;
                }
                KickMethod::Coordination => {
                    let pen = switch.expect("validation: a Kick potential has the switch");
                    let s = sums.next().unwrap();
                    for i in dimers {
                        let (w0, p) = (origin.weights[i], labels0[i] as usize);
                        let r2 = fixed_distance2(now.lattice[p].0, now.lattice[i].0, spacing);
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
