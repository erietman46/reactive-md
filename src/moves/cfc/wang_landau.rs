//! The Wang-Landau scheme of the CFC weight functions (Brick
//! `wang_landau.f`) and the sample weight that undoes their bias.

use super::WangLandauState;
use crate::system::Ensemble;

impl Ensemble {
    /// The weight of a sample of the averages: `exp(-sum W)` over the
    /// groups' states, which undoes the bias of the weight function
    /// (Brick `update_averages.f`, `Myweight`); 1 without fractional
    /// groups and while the Wang-Landau scheme still changes the weights.
    pub fn sample_weight(&self) -> f64 {
        if self.fractionals.is_empty()
            || matches!(self.cfc.wang_landau, WangLandauState::Learning(_))
        {
            return 1.0;
        }
        let w: f64 = self
            .fractionals
            .iter()
            .map(|f| f.w(f.box_, f.step, f.lambda))
            .sum();
        (-w).exp()
    }

    /// The Wang-Landau update after a CFC move of group `g` (`Wang_Landau_Update`).
    pub(crate) fn wang_landau_update(&mut self, g: usize) {
        let WangLandauState::Learning(_) = self.cfc.wang_landau else {
            return;
        };
        let f = &mut self.fractionals[g];
        // A modification this small no longer changes the weights:
        // Brick stops updating (`IF(Fmod(Ifrac).LT.1.0D-6) RETURN`).
        if f.modification < 1e-6 {
            return;
        }
        let i = f.index(f.box_, f.step, f.bin(f.lambda));
        f.weight[i] -= f.modification;
        f.histogram[i] += 1.0;
    }

    /// The Wang-Landau flatness check, once per equilibration cycle
    /// (`Wang_Landau_Check_For_Flatness`): a histogram whose spread is
    /// below `Flatness` times its mean over the visited blocks shifts
    /// its weights to a zero minimum, keeps them as the last flat
    /// weights, divides `Fmod` by `Fred` and starts again.
    pub fn wang_landau_check(&mut self) {
        let WangLandauState::Learning(wl) = self.cfc.wang_landau else {
            return;
        };
        let nbox = self.nbox();
        for f in &mut self.fractionals {
            let indices: Vec<usize> = f
                .blocks(nbox)
                .into_iter()
                .flat_map(|(b, step)| (0..f.bins).map(move |bin| (b, step, bin)))
                .map(|(b, step, bin)| f.index(b, step, bin))
                .collect();
            let h: Vec<f64> = indices.iter().map(|&i| f.histogram[i]).collect();
            let (min, max) = h
                .iter()
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &x| {
                    (lo.min(x), hi.max(x))
                });
            let mean = h.iter().sum::<f64>() / h.len() as f64;
            if mean > 0.0 && max - min < wl.flatness * mean {
                let wmin = indices
                    .iter()
                    .map(|&i| f.weight[i])
                    .fold(f64::INFINITY, f64::min);
                for &i in &indices {
                    f.weight[i] -= wmin;
                    f.weight_prev[i] = f.weight[i];
                    f.histogram[i] = 0.0;
                }
                f.modification /= wl.reduction;
            }
        }
    }

    /// The end of the Wang-Landau scheme (the end of the equilibration):
    /// every group keeps the weights of its last flat histogram
    /// (`Wang_Landau_Finalize_Weightfunction`; zero when none was flat).
    pub fn wang_landau_finish(&mut self) {
        let WangLandauState::Learning(_) = self.cfc.wang_landau else {
            return;
        };
        self.cfc.wang_landau = WangLandauState::Done;
        for f in &mut self.fractionals {
            f.weight.clone_from(&f.weight_prev);
        }
    }
}
