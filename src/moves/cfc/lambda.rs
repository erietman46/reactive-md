//! The lambda move of a fractional group (Brick `lambdamove.f`).

use super::{Site, sites_energy, sites_tail};
use crate::moves::accept::accept;
use crate::system::Ensemble;

impl Ensemble {
    /// Change the fractional parameter of group `g` (`lambdamove.f`):
    /// `exp(-beta dU + W(new) - W(old))`.
    pub fn cfc_lambda(&mut self, g: usize) {
        let f = &self.fractionals[g];
        let (b, step, old, delta) = (f.box_, f.step, f.lambda, f.lambda_move.max_step);
        let new = old + self.random_step(delta);
        if new <= 0.0 || new >= 1.0 {
            self.fractionals[g].lambda_move.record(false);
            return;
        }
        self.ensure_list(b);
        let f = &self.fractionals[g];
        let (lo, ln) = (f.lambda_lj(old), f.lambda_lj(new));
        let dw = f.w(b, step, new) - f.w(b, step, old);
        let old_sites = self.member_sites(g, lo);
        let (vo, uo) = sites_energy(&self.systems[b], &old_sites);
        let sites: Vec<Site> = old_sites
            .iter()
            .map(|s| Site { lambda: ln, ..*s })
            .collect();
        let (vn, un) = sites_energy(&self.systems[b], &sites);
        let (vt, ut) = sites_tail(&self.systems[b], &old_sites, &sites);
        let (vn, un) = (vn + vt, un + ut);
        let accepted = accept(&mut self.rng, (-self.beta * (un - uo) + dw).exp());
        self.fractionals[g].lambda_move.record(accepted);
        if accepted {
            self.set_lambda(g, new);
            self.systems[b].etotal += un - uo;
            self.systems[b].vtotal += vn - vo;
        }
    }
}
