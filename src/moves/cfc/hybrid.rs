//! The hybrid move of a fractional group: below `SwapSwitch` the
//! reinsertion, above `ChangeSwitch` the identity change (Brick
//! `NVPT_hybrid.f`).

use super::{Site, sites_energy};
use crate::moves::accept::{accept, boltzmann_factor};
use crate::random::select_int;
use crate::system::Ensemble;

impl Ensemble {
    /// The hybrid move of group `g`: below `SwapSwitch` the reinsertion,
    /// above `ChangeSwitch` the identity change, else nothing.
    pub fn cfc_hybrid(&mut self, g: usize) {
        let lambda = self.fractionals[g].lambda;
        if lambda < self.cfc.swap_switch {
            self.cfc_reinsertion(g);
        } else if lambda > self.cfc.change_switch {
            self.cfc_identity_change(g);
        }
    }

    /// The fractional molecule to a random position of its box
    /// (`NVPT_hybrid.f`): `exp(-beta dU)`.
    fn cfc_reinsertion(&mut self, g: usize) {
        let f = &self.fractionals[g];
        let (b, lambda) = (f.box_, f.lambda_lj(f.lambda));
        let position = self.random_position(b);
        self.ensure_list(b);
        let old = self.member_site(g, lambda);
        let new = Site { position, ..old };
        let (vo, uo) = sites_energy(&self.systems[b], &[old]);
        let (vn, un) = sites_energy(&self.systems[b], &[new]);
        let accepted = accept(&mut self.rng, boltzmann_factor(self.beta, uo, un));
        self.fractionals[g].swap.record(accepted);
        if accepted {
            let sys = &mut self.systems[b];
            let p = &mut sys.fractional[old.frac.expect("a member")].particle;
            p.position = position;
            p.image = [0; 3];
            sys.etotal += un - uo;
            sys.vtotal += vn - vo;
        }
    }

    /// The fractional molecule and a random whole one of its species and
    /// box trade places (`NVPT_hybrid.f`): `exp(-beta dU)`.
    fn cfc_identity_change(&mut self, g: usize) {
        let f = &self.fractionals[g];
        let (b, s, lambda) = (f.box_, f.species, f.lambda_lj(f.lambda));
        let candidates: Vec<usize> = (0..self.systems[b].npart())
            .filter(|&i| self.systems[b].particles.get(i).species() == s)
            .collect();
        // No whole molecule to change with: no trial, as Brick's
        // `NVPT_hybrid.f` returns before it counts one.
        if candidates.is_empty() {
            return;
        }
        let w = candidates[select_int(&mut self.rng, candidates.len())];
        self.ensure_list(b);
        let sys = &self.systems[b];
        let m = self.member_site(g, lambda);
        let whole = Site::whole(sys, w);
        let (vo, uo) = sites_energy(sys, &[m, whole]);
        let (vn, un) = sites_energy(sys, &[Site { lambda: 1.0, ..m }, Site { lambda, ..whole }]);
        let accepted = accept(&mut self.rng, boltzmann_factor(self.beta, uo, un));
        self.fractionals[g].change.record(accepted);
        if accepted {
            // Same species: the identities trade by trading places.
            let sys = &mut self.systems[b];
            let k = m.frac.expect("a member");
            let fp = &mut sys.fractional[k].particle;
            let mut wp = sys.particles.get_mut(w);
            let (position, image) = (wp.position(), wp.image());
            wp.set_position(fp.position);
            wp.set_image(fp.image);
            fp.position = position;
            fp.image = image;
            sys.note_relocated(w);
            sys.etotal += un - uo;
            sys.vtotal += vn - vo;
        }
    }
}
