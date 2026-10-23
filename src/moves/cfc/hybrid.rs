//! The hybrid moves of a fractional group: below `SwapSwitch` the swap
//! of its type, above `ChangeSwitch` the identity change (Brick
//! `NVPT_hybrid.f`, `RXMC_hybrid.f`).

use super::{FractionalKind, Site, sites_energy, sites_tail};
use crate::moves::accept::{accept, boltzmann_factor};
use crate::moves::reaction::ln_count_factor;
use crate::system::{Ensemble, FracParticle};

impl Ensemble {
    /// The hybrid move of group `g`: below `SwapSwitch` the swap of its
    /// type, above `ChangeSwitch` the identity change, else nothing.
    pub fn cfc_hybrid(&mut self, g: usize) {
        let lambda = self.fractionals[g].lambda;
        let swap = lambda < self.cfc.swap_switch;
        if !swap && lambda <= self.cfc.change_switch {
            return;
        }
        match (self.fractionals[g].kind, swap) {
            (FractionalKind::Nvt(_), true) => self.cfc_reinsertion(g),
            (FractionalKind::Nvt(_), false) => self.cfc_nvt_change(g),
            (FractionalKind::Reaction(_), true) => self.cfc_reaction_swap(g),
            (FractionalKind::Reaction(_), false) => self.cfc_reaction_change(g),
        }
    }

    /// The fractional molecule to a random position of its box
    /// (`NVPT_hybrid.f`): `exp(-beta dU)`.
    fn cfc_reinsertion(&mut self, g: usize) {
        let f = &self.fractionals[g];
        let (b, lambda) = (f.box_, f.lambda_lj(f.lambda));
        let position = self.random_position(b);
        self.ensure_list(b);
        let old = self.member_sites(g, lambda);
        let new = [Site { position, ..old[0] }];
        let (vo, uo) = sites_energy(&self.systems[b], &old);
        let (vn, un) = sites_energy(&self.systems[b], &new);
        let accepted = accept(&mut self.rng, boltzmann_factor(self.beta, uo, un));
        self.fractionals[g].swap.record(accepted);
        if accepted {
            let sys = &mut self.systems[b];
            let p = &mut sys.fractional[old[0].frac.expect("a member")].particle;
            p.position = position;
            p.image = [0; 3];
            sys.etotal += un - uo;
            sys.vtotal += vn - vo;
        }
    }

    /// The fractional molecule and a random whole one of its species and
    /// box trade places (`NVPT_hybrid.f`): `exp(-beta dU)`.
    fn cfc_nvt_change(&mut self, g: usize) {
        let FractionalKind::Nvt(s) = self.fractionals[g].kind else {
            unreachable!("an NVT group")
        };
        let f = &self.fractionals[g];
        let (b, lambda) = (f.box_, f.lambda_lj(f.lambda));
        // No whole molecules to change with: no trial, as Brick's
        // `NVPT_hybrid.f` returns before it counts one.
        let Some(picked) = self.pick_wholes(b, &[s]) else {
            return;
        };
        let w = picked[0];
        self.ensure_list(b);
        let sys = &self.systems[b];
        let m = self.member_sites(g, lambda)[0];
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

    /// The fractional reactants replaced by fractional products at
    /// random positions, or back (`RXMC_hybrid.f`): `exp(-beta dU +
    /// W(new step) - W(old step) + sum_new (ln V + LnQ) - sum_old (ln V +
    /// LnQ))`.
    fn cfc_reaction_swap(&mut self, g: usize) {
        let f = &self.fractionals[g];
        let (b, step, lambda_f, lambda) = (f.box_, f.step, f.lambda, f.lambda_lj(f.lambda));
        let new_step = 1 - step;
        let old = self.member_sites(g, lambda);
        let new: Vec<Site> = self
            .group_species(g, new_step)
            .into_iter()
            .map(|species| Site {
                species,
                position: self.random_position(b),
                lambda,
                whole: None,
                frac: None,
            })
            .collect();
        self.ensure_list(b);
        let sys = &self.systems[b];
        let (vo, uo) = sites_energy(sys, &old);
        // The new molecules do not see the old ones they replace: those
        // stay sites (skipped by the probes) at scale 0.
        let mut sites: Vec<Site> = old.iter().map(|s| Site { lambda: 0.0, ..*s }).collect();
        sites.extend(&new);
        let (vn, un) = sites_energy(sys, &sites);
        let (vt, ut) = sites_tail(sys, &old, &sites);
        let (vn, un) = (vn + vt, un + ut);
        let f = &self.fractionals[g];
        let dw = f.w(new_step, lambda_f) - f.w(step, lambda_f);
        let ln_v = sys.box_.volume().ln();
        let ideal: f64 = new.iter().map(|s| ln_v + self.ln_q[s.species]).sum::<f64>()
            - old.iter().map(|s| ln_v + self.ln_q[s.species]).sum::<f64>();
        let factor = (-self.beta * (un - uo) + dw + ideal).exp();
        let accepted = accept(&mut self.rng, factor);
        self.fractionals[g].swap.record(accepted);
        if accepted {
            for k in self.members(g).into_iter().rev() {
                self.systems[b].fractional.remove(k);
            }
            for site in &new {
                let particle =
                    self.components[site.species].make_particle(site.position, site.species);
                self.systems[b].fractional.push(FracParticle {
                    particle,
                    group: g,
                    lambda,
                });
            }
            self.fractionals[g].step = new_step;
            self.systems[b].etotal += un - uo;
            self.systems[b].vtotal += vn - vo;
        }
    }

    /// The fractional group becomes whole and random whole molecules of
    /// the other side of the reaction fractional (`RXMC_hybrid.f`):
    /// `prod_s N_s! / (N_s + n_old,s - n_new,s)! exp(-beta dU + W(new
    /// step) - W(old step))`, `N` the whole counts.
    fn cfc_reaction_change(&mut self, g: usize) {
        let f = &self.fractionals[g];
        let (b, step, lambda_f, lambda) = (f.box_, f.step, f.lambda, f.lambda_lj(f.lambda));
        let new_step = 1 - step;
        let species_new = self.group_species(g, new_step);
        // No whole molecules to change with: no trial, as Brick's
        // `RXMC_hybrid.f` returns before it counts one.
        let Some(picked) = self.pick_wholes(b, &species_new) else {
            return;
        };
        self.ensure_list(b);
        let sys = &self.systems[b];
        let members = self.member_sites(g, lambda);
        let wholes: Vec<Site> = picked.iter().map(|&w| Site::whole(sys, w)).collect();
        let old: Vec<Site> = members.iter().chain(&wholes).copied().collect();
        let new: Vec<Site> = members
            .iter()
            .map(|s| Site { lambda: 1.0, ..*s })
            .chain(wholes.iter().map(|s| Site { lambda, ..*s }))
            .collect();
        let (vo, uo) = sites_energy(sys, &old);
        let (vn, un) = sites_energy(sys, &new);
        let (vt, ut) = sites_tail(sys, &old, &new);
        let (vn, un) = (vn + vt, un + ut);
        let f = &self.fractionals[g];
        let dw = f.w(new_step, lambda_f) - f.w(step, lambda_f);
        let mut ln_factor = -self.beta * (un - uo) + dw;
        let species_old = self.group_species(g, step);
        for s in 0..self.components.len() {
            let count = |list: &[usize]| list.iter().filter(|&&t| t == s).count() as i32;
            let dn = count(&species_old) - count(&species_new);
            if dn != 0 {
                ln_factor += ln_count_factor(sys.npart_of_species(s), dn);
            }
        }
        let accepted = accept(&mut self.rng, ln_factor.exp());
        self.fractionals[g].change.record(accepted);
        if accepted {
            self.make_whole(g);
            self.make_fractional(g, b, picked, lambda);
            self.fractionals[g].step = new_step;
            self.systems[b].etotal += un - uo;
            self.systems[b].vtotal += vn - vo;
        }
    }

    /// The molecules of group `g` become whole particles of its box.
    fn make_whole(&mut self, g: usize) {
        let b = self.fractionals[g].box_;
        for k in self.members(g).into_iter().rev() {
            let fp = self.systems[b].fractional.remove(k);
            self.systems[b].add_particle(fp.particle);
        }
    }

    /// The whole particles `picked` of box `b` become the molecules of
    /// group `g` at scale `lambda`.
    fn make_fractional(&mut self, g: usize, b: usize, picked: Vec<usize>, lambda: f64) {
        let sys = &mut self.systems[b];
        for particle in sys.remove_particles(picked) {
            sys.fractional.push(FracParticle {
                particle,
                group: g,
                lambda,
            });
        }
    }
}
