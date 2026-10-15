//! The hybrid moves of a fractional group: below `SwapSwitch` the swap
//! of its type, above `ChangeSwitch` the identity change (Brick
//! `NVPT_hybrid.f`, `GE_hybrid.f`, `RXMC_hybrid.f`).

use super::{FractionalKind, Site, sites_energy, sites_tail};
use crate::moves::accept::accept;
use crate::moves::reaction::ln_count_factor;
use crate::system::{Ensemble, FracParticle, System};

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
            (FractionalKind::Gibbs(_), true) => self.cfc_gibbs_swap(g),
            (FractionalKind::Gibbs(_), false) => self.cfc_gibbs_change(g),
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
        let accepted = accept(&mut self.rng, (-self.beta * (un - uo)).exp());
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
        let whole = Site {
            species: s,
            position: sys.particles.get(w).position(),
            lambda: 1.0,
            whole: Some(w),
            frac: None,
        };
        let (vo, uo) = sites_energy(sys, &[m, whole]);
        let (vn, un) = sites_energy(sys, &[Site { lambda: 1.0, ..m }, Site { lambda, ..whole }]);
        let accepted = accept(&mut self.rng, (-self.beta * (un - uo)).exp());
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

    /// The fractional group to random positions in the other box
    /// (`GE_hybrid.f`): `exp(-beta dU + W(new box) - W(old box) + n
    /// ln(V_new / V_old))`.
    fn cfc_gibbs_swap(&mut self, g: usize) {
        let f = &self.fractionals[g];
        let (a, lambda_f, lambda) = (f.box_, f.lambda, f.lambda_lj(f.lambda));
        let b = 1 - a;
        let old = self.member_sites(g, lambda);
        let new: Vec<Site> = old
            .iter()
            .map(|s| Site {
                position: self.random_position(b),
                frac: None,
                ..*s
            })
            .collect();
        self.ensure_list(a);
        self.ensure_list(b);
        // The energies of the group in its box (including the tail it
        // takes away) and in the other (including the tail it brings).
        let (vo, uo) = sites_energy(&self.systems[a], &old);
        let (vta, uta) = sites_tail(&self.systems[a], &old, &[]);
        let (vo, uo) = (vo - vta, uo - uta);
        let (vn, un) = sites_energy(&self.systems[b], &new);
        let (vtb, utb) = sites_tail(&self.systems[b], &[], &new);
        let (vn, un) = (vn + vtb, un + utb);
        let f = &self.fractionals[g];
        let dw = f.w(b, 0, lambda_f) - f.w(a, 0, lambda_f);
        let ln_v = (self.systems[b].box_.volume() / self.systems[a].box_.volume()).ln();
        let factor = (-self.beta * (un - uo) + dw + old.len() as f64 * ln_v).exp();
        let accepted = accept(&mut self.rng, factor);
        self.fractionals[g].swap.record(accepted);
        if accepted {
            let mut moved = Vec::new();
            for k in self.members(g).into_iter().rev() {
                moved.push(self.systems[a].fractional.remove(k));
            }
            for (mut fp, site) in moved.into_iter().rev().zip(&new) {
                fp.particle.position = site.position;
                fp.particle.image = [0; 3];
                self.systems[b].fractional.push(fp);
            }
            self.fractionals[g].box_ = b;
            self.systems[a].etotal -= uo;
            self.systems[a].vtotal -= vo;
            self.systems[b].etotal += un;
            self.systems[b].vtotal += vn;
        }
    }

    /// The fractional group becomes whole and as many random whole
    /// molecules of the other box become fractional (`GE_hybrid.f`):
    /// `prod N_a! / (N_a + n)! N_b! / (N_b - n)! exp(-beta dU + W(new
    /// box) - W(old box))`, `N` the whole counts.
    fn cfc_gibbs_change(&mut self, g: usize) {
        let f = &self.fractionals[g];
        let (a, lambda_f, lambda) = (f.box_, f.lambda, f.lambda_lj(f.lambda));
        let b = 1 - a;
        let species = self.group_species(g, 0);
        // No whole molecules to change with: no trial, as Brick's
        // `GE_hybrid.f` returns before it counts one.
        let Some(picked) = self.pick_wholes(b, &species) else {
            return;
        };
        self.ensure_list(a);
        self.ensure_list(b);
        let old_a = self.member_sites(g, lambda);
        let new_a: Vec<Site> = old_a.iter().map(|s| Site { lambda: 1.0, ..*s }).collect();
        let old_b: Vec<Site> = picked
            .iter()
            .map(|&w| Site {
                species: self.systems[b].particles.get(w).species(),
                position: self.systems[b].particles.get(w).position(),
                lambda: 1.0,
                whole: Some(w),
                frac: None,
            })
            .collect();
        let new_b: Vec<Site> = old_b.iter().map(|s| Site { lambda, ..*s }).collect();
        // The (virial, energy) changes of the group's box and the other.
        let change = |sys: &System, old: &[Site], new: &[Site]| {
            let (v_old, u_old) = sites_energy(sys, old);
            let (v_new, u_new) = sites_energy(sys, new);
            let (vt, ut) = sites_tail(sys, old, new);
            (v_new - v_old + vt, u_new - u_old + ut)
        };
        let delta = [
            change(&self.systems[a], &old_a, &new_a),
            change(&self.systems[b], &old_b, &new_b),
        ];
        let du = delta[0].1 + delta[1].1;
        let f = &self.fractionals[g];
        let dw = f.w(b, 0, lambda_f) - f.w(a, 0, lambda_f);
        let mut ln_factor = -self.beta * du + dw;
        for s in 0..self.components.len() {
            let n = species.iter().filter(|&&t| t == s).count() as i32;
            if n > 0 {
                ln_factor += ln_count_factor(self.systems[a].npart_of_species(s), n)
                    + ln_count_factor(self.systems[b].npart_of_species(s), -n);
            }
        }
        let accepted = accept(&mut self.rng, ln_factor.exp());
        self.fractionals[g].change.record(accepted);
        if accepted {
            self.make_whole(g);
            self.make_fractional(g, b, picked, lambda);
            self.fractionals[g].box_ = b;
            for (sys, (dv, du)) in [a, b].into_iter().zip(delta) {
                self.systems[sys].vtotal += dv;
                self.systems[sys].etotal += du;
            }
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
        let dw = f.w(b, new_step, lambda_f) - f.w(b, step, lambda_f);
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
        let wholes: Vec<Site> = picked
            .iter()
            .map(|&w| Site {
                species: sys.particles.get(w).species(),
                position: sys.particles.get(w).position(),
                lambda: 1.0,
                whole: Some(w),
                frac: None,
            })
            .collect();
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
        let dw = f.w(b, new_step, lambda_f) - f.w(b, step, lambda_f);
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
    fn make_fractional(&mut self, g: usize, b: usize, mut picked: Vec<usize>, lambda: f64) {
        // Highest index first: a removal moves the last particle into
        // the freed slot.
        picked.sort_unstable_by(|x, y| y.cmp(x));
        for w in picked {
            let particle = self.systems[b].remove_particle(w);
            self.systems[b].fractional.push(FracParticle {
                particle,
                group: g,
                lambda,
            });
        }
    }
}
