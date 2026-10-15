//! The energies of the fractional molecules of the CFC moves
//! (`crate::moves::cfc`): a fractional molecule interacts with
//! the whole ones at its scale `lambda`, with another fractional one at
//! the product of both scales (Brick-CFCMC `energy_intermolecular.f`),
//! through the soft core of `PairPotential::virial_energy_lambda`.

use crate::neighbors::WalkMode;
use crate::system::{Fixed, System, fixed_distance2};

impl System {
    /// The virial and energy `(vir, upot)` of a particle of `species` at
    /// `position` with interaction scale `lambda` (1: a whole particle)
    /// with the whole particles but `exclude` and the fractional ones
    /// whose index is not in `skip`. [`WalkMode::Auto`] needs fresh
    /// lists.
    pub fn probe_lambda(
        &self,
        position: [f64; 3],
        species: usize,
        lambda: f64,
        exclude: Option<usize>,
        skip: &[usize],
        mode: WalkMode,
    ) -> (f64, f64) {
        let q = self.particles.lattice_point(position);
        let (mut vir, mut upot) = if lambda >= 1.0 {
            self.epart_wholes(q, exclude, species, mode)
        } else {
            self.probe_wholes(q, exclude, species, mode, |k, r2| {
                k.virial_energy_lambda(r2, lambda)
            })
        };
        let (v, u) = self.fractional_terms(q, species, lambda, skip);
        vir += v;
        upot += u;
        (vir, upot)
    }

    /// The virial and energy of a particle of `species` at the lattice
    /// point `q`, interaction scale `lambda`, with the fractional
    /// particles whose index is not in `skip` (each pair at the product
    /// of the scales; a fractional particle's position, kept apart from
    /// the store, is taken to its lattice point).
    pub(crate) fn fractional_terms(
        &self,
        q: [Fixed; 3],
        species: usize,
        lambda: f64,
        skip: &[usize],
    ) -> (f64, f64) {
        let s = self.particles.spacing();
        let (mut vir, mut upot) = (0.0, 0.0);
        for (k, f) in self.fractional.iter().enumerate() {
            if skip.contains(&k) {
                continue;
            }
            let r2 = fixed_distance2(self.particles.lattice_point(f.particle.position), q, s);
            let (dvir, dupot) = self
                .pair_potentials
                .pair(species, f.particle.species)
                .virial_energy_lambda(r2, lambda * f.lambda);
            upot += dupot;
            vir += dvir;
        }
        (vir, upot)
    }

    /// The virial and energy of every pair with a fractional particle:
    /// each fractional one with the whole ones (full scan) and with the
    /// fractional ones after it.
    pub(crate) fn fractional_energy(&self) -> (f64, f64) {
        let (mut vir, mut upot) = (0.0, 0.0);
        let mut skip = Vec::with_capacity(self.fractional.len());
        for (k, f) in self.fractional.iter().enumerate() {
            skip.push(k);
            let p = &f.particle;
            let (v, u) = self.probe_lambda(
                p.position,
                p.species,
                f.lambda,
                None,
                &skip,
                WalkMode::FullScan,
            );
            vir += v;
            upot += u;
        }
        (vir, upot)
    }
}
