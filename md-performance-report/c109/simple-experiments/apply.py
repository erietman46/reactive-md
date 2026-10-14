"""Applies the simple-improvement experiments to a copy of the tree.

Usage: python apply.py <src dir> <change>...   (changes: s1 s2 s3 s4 s5)

s1  kernel dispatched once per walk (single-species LJ fast path) in the
    force pass, the total energy and the MC probe energy
s2  the force update only for pairs within the largest cut-off
s3  the wrap skips coordinates already inside [0, L)
s4  branch-free minimum image (selects instead of branches)
s5  RDF: r^2 tested before the sqrt
All are written to give bit-identical results.
"""

import sys
from pathlib import Path


def edit(path, old, new, count=1):
    text = path.read_text()
    assert text.count(old) == count, f"{path}: {text.count(old)} matches for {old[:60]!r}"
    path.write_text(text.replace(old, new))


def s1(src):
    # The force pass: the walk body as a closure, called by a
    # single-species LJ walk (kernel fetched once, no species loads) or
    # the generic walk.
    f = src / "src/energy/forces.rs"
    edit(f, """        walk_pairs!(self, WalkMode::Auto, ListKind::Pair, 1.0, |i, j, pi, pj| {
            // The kernels take r^2 (Lennard-Jones and Wang-Frenkel need
            // no square root; Morse takes one) and the force is the
            // coefficient times the displacement vector.
            let r_vec = displacement(pi.position, pj.position, bl);
            let r2 = r_vec[0] * r_vec[0] + r_vec[1] * r_vec[1] + r_vec[2] * r_vec[2];
            let (c, dvir, dupot) = self
                .pair_potentials
                .pair(pi.species, pj.species)
                .forces_virial_energy(r2);""",
         """        let single = match self.pair_potentials.pair(0, 0) {
            crate::potentials::PairPotential::LennardJones(k) if self.pair_potentials.nspecies() == 1 => Some(*k),
            _ => None,
        };
        let mut update = |i: usize, j: usize, r_vec: [f64; 3], (c, dvir, dupot): (f64, f64, f64)| {
            for (f, &rk) in forces[i].iter_mut().zip(&r_vec) {
                *f += c * rk;
            }
            for (f, &rk) in forces[j].iter_mut().zip(&r_vec) {
                *f -= c * rk;
            }
            vir += dvir;
            upot += dupot;
        };
        if let Some(k) = single {
            walk_pairs!(self, WalkMode::Auto, ListKind::Pair, 1.0, |i, j, pi, pj| {
                let r_vec = displacement(pi.position, pj.position, bl);
                let r2 = r_vec[0] * r_vec[0] + r_vec[1] * r_vec[1] + r_vec[2] * r_vec[2];
                S2CHECK update(i, j, r_vec, k.forces_virial_energy(r2));
            });
        } else {
        walk_pairs!(self, WalkMode::Auto, ListKind::Pair, 1.0, |i, j, pi, pj| {
            let r_vec = displacement(pi.position, pj.position, bl);
            let r2 = r_vec[0] * r_vec[0] + r_vec[1] * r_vec[1] + r_vec[2] * r_vec[2];
            let (c, dvir, dupot) = self
                .pair_potentials
                .pair(pi.species, pj.species)
                .forces_virial_energy(r2);""")
    edit(f, """            for (f, &rk) in forces[j].iter_mut().zip(&r_vec) {
                *f -= c * rk;
            }
            vir += dvir;
            upot += dupot;
        });
        self.force = forces;""",
         """            S2CHECK update(i, j, r_vec, (c, dvir, dupot));
        });
        }
        self.force = forces;""")
    # The generic body keeps its own update through the closure; drop the
    # now-duplicated inline update lines of the generic walk.
    edit(f, """                .forces_virial_energy(r2);
            // c = -dU/dr / r: c r is the force on i, its mirror
            // the force on j.
            for (f, &rk) in forces[i].iter_mut().zip(&r_vec) {
                *f += c * rk;
            }
            S2CHECK update""", """                .forces_virial_energy(r2);
            S2CHECK update""")
    # The whole-box energy.
    e = src / "src/energy/etot.rs"
    edit(e, """        let bx = self.box_.length();

        walk_pairs!(""", """        let bx = self.box_.length();

        if let crate::potentials::PairPotential::LennardJones(k) = self.pair_potentials.pair(0, 0)
            && self.pair_potentials.nspecies() == 1
        {
            let k = *k;
            walk_pairs!(self, mode, crate::neighbors::ListKind::Pair, scale, |i, j, pi, pj| {
                let r2 = distance2(pi.position, pj.position, bx);
                let (dvir, dupot) = k.virial_energy(r2);
                upot += dupot;
                vir += dvir;
            });
        } else {
        walk_pairs!(""")
    edit(e, """                upot += dupot;
                vir += dvir;
            }
        );
        let (v, u) = self.fractional_energy();""", """                upot += dupot;
                vir += dvir;
            }
        );
        }
        let (v, u) = self.fractional_energy();""")
    # The MC probe energy.
    p = src / "src/energy/epart.rs"
    edit(p, """        self.probe_wholes(position, exclude, probe_species, mode, |k, r2| {
            k.virial_energy(r2)
        })""", """        if let PairPotential::LennardJones(k) = self.pair_potentials.pair(0, 0)
            && self.pair_potentials.nspecies() == 1
        {
            let k = *k;
            let bx = self.box_.length();
            let (mut upot, mut vir) = (0.0, 0.0);
            walk_probe!(self, mode, exclude, position, crate::neighbors::ListKind::Pair, |j, p| {
                let r2 = distance2(p.position, position, bx);
                let (dvir, dupot) = k.virial_energy(r2);
                upot += dupot;
                vir += dvir;
            });
            return (vir, upot);
        }
        self.probe_wholes(position, exclude, probe_species, mode, |k, r2| {
            k.virial_energy(r2)
        })""")


def s2(src, with_s1):
    f = src / "src/energy/forces.rs"
    # The largest kernel cut-off squared, with a margin: a pair the kernel
    # counts is never skipped; the kernel itself still tests its own.
    edit(f, """        let bl = self.box_.length();
        walk_pairs!""" if not with_s1 else """        let bl = self.box_.length();
        let single""", """        let bl = self.box_.length();
        let rc2_skip = self.max_cutoff().powi(2) * (1.0 + 1e-9);
        """ + ("walk_pairs!" if not with_s1 else "let single"))
    if with_s1:
        edit(f, "S2CHECK ", "if r2 < rc2_skip { ", count=2)
        edit(f, "update(i, j, r_vec, k.forces_virial_energy(r2));",
             "update(i, j, r_vec, k.forces_virial_energy(r2)); }")
        edit(f, "update(i, j, r_vec, (c, dvir, dupot));", "update(i, j, r_vec, (c, dvir, dupot)); }")
    else:
        edit(f, """            let r2 = r_vec[0] * r_vec[0] + r_vec[1] * r_vec[1] + r_vec[2] * r_vec[2];
            let (c, dvir, dupot)""", """            let r2 = r_vec[0] * r_vec[0] + r_vec[1] * r_vec[1] + r_vec[2] * r_vec[2];
            if r2 >= rc2_skip {
                continue;
            }
            let (c, dvir, dupot)""")


def s3(src):
    b = src / "src/system/simulation_box.rs"
    edit(b, """    for ((x, img), bl) in position.iter_mut().zip(image.iter_mut()).zip(bl) {
        let mut w = x.rem_euclid(bl);""", """    for ((x, img), bl) in position.iter_mut().zip(image.iter_mut()).zip(bl) {
        if *x >= 0.0 && *x < bl {
            continue;
        }
        let mut w = x.rem_euclid(bl);""")


def s4(src):
    b = src / "src/system/simulation_box.rs"
    edit(b, """        d[dim] = a[dim] - b[dim];
        if d[dim] > half {
            d[dim] -= bl[dim];
        } else if d[dim] < -half {
            d[dim] += bl[dim];
        }""", """        let x = a[dim] - b[dim];
        let up = f64::from(u8::from(x > half));
        let down = f64::from(u8::from(x < -half));
        d[dim] = x - bl[dim] * (up - down);""")


def s5(src):
    r = src / "src/sampling/radial.rs"
    edit(r, """            let r = distance(pi.position, pj.position, bl);
            if r < self.rmax {""", """            let r2 = crate::system::distance2(pi.position, pj.position, bl);
            if r2 >= rmax2_margin {
                continue;
            }
            let r = r2.sqrt();
            if r < self.rmax {""")
    edit(r, """        let bl = sys.box_.length();
        walk_pairs!""", """        let bl = sys.box_.length();
        let rmax2_margin = self.rmax * self.rmax * (1.0 + 1e-9);
        walk_pairs!""")
    text = r.read_text()
    if "distance(" not in text.split("mod tests")[0].replace("crate::system::distance2(", ""):
        edit(r, "use crate::system::{Ensemble, distance};", "use crate::system::Ensemble;")


def main():
    src = Path(sys.argv[1])
    changes = sys.argv[2:]
    if "s1" in changes:
        s1(src)
    if "s2" in changes:
        s2(src, "s1" in changes)
    elif "s1" in changes:
        f = src / "src/energy/forces.rs"
        edit(f, "S2CHECK ", "", count=2)
    for name in ("s3", "s4", "s5"):
        if name in changes:
            globals()[name](src)


if __name__ == "__main__":
    main()
