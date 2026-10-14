"""Round 2 of the simple-improvement experiments.

Usage: python apply2.py <src dir> <change>...   (changes: s4b m1 w1)

s4b  branch-free minimum image with selects (no int -> float conversion):
     d = x - (lo - hi), lo/hi in {0, L}; bit-identical to the branches
m1   MC list freshness from the net displacement since the rebuild
     (|r - s r0|, monotone max) instead of the summed path length; valid
     without insertions/removals (the benchmark), not a general patch
w1   Widom: the particle count of the species taken once per species, not
     once per insertion (an O(N) count inside the insertion loop)
"""

import sys
from pathlib import Path

from apply import edit


def s4b(src):
    b = src / "src/system/simulation_box.rs"
    edit(b, """        d[dim] = a[dim] - b[dim];
        if d[dim] > half {
            d[dim] -= bl[dim];
        } else if d[dim] < -half {
            d[dim] += bl[dim];
        }""", """        let x = a[dim] - b[dim];
        let lo = if x > half { bl[dim] } else { 0.0 };
        let hi = if x < -half { bl[dim] } else { 0.0 };
        d[dim] = x - (lo - hi);""")


def m1(src):
    m = src / "src/neighbors/maintenance.rs"
    edit(m, "        self.for_each_list(|v, _, _| v.note_accepted_move(index, distance));",
         "        self.for_each_list(|v, particles, bl| {\n"
         "            v.note_accepted_move(index, distance, particles[index].position, bl);\n"
         "        });")
    edit(m, """    pub fn note_accepted_move(&mut self, index: usize, distance: f64) {
        if let Some(d) = self.displacement_since_rebuild.get_mut(index) {
            *d += distance;""", """    pub fn note_accepted_move(&mut self, index: usize, distance: f64, position: [f64; 3], bl: [f64; 3]) {
        let n = self.displacement_since_rebuild.len();
        let aligned = self.grid_valid && self.rebuild_positions.len() == 3 * n;
        let s = self.volume_scale_since_rebuild;
        if let Some(d) = self.displacement_since_rebuild.get_mut(index) {
            if aligned {
                let r0 = [0, 1, 2].map(|k| s * self.rebuild_positions[3 * index + k]);
                *d = distance2(position, r0, bl).sqrt();
            } else {
                *d += distance;
            }""")
    # The callers that report before the position update report after it.
    t = src / "src/moves/translation.rs"
    edit(t, """            sys.note_accepted_move(ipart, d2.sqrt());
            let p = &mut sys.particles[ipart];
            p.position = new;
            for (image, k) in p.image.iter_mut().zip(crossings) {
                *image += k;
            }""", """            let p = &mut sys.particles[ipart];
            p.position = new;
            for (image, k) in p.image.iter_mut().zip(crossings) {
                *image += k;
            }
            sys.note_accepted_move(ipart, d2.sqrt());""")
    i = src / "src/simulation/init.rs"
    edit(i, """                self.systems[isys].note_accepted_move(ipart, dist);
                self.systems[isys].particles[ipart].position = new;""",
         """                self.systems[isys].particles[ipart].position = new;
                self.systems[isys].note_accepted_move(ipart, dist);""")


def w1(src):
    w = src / "src/sampling/widom.rs"
    edit(w, """                let (_, tail) = ens.systems[b].tail_change_one(s, 1.0);
                for _ in 0..inserts {""", """                let (_, tail) = ens.systems[b].tail_change_one(s, 1.0);
                let n_s = ens.systems[b].npart_of_species(s);
                for _ in 0..inserts {""")
    edit(w, """                    weights += sys.box_.volume() / (sys.npart_of_species(s) + 1) as f64""",
         """                    weights += sys.box_.volume() / (n_s + 1) as f64""")


def main():
    src = Path(sys.argv[1])
    for name in sys.argv[2:]:
        globals()[name](src)


if __name__ == "__main__":
    main()
