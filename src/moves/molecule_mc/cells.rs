//! The cell list of the cores: the box cut into cells of at least the
//! reach (the cut-off, and the bonded radius) per axis, each cell with
//! the molecules whose core is in it. Every core within the reach of a
//! point lies in the 27 cells around the cell of that point, so the
//! partners of a molecule are found there instead of among all the
//! others. An accepted move updates the cell of the moved molecule in
//! O(1).

use crate::neighbors::MAX_STENCIL_FRACTION;
use crate::system::Fixed;

/// The molecules of every cell of the box.
#[derive(Debug, Clone)]
pub(super) struct CoreCells {
    /// The cells per axis, each at least 3 (else the stencil of 3 cells
    /// would hold a cell twice).
    counts: [usize; 3],
    /// The molecules of every cell, in no particular order.
    members: Vec<Vec<u32>>,
    /// The cell of every molecule and its place in that cell.
    cell_of: Vec<u32>,
    slot_of: Vec<u32>,
}

/// Two cell lists are equal when they put every molecule in the same
/// cell, whatever the order within the cells.
impl PartialEq for CoreCells {
    fn eq(&self, other: &CoreCells) -> bool {
        self.counts == other.counts && self.cell_of == other.cell_of
    }
}

impl CoreCells {
    /// The cells of the box of edges `length` Angstrom with the cores
    /// `cores`, at least `reach` Angstrom per axis; `None` when the 27
    /// cells around a point would cover more than
    /// [`MAX_STENCIL_FRACTION`] of the box (the loop over all molecules
    /// is then faster: 2.5 times at 3 cells per axis) or an axis has room
    /// for fewer than 3 cells.
    pub(super) fn new(length: [f64; 3], reach: f64, cores: &[[Fixed; 3]]) -> Option<CoreCells> {
        // The most cells of at least the reach.
        let counts = length.map(|l| (l / reach).floor() as usize);
        let covered: f64 = counts.iter().map(|&n| 3.0 / n as f64).product();
        if counts.iter().any(|&n| n < 3) || covered > MAX_STENCIL_FRACTION {
            return None;
        }
        let mut cells = CoreCells {
            counts,
            members: vec![Vec::new(); counts.iter().product()],
            cell_of: Vec::with_capacity(cores.len()),
            slot_of: Vec::with_capacity(cores.len()),
        };
        for (i, &core) in cores.iter().enumerate() {
            let cell = cells.cell(core);
            cells.cell_of.push(cell as u32);
            cells.slot_of.push(cells.members[cell].len() as u32);
            cells.members[cell].push(i as u32);
        }
        Some(cells)
    }

    /// The number of molecules in the cells.
    pub(super) fn len(&self) -> usize {
        self.cell_of.len()
    }

    /// The cell coordinates of the lattice point `q`: the high bits of
    /// `q n` (exact, always in `[0, n)`).
    fn coords(&self, q: [Fixed; 3]) -> [usize; 3] {
        std::array::from_fn(|k| ((q[k] as u128 * self.counts[k] as u128) >> Fixed::BITS) as usize)
    }

    /// The flat index of the cell `[x, y, z]`.
    fn flat(&self, [x, y, z]: [usize; 3]) -> usize {
        let [_, ny, nz] = self.counts;
        (x * ny + y) * nz + z
    }

    /// The cell of the lattice point `q`.
    fn cell(&self, q: [Fixed; 3]) -> usize {
        self.flat(self.coords(q))
    }

    /// Molecule `i` moved its core to the lattice point `core`.
    pub(super) fn moved(&mut self, i: usize, core: [Fixed; 3]) {
        let (old, new) = (self.cell_of[i] as usize, self.cell(core));
        if old == new {
            return;
        }
        let slot = self.slot_of[i] as usize;
        self.members[old].swap_remove(slot);
        if let Some(&other) = self.members[old].get(slot) {
            self.slot_of[other as usize] = slot as u32;
        }
        self.cell_of[i] = new as u32;
        self.slot_of[i] = self.members[new].len() as u32;
        self.members[new].push(i as u32);
    }

    /// Call `f` with every molecule in the 27 cells around the cell of
    /// the lattice point `q` (periodic), once each: a superset of the
    /// molecules within the reach of `q`.
    pub(super) fn for_each_near(&self, q: [Fixed; 3], mut f: impl FnMut(usize)) {
        let centre = self.coords(q);
        // `c + n - 1 + d` for `d` in 0..3 is `c - 1`, `c`, `c + 1`
        // shifted by one period.
        let around = |k: usize, d: usize| (centre[k] + self.counts[k] - 1 + d) % self.counts[k];
        for dx in 0..3 {
            for dy in 0..3 {
                for dz in 0..3 {
                    let cell = self.flat([around(0, dx), around(1, dy), around(2, dz)]);
                    for &j in &self.members[cell] {
                        f(j as usize);
                    }
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::md::MoleculeStore;
    use crate::md::molecule_testing::{monomer, random};
    use crate::random::{select_int, uniform};
    use crate::system::fixed_distance2;

    #[test]
    fn the_cells_hold_every_core_near_a_point_through_moves() {
        let length = [31.0, 25.0, 40.0];
        let reach = 7.5;
        let mut store = MoleculeStore::new(length, vec![monomer()]);
        let mut rng = random(3);
        store.insert_random(300, 0, &mut rng);
        let mut cells = CoreCells::new(length, reach, store.cores()).unwrap();
        assert_eq!(cells.counts, [4, 3, 5]);
        for _ in 0..2000 {
            let i = select_int(&mut rng, store.len());
            let core = store.lattice_point(length.map(|l| uniform(&mut rng) * l));
            store.move_molecule(i, core, [0; 3], store.orientation(i));
            cells.moved(i, core);
        }
        for i in 0..store.len() {
            let q = store.cores()[i];
            let mut near = Vec::new();
            cells.for_each_near(q, |j| near.push(j));
            let mut sorted = near.clone();
            sorted.sort_unstable();
            sorted.dedup();
            assert_eq!(sorted.len(), near.len(), "a molecule twice");
            assert!(near.contains(&i));
            for j in 0..store.len() {
                if fixed_distance2(store.cores()[j], q, store.spacing()) < reach * reach {
                    assert!(near.contains(&j), "{j} within the reach of {i}");
                }
            }
        }
        // A rebuild from the moved cores holds the same molecules per cell.
        let fresh = CoreCells::new(length, reach, store.cores()).unwrap();
        assert_eq!(fresh, cells);
        assert_eq!(fresh.len(), store.len());
    }

    #[test]
    fn a_box_without_cells_that_pay_has_none() {
        // 2 cells along x; 3 per axis cover the box; 4 per axis 42% of it.
        assert!(CoreCells::new([20.0, 30.0, 30.0], 7.0, &[]).is_none());
        assert!(CoreCells::new([21.0, 21.0, 21.0], 7.0, &[]).is_none());
        assert!(CoreCells::new([28.0, 28.0, 28.0], 7.0, &[]).is_some());
    }
}
