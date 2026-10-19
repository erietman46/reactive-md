//! The rectangular (cuboid) simulation box, the minimum-image distances,
//! the wrap into the primary box and the 3-vector helpers. `bl` is the
//! edge per axis.

/// The dot product of `a` and `b`.
#[inline]
pub fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// The length squared of `v`.
#[inline]
pub fn norm2(v: [f64; 3]) -> f64 {
    dot(v, v)
}

/// The shortest of the edges `bl`.
pub fn min_edge(bl: [f64; 3]) -> f64 {
    bl.into_iter().fold(f64::INFINITY, f64::min)
}

/// The unwrapped position `position + bl * image` per axis of a
/// position in a box of edges `bl` with the box crossings `image`.
/// Positions and box scale together under the volume moves, so the
/// current box lengths convert consistently.
pub fn unwrap_position(position: [f64; 3], image: [isize; 3], bl: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|k| position[k] + bl[k] * image[k] as f64)
}

/// The minimum-image distance squared between `a` and `b` in a box of
/// edges `bl` (the length squared of [`displacement`]).
#[inline]
pub fn distance2(a: [f64; 3], b: [f64; 3], bl: [f64; 3]) -> f64 {
    // Inlined, the displacement array stays in registers: the code is
    // the same as a loop summing the squared components.
    norm2(displacement(a, b, bl))
}

/// The minimum-image distance between `a` and `b` (see [`distance2`]).
#[inline]
pub fn distance(a: [f64; 3], b: [f64; 3], bl: [f64; 3]) -> f64 {
    distance2(a, b, bl).sqrt()
}

/// The minimum-image displacement `a - b` in a box of edges `bl`: the
/// shortest image of the line from `b` to `a`. Both positions lie in
/// the primary box `[0, bl)`, so a component beyond half the box is
/// moved by exactly one box length.
#[inline]
pub fn displacement(a: [f64; 3], b: [f64; 3], bl: [f64; 3]) -> [f64; 3] {
    let mut d = [0.0; 3];
    for k in 0..3 {
        let half = 0.5 * bl[k];
        let x = a[k] - b[k];
        // Selects instead of branches (they compile to compare-and-mask
        // instructions): whether a pair crosses a box face is hard to
        // predict in small boxes and full scans. `x - (lo - hi)` is
        // exactly `x - L`, `x + L` or `x`.
        let lo = if x > half { bl[k] } else { 0.0 };
        let hi = if x < -half { bl[k] } else { 0.0 };
        d[k] = x - (lo - hi);
        debug_assert!(
            d[k].abs() <= half * (1.0 + 1e-12),
            "a position outside the box"
        );
    }
    d
}

/// The integer of a fixed-point coordinate. A coordinate on a box edge
/// `L` is a lattice point `q`, the position `q L / 2^BITS` (`BITS` the
/// width of the type) in `[0, L)`: a wrap into the box is the overflow
/// of the integer arithmetic (`drift_lattice`) and the minimum image
/// the wrapping difference read as signed ([`fixed_displacement`]).
/// This is MINT32 (T.-S. Lee, J. Chem. Inf. Model. 66, 4645 (2026),
/// <https://doi.org/10.1021/acs.jcim.5c03063>) with 64 bits in place of 32.
pub type Fixed = usize;

/// `2^BITS`, the number of lattice points along a box edge.
const LATTICE_POINTS: f64 = Fixed::MAX as f64 + 1.0;

/// The lattice spacing `L / 2^BITS` per axis of a box of edges `bl`
/// (exact: a power-of-two scaling).
pub fn lattice_spacing(bl: [f64; 3]) -> [f64; 3] {
    bl.map(|l| l / LATTICE_POINTS)
}

/// The lattice point of the Cartesian coordinate `x` on an edge `l`, with
/// the whole boxes `k` it lies from the primary one: `x = (q / 2^BITS +
/// k) l`. No branch: the floor splits off the boxes, the remainder `x -
/// k l` is exact for the first boxes (as the remainder of `rem_euclid`),
/// and the conversion of its fraction saturates (a remainder rounded to
/// just below 0 gives 0, one rounded up to `l` the last lattice point).
#[inline]
pub fn to_lattice(x: f64, l: f64) -> (Fixed, isize) {
    let k = (x / l).floor();
    let r = x - k * l;
    (((r / l) * LATTICE_POINTS) as Fixed, k as isize)
}

/// The Cartesian coordinate of the lattice point `q` at the spacing `s`
/// on an edge whose largest coordinate below it is `top`
/// (`l.next_down()`): the last lattice points round to the edge itself
/// in `f64`, and the minimum keeps them inside, without a branch.
#[inline]
pub fn from_lattice(q: Fixed, s: f64, top: f64) -> f64 {
    (q as f64 * s).min(top)
}

/// Move the lattice point `q` with its image count `image` by `dx` along
/// an edge `l` of spacing `s` (`inv_l = 1 / l`, `inv_s = 1 / s`), without
/// a branch. The `k` whole boxes in `dx` go to the image; the rest, at
/// most half a box, is rounded to the lattice (ties to even, so `-dx`
/// undoes `dx` exactly) and added in `i128`, whose high bits are the
/// carry into the image. For a step shorter than half a box `k = 0` and
/// the rest is `dx` exactly.
#[inline]
pub fn drift_lattice(q: &mut Fixed, image: &mut isize, dx: f64, l: f64, inv_l: f64, inv_s: f64) {
    let k = (dx * inv_l).round_ties_even();
    let dq = ((dx - k * l) * inv_s).round_ties_even() as isize;
    let sum = *q as i128 + dq as i128;
    *q = sum as Fixed;
    *image = image
        .saturating_add(k as isize)
        .saturating_add((sum >> Fixed::BITS) as isize);
}

/// The minimum-image displacement `a - b` of two lattice points at the
/// spacing `s`, without a compare or branch: the wrapping difference read
/// as signed is exact and lies in half a box either way; per axis one
/// subtraction, one conversion and one product.
#[inline]
pub fn fixed_displacement(a: [Fixed; 3], b: [Fixed; 3], s: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|k| a[k].wrapping_sub(b[k]) as isize as f64 * s[k])
}

/// The minimum-image distance squared of two lattice points (the length
/// squared of [`fixed_displacement`]).
#[inline]
pub fn fixed_distance2(a: [Fixed; 3], b: [Fixed; 3], s: [f64; 3]) -> f64 {
    norm2(fixed_displacement(a, b, s))
}

/// Wrap `position` into the primary box `[0, bl)`, adding the crossings
/// to `image`: `position + bl * image` is unchanged.
pub fn wrap_into_box(position: &mut [f64; 3], image: &mut [isize; 3], bl: [f64; 3]) {
    for ((x, img), bl) in position.iter_mut().zip(image.iter_mut()).zip(bl) {
        // A coordinate inside the box stays, with its image count: the
        // common case of a time step, without the remainder and the
        // division below.
        if (0.0..bl).contains(x) {
            continue;
        }
        let mut w = x.rem_euclid(bl);
        // rem_euclid of a value just below zero can round up to bl.
        if w >= bl {
            w = 0.0;
        }
        // Saturating: a blown-up trajectory (a hybrid MC trial at far too
        // large a time step, rejected and restored afterwards) must not
        // overflow the count.
        *img = img.saturating_add(((*x - w) / bl).round() as isize);
        *x = w;
    }
}

/// A rectangular (cuboid) simulation box.
#[derive(Debug, Clone)]
pub struct SimulationBox {
    /// The edge lengths along x, y and z in Angstrom.
    length: [f64; 3],
}

impl SimulationBox {
    /// A box with the edges `length` in Angstrom.
    pub fn new(length: [f64; 3]) -> SimulationBox {
        SimulationBox { length }
    }

    /// The edge lengths in Angstrom.
    pub fn length(&self) -> [f64; 3] {
        self.length
    }

    /// The shortest edge in Angstrom: the one the cut-off has to fit.
    pub fn min_length(&self) -> f64 {
        min_edge(self.length)
    }

    /// The volume in cubic Angstrom.
    pub fn volume(&self) -> f64 {
        self.length.iter().product()
    }

    /// Set the edges to `length` in Angstrom.
    pub(super) fn set_length(&mut self, length: [f64; 3]) {
        self.length = length;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_box_is_a_cuboid() {
        let mut b = SimulationBox::new([8.0, 9.0, 10.0]);
        assert_eq!(b.length(), [8.0, 9.0, 10.0]);
        assert_eq!((b.volume(), b.min_length()), (720.0, 8.0));
        b.set_length([9.0; 3]);
        assert_eq!(b.volume(), 729.0);
    }

    #[test]
    fn a_cuboid_takes_the_nearest_image_per_axis() {
        // 7 A apart along each axis: within half of the 16 A z edge, beyond
        // half of the 8 A x and 10 A y edges.
        let bl = [8.0, 10.0, 16.0];
        let (a, b) = ([0.5, 0.5, 0.5], [7.5, 7.5, 7.5]);
        assert_eq!(displacement(a, b, bl), [1.0, 3.0, -7.0]);
        assert_eq!(distance2(a, b, bl), 1.0 + 9.0 + 49.0);
        let (mut p, mut image) = ([-1.0, 11.0, 17.0], [0; 3]);
        wrap_into_box(&mut p, &mut image, bl);
        assert_eq!((p, image), ([7.0, 1.0, 1.0], [-1, 1, 1]));
    }

    #[test]
    fn distances_take_the_nearest_image() {
        // 1 apart directly, 9 - 1 = 8 apart across the boundary in y.
        assert_eq!(
            distance2([1.0, 0.5, 4.0], [2.0, 8.5, 4.0], [9.0; 3]),
            1.0 + 1.0
        );
        assert_eq!(distance([0.0; 3], [3.0, 4.0, 0.0], [20.0; 3]), 5.0);
        // Symmetric, and exactly half a box is not shifted further.
        assert_eq!(distance2([0.0; 3], [4.5, 0.0, 0.0], [9.0; 3]), 20.25);
        assert_eq!(
            distance2([8.0, 1.0, 2.0], [0.5, 7.0, 3.0], [9.0; 3]),
            distance2([0.5, 7.0, 3.0], [8.0, 1.0, 2.0], [9.0; 3])
        );
    }

    #[test]
    fn the_wrap_keeps_the_unwrapped_position() {
        let bl = 10.0;
        for x in [-25.0, -10.0, -1e-17, -0.5, 0.0, 3.0, 9.999, 10.0, 31.5] {
            let mut position = [x, 0.5, 9.0];
            let mut image = [2, 0, -1];
            let before = x + bl * 2.0;
            wrap_into_box(&mut position, &mut image, [bl; 3]);
            assert!(
                (0.0..bl).contains(&position[0]),
                "{x} wrapped to {}",
                position[0]
            );
            assert!(
                (position[0] + bl * image[0] as f64 - before).abs() < 1e-12,
                "{x}"
            );
            assert_eq!((position[1], image[1]), (0.5, 0));
            assert_eq!((position[2], image[2]), (9.0, -1));
        }
    }

    #[test]
    fn displacements_take_the_nearest_image() {
        // 1 along x directly, 9 - 1 = 8 across the boundary in y.
        assert_eq!(
            displacement([1.0, 0.5, 4.0], [2.0, 8.5, 4.0], [9.0; 3]),
            [-1.0, 1.0, 0.0]
        );
        assert_eq!(
            displacement([2.0, 8.5, 4.0], [1.0, 0.5, 4.0], [9.0; 3]),
            [1.0, -1.0, 0.0]
        );
        // The norm of the displacement is the minimum-image distance.
        let (a, b, bl) = ([0.0, 1.0, 2.0], [8.5, 1.0, 2.0], 9.0);
        assert_eq!(
            displacement(a, b, [bl; 3])
                .iter()
                .map(|x| x * x)
                .sum::<f64>(),
            distance2(a, b, [bl; 3])
        );
    }

    #[test]
    fn lattice_points_split_off_the_whole_boxes() {
        // A coordinate inside the box is its lattice point to a spacing;
        // one outside also gives the whole boxes it lies away.
        let l = 7.3;
        let (s, top) = (lattice_spacing([l; 3])[0], l.next_down());
        for x in [
            0.0,
            1e-30,
            1.2,
            3.65,
            l - 1e-12,
            l,
            l + 0.4,
            3.7 * l,
            -1e-17,
            -0.3,
            -l,
            -2.5 * l,
        ] {
            let (q, k) = to_lattice(x, l);
            let back = from_lattice(q, s, top) + k as f64 * l;
            assert!((back - x).abs() < 1e-12 * l, "{x}: {back}");
            assert!((0.0..l).contains(&from_lattice(q, s, top)), "{x}");
        }
        // The coordinates of the first boxes come back exactly, as with
        // `rem_euclid`.
        let (s10, top10) = (lattice_spacing([10.0; 3])[0], 10.0_f64.next_down());
        for (x, wrapped, boxes) in [(12.0, 2.0, 1), (-1.0, 9.0, -1), (25.5, 5.5, 2)] {
            let (q, k) = to_lattice(x, 10.0);
            assert_eq!((from_lattice(q, s10, top10), k), (wrapped, boxes), "{x}");
        }
        // A quarter of an 8 A edge is the lattice point 2^(BITS - 2).
        assert_eq!(to_lattice(2.0, 8.0), (1 << (Fixed::BITS - 2), 0));
        assert_eq!(to_lattice(-6.0, 8.0), (1 << (Fixed::BITS - 2), -1));
    }

    #[test]
    fn the_lattice_drift_wraps_by_overflow_and_reverses_exactly() {
        // Steps within the box, across a face either way, of almost half
        // a box and of several boxes: the unwrapped coordinate moves by
        // the step, and the opposite step restores lattice point and
        // image bit for bit.
        let l = 7.3;
        let s = lattice_spacing([l; 3])[0];
        let (inv_l, inv_s) = (1.0 / l, 1.0 / s);
        let unwrapped =
            |q: Fixed, image: isize| from_lattice(q, s, l.next_down()) + image as f64 * l;
        for x in [0.0, 1e-9, 3.0, l - 1e-9] {
            for dx in [
                0.01,
                -0.01,
                0.37,
                -2.9,
                0.49 * l,
                -0.49 * l,
                2.7 * l,
                -3.2 * l,
            ] {
                let (q0, _) = to_lattice(x, l);
                let (mut q, mut image) = (q0, 4);
                drift_lattice(&mut q, &mut image, dx, l, inv_l, inv_s);
                let moved = unwrapped(q, image) - unwrapped(q0, 4);
                assert!((moved - dx).abs() < 1e-12 * l, "{x} {dx}: {moved}");
                drift_lattice(&mut q, &mut image, -dx, l, inv_l, inv_s);
                assert_eq!((q, image), (q0, 4), "{x} {dx}");
            }
        }
    }

    #[test]
    fn the_fixed_minimum_image_matches_the_nearest_image() {
        // Lattice points across a cuboid box: the integer difference read
        // as signed is the displacement of `displacement`.
        let bl = [9.0, 12.5, 7.3];
        let s = lattice_spacing(bl);
        let xs = [0.0, 0.3, 4.4, 4.6, 6.9, 8.99];
        for &a in &xs {
            for &b in &xs {
                let pa = [a, a * 1.3, a * 0.7];
                let pb = [b, b * 1.2, b * 0.8];
                let qa = std::array::from_fn(|k| to_lattice(pa[k], bl[k]).0);
                let qb = std::array::from_fn(|k| to_lattice(pb[k], bl[k]).0);
                let fixed = fixed_displacement(qa, qb, s);
                let float = displacement(pa, pb, bl);
                for k in 0..3 {
                    assert!((fixed[k] - float[k]).abs() < 1e-12, "{pa:?} {pb:?}");
                }
                let d2 = fixed_distance2(qa, qb, s);
                assert!((d2 - distance2(pa, pb, bl)).abs() < 1e-11);
            }
        }
    }
}
