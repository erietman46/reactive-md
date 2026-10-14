//! The rectangular (cuboid) simulation box, the minimum-image distances
//! and the wrap into the primary box. `bl` is the edge per axis.

/// The minimum-image distance squared between `a` and `b` in a box of
/// edges `bl` (the length squared of [`displacement`]).
#[inline]
pub fn distance2(a: [f64; 3], b: [f64; 3], bl: [f64; 3]) -> f64 {
    // Inlined, the displacement array stays in registers: the code is
    // the same as a loop summing the squared components.
    let d = displacement(a, b, bl);
    d[0] * d[0] + d[1] * d[1] + d[2] * d[2]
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
    for dim in 0..3 {
        let half = 0.5 * bl[dim];
        let x = a[dim] - b[dim];
        // Selects instead of branches (they compile to compare-and-mask
        // instructions): whether a pair crosses a box face is hard to
        // predict in small boxes and full scans. `x - (lo - hi)` is
        // exactly `x - L`, `x + L` or `x`.
        let lo = if x > half { bl[dim] } else { 0.0 };
        let hi = if x < -half { bl[dim] } else { 0.0 };
        d[dim] = x - (lo - hi);
        debug_assert!(
            d[dim].abs() <= half * (1.0 + 1e-12),
            "a position outside the box"
        );
    }
    d
}

/// Wrap `position` into the primary box `[0, bl)`, adding the crossings
/// to `image`: `position + bl * image` is unchanged.
pub fn wrap_into_box(position: &mut [f64; 3], image: &mut [i32; 3], bl: [f64; 3]) {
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
        *img = img.saturating_add(((*x - w) / bl).round() as i32);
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
        self.length.into_iter().fold(f64::INFINITY, f64::min)
    }

    /// The volume in cubic Angstrom.
    pub fn volume(&self) -> f64 {
        self.length.iter().product()
    }

    /// Set the edges to `length` in Angstrom.
    pub fn set_length(&mut self, length: [f64; 3]) {
        self.length = length;
    }

    /// Scale every edge by `factor` (an isotropic volume change).
    pub fn scale(&mut self, factor: f64) {
        self.length = self.length.map(|l| l * factor);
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
        b.scale(0.5);
        assert_eq!(b.length(), [4.0, 4.5, 5.0]);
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
                (position[0] + bl * f64::from(image[0]) - before).abs() < 1e-12,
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
}
