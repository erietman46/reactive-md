//! The cubic simulation box, the minimum-image distances and the wrap
//! into the primary box.

/// The minimum-image distance squared between `a` and `b` in a cubic box
/// of edge `bl`. Both positions lie in the primary box `[0, bl)`, so a
/// component beyond half the box is moved by exactly one box length.
#[inline]
pub fn distance2(a: [f64; 3], b: [f64; 3], bl: f64) -> f64 {
    let half = 0.5 * bl;
    let mut r2 = 0.0;
    for k in 0..3 {
        let mut d = a[k] - b[k];
        if d > half {
            d -= bl;
        } else if d < -half {
            d += bl;
        }
        debug_assert!(
            d.abs() <= half * (1.0 + 1e-12),
            "a position outside the box"
        );
        r2 += d * d;
    }
    r2
}

/// The minimum-image distance between `a` and `b` (see [`distance2`]).
#[inline]
pub fn distance(a: [f64; 3], b: [f64; 3], bl: f64) -> f64 {
    distance2(a, b, bl).sqrt()
}

/// The minimum-image displacement `a - b` in a cubic box of edge `bl`
/// (the vector of [`distance2`]): the shortest image of the line from
/// `b` to `a`.
#[inline]
pub fn displacement(a: [f64; 3], b: [f64; 3], bl: f64) -> [f64; 3] {
    let half = 0.5 * bl;
    let mut d = [0.0; 3];
    for k in 0..3 {
        d[k] = a[k] - b[k];
        if d[k] > half {
            d[k] -= bl;
        } else if d[k] < -half {
            d[k] += bl;
        }
        debug_assert!(
            d[k].abs() <= half * (1.0 + 1e-12),
            "a position outside the box"
        );
    }
    d
}

/// Wrap `position` into the primary box `[0, bl)`, adding the crossings
/// to `image`: `position + bl * image` is unchanged.
pub fn wrap_into_box(position: &mut [f64; 3], image: &mut [i32; 3], bl: f64) {
    for (x, img) in position.iter_mut().zip(image.iter_mut()) {
        let mut w = x.rem_euclid(bl);
        // rem_euclid of a value just below zero can round up to bl.
        if w >= bl {
            w = 0.0;
        }
        // Saturating: a blown-up trajectory (a hybrid MD trial at far too
        // large a time step, rejected and restored afterwards) must not
        // overflow the count.
        *img = img.saturating_add(((*x - w) / bl).round() as i32);
        *x = w;
    }
}

/// A cubic simulation box.
#[derive(Debug, Clone)]
pub struct SimulationBox {
    /// The edge length in Angstrom.
    length: f64,
}

impl SimulationBox {
    pub fn new(length: f64) -> SimulationBox {
        SimulationBox { length }
    }

    /// The edge length in Angstrom.
    pub fn length(&self) -> f64 {
        self.length
    }

    /// The volume in cubic Angstrom.
    pub fn volume(&self) -> f64 {
        self.length * self.length * self.length
    }

    pub fn set_length(&mut self, length: f64) {
        self.length = length;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_box_is_cubic() {
        let mut b = SimulationBox::new(8.0);
        assert_eq!(b.length(), 8.0);
        assert_eq!(b.volume(), 512.0);
        b.set_length(9.0);
        assert_eq!(b.volume(), 729.0);
    }

    #[test]
    fn distances_take_the_nearest_image() {
        // 1 apart directly, 9 - 1 = 8 apart across the boundary in y.
        assert_eq!(distance2([1.0, 0.5, 4.0], [2.0, 8.5, 4.0], 9.0), 1.0 + 1.0);
        assert_eq!(distance([0.0; 3], [3.0, 4.0, 0.0], 20.0), 5.0);
        // Symmetric, and exactly half a box is not shifted further.
        assert_eq!(distance2([0.0; 3], [4.5, 0.0, 0.0], 9.0), 20.25);
        assert_eq!(
            distance2([8.0, 1.0, 2.0], [0.5, 7.0, 3.0], 9.0),
            distance2([0.5, 7.0, 3.0], [8.0, 1.0, 2.0], 9.0)
        );
    }

    #[test]
    fn the_wrap_keeps_the_unwrapped_position() {
        let bl = 10.0;
        for x in [-25.0, -10.0, -1e-17, -0.5, 0.0, 3.0, 9.999, 10.0, 31.5] {
            let mut position = [x, 0.5, 9.0];
            let mut image = [2, 0, -1];
            let before = x + bl * 2.0;
            wrap_into_box(&mut position, &mut image, bl);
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
            displacement([1.0, 0.5, 4.0], [2.0, 8.5, 4.0], 9.0),
            [-1.0, 1.0, 0.0]
        );
        assert_eq!(
            displacement([2.0, 8.5, 4.0], [1.0, 0.5, 4.0], 9.0),
            [1.0, -1.0, 0.0]
        );
        // The norm of the displacement is the minimum-image distance.
        let (a, b, bl) = ([0.0, 1.0, 2.0], [8.5, 1.0, 2.0], 9.0);
        assert_eq!(
            displacement(a, b, bl).iter().map(|x| x * x).sum::<f64>(),
            distance2(a, b, bl)
        );
    }
}
