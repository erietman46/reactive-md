//! The geometry of one simulation box (the FORTRAN array `Box`), and the
//! minimum-image distances in a cubic box.

/// The minimum-image distance squared between `a` and `b` in a cubic box
/// of edge `bl` (positions inside the box). The shift is the FORTRAN
/// one: a component beyond half the box is moved by one box length.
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
        r2 += d * d;
    }
    r2
}

/// The minimum-image distance between `a` and `b` (see [`distance2`]).
#[inline]
pub fn distance(a: [f64; 3], b: [f64; 3], bl: f64) -> f64 {
    distance2(a, b, bl).sqrt()
}

/// The simulation box of a system (the FORTRAN array `Box`).
#[derive(Debug, Clone)]
pub struct SimulationBox {
    /// Box lengths `(x, y, z)`. The simulation is cubic, so all three are
    /// equal; they are kept as an array to make the three lengths explicit.
    pub lengths: [f64; 3],
}

impl SimulationBox {
    /// A cubic box with `length` in all three directions.
    pub fn new(length: f64) -> SimulationBox {
        SimulationBox {
            lengths: [length; 3],
        }
    }

    /// The box length (`x = y = z`; only meaningful for a cubic box).
    pub fn length(&self) -> f64 {
        self.lengths[0]
    }

    /// The box volume `x * y * z` (FORTRAN `Box**3`).
    pub fn volume(&self) -> f64 {
        self.lengths[0] * self.lengths[1] * self.lengths[2]
    }

    /// Change the length of the cubic box in all three directions.
    pub fn set_length(&mut self, length: f64) {
        self.lengths = [length; 3];
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn simulation_box_is_cubic_and_computes_volume() {
        let mut b = SimulationBox::new(8.0);
        assert_eq!(b.lengths, [8.0; 3]);
        assert_eq!(b.length(), 8.0);
        assert_eq!(b.volume(), 512.0);
        b.set_length(9.0);
        assert_eq!(b.lengths, [9.0; 3]);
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
}
