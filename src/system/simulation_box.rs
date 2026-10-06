//! The geometry of one simulation box (the FORTRAN array `Box`).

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
}
