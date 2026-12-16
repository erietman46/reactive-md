//! The state of a gas of two-site monomers in a cubic periodic box:
//! Cartesian site positions and velocities only.
//!
//! Each monomer `i` has site A (the Lennard-Jones centre) and site B (the
//! dummy site of the patch), each of mass `m/2`, at the constrained
//! distance `l = 1`. Site A is stored wrapped into the box with its image
//! counter (so its unwrapped position is exact); site B is stored as the
//! bond vector `d_i = r_iB - r_iA`, which never wraps (`r_iB = r_iA + d_i`
//! is the Cartesian position of B next to its own A). Velocities are the
//! two site velocities.

use serde::{Deserialize, Serialize};

/// Masses and the constraint of a monomer.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct Mechanics {
    /// Mass of site A.
    pub m_a: f64,
    /// Mass of site B.
    pub m_b: f64,
    /// The constrained A-B distance.
    pub l: f64,
}

impl Default for Mechanics {
    fn default() -> Self {
        Mechanics {
            m_a: 0.5,
            m_b: 0.5,
            l: 1.0,
        }
    }
}

impl Mechanics {
    /// Point particles (`m_b = 0`): the monatomic benchmark mode, in which
    /// B is a massless marker carried along with A (no rotation, no
    /// constraint). Only meaningful with a nonreactive model, where no force
    /// acts on B.
    pub fn point(&self) -> bool {
        self.m_b == 0.0
    }
    /// The total mass.
    pub fn mass(&self) -> f64 {
        self.m_a + self.m_b
    }
    /// The reduced mass of the two sites, `m_a m_b / (m_a + m_b)`.
    pub fn mu(&self) -> f64 {
        self.m_a * self.m_b / (self.m_a + self.m_b)
    }
    /// The moment of inertia about the centre of mass, `mu l^2`.
    pub fn inertia(&self) -> f64 {
        self.mu() * self.l * self.l
    }
    /// The fraction of `d` from A to the centre of mass, `m_b / m`.
    pub fn com_fraction(&self) -> f64 {
        self.m_b / self.mass()
    }
}

/// The site state.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct State {
    /// The box edge.
    pub box_l: f64,
    /// Site A, wrapped into `[0, box_l)`.
    pub pos_a: Vec<[f64; 3]>,
    /// The periodic image of site A.
    pub image: Vec<[i64; 3]>,
    /// The bond vectors `r_B - r_A`.
    pub bond: Vec<[f64; 3]>,
    /// Site A velocities.
    pub vel_a: Vec<[f64; 3]>,
    /// Site B velocities.
    pub vel_b: Vec<[f64; 3]>,
    /// The masses and the constraint.
    pub mech: Mechanics,
    /// The simulated time.
    pub time: f64,
    /// The number of steps done.
    pub step: u64,
}

/// `a + s b`.
#[inline]
pub fn axpy(a: [f64; 3], s: f64, b: [f64; 3]) -> [f64; 3] {
    [a[0] + s * b[0], a[1] + s * b[1], a[2] + s * b[2]]
}

/// `a . b`.
#[inline]
pub fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// `a - b`.
#[inline]
pub fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

/// `a x b`.
#[inline]
pub fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

impl State {
    /// An empty state in a box of edge `box_l`.
    pub fn new(box_l: f64, mech: Mechanics) -> State {
        State {
            box_l,
            pos_a: Vec::new(),
            image: Vec::new(),
            bond: Vec::new(),
            vel_a: Vec::new(),
            vel_b: Vec::new(),
            mech,
            time: 0.0,
            step: 0,
        }
    }

    /// The number of monomers.
    pub fn len(&self) -> usize {
        self.pos_a.len()
    }

    /// No monomers.
    pub fn is_empty(&self) -> bool {
        self.pos_a.is_empty()
    }

    /// Add a monomer with site A at `a` (any image) and the unit patch
    /// direction `n`, at rest.
    pub fn push(&mut self, a: [f64; 3], n: [f64; 3]) {
        let norm = dot(n, n).sqrt();
        let d = n.map(|x| x * self.mech.l / norm);
        self.pos_a.push([0.0; 3]);
        self.image.push([0; 3]);
        let i = self.len() - 1;
        self.set_a_unwrapped(i, a);
        self.bond.push(d);
        self.vel_a.push([0.0; 3]);
        self.vel_b.push([0.0; 3]);
    }

    /// Put site A of `i` at the unwrapped position `a`.
    pub fn set_a_unwrapped(&mut self, i: usize, a: [f64; 3]) {
        for k in 0..3 {
            let s = (a[k] / self.box_l).floor();
            let mut w = a[k] - s * self.box_l;
            let mut img = s as i64;
            if w >= self.box_l {
                w -= self.box_l;
                img += 1;
            }
            if w < 0.0 {
                w += self.box_l;
                img -= 1;
            }
            self.pos_a[i][k] = w;
            self.image[i][k] = img;
        }
    }

    /// Move site A of `i` by `dx`, keeping it wrapped.
    #[inline]
    pub fn move_a(&mut self, i: usize, dx: [f64; 3]) {
        let l = self.box_l;
        for (k, &step) in dx.iter().enumerate() {
            let mut x = self.pos_a[i][k] + step;
            if x >= l || x < 0.0 {
                let s = (x / l).floor();
                x -= s * l;
                self.image[i][k] += s as i64;
                if x >= l {
                    x -= l;
                    self.image[i][k] += 1;
                }
                if x < 0.0 {
                    x += l;
                    self.image[i][k] -= 1;
                }
            }
            self.pos_a[i][k] = x;
        }
    }

    /// The unwrapped position of site A of `i`.
    pub fn a_unwrapped(&self, i: usize) -> [f64; 3] {
        std::array::from_fn(|k| self.pos_a[i][k] + self.image[i][k] as f64 * self.box_l)
    }

    /// The unwrapped centre of mass of `i`.
    pub fn com_unwrapped(&self, i: usize) -> [f64; 3] {
        axpy(self.a_unwrapped(i), self.mech.com_fraction(), self.bond[i])
    }

    /// The centre-of-mass velocity of `i`.
    #[inline]
    pub fn com_velocity(&self, i: usize) -> [f64; 3] {
        let (ma, mb) = (self.mech.m_a, self.mech.m_b);
        let m = ma + mb;
        std::array::from_fn(|k| (ma * self.vel_a[i][k] + mb * self.vel_b[i][k]) / m)
    }

    /// The minimum image of `x`.
    #[inline]
    pub fn min_image(&self, mut x: [f64; 3]) -> [f64; 3] {
        let l = self.box_l;
        let inv = 1.0 / l;
        for v in &mut x {
            *v -= l * (*v * inv).round();
        }
        x
    }

    /// The minimum-image vector `r_jA - r_iA`.
    #[inline]
    pub fn separation(&self, i: usize, j: usize) -> [f64; 3] {
        self.min_image(sub(self.pos_a[j], self.pos_a[i]))
    }

    /// Translational kinetic energy (centres of mass) and rotational
    /// kinetic energy (the rest of the site kinetic energy).
    pub fn kinetic_energies(&self) -> (f64, f64) {
        let (ma, mb) = (self.mech.m_a, self.mech.m_b);
        let m = ma + mb;
        let (mut total, mut trans) = (0.0, 0.0);
        for i in 0..self.len() {
            total += 0.5
                * (ma * dot(self.vel_a[i], self.vel_a[i]) + mb * dot(self.vel_b[i], self.vel_b[i]));
            let v = self.com_velocity(i);
            trans += 0.5 * m * dot(v, v);
        }
        (trans, total - trans)
    }

    /// Total linear momentum.
    pub fn momentum(&self) -> [f64; 3] {
        let mut p = [0.0; 3];
        for i in 0..self.len() {
            for (k, pk) in p.iter_mut().enumerate() {
                *pk += self.mech.m_a * self.vel_a[i][k] + self.mech.m_b * self.vel_b[i][k];
            }
        }
        p
    }

    /// Total angular momentum about the origin, from the unwrapped sites
    /// (meaningful for an isolated cluster).
    pub fn angular_momentum(&self) -> [f64; 3] {
        let mut l = [0.0; 3];
        for i in 0..self.len() {
            let a = self.a_unwrapped(i);
            let b = axpy(a, 1.0, self.bond[i]);
            let la = cross(a, self.vel_a[i]);
            let lb = cross(b, self.vel_b[i]);
            for k in 0..3 {
                l[k] += self.mech.m_a * la[k] + self.mech.m_b * lb[k];
            }
        }
        l
    }

    /// The largest relative violation of the position constraint
    /// `| |d| - l | / l` and of the velocity constraint `|d . (vB - vA)| / l`.
    pub fn constraint_errors(&self) -> (f64, f64) {
        let l = self.mech.l;
        let (mut ep, mut ev) = (0.0_f64, 0.0_f64);
        for i in 0..self.len() {
            let d = self.bond[i];
            ep = ep.max((dot(d, d).sqrt() - l).abs() / l);
            let u = sub(self.vel_b[i], self.vel_a[i]);
            ev = ev.max(dot(d, u).abs() / l);
        }
        (ep, ev)
    }

    /// The number density.
    pub fn density(&self) -> f64 {
        self.len() as f64 / self.box_l.powi(3)
    }

    /// The volume.
    pub fn volume(&self) -> f64 {
        self.box_l.powi(3)
    }
}
