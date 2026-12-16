//! Restartable on-the-fly correlators (all state is serializable into the
//! checkpoint, so a restarted run continues the same sums).
//!
//! * [`MultiTau`]: the multiple-tau correlator (Ramirez, Sukumaran, Vorselaars
//!   and Likhtman, J. Chem. Phys. 133, 154103 (2010)) of a vector signal,
//!   for chosen channel pairs `<x_a(t0) x_b(t0 + t)>`; level `k` holds
//!   `p` block averages of `m^k` samples, so lags up to `p m^(L-1)` samples
//!   cost `O(L p)` per sample. Used for the collective currents.
//! * [`OrderN`]: the order-n mean-squared displacement (Frenkel and Smit;
//!   Dubbeldam et al., Mol. Simul. 35, 1084 (2009)), exact at every stored lag.
//! * [`Vacf`]: the velocity autocorrelation of the centres of mass from
//!   origins spaced `stride` samples apart, also split by the bond state of
//!   the particle at the origin (free/bonded), and restricted to the time the
//!   particle stays continuously in that state (the conditional mobility).

use std::collections::VecDeque;

use serde::{Deserialize, Serialize};

/// The multiple-tau correlator.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MultiTau {
    /// Points per level.
    pub p: usize,
    /// Averaging factor between levels.
    pub m: usize,
    /// Channels.
    pub channels: usize,
    /// The correlated pairs `(a, b)`: `<x_a(0) x_b(t)>`.
    pub pairs: Vec<(usize, usize)>,
    /// The sample interval in time.
    pub dt: f64,
    buf: Vec<VecDeque<Vec<f64>>>,
    acc: Vec<Vec<f64>>,
    nacc: Vec<usize>,
    /// Sums per level, lag index and pair.
    pub sum: Vec<Vec<Vec<f64>>>,
    /// Counts per level and lag index.
    pub count: Vec<Vec<f64>>,
    /// Sum of each channel over the samples at level 0 (for the mean).
    pub mean_sum: Vec<f64>,
    /// Samples added.
    pub samples: u64,
}

impl MultiTau {
    /// A correlator of `channels` channels, `levels` levels.
    pub fn new(
        channels: usize,
        pairs: Vec<(usize, usize)>,
        p: usize,
        m: usize,
        levels: usize,
        dt: f64,
    ) -> MultiTau {
        let np = pairs.len();
        MultiTau {
            p,
            m,
            channels,
            pairs,
            dt,
            buf: vec![VecDeque::with_capacity(p); levels],
            acc: vec![vec![0.0; channels]; levels],
            nacc: vec![0; levels],
            sum: vec![vec![vec![0.0; np]; p]; levels],
            count: vec![vec![0.0; p]; levels],
            mean_sum: vec![0.0; channels],
            samples: 0,
        }
    }

    /// Add a sample.
    pub fn add(&mut self, x: &[f64]) {
        assert_eq!(x.len(), self.channels);
        self.samples += 1;
        for (s, v) in self.mean_sum.iter_mut().zip(x) {
            *s += v;
        }
        self.push(0, x.to_vec());
    }

    fn push(&mut self, level: usize, x: Vec<f64>) {
        if level >= self.buf.len() {
            return;
        }
        let buf = &mut self.buf[level];
        if buf.len() == self.p {
            buf.pop_back();
        }
        buf.push_front(x);
        let newest = &buf[0];
        let start = if level == 0 { 0 } else { self.p / self.m };
        for j in start..buf.len() {
            let old = &buf[j];
            for (k, &(a, b)) in self.pairs.iter().enumerate() {
                self.sum[level][j][k] += old[a] * newest[b];
            }
            self.count[level][j] += 1.0;
        }
        for (a, v) in self.acc[level].iter_mut().zip(newest.iter()) {
            *a += v;
        }
        self.nacc[level] += 1;
        if self.nacc[level] == self.m {
            let avg: Vec<f64> = self.acc[level].iter().map(|v| v / self.m as f64).collect();
            self.acc[level].iter_mut().for_each(|v| *v = 0.0);
            self.nacc[level] = 0;
            self.push(level + 1, avg);
        }
    }

    /// The lags (time) and the mean correlation of each pair, in increasing lag.
    pub fn result(&self) -> (Vec<f64>, Vec<Vec<f64>>) {
        let mut lags = Vec::new();
        let mut vals = Vec::new();
        for (level, (sums, counts)) in self.sum.iter().zip(&self.count).enumerate() {
            let start = if level == 0 { 0 } else { self.p / self.m };
            let scale = (self.m as f64).powi(level as i32);
            for j in start..self.p {
                if counts[j] > 0.0 {
                    lags.push(j as f64 * scale * self.dt);
                    vals.push(sums[j].iter().map(|s| s / counts[j]).collect());
                }
            }
        }
        (lags, vals)
    }
}

/// The order-n MSD of `n` particles.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct OrderN {
    /// Block length.
    pub b: usize,
    /// Levels.
    pub levels: usize,
    /// Sample interval in time.
    pub dt: f64,
    /// Stored positions: `[level][slot][particle]`.
    store: Vec<VecDeque<Vec<[f64; 3]>>>,
    /// MSD sums `[level][lag index]` (lag `(j + 1) b^level` samples).
    pub sum: Vec<Vec<f64>>,
    /// Per-axis sums (isotropy check), `[level][lag][axis]`.
    pub sum_axes: Vec<Vec<[f64; 3]>>,
    /// Counts (particle-origins).
    pub count: Vec<Vec<f64>>,
    /// Samples added.
    pub samples: u64,
}

impl OrderN {
    /// A new accumulator.
    pub fn new(b: usize, levels: usize, dt: f64) -> OrderN {
        OrderN {
            b,
            levels,
            dt,
            store: vec![VecDeque::with_capacity(b); levels],
            sum: vec![vec![0.0; b]; levels],
            sum_axes: vec![vec![[0.0; 3]; b]; levels],
            count: vec![vec![0.0; b]; levels],
            samples: 0,
        }
    }

    /// Add the unwrapped positions of a sample.
    pub fn add(&mut self, x: &[[f64; 3]]) {
        let n = self.samples;
        self.samples += 1;
        let mut stride = 1u64;
        for level in 0..self.levels {
            if !n.is_multiple_of(stride) {
                break;
            }
            let st = &mut self.store[level];
            for (j, old) in st.iter().enumerate() {
                let mut tot = 0.0;
                let mut axes = [0.0; 3];
                for (a, o) in x.iter().zip(old) {
                    for k in 0..3 {
                        let d = a[k] - o[k];
                        axes[k] += d * d;
                        tot += d * d;
                    }
                }
                self.sum[level][j] += tot;
                for k in 0..3 {
                    self.sum_axes[level][j][k] += axes[k];
                }
                self.count[level][j] += x.len() as f64;
            }
            if st.len() == self.b {
                st.pop_back();
            }
            st.push_front(x.to_vec());
            stride *= self.b as u64;
        }
    }

    /// Lags (time), MSD and per-axis MSD.
    pub fn result(&self) -> Vec<(f64, f64, [f64; 3], f64)> {
        let mut out = Vec::new();
        for level in 0..self.levels {
            let scale = (self.b as f64).powi(level as i32);
            for j in 0..self.b {
                let c = self.count[level][j];
                if c > 0.0 && (level == 0 || j >= 1) {
                    out.push((
                        (j + 1) as f64 * scale * self.dt,
                        self.sum[level][j] / c,
                        self.sum_axes[level][j].map(|v| v / c),
                        c,
                    ));
                }
            }
        }
        out.sort_by(|a, b| a.0.total_cmp(&b.0));
        out
    }
}

/// One origin of the VACF.
#[derive(Debug, Clone, Serialize, Deserialize)]
struct Origin {
    v0: Vec<[f64; 3]>,
    state0: Vec<bool>,
    alive: Vec<bool>,
    age: usize,
}

/// The VACF of the centres of mass.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Vacf {
    /// Lags (in samples).
    pub lags: usize,
    /// Origins every this many samples.
    pub stride: usize,
    /// Sample interval in time.
    pub dt: f64,
    origins: VecDeque<Origin>,
    /// `sum v(0).v(t)` over particle-origins.
    pub all: Vec<f64>,
    /// Particle-origins per lag.
    pub all_count: Vec<f64>,
    /// By the state at the origin `[free, bonded]`.
    pub by_state: [Vec<f64>; 2],
    /// Counts by state.
    pub by_state_count: [Vec<f64>; 2],
    /// Only while the particle stayed in its origin state.
    pub persistent: [Vec<f64>; 2],
    /// Counts of the persistent terms.
    pub persistent_count: [Vec<f64>; 2],
    samples: u64,
}

impl Vacf {
    /// A VACF of `lags` lags with origins every `stride` samples.
    pub fn new(lags: usize, stride: usize, dt: f64) -> Vacf {
        Vacf {
            lags,
            stride,
            dt,
            origins: VecDeque::new(),
            all: vec![0.0; lags],
            all_count: vec![0.0; lags],
            by_state: [vec![0.0; lags], vec![0.0; lags]],
            by_state_count: [vec![0.0; lags], vec![0.0; lags]],
            persistent: [vec![0.0; lags], vec![0.0; lags]],
            persistent_count: [vec![0.0; lags], vec![0.0; lags]],
            samples: 0,
        }
    }

    /// Add the centre-of-mass velocities and bond states (true: bonded) of a sample.
    pub fn add(&mut self, v: &[[f64; 3]], bonded: &[bool]) {
        if self.samples.is_multiple_of(self.stride as u64) {
            self.origins.push_back(Origin {
                v0: v.to_vec(),
                state0: bonded.to_vec(),
                alive: vec![true; v.len()],
                age: 0,
            });
        }
        self.samples += 1;
        for o in &mut self.origins {
            let lag = o.age;
            for i in 0..v.len() {
                let c = o.v0[i][0] * v[i][0] + o.v0[i][1] * v[i][1] + o.v0[i][2] * v[i][2];
                let s = usize::from(o.state0[i]);
                self.all[lag] += c;
                self.all_count[lag] += 1.0;
                self.by_state[s][lag] += c;
                self.by_state_count[s][lag] += 1.0;
                if o.alive[i] && bonded[i] == o.state0[i] {
                    self.persistent[s][lag] += c;
                    self.persistent_count[s][lag] += 1.0;
                } else {
                    o.alive[i] = false;
                }
            }
            o.age += 1;
        }
        while self.origins.front().is_some_and(|o| o.age >= self.lags) {
            self.origins.pop_front();
        }
    }
}
