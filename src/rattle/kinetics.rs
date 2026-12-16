//! Reaction kinetics from the trajectory.
//!
//! * **Committed events** (stable-state definitions, separate from the
//!   equilibrium bond `r < r_t`): a pair becomes *bound* when its A-A
//!   distance drops below `r_in` (inside the bond basin, past the barrier)
//!   and *unbound* when it exceeds `r_out` (beyond the outer contact). A
//!   formation event is the entry into the bound state of a pair that was
//!   unbound; a dissociation event the reverse. Transient visits that
//!   recross the barrier without reaching `r_in` (or `r_out`) are not events.
//!   Pairs bound at the start of a run are left-censored; pairs still bound
//!   at the end are written as right-censored.
//! * **Barrier-top crossings**: the number of inward and outward crossings
//!   of `r_t` (the transition-state dividing surface), counted at every
//!   check among pairs inside `r_out`; the inward crossing flux is the TST
//!   rate, and committed formations over inward crossings estimate the
//!   transmission coefficient.
//! * **Intermittent bond correlation** `C(t) = <sum h_ij(0) h_ij(t)> / <sum h_ij>`
//!   with `h_ij` the equilibrium bond indicator, from stored bond sets at
//!   regularly spaced origins.

use std::collections::{HashMap, HashSet, VecDeque};

use serde::{Deserialize, Serialize};

use super::neighbors::NeighborList;
use super::state::{State, dot};

/// Kinds of events.
pub const FORMATION: f64 = 1.0;
/// A dissociation (the row carries the lifetime).
pub const DISSOCIATION: f64 = -1.0;
/// A bond still open at the end of the trajectory (right-censored).
pub const CENSORED: f64 = 0.0;

/// An open bound pair.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct Open {
    /// When it formed (the run start for a left-censored bond).
    pub start: f64,
    /// It was bound when tracking began.
    pub left_censored: bool,
    /// Barrier-top recrossings counted while bound.
    pub recrossings: u32,
}

/// The tracker.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Kinetics {
    /// Committed bound below this.
    pub r_in: f64,
    /// Committed unbound above this.
    pub r_out: f64,
    /// The transition-state dividing surface.
    pub r_t: f64,
    /// Open bonds, keyed `i * n + j`.
    open: HashMap<u64, Open>,
    /// Side of `r_t` (true: inside) of pairs inside `r_out`.
    side: HashMap<u64, bool>,
    /// Inward crossings of `r_t`.
    pub crossings_in: u64,
    /// Outward crossings of `r_t`.
    pub crossings_out: u64,
    /// Committed formations.
    pub formations: u64,
    /// Committed dissociations.
    pub dissociations: u64,
    /// Time tracked.
    pub tracked_time: f64,
    /// Started.
    started: bool,
    last_time: f64,
    /// Event rows not yet written: (t, i, j, kind, lifetime, left_censored, recrossings).
    #[serde(skip)]
    pub pending: Vec<[f64; 7]>,
}

impl Kinetics {
    /// A tracker with these surfaces.
    pub fn new(r_in: f64, r_t: f64, r_out: f64) -> Kinetics {
        Kinetics {
            r_in,
            r_out,
            r_t,
            open: HashMap::new(),
            side: HashMap::new(),
            crossings_in: 0,
            crossings_out: 0,
            formations: 0,
            dissociations: 0,
            tracked_time: 0.0,
            started: false,
            last_time: 0.0,
            pending: Vec::new(),
        }
    }

    /// Check the state at its time. `list` must contain every pair within `r_out`.
    pub fn check(&mut self, s: &State, list: &NeighborList) {
        let n = s.len() as u64;
        let t = s.time;
        let (rin2, rout2, rt2) = (
            self.r_in * self.r_in,
            self.r_out * self.r_out,
            self.r_t * self.r_t,
        );
        if self.started {
            self.tracked_time += t - self.last_time;
        }
        let mut seen: HashSet<u64> = HashSet::with_capacity(self.side.len() + 16);
        for &(i, j) in &list.pairs {
            let r = s.separation(i as usize, j as usize);
            let r2 = dot(r, r);
            if r2 >= rout2 {
                continue;
            }
            let key = u64::from(i) * n + u64::from(j);
            seen.insert(key);
            let inside = r2 < rt2;
            if let Some(prev) = self.side.insert(key, inside)
                && prev != inside
            {
                if inside {
                    self.crossings_in += 1;
                } else {
                    self.crossings_out += 1;
                }
                if let Some(o) = self.open.get_mut(&key) {
                    o.recrossings += 1;
                }
            }
            if r2 < rin2 && !self.open.contains_key(&key) {
                if self.started {
                    self.formations += 1;
                    self.pending
                        .push([t, f64::from(i), f64::from(j), FORMATION, 0.0, 0.0, 0.0]);
                }
                self.open.insert(
                    key,
                    Open {
                        start: t,
                        left_censored: !self.started,
                        recrossings: 0,
                    },
                );
            }
        }
        // Pairs that left r_out: dissociations of open bonds.
        self.side.retain(|k, _| seen.contains(k));
        let mut closed = Vec::new();
        for (&key, o) in &self.open {
            if !seen.contains(&key) {
                closed.push((key, *o));
            }
        }
        closed.sort_unstable_by_key(|c| c.0); // deterministic event order
        for (key, o) in closed {
            self.open.remove(&key);
            self.dissociations += 1;
            let (i, j) = (key / n, key % n);
            self.pending.push([
                t,
                i as f64,
                j as f64,
                DISSOCIATION,
                t - o.start,
                if o.left_censored { 1.0 } else { 0.0 },
                f64::from(o.recrossings),
            ]);
        }
        self.started = true;
        self.last_time = t;
    }

    /// Rows for the bonds still open (right-censored), at the end of a trajectory.
    pub fn censor_open(&mut self, t: f64, n: usize) {
        let n = n as u64;
        let mut rows: Vec<[f64; 7]> = self
            .open
            .iter()
            .map(|(&k, o)| {
                [
                    t,
                    (k / n) as f64,
                    (k % n) as f64,
                    CENSORED,
                    t - o.start,
                    if o.left_censored { 1.0 } else { 0.0 },
                    f64::from(o.recrossings),
                ]
            })
            .collect();
        rows.sort_by(|a, b| a[1].total_cmp(&b[1]).then(a[2].total_cmp(&b[2])));
        self.pending.extend(rows);
    }

    /// The number of committed bound pairs.
    pub fn bound(&self) -> usize {
        self.open.len()
    }
}

/// The intermittent bond correlation from bond sets at origins spaced `every` checks.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Intermittent {
    /// Number of lags.
    pub lags: usize,
    /// Stored sets (most recent last).
    sets: VecDeque<Vec<u64>>,
    /// `sum h(0) h(t)` per lag.
    pub overlap: Vec<f64>,
    /// Origins counted per lag.
    pub origins: Vec<f64>,
    /// `sum h(0)` over origins.
    pub norm: Vec<f64>,
    /// The spacing of the origins in time.
    pub spacing: f64,
}

impl Intermittent {
    /// A correlator of `lags` lags spaced `spacing` in time.
    pub fn new(lags: usize, spacing: f64) -> Intermittent {
        Intermittent {
            lags,
            sets: VecDeque::new(),
            overlap: vec![0.0; lags],
            origins: vec![0.0; lags],
            norm: vec![0.0; lags],
            spacing,
        }
    }

    /// Add the bonded pairs (sorted keys) of a new origin.
    pub fn add(&mut self, bonded: &[(u32, u32)], n: usize) {
        let mut keys: Vec<u64> = bonded
            .iter()
            .map(|&(i, j)| u64::from(i) * n as u64 + u64::from(j))
            .collect();
        keys.sort_unstable();
        self.sets.push_back(keys);
        if self.sets.len() > self.lags {
            self.sets.pop_front();
        }
        let now = self.sets.back().expect("just pushed");
        let m = self.sets.len();
        for (lag, old) in self.sets.iter().rev().enumerate().take(m) {
            // sorted intersection
            let (mut a, mut b, mut c) = (0, 0, 0usize);
            while a < old.len() && b < now.len() {
                match old[a].cmp(&now[b]) {
                    std::cmp::Ordering::Less => a += 1,
                    std::cmp::Ordering::Greater => b += 1,
                    std::cmp::Ordering::Equal => {
                        c += 1;
                        a += 1;
                        b += 1;
                    }
                }
            }
            self.overlap[lag] += c as f64;
            self.origins[lag] += 1.0;
            self.norm[lag] += old.len() as f64;
        }
    }
}
