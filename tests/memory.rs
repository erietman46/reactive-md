//! Memory allocation and leak checks for the simulation loops
//! (`cargo test --test memory -- --nocapture`).
//!
//! This test binary installs a counting global allocator, so it sees
//! every allocation of the code under test. It holds a single test on
//! purpose: no other test runs concurrently, so the allocation counts
//! are attributable. It checks that
//!
//! - every move allocates at most its snapshot (translations nothing),
//! - an ensemble of every potential returns every byte when dropped,
//! - the peak memory of a 256-particle simulation stays small.

// Exact float comparisons are intended here (allocation counts).
#![allow(clippy::float_cmp)]

use mc::system::Ensemble;
use mc::system::testing::{all_potentials, argon, ensemble};
use std::alloc::{GlobalAlloc, Layout, System};
use std::hint::black_box;
use std::sync::atomic::{AtomicUsize, Ordering};

/// Bytes currently allocated.
static CURRENT: AtomicUsize = AtomicUsize::new(0);
/// Peak of the currently allocated bytes.
static PEAK: AtomicUsize = AtomicUsize::new(0);
/// Total number of allocations.
static TOTAL_ALLOCATIONS: AtomicUsize = AtomicUsize::new(0);
/// Total number of allocated bytes.
static TOTAL_BYTES: AtomicUsize = AtomicUsize::new(0);

/// A counting wrapper around the system allocator.
struct Counting;

unsafe impl GlobalAlloc for Counting {
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        let ptr = unsafe { System.alloc(layout) };
        if !ptr.is_null() {
            let size = layout.size();
            let now = CURRENT.fetch_add(size, Ordering::Relaxed) + size;
            PEAK.fetch_max(now, Ordering::Relaxed);
            TOTAL_ALLOCATIONS.fetch_add(1, Ordering::Relaxed);
            TOTAL_BYTES.fetch_add(size, Ordering::Relaxed);
        }
        ptr
    }

    unsafe fn dealloc(&self, ptr: *mut u8, layout: Layout) {
        if !ptr.is_null() {
            unsafe { System.dealloc(ptr, layout) };
            CURRENT.fetch_sub(layout.size(), Ordering::Relaxed);
        }
    }

    // how this unsafe block is safe in reality
    unsafe fn realloc(&self, ptr: *mut u8, layout: Layout, new_size: usize) -> *mut u8 {
        let new_ptr = unsafe { System.realloc(ptr, layout, new_size) };
        if !new_ptr.is_null() {
            let old_size = layout.size();
            if new_size >= old_size {
                let now =
                    CURRENT.fetch_add(new_size - old_size, Ordering::Relaxed) + new_size - old_size;
                PEAK.fetch_max(now, Ordering::Relaxed);
            } else {
                CURRENT.fetch_sub(old_size - new_size, Ordering::Relaxed);
            }
            TOTAL_ALLOCATIONS.fetch_add(1, Ordering::Relaxed);
            TOTAL_BYTES.fetch_add(new_size, Ordering::Relaxed);
        }
        new_ptr
    }
}

#[global_allocator]
static GLOBAL: Counting = Counting;

fn current_bytes() -> usize {
    CURRENT.load(Ordering::Relaxed)
}

fn total_allocations() -> usize {
    TOTAL_ALLOCATIONS.load(Ordering::Relaxed)
}

fn total_bytes() -> usize {
    TOTAL_BYTES.load(Ordering::Relaxed)
}

/// The allocations per call of `op` after `warm` warm-up calls.
fn allocations_per_call(
    ens: &mut Ensemble,
    warm: usize,
    calls: usize,
    op: fn(&mut Ensemble),
) -> f64 {
    for _ in 0..warm {
        op(ens);
    }
    let a0 = total_allocations();
    for _ in 0..calls {
        op(black_box(&mut *ens));
    }
    (total_allocations() - a0) as f64 / calls as f64
}

#[test]
fn allocations_and_leaks_of_the_moves() {
    let baseline = current_bytes();
    // No printing before the leak checks: formatting allocates. The
    // numbers are collected and reported at the end.
    let mut report = [0.0; 4];

    // Every move of an argon box with an active Verlet list (40 A): the
    // translations allocate nothing once the list buffers are sized, a
    // volume change only its position snapshot, a Gibbs volume change one
    // per box, a Gibbs swap only when a box outgrows its capacity.
    {
        let mut ens = ensemble(&[argon()], &[&[256]], 40.0, 87.3, 42);
        report[0] = allocations_per_call(&mut ens, 600, 2000, Ensemble::translation);
        assert!(ens.systems[0].verlet.valid && ens.systems[0].verlet.rebuilds >= 2);
        assert_eq!(report[0], 0.0, "translations must not allocate");
        ens.systems[0].volume_change.max_step = 100.0;
        report[1] = allocations_per_call(&mut ens, 10, 200, |e| e.volume_change(0));
        assert!(report[1] <= 2.0, "volume change: {} allocations", report[1]);

        let mut gibbs = ensemble(&[argon()], &[&[128], &[128]], 40.0, 87.3, 42);
        gibbs.gibbs_volume_change.max_step = 100.0;
        report[2] = allocations_per_call(&mut gibbs, 10, 200, Ensemble::gibbs_volume_change);
        assert!(
            report[2] <= 4.0,
            "Gibbs volume change: {} allocations",
            report[2]
        );
        report[3] = allocations_per_call(&mut gibbs, 2000, 2000, Ensemble::gibbs_swap);
        assert!(report[3] <= 0.05, "Gibbs swap: {} allocations", report[3]);
    }
    assert_eq!(current_bytes(), baseline, "the moves leaked memory");

    // A full setup from scratch, with every potential: no leaks, and a
    // small peak.
    for (_, component, temp) in all_potentials() {
        let mut ens = Ensemble::new(&[[23.4; 3]], temp, 42, &[component]);
        ens.init(&[256], None, None);
        for sys in &mut ens.systems {
            sys.reset_energy();
        }
        for _ in 0..500 {
            ens.translation();
        }
        black_box(&ens);
    }
    let peak = PEAK.load(Ordering::Relaxed) - baseline;
    assert!(
        peak < 4 * 1024 * 1024,
        "the simulations peaked at {peak} bytes"
    );
    assert_eq!(current_bytes(), baseline, "memory leaked");

    println!(
        "allocations per call: translation {}, volume change {}, Gibbs volume change {}, Gibbs swap {}; peak {:.1} KiB; total {} MiB",
        report[0],
        report[1],
        report[2],
        report[3],
        peak as f64 / 1024.0,
        total_bytes() / (1024 * 1024)
    );
}
