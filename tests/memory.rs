//! Memory allocation and leak checks for the simulation loops
//! (`cargo test --test memory -- --nocapture`).
//!
//! This test binary installs a counting global allocator, so it sees
//! every allocation of the code under test. It holds a single test on
//! purpose: no other test runs concurrently, so the allocation counts
//! are attributable. It checks that
//!
//! - the hot loop (displacement moves) does not allocate at all,
//! - the volume moves only allocate the position snapshot,
//! - an ensemble that is created, equilibrated and sampled returns
//!   every byte when dropped (no leaks),
//! - the peak memory of a 256-particle simulation stays small.

use std::alloc::{GlobalAlloc, Layout, System};
use std::hint::black_box;
use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering};
use std::time::Instant;

use mc::potentials::ForceField;
use mc::system::{Component, Ensemble, Particle};

/// Bytes currently allocated.
static CURRENT: AtomicUsize = AtomicUsize::new(0);
/// Peak of the currently allocated bytes.
static PEAK: AtomicUsize = AtomicUsize::new(0);
/// Total number of allocations.
static TOTAL_ALLOCATIONS: AtomicU64 = AtomicU64::new(0);
/// Total number of allocated bytes.
static TOTAL_BYTES: AtomicU64 = AtomicU64::new(0);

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
            TOTAL_BYTES.fetch_add(size as u64, Ordering::Relaxed);
        }
        ptr
    }

    unsafe fn dealloc(&self, ptr: *mut u8, layout: Layout) {
        if !ptr.is_null() {
            unsafe { System.dealloc(ptr, layout) };
            CURRENT.fetch_sub(layout.size(), Ordering::Relaxed);
        }
    }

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
            TOTAL_BYTES.fetch_add(new_size as u64, Ordering::Relaxed);
        }
        new_ptr
    }
}

#[global_allocator]
static GLOBAL: Counting = Counting;

fn current_bytes() -> usize {
    CURRENT.load(Ordering::Relaxed)
}

fn total_allocations() -> u64 {
    TOTAL_ALLOCATIONS.load(Ordering::Relaxed)
}

fn total_bytes() -> u64 {
    TOTAL_BYTES.load(Ordering::Relaxed)
}

/// The first `npart` points of a simple cubic lattice in a box of edge
/// `box_len` (Angstrom).
fn lattice(npart: usize, box_len: f64) -> Vec<[f64; 3]> {
    let n = (npart as f64).cbrt().ceil() as usize;
    let step = box_len / n as f64;
    let mut positions = Vec::new();
    for ix in 0..n {
        for iy in 0..n {
            for iz in 0..n {
                if positions.len() < npart {
                    positions.push([
                        (ix as f64 + 0.5) * step,
                        (iy as f64 + 0.5) * step,
                        (iz as f64 + 0.5) * step,
                    ]);
                }
            }
        }
    }
    positions
}

/// An argon-like ensemble (as in `examples/*.json`) with `nper_box`
/// particles on a lattice in each of its `nbox` boxes, in a cubic box
/// of edge `box_len`.
fn argon_ensemble_in(box_len: f64, nbox: usize, nper_box: usize) -> Ensemble {
    let component = Component {
        name: "Ar".to_string(),
        mass: 39.948,
        force_field: ForceField::lennard_jones(119.8, 3.405, 8.5),
    };
    let lengths: Vec<f64> = (0..nbox).map(|_| box_len).collect();
    let mut ens = Ensemble::new(&lengths, 87.3, 42, &[component.clone()]);
    for sys in ens.systems.iter_mut() {
        for position in lattice(nper_box, box_len) {
            sys.add_particle(Particle::new("Ar", position, component.force_field.clone(), 0));
        }
    }
    ens
}

/// The 23.4 A liquid box of `examples/nvt.json`.
fn argon_ensemble(nbox: usize, nper_box: usize) -> Ensemble {
    argon_ensemble_in(23.4, nbox, nper_box)
}

#[test]
fn allocations_and_leaks_of_the_simulation_loops() {
    let baseline = current_bytes();
    // Note: no heap-using reporting before the leak assertions - printing
    // and formatting allocate (and the test harness keeps a capture
    // buffer alive), which would show up as a leak. The numbers are
    // collected in plain locals and reported at the very end.
    let volume_per_move;
    let volume_ms;
    let peak_kib;

    // --- The hot loop: displacement moves must not allocate at all. ---
    {
        // A 40 A box keeps the list sphere under the volume-fraction
        // cutoff of src/neighbors, so the list is active (in the 23.4 A
        // liquid box the skin covers half the box and the list would
        // disable itself).
        let mut ens = argon_ensemble_in(40.0, 1, 256);
        let mut av = [0.0; 2];
        // Warm-up: the Verlet neighbor list (performance TODO item 3)
        // allocates its CSR arrays, its cell grid, its SoA scratch and
        // its displacement counters on the first rebuilds. The warm-up
        // loop sizes all the buffers; the rebuilds themselves then only
        // reuse them (clear + refill) - that reuse is what the
        // assertion checks.
        for _ in 0..600 {
            ens.move_particle(&mut av, black_box(0.5));
        }
        let rebuilds = ens.systems[0].verlet.rebuilds;
        assert!(
            ens.systems[0].verlet.valid && rebuilds >= 2,
            "the warm-up must have left an active, rebuilt list"
        );
        let a0 = total_allocations();
        for _ in 0..2000 {
            ens.move_particle(&mut av, black_box(0.5));
        }
        let allocated = total_allocations() - a0;
        assert_eq!(
            allocated, 0,
            "the displacement moves allocated {allocated} times; the hot loop \
             (including {rebuilds} warm rebuilds) must be allocation-free"
        );
        black_box(&ens);
    }

    // Everything the sweep touched is freed again when it is dropped.
    assert_eq!(
        current_bytes(),
        baseline,
        "the displacement-sweep ensemble leaked memory"
    );

    // --- Volume moves: only the position snapshot is allocated. ---
    {
        let mut ens = argon_ensemble(1, 256);
        let mut av = [0.0; 2];
        // Pressure in the internal unit (Kelvin/Angstrom^3), 1 bar.
        let press = mc::units::pressure_pa_to_kelvin_per_a3(1.0e5);
        let moves = 200;
        let a0 = total_allocations();
        let start = Instant::now();
        for _ in 0..moves {
            ens.volume_npt(&mut av, 100.0, press);
        }
        let allocated = total_allocations() - a0;
        // Each move snapshots the old positions once (a Vec<[f64; 3]>).
        let per_move = allocated as f64 / moves as f64;
        assert!(
            per_move <= 2.0,
            "the volume moves allocated {per_move:.1} times per move (expected only the position snapshot)"
        );
        volume_per_move = per_move;
        volume_ms = start.elapsed().as_secs_f64() * 1e3 / moves as f64;
    }
    assert_eq!(
        current_bytes(),
        baseline,
        "the volume-move ensemble leaked memory"
    );

    // --- A full setup: initialize from scratch, sample, drop: no leaks. ---
    {
        let mut ens = Ensemble::new(&[23.4], 87.3, 42, &[{
            let mut c = Component::new("Ar");
            c.mass = 39.948;
            c.force_field = ForceField::lennard_jones(119.8, 3.405, 8.5);
            c
        }]);
        ens.init(&[256]);

        let mut av = [0.0; 2];
        for _ in 0..500 {
            ens.move_particle(&mut av, 0.5);
        }

        let peak = PEAK.load(Ordering::Relaxed);
        let extra_peak = peak - baseline;
        // The particles (256 x ~60 bytes), the snapshot buffer and the
        // random number generator: a few tens of KiB at most.
        assert!(
            extra_peak < 4 * 1024 * 1024,
            "the simulation peaked at {extra_peak} bytes"
        );
        peak_kib = extra_peak as f64 / 1024.0;
    }

    // After the last drop every byte is back: no leaks anywhere.
    assert_eq!(
        current_bytes(),
        baseline,
        "memory leaked: {} bytes above the baseline",
        current_bytes() - baseline
    );

    println!("=== memory report ===");
    println!(
        "volume moves: {volume_per_move:.1} allocations/move, {volume_ms:.1} ms/move (debug profile)"
    );
    println!(
        "peak allocated by the 256-particle simulation: {peak_kib:.1} KiB \
         (total allocations: {}, total bytes: {} MiB)",
        total_allocations(),
        total_bytes() / (1024 * 1024)
    );
}
