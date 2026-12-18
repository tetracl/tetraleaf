//! The helpers that the device examples share (feature `gpu`; Helmholtz CHA.4, review
//! 2026-11-25, K9): the timing of a device call ([`time`]), the warm-up before the first
//! timed launch ([`warm_up`]), the relative L2 difference of two outputs ([`relative_l2`])
//! and the throughputs of the GEMM spike that `m2l_kernels` and `translation_kernels`
//! compare against ([`SPIKE_DEVICE`], [`SPIKE_DEGREES`], [`SPIKE_COLUMNS`],
//! [`SPIKE_HAND`], [`SPIKE_LIBRARY`]).
//!
//! They were copies in the examples `m2l_kernels`, `rotation_kernels`, `gemm_variants`,
//! `translation_kernels` and `leaf_kernels`, moved here unchanged: every example times and
//! measures as before.

use std::time::Instant;

use tetraleaf_kernels::Device;
use tetraleaf_math::RealScalar;

use crate::bench::median_time_per_call;

/// The median seconds per call of `run`, queued between syncs: `run` once and a sync first
/// (compilation excluded), then [`median_time_per_call`] over batches of calls, each batch
/// ended by a sync.
pub fn time(device: &mut Device, mut run: impl FnMut(&mut Device)) -> f64 {
    run(device);
    device.sync().unwrap();
    median_time_per_call(|calls| {
        let start = Instant::now();
        for _ in 0..calls {
            run(device);
        }
        device.sync().unwrap();
        start.elapsed()
    })
}

/// Keeps the device busy for half a second (zeroing a buffer of 2²² f32, 16 launches per
/// sync), so that the first timed launch does not meet a GPU clocked down while the host
/// built its tables or its FMM (the first row was 10–30 times slower than the same shape
/// later without it).
pub fn warm_up(device: &mut Device) {
    let mut buffer = device.alloc::<f32>(1 << 22).unwrap();
    let start = Instant::now();
    while start.elapsed().as_secs_f64() < 0.5 {
        for _ in 0..16 {
            tetraleaf_kernels::movement::zero(device, buffer.as_slice_mut()).unwrap();
        }
        device.sync().unwrap();
    }
}

/// The relative L2 difference ‖a − b‖₂ / ‖b‖₂ of `a` from `b`, in f64 (each value converted
/// by [`RealScalar::to_f64`], both sums in one pass in slice order); ‖a − b‖₂ itself where
/// ‖b‖₂ = 0.
pub fn relative_l2<T: RealScalar>(a: &[T], b: &[T]) -> f64 {
    let (mut d, mut r) = (0.0f64, 0.0f64);
    for (&x, &y) in a.iter().zip(b) {
        let (x, y) = (RealScalar::to_f64(x), RealScalar::to_f64(y));
        d += (x - y).powi(2);
        r += y.powi(2);
    }
    if r > 0.0 { (d / r).sqrt() } else { d.sqrt() }
}

/// The device whose figures the spike measured (results-m3max-0.11.md).
pub const SPIKE_DEVICE: &str = "Apple M3 Max";

/// The degrees p of the spike's table (rows of [`SPIKE_HAND`] and [`SPIKE_LIBRARY`]).
pub const SPIKE_DEGREES: [usize; 4] = [4, 8, 12, 16];

/// The column counts B of the spike's table (columns of [`SPIKE_HAND`] and
/// [`SPIKE_LIBRARY`]).
pub const SPIKE_COLUMNS: [usize; 3] = [1_000, 10_000, 100_000];

/// The spike's Metal f32 GFLOP/s (results-m3max-0.11.md) per p of [`SPIKE_DEGREES`] and B
/// of [`SPIKE_COLUMNS`]: the best hand-written kernel (`tiled-smem`, `tiled-reg-cols`,
/// `tiled-reg-rows`).
pub const SPIKE_HAND: [[f64; 3]; 4] = [
    [239.0, 1431.4, 3078.5],
    [625.4, 3585.1, 2921.2],
    [1426.1, 3903.3, 3081.7],
    [2145.5, 3572.2, 3309.8],
];

/// The spike's Metal f32 GFLOP/s of the library `simple_cyclic_cmma`, as [`SPIKE_HAND`]
/// (`None`: rejected).
pub const SPIKE_LIBRARY: [[Option<f64>; 3]; 4] = [
    [None, None, None],
    [Some(2045.2), Some(3792.3), Some(4052.7)],
    [Some(3396.3), Some(4538.9), Some(3955.4)],
    [Some(3894.3), Some(4474.6), Some(4203.7)],
];
