//! Helpers the kernel modules share: a slot's degree, the CPU layout's units, the f64 check
//! and the multiplication by a power of i (review 2026-12-16, L17). The relative frames of
//! leaves are `frame`'s.

use cubecl::prelude::*;

use crate::buffer::DeviceFloat;
use crate::device::{Device, Precision};
use crate::error::KernelError;

/// The degree n of slot k (n² ≤ k < (n + 1)²).
#[cube]
pub(crate) fn degree_of(k: usize) -> usize {
    let mut n = 0usize;
    while (n + 1) * (n + 1) <= k {
        n += 1;
    }
    n
}

/// (re + i im) iᵏ, exactly: (re, im), (−im, re), (−re, −im), (im, −re) for k mod 4 = 0, 1,
/// 2, 3.
#[cube]
pub(crate) fn times_i_pow<F: Float>(re: F, im: F, k: usize) -> (F, F) {
    let r = k % 4;
    let mut out_re = re;
    let mut out_im = im;
    if r == 1 {
        out_re = -im;
        out_im = re;
    } else if r == 2 {
        out_re = -re;
        out_im = -im;
    } else if r == 3 {
        out_re = im;
        out_im = -re;
    }
    (out_re, out_im)
}

/// The units of a CPU-layout launch over `items` rows or items: the device's cap, at most
/// one unit per item.
pub(crate) fn cpu_units(device: &Device, items: usize) -> u32 {
    (device.units_cap() as usize)
        .min(device.info().max_units_per_cube.max(1) as usize)
        .min(items)
        .max(1) as u32
}

/// The f64-only kernels' check: `Ok` for f64, [`KernelError::UnsupportedPrecision`]
/// otherwise.
pub(crate) fn require_f64<T: DeviceFloat>(device: &Device) -> Result<(), KernelError> {
    if T::FLOAT == Precision::F64 {
        Ok(())
    } else {
        Err(KernelError::UnsupportedPrecision {
            backend: device.backend(),
            precision: T::FLOAT,
        })
    }
}
