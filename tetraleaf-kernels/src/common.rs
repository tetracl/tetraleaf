//! Shared helpers for slot degrees and multiplication by powers of i. Kernels check
//! precision with `Device::require` and obtain relative leaf frames from `frame`.

use cubecl::prelude::*;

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
