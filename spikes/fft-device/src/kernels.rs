//! The spike's kernels: scatter and gather of the modes, tiling a base input over a batch,
//! the shared-memory FFT variants, and a tiled GEMM.
//!
//! Every buffer is a plain array of f64 values (the kernels are generic over `F: Float` and
//! launched with f64); planes are split, ring after ring.

use cubecl::prelude::*;

/// Units per cube of the elementwise kernels.
pub const ELEMENTWISE_UNITS: u32 = 256;
/// At most this many cubes per elementwise launch; the units stride over the rest.
pub const ELEMENTWISE_CUBES: u32 = 65_535;

/// The grid of an elementwise launch over `total` values: (cubes, units, threads).
pub fn elementwise_grid(total: usize, max_units: u32) -> (u32, u32, u32) {
    let units = ELEMENTWISE_UNITS.min(max_units).max(1);
    let cubes = (total.div_ceil(units as usize) as u32).clamp(1, ELEMENTWISE_CUBES);
    (cubes, units, cubes * units)
}

/// Synthesis's scatter: out[ring, s] = modes[ring, s + p] for s ≤ p, modes[ring, s − n + p]
/// for s ≥ n − p, else 0, for both planes. Writes every slot, so needs no zeroing.
#[cube(launch_unchecked)]
#[allow(clippy::too_many_arguments)]
pub fn scatter_kernel<F: Float>(
    modes_re: &[F],
    modes_im: &[F],
    out_re: &mut [F],
    out_im: &mut [F],
    total: u32,
    p: u32,
    n: u32,
    threads: u32,
) {
    let (p, n, total) = (p as usize, n as usize, total as usize);
    let k_count = 2 * p + 1;
    let mut i = ABSOLUTE_POS;
    while i < total {
        let ring = i / n;
        let s = i - ring * n;
        let mut re = F::new(0.0f32);
        let mut im = F::new(0.0f32);
        if s <= p {
            re = modes_re[ring * k_count + s + p];
            im = modes_im[ring * k_count + s + p];
        } else if s + p >= n {
            re = modes_re[ring * k_count + s + p - n];
            im = modes_im[ring * k_count + s + p - n];
        }
        out_re[i] = re;
        out_im[i] = im;
        i += threads as usize;
    }
}

/// Analysis's gather: modes[ring, k] = samples[ring, (k − p) mod n], both planes.
#[cube(launch_unchecked)]
#[allow(clippy::too_many_arguments)]
pub fn gather_kernel<F: Float>(
    samples_re: &[F],
    samples_im: &[F],
    modes_re: &mut [F],
    modes_im: &mut [F],
    total: u32,
    p: u32,
    n: u32,
    threads: u32,
) {
    let (p, n, total) = (p as usize, n as usize, total as usize);
    let k_count = 2 * p + 1;
    let mut i = ABSOLUTE_POS;
    while i < total {
        let ring = i / k_count;
        let k = i - ring * k_count;
        let s = (k + n - p) % n;
        modes_re[i] = samples_re[ring * n + s];
        modes_im[i] = samples_im[ring * n + s];
        i += threads as usize;
    }
}

/// out[i] = base[i mod base_len]: a base input repeated over a batch.
#[cube(launch_unchecked)]
pub fn tile_kernel<F: Float>(base: &[F], out: &mut [F], total: u32, base_len: u32, threads: u32) {
    let mut i = ABSOLUTE_POS;
    while i < total as usize {
        out[i] = base[i % base_len as usize];
        i += threads as usize;
    }
}

/// Reverses the lowest `log2_n` bits of `i` (cubek-fft 0.3.1, `fft_parallel::bit_reverse`).
#[cube]
fn bit_reverse(i: usize, #[comptime] log2_n: usize) -> usize {
    let mut j = 0usize;
    let mut x = i;
    #[unroll]
    for _ in 0..log2_n {
        j = (j << 1usize) | (x & 1usize);
        x >>= 1usize;
    }
    j
}

/// One cube per transform of `n` values (a power of two), `threads` units: cubek-fft 0.3.1's
/// `cfft_shared_kernel` and `fft_butterfly_parallel` (MIT OR Apache-2.0, tracel-ai/cubek)
/// restated on plain arrays, with one of two twiddle variants:
///
/// - `table` false: cos and sin per butterfly of sign · 2π j / m, with 2π read from
///   `consts[0]` in F (f64), otherwise cubek-fft's butterfly (which takes 2π from
///   `core::f32::consts::PI`);
/// - `table` true: cos and sin of 2π t / n read from a table of n / 2 values per plane,
///   t = j · n / m.
///
/// `inverse` selects e^{+i…}. Unscaled.
#[cube(launch_unchecked)]
#[allow(clippy::too_many_arguments)]
pub fn fft_shared_kernel<F: Float>(
    in_re: &[F],
    in_im: &[F],
    out_re: &mut [F],
    out_im: &mut [F],
    table_cos: &[F],
    table_sin: &[F],
    consts: &[F],
    count: u32,
    #[comptime] n: usize,
    #[comptime] log2_n: usize,
    #[comptime] threads: usize,
    #[comptime] inverse: bool,
    #[comptime] table: bool,
) {
    let window = CUBE_POS;
    if window >= count as usize {
        terminate!();
    }
    let base = window * n;
    let mut s_re = Shared::<[F]>::new_slice(n);
    let mut s_im = Shared::<[F]>::new_slice(n);

    let mut i = UNIT_POS as usize;
    while i < n {
        let j = bit_reverse(i, log2_n);
        s_re[j] = in_re[base + i];
        s_im[j] = in_im[base + i];
        i += threads;
    }
    sync_cube();

    let half = comptime![n / 2];
    let mut sign = F::new(-1.0f32);
    if comptime![inverse] {
        sign = F::new(1.0f32);
    }
    let two_pi = consts[0];
    let mut s = 0usize;
    while s < log2_n {
        let half_m = 1usize << s;
        let m = half_m << 1usize;
        let mut b = UNIT_POS as usize;
        while b < half {
            let group = b / half_m;
            let j = b - group * half_m;
            let i0 = group * m + j;
            let i1 = i0 + half_m;
            let (w_re, w_im) = if comptime![table] {
                let t = j * (n / m);
                (table_cos[t], sign * table_sin[t])
            } else {
                let theta = sign * two_pi * F::cast_from(j) / F::cast_from(m);
                (theta.cos(), theta.sin())
            };
            let ar = s_re[i0];
            let ai = s_im[i0];
            let br = s_re[i1];
            let bi = s_im[i1];
            let tr = w_re * br - w_im * bi;
            let ti = w_re * bi + w_im * br;
            s_re[i0] = ar + tr;
            s_im[i0] = ai + ti;
            s_re[i1] = ar - tr;
            s_im[i1] = ai - ti;
            b += threads;
        }
        sync_cube();
        s += 1usize;
    }

    let mut k = UNIT_POS as usize;
    while k < n {
        out_re[base + k] = s_re[k];
        out_im[base + k] = s_im[k];
        k += threads;
    }
    sync_cube();
}

/// Units per cube of the tiled GEMM in each direction.
pub const GEMM_UNITS: usize = 16;
/// Outputs per unit along the rows.
pub const GEMM_TM: usize = 4;
/// Outputs per unit along the columns.
pub const GEMM_TN: usize = 4;
/// Depth of one k tile.
pub const GEMM_BK: usize = 16;
/// Rows of C per cube.
pub const GEMM_BM: usize = GEMM_UNITS * GEMM_TM;
/// Columns of C per cube.
pub const GEMM_BN: usize = GEMM_UNITS * GEMM_TN;

/// C [m × nc] = A [m × k] · B [k × nc], all row-major: a cube of 16 × 16 units computes a
/// 64 × 64 block of C (row block `CUBE_POS_X`, column block `CUBE_POS_Y`), each unit 4 × 4
/// outputs in registers, tiles of 16 k staged in shared memory (`spikes/cubecl-gemm`'s
/// `smem` kernel, for rectangular shapes with run-time sizes). One accumulator per output,
/// k ascending.
#[cube(launch_unchecked)]
pub fn gemm_tiled_kernel<F: Float>(a: &[F], b: &[F], c: &mut [F], m: u32, k: u32, nc: u32) {
    let (m, k, nc) = (m as usize, k as usize, nc as usize);
    let tx = UNIT_POS_X as usize;
    let ty = UNIT_POS_Y as usize;
    let tid = ty * GEMM_UNITS + tx;
    let row0 = CUBE_POS_X as usize * GEMM_BM;
    let col0 = CUBE_POS_Y as usize * GEMM_BN;

    // a_s[kk * BM + r] = A[row0 + r, k0 + kk]; b_s[kk * BN + c] = B[k0 + kk, col0 + c].
    let mut a_s = Shared::<[F]>::new_slice(GEMM_BK * GEMM_BM);
    let mut b_s = Shared::<[F]>::new_slice(GEMM_BK * GEMM_BN);
    let mut acc = Array::<F>::new(GEMM_TM * GEMM_TN);
    #[unroll]
    for i in 0..GEMM_TM * GEMM_TN {
        acc[i] = F::new(0.0f32);
    }
    let mut a_reg = Array::<F>::new(GEMM_TM);
    let mut b_reg = Array::<F>::new(GEMM_TN);

    let tiles = k.div_ceil(GEMM_BK);
    for kt in 0..tiles {
        let k0 = kt * GEMM_BK;
        #[unroll]
        for l in 0..GEMM_TM {
            let idx = tid + l * GEMM_UNITS * GEMM_UNITS;
            let r = idx / GEMM_BK;
            let kk = idx % GEMM_BK;
            let (gi, gk) = (row0 + r, k0 + kk);
            let mut v = F::new(0.0f32);
            if gi < m && gk < k {
                v = a[gi * k + gk];
            }
            a_s[kk * GEMM_BM + r] = v;
        }
        #[unroll]
        for l in 0..GEMM_TN {
            let idx = tid + l * GEMM_UNITS * GEMM_UNITS;
            let kk = idx / GEMM_BN;
            let cc = idx % GEMM_BN;
            let (gk, gj) = (k0 + kk, col0 + cc);
            let mut v = F::new(0.0f32);
            if gk < k && gj < nc {
                v = b[gk * nc + gj];
            }
            b_s[kk * GEMM_BN + cc] = v;
        }
        sync_cube();
        #[unroll]
        for kk in 0..GEMM_BK {
            #[unroll]
            for i in 0..GEMM_TM {
                a_reg[i] = a_s[kk * GEMM_BM + ty + GEMM_UNITS * i];
            }
            #[unroll]
            for j in 0..GEMM_TN {
                b_reg[j] = b_s[kk * GEMM_BN + tx + GEMM_UNITS * j];
            }
            #[unroll]
            for i in 0..GEMM_TM {
                #[unroll]
                for j in 0..GEMM_TN {
                    acc[i * GEMM_TN + j] = fma(a_reg[i], b_reg[j], acc[i * GEMM_TN + j]);
                }
            }
        }
        sync_cube();
    }

    #[unroll]
    for i in 0..GEMM_TM {
        let gi = row0 + ty + GEMM_UNITS * i;
        #[unroll]
        for j in 0..GEMM_TN {
            let gj = col0 + tx + GEMM_UNITS * j;
            if gi < m && gj < nc {
                c[gi * nc + gj] = acc[i * GEMM_TN + j];
            }
        }
    }
}
