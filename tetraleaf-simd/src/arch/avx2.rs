//! x86_64 AVX2 + FMA (256-bit vectors: 8 × f32, 4 × f64): the vector layer, the
//! inverse square root and the entry points.
//!
//! The entry points are `#[target_feature(enable = "avx2,fma")]` functions, which the
//! dispatch calls only after [`Isa::Avx2`] was detected. The layer methods are
//! `#[inline(always)]` and cannot carry the features themselves, so each intrinsic call
//! is an `unsafe` block; they inline into the entry points, which have them.
//!
//! **Inverse square root** (signed off in Phase 3S T2, spikes/p2p-simd/SPIKE_REPORT.md,
//! "Recommendation", item 2, and "Inverse square root, AVX2"): the estimate `vrsqrtps`,
//! whose relative error |e₀| is at most 1.5 · 2⁻¹² (Intel Intrinsics Guide), and one
//! polynomial correction. With y the estimate and r = 1 − x y², the exact correction
//! is y (1 − r)^(−½) = y (1 + c₁ r + c₂ r² + …), cₖ = C(2k, k) / 4ᵏ; it is truncated
//! after r^M and evaluated as
//!
//! y² (mul), r = 1 − x · y² (fnma), p = c₁ + r (c₂ + r (… + r c_M)) (Horner, M − 1 fma),
//! y + (y r) · p (mul, fma).
//!
//! - f32, M = 2 (`est+P2`): 6 operations. The truncation error is about c₃ |r|³ ≤ 1.2e-10
//!   for |r| ≤ 2|e₀| + e₀²; the roundings add ½ u (y², propagated) and 1 u (the last
//!   fma), so the derived bound is 1.50 u₃₂.
//! - f64, M = 5 (`est+P5`): x is converted to f32 for the estimate and the estimate
//!   back to f64 (`vcvtpd2ps`, `vrsqrtps`, `vcvtps2pd`), 11 operations. The kernel
//!   domain 2⁻¹⁰⁸ ≤ x ≤ 2⁷ (CONVENTIONS §3.13) lies in the normal range of f32, so the
//!   conversion neither overflows nor flushes; it adds 2⁻²⁵ to |e₀|, and the conversion
//!   back is exact. The truncation error is about c₆ |r|⁶ ≤ 3.5e-20; y² is exact (y has
//!   24 significant bits), so the derived bound is 1.50 u₆₄.
//!
//! These bounds are derived, not measured: nothing could be run on x86_64 hardware
//! when they were chosen. The tests of `tests/rsqrt` measure them on the x86_64 leg of
//! the `run-tests-simd` CI job. At x = 0 the estimate is +∞ and r is NaN, which the
//! mask clears. `vrsqrtps` is not architecturally defined, so results may differ
//! between Intel and AMD CPUs in the last bits (design §5.5).

use std::arch::x86_64::{
    __m256, __m256d, _CMP_EQ_OQ, _mm_rsqrt_ps, _mm256_add_epi32, _mm256_add_epi64, _mm256_add_pd,
    _mm256_add_ps, _mm256_andnot_pd, _mm256_andnot_ps, _mm256_broadcast_sd, _mm256_broadcast_ss,
    _mm256_castpd_si256, _mm256_castps_si256, _mm256_castsi256_pd, _mm256_castsi256_ps,
    _mm256_cmp_pd, _mm256_cmp_ps, _mm256_cvtpd_ps, _mm256_cvtps_pd, _mm256_div_pd, _mm256_div_ps,
    _mm256_fmadd_pd, _mm256_fmadd_ps, _mm256_fnmadd_pd, _mm256_fnmadd_ps, _mm256_loadu_pd,
    _mm256_loadu_ps, _mm256_max_pd, _mm256_max_ps, _mm256_mul_pd, _mm256_mul_ps, _mm256_rsqrt_ps,
    _mm256_set1_pd, _mm256_set1_ps, _mm256_setr_pd, _mm256_setr_ps, _mm256_slli_epi32,
    _mm256_slli_epi64, _mm256_storeu_pd, _mm256_storeu_ps, _mm256_sub_pd, _mm256_sub_ps,
};

use super::Simd;
use crate::Isa;

/// The coefficients cₖ = C(2k, k) / 4ᵏ of (1 − r)^(−½) = Σₖ cₖ rᵏ, from c₁; all exact
/// in f32.
const C: [f64; 5] = [0.5, 0.375, 0.3125, 0.273_437_5, 0.246_093_75];

/// The token of AVX2 + FMA: a value exists only on a CPU with both, so the [`Simd`]
/// methods that take it are safe.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Avx2(());

impl Avx2 {
    /// The token, if this machine has AVX2 and FMA ([`Isa::Avx2`] is available).
    #[cfg(test)]
    pub(crate) fn try_new() -> Option<Self> {
        Isa::Avx2.is_available().then_some(Self(()))
    }

    /// The token, unchecked.
    ///
    /// # Safety
    ///
    /// The CPU must have AVX2 and FMA.
    #[inline(always)]
    unsafe fn new_unchecked() -> Self {
        Self(())
    }
}

impl Simd<f32> for Avx2 {
    type V = __m256;
    type Mask = __m256;
    const W: usize = 8;
    const ISA: Isa = Isa::Avx2;

    #[inline(always)]
    fn splat(self, x: f32) -> __m256 {
        // SAFETY: the token proves AVX2 and FMA.
        unsafe { _mm256_set1_ps(x) }
    }

    #[inline(always)]
    fn load(self, x: &[f32]) -> __m256 {
        assert!(x.len() >= 8, "`x` holds fewer than 8 values");
        // SAFETY: the token proves AVX2 and FMA, and `x` holds at least the 8 values
        // read (an unaligned load).
        unsafe { _mm256_loadu_ps(x.as_ptr()) }
    }

    #[inline(always)]
    fn store(self, v: __m256, out: &mut [f32]) {
        assert!(out.len() >= 8, "`out` holds fewer than 8 values");
        // SAFETY: the token proves AVX2 and FMA, and `out` holds at least the 8 values
        // written (an unaligned store).
        unsafe { _mm256_storeu_ps(out.as_mut_ptr(), v) }
    }

    #[inline(always)]
    fn add(self, a: __m256, b: __m256) -> __m256 {
        // SAFETY: the token proves AVX2 and FMA.
        unsafe { _mm256_add_ps(a, b) }
    }

    #[inline(always)]
    fn sub(self, a: __m256, b: __m256) -> __m256 {
        // SAFETY: the token proves AVX2 and FMA.
        unsafe { _mm256_sub_ps(a, b) }
    }

    #[inline(always)]
    fn div(self, a: __m256, b: __m256) -> __m256 {
        // SAFETY: the token proves AVX2 and FMA.
        unsafe { _mm256_div_ps(a, b) }
    }

    #[inline(always)]
    fn mul(self, a: __m256, b: __m256) -> __m256 {
        // SAFETY: the token proves AVX2 and FMA.
        unsafe { _mm256_mul_ps(a, b) }
    }

    #[inline(always)]
    fn fma(self, a: __m256, b: __m256, c: __m256) -> __m256 {
        // SAFETY: the token proves AVX2 and FMA.
        unsafe { _mm256_fmadd_ps(a, b, c) }
    }

    #[inline(always)]
    fn fnma(self, a: __m256, b: __m256, c: __m256) -> __m256 {
        // SAFETY: the token proves AVX2 and FMA.
        unsafe { _mm256_fnmadd_ps(a, b, c) }
    }

    #[inline(always)]
    fn eq(self, a: __m256, b: __m256) -> __m256 {
        // SAFETY: the token proves AVX2 and FMA.
        unsafe { _mm256_cmp_ps::<_CMP_EQ_OQ>(a, b) }
    }

    #[inline(always)]
    fn and_not(self, mask: __m256, v: __m256) -> __m256 {
        // SAFETY: the token proves AVX2 and FMA.
        unsafe { _mm256_andnot_ps(mask, v) }
    }

    #[inline(always)]
    fn rsqrt_estimate(self, x: __m256) -> __m256 {
        // SAFETY: the token proves AVX2 and FMA.
        unsafe { _mm256_rsqrt_ps(x) }
    }

    #[inline(always)]
    fn rsqrt(self, x: __m256) -> __m256 {
        // est+P2 (module documentation).
        // SAFETY: the token proves AVX2 and FMA.
        unsafe {
            let y = _mm256_rsqrt_ps(x);
            let r = _mm256_fnmadd_ps(x, _mm256_mul_ps(y, y), _mm256_set1_ps(1.0));
            let p = _mm256_fmadd_ps(_mm256_set1_ps(C[1] as f32), r, _mm256_set1_ps(C[0] as f32));
            _mm256_fmadd_ps(_mm256_mul_ps(y, r), p, y)
        }
    }

    #[inline(always)]
    fn load3(self, points: &[[f32; 3]]) -> [__m256; 3] {
        let p = &points[..8];
        // SAFETY: the token proves AVX2 and FMA.
        unsafe {
            [
                _mm256_setr_ps(
                    p[0][0], p[1][0], p[2][0], p[3][0], p[4][0], p[5][0], p[6][0], p[7][0],
                ),
                _mm256_setr_ps(
                    p[0][1], p[1][1], p[2][1], p[3][1], p[4][1], p[5][1], p[6][1], p[7][1],
                ),
                _mm256_setr_ps(
                    p[0][2], p[1][2], p[2][2], p[3][2], p[4][2], p[5][2], p[6][2], p[7][2],
                ),
            ]
        }
    }

    #[inline(always)]
    fn store3(self, v: [__m256; 3], points: &mut [[f32; 3]]) {
        let mut lanes = [[0.0; 8]; 3];
        for (lane, vk) in lanes.iter_mut().zip(v) {
            <Self as Simd<f32>>::store(self, vk, lane);
        }
        for (i, point) in points[..8].iter_mut().enumerate() {
            *point = [lanes[0][i], lanes[1][i], lanes[2][i]];
        }
    }

    #[inline(always)]
    fn broadcast(self, point: &[f32; 3], charge: f32) -> ([__m256; 3], __m256) {
        // SAFETY: the token proves AVX2 and FMA.
        let p = unsafe {
            [
                _mm256_broadcast_ss(&point[0]),
                _mm256_broadcast_ss(&point[1]),
                _mm256_broadcast_ss(&point[2]),
            ]
        };
        (p, Simd::splat(self, charge))
    }

    #[inline(always)]
    fn max(self, a: __m256, b: __m256) -> __m256 {
        // SAFETY: the token proves AVX2 and FMA
        unsafe { _mm256_max_ps(a, b) }
    }

    #[inline(always)]
    fn scale_pow2(self, x: __m256, k: __m256) -> __m256 {
        // SAFETY: the token proves AVX2 and FMA; the integer lanes are the bits of x and k, reinterpreted.
        unsafe {
            _mm256_castsi256_ps(_mm256_add_epi32(
                _mm256_castps_si256(x),
                _mm256_slli_epi32::<23>(_mm256_castps_si256(k)),
            ))
        }
    }
}

impl Simd<f64> for Avx2 {
    type V = __m256d;
    type Mask = __m256d;
    const W: usize = 4;
    const ISA: Isa = Isa::Avx2;

    #[inline(always)]
    fn splat(self, x: f64) -> __m256d {
        // SAFETY: the token proves AVX2 and FMA.
        unsafe { _mm256_set1_pd(x) }
    }

    #[inline(always)]
    fn load(self, x: &[f64]) -> __m256d {
        assert!(x.len() >= 4, "`x` holds fewer than 4 values");
        // SAFETY: the token proves AVX2 and FMA, and `x` holds at least the 4 values
        // read (an unaligned load).
        unsafe { _mm256_loadu_pd(x.as_ptr()) }
    }

    #[inline(always)]
    fn store(self, v: __m256d, out: &mut [f64]) {
        assert!(out.len() >= 4, "`out` holds fewer than 4 values");
        // SAFETY: the token proves AVX2 and FMA, and `out` holds at least the 4 values
        // written (an unaligned store).
        unsafe { _mm256_storeu_pd(out.as_mut_ptr(), v) }
    }

    #[inline(always)]
    fn add(self, a: __m256d, b: __m256d) -> __m256d {
        // SAFETY: the token proves AVX2 and FMA.
        unsafe { _mm256_add_pd(a, b) }
    }

    #[inline(always)]
    fn sub(self, a: __m256d, b: __m256d) -> __m256d {
        // SAFETY: the token proves AVX2 and FMA.
        unsafe { _mm256_sub_pd(a, b) }
    }

    #[inline(always)]
    fn div(self, a: __m256d, b: __m256d) -> __m256d {
        // SAFETY: the token proves AVX2 and FMA.
        unsafe { _mm256_div_pd(a, b) }
    }

    #[inline(always)]
    fn mul(self, a: __m256d, b: __m256d) -> __m256d {
        // SAFETY: the token proves AVX2 and FMA.
        unsafe { _mm256_mul_pd(a, b) }
    }

    #[inline(always)]
    fn fma(self, a: __m256d, b: __m256d, c: __m256d) -> __m256d {
        // SAFETY: the token proves AVX2 and FMA.
        unsafe { _mm256_fmadd_pd(a, b, c) }
    }

    #[inline(always)]
    fn fnma(self, a: __m256d, b: __m256d, c: __m256d) -> __m256d {
        // SAFETY: the token proves AVX2 and FMA.
        unsafe { _mm256_fnmadd_pd(a, b, c) }
    }

    #[inline(always)]
    fn eq(self, a: __m256d, b: __m256d) -> __m256d {
        // SAFETY: the token proves AVX2 and FMA.
        unsafe { _mm256_cmp_pd::<_CMP_EQ_OQ>(a, b) }
    }

    #[inline(always)]
    fn and_not(self, mask: __m256d, v: __m256d) -> __m256d {
        // SAFETY: the token proves AVX2 and FMA.
        unsafe { _mm256_andnot_pd(mask, v) }
    }

    #[inline(always)]
    fn rsqrt_estimate(self, x: __m256d) -> __m256d {
        // SAFETY: the token proves AVX2 and FMA. On the kernel domain the conversion
        // to f32 is normal (module documentation); elsewhere the result is
        // unspecified but defined.
        unsafe { _mm256_cvtps_pd(_mm_rsqrt_ps(_mm256_cvtpd_ps(x))) }
    }

    #[inline(always)]
    fn rsqrt(self, x: __m256d) -> __m256d {
        // est+P5 (module documentation).
        // SAFETY: the token proves AVX2 and FMA. On the kernel domain the conversion
        // to f32 is normal (module documentation).
        unsafe {
            let y = _mm256_cvtps_pd(_mm_rsqrt_ps(_mm256_cvtpd_ps(x)));
            let r = _mm256_fnmadd_pd(x, _mm256_mul_pd(y, y), _mm256_set1_pd(1.0));
            let mut p = _mm256_set1_pd(C[4]);
            p = _mm256_fmadd_pd(p, r, _mm256_set1_pd(C[3]));
            p = _mm256_fmadd_pd(p, r, _mm256_set1_pd(C[2]));
            p = _mm256_fmadd_pd(p, r, _mm256_set1_pd(C[1]));
            p = _mm256_fmadd_pd(p, r, _mm256_set1_pd(C[0]));
            _mm256_fmadd_pd(_mm256_mul_pd(y, r), p, y)
        }
    }

    #[inline(always)]
    fn load3(self, points: &[[f64; 3]]) -> [__m256d; 3] {
        let p = &points[..4];
        // SAFETY: the token proves AVX2 and FMA.
        unsafe {
            [
                _mm256_setr_pd(p[0][0], p[1][0], p[2][0], p[3][0]),
                _mm256_setr_pd(p[0][1], p[1][1], p[2][1], p[3][1]),
                _mm256_setr_pd(p[0][2], p[1][2], p[2][2], p[3][2]),
            ]
        }
    }

    #[inline(always)]
    fn store3(self, v: [__m256d; 3], points: &mut [[f64; 3]]) {
        let mut lanes = [[0.0; 4]; 3];
        for (lane, vk) in lanes.iter_mut().zip(v) {
            <Self as Simd<f64>>::store(self, vk, lane);
        }
        for (i, point) in points[..4].iter_mut().enumerate() {
            *point = [lanes[0][i], lanes[1][i], lanes[2][i]];
        }
    }

    #[inline(always)]
    fn broadcast(self, point: &[f64; 3], charge: f64) -> ([__m256d; 3], __m256d) {
        // SAFETY: the token proves AVX2 and FMA.
        let p = unsafe {
            [
                _mm256_broadcast_sd(&point[0]),
                _mm256_broadcast_sd(&point[1]),
                _mm256_broadcast_sd(&point[2]),
            ]
        };
        (p, Simd::splat(self, charge))
    }

    #[inline(always)]
    fn max(self, a: __m256d, b: __m256d) -> __m256d {
        // SAFETY: the token proves AVX2 and FMA
        unsafe { _mm256_max_pd(a, b) }
    }

    #[inline(always)]
    fn scale_pow2(self, x: __m256d, k: __m256d) -> __m256d {
        // SAFETY: the token proves AVX2 and FMA; the integer lanes are the bits of x and k, reinterpreted.
        unsafe {
            _mm256_castsi256_pd(_mm256_add_epi64(
                _mm256_castpd_si256(x),
                _mm256_slli_epi64::<52>(_mm256_castpd_si256(k)),
            ))
        }
    }
}

/// The complex lanes of AVX2 (Helmholtz CH4.2d; `arch::diagonal`): four complex values per f32
/// vector, two per f64 vector; `addsub` subtracts on the real lanes and adds on the imaginary.
impl super::diagonal::ComplexSimd<f32> for Avx2 {
    #[inline(always)]
    fn complex_mul_add(self, g: __m256, w: __m256, f: __m256) -> __m256 {
        use std::arch::x86_64::{
            _mm256_addsub_ps, _mm256_movehdup_ps, _mm256_moveldup_ps, _mm256_permute_ps,
        };
        // SAFETY: the token proves AVX2 and FMA (AVX implied).
        let (wr, wi, fs) = unsafe {
            (
                _mm256_moveldup_ps(w),
                _mm256_movehdup_ps(w),
                _mm256_permute_ps::<0b1011_0001>(f),
            )
        };
        let (t1, t2) = (
            Simd::<f32>::mul(self, wr, f),
            Simd::<f32>::mul(self, wi, fs),
        );
        // SAFETY: as above.
        Simd::<f32>::add(self, g, unsafe { _mm256_addsub_ps(t1, t2) })
    }

    #[inline(always)]
    fn reverse_complex(self, v: __m256) -> __m256 {
        use std::arch::x86_64::{_mm256_permutevar8x32_ps, _mm256_setr_epi32};
        // SAFETY: the token proves AVX2.
        unsafe { _mm256_permutevar8x32_ps(v, _mm256_setr_epi32(6, 7, 4, 5, 2, 3, 0, 1)) }
    }
}

impl super::diagonal::ComplexSimd<f64> for Avx2 {
    #[inline(always)]
    fn complex_mul_add(self, g: __m256d, w: __m256d, f: __m256d) -> __m256d {
        use std::arch::x86_64::{_mm256_addsub_pd, _mm256_movedup_pd, _mm256_permute_pd};
        // SAFETY: the token proves AVX2 and FMA (AVX implied).
        let (wr, wi, fs) = unsafe {
            (
                _mm256_movedup_pd(w),
                _mm256_permute_pd::<0b1111>(w),
                _mm256_permute_pd::<0b0101>(f),
            )
        };
        let (t1, t2) = (
            Simd::<f64>::mul(self, wr, f),
            Simd::<f64>::mul(self, wi, fs),
        );
        // SAFETY: as above.
        Simd::<f64>::add(self, g, unsafe { _mm256_addsub_pd(t1, t2) })
    }

    #[inline(always)]
    fn reverse_complex(self, v: __m256d) -> __m256d {
        use std::arch::x86_64::_mm256_permute2f128_pd;
        // SAFETY: the token proves AVX2 (AVX implied).
        unsafe { _mm256_permute2f128_pd::<1>(v, v) }
    }
}

/// Target vectors per P2P block in f32 (signed off in Phase 3S T2,
/// spikes/p2p-simd/SPIKE_REPORT.md, "Recommendation", item 3).
pub(crate) const K_F32: usize = 1;
/// Target vectors per P2P block in f64 (as [`K_F32`]).
pub(crate) const K_F64: usize = 1;
/// Target vectors per block of the dipole P2P (`arch::p2p::p2p_dipoles_body`; Phase 6 T8),
/// both precisions, potential only and with gradients: a block of K target vectors holds
/// 7 K vectors (targets, potentials, gradients) in registers besides the source's six
/// broadcasts and the temporaries, so 1 (the charge kernel's K at most).
pub(crate) const DIPOLE_K: usize = 1;
/// Target vectors per block of the Yukawa P2P (`arch::p2p::p2p_skeleton` with
/// `arch::p2p::Yukawa`; Helmholtz CH2.4b), both precisions, potential only and with
/// gradients: the exponential's constants (19 in f64) alone exceed AVX2's 16 registers, so
/// the block holds one target vector and the constants are memory operands (by the register
/// count; not timed against K = 2).
pub(crate) const YUKAWA_K: usize = 1;
/// Target vectors per block of the Helmholtz P2P (`arch::p2p::p2p_skeleton` with
/// `arch::p2p::Helmholtz`; Helmholtz CH3.4b), both precisions, every charge kind and damping,
/// potential only and with gradients: one, as `YUKAWA_K` (the sine and cosine's and the
/// exponential's constants take most of the registers), not timed against two on AVX2's 16
/// registers.
pub(crate) const HELMHOLTZ_K: usize = 1;
/// Vectors per group of the Helmholtz P2P of several charge vectors
/// (`arch::p2p::p2p_shared_many` with `arch::p2p::Helmholtz`; Helmholtz CH9.2b), potential only:
/// the pair's shared values (ρ, θ, sin θ, cos θ, E) once per source and target vector for the
/// group, two accumulators per vector. Measured by `p2p_blocks` on Kathleen (AVX2, AVX-512) and
/// locust (NEON) at 64 and 1,728 sources, groups (4, 2), (8, 4) and (8, 8) without and with
/// gradients, one launch each: 8 the fastest on every ISA, precision and kind but where only the
/// gradients' setting differed (8,4 against 8,8 without gradients, the same code)
/// (tetraleaf-validate/results/helmholtz-ch9-2.md §2).
pub(crate) const HELMHOLTZ_VG: usize = 8;
/// Vectors per group of the Helmholtz P2P of several charge vectors with gradients: eight
/// accumulators per vector, so a group spills, and still 1.46–2.56× faster per pair than groups
/// of 2 (as [`HELMHOLTZ_VG`]; differences far above code placement's ±5–13 %).
pub(crate) const HELMHOLTZ_VG_GRADIENT: usize = 8;
/// Vectors per group of the Yukawa P2P of several charge columns (`arch::p2p::p2p_shared_many`
/// with `arch::p2p::Yukawa`; Helmholtz CH9.2b), potential only: ρ and e once per source and
/// target vector for the group (as [`HELMHOLTZ_VG`]).
pub(crate) const YUKAWA_VG: usize = 8;
/// Vectors per group of the Yukawa P2P of several charge columns with gradients (as
/// [`HELMHOLTZ_VG_GRADIENT`]).
pub(crate) const YUKAWA_VG_GRADIENT: usize = 8;
/// Target vectors per block of the P2P of several charge vectors (`arch::p2p::p2p_many_body`;
/// Phase 6 T5), potential only: measured on one core of Kathleen's Xeon Gold 6248 (64
/// sources and targets, m = 8 and 32, Kathleen job 604422), 1 target vector with groups of
/// 8 vectors ran 3.9× (f32) and 4.4× (f64) faster per vector than m calls of the
/// single-vector kernel, against 3.4× and 4.5× with 2 and 8 (but slower in absolute time),
/// 2.8× and 2.9× with 1 and 4, and 1.8× and 1.6× with 1 and 2.
pub(crate) const MANY_K: usize = 1;
/// Vectors per group of the P2P of several charge vectors, potential only (as [`MANY_K`]).
pub(crate) const MANY_VG: usize = 8;
/// Target vectors per block with gradients: 1 target vector with groups of 4 vectors
/// measured 1.5× (f32) and 1.9× (f64) faster per vector, against 1.4× with groups of 2
/// and 1.0× with 1 (16 accumulators per group in 16 vector registers spill, but less than
/// the shared work saves).
pub(crate) const MANY_K_GRADIENT: usize = 1;
/// Vectors per group with gradients (as [`MANY_K_GRADIENT`]).
pub(crate) const MANY_VG_GRADIENT: usize = 4;
/// Row vectors per block of the column-accumulation kernel in f32 (`arch::matrix`):
/// 16 vector registers: 8 accumulators of 2 × 4 (f32: 16 rows; f64: 8 rows), 2 of A and
/// the broadcast.
pub(crate) const MATRIX_ROWS_F32: usize = 2;
/// Row vectors per block of the column-accumulation kernel in f64 (as
/// [`MATRIX_ROWS_F32`]).
pub(crate) const MATRIX_ROWS_F64: usize = 2;
/// Register blocks of the plane waves' `waves` (`arch::waves::waves_body`): two register blocks: AVX2's 16 registers hold two blocks' accumulators (Phase 6 T13; four elsewhere).
pub(crate) const WAVES_BLOCK: usize = 2;

/// Rows of C per tile of the diagonal form's product (`arch::diagonal::product_body`; Helmholtz
/// CH4.2d): 16 vector registers: 4 accumulators, 2 rows of X and the broadcast. Chosen by the register count, not measured.
pub(crate) const DIAGONAL_ROWS: usize = 2;
/// Vectors of columns per tile of the diagonal form's product (as [`DIAGONAL_ROWS`]).
pub(crate) const DIAGONAL_VECTORS: usize = 2;

// Every entry point of this ISA (Helmholtz CHA.12; `arch::entries`).
super::entries::isa_entries!("avx2,fma", Avx2, "AVX2 + FMA");
