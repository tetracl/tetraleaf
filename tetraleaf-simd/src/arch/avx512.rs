//! x86_64 AVX-512F (512-bit vectors: 16 × f32, 8 × f64; Phase 6 T6): the vector layer,
//! the inverse square root and the entry points (docs/design/optimisation.md §5.2,
//! docs/design/simd-p2p.md §4.7).
//!
//! The entry points are `#[target_feature(enable = "avx512f")]` functions, which the
//! dispatch calls only after [`Isa::Avx512`] was detected (AVX-512F, AVX2 and FMA; the
//! compiler treats `avx512f` as implying the other two). The layer methods are
//! `#[inline(always)]` and cannot carry the feature themselves, so each intrinsic call
//! is an `unsafe` block; they inline into the entry points, which have it. Every
//! instruction used is AVX-512F: the 512-bit arithmetic and fma, `vrsqrt14ps`/`pd`,
//! compares into a mask register and zero-masked moves.
//!
//! **Masks.** [`Simd::Mask`] is a mask register, `__mmask16` (f32) or `__mmask8` (f64):
//! `eq` compares into it and `and_not(m, v)` is the zero-masked move of v under the
//! complement of m, which clears the lanes of the r² = 0 rule whatever they hold (NaN
//! and ±∞ included). Tails run on the padded stack copies of `arch::p2p` and
//! `arch::rsqrt_body`, as on every ISA (optimisation.md §5.2): the same per-lane
//! instruction sequence, so target-position invariance holds as it does elsewhere.
//!
//! **Inverse square root** (simd-p2p.md §4.3, §4.7): the estimate `vrsqrt14ps`/`pd`,
//! whose relative error |e₀| is below 2⁻¹⁴ (Intel Intrinsics Guide; Intel's SDM gives a
//! bit-exact reference, so it does not vary between implementations), then Newton steps
//! with h = x/2 (exact):
//!
//! y ← y + y (½ − h y²)   (mul y², fnma, fma),
//!
//! one in f32 and two in f64, with h formed once: 5 operations in f32 and 8 in f64,
//! against 6 and 11 on AVX2, and no detour through f32 for f64. A step squares the
//! relative error and multiplies it by about 3/2.
//!
//! - f32, one step: |e₁| ≤ 1.5 · 2⁻²⁸ = 0.09 u₃₂ before rounding; the rounding of y²
//!   (½ u, through h y² ≈ ½) and the last fma (1 u) give a derived bound of 1.6 u₃₂.
//! - f64, two steps: |e₁| ≤ 1.5 · 2⁻²⁸, |e₂| ≤ 1.5 e₁² = 0.42 u₆₄ before rounding; with
//!   the roundings of the second step, a derived bound of 1.9 u₆₄.
//!
//! The kernel domain 2⁻¹⁰⁸ ≤ x ≤ 2⁷ (CONVENTIONS §3.13) is normal in both precisions, so
//! the estimate neither flushes nor overflows. At x = 0 the estimate is +∞ and the step
//! gives NaN (0 · ∞), which the mask clears. The tests of `tests/rsqrt` measure the bounds
//! on hardware with AVX-512F (Kathleen's Cascade Lake; opportunistically CI).

use std::arch::x86_64::{
    __m512, __m512d, __mmask8, __mmask16, _CMP_EQ_OQ, _mm512_add_epi32, _mm512_add_epi64,
    _mm512_add_pd, _mm512_add_ps, _mm512_castpd_si512, _mm512_castps_si512, _mm512_castsi512_pd,
    _mm512_castsi512_ps, _mm512_cmp_pd_mask, _mm512_cmp_ps_mask, _mm512_div_pd, _mm512_div_ps,
    _mm512_fmadd_pd, _mm512_fmadd_ps, _mm512_fnmadd_pd, _mm512_fnmadd_ps, _mm512_loadu_pd,
    _mm512_loadu_ps, _mm512_maskz_mov_pd, _mm512_maskz_mov_ps, _mm512_max_pd, _mm512_max_ps,
    _mm512_mul_pd, _mm512_mul_ps, _mm512_rsqrt14_pd, _mm512_rsqrt14_ps, _mm512_set1_pd,
    _mm512_set1_ps, _mm512_slli_epi32, _mm512_slli_epi64, _mm512_storeu_pd, _mm512_storeu_ps,
    _mm512_sub_pd, _mm512_sub_ps,
};

use super::Simd;
use crate::Isa;

/// The token of AVX-512F (with AVX2 and FMA): a value exists only on a CPU with them, so
/// the [`Simd`] methods that take it are safe.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Avx512(());

impl Avx512 {
    /// The token, if this machine has AVX-512F, AVX2 and FMA ([`Isa::Avx512`] is
    /// available).
    #[cfg(test)]
    pub(crate) fn try_new() -> Option<Self> {
        Isa::Avx512.is_available().then_some(Self(()))
    }

    /// The token, unchecked.
    ///
    /// # Safety
    ///
    /// The CPU must have AVX-512F, AVX2 and FMA.
    #[inline(always)]
    unsafe fn new_unchecked() -> Self {
        Self(())
    }
}

impl Simd<f32> for Avx512 {
    type V = __m512;
    type Mask = __mmask16;
    const W: usize = 16;
    const ISA: Isa = Isa::Avx512;

    #[inline(always)]
    fn splat(self, x: f32) -> __m512 {
        // SAFETY: the token proves AVX-512F.
        unsafe { _mm512_set1_ps(x) }
    }

    #[inline(always)]
    fn load(self, x: &[f32]) -> __m512 {
        assert!(x.len() >= 16, "`x` holds fewer than 16 values");
        // SAFETY: the token proves AVX-512F, and `x` holds at least the 16 values read
        // (an unaligned load).
        unsafe { _mm512_loadu_ps(x.as_ptr()) }
    }

    #[inline(always)]
    fn store(self, v: __m512, out: &mut [f32]) {
        assert!(out.len() >= 16, "`out` holds fewer than 16 values");
        // SAFETY: the token proves AVX-512F, and `out` holds at least the 16 values
        // written (an unaligned store).
        unsafe { _mm512_storeu_ps(out.as_mut_ptr(), v) }
    }

    #[inline(always)]
    fn add(self, a: __m512, b: __m512) -> __m512 {
        // SAFETY: the token proves AVX-512F.
        unsafe { _mm512_add_ps(a, b) }
    }

    #[inline(always)]
    fn sub(self, a: __m512, b: __m512) -> __m512 {
        // SAFETY: the token proves AVX-512F.
        unsafe { _mm512_sub_ps(a, b) }
    }

    #[inline(always)]
    fn div(self, a: __m512, b: __m512) -> __m512 {
        // SAFETY: the token proves AVX-512F.
        unsafe { _mm512_div_ps(a, b) }
    }

    #[inline(always)]
    fn mul(self, a: __m512, b: __m512) -> __m512 {
        // SAFETY: the token proves AVX-512F.
        unsafe { _mm512_mul_ps(a, b) }
    }

    #[inline(always)]
    fn fma(self, a: __m512, b: __m512, c: __m512) -> __m512 {
        // SAFETY: the token proves AVX-512F.
        unsafe { _mm512_fmadd_ps(a, b, c) }
    }

    #[inline(always)]
    fn fnma(self, a: __m512, b: __m512, c: __m512) -> __m512 {
        // SAFETY: the token proves AVX-512F.
        unsafe { _mm512_fnmadd_ps(a, b, c) }
    }

    #[inline(always)]
    fn eq(self, a: __m512, b: __m512) -> __mmask16 {
        // SAFETY: the token proves AVX-512F.
        unsafe { _mm512_cmp_ps_mask::<_CMP_EQ_OQ>(a, b) }
    }

    #[inline(always)]
    fn and_not(self, mask: __mmask16, v: __m512) -> __m512 {
        // SAFETY: the token proves AVX-512F.
        unsafe { _mm512_maskz_mov_ps(!mask, v) }
    }

    #[inline(always)]
    fn rsqrt_estimate(self, x: __m512) -> __m512 {
        // SAFETY: the token proves AVX-512F.
        unsafe { _mm512_rsqrt14_ps(x) }
    }

    #[inline(always)]
    fn rsqrt(self, x: __m512) -> __m512 {
        // The estimate and one Newton step (module documentation).
        // SAFETY: the token proves AVX-512F.
        unsafe {
            let half = _mm512_set1_ps(0.5);
            let h = _mm512_mul_ps(x, half);
            let y = _mm512_rsqrt14_ps(x);
            let r = _mm512_fnmadd_ps(h, _mm512_mul_ps(y, y), half);
            _mm512_fmadd_ps(y, r, y)
        }
    }

    #[inline(always)]
    fn load3(self, points: &[[f32; 3]]) -> [__m512; 3] {
        let mut lanes = [[0.0; 16]; 3];
        for (i, point) in points[..16].iter().enumerate() {
            for (lane, &value) in lanes.iter_mut().zip(point) {
                lane[i] = value;
            }
        }
        // Three loads, not `lanes.map`: a closure inherits no target feature (Helmholtz CHA.24).
        let [x, y, z] = lanes;
        [
            <Self as Simd<f32>>::load(self, &x),
            <Self as Simd<f32>>::load(self, &y),
            <Self as Simd<f32>>::load(self, &z),
        ]
    }

    #[inline(always)]
    fn store3(self, v: [__m512; 3], points: &mut [[f32; 3]]) {
        let mut lanes = [[0.0; 16]; 3];
        for (lane, vk) in lanes.iter_mut().zip(v) {
            <Self as Simd<f32>>::store(self, vk, lane);
        }
        for (i, point) in points[..16].iter_mut().enumerate() {
            *point = [lanes[0][i], lanes[1][i], lanes[2][i]];
        }
    }

    #[inline(always)]
    fn broadcast(self, point: &[f32; 3], charge: f32) -> ([__m512; 3], __m512) {
        (
            point.map(|c| Simd::splat(self, c)),
            Simd::splat(self, charge),
        )
    }

    #[inline(always)]
    fn max(self, a: __m512, b: __m512) -> __m512 {
        // SAFETY: the token proves AVX-512F
        unsafe { _mm512_max_ps(a, b) }
    }

    #[inline(always)]
    fn scale_pow2(self, x: __m512, k: __m512) -> __m512 {
        // SAFETY: the token proves AVX-512F; the integer lanes are the bits of x and k, reinterpreted.
        unsafe {
            _mm512_castsi512_ps(_mm512_add_epi32(
                _mm512_castps_si512(x),
                _mm512_slli_epi32::<23>(_mm512_castps_si512(k)),
            ))
        }
    }
}

impl Simd<f64> for Avx512 {
    type V = __m512d;
    type Mask = __mmask8;
    const W: usize = 8;
    const ISA: Isa = Isa::Avx512;

    #[inline(always)]
    fn splat(self, x: f64) -> __m512d {
        // SAFETY: the token proves AVX-512F.
        unsafe { _mm512_set1_pd(x) }
    }

    #[inline(always)]
    fn load(self, x: &[f64]) -> __m512d {
        assert!(x.len() >= 8, "`x` holds fewer than 8 values");
        // SAFETY: the token proves AVX-512F, and `x` holds at least the 8 values read (an
        // unaligned load).
        unsafe { _mm512_loadu_pd(x.as_ptr()) }
    }

    #[inline(always)]
    fn store(self, v: __m512d, out: &mut [f64]) {
        assert!(out.len() >= 8, "`out` holds fewer than 8 values");
        // SAFETY: the token proves AVX-512F, and `out` holds at least the 8 values
        // written (an unaligned store).
        unsafe { _mm512_storeu_pd(out.as_mut_ptr(), v) }
    }

    #[inline(always)]
    fn add(self, a: __m512d, b: __m512d) -> __m512d {
        // SAFETY: the token proves AVX-512F.
        unsafe { _mm512_add_pd(a, b) }
    }

    #[inline(always)]
    fn sub(self, a: __m512d, b: __m512d) -> __m512d {
        // SAFETY: the token proves AVX-512F.
        unsafe { _mm512_sub_pd(a, b) }
    }

    #[inline(always)]
    fn div(self, a: __m512d, b: __m512d) -> __m512d {
        // SAFETY: the token proves AVX-512F.
        unsafe { _mm512_div_pd(a, b) }
    }

    #[inline(always)]
    fn mul(self, a: __m512d, b: __m512d) -> __m512d {
        // SAFETY: the token proves AVX-512F.
        unsafe { _mm512_mul_pd(a, b) }
    }

    #[inline(always)]
    fn fma(self, a: __m512d, b: __m512d, c: __m512d) -> __m512d {
        // SAFETY: the token proves AVX-512F.
        unsafe { _mm512_fmadd_pd(a, b, c) }
    }

    #[inline(always)]
    fn fnma(self, a: __m512d, b: __m512d, c: __m512d) -> __m512d {
        // SAFETY: the token proves AVX-512F.
        unsafe { _mm512_fnmadd_pd(a, b, c) }
    }

    #[inline(always)]
    fn eq(self, a: __m512d, b: __m512d) -> __mmask8 {
        // SAFETY: the token proves AVX-512F.
        unsafe { _mm512_cmp_pd_mask::<_CMP_EQ_OQ>(a, b) }
    }

    #[inline(always)]
    fn and_not(self, mask: __mmask8, v: __m512d) -> __m512d {
        // SAFETY: the token proves AVX-512F.
        unsafe { _mm512_maskz_mov_pd(!mask, v) }
    }

    #[inline(always)]
    fn rsqrt_estimate(self, x: __m512d) -> __m512d {
        // SAFETY: the token proves AVX-512F.
        unsafe { _mm512_rsqrt14_pd(x) }
    }

    #[inline(always)]
    fn rsqrt(self, x: __m512d) -> __m512d {
        // The estimate and two Newton steps (module documentation).
        // SAFETY: the token proves AVX-512F.
        unsafe {
            let half = _mm512_set1_pd(0.5);
            let h = _mm512_mul_pd(x, half);
            let mut y = _mm512_rsqrt14_pd(x);
            let r = _mm512_fnmadd_pd(h, _mm512_mul_pd(y, y), half);
            y = _mm512_fmadd_pd(y, r, y);
            let r = _mm512_fnmadd_pd(h, _mm512_mul_pd(y, y), half);
            _mm512_fmadd_pd(y, r, y)
        }
    }

    #[inline(always)]
    fn load3(self, points: &[[f64; 3]]) -> [__m512d; 3] {
        let mut lanes = [[0.0; 8]; 3];
        for (i, point) in points[..8].iter().enumerate() {
            for (lane, &value) in lanes.iter_mut().zip(point) {
                lane[i] = value;
            }
        }
        // Three loads, not `lanes.map`: a closure inherits no target feature (Helmholtz CHA.24).
        let [x, y, z] = lanes;
        [
            <Self as Simd<f64>>::load(self, &x),
            <Self as Simd<f64>>::load(self, &y),
            <Self as Simd<f64>>::load(self, &z),
        ]
    }

    #[inline(always)]
    fn store3(self, v: [__m512d; 3], points: &mut [[f64; 3]]) {
        let mut lanes = [[0.0; 8]; 3];
        for (lane, vk) in lanes.iter_mut().zip(v) {
            <Self as Simd<f64>>::store(self, vk, lane);
        }
        for (i, point) in points[..8].iter_mut().enumerate() {
            *point = [lanes[0][i], lanes[1][i], lanes[2][i]];
        }
    }

    #[inline(always)]
    fn broadcast(self, point: &[f64; 3], charge: f64) -> ([__m512d; 3], __m512d) {
        (
            point.map(|c| Simd::splat(self, c)),
            Simd::splat(self, charge),
        )
    }

    #[inline(always)]
    fn max(self, a: __m512d, b: __m512d) -> __m512d {
        // SAFETY: the token proves AVX-512F
        unsafe { _mm512_max_pd(a, b) }
    }

    #[inline(always)]
    fn scale_pow2(self, x: __m512d, k: __m512d) -> __m512d {
        // SAFETY: the token proves AVX-512F; the integer lanes are the bits of x and k, reinterpreted.
        unsafe {
            _mm512_castsi512_pd(_mm512_add_epi64(
                _mm512_castpd_si512(x),
                _mm512_slli_epi64::<52>(_mm512_castpd_si512(k)),
            ))
        }
    }
}

/// The complex lanes of AVX-512F (Helmholtz CH4.2d; `arch::diagonal`): eight complex values per
/// f32 vector, four per f64 vector; the masked subtraction takes the real lanes' difference and
/// the imaginary lanes' sum.
impl super::diagonal::ComplexSimd<f32> for Avx512 {
    #[inline(always)]
    fn complex_mul_add(self, g: __m512, w: __m512, f: __m512) -> __m512 {
        use std::arch::x86_64::{
            _mm512_add_ps, _mm512_mask_sub_ps, _mm512_movehdup_ps, _mm512_moveldup_ps,
            _mm512_permute_ps,
        };
        // SAFETY: the token proves AVX-512F.
        unsafe {
            let (wr, wi, fs) = (
                _mm512_moveldup_ps(w),
                _mm512_movehdup_ps(w),
                _mm512_permute_ps::<0b1011_0001>(f),
            );
            let (t1, t2) = (
                Simd::<f32>::mul(self, wr, f),
                Simd::<f32>::mul(self, wi, fs),
            );
            Simd::<f32>::add(
                self,
                g,
                _mm512_mask_sub_ps(_mm512_add_ps(t1, t2), 0x5555, t1, t2),
            )
        }
    }

    #[inline(always)]
    fn reverse_complex(self, v: __m512) -> __m512 {
        use std::arch::x86_64::{_mm512_permutexvar_ps, _mm512_set_epi32};
        // SAFETY: the token proves AVX-512F.
        unsafe {
            _mm512_permutexvar_ps(
                _mm512_set_epi32(1, 0, 3, 2, 5, 4, 7, 6, 9, 8, 11, 10, 13, 12, 15, 14),
                v,
            )
        }
    }
}

impl super::diagonal::ComplexSimd<f64> for Avx512 {
    #[inline(always)]
    fn complex_mul_add(self, g: __m512d, w: __m512d, f: __m512d) -> __m512d {
        use std::arch::x86_64::{
            _mm512_add_pd, _mm512_mask_sub_pd, _mm512_movedup_pd, _mm512_permute_pd,
        };
        // SAFETY: the token proves AVX-512F.
        unsafe {
            let (wr, wi, fs) = (
                _mm512_movedup_pd(w),
                _mm512_permute_pd::<0xFF>(w),
                _mm512_permute_pd::<0x55>(f),
            );
            let (t1, t2) = (
                Simd::<f64>::mul(self, wr, f),
                Simd::<f64>::mul(self, wi, fs),
            );
            Simd::<f64>::add(
                self,
                g,
                _mm512_mask_sub_pd(_mm512_add_pd(t1, t2), 0x55, t1, t2),
            )
        }
    }

    #[inline(always)]
    fn reverse_complex(self, v: __m512d) -> __m512d {
        use std::arch::x86_64::{_mm512_permutexvar_pd, _mm512_set_epi64};
        // SAFETY: the token proves AVX-512F.
        unsafe { _mm512_permutexvar_pd(_mm512_set_epi64(1, 0, 3, 2, 5, 4, 7, 6), v) }
    }
}

/// Target vectors per P2P block in f32 (optimisation.md §5.2): 32 vector registers hold
/// two vectors' 2 × 7 accumulators and coordinates with room for the inverse square
/// root's chains. Measured on one core of Kathleen's Xeon Gold 6248 (`p2p_kernels --quick`,
/// the geometric means of the gathered W1 cells, Kathleen job 604543): K = 2 against
/// K = 1 and 4 within 5 %, best or tied in both precisions and outputs (f64 φ, ∇φ 1.62
/// Gpairs/s against 1.56 at K = 1; tetraleaf-validate/results/phase6-avx512.md).
pub(crate) const K_F32: usize = 2;
/// Target vectors per P2P block in f64 (as [`K_F32`]).
pub(crate) const K_F64: usize = 2;
/// Target vectors per block of the dipole P2P (`arch::p2p::p2p_dipoles_body`; Phase 6 T8),
/// both precisions, potential only and with gradients: a block of K target vectors holds
/// 7 K vectors (targets, potentials, gradients) in registers besides the source's six
/// broadcasts and the temporaries, so 2 (the charge kernel's K at most).
pub(crate) const DIPOLE_K: usize = 2;
/// Target vectors per block of the Yukawa P2P (`arch::p2p::p2p_skeleton` with
/// `arch::p2p::Yukawa`; Helmholtz CH2.4b), both precisions, potential only and with
/// gradients: as NEON's, with the same 32 registers (K = 2 timed against it on Kathleen,
/// report `tetraleaf-validate/results/helmholtz-ch2-4b.md`).
pub(crate) const YUKAWA_K: usize = 1;
/// Target vectors per block of the Helmholtz P2P (`arch::p2p::p2p_skeleton` with
/// `arch::p2p::Helmholtz`; Helmholtz CH3.4b), both precisions, every charge kind and damping,
/// potential only and with gradients: one, as `YUKAWA_K` (the sine and cosine's and the
/// exponential's constants take most of the registers), measured on Kathleen against two
/// (Helmholtz CH3.4b, `spikes/p2p-simd`'s `helmholtz`; the report
/// `tetraleaf-validate/results/helmholtz-ch3-4b.md` §5.3): two give 0.97–1.00 of one's pairs per
/// second (geometric means).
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
/// Phase 6 T5), potential only: AVX2's choice, 1 target vector with groups of 8 vectors.
pub(crate) const MANY_K: usize = 1;
/// Vectors per group of the P2P of several charge vectors, potential only (as [`MANY_K`]).
pub(crate) const MANY_VG: usize = 8;
/// Target vectors per block with gradients: 1 target vector with groups of 4 vectors, as
/// on AVX2; 16 accumulators fit AVX-512's 32 registers without spilling.
pub(crate) const MANY_K_GRADIENT: usize = 1;
/// Vectors per group with gradients (as [`MANY_K_GRADIENT`]).
pub(crate) const MANY_VG_GRADIENT: usize = 4;
/// Row vectors per block of the column-accumulation kernel in f32 (`arch::matrix`): 32
/// vector registers hold 4 × 4 accumulators (f32: 64 rows; f64: 32 rows), 4 of A and the
/// broadcast. Measured inside the FMM on one core of Kathleen (the N = 10⁶ cube,
/// `Batched`, Kathleen job 604543): R = 4 against 2 took the downward pass from 2.90 to
/// 2.50 s at f64 p = 8 and from 1.35 to 1.21 s at f32 p = 8, and left p = 6 within 6 %.
pub(crate) const MATRIX_ROWS_F32: usize = 4;
/// Row vectors per block of the column-accumulation kernel in f64 (as
/// [`MATRIX_ROWS_F32`]).
pub(crate) const MATRIX_ROWS_F64: usize = 4;
/// Register blocks of the plane waves' `waves` (`arch::waves::waves_body`): four register blocks, as on the scalar layer and NEON (`arch::waves::BLOCK`).
pub(crate) const WAVES_BLOCK: usize = super::waves::BLOCK;

/// Rows of C per tile of the diagonal form's product (`arch::diagonal::product_body`; Helmholtz
/// CH4.2d): 32 vector registers: 8 accumulators, 2 rows of X and the broadcast. Chosen by the register count, not measured.
pub(crate) const DIAGONAL_ROWS: usize = 4;
/// Vectors of columns per tile of the diagonal form's product (as [`DIAGONAL_ROWS`]).
pub(crate) const DIAGONAL_VECTORS: usize = 2;

// Every entry point of this ISA (Helmholtz CHA.12; `arch::entries`).
super::entries::isa_entries!("avx512f", Avx512, "AVX-512F");
