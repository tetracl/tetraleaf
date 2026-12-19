//! aarch64 NEON (128-bit vectors: 4 × f32, 2 × f64): the vector layer, the inverse
//! square root and the entry points.
//!
//! NEON is part of the aarch64 base architecture, but on the pinned toolchain an
//! intrinsic is safe to call only inside a function that lists `neon` in its own
//! `#[target_feature]` (crate documentation, "Toolchain"). The layer methods are
//! `#[inline(always)]` and cannot list it, so each intrinsic call is an `unsafe`
//! block; the entry points list it, and the dispatch calls them in `unsafe`.
//!
//! **Inverse square root** (signed off in Phase 3S T2, spikes/p2p-simd/SPIKE_REPORT.md,
//! "Recommendation", item 2): `sqrt` then a division, FSQRT and FDIV, in both
//! precisions, not the estimate FRSQRTE with Newton steps. FSQRT and FDIV run on the
//! divider beside the four FP pipes, which the rest of the P2P kernel keeps busy, so
//! inside the kernel this route was faster than every estimate route that meets the
//! contract, by 19–53% on the Apple M3 Max. Both operations are correctly rounded, so
//! the error is at most (1 + u)^(3/2) (1 + u) − 1 ≈ 1.5 u_T relative, everywhere in the
//! domain; the spike measured 1.50 u₃₂ (every f32 in [1, 4)) and 1.50 u₆₄ (10⁷ samples),
//! and the tests of `tests/rsqrt` measure it again. At x = 0 it gives +∞, which the
//! mask clears. The result equals the scalar path's 1/√x bit for bit.

use std::arch::aarch64::{
    float32x4_t, float32x4x3_t, float64x2_t, float64x2x3_t, uint32x4_t, uint64x2_t, vaddq_f32,
    vaddq_f64, vaddq_s32, vaddq_s64, vbicq_u32, vbicq_u64, vceqq_f32, vceqq_f64, vdivq_f32,
    vdivq_f64, vdupq_n_f32, vdupq_n_f64, vfmaq_f32, vfmaq_f64, vfmsq_f32, vfmsq_f64, vld1q_f32,
    vld1q_f64, vld3q_dup_f32, vld3q_dup_f64, vld3q_f32, vld3q_f64, vmaxq_f32, vmaxq_f64, vmulq_f32,
    vmulq_f64, vreinterpretq_f32_s32, vreinterpretq_f32_u32, vreinterpretq_f64_s64,
    vreinterpretq_f64_u64, vreinterpretq_s32_f32, vreinterpretq_s64_f64, vreinterpretq_u32_f32,
    vreinterpretq_u64_f64, vrsqrteq_f32, vrsqrteq_f64, vshlq_n_s32, vshlq_n_s64, vsqrtq_f32,
    vsqrtq_f64, vst1q_f32, vst1q_f64, vst3q_f32, vst3q_f64, vsubq_f32, vsubq_f64,
};

use super::Simd;
use crate::Isa;

/// The token of NEON: a value exists only on a CPU with NEON, so the [`Simd`] methods
/// that take it are safe.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Neon(());

impl Neon {
    /// The token, if this machine has NEON ([`Isa::Neon`] is available).
    #[cfg(test)]
    pub(crate) fn try_new() -> Option<Self> {
        Isa::Neon.is_available().then_some(Self(()))
    }

    /// The token, unchecked.
    ///
    /// # Safety
    ///
    /// The CPU must have NEON.
    #[inline(always)]
    unsafe fn new_unchecked() -> Self {
        Self(())
    }
}

impl Simd<f32> for Neon {
    type V = float32x4_t;
    type Mask = uint32x4_t;
    const W: usize = 4;
    const ISA: Isa = Isa::Neon;

    #[inline(always)]
    fn splat(self, x: f32) -> float32x4_t {
        // SAFETY: the token proves NEON.
        unsafe { vdupq_n_f32(x) }
    }

    #[inline(always)]
    fn load(self, x: &[f32]) -> float32x4_t {
        assert!(x.len() >= 4, "`x` holds fewer than 4 values");
        // SAFETY: the token proves NEON, and `x` holds at least the 4 values read.
        unsafe { vld1q_f32(x.as_ptr()) }
    }

    #[inline(always)]
    fn store(self, v: float32x4_t, out: &mut [f32]) {
        assert!(out.len() >= 4, "`out` holds fewer than 4 values");
        // SAFETY: the token proves NEON, and `out` holds at least the 4 values written.
        unsafe { vst1q_f32(out.as_mut_ptr(), v) }
    }

    #[inline(always)]
    fn add(self, a: float32x4_t, b: float32x4_t) -> float32x4_t {
        // SAFETY: the token proves NEON.
        unsafe { vaddq_f32(a, b) }
    }

    #[inline(always)]
    fn sub(self, a: float32x4_t, b: float32x4_t) -> float32x4_t {
        // SAFETY: the token proves NEON.
        unsafe { vsubq_f32(a, b) }
    }

    #[inline(always)]
    fn div(self, a: float32x4_t, b: float32x4_t) -> float32x4_t {
        // SAFETY: the token proves NEON.
        unsafe { vdivq_f32(a, b) }
    }

    #[inline(always)]
    fn mul(self, a: float32x4_t, b: float32x4_t) -> float32x4_t {
        // SAFETY: the token proves NEON.
        unsafe { vmulq_f32(a, b) }
    }

    #[inline(always)]
    fn fma(self, a: float32x4_t, b: float32x4_t, c: float32x4_t) -> float32x4_t {
        // SAFETY: the token proves NEON.
        unsafe { vfmaq_f32(c, a, b) }
    }

    #[inline(always)]
    fn fnma(self, a: float32x4_t, b: float32x4_t, c: float32x4_t) -> float32x4_t {
        // SAFETY: the token proves NEON.
        unsafe { vfmsq_f32(c, a, b) }
    }

    #[inline(always)]
    fn eq(self, a: float32x4_t, b: float32x4_t) -> uint32x4_t {
        // SAFETY: the token proves NEON.
        unsafe { vceqq_f32(a, b) }
    }

    #[inline(always)]
    fn and_not(self, mask: uint32x4_t, v: float32x4_t) -> float32x4_t {
        // SAFETY: the token proves NEON.
        unsafe { vreinterpretq_f32_u32(vbicq_u32(vreinterpretq_u32_f32(v), mask)) }
    }

    #[inline(always)]
    fn rsqrt_estimate(self, x: float32x4_t) -> float32x4_t {
        // SAFETY: the token proves NEON.
        unsafe { vrsqrteq_f32(x) }
    }

    #[inline(always)]
    fn rsqrt(self, x: float32x4_t) -> float32x4_t {
        // SAFETY: the token proves NEON.
        unsafe { vdivq_f32(vdupq_n_f32(1.0), vsqrtq_f32(x)) }
    }

    #[inline(always)]
    fn load3(self, points: &[[f32; 3]]) -> [float32x4_t; 3] {
        assert!(points.len() >= 4, "`points` holds fewer than 4 triples");
        // SAFETY: the token proves NEON, and `points` holds at least the 4 triples,
        // 12 contiguous values, read.
        let v = unsafe { vld3q_f32(points.as_ptr().cast::<f32>()) };
        [v.0, v.1, v.2]
    }

    #[inline(always)]
    fn store3(self, v: [float32x4_t; 3], points: &mut [[f32; 3]]) {
        assert!(points.len() >= 4, "`points` holds fewer than 4 triples");
        // SAFETY: the token proves NEON, and `points` holds at least the 4 triples,
        // 12 contiguous values, written.
        unsafe {
            vst3q_f32(
                points.as_mut_ptr().cast::<f32>(),
                float32x4x3_t(v[0], v[1], v[2]),
            )
        }
    }

    #[inline(always)]
    fn broadcast(self, point: &[f32; 3], charge: f32) -> ([float32x4_t; 3], float32x4_t) {
        // SAFETY: the token proves NEON, and `point` holds the 3 values read.
        let p = unsafe { vld3q_dup_f32(point.as_ptr()) };
        ([p.0, p.1, p.2], self.splat(charge))
    }

    #[inline(always)]
    fn max(self, a: float32x4_t, b: float32x4_t) -> float32x4_t {
        // SAFETY: the token proves NEON
        unsafe { vmaxq_f32(a, b) }
    }

    #[inline(always)]
    fn scale_pow2(self, x: float32x4_t, k: float32x4_t) -> float32x4_t {
        // SAFETY: the token proves NEON; the integer lanes are the bits of x and k, reinterpreted.
        unsafe {
            vreinterpretq_f32_s32(vaddq_s32(
                vreinterpretq_s32_f32(x),
                vshlq_n_s32::<23>(vreinterpretq_s32_f32(k)),
            ))
        }
    }
}

impl Simd<f64> for Neon {
    type V = float64x2_t;
    type Mask = uint64x2_t;
    const W: usize = 2;
    const ISA: Isa = Isa::Neon;

    #[inline(always)]
    fn splat(self, x: f64) -> float64x2_t {
        // SAFETY: the token proves NEON.
        unsafe { vdupq_n_f64(x) }
    }

    #[inline(always)]
    fn load(self, x: &[f64]) -> float64x2_t {
        assert!(x.len() >= 2, "`x` holds fewer than 2 values");
        // SAFETY: the token proves NEON, and `x` holds at least the 2 values read.
        unsafe { vld1q_f64(x.as_ptr()) }
    }

    #[inline(always)]
    fn store(self, v: float64x2_t, out: &mut [f64]) {
        assert!(out.len() >= 2, "`out` holds fewer than 2 values");
        // SAFETY: the token proves NEON, and `out` holds at least the 2 values written.
        unsafe { vst1q_f64(out.as_mut_ptr(), v) }
    }

    #[inline(always)]
    fn add(self, a: float64x2_t, b: float64x2_t) -> float64x2_t {
        // SAFETY: the token proves NEON.
        unsafe { vaddq_f64(a, b) }
    }

    #[inline(always)]
    fn sub(self, a: float64x2_t, b: float64x2_t) -> float64x2_t {
        // SAFETY: the token proves NEON.
        unsafe { vsubq_f64(a, b) }
    }

    #[inline(always)]
    fn div(self, a: float64x2_t, b: float64x2_t) -> float64x2_t {
        // SAFETY: the token proves NEON.
        unsafe { vdivq_f64(a, b) }
    }

    #[inline(always)]
    fn mul(self, a: float64x2_t, b: float64x2_t) -> float64x2_t {
        // SAFETY: the token proves NEON.
        unsafe { vmulq_f64(a, b) }
    }

    #[inline(always)]
    fn fma(self, a: float64x2_t, b: float64x2_t, c: float64x2_t) -> float64x2_t {
        // SAFETY: the token proves NEON.
        unsafe { vfmaq_f64(c, a, b) }
    }

    #[inline(always)]
    fn fnma(self, a: float64x2_t, b: float64x2_t, c: float64x2_t) -> float64x2_t {
        // SAFETY: the token proves NEON.
        unsafe { vfmsq_f64(c, a, b) }
    }

    #[inline(always)]
    fn eq(self, a: float64x2_t, b: float64x2_t) -> uint64x2_t {
        // SAFETY: the token proves NEON.
        unsafe { vceqq_f64(a, b) }
    }

    #[inline(always)]
    fn and_not(self, mask: uint64x2_t, v: float64x2_t) -> float64x2_t {
        // SAFETY: the token proves NEON.
        unsafe { vreinterpretq_f64_u64(vbicq_u64(vreinterpretq_u64_f64(v), mask)) }
    }

    #[inline(always)]
    fn rsqrt_estimate(self, x: float64x2_t) -> float64x2_t {
        // SAFETY: the token proves NEON.
        unsafe { vrsqrteq_f64(x) }
    }

    #[inline(always)]
    fn rsqrt(self, x: float64x2_t) -> float64x2_t {
        // SAFETY: the token proves NEON.
        unsafe { vdivq_f64(vdupq_n_f64(1.0), vsqrtq_f64(x)) }
    }

    #[inline(always)]
    fn load3(self, points: &[[f64; 3]]) -> [float64x2_t; 3] {
        assert!(points.len() >= 2, "`points` holds fewer than 2 triples");
        // SAFETY: the token proves NEON, and `points` holds at least the 2 triples,
        // 6 contiguous values, read.
        let v = unsafe { vld3q_f64(points.as_ptr().cast::<f64>()) };
        [v.0, v.1, v.2]
    }

    #[inline(always)]
    fn store3(self, v: [float64x2_t; 3], points: &mut [[f64; 3]]) {
        assert!(points.len() >= 2, "`points` holds fewer than 2 triples");
        // SAFETY: the token proves NEON, and `points` holds at least the 2 triples,
        // 6 contiguous values, written.
        unsafe {
            vst3q_f64(
                points.as_mut_ptr().cast::<f64>(),
                float64x2x3_t(v[0], v[1], v[2]),
            )
        }
    }

    #[inline(always)]
    fn broadcast(self, point: &[f64; 3], charge: f64) -> ([float64x2_t; 3], float64x2_t) {
        // SAFETY: the token proves NEON, and `point` holds the 3 values read.
        let p = unsafe { vld3q_dup_f64(point.as_ptr()) };
        ([p.0, p.1, p.2], self.splat(charge))
    }

    #[inline(always)]
    fn max(self, a: float64x2_t, b: float64x2_t) -> float64x2_t {
        // SAFETY: the token proves NEON
        unsafe { vmaxq_f64(a, b) }
    }

    #[inline(always)]
    fn scale_pow2(self, x: float64x2_t, k: float64x2_t) -> float64x2_t {
        // SAFETY: the token proves NEON; the integer lanes are the bits of x and k, reinterpreted.
        unsafe {
            vreinterpretq_f64_s64(vaddq_s64(
                vreinterpretq_s64_f64(x),
                vshlq_n_s64::<52>(vreinterpretq_s64_f64(k)),
            ))
        }
    }
}

/// The complex lanes of NEON (Helmholtz CH4.2d; `arch::diagonal`): two complex values per f32
/// vector, one per f64 vector.
impl super::diagonal::ComplexSimd<f32> for Neon {
    #[inline(always)]
    fn complex_mul_add(self, g: float32x4_t, w: float32x4_t, f: float32x4_t) -> float32x4_t {
        use std::arch::aarch64::{vrev64q_f32, vtrn1q_f32, vtrn2q_f32};
        let negate_re = Simd::<f32>::load(self, &[-1.0, 1.0, -1.0, 1.0]);
        // SAFETY: the token proves NEON.
        let (wr, wi, fs) = unsafe { (vtrn1q_f32(w, w), vtrn2q_f32(w, w), vrev64q_f32(f)) };
        // [wr fr, wr fi] and [wi fi, wi fr], rounded; the second's re negated (exact), so the
        // sum is [wr fr − wi fi, wr fi + wi fr], each rounded once.
        let t1 = Simd::<f32>::mul(self, wr, f);
        let t2 = Simd::<f32>::mul(self, Simd::<f32>::mul(self, wi, fs), negate_re);
        Simd::<f32>::add(self, g, Simd::<f32>::add(self, t1, t2))
    }

    #[inline(always)]
    fn reverse_complex(self, v: float32x4_t) -> float32x4_t {
        use std::arch::aarch64::vextq_f32;
        // SAFETY: the token proves NEON.
        unsafe { vextq_f32::<2>(v, v) }
    }
}

impl super::diagonal::ComplexSimd<f64> for Neon {
    #[inline(always)]
    fn complex_mul_add(self, g: float64x2_t, w: float64x2_t, f: float64x2_t) -> float64x2_t {
        use std::arch::aarch64::{vdupq_laneq_f64, vextq_f64};
        let negate_re = Simd::<f64>::load(self, &[-1.0, 1.0]);
        // SAFETY: the token proves NEON.
        let (wr, wi, fs) = unsafe {
            (
                vdupq_laneq_f64::<0>(w),
                vdupq_laneq_f64::<1>(w),
                vextq_f64::<1>(f, f),
            )
        };
        let t1 = Simd::<f64>::mul(self, wr, f);
        let t2 = Simd::<f64>::mul(self, Simd::<f64>::mul(self, wi, fs), negate_re);
        Simd::<f64>::add(self, g, Simd::<f64>::add(self, t1, t2))
    }

    #[inline(always)]
    fn reverse_complex(self, v: float64x2_t) -> float64x2_t {
        v
    }
}

/// Target vectors per P2P block in f32 (signed off in Phase 3S T2,
/// spikes/p2p-simd/SPIKE_REPORT.md, "Recommendation", item 3).
pub(crate) const K_F32: usize = 2;
/// Target vectors per P2P block in f64 (as [`K_F32`]).
pub(crate) const K_F64: usize = 4;
/// Target vectors per block of the dipole P2P (`arch::p2p::p2p_dipoles_body`; Phase 6 T8),
/// both precisions, potential only and with gradients: a block of K target vectors holds
/// 7 K vectors (targets, potentials, gradients) in registers besides the source's six
/// broadcasts and the temporaries, so 2 (the charge kernel's K at most).
pub(crate) const DIPOLE_K: usize = 2;
/// Target vectors per block of the Yukawa P2P (`arch::p2p::p2p_skeleton` with
/// `arch::p2p::Yukawa`; Helmholtz CH2.4b), both precisions, potential only and with
/// gradients: measured on the M3 Max (Helmholtz CH2.4b, `spikes/p2p-simd`'s `yukawa
/// --quick`): K = 1 against K = 2, 0.95 against 0.79 Gpairs/s in f32 and 0.34 against 0.26
/// in f64 with gradients (K = 2 spills: the exponential's constants, 19 in f64, take most
/// of the 32 registers), within ±4 % for the potential only.
pub(crate) const YUKAWA_K: usize = 1;
/// Target vectors per block of the Helmholtz P2P (`arch::p2p::p2p_skeleton` with
/// `arch::p2p::Helmholtz`; Helmholtz CH3.4b), both precisions, every charge kind and damping,
/// potential only and with gradients: one, as `YUKAWA_K` (the sine and cosine's and the
/// exponential's constants take most of the registers), measured on the M6 against two
/// (Helmholtz CH3.4b, `spikes/p2p-simd`'s `helmholtz`; the report
/// `tetraleaf-validate/results/helmholtz-ch3-4b.md` §5.3): two are up to 1.19× slower with
/// gradients and equal without.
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
/// Phase 6 T5), potential only: measured on the M3 Max (64 sources and targets, m = 8 and
/// 32), 2 target vectors with groups of 8 vectors ran 4.6× (f32) and 4.1× (f64) faster per
/// vector than m calls of the single-vector kernel, against 4.4× and 4.0× with 1 and 8,
/// and 3.1× and 2.8× with 2 and 4.
pub(crate) const MANY_K: usize = 2;
/// Vectors per group of the P2P of several charge vectors, potential only (as [`MANY_K`]).
pub(crate) const MANY_VG: usize = 8;
/// Target vectors per block with gradients: 1 target vector with groups of 4 vectors
/// measured 1.8× (f32) and 1.9× (f64) faster per vector, against 1.2× with 2 and 2 and
/// 1.4–1.5× with 1 and 2 (16 accumulators per group; 8 vectors would not fit the 32
/// registers).
pub(crate) const MANY_K_GRADIENT: usize = 1;
/// Vectors per group with gradients (as [`MANY_K_GRADIENT`]).
pub(crate) const MANY_VG_GRADIENT: usize = 4;
/// Row vectors per block of the column-accumulation kernel in f32 (`arch::matrix`):
/// 32 vector registers: 16 accumulators of 4 × 4 (f32: 16 rows; f64: 8 rows), 4 of A
/// and the broadcast.
pub(crate) const MATRIX_ROWS_F32: usize = 4;
/// Row vectors per block of the column-accumulation kernel in f64 (as
/// [`MATRIX_ROWS_F32`]).
pub(crate) const MATRIX_ROWS_F64: usize = 4;
/// Register blocks of the plane waves' `waves` (`arch::waves::waves_body`): four register blocks, as on the scalar layer and AVX-512 (`arch::waves::BLOCK`).
pub(crate) const WAVES_BLOCK: usize = super::waves::BLOCK;

/// Rows of C per tile of the diagonal form's product (`arch::diagonal::product_body`; Helmholtz
/// CH4.2d): 32 vector registers: 8 accumulators, 2 rows of X and the broadcast. Chosen by the register count, not measured.
pub(crate) const DIAGONAL_ROWS: usize = 4;
/// Vectors of columns per tile of the diagonal form's product (as [`DIAGONAL_ROWS`]).
pub(crate) const DIAGONAL_VECTORS: usize = 2;

// Every entry point of this ISA (Helmholtz CHA.12; `arch::entries`).
super::entries::isa_entries!("neon", Neon, "NEON");
