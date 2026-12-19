//! The entry points of every vector ISA, written once (Helmholtz CHA.12; review 2026-11-19,
//! L5): [`isa_entries`] generates, in the module of an ISA, every `#[target_feature]` entry
//! point of the crate's kernels for that ISA's token and features.
//!
//! Each entry point is `#[inline(never)]`, so that the dispatch in `arch/mod.rs` stays one call
//! and the inlining check (crate documentation) finds it by name: its path is the invoking
//! module's (`tetraleaf_simd::arch::neon::p2p_f32`, `…::avx2::accumulate_f64_fused`). Each
//! makes the ISA's token with `new_unchecked` (its `#[target_feature]` asserts the ISA) and
//! calls the kernel's body, generic over the layer, with the ISA's block constants. The
//! constants stay in the ISA's module, measured there, and are read by name at the
//! invocation: `K_F32`, `K_F64` (P2P), `DIPOLE_K`, `YUKAWA_K`, `HELMHOLTZ_K`, `MANY_K`,
//! `MANY_VG`, `MANY_K_GRADIENT`, `MANY_VG_GRADIENT`, `MATRIX_ROWS_F32`, `MATRIX_ROWS_F64`,
//! `WAVES_BLOCK`, `DIAGONAL_ROWS` and `DIAGONAL_VECTORS`. The Helmholtz family's dipole entry points are `arch::dipoles`' (CH9.0c1),
//! invoked from here in their place.

/// The inverse square root's entry point of one precision.
macro_rules! rsqrt_entry {
    ($feature:literal, $token:ident, $isa:literal, $name:ident, $t:ty) => {
        #[doc = concat!(
            "The kernel's inverse square root, masked at 0, on ", $isa, " in ", stringify!($t),
            ": `out[i] = rsqrt(x[i])`, with lengths checked by the callee."
        )]
        ///
        /// Not inlined, so that the dispatch stays one call and the inlining check
        /// finds the function by name.
        #[target_feature(enable = $feature)]
        #[inline(never)]
        pub(crate) fn $name(x: &[$t], out: &mut [$t]) {
            // SAFETY: this function enables the ISA's features, so it runs only on a CPU
            // with them: a call from outside such a context is `unsafe` and asserts it.
            let s = unsafe { $token::new_unchecked() };
            $crate::arch::rsqrt_body(s, x, out);
        }
    };
}

pub(crate) use rsqrt_entry;

/// The exponential's entry point of one precision (Helmholtz CH2.4a).
macro_rules! exp_entry {
    ($feature:literal, $token:ident, $isa:literal, $name:ident, $t:ty) => {
        #[doc = concat!(
                            "The exponential (Helmholtz CH2.4a) on ", $isa, " in ", stringify!($t),
                            ": `out[i] = exp(x[i])`, with lengths checked by the callee."
                        )]
        ///
        /// Not inlined, so that the dispatch stays one call and the inlining check
        /// finds the function by name.
        #[target_feature(enable = $feature)]
        #[inline(never)]
        pub(crate) fn $name(x: &[$t], out: &mut [$t]) {
            // SAFETY: as in `rsqrt_entry`.
            let s = unsafe { $token::new_unchecked() };
            $crate::arch::exp::exp_body(s, x, out);
        }
    };
}

pub(crate) use exp_entry;

/// The sine and cosine's entry point of one precision (Helmholtz CH3.4a).
macro_rules! sincos_entry {
    ($feature:literal, $token:ident, $isa:literal, $name:ident, $t:ty) => {
        #[doc = concat!(
                    "The sine and cosine (Helmholtz CH3.4a) on ", $isa, " in ", stringify!($t),
                    ": `sin[i] = sin(theta[i])`, `cos[i] = cos(theta[i])`, with lengths checked by \
             the callee."
                )]
        ///
        /// Not inlined, so that the dispatch stays one call and the inlining check
        /// finds the function by name.
        #[target_feature(enable = $feature)]
        #[inline(never)]
        pub(crate) fn $name(theta: &[$t], sin: &mut [$t], cos: &mut [$t]) {
            // SAFETY: as in `rsqrt_entry`.
            let s = unsafe { $token::new_unchecked() };
            $crate::arch::sincos::sincos_body(s, theta, sin, cos);
        }
    };
}

pub(crate) use sincos_entry;

/// The P2P entry points of one precision, potential only and with gradients, `$k` target
/// vectors per block.
macro_rules! p2p_entries {
    ($feature:literal, $token:ident, $isa:literal, $potential:ident, $gradient:ident, $t:ty, $k:expr) => {
        #[doc = concat!(
            "P2P on ", $isa, ", potential only (`arch::p2p::p2p_body`), in the precision of \
             its name, with lengths checked by the caller."
        )]
        ///
        /// Not inlined, so that the dispatch stays one call and the inlining check
        /// finds the function by name.
        #[target_feature(enable = $feature)]
        #[inline(never)]
        pub(crate) fn $potential(
            sources: &[[$t; 3]],
            charges: &[$t],
            targets: &[[$t; 3]],
            potential: &mut [$t],
        ) {
            // SAFETY: as in `rsqrt_entry`.
            let s = unsafe { $token::new_unchecked() };
            $crate::arch::p2p::p2p_body::<$t, $token, { $k }, false>(
                s,
                sources,
                charges,
                targets,
                potential,
                &mut [],
            );
        }

        #[doc = concat!(
            "P2P on ", $isa, ", potential and gradient (`arch::p2p::p2p_body`), in the \
             precision of its name, with lengths checked by the caller."
        )]
        ///
        /// Not inlined, as the potential-only entry point.
        #[target_feature(enable = $feature)]
        #[inline(never)]
        pub(crate) fn $gradient(
            sources: &[[$t; 3]],
            charges: &[$t],
            targets: &[[$t; 3]],
            potential: &mut [$t],
            gradient: &mut [[$t; 3]],
        ) {
            // SAFETY: as in `rsqrt_entry`.
            let s = unsafe { $token::new_unchecked() };
            $crate::arch::p2p::p2p_body::<$t, $token, { $k }, true>(
                s, sources, charges, targets, potential, gradient,
            );
        }
    };
}

pub(crate) use p2p_entries;

/// The dipole P2P entry points of one precision, potential only and with gradients (Phase 6
/// T8), `DIPOLE_K` target vectors per block.
macro_rules! p2p_dipole_entries {
    ($feature:literal, $token:ident, $isa:literal, $potential:ident, $gradient:ident, $t:ty) => {
        #[doc = concat!(
            "Dipole P2P on ", $isa, ", potential only (`arch::p2p::p2p_dipoles_body`), in the \
             precision of its name, with lengths checked by the caller."
        )]
        ///
        /// Not inlined, so that the dispatch stays one call and the inlining check
        /// finds the function by name.
        #[target_feature(enable = $feature)]
        #[inline(never)]
        pub(crate) fn $potential(
            sources: &[[$t; 3]],
            dipoles: &[[$t; 3]],
            targets: &[[$t; 3]],
            potential: &mut [$t],
        ) {
            // SAFETY: as in `rsqrt_entry`.
            let s = unsafe { $token::new_unchecked() };
            $crate::arch::p2p::p2p_dipoles_body::<$t, $token, DIPOLE_K, false>(
                s,
                sources,
                dipoles,
                targets,
                potential,
                &mut [],
            );
        }

        #[doc = concat!(
            "Dipole P2P on ", $isa, ", potential and gradient \
             (`arch::p2p::p2p_dipoles_body`), in the precision of its name, with lengths \
             checked by the caller."
        )]
        ///
        /// Not inlined, as the potential-only entry point.
        #[target_feature(enable = $feature)]
        #[inline(never)]
        pub(crate) fn $gradient(
            sources: &[[$t; 3]],
            dipoles: &[[$t; 3]],
            targets: &[[$t; 3]],
            potential: &mut [$t],
            gradient: &mut [[$t; 3]],
        ) {
            // SAFETY: as in `rsqrt_entry`.
            let s = unsafe { $token::new_unchecked() };
            $crate::arch::p2p::p2p_dipoles_body::<$t, $token, DIPOLE_K, true>(
                s, sources, dipoles, targets, potential, gradient,
            );
        }
    };
}

pub(crate) use p2p_dipole_entries;

/// The Yukawa P2P entry points of one precision, potential only and with gradients
/// (Helmholtz CH2.4b), `YUKAWA_K` target vectors per block.
macro_rules! p2p_yukawa_entries {
    ($feature:literal, $token:ident, $isa:literal, $potential:ident, $gradient:ident, $t:ty) => {
        #[doc = concat!(
            "Yukawa P2P on ", $isa, ", potential only (`arch::p2p::p2p_skeleton` with \
             `arch::p2p::Yukawa`), in the precision of its name, with lengths and κ ≥ 0 \
             checked by the caller."
        )]
        ///
        /// Not inlined, so that the dispatch stays one call and the inlining check
        /// finds the function by name.
        #[target_feature(enable = $feature)]
        #[inline(never)]
        pub(crate) fn $potential(
            kappa: $t,
            sources: &[[$t; 3]],
            charges: &[$t],
            targets: &[[$t; 3]],
            potential: &mut [$t],
        ) {
            // SAFETY: as in `rsqrt_entry`.
            let s = unsafe { $token::new_unchecked() };
            $crate::arch::p2p::p2p_skeleton::<$t, $token, _, 1, 1, YUKAWA_K, false>(
                s,
                $crate::arch::p2p::Yukawa::new(s, kappa),
                sources,
                charges.as_chunks::<1>().0,
                targets,
                potential,
                &mut [],
            );
        }

        #[doc = concat!(
            "Yukawa P2P on ", $isa, ", potential and gradient (`arch::p2p::p2p_skeleton` \
             with `arch::p2p::Yukawa`), in the precision of its name, with lengths and κ ≥ 0 \
             checked by the caller."
        )]
        ///
        /// Not inlined, as the potential-only entry point.
        #[target_feature(enable = $feature)]
        #[inline(never)]
        pub(crate) fn $gradient(
            kappa: $t,
            sources: &[[$t; 3]],
            charges: &[$t],
            targets: &[[$t; 3]],
            potential: &mut [$t],
            gradient: &mut [[$t; 3]],
        ) {
            // SAFETY: as in `rsqrt_entry`.
            let s = unsafe { $token::new_unchecked() };
            $crate::arch::p2p::p2p_skeleton::<$t, $token, _, 1, 1, YUKAWA_K, true>(
                s,
                $crate::arch::p2p::Yukawa::new(s, kappa),
                sources,
                charges.as_chunks::<1>().0,
                targets,
                potential,
                gradient,
            );
        }
    };
}

pub(crate) use p2p_yukawa_entries;

/// The Helmholtz P2P entry points of one precision, charge planes (`$qp`: 1 real, 2 complex)
/// and damping (`$damped`: Im k > 0), potential only and with gradients (Helmholtz CH3.4b),
/// `HELMHOLTZ_K` target vectors per block.
macro_rules! p2p_helmholtz_entries {
    (
        $feature:literal,
        $token:ident,
        $isa:literal,
        $potential:ident,
        $gradient:ident,
        $t:ty,
        $qp:literal,
        $damped:literal
    ) => {
        #[doc = concat!(
            "Helmholtz P2P on ", $isa, ", potential only (`arch::p2p::p2p_skeleton` with \
             `arch::p2p::Helmholtz`), for the precision, charges and damping of its name, with \
             lengths and k checked by the caller; `potential` holds the real plane, then the \
             imaginary one."
        )]
        ///
        /// Not inlined, so that the dispatch stays one call and the inlining check
        /// finds the function by name.
        #[target_feature(enable = $feature)]
        #[inline(never)]
        pub(crate) fn $potential(
            re_k: $t,
            im_k: $t,
            sources: &[[$t; 3]],
            charges: &[$t],
            targets: &[[$t; 3]],
            potential: &mut [$t],
        ) {
            // SAFETY: as in `rsqrt_entry`.
            let s = unsafe { $token::new_unchecked() };
            $crate::arch::p2p::p2p_skeleton::<$t, $token, _, $qp, 2, HELMHOLTZ_K, false>(
                s,
                $crate::arch::p2p::Helmholtz::<_, $damped>::new(s, re_k, im_k),
                sources,
                charges.as_chunks::<$qp>().0,
                targets,
                potential,
                &mut [],
            );
        }

        #[doc = concat!(
            "Helmholtz P2P on ", $isa, ", potential and gradient (`arch::p2p::p2p_skeleton` \
             with `arch::p2p::Helmholtz`), for the precision, charges and damping of its name, \
             with lengths and k checked by the caller; `potential` and `gradient` hold the \
             real plane, then the imaginary one."
        )]
        ///
        /// Not inlined, as the potential-only entry point.
        #[target_feature(enable = $feature)]
        #[inline(never)]
        pub(crate) fn $gradient(
            re_k: $t,
            im_k: $t,
            sources: &[[$t; 3]],
            charges: &[$t],
            targets: &[[$t; 3]],
            potential: &mut [$t],
            gradient: &mut [[$t; 3]],
        ) {
            // SAFETY: as in `rsqrt_entry`.
            let s = unsafe { $token::new_unchecked() };
            $crate::arch::p2p::p2p_skeleton::<$t, $token, _, $qp, 2, HELMHOLTZ_K, true>(
                s,
                $crate::arch::p2p::Helmholtz::<_, $damped>::new(s, re_k, im_k),
                sources,
                charges.as_chunks::<$qp>().0,
                targets,
                potential,
                gradient,
            );
        }
    };
}

pub(crate) use p2p_helmholtz_entries;

/// The choice among the Helmholtz P2P entry points of one precision (Helmholtz CH3.4b): by
/// the charges, the damping (Im k > 0) and the gradients, once per call.
macro_rules! p2p_helmholtz_select {
    (
        $feature:literal,
        $isa:literal,
        $name:ident,
        $t:ty,
        [$rp:ident, $rg:ident, $rdp:ident, $rdg:ident, $cp:ident, $cg:ident, $cdp:ident, $cdg:ident $(,)?]
    ) => {
        #[doc = concat!(
            "Helmholtz P2P on ", $isa, " in the precision of its name: the entry point of the \
             charges (`complex`: Re q and Im q per source), the damping (Im k > 0) and the \
             gradients, with lengths and k checked by the caller."
        )]
        #[target_feature(enable = $feature)]
        #[expect(
            clippy::too_many_arguments,
            reason = "the shape of `P2pKernel::evaluate_helmholtz`"
        )]
        pub(crate) fn $name(
            re_k: $t,
            im_k: $t,
            complex: bool,
            sources: &[[$t; 3]],
            charges: &[$t],
            targets: &[[$t; 3]],
            potential: &mut [$t],
            gradient: Option<&mut [[$t; 3]]>,
        ) {
            let (k, x, q, y, p) = (re_k, sources, charges, targets, potential);
            match (complex, im_k > 0.0, gradient) {
                (false, false, None) => $rp(k, im_k, x, q, y, p),
                (false, false, Some(g)) => $rg(k, im_k, x, q, y, p, g),
                (false, true, None) => $rdp(k, im_k, x, q, y, p),
                (false, true, Some(g)) => $rdg(k, im_k, x, q, y, p, g),
                (true, false, None) => $cp(k, im_k, x, q, y, p),
                (true, false, Some(g)) => $cg(k, im_k, x, q, y, p, g),
                (true, true, None) => $cdp(k, im_k, x, q, y, p),
                (true, true, Some(g)) => $cdg(k, im_k, x, q, y, p, g),
            }
        }
    };
}

pub(crate) use p2p_helmholtz_select;

/// The entry points of the P2P of several charge vectors of one precision, potential only
/// (`MANY_K` target vectors, groups of `MANY_VG` vectors) and with gradients
/// (`MANY_K_GRADIENT`, `MANY_VG_GRADIENT`; Phase 6 T5).
macro_rules! p2p_many_entries {
    ($feature:literal, $token:ident, $isa:literal, $potential:ident, $gradient:ident, $t:ty) => {
        #[doc = concat!(
            "P2P of several charge vectors on ", $isa, ", potential only \
             (`arch::p2p::p2p_many_body`), in the precision of its name, with lengths checked \
             by the caller."
        )]
        ///
        /// Not inlined, so that the dispatch stays one call and the inlining check
        /// finds the function by name.
        #[target_feature(enable = $feature)]
        #[inline(never)]
        pub(crate) fn $potential(
            sources: &[[$t; 3]],
            charges: &[$t],
            m: usize,
            targets: &[[$t; 3]],
            potential: &mut [$t],
        ) {
            // SAFETY: as in `rsqrt_entry`.
            let s = unsafe { $token::new_unchecked() };
            $crate::arch::p2p::p2p_many_body::<$t, $token, MANY_K, MANY_VG, false>(
                s,
                sources,
                charges,
                m,
                targets,
                potential,
                &mut [],
            );
        }

        #[doc = concat!(
            "P2P of several charge vectors on ", $isa, ", potential and gradient \
             (`arch::p2p::p2p_many_body`), in the precision of its name, with lengths checked \
             by the caller."
        )]
        ///
        /// Not inlined, as the potential-only entry point.
        #[target_feature(enable = $feature)]
        #[inline(never)]
        pub(crate) fn $gradient(
            sources: &[[$t; 3]],
            charges: &[$t],
            m: usize,
            targets: &[[$t; 3]],
            potential: &mut [$t],
            gradient: &mut [[$t; 3]],
        ) {
            // SAFETY: as in `rsqrt_entry`.
            let s = unsafe { $token::new_unchecked() };
            $crate::arch::p2p::p2p_many_body::<$t, $token, MANY_K_GRADIENT, MANY_VG_GRADIENT, true>(
                s, sources, charges, m, targets, potential, gradient,
            );
        }
    };
}

pub(crate) use p2p_many_entries;

/// The column-accumulation entry points of one precision, separate and fused, `$r` row
/// vectors per block (`arch::matrix`).
macro_rules! accumulate_entries {
    ($feature:literal, $token:ident, $isa:literal, $separate:ident, $fused:ident, $t:ty, $r:expr) => {
        #[doc = concat!(
                    "C[:, c_j] += A · B[:, b_j] on ", $isa, ", multiply and add rounded apart \
             (`arch::matrix::accumulate_body`), in the precision of its name, with shapes \
             checked by the caller."
                )]
        ///
        /// Not inlined, so that the dispatch stays one call and the inlining check
        /// finds the function by name.
        #[target_feature(enable = $feature)]
        #[inline(never)]
        pub(crate) fn $separate(
            n: usize,
            a: &[$t],
            b: &[$t],
            b_offsets: &[usize],
            c: &mut [$t],
            c_offsets: &[usize],
            pack: &mut [$t],
        ) {
            // SAFETY: as in `rsqrt_entry`.
            let s = unsafe { $token::new_unchecked() };
            $crate::arch::matrix::accumulate_body::<$t, $token, { $r }, false>(
                s, n, a, b, b_offsets, c, c_offsets, pack,
            );
        }

        /// The fused form of the separate entry point: one fma per step.
        ///
        /// Not inlined, as the separate entry point.
        #[target_feature(enable = $feature)]
        #[inline(never)]
        pub(crate) fn $fused(
            n: usize,
            a: &[$t],
            b: &[$t],
            b_offsets: &[usize],
            c: &mut [$t],
            c_offsets: &[usize],
            pack: &mut [$t],
        ) {
            // SAFETY: as in `rsqrt_entry`.
            let s = unsafe { $token::new_unchecked() };
            $crate::arch::matrix::accumulate_body::<$t, $token, { $r }, true>(
                s, n, a, b, b_offsets, c, c_offsets, pack,
            );
        }
    };
}

pub(crate) use accumulate_entries;

/// The row-slice column-accumulation entry points of one precision, separate and fused, `$r`
/// row vectors per block (Helmholtz CH4.0f; `arch::matrix::accumulate_rows_body`).
macro_rules! accumulate_rows_entries {
    ($feature:literal, $token:ident, $isa:literal, $separate:ident, $fused:ident, $t:ty, $r:expr) => {
        #[doc = concat!(
            "Rows `rows` of C[:, c_j] += A · B[:, b_j] on ", $isa, ", multiply and add rounded \
             apart (`arch::matrix::accumulate_rows_body`), in the precision of its name, with \
             shapes checked by the caller."
        )]
        ///
        /// Not inlined, so that the dispatch stays one call and the inlining check
        /// finds the function by name.
        #[target_feature(enable = $feature)]
        #[inline(never)]
        #[expect(
            clippy::too_many_arguments,
            reason = "the shape of `MatrixKernel::accumulate_rows`"
        )]
        pub(crate) fn $separate(
            n: usize,
            rows: core::ops::Range<usize>,
            a: &[$t],
            b: &[$t],
            b_offsets: &[usize],
            c: &mut [&mut [$t]],
            c_columns: &[usize],
            pack: &mut [$t],
        ) {
            // SAFETY: as in `rsqrt_entry`.
            let s = unsafe { $token::new_unchecked() };
            $crate::arch::matrix::accumulate_rows_body::<$t, $token, { $r }, false>(
                s, n, rows, a, b, b_offsets, c, c_columns, pack,
            );
        }

        /// The fused form of the separate entry point: one fma per step.
        ///
        /// Not inlined, as the separate entry point.
        #[target_feature(enable = $feature)]
        #[inline(never)]
        #[expect(
            clippy::too_many_arguments,
            reason = "the shape of `MatrixKernel::accumulate_rows`"
        )]
        pub(crate) fn $fused(
            n: usize,
            rows: core::ops::Range<usize>,
            a: &[$t],
            b: &[$t],
            b_offsets: &[usize],
            c: &mut [&mut [$t]],
            c_columns: &[usize],
            pack: &mut [$t],
        ) {
            // SAFETY: as in `rsqrt_entry`.
            let s = unsafe { $token::new_unchecked() };
            $crate::arch::matrix::accumulate_rows_body::<$t, $token, { $r }, true>(
                s, n, rows, a, b, b_offsets, c, c_columns, pack,
            );
        }
    };
}

pub(crate) use accumulate_rows_entries;

/// The diagonal form's entry points of one precision (Helmholtz CH4.2d; `arch::diagonal`): the
/// column product, tiles of `DIAGONAL_ROWS` rows by `DIAGONAL_VECTORS` vectors, and the pair.
macro_rules! diagonal_entries {
    ($feature:literal, $token:ident, $isa:literal, $product:ident, $pair:ident, $t:ty) => {
        #[doc = concat!(
            "C[m × n] += A[m × k] X[k × n] on ", $isa, " (`arch::diagonal::product_body`), in \
             the precision of its name, with shapes checked by the caller."
        )]
        ///
        /// Not inlined, so that the dispatch stays one call and the inlining check
        /// finds the function by name.
        #[target_feature(enable = $feature)]
        #[inline(never)]
        #[expect(
            clippy::too_many_arguments,
            reason = "the shape of `DiagonalKernel::product`"
        )]
        pub(crate) fn $product(
            m: usize,
            n: usize,
            k: usize,
            a: &[$t],
            lda: usize,
            x: &[$t],
            ldx: usize,
            c: &mut [$t],
            ldc: usize,
        ) {
            // SAFETY: as in `rsqrt_entry`.
            let s = unsafe { $token::new_unchecked() };
            $crate::arch::diagonal::product_body::<$t, $token, DIAGONAL_ROWS, DIAGONAL_VECTORS>(
                s, m, n, k, a, lda, x, ldx, c, ldc,
            );
        }

        #[doc = concat!(
            "The diagonal pair g += w · f on ", $isa, " (`arch::diagonal::pair_body`), in the \
             precision of its name, interleaved complex values, with lengths checked by the \
             caller."
        )]
        ///
        /// Not inlined, as the product's entry point.
        #[target_feature(enable = $feature)]
        #[inline(never)]
        pub(crate) fn $pair(g: &mut [$t], f: &[$t], w: &[$t], reverse: bool) {
            // SAFETY: as in `rsqrt_entry`.
            let s = unsafe { $token::new_unchecked() };
            $crate::arch::diagonal::pair_body::<$t, $token>(s, g, f, w, reverse);
        }
    };
}

pub(crate) use diagonal_entries;

/// Laplace's leaf entry points of one precision (Helmholtz CH4.9c; `arch::leaf`): P2M of charges
/// and of dipoles, L2P with and without gradients.
macro_rules! leaf_entries {
    (
        $feature:literal,
        $token:ident,
        $isa:literal,
        $p2m:ident,
        $dipoles:ident,
        $l2p:ident,
        $l2p_gradient:ident,
        $t:ty
    ) => {
        #[doc = concat!(
            "Laplace's P2M of charges on ", $isa, " (`arch::leaf::p2m_body`), in the precision \
             of its name, with shapes checked by the caller."
        )]
        ///
        /// Not inlined, so that the dispatch stays one call and the inlining check
        /// finds the function by name.
        #[target_feature(enable = $feature)]
        #[inline(never)]
        pub(crate) fn $p2m(
            p: usize,
            centre: [$t; 3],
            radius: $t,
            sources: &[[$t; 3]],
            charges: &[$t],
            buffers: $crate::arch::leaf::Buffers<'_, $t>,
            multipoles: &mut [$t],
        ) {
            // SAFETY: as in `rsqrt_entry`.
            let s = unsafe { $token::new_unchecked() };
            $crate::arch::leaf::p2m_body::<$t, $token>(
                s, p, centre, radius, sources, charges, buffers, multipoles,
            );
        }

        #[doc = concat!(
            "Laplace's P2M of dipoles on ", $isa, " (`arch::leaf::p2m_dipoles_body`), in the \
             precision of its name, with shapes checked by the caller."
        )]
        ///
        /// Not inlined, as the charges' entry point.
        #[target_feature(enable = $feature)]
        #[inline(never)]
        pub(crate) fn $dipoles(
            p: usize,
            centre: [$t; 3],
            radius: $t,
            sources: &[[$t; 3]],
            dipoles: &[[$t; 3]],
            buffers: $crate::arch::leaf::Buffers<'_, $t>,
            multipole: &mut [$t],
        ) {
            // SAFETY: as in `rsqrt_entry`.
            let s = unsafe { $token::new_unchecked() };
            $crate::arch::leaf::p2m_dipoles_body::<$t, $token>(
                s, p, centre, radius, sources, dipoles, buffers, multipole,
            );
        }

        #[doc = concat!(
            "Laplace's L2P, potential only, on ", $isa, " (`arch::leaf::l2p_body`), in the \
             precision of its name, with shapes checked by the caller."
        )]
        ///
        /// Not inlined, as the charges' entry point.
        #[target_feature(enable = $feature)]
        #[inline(never)]
        pub(crate) fn $l2p(
            p: usize,
            centre: [$t; 3],
            radius: $t,
            locals: &[$t],
            targets: &[[$t; 3]],
            buffers: $crate::arch::leaf::Buffers<'_, $t>,
            potential: &mut [$t],
        ) {
            // SAFETY: as in `rsqrt_entry`.
            let s = unsafe { $token::new_unchecked() };
            $crate::arch::leaf::l2p_body::<$t, $token, false>(
                s,
                p,
                centre,
                radius,
                locals,
                targets,
                buffers,
                potential,
                &mut [],
            );
        }

        #[doc = concat!(
            "Laplace's L2P with gradients on ", $isa, " (`arch::leaf::l2p_body`), in the \
             precision of its name, with shapes checked by the caller."
        )]
        ///
        /// Not inlined, as the charges' entry point.
        #[target_feature(enable = $feature)]
        #[inline(never)]
        #[expect(clippy::too_many_arguments, reason = "the shape of `LeafKernel::l2p`")]
        pub(crate) fn $l2p_gradient(
            p: usize,
            centre: [$t; 3],
            radius: $t,
            locals: &[$t],
            targets: &[[$t; 3]],
            buffers: $crate::arch::leaf::Buffers<'_, $t>,
            potential: &mut [$t],
            gradient: &mut [[$t; 3]],
        ) {
            // SAFETY: as in `rsqrt_entry`.
            let s = unsafe { $token::new_unchecked() };
            $crate::arch::leaf::l2p_body::<$t, $token, true>(
                s, p, centre, radius, locals, targets, buffers, potential, gradient,
            );
        }
    };
}

pub(crate) use leaf_entries;

/// The plane-wave entry points of one precision (Phase 6 T13; the bodies of `arch::waves`),
/// `waves` with `WAVES_BLOCK` register blocks.
macro_rules! waves_entries {
    (
        $feature:literal,
        $token:ident,
        $isa:literal,
        $t:ty,
        $merge:ident,
        $gather:ident,
        $waves:ident,
        $sums:ident
    ) => {
        #[doc = concat!(
            "[`WaveKernel::merge`](crate::WaveKernel::merge) on ", $isa, ", in the precision \
             of its name, with shapes checked by the caller (`arch::waves::merge_body`)."
        )]
        ///
        /// Not inlined, so that the dispatch stays one call and the inlining check finds
        /// the function by name.
        #[target_feature(enable = $feature)]
        #[inline(never)]
        pub(crate) fn $merge(
            acc: &mut [$t],
            waves: &[$t],
            wave_offsets: &[usize],
            shifts: &[$t],
            shift_offsets: &[usize],
        ) {
            // SAFETY: as in `rsqrt_entry`.
            let s = unsafe { $token::new_unchecked() };
            $crate::arch::waves::merge_body::<$t, $token>(
                s,
                acc,
                waves,
                wave_offsets,
                shifts,
                shift_offsets,
            );
        }

        #[doc = concat!(
            "[`WaveKernel::gather`](crate::WaveKernel::gather) on ", $isa, ", as the merge \
             entry point (`arch::waves::gather_body`)."
        )]
        #[target_feature(enable = $feature)]
        #[inline(never)]
        pub(crate) fn $gather(v: &mut [$t], accs: &[$t], acc_offsets: &[usize], t: &[$t]) {
            // SAFETY: as in `rsqrt_entry`.
            let s = unsafe { $token::new_unchecked() };
            $crate::arch::waves::gather_body::<$t, $token>(s, v, accs, acc_offsets, t);
        }

        #[doc = concat!(
            "[`WaveKernel::waves`](crate::WaveKernel::waves) on ", $isa, ", as the merge \
             entry point (`arch::waves::waves_body`)."
        )]
        #[target_feature(enable = $feature)]
        #[inline(never)]
        pub(crate) fn $waves(
            tables: &$crate::WaveTables<$t>,
            modes: &[$t],
            up: &mut [$t],
            down: &mut [$t],
        ) {
            // SAFETY: as in `rsqrt_entry`.
            let s = unsafe { $token::new_unchecked() };
            $crate::arch::waves::waves_body::<$t, $token, WAVES_BLOCK>(s, tables, modes, up, down);
        }

        #[doc = concat!(
            "[`WaveKernel::sums`](crate::WaveKernel::sums) on ", $isa, ", as the merge entry \
             point (`arch::waves::sums_body`)."
        )]
        #[target_feature(enable = $feature)]
        #[inline(never)]
        pub(crate) fn $sums(
            tables: &$crate::WaveTables<$t>,
            up: &[$t],
            down: &[$t],
            sums: &mut [$t],
        ) {
            // SAFETY: as in `rsqrt_entry`.
            let s = unsafe { $token::new_unchecked() };
            $crate::arch::waves::sums_body::<$t, $token>(s, tables, up, down, sums);
        }
    };
}

pub(crate) use waves_entries;

/// Every entry point of one vector ISA: the token `$token` (made with `new_unchecked`), the
/// target features `$feature` and the ISA's name `$isa` for the docs. The invoking module
/// defines the block constants (module documentation). The functions keep the names and the
/// order they had in each ISA's module before Helmholtz CHA.12.
macro_rules! isa_entries {
    ($feature:literal, $token:ident, $isa:literal) => {
        $crate::arch::entries::rsqrt_entry!($feature, $token, $isa, rsqrt_slice_f32, f32);
        $crate::arch::entries::rsqrt_entry!($feature, $token, $isa, rsqrt_slice_f64, f64);
        $crate::arch::entries::exp_entry!($feature, $token, $isa, exp_slice_f32, f32);
        $crate::arch::entries::exp_entry!($feature, $token, $isa, exp_slice_f64, f64);
        $crate::arch::entries::sincos_entry!($feature, $token, $isa, sincos_slice_f32, f32);
        $crate::arch::entries::sincos_entry!($feature, $token, $isa, sincos_slice_f64, f64);
        $crate::arch::entries::p2p_entries!(
            $feature,
            $token,
            $isa,
            p2p_f32,
            p2p_f32_gradient,
            f32,
            K_F32
        );
        $crate::arch::entries::p2p_entries!(
            $feature,
            $token,
            $isa,
            p2p_f64,
            p2p_f64_gradient,
            f64,
            K_F64
        );
        $crate::arch::entries::p2p_dipole_entries!(
            $feature,
            $token,
            $isa,
            p2p_dipoles_f32,
            p2p_dipoles_f32_gradient,
            f32
        );
        $crate::arch::entries::p2p_dipole_entries!(
            $feature,
            $token,
            $isa,
            p2p_dipoles_f64,
            p2p_dipoles_f64_gradient,
            f64
        );
        $crate::arch::entries::p2p_yukawa_entries!(
            $feature,
            $token,
            $isa,
            p2p_yukawa_f32,
            p2p_yukawa_f32_gradient,
            f32
        );
        $crate::arch::entries::p2p_yukawa_entries!(
            $feature,
            $token,
            $isa,
            p2p_yukawa_f64,
            p2p_yukawa_f64_gradient,
            f64
        );
        // The Helmholtz family's dipole P2P entry points (Helmholtz CH9.0c1; `arch::dipoles`),
        // one target vector per block, as the charges' (`HELMHOLTZ_K`).
        $crate::arch::dipoles::helmholtz_dipole_entries!($feature, $token);
        // The Helmholtz family's P2P of several charge vectors (Helmholtz CH9.2b; `arch::many`).
        $crate::arch::many::helmholtz_many_entries!($feature, $token);
        $crate::arch::entries::p2p_helmholtz_entries!(
            $feature,
            $token,
            $isa,
            p2p_helmholtz_f32_real,
            p2p_helmholtz_f32_real_gradient,
            f32,
            1,
            false
        );
        $crate::arch::entries::p2p_helmholtz_entries!(
            $feature,
            $token,
            $isa,
            p2p_helmholtz_f32_real_damped,
            p2p_helmholtz_f32_real_damped_gradient,
            f32,
            1,
            true
        );
        $crate::arch::entries::p2p_helmholtz_entries!(
            $feature,
            $token,
            $isa,
            p2p_helmholtz_f32_complex,
            p2p_helmholtz_f32_complex_gradient,
            f32,
            2,
            false
        );
        $crate::arch::entries::p2p_helmholtz_entries!(
            $feature,
            $token,
            $isa,
            p2p_helmholtz_f32_complex_damped,
            p2p_helmholtz_f32_complex_damped_gradient,
            f32,
            2,
            true
        );
        $crate::arch::entries::p2p_helmholtz_entries!(
            $feature,
            $token,
            $isa,
            p2p_helmholtz_f64_real,
            p2p_helmholtz_f64_real_gradient,
            f64,
            1,
            false
        );
        $crate::arch::entries::p2p_helmholtz_entries!(
            $feature,
            $token,
            $isa,
            p2p_helmholtz_f64_real_damped,
            p2p_helmholtz_f64_real_damped_gradient,
            f64,
            1,
            true
        );
        $crate::arch::entries::p2p_helmholtz_entries!(
            $feature,
            $token,
            $isa,
            p2p_helmholtz_f64_complex,
            p2p_helmholtz_f64_complex_gradient,
            f64,
            2,
            false
        );
        $crate::arch::entries::p2p_helmholtz_entries!(
            $feature,
            $token,
            $isa,
            p2p_helmholtz_f64_complex_damped,
            p2p_helmholtz_f64_complex_damped_gradient,
            f64,
            2,
            true
        );
        $crate::arch::entries::p2p_helmholtz_select!(
            $feature,
            $isa,
            p2p_helmholtz_f32,
            f32,
            [
                p2p_helmholtz_f32_real,
                p2p_helmholtz_f32_real_gradient,
                p2p_helmholtz_f32_real_damped,
                p2p_helmholtz_f32_real_damped_gradient,
                p2p_helmholtz_f32_complex,
                p2p_helmholtz_f32_complex_gradient,
                p2p_helmholtz_f32_complex_damped,
                p2p_helmholtz_f32_complex_damped_gradient,
            ]
        );
        $crate::arch::entries::p2p_helmholtz_select!(
            $feature,
            $isa,
            p2p_helmholtz_f64,
            f64,
            [
                p2p_helmholtz_f64_real,
                p2p_helmholtz_f64_real_gradient,
                p2p_helmholtz_f64_real_damped,
                p2p_helmholtz_f64_real_damped_gradient,
                p2p_helmholtz_f64_complex,
                p2p_helmholtz_f64_complex_gradient,
                p2p_helmholtz_f64_complex_damped,
                p2p_helmholtz_f64_complex_damped_gradient,
            ]
        );
        $crate::arch::entries::p2p_many_entries!(
            $feature,
            $token,
            $isa,
            p2p_many_f32,
            p2p_many_f32_gradient,
            f32
        );
        $crate::arch::entries::p2p_many_entries!(
            $feature,
            $token,
            $isa,
            p2p_many_f64,
            p2p_many_f64_gradient,
            f64
        );
        $crate::arch::entries::accumulate_entries!(
            $feature,
            $token,
            $isa,
            accumulate_f32,
            accumulate_f32_fused,
            f32,
            MATRIX_ROWS_F32
        );
        $crate::arch::entries::accumulate_entries!(
            $feature,
            $token,
            $isa,
            accumulate_f64,
            accumulate_f64_fused,
            f64,
            MATRIX_ROWS_F64
        );
        $crate::arch::entries::waves_entries!(
            $feature, $token, $isa, f32, merge_f32, gather_f32, waves_f32, sums_f32
        );
        $crate::arch::entries::waves_entries!(
            $feature, $token, $isa, f64, merge_f64, gather_f64, waves_f64, sums_f64
        );
        $crate::arch::entries::accumulate_rows_entries!(
            $feature,
            $token,
            $isa,
            accumulate_rows_f32,
            accumulate_rows_f32_fused,
            f32,
            MATRIX_ROWS_F32
        );
        $crate::arch::entries::accumulate_rows_entries!(
            $feature,
            $token,
            $isa,
            accumulate_rows_f64,
            accumulate_rows_f64_fused,
            f64,
            MATRIX_ROWS_F64
        );
        $crate::arch::entries::diagonal_entries!(
            $feature,
            $token,
            $isa,
            diagonal_product_f32,
            diagonal_pair_f32,
            f32
        );
        $crate::arch::entries::diagonal_entries!(
            $feature,
            $token,
            $isa,
            diagonal_product_f64,
            diagonal_pair_f64,
            f64
        );
        $crate::arch::entries::leaf_entries!(
            $feature,
            $token,
            $isa,
            leaf_p2m_f32,
            leaf_p2m_dipoles_f32,
            leaf_l2p_f32,
            leaf_l2p_f32_gradient,
            f32
        );
        $crate::arch::entries::leaf_entries!(
            $feature,
            $token,
            $isa,
            leaf_p2m_f64,
            leaf_p2m_dipoles_f64,
            leaf_l2p_f64,
            leaf_l2p_f64_gradient,
            f64
        );
    };
}

pub(crate) use isa_entries;
