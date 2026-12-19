//! The entry points of the Helmholtz family's P2P of several charge vectors (Helmholtz CH9.2b;
//! design §4.14), generated once for each vector ISA by [`helmholtz_many_entries`].
//!
//! Each entry point is a `#[target_feature]` function of its ISA, `#[inline(never)]` so that
//! the dispatch stays one call and the inlining check (crate documentation) finds it by name:
//! [`p2p::p2p_shared_many`](super::p2p::p2p_shared_many) with
//! [`Helmholtz`](super::p2p::Helmholtz) (16 per ISA: precision, charges, damping, output;
//! groups of the ISA's `HELMHOLTZ_VG` vectors, `HELMHOLTZ_VG_GRADIENT` with gradients) or
//! [`Yukawa`](super::p2p::Yukawa) (4 per ISA: precision, output; `YUKAWA_VG`,
//! `YUKAWA_VG_GRADIENT`), one target vector per block (`HELMHOLTZ_K`, `YUKAWA_K`). The choice
//! among them, by the charges, the damping and the gradients, is made once per call by the
//! `select` functions.

/// One entry point: `$name` for the ISA token `$token` with the features `$feature`, the
/// precision `$t`, and either the Helmholtz pair arithmetic with `$qp` charge planes and
/// damping `$damped`, or Yukawa's; groups of `$vg` vectors; `$g` with gradients. `gradient` is
/// ignored without them.
macro_rules! many_entry {
    ($feature:literal, $token:ident, $name:ident, $t:ty, helmholtz, $qp:literal, $damped:literal, $vg:ident, $g:literal) => {
        /// A Helmholtz P2P entry point of several charge vectors (`arch::many`): the precision,
        /// charges, damping and output of its name, with lengths and k checked by the caller;
        /// vector v's real plane, then its imaginary one, after vector v − 1's.
        #[target_feature(enable = $feature)]
        #[inline(never)]
        #[expect(
            clippy::too_many_arguments,
            reason = "the shape of `P2pKernel::evaluate_helmholtz_many`"
        )]
        pub(crate) fn $name(
            re_k: $t,
            im_k: $t,
            sources: &[[$t; 3]],
            charges: &[$t],
            m: usize,
            targets: &[[$t; 3]],
            potential: &mut [$t],
            gradient: &mut [[$t; 3]],
        ) {
            // SAFETY: this function enables the ISA's features, so it runs only on a CPU
            // with them: a call from outside such a context is `unsafe` and asserts it.
            let s = unsafe { $token::new_unchecked() };
            $crate::arch::p2p::p2p_shared_many::<$t, $token, _, $qp, 2, HELMHOLTZ_K, $vg, $g>(
                s,
                $crate::arch::p2p::Helmholtz::<_, $damped>::new(s, re_k, im_k),
                sources,
                charges,
                m,
                targets,
                potential,
                gradient,
            );
        }
    };
    ($feature:literal, $token:ident, $name:ident, $t:ty, yukawa, $vg:ident, $g:literal) => {
        /// A Yukawa P2P entry point of several real charge columns (`arch::many`): the precision
        /// and output of its name, with lengths and κ ≥ 0 checked by the caller.
        #[target_feature(enable = $feature)]
        #[inline(never)]
        pub(crate) fn $name(
            kappa: $t,
            sources: &[[$t; 3]],
            charges: &[$t],
            m: usize,
            targets: &[[$t; 3]],
            potential: &mut [$t],
            gradient: &mut [[$t; 3]],
        ) {
            // SAFETY: as for the Helmholtz entry points.
            let s = unsafe { $token::new_unchecked() };
            $crate::arch::p2p::p2p_shared_many::<$t, $token, _, 1, 1, YUKAWA_K, $vg, $g>(
                s,
                $crate::arch::p2p::Yukawa::new(s, kappa),
                sources,
                charges,
                m,
                targets,
                potential,
                gradient,
            );
        }
    };
}

pub(crate) use many_entry;

/// Every Helmholtz-family entry point of several charge vectors of one vector ISA (`$token`,
/// with the target features `$feature`), and the choice among them per precision:
/// `p2p_helmholtz_many_f32` and `_f64` (the Helmholtz ones) and `p2p_yukawa_many_f32` and `_f64`
/// (Yukawa's). The invoking module defines `HELMHOLTZ_K`, `YUKAWA_K`, `HELMHOLTZ_VG`,
/// `HELMHOLTZ_VG_GRADIENT`, `YUKAWA_VG` and `YUKAWA_VG_GRADIENT`.
macro_rules! helmholtz_many_entries {
    ($feature:literal, $token:ident) => {
        $crate::arch::many::many_entry!(
            $feature,
            $token,
            p2p_helmholtz_many_f32_real,
            f32,
            helmholtz,
            1,
            false,
            HELMHOLTZ_VG,
            false
        );
        $crate::arch::many::many_entry!(
            $feature,
            $token,
            p2p_helmholtz_many_f32_real_gradient,
            f32,
            helmholtz,
            1,
            false,
            HELMHOLTZ_VG_GRADIENT,
            true
        );
        $crate::arch::many::many_entry!(
            $feature,
            $token,
            p2p_helmholtz_many_f32_real_damped,
            f32,
            helmholtz,
            1,
            true,
            HELMHOLTZ_VG,
            false
        );
        $crate::arch::many::many_entry!(
            $feature,
            $token,
            p2p_helmholtz_many_f32_real_damped_gradient,
            f32,
            helmholtz,
            1,
            true,
            HELMHOLTZ_VG_GRADIENT,
            true
        );
        $crate::arch::many::many_entry!(
            $feature,
            $token,
            p2p_helmholtz_many_f32_complex,
            f32,
            helmholtz,
            2,
            false,
            HELMHOLTZ_VG,
            false
        );
        $crate::arch::many::many_entry!(
            $feature,
            $token,
            p2p_helmholtz_many_f32_complex_gradient,
            f32,
            helmholtz,
            2,
            false,
            HELMHOLTZ_VG_GRADIENT,
            true
        );
        $crate::arch::many::many_entry!(
            $feature,
            $token,
            p2p_helmholtz_many_f32_complex_damped,
            f32,
            helmholtz,
            2,
            true,
            HELMHOLTZ_VG,
            false
        );
        $crate::arch::many::many_entry!(
            $feature,
            $token,
            p2p_helmholtz_many_f32_complex_damped_gradient,
            f32,
            helmholtz,
            2,
            true,
            HELMHOLTZ_VG_GRADIENT,
            true
        );
        $crate::arch::many::many_entry!(
            $feature,
            $token,
            p2p_yukawa_many_f32_potential,
            f32,
            yukawa,
            YUKAWA_VG,
            false
        );
        $crate::arch::many::many_entry!(
            $feature,
            $token,
            p2p_yukawa_many_f32_gradient,
            f32,
            yukawa,
            YUKAWA_VG_GRADIENT,
            true
        );
        $crate::arch::many::many_entry!(
            $feature,
            $token,
            p2p_helmholtz_many_f64_real,
            f64,
            helmholtz,
            1,
            false,
            HELMHOLTZ_VG,
            false
        );
        $crate::arch::many::many_entry!(
            $feature,
            $token,
            p2p_helmholtz_many_f64_real_gradient,
            f64,
            helmholtz,
            1,
            false,
            HELMHOLTZ_VG_GRADIENT,
            true
        );
        $crate::arch::many::many_entry!(
            $feature,
            $token,
            p2p_helmholtz_many_f64_real_damped,
            f64,
            helmholtz,
            1,
            true,
            HELMHOLTZ_VG,
            false
        );
        $crate::arch::many::many_entry!(
            $feature,
            $token,
            p2p_helmholtz_many_f64_real_damped_gradient,
            f64,
            helmholtz,
            1,
            true,
            HELMHOLTZ_VG_GRADIENT,
            true
        );
        $crate::arch::many::many_entry!(
            $feature,
            $token,
            p2p_helmholtz_many_f64_complex,
            f64,
            helmholtz,
            2,
            false,
            HELMHOLTZ_VG,
            false
        );
        $crate::arch::many::many_entry!(
            $feature,
            $token,
            p2p_helmholtz_many_f64_complex_gradient,
            f64,
            helmholtz,
            2,
            false,
            HELMHOLTZ_VG_GRADIENT,
            true
        );
        $crate::arch::many::many_entry!(
            $feature,
            $token,
            p2p_helmholtz_many_f64_complex_damped,
            f64,
            helmholtz,
            2,
            true,
            HELMHOLTZ_VG,
            false
        );
        $crate::arch::many::many_entry!(
            $feature,
            $token,
            p2p_helmholtz_many_f64_complex_damped_gradient,
            f64,
            helmholtz,
            2,
            true,
            HELMHOLTZ_VG_GRADIENT,
            true
        );
        $crate::arch::many::many_entry!(
            $feature,
            $token,
            p2p_yukawa_many_f64_potential,
            f64,
            yukawa,
            YUKAWA_VG,
            false
        );
        $crate::arch::many::many_entry!(
            $feature,
            $token,
            p2p_yukawa_many_f64_gradient,
            f64,
            yukawa,
            YUKAWA_VG_GRADIENT,
            true
        );

        /// Helmholtz P2P of several charge vectors on this ISA in f32: the entry point of the
        /// charges (`complex`: Re q and Im q per source and vector), the damping (Im k > 0) and
        /// the gradients, with lengths and k checked by the caller.
        #[target_feature(enable = $feature)]
        #[expect(
            clippy::too_many_arguments,
            reason = "the shape of `P2pKernel::evaluate_helmholtz_many`"
        )]
        pub(crate) fn p2p_helmholtz_many_f32(
            re_k: f32,
            im_k: f32,
            complex: bool,
            sources: &[[f32; 3]],
            charges: &[f32],
            m: usize,
            targets: &[[f32; 3]],
            potential: &mut [f32],
            gradient: Option<&mut [[f32; 3]]>,
        ) {
            let (k, x, q, y, p) = (re_k, sources, charges, targets, potential);
            match (complex, im_k > 0.0, gradient) {
                (false, false, None) => {
                    p2p_helmholtz_many_f32_real(k, im_k, x, q, m, y, p, &mut [])
                }
                (false, false, Some(g)) => {
                    p2p_helmholtz_many_f32_real_gradient(k, im_k, x, q, m, y, p, g)
                }
                (false, true, None) => {
                    p2p_helmholtz_many_f32_real_damped(k, im_k, x, q, m, y, p, &mut [])
                }
                (false, true, Some(g)) => {
                    p2p_helmholtz_many_f32_real_damped_gradient(k, im_k, x, q, m, y, p, g)
                }
                (true, false, None) => {
                    p2p_helmholtz_many_f32_complex(k, im_k, x, q, m, y, p, &mut [])
                }
                (true, false, Some(g)) => {
                    p2p_helmholtz_many_f32_complex_gradient(k, im_k, x, q, m, y, p, g)
                }
                (true, true, None) => {
                    p2p_helmholtz_many_f32_complex_damped(k, im_k, x, q, m, y, p, &mut [])
                }
                (true, true, Some(g)) => {
                    p2p_helmholtz_many_f32_complex_damped_gradient(k, im_k, x, q, m, y, p, g)
                }
            }
        }

        /// Yukawa P2P of several real charge columns on this ISA in f32, with lengths and
        /// κ ≥ 0 checked by the caller.
        #[target_feature(enable = $feature)]
        pub(crate) fn p2p_yukawa_many_f32(
            kappa: f32,
            sources: &[[f32; 3]],
            charges: &[f32],
            m: usize,
            targets: &[[f32; 3]],
            potential: &mut [f32],
            gradient: Option<&mut [[f32; 3]]>,
        ) {
            let (x, q, y, p) = (sources, charges, targets, potential);
            match gradient {
                None => p2p_yukawa_many_f32_potential(kappa, x, q, m, y, p, &mut []),
                Some(g) => p2p_yukawa_many_f32_gradient(kappa, x, q, m, y, p, g),
            }
        }

        /// Helmholtz P2P of several charge vectors on this ISA in f64: the entry point of the
        /// charges (`complex`: Re q and Im q per source and vector), the damping (Im k > 0) and
        /// the gradients, with lengths and k checked by the caller.
        #[target_feature(enable = $feature)]
        #[expect(
            clippy::too_many_arguments,
            reason = "the shape of `P2pKernel::evaluate_helmholtz_many`"
        )]
        pub(crate) fn p2p_helmholtz_many_f64(
            re_k: f64,
            im_k: f64,
            complex: bool,
            sources: &[[f64; 3]],
            charges: &[f64],
            m: usize,
            targets: &[[f64; 3]],
            potential: &mut [f64],
            gradient: Option<&mut [[f64; 3]]>,
        ) {
            let (k, x, q, y, p) = (re_k, sources, charges, targets, potential);
            match (complex, im_k > 0.0, gradient) {
                (false, false, None) => {
                    p2p_helmholtz_many_f64_real(k, im_k, x, q, m, y, p, &mut [])
                }
                (false, false, Some(g)) => {
                    p2p_helmholtz_many_f64_real_gradient(k, im_k, x, q, m, y, p, g)
                }
                (false, true, None) => {
                    p2p_helmholtz_many_f64_real_damped(k, im_k, x, q, m, y, p, &mut [])
                }
                (false, true, Some(g)) => {
                    p2p_helmholtz_many_f64_real_damped_gradient(k, im_k, x, q, m, y, p, g)
                }
                (true, false, None) => {
                    p2p_helmholtz_many_f64_complex(k, im_k, x, q, m, y, p, &mut [])
                }
                (true, false, Some(g)) => {
                    p2p_helmholtz_many_f64_complex_gradient(k, im_k, x, q, m, y, p, g)
                }
                (true, true, None) => {
                    p2p_helmholtz_many_f64_complex_damped(k, im_k, x, q, m, y, p, &mut [])
                }
                (true, true, Some(g)) => {
                    p2p_helmholtz_many_f64_complex_damped_gradient(k, im_k, x, q, m, y, p, g)
                }
            }
        }

        /// Yukawa P2P of several real charge columns on this ISA in f64, with lengths and
        /// κ ≥ 0 checked by the caller.
        #[target_feature(enable = $feature)]
        pub(crate) fn p2p_yukawa_many_f64(
            kappa: f64,
            sources: &[[f64; 3]],
            charges: &[f64],
            m: usize,
            targets: &[[f64; 3]],
            potential: &mut [f64],
            gradient: Option<&mut [[f64; 3]]>,
        ) {
            let (x, q, y, p) = (sources, charges, targets, potential);
            match gradient {
                None => p2p_yukawa_many_f64_potential(kappa, x, q, m, y, p, &mut []),
                Some(g) => p2p_yukawa_many_f64_gradient(kappa, x, q, m, y, p, g),
            }
        }
    };
}

pub(crate) use helmholtz_many_entries;
