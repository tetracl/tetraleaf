//! The entry points of the Helmholtz family's dipole P2P (Helmholtz CH9.0c1; design §4.13),
//! generated once for each vector ISA by [`helmholtz_dipole_entries`].
//!
//! Each entry point is a `#[target_feature]` function of its ISA, `#[inline(never)]` so that
//! the dispatch stays one call and the inlining check (crate documentation) finds it by name:
//! [`p2p::p2p_skeleton`](super::p2p::p2p_skeleton) with
//! [`HelmholtzDipole`](super::p2p::HelmholtzDipole) (16 per ISA: precision, moments, damping,
//! output) or [`YukawaDipole`](super::p2p::YukawaDipole) (4 per ISA: precision, output), one
//! target vector per block (the ISA's `HELMHOLTZ_K`). The choice among them, by the moments,
//! the damping and the gradients, is made once per call by the `select` functions.

/// One dipole entry point: `$name` for the ISA token `$token` with the features `$feature`,
/// the precision `$t`, and either the Helmholtz pair arithmetic with `$qp` moment planes and
/// damping `$damped`, or Yukawa's; `$g` with gradients. `gradient` is ignored without them.
macro_rules! dipole_entry {
    ($feature:literal, $token:ident, $name:ident, $t:ty, helmholtz, $qp:literal, $damped:literal, $g:literal) => {
        /// A Helmholtz dipole P2P entry point (`arch::dipoles`): the precision, moments,
        /// damping and output of its name, with lengths and k checked by the caller;
        /// `potential` (and `gradient`) hold the real plane, then the imaginary one.
        #[target_feature(enable = $feature)]
        #[inline(never)]
        pub(crate) fn $name(
            re_k: $t,
            im_k: $t,
            sources: &[[$t; 3]],
            moments: &[$t],
            targets: &[[$t; 3]],
            potential: &mut [$t],
            gradient: &mut [[$t; 3]],
        ) {
            // SAFETY: this function enables the ISA's features, so it runs only on a CPU
            // with them: a call from outside such a context is `unsafe` and asserts it.
            let s = unsafe { $token::new_unchecked() };
            $crate::arch::p2p::p2p_skeleton::<$t, $token, _, $qp, 2, HELMHOLTZ_K, $g>(
                s,
                $crate::arch::p2p::HelmholtzDipole::<_, $damped>::new(s, re_k, im_k),
                sources,
                moments.as_chunks::<$qp>().0,
                targets,
                potential,
                gradient,
            );
        }
    };
    ($feature:literal, $token:ident, $name:ident, $t:ty, yukawa, $g:literal) => {
        /// A Yukawa dipole P2P entry point (`arch::dipoles`): the precision and output of its
        /// name, with lengths and κ ≥ 0 checked by the caller.
        #[target_feature(enable = $feature)]
        #[inline(never)]
        pub(crate) fn $name(
            kappa: $t,
            sources: &[[$t; 3]],
            moments: &[$t],
            targets: &[[$t; 3]],
            potential: &mut [$t],
            gradient: &mut [[$t; 3]],
        ) {
            // SAFETY: as for the Helmholtz entry points.
            let s = unsafe { $token::new_unchecked() };
            $crate::arch::p2p::p2p_skeleton::<$t, $token, _, 3, 1, HELMHOLTZ_K, $g>(
                s,
                $crate::arch::p2p::YukawaDipole::new(s, kappa),
                sources,
                moments.as_chunks::<3>().0,
                targets,
                potential,
                gradient,
            );
        }
    };
}

pub(crate) use dipole_entry;

/// The choice among one precision's Helmholtz dipole entry points (`$e`: real, real damped,
/// complex, complex damped; each potential only, then with gradients), once per call.
macro_rules! dipole_select {
    (
        $feature:literal,
        $name:ident,
        $t:ty,
        [$rp:ident, $rg:ident, $rdp:ident, $rdg:ident, $cp:ident, $cg:ident, $cdp:ident, $cdg:ident $(,)?]
    ) => {
        /// Helmholtz dipole P2P on this ISA in the precision of its name: the entry point of
        /// the moments (`complex`: six values per source, else three), the damping
        /// (Im k > 0) and the gradients, with lengths and k checked by the caller.
        #[target_feature(enable = $feature)]
        #[expect(
            clippy::too_many_arguments,
            reason = "the shape of `P2pKernel::evaluate_helmholtz_dipoles`"
        )]
        pub(crate) fn $name(
            re_k: $t,
            im_k: $t,
            complex: bool,
            sources: &[[$t; 3]],
            moments: &[$t],
            targets: &[[$t; 3]],
            potential: &mut [$t],
            gradient: Option<&mut [[$t; 3]]>,
        ) {
            let (k, x, d, y, p) = (re_k, sources, moments, targets, potential);
            match (complex, im_k > 0.0, gradient) {
                (false, false, None) => $rp(k, im_k, x, d, y, p, &mut []),
                (false, false, Some(g)) => $rg(k, im_k, x, d, y, p, g),
                (false, true, None) => $rdp(k, im_k, x, d, y, p, &mut []),
                (false, true, Some(g)) => $rdg(k, im_k, x, d, y, p, g),
                (true, false, None) => $cp(k, im_k, x, d, y, p, &mut []),
                (true, false, Some(g)) => $cg(k, im_k, x, d, y, p, g),
                (true, true, None) => $cdp(k, im_k, x, d, y, p, &mut []),
                (true, true, Some(g)) => $cdg(k, im_k, x, d, y, p, g),
            }
        }
    };
}

pub(crate) use dipole_select;

/// Every Helmholtz-family dipole entry point of one vector ISA (`$token`, with the target
/// features `$feature`), and the choice among them per precision:
/// `p2p_helmholtz_dipoles_f32` and `_f64` (the Helmholtz ones) and `p2p_yukawa_dipoles_f32`
/// and `_f64` (Yukawa's). The invoking module defines `HELMHOLTZ_K`.
macro_rules! helmholtz_dipole_entries {
    ($feature:literal, $token:ident) => {
        $crate::arch::dipoles::dipole_entry!(
            $feature,
            $token,
            p2p_helmholtz_dipoles_f32_real,
            f32,
            helmholtz,
            3,
            false,
            false
        );
        $crate::arch::dipoles::dipole_entry!(
            $feature,
            $token,
            p2p_helmholtz_dipoles_f32_real_gradient,
            f32,
            helmholtz,
            3,
            false,
            true
        );
        $crate::arch::dipoles::dipole_entry!(
            $feature,
            $token,
            p2p_helmholtz_dipoles_f32_real_damped,
            f32,
            helmholtz,
            3,
            true,
            false
        );
        $crate::arch::dipoles::dipole_entry!(
            $feature,
            $token,
            p2p_helmholtz_dipoles_f32_real_damped_gradient,
            f32,
            helmholtz,
            3,
            true,
            true
        );
        $crate::arch::dipoles::dipole_entry!(
            $feature,
            $token,
            p2p_helmholtz_dipoles_f32_complex,
            f32,
            helmholtz,
            6,
            false,
            false
        );
        $crate::arch::dipoles::dipole_entry!(
            $feature,
            $token,
            p2p_helmholtz_dipoles_f32_complex_gradient,
            f32,
            helmholtz,
            6,
            false,
            true
        );
        $crate::arch::dipoles::dipole_entry!(
            $feature,
            $token,
            p2p_helmholtz_dipoles_f32_complex_damped,
            f32,
            helmholtz,
            6,
            true,
            false
        );
        $crate::arch::dipoles::dipole_entry!(
            $feature,
            $token,
            p2p_helmholtz_dipoles_f32_complex_damped_gradient,
            f32,
            helmholtz,
            6,
            true,
            true
        );
        $crate::arch::dipoles::dipole_entry!(
            $feature,
            $token,
            p2p_helmholtz_dipoles_f64_real,
            f64,
            helmholtz,
            3,
            false,
            false
        );
        $crate::arch::dipoles::dipole_entry!(
            $feature,
            $token,
            p2p_helmholtz_dipoles_f64_real_gradient,
            f64,
            helmholtz,
            3,
            false,
            true
        );
        $crate::arch::dipoles::dipole_entry!(
            $feature,
            $token,
            p2p_helmholtz_dipoles_f64_real_damped,
            f64,
            helmholtz,
            3,
            true,
            false
        );
        $crate::arch::dipoles::dipole_entry!(
            $feature,
            $token,
            p2p_helmholtz_dipoles_f64_real_damped_gradient,
            f64,
            helmholtz,
            3,
            true,
            true
        );
        $crate::arch::dipoles::dipole_entry!(
            $feature,
            $token,
            p2p_helmholtz_dipoles_f64_complex,
            f64,
            helmholtz,
            6,
            false,
            false
        );
        $crate::arch::dipoles::dipole_entry!(
            $feature,
            $token,
            p2p_helmholtz_dipoles_f64_complex_gradient,
            f64,
            helmholtz,
            6,
            false,
            true
        );
        $crate::arch::dipoles::dipole_entry!(
            $feature,
            $token,
            p2p_helmholtz_dipoles_f64_complex_damped,
            f64,
            helmholtz,
            6,
            true,
            false
        );
        $crate::arch::dipoles::dipole_entry!(
            $feature,
            $token,
            p2p_helmholtz_dipoles_f64_complex_damped_gradient,
            f64,
            helmholtz,
            6,
            true,
            true
        );
        $crate::arch::dipoles::dipole_entry!(
            $feature,
            $token,
            p2p_yukawa_dipoles_f32_potential,
            f32,
            yukawa,
            false
        );
        $crate::arch::dipoles::dipole_entry!(
            $feature,
            $token,
            p2p_yukawa_dipoles_f32_gradient,
            f32,
            yukawa,
            true
        );
        $crate::arch::dipoles::dipole_entry!(
            $feature,
            $token,
            p2p_yukawa_dipoles_f64_potential,
            f64,
            yukawa,
            false
        );
        $crate::arch::dipoles::dipole_entry!(
            $feature,
            $token,
            p2p_yukawa_dipoles_f64_gradient,
            f64,
            yukawa,
            true
        );
        $crate::arch::dipoles::dipole_select!(
            $feature,
            p2p_helmholtz_dipoles_f32,
            f32,
            [
                p2p_helmholtz_dipoles_f32_real,
                p2p_helmholtz_dipoles_f32_real_gradient,
                p2p_helmholtz_dipoles_f32_real_damped,
                p2p_helmholtz_dipoles_f32_real_damped_gradient,
                p2p_helmholtz_dipoles_f32_complex,
                p2p_helmholtz_dipoles_f32_complex_gradient,
                p2p_helmholtz_dipoles_f32_complex_damped,
                p2p_helmholtz_dipoles_f32_complex_damped_gradient,
            ]
        );
        $crate::arch::dipoles::dipole_select!(
            $feature,
            p2p_helmholtz_dipoles_f64,
            f64,
            [
                p2p_helmholtz_dipoles_f64_real,
                p2p_helmholtz_dipoles_f64_real_gradient,
                p2p_helmholtz_dipoles_f64_real_damped,
                p2p_helmholtz_dipoles_f64_real_damped_gradient,
                p2p_helmholtz_dipoles_f64_complex,
                p2p_helmholtz_dipoles_f64_complex_gradient,
                p2p_helmholtz_dipoles_f64_complex_damped,
                p2p_helmholtz_dipoles_f64_complex_damped_gradient,
            ]
        );

        /// Yukawa dipole P2P on this ISA in f32, with lengths and κ ≥ 0 checked by the
        /// caller.
        #[target_feature(enable = $feature)]
        pub(crate) fn p2p_yukawa_dipoles_f32(
            kappa: f32,
            sources: &[[f32; 3]],
            moments: &[f32],
            targets: &[[f32; 3]],
            potential: &mut [f32],
            gradient: Option<&mut [[f32; 3]]>,
        ) {
            match gradient {
                None => p2p_yukawa_dipoles_f32_potential(
                    kappa,
                    sources,
                    moments,
                    targets,
                    potential,
                    &mut [],
                ),
                Some(g) => {
                    p2p_yukawa_dipoles_f32_gradient(kappa, sources, moments, targets, potential, g)
                }
            }
        }

        /// Yukawa dipole P2P on this ISA in f64, with lengths and κ ≥ 0 checked by the
        /// caller.
        #[target_feature(enable = $feature)]
        pub(crate) fn p2p_yukawa_dipoles_f64(
            kappa: f64,
            sources: &[[f64; 3]],
            moments: &[f64],
            targets: &[[f64; 3]],
            potential: &mut [f64],
            gradient: Option<&mut [[f64; 3]]>,
        ) {
            match gradient {
                None => p2p_yukawa_dipoles_f64_potential(
                    kappa,
                    sources,
                    moments,
                    targets,
                    potential,
                    &mut [],
                ),
                Some(g) => {
                    p2p_yukawa_dipoles_f64_gradient(kappa, sources, moments, targets, potential, g)
                }
            }
        }
    };
}

pub(crate) use helmholtz_dipole_entries;
