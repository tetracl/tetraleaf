//! Leaf operators of the Helmholtz family: P2M and P2L form a box's expansions from point
//! charges, L2P and M2P evaluate them at targets (CONVENTIONS §3.15, "Radial functions
//! and scaling" and "Storage").
//!
//! # Expansions
//!
//! About a box centre c, with v = x − c and ρⱼ = yⱼ − c in the units of the points, a
//! multipole represents φ̃(x) = 4π ik Σₙ,ₘ Mₙᵐ hₙ(k|v|) Yₙᵐ(v̂) outside the box's sphere
//! and a local φ̃(x) = Σₙ,ₘ Lₙᵐ jₙ(k|v|) Yₙᵐ(v̂) inside it, n ≤ p, with the real
//! orthonormal harmonics Yₙᵐ of §3.15 ([`tetraleaf_math::orthonormal::harmonics`]) and
//! hₙ = hₙ⁽¹⁾. The coefficients are stored with the [`Level`]'s power scale s and damping
//! exponent β, M̂ = e^{−β} M / sⁿ and L̂ = e^β L sⁿ, and each operator applies only the
//! scaled radial functions of [`tetraleaf_math::radial`] and a non-positive exponent:
//!
//! ```text
//! P2M   M̂ₙᵐ += Σⱼ qⱼ ĵₙ(kρⱼ) e^{Im(k)ρⱼ − β} Yₙᵐ(ρ̂ⱼ)            ρⱼ ≤ a
//! L2P   φ̃   += Σ L̂ₙᵐ ĵₙ(k|v|) e^{Im(k)|v| − β} Yₙᵐ(v̂)          |v| ≤ a
//! P2L   L̂ₙᵐ += 4π ik Σⱼ qⱼ ĥₙ(kρⱼ) e^{β − Im(k)ρⱼ} Yₙᵐ(ρ̂ⱼ)       ρⱼ > a
//! M2P   φ̃   += 4π ik Σ M̂ₙᵐ ĥₙ(k|v|) e^{β − Im(k)|v|} Yₙᵐ(v̂)     |v| > a
//! ```
//!
//! with a the level's circumradius. The factor 4π ik is applied by P2L and M2P, the two
//! leaf operators where a contribution crosses from a singular to a regular
//! representation (§3.15, "Where the factors go"); none applies 1/(4π). A complex charge
//! enters as it is: the harmonics are real and never conjugated.
//!
//! The gradient with respect to x is that of the sum: for f(|v|) Yₙᵐ(v̂),
//! f′ Yₙᵐ r̂ + (f/|v|)(∂θ Yₙᵐ θ̂ + (1/sin θ) ∂φ Yₙᵐ φ̂), with f′ = k ĵₙ′ (the radial
//! derivatives of [`tetraleaf_math::radial`]) and the angular derivatives of
//! [`tetraleaf_math::orthonormal::harmonics_derivatives`]. At the centre of a local
//! (|v| = 0) the tangential factor takes its limit, k/(3s) for n = 1 and 0 otherwise.
//!
//! # Storage
//!
//! The complex path ([`p2m`], [`p2l`], [`l2p`], [`m2p`]) serves any k of the [`Level`] and
//! complex charges. A complex expansion is two real planes of (p + 1)² in the layout
//! idx(n, m) of §3.6, the real parts then the imaginary parts. For real k and real charges
//! the multipole is real (§3.15's storage table): [`p2m`] leaves its imaginary plane at
//! exactly zero.
//!
//! Yukawa's real path ([`p2m_yukawa`], [`p2l_yukawa`], [`l2p_yukawa`], [`m2p_yukawa`])
//! needs k = iκ and real charges. It stores M̂^Y = i⁻ⁿ M̂ and L̂^Y = iⁿ L̂, (p + 1)² reals,
//! with î, k̂ in place of ĵ, ĥ and 4πκ in place of 4π ik:
//!
//! ```text
//! P2M   M̂ᵞₙᵐ += Σⱼ qⱼ îₙ(κρⱼ) e^{κρⱼ − β} Yₙᵐ(ρ̂ⱼ)
//! L2P   φ̃    += Σ L̂ᵞₙᵐ îₙ(κ|v|) e^{κ|v| − β} Yₙᵐ(v̂)
//! P2L   L̂ᵞₙᵐ += 4πκ Σⱼ qⱼ k̂ₙ(κρⱼ) e^{β − κρⱼ} Yₙᵐ(ρ̂ⱼ)
//! M2P   φ̃    += 4πκ Σ M̂ᵞₙᵐ k̂ₙ(κ|v|) e^{β − κ|v|} Yₙᵐ(v̂)
//! ```
//!
//! A complex charge vector on the Yukawa path is two real vectors.
//!
//! # Dipole sources
//!
//! [`p2m_dipoles`] and [`p2l_dipoles`] (Helmholtz CH9.0a), and their Yukawa forms
//! [`p2m_dipoles_yukawa`] and [`p2l_dipoles_yukawa`], form the expansions of point dipoles,
//! CONVENTIONS §3.15, "Dipole sources": the moment d ∈ ℂ³ (real on the Yukawa path) of a
//! source at y gives the potential d · ∇_y e^{ik|x−y|}/|x − y|, and its coefficients are the
//! directional derivatives in ρ = y − c of the charge operators' basis functions,
//!
//! ```text
//! P2M   M̂ₙᵐ += Σⱼ e^{Im(k)ρⱼ − β} dⱼ · ∇̂(ĵₙ(kρ) Yₙᵐ(ρ̂))(ρⱼ)            ρⱼ ≤ a
//! P2L   L̂ₙᵐ += 4π ik Σⱼ e^{β − Im(k)ρⱼ} dⱼ · ∇̂(ĥₙ(kρ) Yₙᵐ(ρ̂))(ρⱼ)       ρⱼ > a
//! ```
//!
//! where ∇̂ holds the exponential, the scale and the damping constant, as the gradients of
//! L2P and M2P do: ∇̂(f̂ₙ Yₙᵐ] = k f̂ₙ′ Yₙᵐ ρ̂ + (f̂ₙ/ρ)(∂θ Yₙᵐ θ̂ + (1/sin θ) ∂φ Yₙᵐ φ̂).
//! The moments are passed in the units of the points, as the points are (the reference
//! works in them; §3.15's "Level units" has d/r on a level). A moment enters as it is,
//! never conjugated, and degree 0 is not zero for k ≠ 0. L2P and M2P evaluate the result
//! unchanged, and so do the translations; for charges and dipoles at the same points, the
//! charge and the dipole operator add into the same expansion. Yukawa's real forms take
//! î, k̂ and 4πκ, as for charges.
//!
//! # Tested range
//!
//! `tests/helmholtz/` checks the operators in f64 for P2M sources and L2P targets in the
//! box (its corners and centre included, ρ ≤ a) and P2L sources and M2P targets at
//! |ρ| = 2.5 a, for |k| a from 10⁻⁶ to 100 (Im(k) a to 100 in the series), Yukawa against
//! the complex path to κ a = 300, and finiteness at Im(k) a = 1000 with P2L sources and
//! M2P targets at 1.5 a. The dipole operators (CH9.0a) are tested on the same sides of
//! the sphere, the centre and the corners included, for |k| a from 10⁻⁶ to 100. Outside the
//! sphere's side of each operator the
//! applied exponent is positive and the result is not guaranteed. f32 is checked at
//! p = 8 and s = 1 only (CONVENTIONS §3.15 reserves it).
//!
//! # Panics
//!
//! Every operator panics if the workspace was built for a smaller degree than `p`, if the
//! frame's radius is not the level's half-width, if a coefficient slice does not have
//! length 2(p + 1)² (complex path) or (p + 1)² (Yukawa path), if paired slices differ in
//! length, and the Yukawa operators if the level is not Yukawa. [`p2l`], [`m2p`] and their
//! Yukawa forms panic for a point at the centre.
//!
//! # Example
//!
//! ```
//! use tetraleaf_math::Complex;
//! use tetraleaf_ref::Frame;
//! use tetraleaf_ref::helmholtz::{Level, Workspace, leaf, p2p};
//!
//! let p = 20;
//! let k = Complex::new(2.0, 0.5);
//! let level = Level::new(k, 0.5);
//! let frame = Frame::new([0.0; 3], 0.5);
//! let mut ws = Workspace::new(p);
//!
//! let sources = [[0.1, -0.2, 0.3], [-0.4, 0.2, 0.1]];
//! let charges = [Complex::new(1.0, 0.5), Complex::new(-0.5, 0.0)];
//! let mut multipole = vec![0.0; 2 * (p + 1) * (p + 1)];
//! leaf::p2m(p, &level, &frame, &sources, &charges, &mut ws, &mut multipole);
//!
//! let targets = [[3.0, 0.5, -1.0]];
//! let mut potential = [Complex::new(0.0, 0.0)];
//! leaf::m2p(p, &level, &frame, &multipole, &targets, &mut ws, &mut potential, None);
//!
//! let mut exact = [Complex::new(0.0, 0.0)];
//! p2p::direct_sum(k, &sources, &charges, &targets, &mut exact, None);
//! assert!((potential[0] - exact[0]).norm() < 1e-10 * exact[0].norm());
//! ```

use core::ops::{Add, Mul};

use num_traits::Zero;
use tetraleaf_math::orthonormal::{DerivativeScratch, harmonics, harmonics_derivatives};
use tetraleaf_math::radial::{bessel_j, hankel_h, modified_i, modified_k};
use tetraleaf_math::{Complex, Layout, RealScalar};

use super::workspace::Buffers;
use super::{Level, Workspace};
use crate::Frame;
use crate::p2p::check_pair;

/// P2M: adds the stored multipole coefficients of complex point charges to `multipole`,
/// M̂ₙᵐ += Σⱼ qⱼ ĵₙ(kρⱼ) e^{Im(k)ρⱼ − β} Yₙᵐ(ρ̂ⱼ) (module documentation).
///
/// `multipole` holds 2(p + 1)² reals, the real plane then the imaginary plane. Each
/// source is added in turn, degree by degree.
///
/// # Panics
///
/// If `ws.p() < p`, `frame.radius != level.half_width()`, `multipole.len() != 2(p + 1)²`
/// or `sources.len() != charges.len()`.
pub fn p2m<T: RealScalar>(
    p: usize,
    level: &Level<T>,
    frame: &Frame<T>,
    sources: &[[T; 3]],
    charges: &[Complex<T>],
    ws: &mut Workspace<T>,
    multipole: &mut [T],
) {
    check_frame(level, frame);
    check_coefficients(p, multipole, 2, "multipole");
    check_pair(sources.len(), charges.len(), "sources", "charges");
    let buffers = ws.buffers(p);
    let k = level.k();
    let (re, im) = multipole.split_at_mut(multipole.len() / 2);
    for (&y, &q) in sources.iter().zip(charges) {
        let rho = offset(frame, y);
        let r = Polar::of(rho).r;
        bessel_j(k * r, level.scale(), buffers.radial, None);
        harmonics(p, rho, buffers.harmonics);
        let e = (k.im * r - level.damping()).exp();
        form(p, q * e, buffers.radial, buffers.harmonics, |i, w| {
            re[i] = re[i] + w.re;
            im[i] = im[i] + w.im;
        });
    }
}

/// P2L: adds the stored local coefficients of complex point charges to `local`,
/// L̂ₙᵐ += 4π ik Σⱼ qⱼ ĥₙ(kρⱼ) e^{β − Im(k)ρⱼ} Yₙᵐ(ρ̂ⱼ) (module documentation).
///
/// `local` holds 2(p + 1)² reals, the real plane then the imaginary plane. Each source is
/// added in turn, degree by degree.
///
/// # Panics
///
/// As [`p2m`], with `local` for `multipole`, and for a source at the centre.
pub fn p2l<T: RealScalar>(
    p: usize,
    level: &Level<T>,
    frame: &Frame<T>,
    sources: &[[T; 3]],
    charges: &[Complex<T>],
    ws: &mut Workspace<T>,
    local: &mut [T],
) {
    check_frame(level, frame);
    check_coefficients(p, local, 2, "local");
    check_pair(sources.len(), charges.len(), "sources", "charges");
    let buffers = ws.buffers(p);
    let k = level.k();
    let factor = four_pi_ik(k);
    let (re, im) = local.split_at_mut(local.len() / 2);
    for (&y, &q) in sources.iter().zip(charges) {
        let rho = offset(frame, y);
        let r = Polar::of(rho).r;
        hankel_h(k * r, level.scale(), buffers.radial, None);
        harmonics(p, rho, buffers.harmonics);
        let e = (level.damping() - k.im * r).exp();
        form(
            p,
            factor * q * e,
            buffers.radial,
            buffers.harmonics,
            |i, w| {
                re[i] = re[i] + w.re;
                im[i] = im[i] + w.im;
            },
        );
    }
}

/// L2P: adds the potential of a stored complex local expansion, and optionally its
/// gradient, at each target, φ̃ += Σ L̂ₙᵐ ĵₙ(k|v|) e^{Im(k)|v| − β} Yₙᵐ(v̂) (module
/// documentation). `gradient`, if given, holds ∂x, ∂y, ∂z per target.
///
/// # Panics
///
/// If `ws.p() < p`, `frame.radius != level.half_width()`, `local.len() != 2(p + 1)²`,
/// `potential.len() != targets.len()` or a given `gradient` has another length.
#[allow(clippy::too_many_arguments)]
pub fn l2p<T: RealScalar>(
    p: usize,
    level: &Level<T>,
    frame: &Frame<T>,
    local: &[T],
    targets: &[[T; 3]],
    ws: &mut Workspace<T>,
    potential: &mut [Complex<T>],
    gradient: Option<&mut [[Complex<T>; 3]]>,
) {
    check_frame(level, frame);
    check_coefficients(p, local, 2, "local");
    check_targets(targets.len(), potential.len(), gradient.as_deref());
    let mut buffers = ws.buffers(p);
    let k = level.k();
    let (re, im) = local.split_at(local.len() / 2);
    let coefficient = |i: usize| Complex::new(re[i], im[i]);
    // The tangential factor's limit at the centre, k ĵ₁(z)/z → k/(3s).
    let at_centre = k * (T::one() / (T::from_f64(3.0) * level.scale()));
    for_each_target(targets, potential, gradient, |request, x| {
        let v = offset(frame, x);
        let polar = Polar::of(v);
        let z = k * polar.r;
        let e = (k.im * polar.r - level.damping()).exp();
        let with_gradient = request.gradient;
        bessel_j(
            z,
            level.scale(),
            buffers.radial,
            with_gradient.then_some(&mut *buffers.radial_derivative),
        );
        let (phi, grad) = evaluate(
            p,
            v,
            &polar,
            &coefficient,
            &mut buffers.as_complex(),
            k,
            at_centre,
            with_gradient,
        );
        (phi * e, grad.map(|g| g.map(|c| c * e)))
    });
}

/// M2P: adds the potential of a stored complex multipole expansion, and optionally its
/// gradient, at each target, φ̃ += 4π ik Σ M̂ₙᵐ ĥₙ(k|v|) e^{β − Im(k)|v|} Yₙᵐ(v̂) (module
/// documentation). `gradient`, if given, holds ∂x, ∂y, ∂z per target.
///
/// # Panics
///
/// As [`l2p`], with `multipole` for `local`, and for a target at the centre.
#[allow(clippy::too_many_arguments)]
pub fn m2p<T: RealScalar>(
    p: usize,
    level: &Level<T>,
    frame: &Frame<T>,
    multipole: &[T],
    targets: &[[T; 3]],
    ws: &mut Workspace<T>,
    potential: &mut [Complex<T>],
    gradient: Option<&mut [[Complex<T>; 3]]>,
) {
    check_frame(level, frame);
    check_coefficients(p, multipole, 2, "multipole");
    check_targets(targets.len(), potential.len(), gradient.as_deref());
    let mut buffers = ws.buffers(p);
    let k = level.k();
    let factor = four_pi_ik(k);
    let (re, im) = multipole.split_at(multipole.len() / 2);
    let coefficient = |i: usize| Complex::new(re[i], im[i]);
    for_each_target(targets, potential, gradient, |request, x| {
        let v = offset(frame, x);
        let polar = Polar::of(v);
        let z = k * polar.r;
        let e = (level.damping() - k.im * polar.r).exp();
        let with_gradient = request.gradient;
        hankel_h(
            z,
            level.scale(),
            buffers.radial,
            with_gradient.then_some(&mut *buffers.radial_derivative),
        );
        let zero = Complex::zero();
        let (phi, grad) = evaluate(
            p,
            v,
            &polar,
            &coefficient,
            &mut buffers.as_complex(),
            k,
            zero,
            with_gradient,
        );
        let scale = factor * e;
        (phi * scale, grad.map(|g| g.map(|c| c * scale)))
    });
}

/// Yukawa P2M: adds M̂ᵞₙᵐ += Σⱼ qⱼ îₙ(κρⱼ) e^{κρⱼ − β} Yₙᵐ(ρ̂ⱼ) for real charges at a Yukawa
/// level, k = iκ (module documentation, "Storage"). `multipole` holds (p + 1)² reals.
///
/// # Panics
///
/// If the level is not Yukawa, `ws.p() < p`, `frame.radius != level.half_width()`,
/// `multipole.len() != (p + 1)²` or `sources.len() != charges.len()`.
pub fn p2m_yukawa<T: RealScalar>(
    p: usize,
    level: &Level<T>,
    frame: &Frame<T>,
    sources: &[[T; 3]],
    charges: &[T],
    ws: &mut Workspace<T>,
    multipole: &mut [T],
) {
    let kappa = check_yukawa(level);
    check_frame(level, frame);
    check_coefficients(p, multipole, 1, "multipole");
    check_pair(sources.len(), charges.len(), "sources", "charges");
    let buffers = ws.buffers(p);
    for (&y, &q) in sources.iter().zip(charges) {
        let rho = offset(frame, y);
        let r = Polar::of(rho).r;
        modified_i(kappa * r, level.scale(), buffers.real, None);
        harmonics(p, rho, buffers.harmonics);
        let e = (kappa * r - level.damping()).exp();
        form(p, q * e, buffers.real, buffers.harmonics, |i, w| {
            multipole[i] = multipole[i] + w;
        });
    }
}

/// Yukawa P2L: adds L̂ᵞₙᵐ += 4πκ Σⱼ qⱼ k̂ₙ(κρⱼ) e^{β − κρⱼ} Yₙᵐ(ρ̂ⱼ) for real charges at a
/// Yukawa level (module documentation, "Storage"). `local` holds (p + 1)² reals.
///
/// # Panics
///
/// As [`p2m_yukawa`], with `local` for `multipole`, and for a source at the centre.
pub fn p2l_yukawa<T: RealScalar>(
    p: usize,
    level: &Level<T>,
    frame: &Frame<T>,
    sources: &[[T; 3]],
    charges: &[T],
    ws: &mut Workspace<T>,
    local: &mut [T],
) {
    let kappa = check_yukawa(level);
    check_frame(level, frame);
    check_coefficients(p, local, 1, "local");
    check_pair(sources.len(), charges.len(), "sources", "charges");
    let buffers = ws.buffers(p);
    let factor = four_pi::<T>() * kappa;
    for (&y, &q) in sources.iter().zip(charges) {
        let rho = offset(frame, y);
        let r = Polar::of(rho).r;
        modified_k(kappa * r, level.scale(), buffers.real, None);
        harmonics(p, rho, buffers.harmonics);
        let e = (level.damping() - kappa * r).exp();
        form(
            p,
            factor * q * e,
            buffers.real,
            buffers.harmonics,
            |i, w| {
                local[i] = local[i] + w;
            },
        );
    }
}

/// Yukawa L2P: adds φ̃ += Σ L̂ᵞₙᵐ îₙ(κ|v|) e^{κ|v| − β} Yₙᵐ(v̂), and optionally its
/// gradient, at each target (module documentation, "Storage"). `local` holds (p + 1)²
/// reals.
///
/// # Panics
///
/// If the level is not Yukawa, `ws.p() < p`, `frame.radius != level.half_width()`,
/// `local.len() != (p + 1)²`, `potential.len() != targets.len()` or a given `gradient`
/// has another length.
#[allow(clippy::too_many_arguments)]
pub fn l2p_yukawa<T: RealScalar>(
    p: usize,
    level: &Level<T>,
    frame: &Frame<T>,
    local: &[T],
    targets: &[[T; 3]],
    ws: &mut Workspace<T>,
    potential: &mut [T],
    gradient: Option<&mut [[T; 3]]>,
) {
    let kappa = check_yukawa(level);
    check_frame(level, frame);
    check_coefficients(p, local, 1, "local");
    check_targets(targets.len(), potential.len(), gradient.as_deref());
    let mut buffers = ws.buffers(p);
    let coefficient = |i: usize| local[i];
    let at_centre = kappa / (T::from_f64(3.0) * level.scale());
    for_each_target(targets, potential, gradient, |request, x| {
        let v = offset(frame, x);
        let polar = Polar::of(v);
        let e = (kappa * polar.r - level.damping()).exp();
        let with_gradient = request.gradient;
        modified_i(
            kappa * polar.r,
            level.scale(),
            buffers.real,
            with_gradient.then_some(&mut *buffers.real_derivative),
        );
        let (phi, grad) = evaluate(
            p,
            v,
            &polar,
            &coefficient,
            &mut buffers.as_real(),
            kappa,
            at_centre,
            with_gradient,
        );
        (phi * e, grad.map(|g| g.map(|c| c * e)))
    });
}

/// Yukawa M2P: adds φ̃ += 4πκ Σ M̂ᵞₙᵐ k̂ₙ(κ|v|) e^{β − κ|v|} Yₙᵐ(v̂), and optionally its
/// gradient, at each target (module documentation, "Storage"). `multipole` holds
/// (p + 1)² reals.
///
/// # Panics
///
/// As [`l2p_yukawa`], with `multipole` for `local`, and for a target at the centre.
#[allow(clippy::too_many_arguments)]
pub fn m2p_yukawa<T: RealScalar>(
    p: usize,
    level: &Level<T>,
    frame: &Frame<T>,
    multipole: &[T],
    targets: &[[T; 3]],
    ws: &mut Workspace<T>,
    potential: &mut [T],
    gradient: Option<&mut [[T; 3]]>,
) {
    let kappa = check_yukawa(level);
    check_frame(level, frame);
    check_coefficients(p, multipole, 1, "multipole");
    check_targets(targets.len(), potential.len(), gradient.as_deref());
    let mut buffers = ws.buffers(p);
    let factor = four_pi::<T>() * kappa;
    let coefficient = |i: usize| multipole[i];
    for_each_target(targets, potential, gradient, |request, x| {
        let v = offset(frame, x);
        let polar = Polar::of(v);
        let e = (level.damping() - kappa * polar.r).exp();
        let with_gradient = request.gradient;
        modified_k(
            kappa * polar.r,
            level.scale(),
            buffers.real,
            with_gradient.then_some(&mut *buffers.real_derivative),
        );
        let (phi, grad) = evaluate(
            p,
            v,
            &polar,
            &coefficient,
            &mut buffers.as_real(),
            kappa,
            T::zero(),
            with_gradient,
        );
        let scale = factor * e;
        (phi * scale, grad.map(|g| g.map(|c| c * scale)))
    });
}

/// Dipole P2M: adds the stored multipole coefficients of complex point dipoles to
/// `multipole`, M̂ₙᵐ += Σⱼ e^{Im(k)ρⱼ − β} dⱼ · ∇̂(ĵₙ(kρ) Yₙᵐ(ρ̂))(ρⱼ) (module documentation,
/// "Dipole sources").
///
/// `multipole` holds 2(p + 1)² reals, the real plane then the imaginary plane; the moments
/// are in the units of the points. Each source is added in turn, degree by degree. For
/// real k and real moments the imaginary plane stays at exactly zero.
///
/// # Panics
///
/// If `ws.p() < p`, `frame.radius != level.half_width()`, `multipole.len() != 2(p + 1)²`
/// or `sources.len() != dipoles.len()`.
pub fn p2m_dipoles<T: RealScalar>(
    p: usize,
    level: &Level<T>,
    frame: &Frame<T>,
    sources: &[[T; 3]],
    dipoles: &[[Complex<T>; 3]],
    ws: &mut Workspace<T>,
    multipole: &mut [T],
) {
    check_frame(level, frame);
    check_coefficients(p, multipole, 2, "multipole");
    check_pair(sources.len(), dipoles.len(), "sources", "dipoles");
    let mut buffers = ws.buffers(p);
    let k = level.k();
    let at_centre = k * (T::one() / (T::from_f64(3.0) * level.scale()));
    let (re, im) = multipole.split_at_mut(multipole.len() / 2);
    for (&y, &d) in sources.iter().zip(dipoles) {
        let rho = offset(frame, y);
        let polar = Polar::of(rho);
        bessel_j(
            k * polar.r,
            level.scale(),
            buffers.radial,
            Some(&mut *buffers.radial_derivative),
        );
        let e = (k.im * polar.r - level.damping()).exp();
        let w = Complex::new(e, T::zero());
        form_gradient(
            p,
            rho,
            &polar,
            d,
            w,
            k,
            at_centre,
            &mut buffers.as_complex(),
            |i, v| {
                re[i] = re[i] + v.re;
                im[i] = im[i] + v.im;
            },
        );
    }
}

/// Dipole P2L: adds the stored local coefficients of complex point dipoles to `local`,
/// L̂ₙᵐ += 4π ik Σⱼ e^{β − Im(k)ρⱼ} dⱼ · ∇̂(ĥₙ(kρ) Yₙᵐ(ρ̂))(ρⱼ) (module documentation,
/// "Dipole sources").
///
/// `local` holds 2(p + 1)² reals, the real plane then the imaginary plane; the moments are
/// in the units of the points. Each source is added in turn, degree by degree.
///
/// # Panics
///
/// As [`p2m_dipoles`], with `local` for `multipole`, and for a source at the centre.
pub fn p2l_dipoles<T: RealScalar>(
    p: usize,
    level: &Level<T>,
    frame: &Frame<T>,
    sources: &[[T; 3]],
    dipoles: &[[Complex<T>; 3]],
    ws: &mut Workspace<T>,
    local: &mut [T],
) {
    check_frame(level, frame);
    check_coefficients(p, local, 2, "local");
    check_pair(sources.len(), dipoles.len(), "sources", "dipoles");
    let mut buffers = ws.buffers(p);
    let k = level.k();
    let factor = four_pi_ik(k);
    let (re, im) = local.split_at_mut(local.len() / 2);
    for (&y, &d) in sources.iter().zip(dipoles) {
        let rho = offset(frame, y);
        let polar = Polar::of(rho);
        hankel_h(
            k * polar.r,
            level.scale(),
            buffers.radial,
            Some(&mut *buffers.radial_derivative),
        );
        let e = (level.damping() - k.im * polar.r).exp();
        form_gradient(
            p,
            rho,
            &polar,
            d,
            factor * e,
            k,
            Complex::zero(),
            &mut buffers.as_complex(),
            |i, v| {
                re[i] = re[i] + v.re;
                im[i] = im[i] + v.im;
            },
        );
    }
}

/// Yukawa dipole P2M: adds M̂ᵞₙᵐ += Σⱼ e^{κρⱼ − β} dⱼ · ∇̂(îₙ(κρ) Yₙᵐ(ρ̂))(ρⱼ) for real
/// point dipoles at a Yukawa level, k = iκ (module documentation, "Dipole sources").
/// `multipole` holds (p + 1)² reals.
///
/// # Panics
///
/// If the level is not Yukawa, `ws.p() < p`, `frame.radius != level.half_width()`,
/// `multipole.len() != (p + 1)²` or `sources.len() != dipoles.len()`.
pub fn p2m_dipoles_yukawa<T: RealScalar>(
    p: usize,
    level: &Level<T>,
    frame: &Frame<T>,
    sources: &[[T; 3]],
    dipoles: &[[T; 3]],
    ws: &mut Workspace<T>,
    multipole: &mut [T],
) {
    let kappa = check_yukawa(level);
    check_frame(level, frame);
    check_coefficients(p, multipole, 1, "multipole");
    check_pair(sources.len(), dipoles.len(), "sources", "dipoles");
    let mut buffers = ws.buffers(p);
    let at_centre = kappa / (T::from_f64(3.0) * level.scale());
    for (&y, &d) in sources.iter().zip(dipoles) {
        let rho = offset(frame, y);
        let polar = Polar::of(rho);
        modified_i(
            kappa * polar.r,
            level.scale(),
            buffers.real,
            Some(&mut *buffers.real_derivative),
        );
        let e = (kappa * polar.r - level.damping()).exp();
        form_gradient(
            p,
            rho,
            &polar,
            d,
            e,
            kappa,
            at_centre,
            &mut buffers.as_real(),
            |i, v| {
                multipole[i] = multipole[i] + v;
            },
        );
    }
}

/// Yukawa dipole P2L: adds L̂ᵞₙᵐ += 4πκ Σⱼ e^{β − κρⱼ} dⱼ · ∇̂(k̂ₙ(κρ) Yₙᵐ(ρ̂))(ρⱼ) for real
/// point dipoles at a Yukawa level (module documentation, "Dipole sources"). `local` holds
/// (p + 1)² reals.
///
/// # Panics
///
/// As [`p2m_dipoles_yukawa`], with `local` for `multipole`, and for a source at the centre.
pub fn p2l_dipoles_yukawa<T: RealScalar>(
    p: usize,
    level: &Level<T>,
    frame: &Frame<T>,
    sources: &[[T; 3]],
    dipoles: &[[T; 3]],
    ws: &mut Workspace<T>,
    local: &mut [T],
) {
    let kappa = check_yukawa(level);
    check_frame(level, frame);
    check_coefficients(p, local, 1, "local");
    check_pair(sources.len(), dipoles.len(), "sources", "dipoles");
    let mut buffers = ws.buffers(p);
    let factor = four_pi::<T>() * kappa;
    for (&y, &d) in sources.iter().zip(dipoles) {
        let rho = offset(frame, y);
        let polar = Polar::of(rho);
        modified_k(
            kappa * polar.r,
            level.scale(),
            buffers.real,
            Some(&mut *buffers.real_derivative),
        );
        let e = (level.damping() - kappa * polar.r).exp();
        form_gradient(
            p,
            rho,
            &polar,
            d,
            factor * e,
            kappa,
            T::zero(),
            &mut buffers.as_real(),
            |i, v| {
                local[i] = local[i] + v;
            },
        );
    }
}

/// The arithmetic the two paths share: a complex number or a real one.
trait Field<T>: Copy + Zero + Add<Output = Self> + Mul<Output = Self> + Mul<T, Output = Self> {}

impl<T: RealScalar> Field<T> for T {}

impl<T: RealScalar> Field<T> for Complex<T> {}

/// The radial values and derivatives of one evaluation, and the angular buffers.
struct Evaluation<'a, T, F> {
    harmonics: &'a mut [T],
    d_theta: &'a mut [T],
    d_phi: &'a mut [T],
    scratch: &'a mut DerivativeScratch<T>,
    values: &'a [F],
    derivatives: &'a [F],
}

impl<T: RealScalar> Buffers<'_, T> {
    fn as_complex(&mut self) -> Evaluation<'_, T, Complex<T>> {
        Evaluation {
            harmonics: self.harmonics,
            d_theta: self.d_theta,
            d_phi: self.d_phi,
            scratch: self.scratch,
            values: self.radial,
            derivatives: self.radial_derivative,
        }
    }

    fn as_real(&mut self) -> Evaluation<'_, T, T> {
        Evaluation {
            harmonics: self.harmonics,
            d_theta: self.d_theta,
            d_phi: self.d_phi,
            scratch: self.scratch,
            values: self.real,
            derivatives: self.real_derivative,
        }
    }
}

/// Σₙ fₙ Σₘ cₙᵐ Yₙᵐ(v̂), and with `with_gradient` its gradient
/// Σₙ Σₘ cₙᵐ (kf fₙ′ Yₙᵐ r̂ + tₙ (∂θ Yₙᵐ θ̂ + (1/sin θ) ∂φ Yₙᵐ φ̂)), with tₙ = fₙ/|v|, or
/// `at_centre` for n = 1 and zero otherwise at |v| = 0. The radial values fₙ and their
/// derivatives are in `buffers`; the exponential and operator factors are the caller's.
#[allow(clippy::too_many_arguments)]
fn evaluate<T: RealScalar, F: Field<T>>(
    p: usize,
    v: [T; 3],
    polar: &Polar<T>,
    coefficient: &impl Fn(usize) -> F,
    buffers: &mut Evaluation<'_, T, F>,
    kf: F,
    at_centre: F,
    with_gradient: bool,
) -> (F, Option<[F; 3]>) {
    let mut phi = F::zero();
    if !with_gradient {
        harmonics(p, v, buffers.harmonics);
        for n in 0..=p {
            let mut sum = F::zero();
            let degree = &buffers.harmonics[n * n..(n + 1) * (n + 1)];
            for (i, &y) in (n * n..).zip(degree) {
                sum = sum + coefficient(i) * y;
            }
            phi = phi + buffers.values[n] * sum;
        }
        return (phi, None);
    }
    harmonics_derivatives(
        p,
        v,
        buffers.harmonics,
        buffers.d_theta,
        buffers.d_phi,
        buffers.scratch,
    );
    let (mut radial, mut polar_part, mut azimuthal) = (F::zero(), F::zero(), F::zero());
    for n in 0..=p {
        let (mut value, mut theta, mut phi_sum) = (F::zero(), F::zero(), F::zero());
        for i in n * n..(n + 1) * (n + 1) {
            let c = coefficient(i);
            value = value + c * buffers.harmonics[i];
            theta = theta + c * buffers.d_theta[i];
            phi_sum = phi_sum + c * buffers.d_phi[i];
        }
        let tangential = if polar.r > T::zero() {
            buffers.values[n] * (T::one() / polar.r)
        } else if n == 1 {
            at_centre
        } else {
            F::zero()
        };
        phi = phi + buffers.values[n] * value;
        radial = radial + buffers.derivatives[n] * value;
        polar_part = polar_part + tangential * theta;
        azimuthal = azimuthal + tangential * phi_sum;
    }
    (
        phi,
        Some(polar.cartesian(kf * radial, polar_part, azimuthal)),
    )
}

/// Adds w fₙ Yₙᵐ for every slot through `add(i, value)`, degree by degree.
fn form<T: RealScalar, F: Field<T>>(
    p: usize,
    w: F,
    values: &[F],
    harmonics: &[T],
    mut add: impl FnMut(usize, F),
) {
    for (n, &value) in values[..=p].iter().enumerate() {
        let wn = w * value;
        let slots = n * n..(n + 1) * (n + 1);
        for (i, &y) in slots.clone().zip(&harmonics[slots]) {
            add(i, wn * y);
        }
    }
}

/// Adds w d · ∇̂(fₙ Yₙᵐ)(ρ) for every slot through `add(i, value)`, degree by degree: the
/// gradient of the dipole operators, with
/// ∇̂(fₙ Yₙᵐ) = kf fₙ′ Yₙᵐ ρ̂ + tₙ (∂θ Yₙᵐ θ̂ + (1/sin θ) ∂φ Yₙᵐ φ̂) and tₙ = fₙ/|ρ|, or
/// `at_centre` for n = 1 and zero otherwise at |ρ| = 0, as [`evaluate`]'s gradient per
/// slot. The radial values fₙ and their derivatives are in `buffers`; the exponential and
/// operator factors are in w.
#[allow(clippy::too_many_arguments)]
fn form_gradient<T: RealScalar, F: Field<T>>(
    p: usize,
    rho: [T; 3],
    polar: &Polar<T>,
    d: [F; 3],
    w: F,
    kf: F,
    at_centre: F,
    buffers: &mut Evaluation<'_, T, F>,
    mut add: impl FnMut(usize, F),
) {
    harmonics_derivatives(
        p,
        rho,
        buffers.harmonics,
        buffers.d_theta,
        buffers.d_phi,
        buffers.scratch,
    );
    for n in 0..=p {
        let radial = kf * buffers.derivatives[n];
        let tangential = if polar.r > T::zero() {
            buffers.values[n] * (T::one() / polar.r)
        } else if n == 1 {
            at_centre
        } else {
            F::zero()
        };
        for i in n * n..(n + 1) * (n + 1) {
            let g = polar.cartesian(
                radial * buffers.harmonics[i],
                tangential * buffers.d_theta[i],
                tangential * buffers.d_phi[i],
            );
            add(i, w * (d[0] * g[0] + d[1] * g[1] + d[2] * g[2]));
        }
    }
}

/// What [`for_each_target`] asks of its evaluation.
#[derive(Clone, Copy)]
struct Request {
    gradient: bool,
}

/// Evaluates each target through `value(request, x) -> (φ̃, ∇φ̃)` and adds the result into
/// `potential` and, if given, `gradient`.
fn for_each_target<T: RealScalar, F: Field<T>>(
    targets: &[[T; 3]],
    potential: &mut [F],
    gradient: Option<&mut [[F; 3]]>,
    mut value: impl FnMut(Request, [T; 3]) -> (F, Option<[F; 3]>),
) {
    match gradient {
        None => {
            for (&x, phi) in targets.iter().zip(potential.iter_mut()) {
                let (v, _) = value(Request { gradient: false }, x);
                *phi = *phi + v;
            }
        }
        Some(gradient) => {
            for ((&x, phi), g) in targets.iter().zip(potential.iter_mut()).zip(gradient) {
                let (v, dv) = value(Request { gradient: true }, x);
                *phi = *phi + v;
                if let Some(dv) = dv {
                    for (gk, dk) in g.iter_mut().zip(dv) {
                        *gk = *gk + dk;
                    }
                }
            }
        }
    }
}

/// |v| and the angles of v in the frame of
/// [`harmonics_derivatives`]: θ = 0 at v = 0, φ = 0 on the z-axis.
struct Polar<T> {
    r: T,
    cos_theta: T,
    sin_theta: T,
    cos_phi: T,
    sin_phi: T,
}

impl<T: RealScalar> Polar<T> {
    fn of([x, y, z]: [T; 3]) -> Self {
        let rho = x.hypot(y);
        let r = rho.hypot(z);
        if r == T::zero() {
            return Self {
                r,
                cos_theta: T::one(),
                sin_theta: T::zero(),
                cos_phi: T::one(),
                sin_phi: T::zero(),
            };
        }
        let (cos_phi, sin_phi) = if rho > T::zero() {
            (x / rho, y / rho)
        } else {
            (T::one(), T::zero())
        };
        Self {
            r,
            cos_theta: z / r,
            sin_theta: rho / r,
            cos_phi,
            sin_phi,
        }
    }

    /// a_r r̂ + a_θ θ̂ + a_φ φ̂ in Cartesian components.
    fn cartesian<F: Field<T>>(&self, radial: F, polar: F, azimuthal: F) -> [F; 3] {
        let (ct, st, cp, sp) = (self.cos_theta, self.sin_theta, self.cos_phi, self.sin_phi);
        [
            radial * (st * cp) + polar * (ct * cp) + azimuthal * (-sp),
            radial * (st * sp) + polar * (ct * sp) + azimuthal * cp,
            radial * ct + polar * (-st),
        ]
    }
}

/// x − c.
pub(super) fn offset<T: RealScalar>(frame: &Frame<T>, x: [T; 3]) -> [T; 3] {
    core::array::from_fn(|i| x[i] - frame.centre[i])
}

pub(super) fn four_pi<T: RealScalar>() -> T {
    T::from_f64(4.0) * T::PI()
}

/// 4π ik = 4π (−Im k + i Re k).
pub(super) fn four_pi_ik<T: RealScalar>(k: Complex<T>) -> Complex<T> {
    let c = four_pi::<T>();
    Complex::new(-(c * k.im), c * k.re)
}

pub(super) fn check_frame<T: RealScalar>(level: &Level<T>, frame: &Frame<T>) {
    assert!(
        frame.radius == level.half_width(),
        "the frame's radius {} is not the level's half-width {}",
        frame.radius.to_f64(),
        level.half_width().to_f64()
    );
}

/// κ = Im k of a Yukawa level.
pub(super) fn check_yukawa<T: RealScalar>(level: &Level<T>) -> T {
    assert!(
        level.is_yukawa(),
        "Yukawa's real path needs k = iκ (Re k = 0)"
    );
    level.k().im
}

pub(super) fn check_coefficients<T>(p: usize, coefficients: &[T], planes: usize, name: &str) {
    let expected = planes * Layout::new(p).len();
    assert_eq!(
        coefficients.len(),
        expected,
        "{name} has length {}, expected {expected} for p = {p}",
        coefficients.len()
    );
}

fn check_targets<F>(targets: usize, potential: usize, gradient: Option<&[[F; 3]]>) {
    check_pair(targets, potential, "targets", "potential");
    if let Some(gradient) = gradient {
        check_pair(targets, gradient.len(), "targets", "gradient");
    }
}
