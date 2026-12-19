//! The portable scalar path: a plain loop with `sqrt` and division, written for
//! clarity, not speed (docs/design/simd-p2p.md §5.2), and the one-lane implementation
//! of the vector layer, [`Scalar`].
//!
//! For each target, the sources are visited in input order and each term is added
//! directly into the outputs, with the formulas and operation order of
//! `tetraleaf_ref::p2p::p2p`: d = x − y, r² = (d₀² + d₁²) + d₂², r = √r², then
//! φ ← φ + q / r and (∇φ)ₖ ← (∇φ)ₖ − (q dₖ) / (r² r). Rust never contracts a
//! multiplication and an addition into an fma on its own, so on pairs with r² ≠ 0 the
//! result is the reference's bit for bit. A pair with r² = 0 is skipped
//! (CONVENTIONS §3.13, "Fast kernels"), where the reference skips x == y.

use tetraleaf_math::{Complex, RealScalar};

use super::Simd;
use crate::{Isa, SimdScalar};

/// The token of the scalar path, available everywhere: the vector layer with one lane
/// ([`Simd::W`] = 1), in plain Rust.
///
/// It is the reference of the layer's tests, and lets the generic vector code run on
/// the scalar path as a check. Its inverse square root and its "estimate" are both
/// 1/√x by `sqrt` and a division, within 1.5 u_T: two correctly rounded operations.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Scalar;

impl<T: SimdScalar> Simd<T> for Scalar {
    type V = T;
    type Mask = bool;
    const W: usize = 1;
    const ISA: Isa = Isa::Scalar;

    #[inline(always)]
    fn splat(self, x: T) -> T {
        x
    }

    #[inline(always)]
    fn load(self, x: &[T]) -> T {
        x[0]
    }

    #[inline(always)]
    fn store(self, v: T, out: &mut [T]) {
        out[0] = v;
    }

    #[inline(always)]
    fn add(self, a: T, b: T) -> T {
        a + b
    }

    #[inline(always)]
    fn sub(self, a: T, b: T) -> T {
        a - b
    }

    #[inline(always)]
    fn div(self, a: T, b: T) -> T {
        a / b
    }

    #[inline(always)]
    fn mul(self, a: T, b: T) -> T {
        a * b
    }

    #[inline(always)]
    fn fma(self, a: T, b: T, c: T) -> T {
        a.mul_add(b, c)
    }

    #[inline(always)]
    fn fnma(self, a: T, b: T, c: T) -> T {
        (-a).mul_add(b, c)
    }

    #[inline(always)]
    fn eq(self, a: T, b: T) -> bool {
        a == b
    }

    #[inline(always)]
    fn and_not(self, mask: bool, v: T) -> T {
        if mask { T::zero() } else { v }
    }

    #[inline(always)]
    fn rsqrt_estimate(self, x: T) -> T {
        T::one() / x.sqrt()
    }

    #[inline(always)]
    fn rsqrt(self, x: T) -> T {
        T::one() / x.sqrt()
    }

    #[inline(always)]
    fn load3(self, points: &[[T; 3]]) -> [T; 3] {
        points[0]
    }

    #[inline(always)]
    fn store3(self, v: [T; 3], points: &mut [[T; 3]]) {
        points[0] = v;
    }

    #[inline(always)]
    fn broadcast(self, point: &[T; 3], charge: T) -> ([T; 3], T) {
        (*point, charge)
    }

    #[inline(always)]
    fn max(self, a: T, b: T) -> T {
        // x86's `maxps`/`maxpd` rule: b unless a > b.
        if a > b { a } else { b }
    }

    #[inline(always)]
    fn scale_pow2(self, x: T, k: T) -> T {
        T::scale_pow2(x, k)
    }
}

/// P2P with the scalar path, with lengths already checked by the caller.
pub(crate) fn p2p<T: RealScalar>(
    sources: &[[T; 3]],
    charges: &[T],
    targets: &[[T; 3]],
    potential: &mut [T],
    gradient: Option<&mut [[T; 3]]>,
) {
    match gradient {
        None => {
            for (&x, phi) in targets.iter().zip(potential.iter_mut()) {
                for (&y, &q) in sources.iter().zip(charges) {
                    let (_, r2) = separation(x, y);
                    if r2 == T::zero() {
                        continue;
                    }
                    *phi = *phi + q / r2.sqrt();
                }
            }
        }
        Some(gradient) => {
            for ((&x, phi), g) in targets.iter().zip(potential.iter_mut()).zip(gradient) {
                for (&y, &q) in sources.iter().zip(charges) {
                    let (d, r2) = separation(x, y);
                    if r2 == T::zero() {
                        continue;
                    }
                    let r = r2.sqrt();
                    let r3 = r2 * r;
                    *phi = *phi + q / r;
                    for (gk, dk) in g.iter_mut().zip(d) {
                        *gk = *gk + -(q * dk / r3);
                    }
                }
            }
        }
    }
}

/// Dipole P2P with the scalar path (`P2pKernel::evaluate_dipoles`; Phase 6 T8), with
/// lengths already checked by the caller: the formulas and operation order of
/// `tetraleaf_ref::p2p::p2p_dipoles`, w = x − y, r² = (w₀² + w₁²) + w₂², r³ = r² √r²,
/// s = (d₀ w₀ + d₁ w₁) + d₂ w₂, then φ ← φ + s / r³ and
/// (∇φ)ₖ ← (∇φ)ₖ + (dₖ − ((3 s) / r²) wₖ) / r³, so on pairs with r² ≠ 0 the result is the
/// reference's bit for bit. A pair with r² = 0 is skipped.
pub(crate) fn p2p_dipoles<T: RealScalar>(
    sources: &[[T; 3]],
    dipoles: &[[T; 3]],
    targets: &[[T; 3]],
    potential: &mut [T],
    gradient: Option<&mut [[T; 3]]>,
) {
    let three = T::from_f64(3.0);
    match gradient {
        None => {
            for (&x, phi) in targets.iter().zip(potential.iter_mut()) {
                for (&y, d) in sources.iter().zip(dipoles) {
                    let (w, r2) = separation(x, y);
                    if r2 == T::zero() {
                        continue;
                    }
                    let s = d[0] * w[0] + d[1] * w[1] + d[2] * w[2];
                    *phi = *phi + s / (r2 * r2.sqrt());
                }
            }
        }
        Some(gradient) => {
            for ((&x, phi), g) in targets.iter().zip(potential.iter_mut()).zip(gradient) {
                for (&y, d) in sources.iter().zip(dipoles) {
                    let (w, r2) = separation(x, y);
                    if r2 == T::zero() {
                        continue;
                    }
                    let r3 = r2 * r2.sqrt();
                    let s = d[0] * w[0] + d[1] * w[1] + d[2] * w[2];
                    *phi = *phi + s / r3;
                    let a = three * s / r2;
                    for k in 0..3 {
                        g[k] = g[k] + (d[k] - a * w[k]) / r3;
                    }
                }
            }
        }
    }
}

/// Yukawa P2P with the scalar path (`P2pKernel::evaluate_yukawa`; Helmholtz CH2.4b), with
/// lengths and κ ≥ 0 already checked by the caller: the formulas and operation order of
/// `tetraleaf_ref::helmholtz::p2p::p2p_yukawa`, d = x − y, r² = (d₀² + d₁²) + d₂², r = √r²,
/// e = exp(−(κ r)), then φ ← φ + (q e) / r and
/// (∇φ)ₖ ← (∇φ)ₖ + (q (((−(κ r)) − 1) e / (r² r))) dₖ, so on pairs with r² ≠ 0 the result is
/// the reference's bit for bit. A pair with r² = 0 is skipped.
pub(crate) fn p2p_yukawa<T: RealScalar>(
    kappa: T,
    sources: &[[T; 3]],
    charges: &[T],
    targets: &[[T; 3]],
    potential: &mut [T],
    gradient: Option<&mut [[T; 3]]>,
) {
    match gradient {
        None => {
            for (&x, phi) in targets.iter().zip(potential.iter_mut()) {
                for (&y, &q) in sources.iter().zip(charges) {
                    let (_, r2) = separation(x, y);
                    if r2 == T::zero() {
                        continue;
                    }
                    let r = r2.sqrt();
                    let e = (-(kappa * r)).exp();
                    *phi = *phi + q * e / r;
                }
            }
        }
        Some(gradient) => {
            for ((&x, phi), g) in targets.iter().zip(potential.iter_mut()).zip(gradient) {
                for (&y, &q) in sources.iter().zip(charges) {
                    let (d, r2) = separation(x, y);
                    if r2 == T::zero() {
                        continue;
                    }
                    let r = r2.sqrt();
                    let damping = -(kappa * r);
                    let e = damping.exp();
                    *phi = *phi + q * e / r;
                    let qg = q * ((damping - T::one()) * e / (r2 * r));
                    for (gk, dk) in g.iter_mut().zip(d) {
                        *gk = *gk + qg * dk;
                    }
                }
            }
        }
    }
}

/// Helmholtz P2P with the scalar path (`P2pKernel::evaluate_helmholtz`; Helmholtz CH3.4b),
/// with lengths and k already checked by the caller: the formulas and operation order of
/// `tetraleaf_ref::helmholtz::p2p::p2p` in [`Complex`] arithmetic, d = x − y,
/// r² = (d₀² + d₁²) + d₂², r = √r², e = e^{−(Im(k) r)} (cos(Re(k) r) + i sin(Re(k) r)),
/// then φ ← φ + (q e) / r and (∇φ)ₖ ← (∇φ)ₖ + (q (((−(Im(k) r) − 1) + i Re(k) r) e / (r² r))) dₖ,
/// a real charge as the complex one with Im q = 0, so on pairs with r² ≠ 0 the result is the
/// reference's bit for bit. A pair with r² = 0 is skipped. `charges` holds Re q and Im q
/// of each source if `complex`, else q; `potential` and `gradient` the real plane, then the
/// imaginary one.
#[expect(
    clippy::too_many_arguments,
    reason = "the shape of `P2pKernel::evaluate_helmholtz`"
)]
pub(crate) fn p2p_helmholtz<T: RealScalar>(
    re_k: T,
    im_k: T,
    complex: bool,
    sources: &[[T; 3]],
    charges: &[T],
    targets: &[[T; 3]],
    potential: &mut [T],
    gradient: Option<&mut [[T; 3]]>,
) {
    let n = targets.len();
    let charge = |j: usize| {
        if complex {
            Complex::new(charges[2 * j], charges[2 * j + 1])
        } else {
            Complex::new(charges[j], T::zero())
        }
    };
    // The reference's `Term`: d, r, r² r, e^{ikr} and ikr − 1.
    let term = |x: [T; 3], y: [T; 3]| {
        let (d, r2) = separation(x, y);
        if r2 == T::zero() {
            return None;
        }
        let r = r2.sqrt();
        let damping = -(im_k * r);
        let phase = re_k * r;
        let decay = damping.exp();
        let e = Complex::new(decay * phase.cos(), decay * phase.sin());
        let factor = Complex::new(damping - T::one(), phase);
        Some((d, r, r2 * r, e, factor))
    };
    let (re, im) = potential.split_at_mut(n);
    match gradient {
        None => {
            for (i, &x) in targets.iter().enumerate() {
                let mut phi = Complex::new(re[i], im[i]);
                for (j, &y) in sources.iter().enumerate() {
                    if let Some((_, r, _, e, _)) = term(x, y) {
                        phi = phi + charge(j) * e / r;
                    }
                }
                (re[i], im[i]) = (phi.re, phi.im);
            }
        }
        Some(gradient) => {
            let (gre, gim) = gradient.split_at_mut(n);
            for (i, &x) in targets.iter().enumerate() {
                let mut phi = Complex::new(re[i], im[i]);
                let mut g: [Complex<T>; 3] =
                    core::array::from_fn(|axis| Complex::new(gre[i][axis], gim[i][axis]));
                for (j, &y) in sources.iter().enumerate() {
                    if let Some((d, r, r3, e, factor)) = term(x, y) {
                        let q = charge(j);
                        phi = phi + q * e / r;
                        let qg = q * (factor * e / r3);
                        for (gk, dk) in g.iter_mut().zip(d) {
                            *gk = *gk + qg * dk;
                        }
                    }
                }
                (re[i], im[i]) = (phi.re, phi.im);
                for axis in 0..3 {
                    (gre[i][axis], gim[i][axis]) = (g[axis].re, g[axis].im);
                }
            }
        }
    }
}

/// The Helmholtz dipole term of `tetraleaf_ref::helmholtz::p2p::p2p_dipoles` for the pair
/// (x, y) with r² ≠ 0, in its operations (Helmholtz CH9.0c1): w, r², r³ = r² r, e^{ikr},
/// 1 − ikr and c = 3 (ikr − 1) − (ikr)².
struct DipoleTerm<T> {
    w: [T; 3],
    r2: T,
    r3: T,
    e: Complex<T>,
    one_minus: Complex<T>,
    c: Complex<T>,
}

impl<T: RealScalar> DipoleTerm<T> {
    /// The term at (x, y), or `None` where r² = 0.
    #[inline]
    fn new(re_k: T, im_k: T, x: [T; 3], y: [T; 3]) -> Option<Self> {
        let (w, r2) = separation(x, y);
        if r2 == T::zero() {
            return None;
        }
        let r = r2.sqrt();
        let damping = -(im_k * r);
        let phase = re_k * r;
        let decay = damping.exp();
        let a = Complex::new(damping, phase);
        let one = Complex::new(T::one(), T::zero());
        Some(Self {
            w,
            r2,
            r3: r2 * r,
            e: Complex::new(decay * phase.cos(), decay * phase.sin()),
            one_minus: Complex::new(T::one() - a.re, -a.im),
            c: (a - one) * T::from_f64(3.0) - a * a,
        })
    }

    /// s = (d₀ w₀ + d₁ w₁) + d₂ w₂.
    #[inline]
    fn s(&self, d: [Complex<T>; 3]) -> Complex<T> {
        d[0] * self.w[0] + d[1] * self.w[1] + d[2] * self.w[2]
    }

    /// (s ((1 − ikr) e)) / r³.
    #[inline]
    fn potential(&self, d: [Complex<T>; 3]) -> Complex<T> {
        self.s(d) * (self.one_minus * self.e) / self.r3
    }

    /// (((1 − ikr) dₖ + ((s c) / r²) wₖ) e) / r³.
    #[inline]
    fn gradient(&self, d: [Complex<T>; 3]) -> [Complex<T>; 3] {
        let q = self.s(d) * self.c / self.r2;
        core::array::from_fn(|i| (self.one_minus * d[i] + q * self.w[i]) * self.e / self.r3)
    }
}

/// Helmholtz dipole P2P with the scalar path (`P2pKernel::evaluate_helmholtz_dipoles`;
/// Helmholtz CH9.0c1), with lengths and k already checked by the caller: the term and the
/// order of `tetraleaf_ref::helmholtz::p2p::p2p_dipoles` in [`Complex`] arithmetic, a real
/// moment as the complex one with Im d = 0, so on pairs with r² ≠ 0 the result is the
/// reference's bit for bit. A pair with r² = 0 is skipped. `moments` holds Re d_x, Im d_x,
/// Re d_y, Im d_y, Re d_z, Im d_z of each source if `complex`, else d_x, d_y, d_z;
/// `potential` and `gradient` the real plane, then the imaginary one.
#[expect(
    clippy::too_many_arguments,
    reason = "the shape of `P2pKernel::evaluate_helmholtz_dipoles`"
)]
pub(crate) fn p2p_helmholtz_dipoles<T: RealScalar>(
    re_k: T,
    im_k: T,
    complex: bool,
    sources: &[[T; 3]],
    moments: &[T],
    targets: &[[T; 3]],
    potential: &mut [T],
    gradient: Option<&mut [[T; 3]]>,
) {
    let n = targets.len();
    let moment = |j: usize| -> [Complex<T>; 3] {
        core::array::from_fn(|axis| {
            if complex {
                Complex::new(moments[6 * j + 2 * axis], moments[6 * j + 2 * axis + 1])
            } else {
                Complex::new(moments[3 * j + axis], T::zero())
            }
        })
    };
    let (re, im) = potential.split_at_mut(n);
    match gradient {
        None => {
            for (i, &x) in targets.iter().enumerate() {
                let mut phi = Complex::new(re[i], im[i]);
                for (j, &y) in sources.iter().enumerate() {
                    if let Some(term) = DipoleTerm::new(re_k, im_k, x, y) {
                        phi = phi + term.potential(moment(j));
                    }
                }
                (re[i], im[i]) = (phi.re, phi.im);
            }
        }
        Some(gradient) => {
            let (gre, gim) = gradient.split_at_mut(n);
            for (i, &x) in targets.iter().enumerate() {
                let mut phi = Complex::new(re[i], im[i]);
                let mut g: [Complex<T>; 3] =
                    core::array::from_fn(|axis| Complex::new(gre[i][axis], gim[i][axis]));
                for (j, &y) in sources.iter().enumerate() {
                    if let Some(term) = DipoleTerm::new(re_k, im_k, x, y) {
                        let d = moment(j);
                        phi = phi + term.potential(d);
                        for (gk, dgk) in g.iter_mut().zip(term.gradient(d)) {
                            *gk = *gk + dgk;
                        }
                    }
                }
                (re[i], im[i]) = (phi.re, phi.im);
                for axis in 0..3 {
                    (gre[i][axis], gim[i][axis]) = (g[axis].re, g[axis].im);
                }
            }
        }
    }
}

/// Yukawa dipole P2P with the scalar path (`P2pKernel::evaluate_yukawa_dipoles`; Helmholtz
/// CH9.0c1), with lengths and κ ≥ 0 already checked by the caller: the term and the order of
/// `tetraleaf_ref::helmholtz::p2p::p2p_dipoles_yukawa` (a = −κr, e = e^a, 1 − a and
/// c = 3 (a − 1) − a a; the potential (s ((1 − a) e)) / r³, the gradient
/// (((1 − a) dₖ + ((s c) / r²) wₖ) e) / r³), so on pairs with r² ≠ 0 the result is the
/// reference's bit for bit. A pair with r² = 0 is skipped. `moments` holds d_x, d_y, d_z of
/// each source.
pub(crate) fn p2p_yukawa_dipoles<T: RealScalar>(
    kappa: T,
    sources: &[[T; 3]],
    moments: &[T],
    targets: &[[T; 3]],
    potential: &mut [T],
    mut gradient: Option<&mut [[T; 3]]>,
) {
    for (i, &x) in targets.iter().enumerate() {
        for (y, d) in sources.iter().zip(moments.as_chunks::<3>().0) {
            let (w, r2) = separation(x, *y);
            if r2 == T::zero() {
                continue;
            }
            let r = r2.sqrt();
            let a = -(kappa * r);
            let r3 = r2 * r;
            let e = a.exp();
            let one_minus = T::one() - a;
            let s = d[0] * w[0] + d[1] * w[1] + d[2] * w[2];
            potential[i] = potential[i] + s * (one_minus * e) / r3;
            if let Some(gradient) = gradient.as_deref_mut() {
                let c = (a - T::one()) * T::from_f64(3.0) - a * a;
                let q = s * c / r2;
                for (gk, (dk, wk)) in gradient[i].iter_mut().zip(d.iter().zip(w)) {
                    *gk = *gk + (one_minus * *dk + q * wk) * e / r3;
                }
            }
        }
    }
}

/// P2P of m charge vectors with the scalar path (`P2pKernel::evaluate_many`), with lengths
/// already checked by the caller: `charges[j m + v]`, `potential[v n + i]` and
/// `gradient[v n + i]`. Each (target, source) pair forms d, r² and r once and then adds
/// every vector's term as [`p2p`] does, so vector v equals [`p2p`] of vector v bit for
/// bit.
pub(crate) fn p2p_many<T: RealScalar>(
    sources: &[[T; 3]],
    charges: &[T],
    m: usize,
    targets: &[[T; 3]],
    potential: &mut [T],
    gradient: Option<&mut [[T; 3]]>,
) {
    let n = targets.len();
    match gradient {
        None => {
            for (i, &x) in targets.iter().enumerate() {
                for (&y, q) in sources.iter().zip(charges.chunks_exact(m)) {
                    let (_, r2) = separation(x, y);
                    if r2 == T::zero() {
                        continue;
                    }
                    let r = r2.sqrt();
                    for (v, &q) in q.iter().enumerate() {
                        let phi = &mut potential[v * n + i];
                        *phi = *phi + q / r;
                    }
                }
            }
        }
        Some(gradient) => {
            for (i, &x) in targets.iter().enumerate() {
                for (&y, q) in sources.iter().zip(charges.chunks_exact(m)) {
                    let (d, r2) = separation(x, y);
                    if r2 == T::zero() {
                        continue;
                    }
                    let r = r2.sqrt();
                    let r3 = r2 * r;
                    for (v, &q) in q.iter().enumerate() {
                        let phi = &mut potential[v * n + i];
                        *phi = *phi + q / r;
                        for (gk, dk) in gradient[v * n + i].iter_mut().zip(d) {
                            *gk = *gk + -(q * dk / r3);
                        }
                    }
                }
            }
        }
    }
}

/// Helmholtz P2P of m charge vectors with the scalar path
/// (`P2pKernel::evaluate_helmholtz_many`; Helmholtz CH9.2b), with lengths and k already checked
/// by the caller: `charges` holds each source's m vectors (Re q and Im q each if `complex`, else
/// q), `potential` and `gradient` vector after vector, each the real plane, then the imaginary
/// one. Each (target, source) pair forms [`p2p_helmholtz`]'s term once and adds every vector's
/// contribution as it does, the vector's output read and written in place, so vector v equals
/// [`p2p_helmholtz`] of vector v bit for bit.
#[expect(
    clippy::too_many_arguments,
    reason = "the shape of `P2pKernel::evaluate_helmholtz_many`"
)]
pub(crate) fn p2p_helmholtz_many<T: RealScalar>(
    re_k: T,
    im_k: T,
    complex: bool,
    sources: &[[T; 3]],
    charges: &[T],
    m: usize,
    targets: &[[T; 3]],
    potential: &mut [T],
    mut gradient: Option<&mut [[T; 3]]>,
) {
    let n = targets.len();
    let c = if complex { 2 } else { 1 };
    let charge = |j: usize, v: usize| {
        let at = (j * m + v) * c;
        if complex {
            Complex::new(charges[at], charges[at + 1])
        } else {
            Complex::new(charges[at], T::zero())
        }
    };
    for (i, &x) in targets.iter().enumerate() {
        for (j, &y) in sources.iter().enumerate() {
            let (d, r2) = separation(x, y);
            if r2 == T::zero() {
                continue;
            }
            // `p2p_helmholtz`'s term.
            let r = r2.sqrt();
            let damping = -(im_k * r);
            let phase = re_k * r;
            let decay = damping.exp();
            let e = Complex::new(decay * phase.cos(), decay * phase.sin());
            let factor = Complex::new(damping - T::one(), phase);
            let r3 = r2 * r;
            for v in 0..m {
                let (re, im) = (2 * v * n + i, (2 * v + 1) * n + i);
                let q = charge(j, v);
                let phi = Complex::new(potential[re], potential[im]) + q * e / r;
                (potential[re], potential[im]) = (phi.re, phi.im);
                if let Some(gradient) = gradient.as_deref_mut() {
                    let qg = q * (factor * e / r3);
                    for (axis, &dk) in d.iter().enumerate() {
                        let gk = Complex::new(gradient[re][axis], gradient[im][axis]) + qg * dk;
                        (gradient[re][axis], gradient[im][axis]) = (gk.re, gk.im);
                    }
                }
            }
        }
    }
}

/// Yukawa P2P of m real charge columns with the scalar path (`P2pKernel::evaluate_yukawa_many`;
/// Helmholtz CH9.2b), with lengths and κ ≥ 0 already checked by the caller: `charges[j m + v]`,
/// `potential[v n + i]` and `gradient[v n + i]`. Each (target, source) pair forms
/// [`p2p_yukawa`]'s r and e once and adds every column's term as it does, so column v equals
/// [`p2p_yukawa`] of column v bit for bit.
pub(crate) fn p2p_yukawa_many<T: RealScalar>(
    kappa: T,
    sources: &[[T; 3]],
    charges: &[T],
    m: usize,
    targets: &[[T; 3]],
    potential: &mut [T],
    mut gradient: Option<&mut [[T; 3]]>,
) {
    let n = targets.len();
    for (i, &x) in targets.iter().enumerate() {
        for (&y, q) in sources.iter().zip(charges.chunks_exact(m)) {
            let (d, r2) = separation(x, y);
            if r2 == T::zero() {
                continue;
            }
            let r = r2.sqrt();
            let damping = -(kappa * r);
            let e = damping.exp();
            for (v, &q) in q.iter().enumerate() {
                let phi = &mut potential[v * n + i];
                *phi = *phi + q * e / r;
                if let Some(gradient) = gradient.as_deref_mut() {
                    let qg = q * ((damping - T::one()) * e / (r2 * r));
                    for (gk, dk) in gradient[v * n + i].iter_mut().zip(d) {
                        *gk = *gk + qg * dk;
                    }
                }
            }
        }
    }
}

/// d = x − y and r² = (d₀² + d₁²) + d₂².
#[inline]
fn separation<T: RealScalar>(x: [T; 3], y: [T; 3]) -> ([T; 3], T) {
    let d = [x[0] - y[0], x[1] - y[1], x[2] - y[2]];
    (d, d[0] * d[0] + d[1] * d[1] + d[2] * d[2])
}
