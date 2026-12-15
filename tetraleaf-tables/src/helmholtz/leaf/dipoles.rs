//! The dipole terms of P2M and P2L for a leaf's points by one batched kernel (Helmholtz CH9.0c3;
//! CONVENTIONS §3.15, "Dipole sources").
//!
//! [`tetraleaf_ref::helmholtz::leaf::p2m_dipoles`] and
//! [`p2l_dipoles`](tetraleaf_ref::helmholtz::leaf::p2l_dipoles) (and their Yukawa forms) add a
//! dipole d at ρ = y − c as the directional derivative of the charge operators' basis functions,
//!
//! ```text
//! P2M   M̂ₙᵐ += Σⱼ e^{Im(k)ρⱼ − β} dⱼ · ∇̂(ĵₙ(kρ) Yₙᵐ(ρ̂))(ρⱼ)
//! P2L   L̂ₙᵐ += 4π ik Σⱼ e^{β − Im(k)ρⱼ} dⱼ · ∇̂(ĥₙ(kρ) Yₙᵐ(ρ̂))(ρⱼ)
//! ```
//!
//! with ∇̂(fₙ Yₙᵐ) = k fₙ′ Yₙᵐ ρ̂ + tₙ (∂θ Yₙᵐ θ̂ + (1/sin θ) ∂φ Yₙᵐ φ̂), tₙ = fₙ/ρ (k/(3s) for n = 1 at
//! the centre, zero otherwise), per source point: harmonics with their derivatives, radial functions
//! with theirs, the Cartesian gradient, then its product with d. [`LeafDipoles`] forms the same sums
//! for all the points of a leaf, [`LANES`](super::LANES) at a time, on the routines of
//! [`LeafP2m`](super::LeafP2m) and [`LeafL2p`](super::LeafL2p)'s gradients. With d_r = d · ρ̂,
//! d_θ = d · θ̂ and d_φ = d · φ̂ (real direction cosines times the moment's parts), the coefficient is
//!
//! ```text
//! w (k fₙ′ d_r Yₙᵐ + tₙ d_θ ∂θ Yₙᵐ + tₙ d_φ (1/sin θ) ∂φ Yₙᵐ)
//! ```
//!
//! Per batch:
//!
//! 1. ρⱼ = √(x² + y² + z²) and the directions ([`LeafDirections`]) per lane;
//! 2. fₙ and fₙ′ for n ≤ p (P2M: ĵ, by [`bessel_j_real_derivatives`] for real k and [`bessel_j`]
//!    per lane for complex k; Yukawa î by [`modified_i`] per lane, flushed below τ as `LeafP2m`'s;
//!    P2L: ĥ by [`hankel_h`] per lane, Yukawa k̂ by [`modified_k`]) and the factor w per lane
//!    (P2M e^{Im(k)ρ − β}, Yukawa e^{κρ − β}; P2L 4πik e^{β − Im(k)ρ}, Yukawa 4πκ e^{β − κρ});
//! 3. per degree the three weights aₙ = (w (k fₙ′)) d_r, bₙ = (w tₙ) d_θ, cₙ = (w tₙ) d_φ, complex in
//!    general (k is κ on Yukawa, as the reference's `form_gradient` takes it);
//! 4. per order m the columns of [`LeafHarmonics::derivative_columns`] (Q̄ₙᵐ, ∂θ Q̄ₙᵐ and
//!    Uₙᵐ = Q̄ₙᵐ / sin θ) with (cos mφ, sin mφ), and per term and plane the lane sums
//!
//!    ```text
//!    M̂ₙᵐ  += Σⱼ (aₙ Q̄ cos mφ + bₙ ∂θQ̄ cos mφ − cₙ m U sin mφ)
//!    M̂ₙ⁻ᵐ += Σⱼ (aₙ Q̄ sin mφ + bₙ ∂θQ̄ sin mφ + cₙ m U cos mφ)
//!    ```
//!
//!    (for m = 0 aₙ Q̄ + bₙ ∂θQ̄), the lanes added pairwise in `LeafP2m`'s fixed order, each sum added
//!    (+=) into the coefficient.
//!
//! The last batch is padded with the centre and zero moments: P2M's terms there are zeros (every
//! value is finite at the centre); P2L, whose radial functions have no value at the centre, gives the
//! padded lanes zero radial functions and factor. A leaf's expansion depends on its points and moments
//! in their order alone, so it is the same at every thread count and on any number of ranks.
//!
//! # Planes
//!
//! The expansion has [`LeafDipoles::p2m_planes`] or [`LeafDipoles::p2l_planes`] planes of (p + 1)²
//! values, the real plane then the imaginary plane: P2M of real moments at real k has the real plane
//! alone (the reference's imaginary plane is exactly zero), and so has Yukawa's real path with real
//! moments (`p2m_dipoles_yukawa`, `p2l_dipoles_yukawa`); with complex moments Yukawa's two planes are
//! the real expansions of Re d and Im d, each the one-plane kernel's bits on that column (the weights
//! are real there, so the complex products' parts are those products). Real moments are complex
//! moments with Im d = 0's real plane bit for bit (the same operations, with zeros).
//!
//! # Contract
//!
//! Against the reference per coefficient (`tests/helmholtz/leaf_dipoles.rs`), with N points,
//! xⱼ = kρⱼ, wₙ = √((2n + 1)/(4π)), |dⱼ| = Σₐ |dⱼₐ| and tⱼₙ = |fₙ(xⱼ)|/ρⱼ (its limit at the centre):
//!
//! ```text
//! |ΔM̂ₙᵐ| ≤ C u wₙ Σⱼ |wⱼ| |dⱼ| (|k| ((Sₙ + 3 + |xⱼ|) |fₙ′| + |xⱼ| |fₙ|) + (Sₙ′ + |xⱼ|) tⱼₙ)
//! ```
//!
//! Sₙ = (n + 1)² + N, Sₙ′ = (n + 1)³ + n(n + 1) + N: the harmonics' (n + 1)² u and their derivatives'
//! (n + 1)³ u (CH4.9a2a, CH4.9b1), the two sums over points, the three terms, and ρ by `sqrt` against
//! the reference's `hypot` through fₙ, fₙ′ and the factor (L2P's gradient contract with N and the
//! factor's condition). The tests hold C = 10.

use core::array;

use tetraleaf_math::orthonormal::{LeafDirections, LeafHarmonics, LeafScratch};
use tetraleaf_math::radial::{
    bessel_j, bessel_j_real_derivatives, hankel_h, modified_i, modified_k,
};
use tetraleaf_math::{Complex, Layout, RealScalar};
use tetraleaf_ref::helmholtz::Level;

use super::{B, under_range};

/// The moments of a leaf's points for [`LeafDipoles`], one vector: point-major, point j's
/// component a (x, y, z) at 3c j + c a, its imaginary part after it if `complex` (c = 2; c = 1 for
/// real moments), as `tetraleaf-exec`'s Helmholtz densities hold them.
#[derive(Clone, Copy, Debug)]
pub struct LeafMoments<'a, T> {
    /// The values, 3c per point.
    pub values: &'a [T],
    /// Whether each component is complex (two values) or real (one).
    pub complex: bool,
}

impl<T> LeafMoments<'_, T> {
    /// The values per point, 3c.
    pub fn columns(&self) -> usize {
        if self.complex { 6 } else { 3 }
    }
}

/// The batched dipole P2M and P2L of a leaf up to a degree (the [module documentation](self)): the
/// leaf harmonics' table. It allocates once, in [`LeafDipoles::new`], and is read-only after, so
/// one can serve every thread.
#[derive(Clone, Debug)]
pub struct LeafDipoles<T> {
    harmonics: LeafHarmonics<T>,
}

/// Which expansion a call forms.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Expansion {
    Multipole,
    Local,
}

impl<T: RealScalar> LeafDipoles<T> {
    /// The kernel for degrees up to `p`.
    pub fn new(p: usize) -> Self {
        Self {
            harmonics: LeafHarmonics::new(p),
        }
    }

    /// The largest degree.
    pub fn p(&self) -> usize {
        self.harmonics.p()
    }

    /// The planes of a multipole of `level` with these moments: 1 for real moments with real k or
    /// on Yukawa's real path, 2 otherwise ([`LeafP2m::planes`](super::LeafP2m::planes)'s).
    pub fn p2m_planes(level: &Level<T>, complex: bool) -> usize {
        if (level.k().im == T::zero() || level.is_yukawa()) && !complex {
            1
        } else {
            2
        }
    }

    /// The planes of a local of `level` with these moments: 1 for real moments on Yukawa's real
    /// path, 2 otherwise (ĥₙ is complex for real k).
    pub fn p2l_planes(level: &Level<T>, complex: bool) -> usize {
        if level.is_yukawa() && !complex { 1 } else { 2 }
    }

    /// Dipole P2M of a leaf: adds the stored multipole of degree `p` of the dipoles `moments` at
    /// `points` (offsets from the leaf's centre in the units of `level`, whose half-width is the
    /// leaf's) to `multipole`, [`p2m_planes`](Self::p2m_planes) (p + 1)² values, the real plane then
    /// the imaginary plane. The sum of [`tetraleaf_ref::helmholtz::leaf::p2m_dipoles`] (Yukawa:
    /// `p2m_dipoles_yukawa` per real column) over the points, to the contract of the [module
    /// documentation](self).
    ///
    /// # Panics
    ///
    /// If `p` exceeds the kernel's or the scratch's degree, `moments.values` does not hold
    /// [`columns`](LeafMoments::columns) values per point, or `multipole` does not have
    /// [`p2m_planes`](Self::p2m_planes) (p + 1)² values.
    pub fn p2m(
        &self,
        p: usize,
        level: &Level<T>,
        points: &[[T; 3]],
        moments: LeafMoments<'_, T>,
        scratch: &mut DipoleScratch<T>,
        multipole: &mut [T],
    ) {
        let planes = Self::p2m_planes(level, moments.complex);
        self.form(
            Expansion::Multipole,
            planes,
            p,
            level,
            points,
            moments,
            scratch,
            multipole,
        );
    }

    /// Dipole P2L: adds the stored local of degree `p` of the dipoles `moments` at `points` (offsets
    /// from the local's centre in the units of `level`, whose half-width is the local's box's, none at
    /// the centre; the FMM's lie outside the box) to `local`, [`p2l_planes`](Self::p2l_planes) (p + 1)² values. The
    /// sum of [`tetraleaf_ref::helmholtz::leaf::p2l_dipoles`] (Yukawa: `p2l_dipoles_yukawa` per real
    /// column) over the points, to the contract of the [module documentation](self).
    ///
    /// # Panics
    ///
    /// As [`p2m`](Self::p2m), with [`p2l_planes`](Self::p2l_planes), and for a point at the centre.
    pub fn p2l(
        &self,
        p: usize,
        level: &Level<T>,
        points: &[[T; 3]],
        moments: LeafMoments<'_, T>,
        scratch: &mut DipoleScratch<T>,
        local: &mut [T],
    ) {
        let planes = Self::p2l_planes(level, moments.complex);
        self.form(
            Expansion::Local,
            planes,
            p,
            level,
            points,
            moments,
            scratch,
            local,
        );
    }

    #[allow(clippy::too_many_arguments)]
    fn form(
        &self,
        expansion: Expansion,
        planes: usize,
        p: usize,
        level: &Level<T>,
        points: &[[T; 3]],
        moments: LeafMoments<'_, T>,
        scratch: &mut DipoleScratch<T>,
        out: &mut [T],
    ) {
        assert!(p <= self.p(), "degree {p} above the kernel's {}", self.p());
        assert!(
            p <= scratch.p,
            "degree {p} above the scratch's {}",
            scratch.p
        );
        let columns = moments.columns();
        assert_eq!(
            moments.values.len(),
            columns * points.len(),
            "the moments must hold {columns} values per point"
        );
        let len = Layout::new(p).len();
        assert_eq!(
            out.len(),
            planes * len,
            "the expansion must hold {} values",
            planes * len
        );
        let k = level.k();
        let real_k = k.im == T::zero();
        let yukawa = level.is_yukawa();
        let kappa = k.im;
        let (s, beta) = (level.scale(), level.damping());
        let tau = under_range::<T>();
        let flush = |x: T| if x.abs() < tau { T::zero() } else { x };
        // k in ∇̂'s radial part: κ on Yukawa (the reference's `form_gradient` there).
        let kf = if yukawa {
            Complex::new(kappa, T::zero())
        } else {
            k
        };
        // tₙ's limit at the centre for n = 1, k/(3s) (κ/(3s)); P2L has no point there.
        let at_centre = match expansion {
            Expansion::Multipole if yukawa => {
                Complex::new(kappa / (T::from_f64(3.0) * s), T::zero())
            }
            Expansion::Multipole => k * (T::one() / (T::from_f64(3.0) * s)),
            Expansion::Local => Complex::new(T::zero(), T::zero()),
        };
        let four_pi = T::from_f64(4.0) * T::PI();
        // P2L's constant factor: 4πik (4πκ on Yukawa).
        let constant = if yukawa {
            Complex::new(four_pi * kappa, T::zero())
        } else {
            Complex::new(-(four_pi * k.im), four_pi * k.re)
        };
        let e_real = (T::zero() - beta).exp();
        let degrees = p + 1;
        let DipoleScratch {
            harmonics: harmonic_scratch,
            radial,
            radial_im,
            derivative,
            derivative_im,
            one,
            one_derivative,
            one_real,
            one_real_derivative,
            weights,
            ..
        } = scratch;
        let (radial, radial_im) = (&mut radial[..degrees], &mut radial_im[..degrees]);
        let (derivative, derivative_im) =
            (&mut derivative[..degrees], &mut derivative_im[..degrees]);
        let weights = &mut weights[..6 * degrees];
        for start in (0..points.len()).step_by(B) {
            let count = B.min(points.len() - start);
            let lanes: [[T; 3]; B] = array::from_fn(|j| {
                if j < count {
                    points[start + j]
                } else {
                    [T::zero(); 3]
                }
            });
            let rho: [T; B] = array::from_fn(|j| {
                (lanes[j][0] * lanes[j][0] + lanes[j][1] * lanes[j][1] + lanes[j][2] * lanes[j][2])
                    .sqrt()
            });
            // Step 2: fₙ, fₙ′ and the factor w (real and imaginary parts).
            let zero = [T::zero(); B];
            let (w_re, w_im): ([T; B], [T; B]) = match expansion {
                Expansion::Multipole if real_k => {
                    let x: [T; B] = array::from_fn(|j| k.re * rho[j]);
                    bessel_j_real_derivatives(&x, s, radial, derivative);
                    radial_im.fill(zero);
                    derivative_im.fill(zero);
                    ([e_real; B], zero)
                }
                Expansion::Multipole if yukawa => {
                    for j in 0..B {
                        let (v, d) = (
                            &mut one_real[..degrees],
                            &mut one_real_derivative[..degrees],
                        );
                        modified_i(kappa * rho[j], s, v, Some(d));
                        for n in 0..degrees {
                            radial[n][j] = flush(v[n]);
                            derivative[n][j] = flush(d[n]);
                            radial_im[n][j] = T::zero();
                            derivative_im[n][j] = T::zero();
                        }
                    }
                    (
                        array::from_fn(|j| flush((kappa * rho[j] - beta).exp())),
                        zero,
                    )
                }
                Expansion::Multipole => {
                    for j in 0..B {
                        let (v, d) = (&mut one[..degrees], &mut one_derivative[..degrees]);
                        bessel_j(k * rho[j], s, v, Some(d));
                        for n in 0..degrees {
                            radial[n][j] = v[n].re;
                            radial_im[n][j] = v[n].im;
                            derivative[n][j] = d[n].re;
                            derivative_im[n][j] = d[n].im;
                        }
                    }
                    (array::from_fn(|j| (k.im * rho[j] - beta).exp()), zero)
                }
                Expansion::Local => {
                    let mut w = (zero, zero);
                    for j in 0..B {
                        if j >= count {
                            for n in 0..degrees {
                                radial[n][j] = T::zero();
                                radial_im[n][j] = T::zero();
                                derivative[n][j] = T::zero();
                                derivative_im[n][j] = T::zero();
                            }
                            continue;
                        }
                        if yukawa {
                            let (v, d) = (
                                &mut one_real[..degrees],
                                &mut one_real_derivative[..degrees],
                            );
                            modified_k(kappa * rho[j], s, v, Some(d));
                            for n in 0..degrees {
                                radial[n][j] = v[n];
                                derivative[n][j] = d[n];
                                radial_im[n][j] = T::zero();
                                derivative_im[n][j] = T::zero();
                            }
                            let e = (beta - kappa * rho[j]).exp();
                            w.0[j] = constant.re * e;
                        } else {
                            let (v, d) = (&mut one[..degrees], &mut one_derivative[..degrees]);
                            hankel_h(k * rho[j], s, v, Some(d));
                            for n in 0..degrees {
                                radial[n][j] = v[n].re;
                                radial_im[n][j] = v[n].im;
                                derivative[n][j] = d[n].re;
                                derivative_im[n][j] = d[n].im;
                            }
                            let e = (beta - k.im * rho[j]).exp();
                            w.0[j] = constant.re * e;
                            w.1[j] = constant.im * e;
                        }
                    }
                    w
                }
            };
            // The moments' projections on ρ̂, θ̂ and φ̂, per part (0 Re, 1 Im).
            let directions = LeafDirections::of(&lanes);
            let LeafDirections {
                cos_theta: ct,
                sin_theta: st,
                cos_phi: cp,
                sin_phi: sp,
            } = directions;
            let mut projected = [[zero; 3]; 2];
            for (part, projection) in projected.iter_mut().enumerate() {
                if part == 1 && !moments.complex {
                    break;
                }
                let c = if moments.complex { 2 } else { 1 };
                let d = |j: usize, axis: usize| {
                    if j < count {
                        moments.values[(start + j) * 3 * c + c * axis + part]
                    } else {
                        T::zero()
                    }
                };
                for j in 0..B {
                    let (dx, dy, dz) = (d(j, 0), d(j, 1), d(j, 2));
                    projection[0][j] = (st[j] * cp[j]) * dx + (st[j] * sp[j]) * dy + ct[j] * dz;
                    projection[1][j] = (ct[j] * cp[j]) * dx + (ct[j] * sp[j]) * dy - st[j] * dz;
                    projection[2][j] = cp[j] * dy - sp[j] * dx;
                }
            }
            // Step 3: per degree aₙ, bₙ, cₙ, plane 0 Re then plane 1 Im: weights[(3 plane + i) p + n].
            let inverse: [T; B] = array::from_fn(|j| {
                if rho[j] > T::zero() {
                    T::one() / rho[j]
                } else {
                    T::zero()
                }
            });
            for n in 0..degrees {
                let limit = if n == 1 {
                    at_centre
                } else {
                    Complex::new(T::zero(), T::zero())
                };
                let mut row = [[zero; 3]; 2];
                for j in 0..B {
                    // α = w (k fₙ′), β = w tₙ.
                    let fd = Complex::new(derivative[n][j], derivative_im[n][j]);
                    let t = if rho[j] > T::zero() {
                        Complex::new(radial[n][j] * inverse[j], radial_im[n][j] * inverse[j])
                    } else {
                        limit
                    };
                    let w = Complex::new(w_re[j], w_im[j]);
                    let alpha = w * (kf * fd);
                    let beta_n = w * t;
                    let factors = [alpha, beta_n, beta_n];
                    for (i, factor) in factors.into_iter().enumerate() {
                        let (d_re, d_im) = (projected[0][i][j], projected[1][i][j]);
                        row[0][i][j] = factor.re * d_re - factor.im * d_im;
                        row[1][i][j] = factor.re * d_im + factor.im * d_re;
                    }
                }
                for plane in 0..2 {
                    for i in 0..3 {
                        weights[(3 * plane + i) * degrees + n] = row[plane][i];
                    }
                }
            }
            // Step 4: the columns and the lane sums.
            let weights = &*weights;
            self.harmonics.derivative_columns(
                p,
                &lanes,
                harmonic_scratch,
                |m, q, d, u, cos, sin| {
                    let mt = T::from_f64(m as f64);
                    for (row, n) in (m..=p).enumerate() {
                        let centre = n * n + n;
                        let (q, d) = (&q[row], &d[row]);
                        for plane in 0..planes {
                            let a = &weights[(3 * plane) * degrees + n];
                            let b = &weights[(3 * plane + 1) * degrees + n];
                            let c = &weights[(3 * plane + 2) * degrees + n];
                            let coefficients = &mut out[plane * len..(plane + 1) * len];
                            if m == 0 {
                                let term: [T; B] = array::from_fn(|j| a[j] * q[j] + b[j] * d[j]);
                                coefficients[centre] = coefficients[centre] + sum(&term);
                            } else {
                                let mu: [T; B] = array::from_fn(|j| mt * u[row][j]);
                                let plus: [T; B] = array::from_fn(|j| {
                                    (a[j] * q[j] + b[j] * d[j]) * cos[j] - (c[j] * mu[j]) * sin[j]
                                });
                                let minus: [T; B] = array::from_fn(|j| {
                                    (a[j] * q[j] + b[j] * d[j]) * sin[j] + (c[j] * mu[j]) * cos[j]
                                });
                                let (i, i_minus) = (centre + m, centre - m);
                                coefficients[i] = coefficients[i] + sum(&plus);
                                coefficients[i_minus] = coefficients[i_minus] + sum(&minus);
                            }
                        }
                    }
                },
            );
        }
    }
}

/// Σⱼ aⱼ over the lanes, added pairwise in the fixed order of `LeafP2m`'s lane sums: lane j with j + 8, then
/// j with j + 4, j + 2, j + 1.
#[inline(always)]
fn sum<T: RealScalar>(a: &[T; B]) -> T {
    let eight: [T; 8] = array::from_fn(|j| a[j] + a[j + 8]);
    let four: [T; 4] = array::from_fn(|j| eight[j] + eight[j + 4]);
    let two: [T; 2] = array::from_fn(|j| four[j] + four[j + 2]);
    two[0] + two[1]
}

/// The work space of [`LeafDipoles`] up to a degree: the harmonics' columns, the radial functions
/// and their derivatives, and the weights of one batch. It allocates once, in
/// [`DipoleScratch::new`]; its size grows with p, not with the leaf's points.
#[derive(Clone, Debug)]
pub struct DipoleScratch<T> {
    p: usize,
    harmonics: LeafScratch<T, B>,
    /// fₙ per lane, its real and imaginary parts.
    radial: Vec<[T; B]>,
    radial_im: Vec<[T; B]>,
    /// fₙ′ per lane, its real and imaginary parts.
    derivative: Vec<[T; B]>,
    derivative_im: Vec<[T; B]>,
    /// One lane's complex fₙ and fₙ′.
    one: Vec<Complex<T>>,
    one_derivative: Vec<Complex<T>>,
    /// One lane's real fₙ and fₙ′ on Yukawa's path.
    one_real: Vec<T>,
    one_real_derivative: Vec<T>,
    /// aₙ, bₙ, cₙ per plane, p + 1 rows each.
    weights: Vec<[T; B]>,
}

impl<T: RealScalar> DipoleScratch<T> {
    /// Work space for degrees up to `p`.
    pub fn new(p: usize) -> Self {
        let degrees = p + 1;
        let zero = Complex::new(T::zero(), T::zero());
        Self {
            p,
            harmonics: LeafScratch::new(p),
            radial: vec![[T::zero(); B]; degrees],
            radial_im: vec![[T::zero(); B]; degrees],
            derivative: vec![[T::zero(); B]; degrees],
            derivative_im: vec![[T::zero(); B]; degrees],
            one: vec![zero; degrees],
            one_derivative: vec![zero; degrees],
            one_real: vec![T::zero(); degrees],
            one_real_derivative: vec![T::zero(); degrees],
            weights: vec![[T::zero(); B]; 6 * degrees],
        }
    }

    /// The largest degree.
    pub fn p(&self) -> usize {
        self.p
    }
}
