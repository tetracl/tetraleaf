//! The pair chain of the Helmholtz exponential M2L on one level (Helmholtz CH6.1c;
//! CONVENTIONS §3.15, "Exponential M2L"): a stored multipole to plane waves, a shift, the
//! waves to a stored local, along any of the six directions of §3.14.
//!
//! # The representation
//!
//! The level's units are those of [`HelmholtzTables`](crate::helmholtz::HelmholtzTables):
//! half-width 1, k̂ = k r_l, a box represents r_l φ̃. The waves work in box widths
//! u = v/2, with κ = k w_l = 2k̂, where for ŝ = (t cos α, t sin α, iλ)/κ (ŝ·ŝ = 1)
//!
//! e^{iκŝ·u} = e^{−λ u_z + i t (u_x cos α + u_y sin α)}.
//!
//! The quadrature of [`super::quadrature`] (or of `tetraleaf_ref`'s generator) represents
//! e^{iκ|u|}/|u| = iκ h₀(κ|u|) by such waves for 1 ≤ u_z ≤ 4, |u_x|, |u_y| ≤ 4, and the
//! solid harmonics of ∇/(iκ) carry it to every degree:
//!
//! hₙ(κ|u|) Yₙᵐ(û) = 1/(iⁿ⁺¹ κ) ∫ dλ (1/2π) ∫ dα Yₙᵐ(ŝ) e^{iκŝ·u},   u_z > 0.
//!
//! Yₙ^{±m}(ŝ) is κ⁻ⁿ cₙₘ 𝒫̄ₙᵐ(iλ, t; κ²) {cos mα, sin mα}, 𝒫̄ₙᵐ the solid normalised
//! Legendre polynomial of [`harmonic_factors`] and cₙₘ = √((2 − δₘ₀)(2n + 1)/(4π)). With
//! the stored form M = e^β sⁿ M̂ of §3.15 and its power scale folded into the arguments,
//! the factor of node k is
//!
//! Pₖ(n, m) = i⁻ⁿ cₙₘ 𝒫̄ₙᵐ((s/κ) iλₖ, (s/κ) tₖ; s²),
//!
//! a polynomial, finite as κ → 0 (|s/κ| = √3/2 where s < 1). The **up waves** of a stored
//! multipole (target above) represent its r_l φ̃, r_l φ̃(c + w u) = Σₖ Σⱼ X e^{iκŝ·u}:
//!
//! X(λₖ, αⱼ) = 2π e^β (wₖ/Nₖ) Σ_{m ≤ Fₖ'} [Aₖ(m) cos mαⱼ + Bₖ(m) sin mαⱼ],
//! Aₖ(m) = Σₙ Pₖ(n, m) M̂ₙ^{+m},  Bₖ(m) = Σₙ Pₖ(n, m) M̂ₙ^{−m},
//!
//! with Fₖ' = min(Fₖ, p); the **down waves** (target below, e^{+λ u_z}) take
//! (−1)ⁿ⁻ᵐ Pₖ(n, m). A shift by d (box widths, the direction's frame) multiplies node
//! (k, j) by e^{∓λₖ d_z + i tₖ (d_x cos αⱼ + d_y sin αⱼ)} (up: −). From the incoming waves
//! V at the target's centre, by e^{iκŝ·u} = 4π Σₙ iⁿ jₙ(κ|u|) Σₘ Yₙᵐ(ŝ) Yₙᵐ(û),
//!
//! L̂ₙ^{+m} += 4π e^β (−1)ⁿ Pₖ(n, m) Σⱼ V cos mαⱼ,  L̂ₙ^{−m} the same with sin mαⱼ,
//!
//! for m ≤ min(Fₖ', n), with (−1)ⁿ⁻ᵐ more for down waves. Every wave value is complex
//! (the real basis has no conjugate symmetry to halve them, unlike §3.14's): Σₖ Nₖ
//! complex values per direction, stored as the real parts, then the imaginary parts,
//! node k's from [`NodeBlock::start`].
//!
//! # Yukawa
//!
//! For k = iκ (Helmholtz CH2.1d2) κ = 2k̂ lies on the imaginary axis, in FMM3D's first column
//! of domains, and every node is real: type 1 λ = √(x² + |κ|²), t = x; type 2 (Re κ = 0, no
//! bend) λ = 100x + |κ|, t = √(λ² − |κ|²); the weights real. Then (s/κ) iλ is real and
//! (s/κ) t imaginary, so Pₖ(n, m) = i⁻ⁿ (−i)ᵐ × real. Yukawa's real form (CONVENTIONS §3.15)
//! stores M̂^Y = i⁻ⁿ M̂ and L̂^Y = iⁿ L̂ of the same field, so the chain above at k = iκ takes
//! M̂ = iⁿ M̂^Y and gives L̂^Y = iⁿ L̂: the level folds iⁿ into both factor tables (Pₖ's i⁻ⁿ
//! cancels exactly, so the factors are cₙₘ 𝒫̄ₙᵐ times the weights, no rounding added) and
//! keeps the real part of the local ([`PlaneWaveLevel::local_planes`] is 1). One real
//! multipole plane in (each real charge column its own), one real local plane out; the
//! modes, waves, shifts and sums stay complex. The waves of a real multipole are
//! conjugate-symmetric in α (X(α + π) = X̄(α)), as §3.14's are, and so is every shift factor at a
//! real offset (λₖ and tₖ real), so the incoming waves are too. A level built **halved**
//! ([`PlaneWaveLevel::halved`], `merge::PlaneWaveM2l::build`'s `halved`; Helmholtz CH2.1d3d) keeps
//! of a node with Nₖ even only the values j < Nₖ/2 ([`NodeBlock::len`] Nₖ/2, [`NodeBlock::full`] Nₖ): its waves, shifts and merge
//! run on half the values, and [`PlaneWaveLevel::sums_from_waves`] forms each order's half sum
//! S'ₘ and then Sₘ = S'ₘ + (−1)ᵐ S̄'ₘ (2 Re S'ₘ for m even, 2i Im S'ₘ for m odd), the sum over
//! every value up to rounding. A node with Nₖ odd keeps all its values. Halving is Yukawa's
//! alone; elsewhere `halved` changes nothing.
//!
//! # Directions and frames
//!
//! The six directions and their frames are §3.14's ([`Direction`], [`FRAMES`]). The
//! multipole goes into frame f by Oⁿ(Q) per degree and the local back by Oⁿ(Q)ᵀ (§3.15,
//! "Rotations": the basis is orthonormal, so the K and S of §3.14 do not appear), Oⁿ the
//! blocks of `CubeTransforms` (Helmholtz CH3.2b) for the two cube rotations of frames 1
//! and 2, built for those two alone.
//!
//! # The steps
//!
//! | Step | Here | Work per box |
//! | --- | --- | --- |
//! | the multipole into a frame | [`rotate_multipole`](PlaneWaveLevel::rotate_multipole) | O(p³) |
//! | its modes Aₖ(m), Bₖ(m), up and down | [`outgoing_modes`](PlaneWaveLevel::outgoing_modes) | O(s p²) |
//! | the waves from the modes | [`waves_from_modes`](PlaneWaveLevel::waves_from_modes) | O(W F) |
//! | a shift, an accumulation | [`shift_factors`](PlaneWaveLevel::shift_factors), [`shift_add`] | O(W) |
//! | the sums Σⱼ V cos mαⱼ, Σⱼ V sin mαⱼ | [`sums_from_waves`](PlaneWaveLevel::sums_from_waves) | O(W F) |
//! | the local from the sums | [`add_local_from_sums`](PlaneWaveLevel::add_local_from_sums) | O(s p²) |
//! | the local back from the frame | [`add_local_from_frame`](PlaneWaveLevel::add_local_from_frame) | O(p³) |
//!
//! W = Σₖ Nₖ and F the largest Fₖ' + 1. Each step runs in a fixed order and rounds every
//! product and sum apart; the tables are built in f64 and rounded to T, the shift factors
//! of [`m2l`](PlaneWaveLevel::m2l) are formed in f64 per call. [`PlaneWaveLevel::m2l`]
//! translates one V pair by these steps with one shift, from the source's centre to the
//! target's: the slower path that merge and shift (Helmholtz CH6.1d) equals to rounding.
//!
//! `tests/helmholtz/plane_wave_pair.rs` checks it against RCR (`HelmholtzTables::m2l`) on
//! every V offset, with FMM3D's and with generated quadratures; the identities are checked
//! in mpmath by `tools/fixtures/check_3_15_plane_wave.py`.

use core::f64::consts::{PI, TAU};

use tetraleaf_math::{Complex, Layout, RealScalar};
use tetraleaf_ref::helmholtz::Level;

use super::quadrature::Quadrature;
use crate::geometry::{M2L_OFFSET_COUNT, m2l_offsets};
use crate::helmholtz::classes::rotation_blocks;
use crate::helmholtz::shared::SharedValues;
use crate::plane_wave::geometry::Direction;
use crate::symmetry::SignedPermutation;

#[cfg(doc)]
use crate::plane_wave::FRAMES;

/// The complex scalar of the builders.
type C = Complex<f64>;

/// The 316 V-list offsets in table order (CONVENTIONS §3.12).
const OFFSETS: [[i64; 3]; M2L_OFFSET_COUNT] = m2l_offsets();

/// The nodes of a quadrature, from either source: CH6.1a's [`Quadrature`] or
/// `tetraleaf_ref::helmholtz::plane_wave::Quadrature` (its accessors of the same names).
#[derive(Clone, Copy, Debug)]
pub struct Nodes<'a> {
    /// The decay rates λₖ.
    pub lambda: &'a [Complex<f64>],
    /// The transverse wavenumbers tₖ = √(λₖ² + κ²).
    pub t: &'a [Complex<f64>],
    /// The weights wₖ (of dλ).
    pub weights: &'a [Complex<f64>],
    /// The α counts Nₖ.
    pub alpha: &'a [usize],
    /// The Fourier counts Fₖ: a source's orders |m| ≤ Fₖ are kept at λₖ.
    pub fourier: &'a [usize],
}

/// Where one λ node's values lie in the waves, the modes and the tables.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct NodeBlock {
    /// Its first value among the W complex wave values of a direction.
    pub start: usize,
    /// Its values: Nₖ, or Nₖ/2 on a halved level where Nₖ is even (the module documentation,
    /// "Yukawa").
    pub len: usize,
    /// Its α count Nₖ: the angles are αⱼ = 2πj/Nₖ for j < `len`.
    pub full: usize,
    /// Its orders m = 0..`orders`, Fₖ' + 1 = min(Fₖ, p) + 1.
    pub orders: usize,
    /// Its first order among all the nodes' orders, Σ_{l<k} (F_l' + 1).
    pub mode_start: usize,
    /// Its first value in the cos and sin tables: `orders` rows of `len`, row m at
    /// `trig + m len`.
    pub trig: usize,
    /// Its first factor: for m = 0..`orders`, the degrees n = m..=p.
    pub factor: usize,
}

/// One level's tables of the exponential M2L (the [module documentation](self)).
#[derive(Clone, Debug)]
pub struct PlaneWaveLevel<T: RealScalar> {
    k_hat: C,
    p: usize,
    lambda: SharedValues<C>,
    t: SharedValues<C>,
    blocks: Vec<NodeBlock>,
    /// The wave values W = Σₖ Nₖ.
    waves: usize,
    /// The orders Σₖ (Fₖ' + 1).
    orders: usize,
    /// cos αⱼ and sin αⱼ per wave value, in f64, for the shift factors.
    alpha_cos: SharedValues<f64>,
    alpha_sin: SharedValues<f64>,
    /// cos mαⱼ and sin mαⱼ per node, order and value ([`NodeBlock::trig`]).
    cos: SharedValues<T>,
    sin: SharedValues<T>,
    /// 2π e^β (wₖ/Nₖ) Pₖ(n, m), real and imaginary parts ([`NodeBlock::factor`]).
    out_re: SharedValues<T>,
    out_im: SharedValues<T>,
    /// 4π e^β (−1)ⁿ Pₖ(n, m).
    in_re: SharedValues<T>,
    in_im: SharedValues<T>,
    /// Oⁿ(Q) of frames 1 and 2, per degree row-major at Σ_{i<n} (2i + 1)².
    frames: [SharedValues<T>; 2],
    /// Whether some node keeps half its values (Helmholtz CH2.1d3d).
    halved: bool,
}

/// The scratch of [`PlaneWaveLevel::m2l`] and [`PlaneWaveLevel::waves_of`], made by
/// [`PlaneWaveLevel::scratch`].
#[derive(Clone, Debug)]
pub struct PlaneWaveLevelScratch<T> {
    frame: Vec<T>,
    modes: Vec<T>,
    up: Vec<T>,
    down: Vec<T>,
    incoming: Vec<T>,
    factors: Vec<T>,
    sums: Vec<T>,
    local: Vec<T>,
}

/// Writes cₙₘ 𝒫̄ₙᵐ(z, ρ; r²), 0 ≤ m ≤ n ≤ p, to `out` at
/// `tetraleaf_math::orthonormal::legendre::index(n, m)`: the polar factors of the
/// orthonormal solid harmonics of CONVENTIONS §3.15 at a point x = (ρ cos α, ρ sin α, z),
/// complex or real, with r² = x·x, so that rⁿ Yₙ^{±m}(x̂) = out[(n, m)] {cos mα, sin mα},
/// cₙₘ = √((2 − δₘ₀)(2n + 1)/(4π)). 𝒫̄ₙᵐ is rⁿ P̄ₙᵐ(z/r) for the normalised Legendre
/// functions of `tetraleaf_math::orthonormal::legendre` (no Condon–Shortley phase), a
/// polynomial in z, ρ and r², by their recursion in n per order m:
///
/// 𝒫̄ₘᵐ = Πᵢ₌₁..ₘ √((2i − 1)/(2i)) ρᵐ,  𝒫̄ₘ₊₁ᵐ = √(2m + 1) z 𝒫̄ₘᵐ,
/// 𝒫̄ₙᵐ = ((2n − 1) z 𝒫̄ₙ₋₁ᵐ − cₙ₋₁ r² 𝒫̄ₙ₋₂ᵐ) / cₙ,  cₙ = √((n − m)(n + m)).
///
/// In f64; the plain recursion, which the degrees of the low-frequency levels (p of a few
/// tens) do not strain.
///
/// # Panics
///
/// If `out.len()` is not (p + 1)(p + 2)/2.
pub fn harmonic_factors(p: usize, z: C, rho: C, r2: C, out: &mut [C]) {
    assert_eq!(out.len(), (p + 1) * (p + 2) / 2, "factor slice length");
    let index = |n: usize, m: usize| n * (n + 1) / 2 + m;
    let mut start = C::new(1.0, 0.0);
    for m in 0..=p {
        if m > 0 {
            start = start * rho * ((2 * m - 1) as f64 / (2 * m) as f64).sqrt();
        }
        let mut previous = C::new(0.0, 0.0);
        let mut current = start;
        for n in m..=p {
            if n == m + 1 {
                previous = current;
                current = z * current * ((2 * m + 1) as f64).sqrt();
            } else if n > m + 1 {
                let c = |n: usize| (((n - m) * (n + m)) as f64).sqrt();
                let next = (z * current * (2 * n - 1) as f64 - r2 * previous * c(n - 1)) / c(n);
                previous = current;
                current = next;
            }
            let norm = if m == 0 { 1.0 } else { 2.0 };
            out[index(n, m)] = current * (norm * (2 * n + 1) as f64 / (4.0 * PI)).sqrt();
        }
    }
}

/// `acc` += `waves` · `factors` value by value, complex, on split planes of equal length:
/// per value the real part re_a re_f − im_a im_f and the imaginary part
/// re_a im_f + im_a re_f added, each product and sum rounded apart.
///
/// # Panics
///
/// If the three slices differ in length or have an odd length.
pub fn shift_add<T: RealScalar>(acc: &mut [T], waves: &[T], factors: &[T]) {
    assert!(
        acc.len() == waves.len() && waves.len() == factors.len() && acc.len().is_multiple_of(2),
        "wave slice lengths"
    );
    let w = acc.len() / 2;
    let (acc_re, acc_im) = acc.split_at_mut(w);
    let (x_re, x_im) = waves.split_at(w);
    let (f_re, f_im) = factors.split_at(w);
    for i in 0..w {
        acc_re[i] = acc_re[i] + (x_re[i] * f_re[i] - x_im[i] * f_im[i]);
        acc_im[i] = acc_im[i] + (x_re[i] * f_im[i] + x_im[i] * f_re[i]);
    }
}

/// The element of O_h that rotates vectors into `frame` ≥ 1 as [`Direction::rotate`].
fn frame_element(frame: usize) -> SignedPermutation {
    let direction = Direction::ALL[2 * frame];
    let unit = |a: usize| -> [i64; 3] { core::array::from_fn(|i| i64::from(i == a)) };
    SignedPermutation::all()
        .into_iter()
        .find(|g| (0..3).all(|a| g.apply(unit(a)) == direction.rotate(unit(a))))
        .expect("each frame's rotation is a cube element")
}

/// Whether the level's k̂ is one this module serves: finite with Re k̂ > 0 and Im k̂ ≥ 0, or
/// Yukawa's k̂ = iκ̂ with κ̂ > 0.
fn served(k_hat: C) -> bool {
    k_hat.re.is_finite()
        && k_hat.im.is_finite()
        && ((k_hat.re > 0.0 && k_hat.im >= 0.0) || is_yukawa(k_hat))
}

/// Whether k̂ = iκ̂ with κ̂ > 0, Yukawa's real path (CONVENTIONS §3.15, "Yukawa's real form").
fn is_yukawa(k_hat: C) -> bool {
    k_hat.re == 0.0 && k_hat.im > 0.0
}

/// iⁿ for an integer n.
fn i_pow(n: i64) -> C {
    match n.rem_euclid(4) {
        0 => C::new(1.0, 0.0),
        1 => C::new(0.0, 1.0),
        2 => C::new(-1.0, 0.0),
        _ => C::new(0.0, -1.0),
    }
}

/// A level's tables before their values (Helmholtz CH4.0j): k̂, p, the nodes and the
/// blocks of [`PlaneWaveLevel::from_nodes`]. Its parts are each node's values (the cos and
/// sin of mαⱼ and the factors Pₖ(n, m)), then the two frames' rotation blocks, each a
/// function of the layout and its number alone, so a build may compute them as parts
/// (`super::merge`); [`with_parts`](Self::with_parts) puts them together in order.
/// `from_nodes` is the parts in turn, the same bits.
#[derive(Clone, Debug)]
pub(crate) struct LevelLayout<'a> {
    k_hat: C,
    p: usize,
    nodes: Nodes<'a>,
    blocks: Vec<NodeBlock>,
    waves: usize,
    orders: usize,
    trig: usize,
    factor: usize,
    halved: bool,
}

/// One part of a [`LevelLayout`]: a node's values, or a frame's rotation blocks.
#[derive(Clone, Debug)]
pub(crate) enum LevelPart<T> {
    /// cos αⱼ and sin αⱼ (f64), cos mαⱼ and sin mαⱼ, then the outgoing and incoming
    /// factors' real and imaginary parts, of one node.
    Node([Vec<f64>; 2], [Vec<T>; 6]),
    /// Oⁿ(Q) of one frame.
    Frame(Vec<T>),
}

impl<'a> LevelLayout<'a> {
    /// The layout of the level with k̂ = k r_l at degree p with `nodes`, `halved` on Yukawa's
    /// real path: each node with Nₖ even keeps Nₖ/2 values (the module documentation, "Yukawa";
    /// Helmholtz CH2.1d3d). `halved` changes nothing for real and complex k.
    ///
    /// # Panics
    ///
    /// As [`PlaneWaveLevel::from_nodes`].
    pub(crate) fn new(k_hat: Complex<f64>, p: usize, nodes: Nodes<'a>, halved: bool) -> Self {
        assert!(
            served(k_hat),
            "k̂ must be finite with Re > 0 and Im ≥ 0, or Yukawa's Re = 0 and Im > 0"
        );
        let s = nodes.lambda.len();
        assert!(
            [
                nodes.t.len(),
                nodes.weights.len(),
                nodes.alpha.len(),
                nodes.fourier.len()
            ]
            .iter()
            .all(|&n| n == s),
            "node slices of different lengths"
        );
        assert!(nodes.alpha.iter().all(|&n| n >= 1), "an α count of 0");
        let mut blocks = Vec::with_capacity(s);
        let (mut waves, mut orders, mut trig, mut factor) = (0, 0, 0, 0);
        let halve = halved && is_yukawa(k_hat);
        let mut any_halved = false;
        for k in 0..s {
            let full = nodes.alpha[k];
            let half = halve && full.is_multiple_of(2);
            any_halved |= half;
            let block = NodeBlock {
                start: waves,
                len: if half { full / 2 } else { full },
                full,
                orders: nodes.fourier[k].min(p) + 1,
                mode_start: orders,
                trig,
                factor,
            };
            waves += block.len;
            orders += block.orders;
            trig += block.orders * block.len;
            factor += (0..block.orders).map(|m| p + 1 - m).sum::<usize>();
            blocks.push(block);
        }
        Self {
            k_hat,
            p,
            nodes,
            blocks,
            waves,
            orders,
            trig,
            factor,
            halved: any_halved,
        }
    }

    /// The layout of [`PlaneWaveLevel::new`]: CH6.1a's quadrature of κ = 2k̂, halved as
    /// [`new`](Self::new).
    ///
    /// # Panics
    ///
    /// As [`PlaneWaveLevel::new`].
    pub(crate) fn of_quadrature(
        k_hat: Complex<f64>,
        p: usize,
        quadrature: &'a Quadrature,
        halved: bool,
    ) -> Self {
        assert!(
            quadrature.kappa() == k_hat * 2.0,
            "the quadrature's κ = {} is not 2k̂ = {}",
            quadrature.kappa(),
            k_hat * 2.0
        );
        Self::new(
            k_hat,
            p,
            Nodes {
                lambda: quadrature.lambda(),
                t: quadrature.t(),
                weights: quadrature.weights(),
                alpha: quadrature.alpha_counts(),
                fourier: quadrature.fourier_counts(),
            },
            halved,
        )
    }

    /// The parts: one per node, then one per frame.
    pub(crate) fn parts(&self) -> usize {
        self.blocks.len() + 2
    }

    /// Part `i` of [`parts`](Self::parts).
    pub(crate) fn part<T: RealScalar>(&self, i: usize) -> LevelPart<T> {
        let cast = |v: f64| T::from_f64(v);
        let p = self.p;
        let Some(b) = self.blocks.get(i) else {
            let frame = i - self.blocks.len() + 1;
            return LevelPart::Frame(
                rotation_blocks(p, frame_element(frame))
                    .into_iter()
                    .map(cast)
                    .collect(),
            );
        };
        let k = i;
        // The values kept, and the α count of the angles (Nₖ; Nₖ/2 values on a halved node).
        let (n, full) = (b.len, b.full);
        let (mut alpha_cos, mut alpha_sin) = (Vec::with_capacity(n), Vec::with_capacity(n));
        for j in 0..n {
            let (sa, ca) = (TAU * j as f64 / full as f64).sin_cos();
            alpha_cos.push(ca);
            alpha_sin.push(sa);
        }
        let (mut cos, mut sin) = (
            Vec::with_capacity(b.orders * n),
            Vec::with_capacity(b.orders * n),
        );
        for m in 0..b.orders {
            for j in 0..n {
                // mαⱼ reduced exactly: m j mod N of the N equal steps.
                let (sa, ca) = (TAU * ((m * j) % full) as f64 / full as f64).sin_cos();
                cos.push(cast(ca));
                sin.push(cast(sa));
            }
        }

        let level = Level::new(self.k_hat, 1.0);
        let (scale, beta) = (level.scale(), level.damping());
        let kappa = self.k_hat * 2.0;
        let sk = C::new(scale, 0.0) / kappa;
        let r2 = C::new(scale * scale, 0.0);
        let growth = beta.exp();
        let mut harmonic = vec![C::new(0.0, 0.0); (p + 1) * (p + 2) / 2];
        let len = (0..b.orders).map(|m| p + 1 - m).sum::<usize>();
        let (mut out_re, mut out_im) = (Vec::with_capacity(len), Vec::with_capacity(len));
        let (mut in_re, mut in_im) = (Vec::with_capacity(len), Vec::with_capacity(len));
        let z = sk * C::i() * self.nodes.lambda[k];
        let rho = sk * self.nodes.t[k];
        harmonic_factors(p, z, rho, r2, &mut harmonic);
        let outgoing = self.nodes.weights[k] * (TAU * growth / b.full as f64);
        let incoming = 4.0 * PI * growth;
        // Yukawa's real form (CONVENTIONS §3.15) stores M̂^Y = i⁻ⁿ M̂ and L̂^Y = iⁿ L̂: iⁿ folded
        // into both factors cancels Pₖ's i⁻ⁿ exactly (the module documentation, "Yukawa").
        let yukawa = is_yukawa(self.k_hat);
        for m in 0..b.orders {
            for n in m..=p {
                let harmonic = harmonic[n * (n + 1) / 2 + m];
                let pnm = if yukawa {
                    harmonic
                } else {
                    i_pow(-(n as i64)) * harmonic
                };
                let o = outgoing * pnm;
                let sign = if n % 2 == 0 { 1.0 } else { -1.0 };
                let i = pnm * (incoming * sign);
                out_re.push(cast(o.re));
                out_im.push(cast(o.im));
                in_re.push(cast(i.re));
                in_im.push(cast(i.im));
            }
        }
        LevelPart::Node(
            [alpha_cos, alpha_sin],
            [cos, sin, out_re, out_im, in_re, in_im],
        )
    }

    /// The level's tables from its parts, `parts[i]` = [`part`](Self::part)`(i)`.
    ///
    /// # Panics
    ///
    /// Unless `parts` holds every part in order.
    pub(crate) fn with_parts<T: RealScalar>(self, parts: Vec<LevelPart<T>>) -> PlaneWaveLevel<T> {
        assert_eq!(parts.len(), self.parts(), "every part of the level");
        let (mut alpha_cos, mut alpha_sin) = (
            Vec::with_capacity(self.waves),
            Vec::with_capacity(self.waves),
        );
        let (mut cos, mut sin) = (Vec::with_capacity(self.trig), Vec::with_capacity(self.trig));
        let (mut out_re, mut out_im) = (
            Vec::with_capacity(self.factor),
            Vec::with_capacity(self.factor),
        );
        let (mut in_re, mut in_im) = (
            Vec::with_capacity(self.factor),
            Vec::with_capacity(self.factor),
        );
        let mut frames = Vec::with_capacity(2);
        for part in parts {
            match part {
                LevelPart::Node([ac, as_], [c, s, o_re, o_im, i_re, i_im]) => {
                    alpha_cos.extend(ac);
                    alpha_sin.extend(as_);
                    cos.extend(c);
                    sin.extend(s);
                    out_re.extend(o_re);
                    out_im.extend(o_im);
                    in_re.extend(i_re);
                    in_im.extend(i_im);
                }
                LevelPart::Frame(f) => frames.push(f),
            }
        }
        let Ok(frames) = <[Vec<T>; 2]>::try_from(frames) else {
            panic!("two frames, after the nodes");
        };
        assert!(
            alpha_cos.len() == self.waves && cos.len() == self.trig && out_re.len() == self.factor,
            "the nodes' parts before the frames"
        );
        let nodes = [self.nodes.lambda.to_vec(), self.nodes.t.to_vec()].map(owned);
        self.assemble(
            nodes,
            [alpha_cos, alpha_sin].map(owned),
            [cos, sin, out_re, out_im, in_re, in_im].map(owned),
            frames.map(owned),
        )
    }

    pub(super) fn assemble<T: RealScalar>(
        self,
        [lambda, t]: [SharedValues<C>; 2],
        [alpha_cos, alpha_sin]: [SharedValues<f64>; 2],
        [cos, sin, out_re, out_im, in_re, in_im]: [SharedValues<T>; 6],
        frames: [SharedValues<T>; 2],
    ) -> PlaneWaveLevel<T> {
        assert_eq!(lambda.len(), self.blocks.len());
        assert_eq!(t.len(), self.blocks.len());
        assert_eq!(alpha_cos.len(), self.waves);
        assert_eq!(alpha_sin.len(), self.waves);
        assert_eq!(cos.len(), self.trig);
        assert_eq!(sin.len(), self.trig);
        assert!(
            [&out_re, &out_im, &in_re, &in_im]
                .iter()
                .all(|v| v.len() == self.factor)
        );
        assert!(
            frames
                .iter()
                .all(|v| v.len() == tetraleaf_math::rotation::blocks_len(self.p))
        );
        PlaneWaveLevel {
            k_hat: self.k_hat,
            p: self.p,
            lambda,
            t,
            blocks: self.blocks,
            waves: self.waves,
            orders: self.orders,
            alpha_cos,
            alpha_sin,
            cos,
            sin,
            out_re,
            out_im,
            in_re,
            in_im,
            frames,
            halved: self.halved,
        }
    }
}

pub(super) fn owned<T>(values: Vec<T>) -> SharedValues<T> {
    SharedValues::owned(std::sync::Arc::new(values))
}

impl<T: RealScalar> PlaneWaveLevel<T> {
    pub(super) fn node_values(&self) -> [&[C]; 2] {
        [&self.lambda, &self.t]
    }

    pub(super) fn angles(&self) -> [&[f64]; 2] {
        [&self.alpha_cos, &self.alpha_sin]
    }

    /// The tables of the level with k̂ = k r_l (the [module documentation](self)) at degree
    /// p, with CH6.1a's quadrature of κ = 2k̂.
    ///
    /// # Panics
    ///
    /// If the quadrature's κ is not 2k̂, and as [`from_nodes`](Self::from_nodes).
    pub fn new(k_hat: Complex<f64>, p: usize, quadrature: &Quadrature) -> Self {
        let layout = LevelLayout::of_quadrature(k_hat, p, quadrature, false);
        let parts = (0..layout.parts()).map(|i| layout.part::<T>(i)).collect();
        layout.with_parts(parts)
    }

    /// [`new`](Self::new) with Yukawa's waves halved by their conjugate symmetry (the [module
    /// documentation](self), "Yukawa"; Helmholtz CH2.1d3d): on real and complex k `new` bit for bit.
    ///
    /// # Panics
    ///
    /// As [`new`](Self::new).
    pub fn halved(k_hat: Complex<f64>, p: usize, quadrature: &Quadrature) -> Self {
        let layout = LevelLayout::of_quadrature(k_hat, p, quadrature, true);
        let parts = (0..layout.parts()).map(|i| layout.part::<T>(i)).collect();
        layout.with_parts(parts)
    }

    /// The tables of the level with k̂ = k r_l at degree p with the nodes of a quadrature
    /// of κ = 2k̂ (for instance `tetraleaf_ref`'s generated one). Builds in f64 and rounds to
    /// T; allocates.
    ///
    /// # Panics
    ///
    /// Unless k̂ is finite with Re k̂ > 0 and Im k̂ ≥ 0, or Yukawa's k̂ = iκ̂ with κ̂ > 0, the node
    /// slices have one length, and every Nₖ ≥ 1.
    pub fn from_nodes(k_hat: Complex<f64>, p: usize, nodes: Nodes<'_>) -> Self {
        let layout = LevelLayout::new(k_hat, p, nodes, false);
        let parts = (0..layout.parts()).map(|i| layout.part::<T>(i)).collect();
        layout.with_parts(parts)
    }

    /// k̂ = k r_l.
    pub fn k_hat(&self) -> Complex<f64> {
        self.k_hat
    }

    /// The degree p.
    pub fn p(&self) -> usize {
        self.p
    }

    /// Whether the level is Yukawa's real path, k̂ = iκ̂ (the [module documentation](self),
    /// "Yukawa"): one real multipole plane in, one real local plane out.
    pub fn is_yukawa(&self) -> bool {
        is_yukawa(self.k_hat)
    }

    /// Whether some node keeps half its values (the [module documentation](self), "Yukawa"; Helmholtz
    /// CH2.1d3d): a halved Yukawa level with a node of even Nₖ.
    pub fn is_halved(&self) -> bool {
        self.halved
    }

    /// The planes of a local, 1 on Yukawa's real path, else 2.
    pub fn local_planes(&self) -> usize {
        if self.is_yukawa() { 1 } else { 2 }
    }

    /// The nodes' blocks.
    pub fn blocks(&self) -> &[NodeBlock] {
        &self.blocks
    }

    /// The reals of the waves of one direction, 2W (W = Σₖ Nₖ complex values).
    pub fn wave_len(&self) -> usize {
        2 * self.waves
    }

    /// The reals of the modes of [`outgoing_modes`](Self::outgoing_modes), 8 per order
    /// and node.
    pub fn mode_len(&self) -> usize {
        8 * self.orders
    }

    /// The reals of the sums of [`sums_from_waves`](Self::sums_from_waves), 4 per order
    /// and node.
    pub fn sum_len(&self) -> usize {
        4 * self.orders
    }

    /// cos mαⱼ per node, order and value, row m of node k at [`NodeBlock::trig`] + m
    /// [`NodeBlock::len`]: the
    /// table [`waves_from_modes`](Self::waves_from_modes) and
    /// [`sums_from_waves`](Self::sums_from_waves) read (Helmholtz CH7.5d1, for a device).
    pub fn cos_table(&self) -> &[T] {
        &self.cos
    }

    /// sin mαⱼ, as [`cos_table`](Self::cos_table).
    pub fn sin_table(&self) -> &[T] {
        &self.sin
    }

    /// The outgoing factors 2π e^β (wₖ/Nₖ) Pₖ(n, m), real and imaginary parts, per node k
    /// from [`NodeBlock::factor`], for m = 0..`orders` the degrees n = m..=p: the factors
    /// [`outgoing_modes`](Self::outgoing_modes) reads (Helmholtz CH7.5d1, for a device).
    pub fn outgoing_factors(&self) -> (&[T], &[T]) {
        (&self.out_re, &self.out_im)
    }

    /// The incoming factors 4π e^β (−1)ⁿ Pₖ(n, m) (on Yukawa with iⁿ folded in), as
    /// [`outgoing_factors`](Self::outgoing_factors): the factors
    /// [`add_local_from_sums`](Self::add_local_from_sums) reads.
    pub fn incoming_factors(&self) -> (&[T], &[T]) {
        (&self.in_re, &self.in_im)
    }

    /// Oⁿ(Q) of `frame` (1 or 2), per degree row-major at Σ_{i<n} (2i + 1)²: the blocks
    /// [`rotate_multipole`](Self::rotate_multipole) and
    /// [`add_local_from_frame`](Self::add_local_from_frame) read (Helmholtz CH7.5d1).
    ///
    /// # Panics
    ///
    /// If `frame` is not 1 or 2.
    pub fn frame_blocks(&self, frame: usize) -> &[T] {
        assert!(matches!(frame, 1 | 2), "frame {frame}");
        &self.frames[frame - 1]
    }

    pub(super) fn bytes_on_rank(&self) -> usize {
        self.lambda.bytes_on_rank()
            + self.t.bytes_on_rank()
            + self.alpha_cos.bytes_on_rank()
            + self.alpha_sin.bytes_on_rank()
            + [
                &self.cos,
                &self.sin,
                &self.out_re,
                &self.out_im,
                &self.in_re,
                &self.in_im,
            ]
            .into_iter()
            .chain(&self.frames)
            .map(SharedValues::bytes_on_rank)
            .sum::<usize>()
    }

    /// The bytes of the tables: the nodes and the α angles in f64, the cos, sin, factor
    /// and frame tables in T.
    pub fn bytes(&self) -> usize {
        let f64s =
            2 * (self.lambda.len() + self.t.len()) + self.alpha_cos.len() + self.alpha_sin.len();
        let ts = self.cos.len()
            + self.sin.len()
            + self.out_re.len()
            + self.out_im.len()
            + self.in_re.len()
            + self.in_im.len()
            + self.frames.iter().map(|v| v.len()).sum::<usize>();
        f64s * size_of::<f64>() + ts * size_of::<T>()
    }

    /// The scratch of [`m2l`](Self::m2l) and [`waves_of`](Self::waves_of).
    pub fn scratch(&self) -> PlaneWaveLevelScratch<T> {
        let (len, w) = (Layout::new(self.p).len(), self.wave_len());
        let n = 2 * len;
        PlaneWaveLevelScratch {
            frame: vec![T::zero(); n],
            modes: vec![T::zero(); self.mode_len()],
            up: vec![T::zero(); w],
            down: vec![T::zero(); w],
            incoming: vec![T::zero(); w],
            factors: vec![T::zero(); w],
            sums: vec![T::zero(); self.sum_len()],
            local: vec![T::zero(); self.local_planes() * len],
        }
    }

    /// Writes the multipole of `planes` planes (1 or 2, (p + 1)² values each) rotated into
    /// `frame` to the first `planes` planes of `out`: per plane and degree Oⁿ(Q) x, slot i
    /// the sum over the slots j ascending (frame 0 copies).
    ///
    /// # Panics
    ///
    /// If `frame` ≥ 3, `planes` is not 1 or 2 (1 on Yukawa), `multipole` does not hold
    /// `planes` planes or `out` fewer.
    pub fn rotate_multipole(&self, frame: usize, multipole: &[T], planes: usize, out: &mut [T]) {
        assert!(frame < 3, "frame {frame}");
        let len = Layout::new(self.p).len();
        self.check_multipole_planes(planes);
        assert_eq!(multipole.len(), planes * len, "multipole length");
        assert!(out.len() >= planes * len, "rotated multipole length");
        if frame == 0 {
            out[..planes * len].copy_from_slice(multipole);
            return;
        }
        let blocks = self.frame_blocks(frame);
        for plane in 0..planes {
            let (x, y) = (&multipole[plane * len..], &mut out[plane * len..]);
            let mut at = 0;
            for n in 0..=self.p {
                let width = 2 * n + 1;
                for i in 0..width {
                    let row = &blocks[at + i * width..at + (i + 1) * width];
                    let mut sum = T::zero();
                    for j in 0..width {
                        sum = sum + (row[j] * x[n * n + j]);
                    }
                    y[n * n + i] = sum;
                }
                at += width * width;
            }
        }
    }

    /// `out` += the local `local` ([`local_planes`](Self::local_planes) planes, in `frame`)
    /// rotated back to the box's frame: per plane and degree Oⁿ(Q)ᵀ L, slot j the sum over
    /// the slots i ascending, then added (frame 0 adds `local`).
    ///
    /// # Panics
    ///
    /// If `frame` ≥ 3 or a slice does not hold the local's planes.
    pub fn add_local_from_frame(&self, frame: usize, local: &[T], out: &mut [T]) {
        assert!(frame < 3, "frame {frame}");
        let len = Layout::new(self.p).len();
        let planes = self.local_planes();
        assert!(
            local.len() == planes * len && out.len() == planes * len,
            "local lengths"
        );
        if frame == 0 {
            for (o, &x) in out.iter_mut().zip(local) {
                *o = *o + (x);
            }
            return;
        }
        let blocks = self.frame_blocks(frame);
        for plane in 0..planes {
            let (x, y) = (&local[plane * len..], &mut out[plane * len..]);
            let mut at = 0;
            for n in 0..=self.p {
                let width = 2 * n + 1;
                for j in 0..width {
                    let mut sum = T::zero();
                    for i in 0..width {
                        sum = sum + (blocks[at + i * width + j] * x[n * n + i]);
                    }
                    y[n * n + j] = y[n * n + j] + (sum);
                }
                at += width * width;
            }
        }
    }

    /// Writes the modes of a multipole in a frame (`planes` planes): per node k and order
    /// m (at [`NodeBlock::mode_start`] + m, 8 reals each) Aₖ(m) and Bₖ(m) of the up waves,
    /// then of the down waves, each complex (re, im), with the waves' weights
    /// 2π e^β wₖ/Nₖ folded in (the [module documentation](self)). Per order the sums over
    /// n ascending, the degrees of even and odd n − m apart (up their sum, down their
    /// difference). `multipole` holds `planes` planes, an imaginary plane absent as zero.
    ///
    /// # Panics
    ///
    /// If `planes` is not 1 or 2 (1 on Yukawa), `multipole` has fewer than `planes` planes
    /// or `modes` does not hold [`mode_len`](Self::mode_len) values.
    pub fn outgoing_modes(&self, multipole: &[T], planes: usize, modes: &mut [T]) {
        let len = Layout::new(self.p).len();
        self.check_multipole_planes(planes);
        assert!(multipole.len() >= planes * len, "multipole length");
        assert_eq!(modes.len(), self.mode_len(), "mode length");
        let (re, im) = (&multipole[..len], &multipole[len.min(multipole.len())..]);
        let im_of = |i: usize| if planes == 2 { im[i] } else { T::zero() };
        let layout = Layout::new(self.p);
        // Resolve shared windows once per pass, outside the coefficient loops.
        let (out_re, out_im) = self.outgoing_factors();
        for b in &self.blocks {
            let mut f = b.factor;
            for m in 0..b.orders {
                // [even A, odd A, even B, odd B], (re, im) each.
                let mut acc = [T::zero(); 8];
                for n in m..=self.p {
                    let (fr, fi) = (out_re[f], out_im[f]);
                    f += 1;
                    let parity = 2 * ((n - m) % 2);
                    let i = layout.idx(n, m as isize);
                    let (ar, ai) = (re[i], im_of(i));
                    acc[parity] = acc[parity] + (fr * ar - fi * ai);
                    acc[parity + 1] = acc[parity + 1] + (fr * ai + fi * ar);
                    if m > 0 {
                        let i = layout.idx(n, -(m as isize));
                        let (br, bi) = (re[i], im_of(i));
                        acc[parity + 4] = acc[parity + 4] + (fr * br - fi * bi);
                        acc[parity + 5] = acc[parity + 5] + (fr * bi + fi * br);
                    }
                }
                let out = &mut modes[8 * (b.mode_start + m)..8 * (b.mode_start + m + 1)];
                // Up: A, B as even + odd; down: even − odd.
                for (q, base) in [(0, 0), (1, 4)] {
                    for c in 0..2 {
                        out[2 * q + c] = acc[base + c] + acc[base + 2 + c];
                        out[4 + 2 * q + c] = acc[base + c] - acc[base + 2 + c];
                    }
                }
            }
        }
    }

    /// Writes the up and down waves (2W reals each) from the modes of
    /// [`outgoing_modes`](Self::outgoing_modes): per node and value j, from zero, for every
    /// order m ascending A(m) cos mαⱼ then B(m) sin mαⱼ added, each product rounded apart.
    ///
    /// # Panics
    ///
    /// If a slice has another length.
    pub fn waves_from_modes(&self, modes: &[T], up: &mut [T], down: &mut [T]) {
        assert_eq!(modes.len(), self.mode_len(), "mode length");
        let w = self.waves;
        assert!(up.len() == 2 * w && down.len() == 2 * w, "wave lengths");
        let (cos, sin) = (self.cos_table(), self.sin_table());
        for b in &self.blocks {
            for j in 0..b.len {
                // (re, im) of the up and of the down wave.
                let mut x = [[T::zero(); 2]; 2];
                for m in 0..b.orders {
                    let (c, s) = (cos[b.trig + m * b.len + j], sin[b.trig + m * b.len + j]);
                    let md = &modes[8 * (b.mode_start + m)..8 * (b.mode_start + m + 1)];
                    for (x, md) in x.iter_mut().zip(md.as_chunks::<4>().0) {
                        x[0] = x[0] + (md[0] * c);
                        x[0] = x[0] + (md[2] * s);
                        x[1] = x[1] + (md[1] * c);
                        x[1] = x[1] + (md[3] * s);
                    }
                }
                let v = b.start + j;
                [up[v], up[w + v]] = x[0];
                [down[v], down[w + v]] = x[1];
            }
        }
    }

    /// Writes the up and down waves (2W reals each) for two consecutive columns from their
    /// modes (`2 * mode_len()` values), sharing the trigonometric table reads while keeping the
    /// exact per-column accumulation order of [`waves_from_modes`](Self::waves_from_modes).
    /// `waves` holds `4 * wave_len()` reals arranged as column 0 (up, down) followed by column 1
    /// (up, down), each direction storing W real parts followed by W imaginary parts.
    ///
    /// # Panics
    ///
    /// If a slice has another length.
    #[doc(hidden)]
    pub fn waves_from_modes_pair(&self, modes: &[T], waves: &mut [T]) {
        assert_eq!(modes.len(), 2 * self.mode_len(), "paired mode length");
        assert_eq!(waves.len(), 4 * self.wave_len(), "paired wave length");
        let (cos, sin) = (self.cos_table(), self.sin_table());
        let w = self.waves;
        let (a, b) = modes.split_at(self.mode_len());
        for block in &self.blocks {
            for j in 0..block.len {
                let mut x = [T::zero(); 8];
                for m in 0..block.orders {
                    let trig = block.trig + m * block.len + j;
                    let (c, s) = (cos[trig], sin[trig]);
                    let at = 8 * (block.mode_start + m);
                    for (dst, src) in x.as_chunks_mut::<4>().0.iter_mut().zip([a, b]) {
                        let q = &src[at..at + 8];
                        for (pair, md) in dst
                            .as_chunks_mut::<2>()
                            .0
                            .iter_mut()
                            .zip(q.as_chunks::<4>().0)
                        {
                            pair[0] = (pair[0] + md[0] * c) + md[2] * s;
                            pair[1] = (pair[1] + md[1] * c) + md[3] * s;
                        }
                    }
                }
                for (plane, value) in waves.chunks_exact_mut(w).zip(x) {
                    plane[block.start + j] = value;
                }
            }
        }
    }

    /// Writes the incoming sums of two consecutive columns (`2 * wave_len()` reals into
    /// `2 * sum_len()` reals), sharing the trigonometric table reads while keeping the exact
    /// per-column accumulation order of [`sums_from_waves`](Self::sums_from_waves)
    /// (CONVENTIONS §3.15). Halved Yukawa grids use [`sums_from_waves`](Self::sums_from_waves).
    ///
    /// # Panics
    ///
    /// If the level is halved or a slice has another length.
    #[doc(hidden)]
    pub fn sums_from_waves_pair(&self, waves: &[T], sums: &mut [T]) {
        assert!(
            !self.is_halved(),
            "halved Yukawa levels use sums_from_waves"
        );
        assert_eq!(waves.len(), 2 * self.wave_len(), "paired wave length");
        assert_eq!(sums.len(), 2 * self.sum_len(), "paired sum length");
        let (cos, sin) = (self.cos_table(), self.sin_table());
        let w = self.waves;
        for block in &self.blocks {
            for m in 0..block.orders {
                let mut g = [[T::zero(); 4]; 2];
                for j in 0..block.len {
                    let trig = block.trig + m * block.len + j;
                    let (c, s) = (cos[trig], sin[trig]);
                    for (v, x) in g.iter_mut().enumerate() {
                        let at = 2 * v * w + block.start + j;
                        let (r, i) = (waves[at], waves[at + w]);
                        x[0] = x[0] + r * c;
                        x[1] = x[1] + i * c;
                        x[2] = x[2] + r * s;
                        x[3] = x[3] + i * s;
                    }
                }
                let at = 4 * (block.mode_start + m);
                for (out, x) in sums.chunks_exact_mut(self.sum_len()).zip(g) {
                    out[at..at + 4].copy_from_slice(&x);
                }
            }
        }
    }

    /// Writes the shift factors by `d` (box widths, in the direction's frame) of the up
    /// (`up`) or down waves, e^{∓λₖ d_z + i tₖ (d_x cos αⱼ + d_y sin αⱼ)} per node and
    /// value, formed in f64 and rounded to T, 2W reals. Allocates nothing.
    ///
    /// # Panics
    ///
    /// If `out` does not hold 2W values.
    pub fn shift_factors(&self, d: [f64; 3], up: bool, out: &mut [T]) {
        let w = self.waves;
        assert_eq!(out.len(), 2 * w, "factor length");
        let sign = if up { -1.0 } else { 1.0 };
        let [lambda, t] = self.node_values();
        let [alpha_cos, alpha_sin] = self.angles();
        for (k, b) in self.blocks.iter().enumerate() {
            for j in b.start..b.start + b.len {
                let lateral = d[0] * alpha_cos[j] + d[1] * alpha_sin[j];
                let e = (lambda[k] * (sign * d[2]) + C::i() * t[k] * lateral).exp();
                out[j] = T::from_f64(e.re);
                out[w + j] = T::from_f64(e.im);
            }
        }
    }

    /// Writes the sums of incoming waves `waves` (2W reals): per node k and order m (at
    /// [`NodeBlock::mode_start`] + m, 4 reals each) Σⱼ V cos mαⱼ then Σⱼ V sin mαⱼ,
    /// complex (re, im), over the values j ascending; on a halved node the half sums S'ₘ folded to
    /// S'ₘ + (−1)ᵐ S̄'ₘ (the [module documentation](self), "Yukawa").
    ///
    /// # Panics
    ///
    /// If a slice has another length.
    pub fn sums_from_waves(&self, waves: &[T], sums: &mut [T]) {
        let w = self.waves;
        assert_eq!(waves.len(), 2 * w, "wave length");
        assert_eq!(sums.len(), self.sum_len(), "sum length");
        let (cos, sin) = (self.cos_table(), self.sin_table());
        for b in &self.blocks {
            for m in 0..b.orders {
                let mut g = [T::zero(); 4];
                for j in 0..b.len {
                    let (c, s) = (cos[b.trig + m * b.len + j], sin[b.trig + m * b.len + j]);
                    let (vr, vi) = (waves[b.start + j], waves[w + b.start + j]);
                    g[0] = g[0] + (vr * c);
                    g[1] = g[1] + (vi * c);
                    g[2] = g[2] + (vr * s);
                    g[3] = g[3] + (vi * s);
                }
                if b.len < b.full {
                    // A halved node (Helmholtz CH2.1d3d): S'ₘ + (−1)ᵐ S̄'ₘ, exact.
                    let two = T::one() + T::one();
                    g = if m % 2 == 0 {
                        [two * g[0], T::zero(), two * g[2], T::zero()]
                    } else {
                        [T::zero(), two * g[1], T::zero(), two * g[3]]
                    };
                }
                sums[4 * (b.mode_start + m)..4 * (b.mode_start + m + 1)].copy_from_slice(&g);
            }
        }
    }

    /// `local` ([`local_planes`](Self::local_planes) planes, in the frame) += the local of
    /// the sums of [`sums_from_waves`](Self::sums_from_waves) of up (`up`) or down waves: per
    /// node k, order m and degree n ≥ m ascending, slot +m += Q Σ V cos and slot −m +=
    /// Q Σ V sin, Q = 4π e^β (−1)ⁿ Pₖ(n, m) (times (−1)ⁿ⁻ᵐ for down waves), complex; on
    /// Yukawa iⁿ Q and the real part alone (the [module documentation](self), "Yukawa").
    ///
    /// # Panics
    ///
    /// If a slice has another length.
    pub fn add_local_from_sums(&self, sums: &[T], up: bool, local: &mut [T]) {
        let len = Layout::new(self.p).len();
        assert_eq!(sums.len(), self.sum_len(), "sum length");
        assert_eq!(local.len(), self.local_planes() * len, "local length");
        let layout = Layout::new(self.p);
        if self.is_yukawa() {
            self.add_real_local_from_sums(sums, up, local);
            return;
        }
        let (re, im) = local.split_at_mut(len);
        let (in_re, in_im) = self.incoming_factors();
        for b in &self.blocks {
            let mut f = b.factor;
            for m in 0..b.orders {
                let g = &sums[4 * (b.mode_start + m)..4 * (b.mode_start + m + 1)];
                for n in m..=self.p {
                    let (mut qr, mut qi) = (in_re[f], in_im[f]);
                    f += 1;
                    if !up && (n - m) % 2 == 1 {
                        (qr, qi) = (-qr, -qi);
                    }
                    let i = layout.idx(n, m as isize);
                    re[i] = re[i] + (qr * g[0] - qi * g[1]);
                    im[i] = im[i] + (qr * g[1] + qi * g[0]);
                    if m > 0 {
                        let i = layout.idx(n, -(m as isize));
                        re[i] = re[i] + (qr * g[2] - qi * g[3]);
                        im[i] = im[i] + (qr * g[3] + qi * g[2]);
                    }
                }
            }
        }
    }

    /// [`add_local_from_sums`](Self::add_local_from_sums) on Yukawa's one real local plane:
    /// the real parts of its complex terms, in the same order.
    fn add_real_local_from_sums(&self, sums: &[T], up: bool, re: &mut [T]) {
        let layout = Layout::new(self.p);
        let (in_re, in_im) = self.incoming_factors();
        for b in &self.blocks {
            let mut f = b.factor;
            for m in 0..b.orders {
                let g = &sums[4 * (b.mode_start + m)..4 * (b.mode_start + m + 1)];
                for n in m..=self.p {
                    let (mut qr, mut qi) = (in_re[f], in_im[f]);
                    f += 1;
                    if !up && (n - m) % 2 == 1 {
                        (qr, qi) = (-qr, -qi);
                    }
                    let i = layout.idx(n, m as isize);
                    re[i] = re[i] + (qr * g[0] - qi * g[1]);
                    if m > 0 {
                        let i = layout.idx(n, -(m as isize));
                        re[i] = re[i] + (qr * g[2] - qi * g[3]);
                    }
                }
            }
        }
    }

    /// Panics unless a multipole of `planes` planes is one this level takes: 1 or 2, and 1
    /// on Yukawa (each real charge column its own real multipole).
    fn check_multipole_planes(&self, planes: usize) {
        assert!(
            if self.is_yukawa() {
                planes == 1
            } else {
                matches!(planes, 1 | 2)
            },
            "{planes} multipole planes{}",
            if self.is_yukawa() { " on Yukawa" } else { "" }
        );
    }

    /// Writes the up and down waves (2W reals each) of a stored multipole of `planes`
    /// planes in `frame`: [`rotate_multipole`](Self::rotate_multipole),
    /// [`outgoing_modes`](Self::outgoing_modes), [`waves_from_modes`](Self::waves_from_modes).
    ///
    /// # Panics
    ///
    /// As those steps.
    pub fn waves_of(
        &self,
        frame: usize,
        multipole: &[T],
        planes: usize,
        up: &mut [T],
        down: &mut [T],
        scratch: &mut PlaneWaveLevelScratch<T>,
    ) {
        self.rotate_multipole(frame, multipole, planes, &mut scratch.frame);
        self.outgoing_modes(&scratch.frame, planes, &mut scratch.modes);
        self.waves_from_modes(&scratch.modes, up, down);
    }

    /// The value of up (`up`) or down waves `waves` at u (box widths from their centre, in
    /// their frame), Σₖ Σⱼ X e^{∓λₖ u_z + i tₖ (u_x cos αⱼ + u_y sin αⱼ)} in f64: the
    /// r_l φ̃ that the waves represent (the [module documentation](self)). For tests.
    ///
    /// # Panics
    ///
    /// If `waves` does not hold 2W values.
    pub fn evaluate(&self, waves: &[T], u: [f64; 3], up: bool) -> Complex<f64> {
        let w = self.waves;
        assert_eq!(waves.len(), 2 * w, "wave length");
        let sign = if up { -1.0 } else { 1.0 };
        let mut sum = C::new(0.0, 0.0);
        let [lambda, t] = self.node_values();
        let [alpha_cos, alpha_sin] = self.angles();
        for (k, b) in self.blocks.iter().enumerate() {
            for j in b.start..b.start + b.len {
                let lateral = u[0] * alpha_cos[j] + u[1] * alpha_sin[j];
                let e = (lambda[k] * (sign * u[2]) + C::i() * t[k] * lateral).exp();
                let term = C::new(waves[j].to_f64(), waves[w + j].to_f64()) * e;
                // A halved node: the value at αⱼ + π is the conjugate (Helmholtz CH2.1d3d).
                sum += if b.len < b.full {
                    term + term.conj()
                } else {
                    term
                };
            }
        }
        sum
    }

    /// Adds the exponential M2L of the V pair with offset index `offset_index` (§3.12)
    /// along `direction` from `multipole` (`multipole_planes` planes: 2, or 1 for real k and
    /// real charges and on Yukawa) to `local` ([`local_planes`](Self::local_planes) planes),
    /// in the level's units: the source's waves in
    /// the direction's frame, one shift by the pair's offset, the local, and back to the
    /// box's frame. The trusted slower path of merge and shift; any direction along which
    /// the offset is 2 or 3 boxes lies in the quadrature's region. Allocates nothing.
    ///
    /// # Panics
    ///
    /// If `offset_index` ≥ 316, the offset is not 2 or 3 boxes along `direction`, a slice
    /// does not hold its planes of (p + 1)² values, or `scratch` has other lengths than
    /// [`scratch`](Self::scratch) makes.
    pub fn m2l(
        &self,
        offset_index: usize,
        direction: Direction,
        multipole: &[T],
        multipole_planes: usize,
        local: &mut [T],
        scratch: &mut PlaneWaveLevelScratch<T>,
    ) {
        let d = OFFSETS[offset_index];
        let offset = direction.rotate(d);
        let up = direction.is_up();
        let along = if up { offset[2] } else { -offset[2] };
        assert!(
            (2..=3).contains(&along),
            "the offset {d:?} is not 2 or 3 boxes along {direction:?}"
        );
        self.rotate_multipole(
            direction.frame(),
            multipole,
            multipole_planes,
            &mut scratch.frame,
        );
        let PlaneWaveLevelScratch {
            frame,
            modes,
            up: up_waves,
            down: down_waves,
            incoming,
            factors,
            sums,
            local: frame_local,
        } = scratch;
        self.outgoing_modes(frame, multipole_planes, modes);
        self.waves_from_modes(modes, up_waves, down_waves);
        self.shift_factors(offset.map(|x| x as f64), up, factors);
        incoming.fill(T::zero());
        shift_add(incoming, if up { up_waves } else { down_waves }, factors);
        self.sums_from_waves(incoming, sums);
        frame_local.fill(T::zero());
        self.add_local_from_sums(sums, up, frame_local);
        self.add_local_from_frame(direction.frame(), frame_local, local);
    }

    /// [`m2l`](Self::m2l) along [`Direction::of`] the offset: the first axis of z, y, x
    /// along which the target lies two or three boxes from the source.
    ///
    /// # Panics
    ///
    /// As [`m2l`](Self::m2l).
    pub fn m2l_of_offset(
        &self,
        offset_index: usize,
        multipole: &[T],
        multipole_planes: usize,
        local: &mut [T],
        scratch: &mut PlaneWaveLevelScratch<T>,
    ) {
        let direction =
            Direction::of(OFFSETS[offset_index]).expect("a V-list offset has a direction");
        self.m2l(
            offset_index,
            direction,
            multipole,
            multipole_planes,
            local,
            scratch,
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::helmholtz::plane_wave::{Precision, Quadrature};
    use std::panic::{AssertUnwindSafe, catch_unwind};

    #[test]
    fn paired_fourier_matches_single_column_bits() {
        let k = Complex::new(1.0, 0.0);
        let q = Quadrature::new(2.0 * k, Precision::Iprec2).unwrap();
        let t = PlaneWaveLevel::<f64>::new(k, 13, &q);
        let values = |n| (0..n).map(|i| (i as f64).sin()).collect::<Vec<_>>();
        let modes = values(2 * t.mode_len());
        let w = t.wave_len();
        let mut waves = vec![0.0; 4 * w];
        let mut sums = vec![0.0; 2 * t.sum_len()];
        assert!(
            catch_unwind(AssertUnwindSafe(|| {
                t.waves_from_modes_pair(&modes[..t.mode_len()], &mut vec![0.0; 4 * w])
            }))
            .is_err()
        );
        assert!(
            catch_unwind(AssertUnwindSafe(|| {
                t.waves_from_modes_pair(&modes, &mut vec![0.0; 2 * w])
            }))
            .is_err()
        );
        assert!(
            catch_unwind(AssertUnwindSafe(|| {
                t.sums_from_waves_pair(&waves[..w], &mut vec![0.0; 2 * t.sum_len()])
            }))
            .is_err()
        );
        assert!(
            catch_unwind(AssertUnwindSafe(|| {
                t.sums_from_waves_pair(&waves[..2 * w], &mut vec![0.0; t.sum_len()])
            }))
            .is_err()
        );
        t.waves_from_modes_pair(&modes, &mut waves);
        t.sums_from_waves_pair(&waves[..2 * w], &mut sums);
        let bits = |x: &[f64]| x.iter().map(|y| y.to_bits()).collect::<Vec<_>>();
        for v in 0..2 {
            let mut one = vec![0.0; 2 * w];
            let (up, down) = one.split_at_mut(w);
            t.waves_from_modes(&modes[v * t.mode_len()..(v + 1) * t.mode_len()], up, down);
            assert_eq!(bits(&one), bits(&waves[2 * v * w..2 * (v + 1) * w]));
            let mut reference = vec![0.0; t.sum_len()];
            t.sums_from_waves(&waves[v * w..(v + 1) * w], &mut reference);
            assert_eq!(
                bits(&reference),
                bits(&sums[v * t.sum_len()..(v + 1) * t.sum_len()])
            );
        }

        // Also check f32 bit parity.
        let t32 = PlaneWaveLevel::<f32>::new(k, 8, &q);
        let modes32: Vec<f32> = (0..2 * t32.mode_len()).map(|i| (i as f32).sin()).collect();
        let w32 = t32.wave_len();
        let mut waves32 = vec![0.0f32; 4 * w32];
        let mut sums32 = vec![0.0f32; 2 * t32.sum_len()];
        t32.waves_from_modes_pair(&modes32, &mut waves32);
        t32.sums_from_waves_pair(&waves32[..2 * w32], &mut sums32);
        let bits32 = |x: &[f32]| x.iter().map(|y| y.to_bits()).collect::<Vec<_>>();
        for v in 0..2 {
            let mut one = vec![0.0f32; 2 * w32];
            let (up, down) = one.split_at_mut(w32);
            t32.waves_from_modes(
                &modes32[v * t32.mode_len()..(v + 1) * t32.mode_len()],
                up,
                down,
            );
            assert_eq!(
                bits32(&one),
                bits32(&waves32[2 * v * w32..2 * (v + 1) * w32])
            );
            let mut reference = vec![0.0f32; t32.sum_len()];
            t32.sums_from_waves(&waves32[v * w32..(v + 1) * w32], &mut reference);
            assert_eq!(
                bits32(&reference),
                bits32(&sums32[v * t32.sum_len()..(v + 1) * t32.sum_len()])
            );
        }

        // Halved Yukawa grids support waves_from_modes_pair bit for bit and are rejected by
        // sums_from_waves_pair (the caller uses sums_from_waves).
        let ky = Complex::new(0.0, 2.0);
        let qy = Quadrature::new(2.0 * ky, Precision::Iprec2).unwrap();
        let ty = PlaneWaveLevel::<f64>::halved(ky, 10, &qy);
        assert!(ty.is_halved());
        let wy = ty.wave_len();
        let modes_y = values(2 * ty.mode_len());
        let mut waves_y = vec![0.0; 4 * wy];
        ty.waves_from_modes_pair(&modes_y, &mut waves_y);
        for v in 0..2 {
            let mut one = vec![0.0; 2 * wy];
            let (up, down) = one.split_at_mut(wy);
            ty.waves_from_modes(
                &modes_y[v * ty.mode_len()..(v + 1) * ty.mode_len()],
                up,
                down,
            );
            assert_eq!(bits(&one), bits(&waves_y[2 * v * wy..2 * (v + 1) * wy]));
        }
        assert!(
            catch_unwind(AssertUnwindSafe(|| {
                ty.sums_from_waves_pair(&vec![0.0; 2 * wy], &mut vec![0.0; 2 * ty.sum_len()])
            }))
            .is_err()
        );
    }
}
