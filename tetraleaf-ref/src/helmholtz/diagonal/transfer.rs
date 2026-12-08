//! The transfer function of an M2L offset on a grid, in double-double rounded once
//! (proposal §3.6 and §5.4; S6's `transfer.rs`).

use tetraleaf_math::{Complex, RealScalar};

use super::DAMPING_FACTORED_FROM;
use super::dd::{Cdd, Dd, hankel, hankel_damped};
use super::{Grid, Symmetry};
use crate::Frame;
use crate::helmholtz::Level;
use crate::helmholtz::leaf::check_frame;

/// The transfer function of the shift t = c_t − c_s between two boxes of a level, sampled
/// on a [`Grid`] of degree p, in the stored normalisation
///
/// ```text
/// T̂(ŝ) = e^{Im z} Σ_{l ≤ 2p} (2l + 1) iˡ hₗ(z) Pₗ(ŝ · t̂),   z = k|t|,
/// ```
///
/// the bandwidth 2P − 2 = 2p of proposal §5.4 (P = p + 1), with the factor e^{Im z} of the
/// stored (S|R) table of CONVENTIONS §3.15 ("Coaxial translations"), so that [`m2l`](super::m2l)
/// applies 4π ik e^{2β − Im(k)|t|} as RCR does. Each sample is computed in double-double
/// (hₗ by the upward recursion, Pₗ by the forward three-term recurrence, ŝ · t̂ from the
/// grid's double-double directions) and rounded once to `T`, never summed in the working
/// precision (proposal §3.6: a T summed in f64 exceeds the bound by up to 47×).
///
/// A transfer function records its shift; [`m2l`](super::m2l) checks it against the frames.
/// It does not record k: one built for another wavenumber gives a wrong result without a
/// panic. Where hₗ(k|t|) leaves the f64 range (k|t| small against the bandwidth 2p, far
/// outside the diagonal form's regime, proposal §3.6), the samples are not finite; the
/// bound E ([`bound`](super::bound)) is then +∞ or far above any tolerance. Under strong damping
/// they are finite: from Im z = 600 the coefficients e^{Im z} hₗ(z) come from e^{i Re z} without the
/// factor e^{Im z} (Helmholtz CH5.5; before it e^{iz} underflowed and e^{Im z} overflowed, 0 · ∞ =
/// NaN from Im z ≈ 745), and below it as before, bit for bit.
#[derive(Clone, Debug)]
pub struct Transfer<T> {
    p: usize,
    shift: [f64; 3],
    samples: Vec<Complex<T>>,
}

impl<T: RealScalar> Transfer<T> {
    /// The transfer function from the box `from` to the box `to` of `level`, on `grid`.
    /// Its cost is O(p) double-double operations per sample, O(p³) in all.
    ///
    /// # Panics
    ///
    /// If a frame's radius is not the level's half-width, or the shift is zero.
    pub fn new(grid: &Grid<T>, level: &Level<T>, from: &Frame<T>, to: &Frame<T>) -> Self {
        let shift = Self::shift_of(level, from, to);
        let k = level.k();
        Self {
            p: grid.degree(),
            shift,
            samples: sample(
                grid,
                Cdd::from_f64(k.re.to_f64(), k.im.to_f64()),
                shift,
                0..grid.rings(),
            ),
        }
    }

    /// The samples of ring `ring` of the transfer function from `from` to `to`, bit for bit
    /// those of [`new`](Self::new) at indices `ring` N_φ + j: the same series, the same
    /// operations in the same order, so that a build may cut a transfer function into rings
    /// (Helmholtz CH4.2c1). Its cost is O(p) double-double operations per sample, plus the
    /// series' set-up, O(p).
    ///
    /// # Panics
    ///
    /// As [`new`](Self::new), and if `ring` is not below the grid's rings.
    pub fn ring_samples(
        grid: &Grid<T>,
        level: &Level<T>,
        from: &Frame<T>,
        to: &Frame<T>,
        ring: usize,
    ) -> Vec<Complex<T>> {
        assert!(
            ring < grid.rings(),
            "ring {ring} of a grid of {} rings",
            grid.rings()
        );
        let shift = Self::shift_of(level, from, to);
        let k = level.k();
        sample(
            grid,
            Cdd::from_f64(k.re.to_f64(), k.im.to_f64()),
            shift,
            ring..ring + 1,
        )
    }

    /// The shift t = c_t − c_s in f64, the frames checked against the level.
    pub(super) fn shift_of(level: &Level<T>, from: &Frame<T>, to: &Frame<T>) -> [f64; 3] {
        check_frame(level, from);
        check_frame(level, to);
        let shift: [f64; 3] = core::array::from_fn(|i| (to.centre[i] - from.centre[i]).to_f64());
        assert!(
            shift.iter().any(|&x| x != 0.0),
            "the M2L needs distinct centres"
        );
        shift
    }

    /// The transfer function of the offset S⁻¹ t, from this one of the shift t (a class
    /// representative's) and the symmetry S of the offset ([`class_of`](super::class_of)):
    /// sample (i, j) is this one's sample [`Symmetry::sample`]`(i, j)`. Exact: no sample is
    /// recomputed.
    ///
    /// # Panics
    ///
    /// If `grid` is not of this transfer function's degree.
    pub fn permuted(&self, grid: &Grid<T>, symmetry: Symmetry) -> Self {
        assert_eq!(grid.degree(), self.p, "the grid has another degree");
        let (rings, azimuths) = (grid.rings(), grid.azimuths());
        let mut samples = Vec::with_capacity(self.samples.len());
        for i in 0..rings {
            for j in 0..azimuths {
                let (a, b) = symmetry.sample(rings, azimuths, i, j);
                samples.push(self.samples[a * azimuths + b]);
            }
        }
        Self {
            p: self.p,
            shift: symmetry.apply_inverse(self.shift),
            samples,
        }
    }

    /// The degree p of the grid.
    pub fn degree(&self) -> usize {
        self.p
    }

    /// The shift t = c_t − c_s, in f64.
    pub fn shift(&self) -> [f64; 3] {
        self.shift
    }

    /// The samples T̂(ŝᵢⱼ) at the grid's indices i N_φ + j.
    pub fn samples(&self) -> &[Complex<T>] {
        &self.samples
    }
}

/// The series T̂(μ) = Σ_{l ≤ L} cₗ Pₗ(μ) of a shift t at wavenumber k, in double-double, with
/// cₗ = e^{Im z} (2l + 1) iˡ hₗ(z), z = k|t|, and t̂ (shared by [`Transfer`] and
/// [`AngleTable`](super::AngleTable), so that both sum the same terms in the same order).
pub(super) struct Series {
    /// t̂ in double-double.
    pub(super) t_hat: [Dd; 3],
    coeffs: Vec<Cdd>,
    /// αₗ = (2l + 1)/(l + 1), βₗ = l/(l + 1).
    alpha: Vec<Dd>,
    beta: Vec<Dd>,
}

impl Series {
    /// The series of bandwidth `l_max` for wavenumber k and shift t.
    pub(super) fn new(k: Cdd, t: [f64; 3], l_max: usize) -> Self {
        let tv = t.map(Dd::from_f64);
        let r = (tv[0] * tv[0] + tv[1] * tv[1] + tv[2] * tv[2]).sqrt();
        let t_hat = tv.map(|x| x / r);
        let z = k.scale(r);
        let mut h = vec![Cdd::ZERO; l_max + 1];
        // e^{Im z} hₗ(z): from DAMPING_FACTORED_FROM formed without the modulus of e^{iz}, which
        // underflows where e^{Im z} overflows (0 · ∞ = NaN; Helmholtz CH5.5); below it as before.
        let damping = if z.im.hi < DAMPING_FACTORED_FROM {
            hankel(z, &mut h);
            z.im.exp()
        } else {
            hankel_damped(z, &mut h);
            Dd::ONE
        };
        let coeffs = h
            .iter()
            .enumerate()
            .map(|(l, &hl)| hl.times_i_pow(l).scale(Dd::from_usize(2 * l + 1) * damping))
            .collect();
        let alpha = (0..=l_max)
            .map(|l| Dd::from_usize(2 * l + 1) / Dd::from_usize(l + 1))
            .collect();
        let beta = (0..=l_max)
            .map(|l| Dd::from_usize(l) / Dd::from_usize(l + 1))
            .collect();
        Self {
            t_hat,
            coeffs,
            alpha,
            beta,
        }
    }

    /// T̂(μ) in double-double: Pₗ by the forward three-term recurrence.
    pub(super) fn at(&self, mu: Dd) -> Cdd {
        let (mut p0, mut p1) = (Dd::ONE, mu);
        let mut acc = self.coeffs[0];
        for l in 1..self.coeffs.len() {
            let c = self.coeffs[l];
            acc = Cdd::new(acc.re + c.re * p1, acc.im + c.im * p1);
            let p2 = self.alpha[l] * mu * p1 - self.beta[l] * p0;
            p0 = p1;
            p1 = p2;
        }
        acc
    }
}

/// T̂ at the samples of `grid`'s rings `rings` for wavenumber k and shift t, ring after ring,
/// each rounded once to `T` from [`sample_dd`]'s value.
fn sample<T: RealScalar>(
    grid: &Grid<T>,
    k: Cdd,
    t: [f64; 3],
    rings: core::ops::Range<usize>,
) -> Vec<Complex<T>> {
    sample_dd(grid, k, t, rings)
        .into_iter()
        .map(|acc| Complex::new(T::from_f64(acc.re.to_f64()), T::from_f64(acc.im.to_f64())))
        .collect()
}

/// T̂ at the samples of `grid`'s rings `rings` for wavenumber k and shift t, ring after ring,
/// in double-double (the values [`Transfer`] rounds, and the extended chain's,
/// [`ExtendedM2l`](super::ExtendedM2l)).
pub(super) fn sample_dd<T: RealScalar>(
    grid: &Grid<T>,
    k: Cdd,
    t: [f64; 3],
    rings: core::ops::Range<usize>,
) -> Vec<Cdd> {
    let series = Series::new(k, t, 2 * grid.degree());
    let that = series.t_hat;
    let mut out = Vec::with_capacity(rings.len() * grid.azimuths());
    for i in rings {
        for j in 0..grid.azimuths() {
            let s = grid.direction_dd(i, j);
            let mu = s[0] * that[0] + s[1] * that[1] + s[2] * that[2];
            out.push(series.at(mu));
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Every ring of `ring_samples` is `new`'s ring bit for bit, real and damped k.
    #[test]
    fn rings_are_the_transfer_functions_rings() {
        let p = 5;
        let grid = Grid::<f64>::new(p);
        let from = Frame::new([0.0; 3], 1.0);
        for (k, to) in [
            (Complex::new(4.0, 0.0), [6.0, 2.0, -2.0]),
            (Complex::new(4.0, 0.4), [0.0, 0.0, 4.0]),
        ] {
            let level = Level::new(k, 1.0);
            let to = Frame::new(to, 1.0);
            let whole = Transfer::new(&grid, &level, &from, &to);
            let n = grid.azimuths();
            for ring in 0..grid.rings() {
                let part = Transfer::ring_samples(&grid, &level, &from, &to, ring);
                let bits = |v: &[Complex<f64>]| -> Vec<(u64, u64)> {
                    v.iter().map(|c| (c.re.to_bits(), c.im.to_bits())).collect()
                };
                assert_eq!(
                    bits(&part),
                    bits(&whole.samples()[ring * n..(ring + 1) * n]),
                    "ring {ring}"
                );
            }
        }
    }

    /// |a − b| / |b| of two double-double complex values, in f64.
    fn relative(a: Cdd, b: Cdd) -> f64 {
        let d = a - b;
        d.re.to_f64().hypot(d.im.to_f64()) / b.re.to_f64().hypot(b.im.to_f64())
    }

    /// Helmholtz CH5.5: the coefficients e^{Im z} hₗ(z) by `hankel_damped` are the form before CH5.5
    /// (`hankel`, then e^{Im z}) to double-double's rounding at the threshold, where both are finite;
    /// beyond e^{iz}'s underflow the old form is NaN and the new one finite.
    #[test]
    fn the_damped_hankel_functions_at_the_threshold() {
        let l_max = 30;
        let z = Cdd::from_f64(30.0, DAMPING_FACTORED_FROM);
        let (mut old, mut new) = (vec![Cdd::ZERO; l_max + 1], vec![Cdd::ZERO; l_max + 1]);
        hankel(z, &mut old);
        hankel_damped(z, &mut new);
        let damping = z.im.exp();
        for l in 0..=l_max {
            let before = old[l].scale(damping);
            assert!(relative(new[l], before) < 1e-28, "l = {l}");
        }
        let z = Cdd::from_f64(15.0, 1300.0);
        hankel(z, &mut old);
        hankel_damped(z, &mut new);
        let before = old[0].scale(z.im.exp());
        assert!(before.re.to_f64().is_nan(), "the old form at Im z = 1300");
        assert!(
            new.iter()
                .all(|h| h.re.to_f64().is_finite() && h.im.to_f64().is_finite())
        );
    }

    /// Helmholtz CH5.5, the H5 gate's G1: the transfer function of the farthest class at k̂ = 3.75 +
    /// 125i (W1's level 2 at kD = 30 + 1000i), p = 15, |t| = 2√27 (Im z = 1299), is finite at every
    /// sample (NaN before CH5.5) and equals Σ (2l + 1) iˡ ĥₗ Pₗ(ŝ · t̂) from `tetraleaf_math`'s
    /// ĥₗ = e^{Im z} hₗ (an independent f64 implementation) within 10⁻¹² of max |cₗ|; so does the
    /// nearest class's (|t| = 4, Im z = 500, below the threshold, the form before CH5.5).
    #[test]
    fn the_transfer_function_at_strong_damping() {
        let p = 15;
        let grid = Grid::<f64>::new(p);
        let k = Complex::new(3.75, 125.0);
        let level = Level::new(k, 1.0);
        let from = Frame::new([0.0; 3], 1.0);
        for to in [[6.0, 6.0, 6.0], [0.0, 0.0, 4.0]] {
            let transfer = Transfer::new(&grid, &level, &from, &Frame::new(to, 1.0));
            let r = (to[0] * to[0] + to[1] * to[1] + to[2] * to[2]).sqrt();
            let mut h = vec![Complex::new(0.0, 0.0); 2 * p + 1];
            tetraleaf_math::radial::hankel_h(k * r, 1.0, &mut h, None);
            let i_pow = [
                Complex::new(1.0, 0.0),
                Complex::new(0.0, 1.0),
                Complex::new(-1.0, 0.0),
                Complex::new(0.0, -1.0),
            ];
            let c: Vec<Complex<f64>> = (0..=2 * p)
                .map(|l| h[l] * i_pow[l % 4] * (2 * l + 1) as f64)
                .collect();
            let scale = c.iter().map(|c| c.norm()).fold(0.0, f64::max);
            let n = grid.azimuths();
            for (index, got) in transfer.samples().iter().enumerate() {
                let s = grid.direction_dd(index / n, index % n);
                let mu = (0..3).map(|a| s[a].to_f64() * to[a] / r).sum::<f64>();
                let (mut p0, mut p1) = (1.0, mu);
                let mut want = c[0] + c[1] * mu;
                for l in 1..2 * p {
                    let p2 = ((2 * l + 1) as f64 * mu * p1 - l as f64 * p0) / (l + 1) as f64;
                    p0 = p1;
                    p1 = p2;
                    want += c[l + 1] * p1;
                }
                assert!(
                    got.re.is_finite() && got.im.is_finite() && (got - want).norm() < 1e-12 * scale,
                    "{to:?}, sample {index}: {got} against {want}"
                );
            }
        }
    }

    #[test]
    #[should_panic(expected = "ring 11 of a grid of 11 rings")]
    fn a_ring_beyond_the_grid_panics() {
        let grid = Grid::<f64>::new(5);
        let level = Level::new(Complex::new(4.0, 0.0), 1.0);
        let from = Frame::new([0.0; 3], 1.0);
        let to = Frame::new([4.0, 0.0, 0.0], 1.0);
        Transfer::ring_samples(&grid, &level, &from, &to, 11);
    }
}
