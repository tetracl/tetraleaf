//! The rounding bound of the diagonal form (proposal §3.6, amended at CH0.6).

use tetraleaf_math::Complex;

use super::DAMPING_FACTORED_FROM;

/// The constants of the bound E of proposal §3.6 for one way of building T and one
/// working precision (spike S6, `spikes/diagonal/SPIKE_REPORT.md` §3, §5 and §7; signed off
/// at CH0.6).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BoundConstants {
    /// C_T, the factor of the Hankel term.
    pub c_t: f64,
    /// C₀, the floor in units of u.
    pub c_0: f64,
    /// u, the unit roundoff of the working precision.
    pub unit_roundoff: f64,
}

impl BoundConstants {
    /// f64, T computed in extended precision and rounded once: C_T = 0.15, C₀ = 200. C₀ is
    /// confirmed at large degrees against the chain in double-double (Helmholtz CH4.3c1): at
    /// E's floor the diagonal form errs at most 149 u up to p = 251.
    pub const F64: Self = Self {
        c_t: 0.15,
        c_0: 200.0,
        unit_roundoff: f64::EPSILON / 2.0,
    };
    /// f32, T computed in extended precision and rounded once: C_T = 0.18, C₀ = 50.
    pub const F32: Self = Self {
        c_t: 0.18,
        c_0: 50.0,
        unit_roundoff: f32::EPSILON as f64 / 2.0,
    };
    /// f64, T interpolated in ŝ · t̂ from an extended-precision table: C_T = 0.23,
    /// C₀ = 200 (S6 §7; the interpolated build is `tetraleaf_tables`', from
    /// [`AngleTable`](super::AngleTable)).
    pub const F64_INTERPOLATED: Self = Self {
        c_t: 0.23,
        c_0: 200.0,
        unit_roundoff: f64::EPSILON / 2.0,
    };
}

/// The damping factor of the bound, e^{Im(k)(β_t |t| + β_a 2a)}, by its two exponents (proposal §3.6,
/// "Complex k"; Helmholtz CH5.1c1, CH5.1c2). For real k every factor is 1.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct DampingFactor {
    /// β_t, the exponent of the offset's length |t|.
    pub distance: f64,
    /// β_a, the exponent of the two radii 2a.
    pub radii: f64,
}

impl DampingFactor {
    /// S6's factor e^{Im(k)(|t| + 2a)}, fitted in the per-pair relative norm (spike S6, amended at
    /// CH0.6): [`bound`]'s.
    pub const S6: Self = Self {
        distance: 1.0,
        radii: 1.0,
    };
    /// The factor of the radii alone, e^{Im(k) 2a}, fitted in the input-relative measure per pair
    /// (Helmholtz CH5.1c1, tetraleaf-validate/results/helmholtz-ch5-1c1.md: the least exponent
    /// 0.898 × Im(k) 2a over S6's damped units and the FMM's levels on damped W1, within 2 c E,
    /// c = 1.25). The FMM refuted it as a default (Helmholtz CH5.1c2,
    /// tetraleaf-validate/results/helmholtz-ch5-1c2.md §3: outside ε where S6's factor is
    /// within it); an option for studies.
    pub const RADII: Self = Self {
        distance: 0.0,
        radii: 1.0,
    };
}

/// θ of the rule of proposal §3.6: an offset class takes the diagonal form where
/// E ≤ θ ε. S6 fitted C_T so that the measured rounding stays within 2E = E/θ.
pub const THETA: f64 = 0.5;

/// The bound of proposal §3.6 for an offset of length `distance` = |t| on a level of
/// circumradius a and degree p (bandwidth 2P − 2 = 2p):
///
/// ```text
/// E = C_T |k||t| u max_{j ≤ 2p} (2j + 1)|hⱼ(k|t|)| e^{Im(k)(|t| + 2a)} + C₀ u
/// ```
///
/// The Hankel term is formed in log space (S6's `log10_term`: the upward recursion in f64,
/// rescaled by 10⁻²⁰⁰ when it grows), so E is finite, or +∞, where hⱼ leaves the exponent
/// range; from Im(k)|t| = 600 the modulus e^{−Im(k)|t|} of hⱼ's common factor e^{ik|t|} is kept in
/// log space too (Helmholtz CH5.5), so a strongly damped class's E is its true size, far above any
/// tolerance under S6's factor, where e^{ik|t|} underflowed before and E read its floor C₀ u. It
/// depends on k, the level, p and the class alone (constraint 9).
///
/// ```
/// use tetraleaf_math::Complex;
/// use tetraleaf_ref::helmholtz::diagonal::{BoundConstants, bound};
///
/// // A far class at moderate k a: the floor C₀ u dominates.
/// let k = Complex::new(8.0 / 3f64.sqrt() * 2.0, 0.0);
/// let e = bound(k, 3.0, 3f64.sqrt() / 2.0, 12, BoundConstants::F64);
/// assert!(e > 200.0 * f64::EPSILON / 2.0 && e < 1e-12);
/// ```
///
/// # Panics
///
/// If |t| ≤ 0 or k = 0.
pub fn bound(
    k: Complex<f64>,
    distance: f64,
    circumradius: f64,
    p: usize,
    constants: BoundConstants,
) -> f64 {
    bound_damped(k, distance, circumradius, p, constants, DampingFactor::S6)
}

/// The bound of [`bound`] with the damping factor `factor` in place of S6's (Helmholtz CH5.1c2):
///
/// ```text
/// E = C_T |k||t| u max_{j ≤ 2p} (2j + 1)|hⱼ(k|t|)| e^{Im(k)(β_t |t| + β_a 2a)} + C₀ u
/// ```
///
/// At [`DampingFactor::S6`] it is [`bound`], bit for bit; for real k every factor gives the same
/// bits. A function of k, the level, p, the class and the factor alone (constraint 9).
///
/// ```
/// use tetraleaf_math::Complex;
/// use tetraleaf_ref::helmholtz::diagonal::{BoundConstants, DampingFactor, bound, bound_damped};
///
/// // A damped class: the factor of the radii alone lies below S6's.
/// let k = Complex::new(8.0, 0.8);
/// let (t, a) = (6.0, 3f64.sqrt());
/// let s6 = bound(k, t, a, 16, BoundConstants::F64);
/// let radii = bound_damped(k, t, a, 16, BoundConstants::F64, DampingFactor::RADII);
/// assert!(radii < s6);
/// ```
///
/// # Panics
///
/// If |t| ≤ 0 or k = 0.
pub fn bound_damped(
    k: Complex<f64>,
    distance: f64,
    circumradius: f64,
    p: usize,
    constants: BoundConstants,
    factor: DampingFactor,
) -> f64 {
    assert!(distance > 0.0, "the offset must have a positive length");
    assert!(k.norm() > 0.0, "the wavenumber must be nonzero");
    let z = k * distance;
    let exponent = factor.distance * distance + factor.radii * (2.0 * circumradius);
    let log10 = log10_hankel_term(z, 2 * p) + (k.im * exponent) * core::f64::consts::LOG10_E;
    constants.c_t * constants.unit_roundoff * 10f64.powf(log10)
        + constants.c_0 * constants.unit_roundoff
}

/// log₁₀ of |z| max_{j ≤ l_max} (2j + 1)|hⱼ(z)|, finite for every finite z ≠ 0 (hⱼ(z) is e^{iz}
/// times a polynomial in 1/z, so the upward recursion from h₀ and h₁ carries e^{iz} as a common
/// factor; from [`DAMPING_FACTORED_FROM`] its modulus is kept in log space).
fn log10_hankel_term(z: Complex<f64>, l_max: usize) -> f64 {
    let i = Complex::new(0.0, 1.0);
    let (e, damping) = if z.im < DAMPING_FACTORED_FROM {
        ((i * z).exp(), 0.0)
    } else {
        (
            Complex::new(0.0, z.re).exp(),
            -z.im * core::f64::consts::LOG10_E,
        )
    };
    let mut h0 = -(i * e) / z;
    let mut h1 = -(e * (z + i)) / (z * z);
    let mut offset = 0.0f64; // the h are 10^offset times the values kept
    let mut best = h0.norm().log10();
    if l_max >= 1 {
        best = best.max((3.0 * h1.norm()).log10());
    }
    for l in 1..l_max {
        let h2 = h1 * (2 * l + 1) as f64 / z - h0;
        h0 = h1;
        h1 = h2;
        best = best.max(((2 * l + 3) as f64 * h1.norm()).log10() + offset);
        if h1.norm() > 1e200 {
            h0 *= 1e-200;
            h1 *= 1e-200;
            offset += 200.0;
        }
    }
    best + z.norm().log10() + damping
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The log-space term against the direct maximum where nothing overflows, and finite
    /// beyond the exponent range.
    #[test]
    fn hankel_term_in_log_space() {
        let z = Complex::new(7.5f64, 0.3);
        let l_max = 40;
        let mut h = vec![Complex::new(0.0, 0.0); l_max + 1];
        tetraleaf_math::radial::hankel_h(z, 1.0, &mut h, None);
        // hankel_h scales by e^{Im z}; undo it.
        let damp = (-z.im).exp();
        let direct = (0..=l_max)
            .map(|j| (2 * j + 1) as f64 * h[j].norm() * damp)
            .fold(0.0, f64::max)
            * z.norm();
        let log = log10_hankel_term(z, l_max);
        assert!(
            (log - direct.log10()).abs() < 1e-12,
            "{log} {}",
            direct.log10()
        );
        let far = log10_hankel_term(Complex::new(5.0, 0.0), 600);
        assert!(far.is_finite() && far > 400.0);
    }

    /// log₁₀ of |z| max (2j + 1)|hⱼ(z)| from `tetraleaf_math`'s ĥⱼ = e^{Im z} hⱼ (an independent f64
    /// implementation, finite at any damping), the modulus e^{−Im z} added in log space.
    fn log10_term_from_math(z: Complex<f64>, l_max: usize) -> f64 {
        let mut h = vec![Complex::new(0.0, 0.0); l_max + 1];
        tetraleaf_math::radial::hankel_h(z, 1.0, &mut h, None);
        let best = (0..=l_max)
            .map(|j| ((2 * j + 1) as f64 * h[j].norm()).log10())
            .fold(f64::NEG_INFINITY, f64::max);
        best + z.norm().log10() - z.im * core::f64::consts::LOG10_E
    }

    /// The term as formed before Helmholtz CH5.5, from e^{iz} whole at every z.
    fn log10_term_before(z: Complex<f64>, l_max: usize) -> f64 {
        let i = Complex::new(0.0, 1.0);
        let e = (i * z).exp();
        let mut h0 = -(i * e) / z;
        let mut h1 = -(e * (z + i)) / (z * z);
        let mut offset = 0.0f64;
        let mut best = h0.norm().log10();
        if l_max >= 1 {
            best = best.max((3.0 * h1.norm()).log10());
        }
        for l in 1..l_max {
            let h2 = h1 * (2 * l + 1) as f64 / z - h0;
            h0 = h1;
            h1 = h2;
            best = best.max(((2 * l + 3) as f64 * h1.norm()).log10() + offset);
            if h1.norm() > 1e200 {
                h0 *= 1e-200;
                h1 *= 1e-200;
                offset += 200.0;
            }
        }
        best + z.norm().log10()
    }

    /// Helmholtz CH5.5: below `DAMPING_FACTORED_FROM` the term is the form before CH5.5 bit for bit;
    /// from it the term is finite at any damping and agrees with `tetraleaf_math`'s Hankel functions
    /// (where the old form underflowed to −∞ from Im z ≈ 745), and the two forms agree at the
    /// threshold, where both are finite.
    #[test]
    fn the_hankel_term_at_strong_damping() {
        for &z in &[
            Complex::new(7.5, 0.3),
            Complex::new(15.0, 500.0),
            Complex::new(30.0, 599.0),
        ] {
            for l_max in [0, 1, 30] {
                assert_eq!(
                    log10_hankel_term(z, l_max).to_bits(),
                    log10_term_before(z, l_max).to_bits(),
                    "{z} {l_max}"
                );
            }
        }
        for &(re, im) in &[
            (3.0, 600.0),
            (30.0, 600.0),
            (15.0, 750.0),
            (39.0, 1300.0),
            (3.75, 3000.0),
        ] {
            let z = Complex::new(re, im);
            for l_max in [0, 1, 30] {
                let got = log10_hankel_term(z, l_max);
                let want = log10_term_from_math(z, l_max);
                assert!(
                    got.is_finite() && (got - want).abs() < 1e-12,
                    "{z} {l_max}: {got} against {want}"
                );
            }
        }
        for l_max in [0, 1, 30] {
            let z = Complex::new(30.0, DAMPING_FACTORED_FROM);
            let (new, old) = (log10_hankel_term(z, l_max), log10_term_before(z, l_max));
            assert!((new - old).abs() < 1e-12, "{l_max}: {new} {old}");
        }
        // The old form's underflow: −∞ where e^{iz} is zero.
        assert_eq!(
            log10_term_before(Complex::new(15.0, 750.0), 30),
            f64::NEG_INFINITY
        );
    }

    /// Helmholtz CH5.5, the H5 gate's G1 (W1 at kD = 30 + 1000i, level 2 in its units k̂ = 3.75 + 125i,
    /// p = 15): S6's bound of every class lies far above any tolerance (each class's E ≈ e^{Im k̂ 2a}
    /// times the Hankel term's polynomial), where the old term gave the floor C₀ u to every class with
    /// |t| > 5.96, Im z > 745. Under the factor of the radii E is finite and small on the far classes.
    #[test]
    fn the_bound_at_strong_damping() {
        let k = Complex::new(3.75, 125.0);
        let a = 3f64.sqrt();
        let c = BoundConstants::F64;
        let floor = c.c_0 * c.unit_roundoff;
        let mut underflowed = 0;
        for class in super::super::classes() {
            let t = 2.0 * f64::from(class.squared_distance).sqrt();
            let e = bound(k, t, a, 15, c);
            assert!(!e.is_nan() && e > 1.0, "|t| = {t}: E = {e}");
            let before = c.c_t
                * c.unit_roundoff
                * 10f64.powf(
                    log10_term_before(k * t, 30)
                        + (k.im * (t + 2.0 * a)) * core::f64::consts::LOG10_E,
                )
                + c.c_0 * c.unit_roundoff;
            if t > 745.0 / 125.0 {
                assert_eq!(before, floor, "|t| = {t}: the old form's floor");
                underflowed += 1;
            }
            let radii = bound_damped(k, t, a, 15, c, DampingFactor::RADII);
            assert!(radii.is_finite() && radii >= floor, "|t| = {t}: {radii}");
            if t > 8.0 {
                assert_eq!(radii, floor, "|t| = {t}: the radii's E at its floor");
            }
        }
        assert_eq!(underflowed, 25, "the classes of the H5 gate's G1");
    }

    /// S6's factor is `bound`'s, the S6 form before Helmholtz CH5.1c2 bit for bit; the factor of the
    /// radii is the Hankel term times e^{Im(k) 2a} plus the floor; for real k every factor is 1.
    #[test]
    fn damping_factors() {
        let c = BoundConstants::F64;
        let a = 3f64.sqrt();
        let before = |k: Complex<f64>, t: f64, p: usize| {
            // The S6 form as written before CH5.1c2.
            let log10 = log10_hankel_term(k * t, 2 * p)
                + (k.im * (t + 2.0 * a)) * core::f64::consts::LOG10_E;
            c.c_t * c.unit_roundoff * 10f64.powf(log10) + c.c_0 * c.unit_roundoff
        };
        let other = DampingFactor {
            distance: 0.5,
            radii: 0.35,
        };
        for &(re, im) in &[
            (8.0, 0.0),
            (8.0, 0.8),
            (30.0, 3.0),
            (3.0, 30.0),
            (60.0, 0.12),
        ] {
            let k = Complex::new(re, im);
            for &(t, p) in &[(4.0, 12), (6.0, 20), (2.0 * 3f64.sqrt() * 2.0, 40)] {
                let s6 = bound_damped(k, t, a, p, c, DampingFactor::S6);
                assert_eq!(s6.to_bits(), bound(k, t, a, p, c).to_bits());
                assert_eq!(s6.to_bits(), before(k, t, p).to_bits());
                let radii = bound_damped(k, t, a, p, c, DampingFactor::RADII);
                let term = 10f64.powf(log10_hankel_term(k * t, 2 * p))
                    * c.c_t
                    * c.unit_roundoff
                    * (im * 2.0 * a).exp();
                let expected = term + c.c_0 * c.unit_roundoff;
                assert!(
                    (radii - expected).abs() <= 1e-12 * expected,
                    "{radii} {expected}"
                );
                let partial = bound_damped(k, t, a, p, c, other);
                if im == 0.0 {
                    assert_eq!(radii.to_bits(), s6.to_bits());
                    assert_eq!(partial.to_bits(), s6.to_bits());
                } else {
                    assert!(radii < s6 && partial < s6, "{k} {t} {p}");
                }
            }
        }
    }
}
