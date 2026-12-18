//! Seeded point distributions: uniform points in a cube and the truncated Plummer sphere.
//!
//! Every function draws from a [`SplitMix64`] passed by the caller, so a distribution
//! is fixed by the seed and by the order of the calls. tetraleaf-validate's `points`
//! re-exports [`cube`], [`plummer`] and [`PLUMMER_TRUNCATION`] beside its other
//! distributions, which draw their directions from [`in_unit_ball`].
//!
//! ```
//! use tetraleaf_test_support::{SplitMix64, points};
//!
//! let mut rng = SplitMix64::new(3);
//! let cube = points::cube(&mut rng, 100, [0.5, 0.5, 0.5], 0.5);
//! assert!(cube.iter().flatten().all(|&c| (0.0..=1.0).contains(&c)));
//! ```

use crate::SplitMix64;

/// `n` points uniform in the cube centre + [−h, h]³ with half-width `half_width` = h.
///
/// Each coordinate is drawn independently, x, y, z in turn.
pub fn cube(rng: &mut SplitMix64, n: usize, centre: [f64; 3], half_width: f64) -> Vec<[f64; 3]> {
    (0..n)
        .map(|_| core::array::from_fn(|i| centre[i] + half_width * rng.range(-1.0, 1.0)))
        .collect()
}

/// The truncation radius of [`plummer`], in units of its scale a: 10 a, which holds
/// 98.5% of the mass of the untruncated sphere.
pub const PLUMMER_TRUNCATION: f64 = 10.0;

/// `n` points of a Plummer sphere of scale `scale` = a about `centre`, truncated at
/// radius [`PLUMMER_TRUNCATION`] · a.
///
/// The density is ρ(r) ∝ (1 + r²/a²)^(−5/2), with cumulative mass
/// M(r)/M = (r/a)³ / (1 + r²/a²)^(3/2). Each point draws a mass fraction
/// u = M(r_max)/M · U for U uniform in [0, 1), so that r ≤ r_max = 10 a, and inverts
/// the cumulative mass, r = a / √(u^(−2/3) − 1), which is exact for the truncated
/// distribution, without rejection. Its direction is then uniform, as in
/// tetraleaf-validate's `points::sphere`: [`in_unit_ball`] with norm at least 10⁻³,
/// normalised. The radius comes first, then the direction.
///
/// The mean radius is a (2 − 3 S^(−1/2) + S^(−3/2)) / (M(r_max)/M) with S = 1 + 10²,
/// about 1.728 a; the median radius is about 1.29 a.
pub fn plummer(rng: &mut SplitMix64, n: usize, centre: [f64; 3], scale: f64) -> Vec<[f64; 3]> {
    let x = PLUMMER_TRUNCATION;
    let mass = x.powi(3) / (1.0 + x * x).powf(1.5);
    (0..n)
        .map(|_| {
            let u = mass * rng.uniform();
            let r = if u > 0.0 {
                scale / (u.powf(-2.0 / 3.0) - 1.0).sqrt()
            } else {
                0.0
            };
            let v = in_unit_ball(rng, 1e-3);
            let norm = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
            core::array::from_fn(|i| centre[i] + r * (v[i] / norm))
        })
        .collect()
}

/// A point uniform in the unit ball, with norm at least `min_norm`: three coordinates
/// [`SplitMix64::range`]`(−1, 1)`, x, y, z in turn, redrawn until the norm fits.
pub fn in_unit_ball(rng: &mut SplitMix64, min_norm: f64) -> [f64; 3] {
    loop {
        let v: [f64; 3] = core::array::from_fn(|_| rng.range(-1.0, 1.0));
        let norm_sq = v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
        if norm_sq <= 1.0 && norm_sq >= min_norm * min_norm {
            return v;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const CENTRE: [f64; 3] = [0.3, -1.2, 2.5];

    fn distance(x: [f64; 3], c: [f64; 3]) -> f64 {
        (0..3).map(|i| (x[i] - c[i]).powi(2)).sum::<f64>().sqrt()
    }

    #[test]
    fn cube_is_deterministic_and_inside() {
        // Error measure: exact equality of the points; absolute distance, with 4 ε of
        // rounding in centre + h v. (tetraleaf-validate's `points` tests also hold the
        // cube to its domain, beside the ball and the sphere.)
        let h = 0.7;
        let a = cube(&mut SplitMix64::new(11), 200, CENTRE, h);
        assert_eq!(a, cube(&mut SplitMix64::new(11), 200, CENTRE, h));
        assert_ne!(a, cube(&mut SplitMix64::new(12), 200, CENTRE, h));
        let tol = 4.0 * f64::EPSILON * (h + 3.0);
        for x in cube(&mut SplitMix64::new(21), 5000, CENTRE, h) {
            for i in 0..3 {
                assert!((x[i] - CENTRE[i]).abs() <= h + tol, "{x:?}");
            }
        }
    }

    #[test]
    fn plummer_is_deterministic_for_a_seed() {
        // Error measure: exact equality of the points.
        let a = plummer(&mut SplitMix64::new(11), 300, CENTRE, 0.4);
        assert_eq!(a, plummer(&mut SplitMix64::new(11), 300, CENTRE, 0.4));
        assert_ne!(a, plummer(&mut SplitMix64::new(12), 300, CENTRE, 0.4));
    }

    /// The sample mean and standard error of `values`.
    fn mean_and_standard_error(values: impl Iterator<Item = f64> + Clone) -> (f64, f64) {
        let n = values.clone().count() as f64;
        let mean = values.clone().sum::<f64>() / n;
        let variance = values.map(|v| (v - mean).powi(2)).sum::<f64>() / (n - 1.0);
        (mean, (variance / n).sqrt())
    }

    #[test]
    fn plummer_matches_its_mean_and_radius() {
        // n = 20 000. The sample mean of each coordinate against the centre, and the mean
        // radius against its analytic value for the truncated sphere,
        // a (2 − 3 S^(−1/2) + S^(−3/2)) / M(r_max) with S = 1 + 10² (the integral of
        // r dM). Error measure: the deviation in units of the sample's standard error,
        // at most 5. Every point lies within the truncation radius (up to the rounding
        // of centre + r v, 4 ε (a r_max + |c|)).
        let (n, a) = (20_000, 0.4);
        let pts = plummer(&mut SplitMix64::new(41), n, CENTRE, a);
        assert_eq!(pts.len(), n);
        for i in 0..3 {
            let (mean, se) = mean_and_standard_error(pts.iter().map(|x| x[i]));
            assert!(
                (mean - CENTRE[i]).abs() < 5.0 * se,
                "axis {i}: {mean} ± {se}"
            );
        }
        let x = PLUMMER_TRUNCATION;
        let s = 1.0 + x * x;
        let exact = a * (2.0 - 3.0 / s.sqrt() + s.powf(-1.5)) / (x.powi(3) / s.powf(1.5));
        assert!((exact / a - 1.728_07).abs() < 1e-5, "{exact}");
        let (mean, se) = mean_and_standard_error(pts.iter().map(|&p| distance(p, CENTRE)));
        assert!((mean - exact).abs() < 5.0 * se, "{mean} ± {se} vs {exact}");
        let r_max = PLUMMER_TRUNCATION * a;
        let tol = 4.0 * f64::EPSILON * (r_max + 3.0);
        let reach = pts.iter().map(|&p| distance(p, CENTRE)).fold(0.0, f64::max);
        assert!(reach <= r_max + tol, "{reach}");
        // Not concentrated at the centre only: the outer tail is populated.
        assert!(reach > 0.5 * r_max, "{reach}");
    }

    #[test]
    fn in_unit_ball_keeps_its_norms() {
        // Error measure: the norm against its bounds, exactly (the test is the
        // function's own).
        let mut rng = SplitMix64::new(5);
        for _ in 0..1000 {
            let v = in_unit_ball(&mut rng, 0.5);
            let norm_sq = v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
            assert!((0.25..=1.0).contains(&norm_sq), "{v:?}");
        }
    }
}
