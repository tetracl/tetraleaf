//! Helpers shared by the harmonics tests: a seeded random generator, random points,
//! access to complex values in real storage and the degree-relative error measure.

use tetraleaf_math::Layout;

pub use tetraleaf_test_support::SplitMix64;

/// The draws of these tests beyond the shared [`SplitMix64`]'s.
pub trait Draws {
    /// Uniformly distributed direction, by rejection sampling in the unit ball.
    fn unit_vector(&mut self) -> [f64; 3];

    /// Random point with radius uniform in [rmin, rmax] and a uniform direction.
    fn point_in_shell(&mut self, rmin: f64, rmax: f64) -> [f64; 3];
}

impl Draws for SplitMix64 {
    fn unit_vector(&mut self) -> [f64; 3] {
        loop {
            let v = [
                self.range(-1.0, 1.0),
                self.range(-1.0, 1.0),
                self.range(-1.0, 1.0),
            ];
            let r = norm(v);
            if (1e-3..=1.0).contains(&r) {
                return v.map(|c| c / r);
            }
        }
    }

    fn point_in_shell(&mut self, rmin: f64, rmax: f64) -> [f64; 3] {
        let r = self.range(rmin, rmax);
        self.unit_vector().map(|c| r * c)
    }
}

pub fn norm(v: [f64; 3]) -> f64 {
    (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()
}

/// Complex value of Xₙᵐ for any integer m, read from real storage (CONVENTIONS §3.6),
/// with Xₙ⁻ᵐ = (−1)ᵐ conj(Xₙᵐ) (§3.3) and Xₙᵐ = 0 for |m| > n.
pub fn complex_at(values: &[f64], n: usize, m: isize) -> (f64, f64) {
    let k = m.unsigned_abs();
    if k > n {
        return (0.0, 0.0);
    }
    let layout = Layout::new(n);
    if k == 0 {
        return (values[layout.idx(n, 0)], 0.0);
    }
    let re = values[layout.idx(n, k as isize)];
    let im = values[layout.idx(n, -(k as isize))];
    if m > 0 {
        (re, im)
    } else if k.is_multiple_of(2) {
        (re, -im)
    } else {
        (-re, im)
    }
}

/// Largest, over degrees n ≤ p, of max_m |computed − reference| / max_m |reference|.
///
/// Single components can be arbitrarily close to zero, so errors are measured relative
/// to the largest reference value of the same degree, as in tools/fixtures/README.md.
/// A degree whose reference values are all zero must be matched exactly.
pub fn degree_relative_error(p: usize, computed: &[f64], reference: &[f64]) -> f64 {
    let layout = Layout::new(p);
    assert_eq!(computed.len(), layout.len());
    assert_eq!(reference.len(), layout.len());
    let mut worst = 0.0_f64;
    for (_, range) in layout.degrees() {
        let scale = reference[range.clone()]
            .iter()
            .fold(0.0_f64, |acc, v| acc.max(v.abs()));
        let err = computed[range.clone()]
            .iter()
            .zip(&reference[range])
            .fold(0.0_f64, |acc, (c, r)| acc.max((c - r).abs()));
        let rel = if scale > 0.0 {
            err / scale
        } else if err == 0.0 {
            0.0
        } else {
            f64::INFINITY
        };
        worst = worst.max(rel);
    }
    worst
}
