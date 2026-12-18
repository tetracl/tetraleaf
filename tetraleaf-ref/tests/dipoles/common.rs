//! Helpers shared by the dipole tests: a seeded random generator, the test frames,
//! vector arithmetic and the per-degree coefficient error.

use tetraleaf_math::Layout;
use tetraleaf_ref::Frame;

/// √3: scaled radius of the sphere around a box (CONVENTIONS §3.9).
pub const SQRT3: f64 = 1.732_050_807_568_877_2;

pub use tetraleaf_test_support::SplitMix64;

/// The draws of these tests beyond the shared [`SplitMix64`]'s.
pub trait Draws {
    /// Random vector with length uniform in [rmin, rmax] and a uniform direction.
    fn in_shell(&mut self, rmin: f64, rmax: f64) -> [f64; 3];

    /// A moment with components uniform in [−1, 1).
    fn moment(&mut self) -> [f64; 3];
}

impl Draws for SplitMix64 {
    fn in_shell(&mut self, rmin: f64, rmax: f64) -> [f64; 3] {
        let v = loop {
            let v = [0; 3].map(|_| self.range(-1.0, 1.0));
            let r = norm(v);
            if (1e-3..=1.0).contains(&r) {
                break v.map(|c| c / r);
            }
        };
        let r = self.range(rmin, rmax);
        v.map(|c| r * c)
    }

    fn moment(&mut self) -> [f64; 3] {
        [0; 3].map(|_| self.range(-1.0, 1.0))
    }
}

/// The test frames: radii {1, 0.37, 2⁻¹⁶}, at centres away from the origin.
pub fn frames() -> Vec<Frame<f64>> {
    vec![
        Frame::new([0.3, -1.1, 0.7], 1.0),
        Frame::new([-2.5, 1.75, 3.25], 0.37),
        Frame::new([0.3, -1.1, 0.7], 2f64.powi(-16)),
    ]
}

/// c + r u.
pub fn place(frame: &Frame<f64>, u: [f64; 3]) -> [f64; 3] {
    core::array::from_fn(|k| frame.centre[k] + frame.radius * u[k])
}

pub fn norm(v: [f64; 3]) -> f64 {
    (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()
}

/// (p + 1)².
pub fn len(p: usize) -> usize {
    Layout::new(p).len()
}

/// The largest error per degree, relative to the largest magnitude of `want` in that
/// degree (the measure of tools/fixtures: single slots can be arbitrarily close to
/// zero), over every degree n ≤ p; a degree whose `want` vanishes (degree 0 of a dipole
/// multipole) is measured absolutely.
pub fn degree_error(p: usize, got: &[f64], want: &[f64]) -> f64 {
    let layout = Layout::new(p);
    let mut worst: f64 = 0.0;
    for n in 0..=p {
        let slots = (-(n as isize)..=n as isize).map(|m| layout.idx(n, m));
        let scale = slots.clone().map(|i| want[i].abs()).fold(0.0, f64::max);
        let scale = if scale > 0.0 { scale } else { 1.0 };
        for i in slots {
            worst = worst.max((got[i] - want[i]).abs() / scale);
        }
    }
    worst
}
