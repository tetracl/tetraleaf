//! Helpers shared by the Helmholtz P2P tests: a seeded generator, the term magnitudes,
//! the error measures and a recorder for worst errors.

use tetraleaf_math::Complex;

pub type C = Complex<f64>;

pub use tetraleaf_test_support::SplitMix64;

/// The draws of these tests beyond the shared [`SplitMix64`]'s.
pub trait Draws {
    /// `n` points uniform in the cube `centre` + [−half, half]³.
    fn points(&mut self, n: usize, centre: [f64; 3], half: f64) -> Vec<[f64; 3]>;

    /// `n` real charges uniform in [−1, 1].
    fn real_charges(&mut self, n: usize) -> Vec<f64>;

    /// `n` complex charges, each part uniform in [−1, 1] (proposal §9.1).
    fn complex_charges(&mut self, n: usize) -> Vec<C>;
}

impl Draws for SplitMix64 {
    fn points(&mut self, n: usize, centre: [f64; 3], half: f64) -> Vec<[f64; 3]> {
        (0..n)
            .map(|_| centre.map(|c| c + self.range(-half, half)))
            .collect()
    }

    fn real_charges(&mut self, n: usize) -> Vec<f64> {
        (0..n).map(|_| self.range(-1.0, 1.0)).collect()
    }

    fn complex_charges(&mut self, n: usize) -> Vec<C> {
        (0..n)
            .map(|_| C::new(self.range(-1.0, 1.0), self.range(-1.0, 1.0)))
            .collect()
    }
}

/// The real charges as complex numbers with zero imaginary parts.
pub fn complexify(q: &[f64]) -> Vec<C> {
    q.iter().map(|&q| C::new(q, 0.0)).collect()
}

/// The term magnitudes of a target x: (Σⱼ |qⱼ| |e^{ikr}|/r, Σⱼ |qⱼ| |ikr − 1| |e^{ikr}|/r²),
/// exact coincidences skipped, in f64.
pub fn magnitudes(k: C, sources: &[[f64; 3]], charges: &[C], x: [f64; 3]) -> (f64, f64) {
    let (mut potential, mut gradient) = (0.0, 0.0);
    for (&y, &q) in sources.iter().zip(charges) {
        if x == y {
            continue;
        }
        let r = distance(x, y);
        let decay = (-k.im * r).exp();
        potential += q.norm() * decay / r;
        gradient += q.norm() * (C::new(0.0, 1.0) * k * r - 1.0).norm() * decay / (r * r);
    }
    (potential, gradient)
}

pub fn distance(x: [f64; 3], y: [f64; 3]) -> f64 {
    ((x[0] - y[0]).powi(2) + (x[1] - y[1]).powi(2) + (x[2] - y[2]).powi(2)).sqrt()
}

/// The Euclidean norm of the difference of two complex 3-vectors.
pub fn gradient_error(a: [C; 3], b: [C; 3]) -> f64 {
    (0..3).map(|i| (a[i] - b[i]).norm_sqr()).sum::<f64>().sqrt()
}

/// The relative ℓ2 error ‖a − b‖₂ / ‖b‖₂ of proposal §9.1.
pub fn rel_l2(a: &[C], b: &[C]) -> f64 {
    let num: f64 = a.iter().zip(b).map(|(x, y)| (x - y).norm_sqr()).sum();
    let den: f64 = b.iter().map(|y| y.norm_sqr()).sum();
    (num / den).sqrt()
}

/// The relative ℓ2 error of gradient fields.
pub fn rel_l2_gradient(a: &[[C; 3]], b: &[[C; 3]]) -> f64 {
    let flat = |g: &[[C; 3]]| g.iter().flatten().copied().collect::<Vec<_>>();
    rel_l2(&flat(a), &flat(b))
}

/// The largest of a sequence of errors, with a label for the worst one.
#[derive(Default)]
pub struct Worst {
    pub value: f64,
    pub label: String,
}

impl Worst {
    pub fn record(&mut self, value: f64, label: impl FnOnce() -> String) {
        assert!(!value.is_nan(), "a NaN error");
        if value > self.value {
            self.value = value;
            self.label = label();
        }
    }

    pub fn check(&self, tol: f64, what: &str) {
        println!("{what}: worst {:.2e} at {}", self.value, self.label);
        assert!(
            self.value <= tol,
            "{what}: {:.3e} > {tol:.1e} at {}",
            self.value,
            self.label
        );
    }
}
