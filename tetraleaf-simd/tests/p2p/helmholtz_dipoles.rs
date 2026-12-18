//! `P2pKernel::evaluate_helmholtz_dipoles` and `evaluate_yukawa_dipoles` (Helmholtz CH9.0c1;
//! CONVENTIONS §3.15, "Dipole sources") on every ISA this machine offers, against
//! `tetraleaf_ref::helmholtz::p2p::{p2p_dipoles, direct_sum_dipoles, p2p_dipoles_yukawa,
//! direct_sum_dipoles_yukawa}`, with real and complex moments and real, complex and imaginary k.
//!
//! Error measures (κ = |k| r, E = e^{−Im(k) r}, |d| the moment's complex Euclidean norm):
//! - *Terms*: one source and one target with r² log-uniform over the kernel domain (in f32
//!   from 2⁻⁸⁰, the dipole range, and with gradients 4 (1 + κ)² / r³ ≤ 2¹²⁶), the potential
//!   alone and with gradients, real and complex moments, alternating; Re(k) r log-uniform in
//!   [10⁻⁶, 2¹⁰] (and Re k = 0 for every sixteenth group of four pairs), Im k = 0 for a third
//!   of the pairs and Im(k) r log-uniform in [10⁻⁶, 64 (f32) or 512 (f64)] otherwise; |d|
//!   log-uniform in [2⁻²⁰, 1] with a random direction (and random phases, complex): each part
//!   of the potential against the reference's term in the same precision relative to
//!   |d| (1 + κ) E / r², each part of each gradient component relative to
//!   |d| (1 + κ)² E / r³, in units of u_T; tolerances (76 + 12 κ) u_T and (400 + 48 κ) u_T
//!   (docs/design/simd-p2p.md §4.13), where the terms' products stay normal
//!   (|d| r (1 + κ) E, and with gradients |d| (1 + κ)² E, at least 2^(e_min); binding in f32
//!   only). Yukawa's terms the same at Re k = 0 with real moments.
//! - *Sums*: against the direct sums on the exactly widened inputs, from the same initial
//!   outputs, relative per target to the initial value's largest part plus Σⱼ |dⱼ| (1 + κⱼ) Eⱼ / rⱼ²
//!   (potential) and Σⱼ |dⱼ| (1 + κⱼ)² Eⱼ / rⱼ³ (each part of each gradient component): 1e-5
//!   (f32) and 1e-13 (f64), as Laplace's dipoles, or twice the error of the reference P2P on
//!   the same inputs where that is larger.
//! - *Bits*: with real moments the real plane at k = 0 equals `evaluate_dipoles` and at k = iκ
//!   `evaluate_yukawa_dipoles`, and `evaluate_yukawa_dipoles` at κ = 0 equals
//!   `evaluate_dipoles`, bit for bit on every vector ISA; complex moments with Im d = 0 give the
//!   real moments' values (compared as numbers); the scalar path equals the references bit for
//!   bit on grid-valued inputs (where r² = 0 exactly when the points coincide); chunk and
//!   target-position invariance bit for bit on every ISA.

use tetraleaf_math::Complex;
use tetraleaf_ref::helmholtz::p2p::{
    direct_sum_dipoles, direct_sum_dipoles_yukawa, p2p_dipoles, p2p_dipoles_yukawa,
};
use tetraleaf_simd::{HelmholtzMoments, Isa, P2pKernel};

use crate::common::{
    DOMAIN_MAX, DOMAIN_MIN, Draws, Precision, SplitMix64, Worst, kernels, seeded, widen,
};

/// Each part of the potential term's tolerance at k = 0, in u_T relative to
/// |d| (1 + |k| r) e^{−Im(k) r} / r².
const POTENTIAL_TERM_U: f64 = 76.0;
/// Each part of each gradient component's tolerance at k = 0, in u_T relative to
/// |d| (1 + |k| r)² e^{−Im(k) r} / r³.
const GRADIENT_TERM_U: f64 = 400.0;
/// The potential tolerance's growth with |k| r, in u_T per unit of |k| r.
const POTENTIAL_KR_U: f64 = 12.0;
/// The gradient tolerance's growth with |k| r, in u_T per unit of |k| r.
const GRADIENT_KR_U: f64 = 48.0;
/// The largest Re(k) r of the contract: the sine and cosine's domain, 2¹⁰.
const RE_KR_MAX: f64 = 1024.0;

/// The range of the contract per precision.
trait Contract: Precision {
    /// The largest Im(k) r of the contract: 64 in f32 and 512 in f64.
    const IM_KR_MAX: f64;
    /// The smallest r² of the contract: 2⁻⁸⁰ in f32 (Laplace's dipole range at |dₖ| ≤ 1),
    /// the domain's 2⁻¹⁰⁸ in f64.
    const R2_MIN: f64;
    /// The largest 4 (1 + |k| r)² / r³ of the gradient contract: 2¹²⁶ in f32, no limit on the
    /// kernel domain in f64.
    const GRADIENT_FACTOR_MAX: f64;
    /// The sum tolerance of the dipoles (Laplace's): 1e-5 in f32 and 1e-13 in f64.
    const DIPOLE_SUM_TOL: f64;
    /// The smallest normal number, 2^(e_min): the terms' products stay at or above it
    /// (design §4.13, "Range"; only binding in f32 on the kernel domain).
    const NORMAL_MIN: f64;
}

impl Contract for f32 {
    const IM_KR_MAX: f64 = 64.0;
    const R2_MIN: f64 = 8.271806125530277e-25;
    const GRADIENT_FACTOR_MAX: f64 = 8.507059173023462e37;
    const DIPOLE_SUM_TOL: f64 = 1e-5;
    const NORMAL_MIN: f64 = 1.1754943508222875e-38;
}

impl Contract for f64 {
    const IM_KR_MAX: f64 = 512.0;
    const R2_MIN: f64 = DOMAIN_MIN;
    const GRADIENT_FACTOR_MAX: f64 = f64::INFINITY;
    const DIPOLE_SUM_TOL: f64 = 1e-13;
    const NORMAL_MIN: f64 = 2.2250738585072014e-308;
}

/// A dipole problem: real (three values per source) or complex (six: Re and Im of each
/// component) moments, and two output planes per target (the real one, then the imaginary
/// one); Yukawa's runs read the real moments and the real plane only.
#[derive(Clone, Debug)]
struct DProblem<T> {
    sources: Vec<[T; 3]>,
    moments: Vec<T>,
    complex: bool,
    targets: Vec<[T; 3]>,
    potential: Vec<T>,
    gradient: Vec<[T; 3]>,
}

impl<T: Precision> DProblem<T> {
    /// Values per source of the moments.
    fn per_source(&self) -> usize {
        if self.complex { 6 } else { 3 }
    }

    fn kernel_moments(&self) -> HelmholtzMoments<'_, T> {
        if self.complex {
            HelmholtzMoments::Complex(self.moments.as_chunks::<6>().0)
        } else {
            HelmholtzMoments::Real(self.moments.as_chunks::<3>().0)
        }
    }

    /// The moments as complex triples.
    fn complex_moments(&self) -> Vec<[Complex<T>; 3]> {
        if self.complex {
            self.moments
                .as_chunks::<6>()
                .0
                .iter()
                .map(|d| core::array::from_fn(|k| Complex::new(d[2 * k], d[2 * k + 1])))
                .collect()
        } else {
            self.moments
                .as_chunks::<3>()
                .0
                .iter()
                .map(|d| d.map(|c| Complex::new(c, T::zero())))
                .collect()
        }
    }

    /// The real moments (Yukawa's).
    fn real_moments(&self) -> &[[T; 3]] {
        assert!(!self.complex, "Yukawa takes real moments");
        self.moments.as_chunks::<3>().0
    }

    /// The real output plane (Yukawa's outputs).
    fn real_outputs(&self) -> Outputs<T> {
        let n = self.targets.len();
        (self.potential[..n].to_vec(), self.gradient[..n].to_vec())
    }
}

/// A seeded problem: `ns` sources and `nt` targets uniform in [−1, 1)³, moments uniform in
/// [−1, 1) per value, the initial outputs uniform in [−1, 1) (or zero if not `initial`).
fn random<T: Precision>(
    ns: usize,
    nt: usize,
    complex: bool,
    initial: bool,
    seed: u64,
) -> DProblem<T> {
    let mut rng = SplitMix64::new(seed);
    let per = if complex { 6 } else { 3 };
    let value = |rng: &mut SplitMix64| T::from_f64(rng.range(-1.0, 1.0));
    let sources = (0..ns).map(|_| rng.point()).collect();
    let moments = (0..ns * per).map(|_| value(&mut rng)).collect();
    let targets = (0..nt).map(|_| rng.point()).collect();
    let output = |rng: &mut SplitMix64| if initial { value(rng) } else { T::zero() };
    let potential = (0..2 * nt).map(|_| output(&mut rng)).collect();
    let gradient = (0..2 * nt)
        .map(|_| [0; 3].map(|_| output(&mut rng)))
        .collect();
    DProblem {
        sources,
        moments,
        complex,
        targets,
        potential,
        gradient,
    }
}

/// Grid-valued problems with some targets on the sources (every `step`th), so that
/// coincident pairs occur, and moments and initial outputs on the grid too.
fn grid_problems<T: Precision>(step: usize, complex: bool) -> Vec<DProblem<T>> {
    [(0, 5, 61), (9, 0, 62), (13, 29, 63), (64, 41, 64)]
        .into_iter()
        .map(|(ns, nt, seed)| {
            let mut p = seeded(ns, nt, seed).cast::<T>();
            for i in (0..nt.min(ns)).step_by(step) {
                p.targets[i] = p.sources[i];
            }
            // The moments from the charges and coordinates, all on the grid.
            let moments = p
                .sources
                .iter()
                .zip(&p.charges)
                .flat_map(|(y, &q)| {
                    let real = [q, y[1], y[0]];
                    let imag = [y[2], q, y[1]];
                    (0..3).flat_map(move |k| {
                        if complex {
                            vec![real[k], imag[k]]
                        } else {
                            vec![real[k]]
                        }
                    })
                })
                .collect();
            let potential = p
                .potential
                .iter()
                .copied()
                .chain(p.potential.iter().map(|v| -*v))
                .collect();
            let gradient = p
                .gradient
                .iter()
                .copied()
                .chain(p.gradient.iter().map(|g| g.map(|c| -c)))
                .collect();
            DProblem {
                sources: p.sources,
                moments,
                complex,
                targets: p.targets,
                potential,
                gradient,
            }
        })
        .collect()
}

/// The outputs of one evaluation, potential and gradient (the initial gradient, untouched,
/// without one).
type Outputs<T> = (Vec<T>, Vec<[T; 3]>);

fn run_helmholtz<T: Precision>(
    kernel: P2pKernel<T>,
    k: Complex<T>,
    p: &DProblem<T>,
    with_gradient: bool,
) -> Outputs<T> {
    let (mut phi, mut grad) = (p.potential.clone(), p.gradient.clone());
    let g = with_gradient.then_some(&mut grad[..]);
    kernel.evaluate_helmholtz_dipoles(k, &p.sources, p.kernel_moments(), &p.targets, &mut phi, g);
    (phi, grad)
}

/// The reference `p2p_dipoles` on `p` in the same precision, split into planes.
fn run_reference<T: Precision>(k: Complex<T>, p: &DProblem<T>, with_gradient: bool) -> Outputs<T> {
    let n = p.targets.len();
    let mut phi: Vec<Complex<T>> = (0..n)
        .map(|i| Complex::new(p.potential[i], p.potential[n + i]))
        .collect();
    let mut grad: Vec<[Complex<T>; 3]> = (0..n)
        .map(|i| core::array::from_fn(|c| Complex::new(p.gradient[i][c], p.gradient[n + i][c])))
        .collect();
    let g = with_gradient.then_some(&mut grad[..]);
    p2p_dipoles(k, &p.sources, &p.complex_moments(), &p.targets, &mut phi, g);
    let potential = phi
        .iter()
        .map(|v| v.re)
        .chain(phi.iter().map(|v| v.im))
        .collect();
    let gradient = grad
        .iter()
        .map(|g| g.map(|c| c.re))
        .chain(grad.iter().map(|g| g.map(|c| c.im)))
        .collect();
    (potential, gradient)
}

fn run_yukawa<T: Precision>(
    kernel: P2pKernel<T>,
    kappa: T,
    p: &DProblem<T>,
    with_gradient: bool,
) -> Outputs<T> {
    let (mut phi, mut grad) = p.real_outputs();
    let g = with_gradient.then_some(&mut grad[..]);
    kernel.evaluate_yukawa_dipoles(kappa, &p.sources, p.real_moments(), &p.targets, &mut phi, g);
    (phi, grad)
}

fn run_yukawa_reference<T: Precision>(
    kappa: T,
    p: &DProblem<T>,
    with_gradient: bool,
) -> Outputs<T> {
    let (mut phi, mut grad) = p.real_outputs();
    let g = with_gradient.then_some(&mut grad[..]);
    p2p_dipoles_yukawa(kappa, &p.sources, p.real_moments(), &p.targets, &mut phi, g);
    (phi, grad)
}

/// Laplace's `evaluate_dipoles` on the real moments and plane of `p`.
fn run_laplace<T: Precision>(
    kernel: P2pKernel<T>,
    p: &DProblem<T>,
    with_gradient: bool,
) -> Outputs<T> {
    let (mut phi, mut grad) = p.real_outputs();
    let g = with_gradient.then_some(&mut grad[..]);
    kernel.evaluate_dipoles(&p.sources, p.real_moments(), &p.targets, &mut phi, g);
    (phi, grad)
}

fn bits<T: Precision>((phi, grad): &Outputs<T>) -> Vec<u64> {
    phi.iter()
        .chain(grad.iter().flatten())
        .map(|v| (*v).to_f64().to_bits())
        .collect()
}

/// The values of `out`, as numbers (so that −0 equals +0).
fn values<T: Precision>((phi, grad): &Outputs<T>) -> Vec<f64> {
    phi.iter()
        .chain(grad.iter().flatten())
        .map(|v| (*v).to_f64())
        .collect()
}

/// The real plane of `out` for `n` targets.
fn real_plane<T: Precision>((phi, grad): &Outputs<T>, n: usize) -> Outputs<T> {
    (phi[..n].to_vec(), grad[..n].to_vec())
}

/// One pair with r² log-uniform in [`Contract::R2_MIN`], 2⁷], k as the module documentation
/// says for pair `i` (Re k = 0 if `yukawa`), the moment (real if not `complex`); with
/// `gradient`, within the gradient's range. Returns the problem, k, |d| and, in f64 from the
/// rounded k and the exact distance, r², Re(k) r and Im(k) r.
fn pair<T: Contract>(
    rng: &mut SplitMix64,
    i: usize,
    complex: bool,
    gradient: bool,
    yukawa: bool,
) -> (DProblem<T>, Complex<T>, f64, [f64; 3]) {
    loop {
        let r = rng.range(T::R2_MIN.log2(), DOMAIN_MAX.log2()).exp2().sqrt();
        let direction = [0; 3].map(|_| rng.range(-1.0, 1.0));
        let n = direction.iter().map(|c| c * c).sum::<f64>().sqrt();
        if n < 0.1 {
            continue;
        }
        let side = (16.0 * r).min(1.0);
        let y: [T; 3] = [0; 3].map(|_| T::from_f64(side * rng.range(-1.0, 1.0)));
        let x: [T; 3] = [0, 1, 2].map(|k| T::from_f64(y[k].to_f64() + r * direction[k] / n));
        let r2: f64 = (0..3)
            .map(|k| (x[k].to_f64() - y[k].to_f64()).powi(2))
            .sum();
        if !(T::R2_MIN..=DOMAIN_MAX).contains(&r2) {
            continue;
        }
        let r = r2.sqrt();
        let re_k = if yukawa || (i / 4).is_multiple_of(16) {
            T::zero()
        } else {
            T::from_f64(rng.range(1e-6f64.ln(), RE_KR_MAX.ln()).exp() / r)
        };
        let im_k = if i.is_multiple_of(3) {
            T::zero()
        } else {
            T::from_f64(rng.range(1e-6f64.ln(), T::IM_KR_MAX.ln()).exp() / r)
        };
        let (re_kr, im_kr) = (re_k.to_f64() * r, im_k.to_f64() * r);
        let kr = re_kr.hypot(im_kr);
        if re_kr > RE_KR_MAX
            || im_kr > T::IM_KR_MAX
            || (gradient && 4.0 * (1.0 + kr).powi(2) / (r2 * r) > T::GRADIENT_FACTOR_MAX)
            || !re_k.to_f64().is_finite()
            || !im_k.to_f64().is_finite()
        {
            continue;
        }
        // |d| log-uniform in [2⁻²⁰, 1], a random direction, and random phases if complex.
        let magnitude = rng.range(-20.0, 0.0).exp2();
        let dir = loop {
            let v = [0; 3].map(|_| rng.range(-1.0, 1.0));
            let n = v.iter().map(|c| c * c).sum::<f64>().sqrt();
            if (0.1..=1.0).contains(&n) {
                break v.map(|c| c / n);
            }
        };
        let moments: Vec<T> = if complex {
            dir.iter()
                .flat_map(|&c| {
                    let phase = rng.range(-std::f64::consts::PI, std::f64::consts::PI);
                    [
                        T::from_f64(magnitude * c * phase.cos()),
                        T::from_f64(magnitude * c * phase.sin()),
                    ]
                })
                .collect()
        } else {
            dir.iter().map(|&c| T::from_f64(magnitude * c)).collect()
        };
        let d = moments
            .iter()
            .map(|c| (*c).to_f64().powi(2))
            .sum::<f64>()
            .sqrt();
        // The terms' products stay normal (design §4.13, "Range").
        let decay = (-im_kr).exp();
        if d * r * (1.0 + kr) * decay < T::NORMAL_MIN
            || (gradient && d * (1.0 + kr).powi(2) * decay < T::NORMAL_MIN)
        {
            continue;
        }
        let problem = DProblem {
            sources: vec![y],
            moments,
            complex,
            targets: vec![x],
            potential: vec![T::zero(); 2],
            gradient: vec![[T::zero(); 3]; 2],
        };
        return (problem, Complex::new(re_k, im_k), d, [r2, re_kr, im_kr]);
    }
}

/// The largest error per |k| r decade, in u_T, for the report.
#[derive(Default)]
struct Decades {
    /// Per bin [0, 10⁻²), [10⁻², 1), [1, 10), [10, 100), [100, ∞): the largest potential
    /// and gradient errors in u_T.
    bins: [(f64, f64); 5],
    /// The largest potential and gradient errors per unit of |k| r, over |k| r ≥ 1, in u_T.
    per_kr: (f64, f64),
}

impl Decades {
    fn record(&mut self, kr: f64, ep: f64, eg: f64) {
        let bin = match kr {
            kr if kr < 1e-2 => 0,
            kr if kr < 1.0 => 1,
            kr if kr < 10.0 => 2,
            kr if kr < 100.0 => 3,
            _ => 4,
        };
        let b = &mut self.bins[bin];
        *b = (b.0.max(ep), b.1.max(eg));
        if kr >= 1.0 {
            self.per_kr = (self.per_kr.0.max(ep / kr), self.per_kr.1.max(eg / kr));
        }
    }

    fn print(&self, what: &str, isa: Isa) {
        let names = [
            "[0, 0.01)",
            "[0.01, 1)",
            "[1, 10)",
            "[10, 100)",
            "[100, max]",
        ];
        for (name, (ep, eg)) in names.iter().zip(self.bins) {
            println!(
                "{what}: {isa} |k|r in {name}: max error potential {ep:.3} u, gradient {eg:.3} u"
            );
        }
        let (ep, eg) = self.per_kr;
        println!(
            "{what}: {isa} |k|r ≥ 1: max error per unit |k|r potential {ep:.3} u, gradient {eg:.3} u"
        );
    }
}

/// The term errors of `n` pairs on every ISA, Helmholtz's (real and complex moments) or, if
/// `yukawa`, Yukawa's (real moments, Re k = 0).
fn terms<T: Contract>(test: &str, n: usize, yukawa: bool) {
    let mut worst = Worst::new(format!(
        "{test} ({}, {n} pairs, Re(k) r up to {}, Im(k) r up to {})",
        std::any::type_name::<T>(),
        if yukawa { 0.0 } else { RE_KR_MAX },
        T::IM_KR_MAX
    ));
    for kernel in kernels::<T>(test) {
        let mut rng = SplitMix64::new(0x7e4a_3a02);
        let mut decades = [Decades::default(), Decades::default()];
        for i in 0..n {
            let with_gradient = i % 2 == 1;
            let complex = !yukawa && (i / 2) % 2 == 1;
            let (p, k, d, [r2, re_kr, im_kr]) =
                pair::<T>(&mut rng, i, complex, with_gradient, yukawa);
            let (kernel_out, only, reference) = if yukawa {
                let out = run_yukawa(kernel, k.im, &p, with_gradient);
                let only = run_yukawa(kernel, k.im, &p, false);
                let reference = run_yukawa_reference(k.im, &p, with_gradient);
                (out, only, reference)
            } else {
                (
                    run_helmholtz(kernel, k, &p, with_gradient),
                    run_helmholtz(kernel, k, &p, false),
                    run_reference(k, &p, with_gradient),
                )
            };
            let ((kp, kg), (op, _), (rp, rg)) = (&kernel_out, &only, &reference);
            let finite = kp
                .iter()
                .chain(kg.iter().flatten())
                .all(|c| (*c).to_f64().is_finite());
            assert!(
                finite,
                "{} non-finite term at {p:?}, k = {k:?}",
                kernel.isa()
            );
            let r = r2.sqrt();
            let kr = re_kr.hypot(im_kr);
            let decay = (-im_kr).exp();
            let planes = kp.len();
            let scale = d * (1.0 + kr) * decay / r2;
            let ep = (0..planes)
                .map(|o| {
                    let want = rp[o].to_f64();
                    ((kp[o].to_f64() - want) / scale)
                        .abs()
                        .max(((op[o].to_f64() - want) / scale).abs())
                })
                .fold(0.0, f64::max);
            let eg = if with_gradient {
                let scale = d * (1.0 + kr).powi(2) * decay / (r2 * r);
                (0..planes)
                    .flat_map(|o| (0..3).map(move |c| (o, c)))
                    .map(|(o, c)| ((kg[o][c].to_f64() - rg[o][c].to_f64()) / scale).abs())
                    .fold(0.0, f64::max)
            } else {
                0.0
            };
            let tp = (POTENTIAL_TERM_U + POTENTIAL_KR_U * kr) * T::U;
            let tg = (GRADIENT_TERM_U + GRADIENT_KR_U * kr) * T::U;
            assert!(
                ep <= tp && eg <= tg,
                "{} pair {p:?}, k = {k:?} (Re(k) r = {re_kr:e}, Im(k) r = {im_kr:e}): errors \
                 {:.3} u (potential), {:.3} u (gradient), tolerances {:.3} u and {:.3} u",
                kernel.isa(),
                ep / T::U,
                eg / T::U,
                tp / T::U,
                tg / T::U
            );
            worst.record(kernel.isa(), (ep, eg));
            decades[usize::from(complex)].record(kr, ep / T::U, eg / T::U);
        }
        if yukawa {
            decades[0].print(test, kernel.isa());
        } else {
            decades[0].print(&format!("{test}, real moments"), kernel.isa());
            decades[1].print(&format!("{test}, complex moments"), kernel.isa());
        }
    }
    worst.print(T::U, "u");
}

#[test]
fn helmholtz_dipole_terms_f32() {
    terms::<f32>("helmholtz_dipole_terms_f32", 4096, false);
}

#[test]
fn helmholtz_dipole_terms_f64() {
    terms::<f64>("helmholtz_dipole_terms_f64", 4096, false);
}

#[test]
#[ignore = "10⁶ pairs; run in release with --ignored"]
fn helmholtz_dipole_terms_f32_large() {
    terms::<f32>("helmholtz_dipole_terms_f32_large", 1_000_000, false);
}

#[test]
#[ignore = "10⁶ pairs; run in release with --ignored"]
fn helmholtz_dipole_terms_f64_large() {
    terms::<f64>("helmholtz_dipole_terms_f64_large", 1_000_000, false);
}

#[test]
fn yukawa_dipole_terms_f32() {
    terms::<f32>("yukawa_dipole_terms_f32", 2048, true);
}

#[test]
fn yukawa_dipole_terms_f64() {
    terms::<f64>("yukawa_dipole_terms_f64", 2048, true);
}

#[test]
#[ignore = "10⁶ pairs; run in release with --ignored"]
fn yukawa_dipole_terms_f32_large() {
    terms::<f32>("yukawa_dipole_terms_f32_large", 1_000_000, true);
}

#[test]
#[ignore = "10⁶ pairs; run in release with --ignored"]
fn yukawa_dipole_terms_f64_large() {
    terms::<f64>("yukawa_dipole_terms_f64_large", 1_000_000, true);
}

/// The oracle of a dipole problem: the direct sum from the initial outputs (Helmholtz's, or
/// Yukawa's at κ = Im k with Re k = 0), the scales per target, and the reference's own errors.
struct Oracle {
    potential: Vec<Complex<f64>>,
    gradient: Vec<[Complex<f64>; 3]>,
    potential_scale: Vec<f64>,
    gradient_scale: Vec<f64>,
    reference: (f64, f64),
}

impl Oracle {
    fn new<T: Precision>(k: Complex<T>, p: &DProblem<T>, yukawa: bool) -> Self {
        let (sources, targets) = (widen(&p.sources), widen(&p.targets));
        let moments: Vec<[Complex<f64>; 3]> = p
            .complex_moments()
            .iter()
            .map(|d| d.map(|c| Complex::new(c.re.to_f64(), c.im.to_f64())))
            .collect();
        let k64 = Complex::new(k.re.to_f64(), k.im.to_f64());
        let n = targets.len();
        let w = |v: T| v.to_f64();
        let mut potential: Vec<Complex<f64>>;
        let mut gradient: Vec<[Complex<f64>; 3]>;
        if yukawa {
            let real: Vec<[f64; 3]> = moments.iter().map(|d| d.map(|c| c.re)).collect();
            let mut phi: Vec<f64> = p.potential[..n].iter().map(|v| w(*v)).collect();
            let mut grad: Vec<[f64; 3]> = p.gradient[..n].iter().map(|g| g.map(w)).collect();
            direct_sum_dipoles_yukawa(k64.im, &sources, &real, &targets, &mut phi, Some(&mut grad));
            potential = phi.iter().map(|&v| Complex::new(v, 0.0)).collect();
            gradient = grad
                .iter()
                .map(|g| g.map(|c| Complex::new(c, 0.0)))
                .collect();
        } else {
            potential = (0..n)
                .map(|i| Complex::new(w(p.potential[i]), w(p.potential[n + i])))
                .collect();
            gradient = (0..n)
                .map(|i| {
                    core::array::from_fn(|c| {
                        Complex::new(w(p.gradient[i][c]), w(p.gradient[n + i][c]))
                    })
                })
                .collect();
            direct_sum_dipoles(
                k64,
                &sources,
                &moments,
                &targets,
                &mut potential,
                Some(&mut gradient),
            );
        }
        let planes = if yukawa { 1 } else { 2 };
        let mut potential_scale = Vec::new();
        let mut gradient_scale = Vec::new();
        for (i, x) in targets.iter().enumerate() {
            let mut sp = (0..planes)
                .map(|o| w(p.potential[o * n + i]).abs())
                .fold(0.0, f64::max);
            let mut sg = (0..planes)
                .flat_map(|o| p.gradient[o * n + i])
                .map(|g| w(g).abs())
                .fold(0.0, f64::max);
            for (y, d) in sources.iter().zip(&moments) {
                if x == y {
                    continue;
                }
                let r2: f64 = (0..3).map(|c| (x[c] - y[c]).powi(2)).sum();
                let r = r2.sqrt();
                let decay = (-k64.im * r).exp();
                let dn = d.iter().map(|c| c.norm_sqr()).sum::<f64>().sqrt();
                let kr = k64.norm() * r;
                sp += dn * (1.0 + kr) * decay / r2;
                sg += dn * (1.0 + kr).powi(2) * decay / (r2 * r);
            }
            potential_scale.push(sp);
            gradient_scale.push(sg);
        }
        let mut oracle = Self {
            potential,
            gradient,
            potential_scale,
            gradient_scale,
            reference: (0.0, 0.0),
        };
        let reference = if yukawa {
            run_yukawa_reference(k.im, p, true)
        } else {
            run_reference(k, p, true)
        };
        oracle.reference = oracle.errors(&reference);
        oracle
    }

    /// The largest errors of `out` (one plane for Yukawa, two otherwise).
    fn errors<T: Precision>(&self, (phi, grad): &Outputs<T>) -> (f64, f64) {
        let relative = |got: T, want: f64, scale: f64| {
            let got = got.to_f64();
            if !got.is_finite() {
                return f64::INFINITY;
            }
            let e = (got - want).abs();
            if e == 0.0 { 0.0 } else { e / scale }
        };
        let n = self.potential.len();
        let planes = phi.len() / n.max(1);
        let mut ep = 0.0f64;
        let mut eg = 0.0f64;
        for i in 0..n {
            let (want, scale) = (self.potential[i], self.potential_scale[i]);
            ep = ep.max(relative(phi[i], want.re, scale));
            if planes == 2 {
                ep = ep.max(relative(phi[n + i], want.im, scale));
            }
            let scale = self.gradient_scale[i];
            for (c, want) in self.gradient[i].iter().enumerate() {
                eg = eg.max(relative(grad[i][c], want.re, scale));
                if planes == 2 {
                    eg = eg.max(relative(grad[n + i][c], want.im, scale));
                }
            }
        }
        (ep, eg)
    }

    fn tolerance<T: Contract>(&self) -> (f64, f64) {
        (
            T::DIPOLE_SUM_TOL.max(2.0 * self.reference.0),
            T::DIPOLE_SUM_TOL.max(2.0 * self.reference.1),
        )
    }
}

/// The wavenumbers of the sum tests, in the units of the points ([−1, 1)³, a leaf of width
/// 2): real, complex with Im k > 0, and imaginary.
fn sum_wavenumbers<T: Precision>() -> [Complex<T>; 6] {
    [
        (0.1, 0.0),
        (1.0, 0.0),
        (10.0, 0.0),
        (1.0, 0.5),
        (10.0, 1.0),
        (0.0, 1.0),
    ]
    .map(|(re, im)| Complex::new(T::from_f64(re), T::from_f64(im)))
}

fn sums<T: Contract>(test: &str, max_sources: usize) {
    let mut worst = Worst::new(format!("{test} ({})", std::any::type_name::<T>()));
    let mut problems = Vec::new();
    for (ns, nt, seed) in [
        (1, 1, 51),
        (7, 13, 52),
        (300, 71, 53),
        (max_sources, 37, 54),
    ] {
        for complex in [false, true] {
            problems.push((
                format!("uniform {ns} × {nt} complex={complex}"),
                random::<T>(ns, nt, complex, true, seed),
            ));
        }
    }
    for kernel in kernels::<T>(test) {
        for (name, p) in &problems {
            for k in sum_wavenumbers::<T>() {
                let oracle = Oracle::new(k, p, false);
                let tol = oracle.tolerance::<T>();
                let errors = oracle.errors(&run_helmholtz(kernel, k, p, true));
                assert!(
                    errors.0 <= tol.0 && errors.1 <= tol.1,
                    "{} {name}, k = {k:?}: errors {:e}, {:e} exceed {:e}, {:e}",
                    kernel.isa(),
                    errors.0,
                    errors.1,
                    tol.0,
                    tol.1
                );
                let only = run_helmholtz(kernel, k, p, false);
                let ep = oracle.errors(&(only.0, p.gradient.clone())).0;
                assert!(ep <= tol.0, "{} {name}, k = {k:?}: {ep:e}", kernel.isa());
                worst.record(kernel.isa(), errors);
            }
            if !p.complex {
                for kappa in [0.5, 4.0].map(T::from_f64) {
                    let k = Complex::new(T::zero(), kappa);
                    let oracle = Oracle::new(k, p, true);
                    let tol = oracle.tolerance::<T>();
                    let errors = oracle.errors(&run_yukawa(kernel, kappa, p, true));
                    assert!(
                        errors.0 <= tol.0 && errors.1 <= tol.1,
                        "{} {name}, Yukawa κ = {kappa:?}: errors {:e}, {:e} exceed {:e}, {:e}",
                        kernel.isa(),
                        errors.0,
                        errors.1,
                        tol.0,
                        tol.1
                    );
                    worst.record(kernel.isa(), errors);
                }
            }
        }
    }
    worst.print(1.0, "(relative)");
}

#[test]
fn helmholtz_dipole_sums_f32() {
    sums::<f32>("helmholtz_dipole_sums_f32", 512);
}

#[test]
fn helmholtz_dipole_sums_f64() {
    sums::<f64>("helmholtz_dipole_sums_f64", 512);
}

#[test]
#[ignore = "4,096 sources; run in release with --ignored"]
fn helmholtz_dipole_sums_f32_large() {
    sums::<f32>("helmholtz_dipole_sums_f32_large", 4096);
}

#[test]
#[ignore = "4,096 sources; run in release with --ignored"]
fn helmholtz_dipole_sums_f64_large() {
    sums::<f64>("helmholtz_dipole_sums_f64_large", 4096);
}

/// The identities with real moments on every vector ISA: the real plane at k = 0 is
/// Laplace's dipoles' and at k = iκ Yukawa's, Yukawa's at κ = 0 Laplace's, bit for bit; the
/// imaginary plane at k = 0 keeps its values.
fn identities<T: Precision>(test: &str) {
    for kernel in kernels::<T>(test) {
        if kernel.isa() == Isa::Scalar {
            // The scalar paths are the references' loops, which round differently.
            continue;
        }
        for p in grid_problems::<T>(3, false) {
            let nt = p.targets.len();
            for g in [false, true] {
                let laplace = run_laplace(kernel, &p, g);
                let zero = Complex::new(T::zero(), T::zero());
                let out = run_helmholtz(kernel, zero, &p, g);
                assert_eq!(
                    bits(&real_plane(&out, nt)),
                    bits(&laplace),
                    "{} k = 0 ({} sources, {nt} targets, gradient {g})",
                    kernel.isa(),
                    p.sources.len()
                );
                let initial = (p.potential[nt..].to_vec(), p.gradient[nt..].to_vec());
                let imaginary = (out.0[nt..].to_vec(), out.1[nt..].to_vec());
                assert_eq!(values(&imaginary), values(&initial), "{}", kernel.isa());
                assert_eq!(
                    bits(&run_yukawa(kernel, T::zero(), &p, g)),
                    bits(&laplace),
                    "{} Yukawa κ = 0, gradient {g}",
                    kernel.isa()
                );
                for kappa in [0.5, 3.0].map(T::from_f64) {
                    let out = run_helmholtz(kernel, Complex::new(T::zero(), kappa), &p, g);
                    assert_eq!(
                        bits(&real_plane(&out, nt)),
                        bits(&run_yukawa(kernel, kappa, &p, g)),
                        "{} k = iκ, κ = {kappa:?}, gradient {g}",
                        kernel.isa()
                    );
                }
            }
        }
    }
}

#[test]
fn helmholtz_dipoles_identities_f32() {
    // Error measure: exact equality of the bits (the real plane), of the values (the
    // imaginary plane at k = 0).
    identities::<f32>("helmholtz_dipoles_identities_f32");
}

#[test]
fn helmholtz_dipoles_identities_f64() {
    // Error measure: as for f32.
    identities::<f64>("helmholtz_dipoles_identities_f64");
}

fn complex_zero_imaginary_is_real<T: Precision>(test: &str) {
    for kernel in kernels::<T>(test) {
        let real = random::<T>(37, 45, false, true, 67);
        let complex = DProblem {
            moments: real.moments.iter().flat_map(|&d| [d, T::zero()]).collect(),
            complex: true,
            ..real.clone()
        };
        for k in
            [(1.5, 0.0), (1.5, 0.75)].map(|(a, b)| Complex::new(T::from_f64(a), T::from_f64(b)))
        {
            for g in [false, true] {
                assert_eq!(
                    values(&run_helmholtz(kernel, k, &complex, g)),
                    values(&run_helmholtz(kernel, k, &real, g)),
                    "{} k = {k:?}, gradient {g}",
                    kernel.isa()
                );
            }
        }
    }
}

#[test]
fn helmholtz_complex_moments_with_zero_imaginary_part_equal_real_ones() {
    // Error measure: exact equality of the values.
    complex_zero_imaginary_is_real::<f32>("helmholtz_complex_moments_zero_imaginary_f32");
    complex_zero_imaginary_is_real::<f64>("helmholtz_complex_moments_zero_imaginary_f64");
}

fn scalar_is_reference<T: Precision>() {
    let kernel = P2pKernel::<T>::new(Isa::Scalar).unwrap();
    for complex in [false, true] {
        for p in grid_problems::<T>(2, complex) {
            for (re, im) in [(0.0, 0.0), (0.75, 0.0), (3.5, 0.25), (0.0, 0.5)] {
                let k = Complex::new(T::from_f64(re), T::from_f64(im));
                for g in [false, true] {
                    assert_eq!(
                        bits(&run_helmholtz(kernel, k, &p, g)),
                        bits(&run_reference(k, &p, g)),
                        "({} sources, {} targets, complex {complex}, k = {k:?}, gradient {g})",
                        p.sources.len(),
                        p.targets.len()
                    );
                    if !complex {
                        assert_eq!(
                            bits(&run_yukawa(kernel, k.im, &p, g)),
                            bits(&run_yukawa_reference(k.im, &p, g)),
                            "Yukawa ({} sources, κ = {:?}, gradient {g})",
                            p.sources.len(),
                            k.im
                        );
                    }
                }
            }
        }
    }
}

#[test]
fn scalar_helmholtz_dipoles_equal_the_reference() {
    // Error measure: exact equality of the bits (grid-valued inputs: r² = 0 exactly
    // where the points coincide).
    println!("scalar_helmholtz_dipoles_equal_the_reference: ISAs run: scalar");
    scalar_is_reference::<f32>();
    scalar_is_reference::<f64>();
}

fn invariance<T: Precision>(test: &str) {
    for kernel in kernels::<T>(test) {
        for complex in [false, true] {
            let p = random::<T>(37, 45, complex, true, 81);
            let per = p.per_source();
            for k in [(1.25, 0.0), (1.25, 0.5), (0.0, 0.5)]
                .map(|(a, b)| Complex::new(T::from_f64(a), T::from_f64(b)))
            {
                let yukawa = !complex && k.re == T::zero();
                let run = |q: &DProblem<T>, g: bool| {
                    if yukawa {
                        run_yukawa(kernel, k.im, q, g)
                    } else {
                        run_helmholtz(kernel, k, q, g)
                    }
                };
                for g in [false, true] {
                    let whole = run(&p, g);
                    // Sources in two calls: the second starts from the first's outputs.
                    for split in [1, 16, 36] {
                        let mut first = p.clone();
                        first.sources.truncate(split);
                        first.moments.truncate(per * split);
                        let (phi, grad) = run(&first, g);
                        let n = p.targets.len();
                        let (potential, gradient) = if yukawa {
                            (
                                [&phi[..], &p.potential[n..]].concat(),
                                [&grad[..], &p.gradient[n..]].concat(),
                            )
                        } else {
                            (phi, grad)
                        };
                        let second = DProblem {
                            sources: p.sources[split..].to_vec(),
                            moments: p.moments[per * split..].to_vec(),
                            potential,
                            gradient,
                            ..p.clone()
                        };
                        assert_eq!(
                            bits(&run(&second, g)),
                            bits(&whole),
                            "{} complex {complex}, k = {k:?}, split {split}",
                            kernel.isa()
                        );
                    }
                    // The last `len` targets alone give their bits in the whole call.
                    let n = 45;
                    let planes = |v: &[T], len: usize| [&v[n - len..n], &v[2 * n - len..]].concat();
                    let gplanes =
                        |v: &[[T; 3]], len: usize| [&v[n - len..n], &v[2 * n - len..]].concat();
                    for len in [1, 7, 8, 17, 33, 45] {
                        let part = DProblem {
                            targets: p.targets[n - len..].to_vec(),
                            potential: planes(&p.potential, len),
                            gradient: gplanes(&p.gradient, len),
                            ..p.clone()
                        };
                        let out = run(&part, g);
                        let tail = if yukawa {
                            (whole.0[n - len..].to_vec(), whole.1[n - len..].to_vec())
                        } else {
                            (planes(&whole.0, len), gplanes(&whole.1, len))
                        };
                        assert_eq!(
                            bits(&out),
                            bits(&tail),
                            "{} complex {complex}, k = {k:?}, last {len}",
                            kernel.isa()
                        );
                    }
                }
            }
        }
    }
}

#[test]
fn helmholtz_dipoles_invariance_f32() {
    // Error measure: exact equality of the bits.
    invariance::<f32>("helmholtz_dipoles_invariance_f32");
}

#[test]
fn helmholtz_dipoles_invariance_f64() {
    // Error measure: exact equality of the bits.
    invariance::<f64>("helmholtz_dipoles_invariance_f64");
}

fn coincident_and_empty<T: Contract>(test: &str) {
    let k = Complex::new(T::from_f64(2.0), T::from_f64(0.5));
    for kernel in kernels::<T>(test) {
        for complex in [false, true] {
            // Targets on the sources: the self pairs add nothing, the outputs stay finite and
            // within the sum tolerance of the direct sum, which skips x == y.
            let mut p = random::<T>(23, 23, complex, true, 91);
            p.targets = p.sources.clone();
            let oracle = Oracle::new(k, &p, false);
            let out = run_helmholtz(kernel, k, &p, true);
            assert!(
                out.0
                    .iter()
                    .chain(out.1.iter().flatten())
                    .all(|v| (*v).to_f64().is_finite())
            );
            let tol = oracle.tolerance::<T>();
            let errors = oracle.errors(&out);
            assert!(errors.0 <= tol.0 && errors.1 <= tol.1, "{}", kernel.isa());
            // No sources: the outputs keep their bits.
            let empty = DProblem {
                sources: Vec::new(),
                moments: Vec::new(),
                ..p.clone()
            };
            for g in [false, true] {
                let out = run_helmholtz(kernel, k, &empty, g);
                assert_eq!(bits(&out), bits(&(p.potential.clone(), p.gradient.clone())));
                if !complex {
                    let out = run_yukawa(kernel, k.im, &empty, g);
                    assert_eq!(bits(&out), bits(&p.real_outputs()));
                }
            }
            // No targets.
            let none = DProblem {
                targets: Vec::new(),
                potential: Vec::new(),
                gradient: Vec::new(),
                ..p.clone()
            };
            let out = run_helmholtz(kernel, k, &none, true);
            assert!(out.0.is_empty() && out.1.is_empty());
        }
    }
}

#[test]
fn helmholtz_dipoles_coincident_and_empty_inputs_f32() {
    // Error measure: finite outputs within the sum tolerance; the bits of untouched outputs.
    coincident_and_empty::<f32>("helmholtz_dipoles_coincident_and_empty_inputs_f32");
}

#[test]
fn helmholtz_dipoles_coincident_and_empty_inputs_f64() {
    // Error measure: as for f32.
    coincident_and_empty::<f64>("helmholtz_dipoles_coincident_and_empty_inputs_f64");
}

#[test]
#[should_panic(expected = "`sources` and `dipoles` must have the same length, got 2 and 1")]
fn evaluate_helmholtz_dipoles_rejects_mismatched_moments() {
    let kernel = P2pKernel::<f64>::detect();
    let mut phi = [0.0; 2];
    let k = Complex::new(1.0, 0.0);
    let moments = HelmholtzMoments::Complex(&[[1.0; 6]]);
    kernel.evaluate_helmholtz_dipoles(k, &[[0.0; 3]; 2], moments, &[[1.0; 3]], &mut phi, None);
}

#[test]
#[should_panic(expected = "`targets × 2` and `potential` must have the same length, got 2 and 1")]
fn evaluate_helmholtz_dipoles_rejects_one_potential_plane() {
    let kernel = P2pKernel::<f32>::detect();
    let mut phi = [0.0];
    let k = Complex::new(1.0, 0.0);
    let moments = HelmholtzMoments::Real(&[[1.0; 3]]);
    kernel.evaluate_helmholtz_dipoles(k, &[[0.0; 3]], moments, &[[1.0; 3]], &mut phi, None);
}

#[test]
#[should_panic(expected = "`targets × 2` and `gradient` must have the same length, got 2 and 1")]
fn evaluate_helmholtz_dipoles_rejects_one_gradient_plane() {
    let kernel = P2pKernel::<f32>::detect();
    let (mut phi, mut grad) = ([0.0; 2], [[0.0; 3]; 1]);
    let k = Complex::new(1.0, 0.0);
    let moments = HelmholtzMoments::Real(&[[1.0; 3]]);
    kernel.evaluate_helmholtz_dipoles(
        k,
        &[[0.0; 3]],
        moments,
        &[[1.0; 3]],
        &mut phi,
        Some(&mut grad),
    );
}

#[test]
#[should_panic(expected = "Helmholtz P2P needs a finite wavenumber k with Re k ≥ 0 and Im k ≥ 0")]
fn evaluate_helmholtz_dipoles_rejects_negative_imaginary_part() {
    let kernel = P2pKernel::<f64>::detect();
    let mut phi = [0.0; 2];
    let moments = HelmholtzMoments::Real(&[[1.0; 3]]);
    let k = Complex::new(1.0, -0.5);
    kernel.evaluate_helmholtz_dipoles(k, &[[0.0; 3]], moments, &[[1.0; 3]], &mut phi, None);
}

#[test]
#[should_panic(expected = "Helmholtz P2P needs a finite wavenumber k with Re k ≥ 0 and Im k ≥ 0")]
fn evaluate_helmholtz_dipoles_rejects_nan() {
    let kernel = P2pKernel::<f64>::detect();
    let mut phi = [0.0; 2];
    let moments = HelmholtzMoments::Real(&[[1.0; 3]]);
    let k = Complex::new(f64::NAN, 0.0);
    kernel.evaluate_helmholtz_dipoles(k, &[[0.0; 3]], moments, &[[1.0; 3]], &mut phi, None);
}

#[test]
#[should_panic(expected = "Yukawa P2P needs a finite wavenumber κ ≥ 0")]
fn evaluate_yukawa_dipoles_rejects_negative_kappa() {
    let kernel = P2pKernel::<f64>::detect();
    let mut phi = [0.0];
    kernel.evaluate_yukawa_dipoles(-1.0, &[[0.0; 3]], &[[1.0; 3]], &[[1.0; 3]], &mut phi, None);
}

#[test]
#[should_panic(expected = "Yukawa P2P needs a finite wavenumber κ ≥ 0")]
fn evaluate_yukawa_dipoles_rejects_infinite_kappa() {
    let kernel = P2pKernel::<f32>::detect();
    let mut phi = [0.0];
    kernel.evaluate_yukawa_dipoles(
        f32::INFINITY,
        &[[0.0; 3]],
        &[[1.0; 3]],
        &[[1.0; 3]],
        &mut phi,
        None,
    );
}

#[test]
#[should_panic(expected = "`targets` and `potential` must have the same length, got 1 and 2")]
fn evaluate_yukawa_dipoles_rejects_mismatched_potential() {
    let kernel = P2pKernel::<f64>::detect();
    let mut phi = [0.0; 2];
    kernel.evaluate_yukawa_dipoles(1.0, &[[0.0; 3]], &[[1.0; 3]], &[[1.0; 3]], &mut phi, None);
}

#[test]
#[should_panic(expected = "Helmholtz P2P needs a finite wavenumber k with Re k ≥ 0 and Im k ≥ 0")]
fn evaluate_helmholtz_dipoles_rejects_negative_real_part() {
    let kernel = P2pKernel::<f64>::detect();
    let mut phi = [0.0; 2];
    let moments = HelmholtzMoments::Real(&[[1.0; 3]]);
    let k = Complex::new(-0.5, 0.0);
    kernel.evaluate_helmholtz_dipoles(k, &[[0.0; 3]], moments, &[[1.0; 3]], &mut phi, None);
}

#[test]
#[should_panic(expected = "`sources` and `dipoles` must have the same length, got 2 and 1")]
fn evaluate_yukawa_dipoles_rejects_mismatched_moments() {
    let kernel = P2pKernel::<f64>::detect();
    let mut phi = [0.0];
    kernel.evaluate_yukawa_dipoles(
        1.0,
        &[[0.0; 3]; 2],
        &[[1.0; 3]],
        &[[1.0; 3]],
        &mut phi,
        None,
    );
}

#[test]
#[should_panic(expected = "`targets` and `gradient` must have the same length, got 1 and 2")]
fn evaluate_yukawa_dipoles_rejects_mismatched_gradient() {
    let kernel = P2pKernel::<f32>::detect();
    let (mut phi, mut grad) = ([0.0], [[0.0; 3]; 2]);
    kernel.evaluate_yukawa_dipoles(
        1.0,
        &[[0.0; 3]],
        &[[1.0; 3]],
        &[[1.0; 3]],
        &mut phi,
        Some(&mut grad),
    );
}
