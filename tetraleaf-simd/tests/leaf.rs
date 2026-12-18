//! `LeafKernel` (Helmholtz CH4.9c) on every available ISA against `tetraleaf_ref::leaf`:
//! - L2P (with and without gradients, several vectors) bit for bit `l2p_many`;
//! - P2M of charges (several vectors) and of dipoles within the contract
//!   |kernel − reference| ≤ C (n + 4) u_T Σ|terms| per coefficient (C = 2, n the leaf's points,
//!   Σ|terms| the sum of the points' terms' absolute values), every ISA `Isa::Scalar`'s bits, and
//!   vector v of several the one-vector call's bits.
//!
//! Points at |u| ≤ √3 around frames of random centre and radius (CONVENTIONS §3.9); the debug run
//! checks a strided subset of degrees.

use tetraleaf_math::{Layout, RealScalar, harmonics};
use tetraleaf_ref::{Frame, Workspace, leaf};
use tetraleaf_simd::{Isa, LeafKernel, LeafScratch, SimdScalar};
use tetraleaf_test_support::SplitMix64;

/// The degrees checked: every one to 12 and 18 in release, a stride in debug.
fn degrees() -> Vec<usize> {
    if cfg!(debug_assertions) {
        vec![0, 1, 2, 5, 8, 12]
    } else {
        (0..=12).chain([18, 30]).collect()
    }
}

fn kernels<T: SimdScalar>(test: &str) -> Vec<LeafKernel<T>> {
    let kernels: Vec<LeafKernel<T>> = Isa::available()
        .map(|isa| LeafKernel::new(isa).expect("an available ISA"))
        .collect();
    let run: Vec<String> = kernels.iter().map(|k| k.isa().to_string()).collect();
    let missing: Vec<String> = Isa::all()
        .filter(|isa| !isa.is_available())
        .map(|isa| isa.to_string())
        .collect();
    println!(
        "{test} ({}): ISAs run: {}; not available here: {}",
        std::any::type_name::<T>(),
        run.join(", "),
        if missing.is_empty() {
            "none".to_owned()
        } else {
            missing.join(", ")
        }
    );
    kernels
}

fn bits<T: SimdScalar>(values: &[T]) -> Vec<u64> {
    values
        .iter()
        .map(|&v| RealScalar::to_f64(v).to_bits())
        .collect()
}

/// A frame and n points around it at |u| ≤ √3.
fn frame_and_points<T: SimdScalar>(rng: &mut SplitMix64, n: usize) -> (Frame<T>, Vec<[T; 3]>) {
    let centre: [T; 3] = core::array::from_fn(|_| T::from_f64(4.0 * rng.uniform() - 2.0));
    let radius = T::from_f64(0.25 + rng.uniform());
    let points = (0..n)
        .map(|_| {
            core::array::from_fn(|k| {
                let u = 2.0 * rng.uniform() - 1.0; // |u| ≤ √3 componentwise in [−1, 1]
                T::from_f64(RealScalar::to_f64(centre[k]) + RealScalar::to_f64(radius) * u)
            })
        })
        .collect();
    (Frame { centre, radius }, points)
}

fn l2p_bit_for_bit<T: SimdScalar>(test: &str) {
    let kernels = kernels::<T>(test);
    let mut rng = SplitMix64::new(9);
    for p in degrees() {
        let len = (p + 1) * (p + 1);
        let mut ws = Workspace::<T>::new(p);
        let mut scratch = LeafScratch::<T>::new(p, 3);
        for (n, m) in [(1, 1), (3, 2), (7, 1), (16, 3), (17, 1), (33, 2)] {
            let (frame, targets) = frame_and_points::<T>(&mut rng, n);
            let locals: Vec<T> = (0..m * len)
                .map(|_| T::from_f64(rng.uniform() - 0.5))
                .collect();
            let phi0: Vec<T> = (0..m * n).map(|_| T::from_f64(rng.uniform())).collect();
            let grad0: Vec<[T; 3]> = (0..m * n)
                .map(|_| core::array::from_fn(|_| T::from_f64(rng.uniform())))
                .collect();
            for with_gradient in [false, true] {
                let (mut phi, mut grad) = (phi0.clone(), grad0.clone());
                leaf::l2p_many(
                    p,
                    &frame,
                    &locals,
                    &targets,
                    &mut ws,
                    &mut phi,
                    with_gradient.then_some(&mut grad[..]),
                );
                for kernel in &kernels {
                    let (mut kphi, mut kgrad) = (phi0.clone(), grad0.clone());
                    kernel.l2p(
                        p,
                        frame.centre,
                        frame.radius,
                        &locals,
                        &targets,
                        &mut scratch,
                        &mut kphi,
                        with_gradient.then_some(&mut kgrad[..]),
                    );
                    let what = format!(
                        "{} p = {p}, n = {n}, m = {m}, gradient {with_gradient}",
                        kernel.isa()
                    );
                    assert_eq!(bits(&kphi), bits(&phi), "potential, {what}");
                    assert_eq!(
                        bits(kgrad.as_flattened()),
                        bits(grad.as_flattened()),
                        "gradient, {what}"
                    );
                }
            }
        }
    }
}

#[test]
fn l2p_equals_the_reference_f64() {
    l2p_bit_for_bit::<f64>("l2p_equals_the_reference_f64");
}

#[test]
fn l2p_equals_the_reference_f32() {
    l2p_bit_for_bit::<f32>("l2p_equals_the_reference_f32");
}

/// The contract's bound per coefficient: C (n + 4) u Σ|terms|, C = 2.
fn within<T: SimdScalar>(got: &[T], expected: &[T], magnitude: &[f64], n: usize, what: &str) {
    let u = RealScalar::to_f64(T::epsilon()) / 2.0;
    for (i, ((g, e), a)) in got.iter().zip(expected).zip(magnitude).enumerate() {
        let error = (RealScalar::to_f64(*g) - RealScalar::to_f64(*e)).abs();
        let bound = 2.0 * (n as f64 + 4.0) * u * a;
        assert!(
            error <= bound,
            "{what}, coefficient {i}: error {error:e} above {bound:e}"
        );
    }
}

fn p2m_charges<T: SimdScalar>(test: &str) {
    let kernels = kernels::<T>(test);
    let mut rng = SplitMix64::new(10);
    for p in degrees() {
        let len = (p + 1) * (p + 1);
        let layout = Layout::new(p);
        let mut ws = Workspace::<T>::new(p);
        let mut scratch = LeafScratch::<T>::new(p, 3);
        let mut values = vec![T::zero(); len];
        for (n, m) in [(1, 1), (5, 2), (16, 1), (17, 3), (40, 1), (100, 2)] {
            let (frame, sources) = frame_and_points::<T>(&mut rng, n);
            let charges: Vec<T> = (0..m * n)
                .map(|_| T::from_f64(2.0 * rng.uniform() - 1.0))
                .collect();
            let start: Vec<T> = (0..m * len)
                .map(|_| T::from_f64(rng.uniform() - 0.5))
                .collect();
            let mut expected = start.clone();
            leaf::p2m_many(p, &frame, &sources, &charges, &mut ws, &mut expected);
            // Σ|terms| per coefficient and vector, with the start value.
            let mut magnitude: Vec<f64> =
                start.iter().map(|&x| RealScalar::to_f64(x).abs()).collect();
            for (j, &y) in sources.iter().enumerate() {
                harmonics::regular(p, frame.scaled(y), &mut values);
                for v in 0..m {
                    let q = RealScalar::to_f64(charges[j * m + v]).abs();
                    for i in 0..layout.len() {
                        magnitude[v * len + i] += q * RealScalar::to_f64(values[i]).abs();
                    }
                }
            }
            let mut first: Option<Vec<T>> = None;
            for kernel in &kernels {
                let mut got = start.clone();
                kernel.p2m(
                    p,
                    frame.centre,
                    frame.radius,
                    &sources,
                    &charges,
                    &mut scratch,
                    &mut got,
                );
                let what = format!("{} p = {p}, n = {n}, m = {m}", kernel.isa());
                within(&got, &expected, &magnitude, n, &what);
                match &first {
                    None => first = Some(got.clone()),
                    Some(f) => assert_eq!(bits(&got), bits(f), "every ISA the same bits, {what}"),
                }
                // Vector v alone gives vector v's bits.
                for v in 0..m {
                    let q: Vec<T> = (0..n).map(|j| charges[j * m + v]).collect();
                    let mut one = start[v * len..(v + 1) * len].to_vec();
                    kernel.p2m(
                        p,
                        frame.centre,
                        frame.radius,
                        &sources,
                        &q,
                        &mut scratch,
                        &mut one,
                    );
                    assert_eq!(
                        bits(&one),
                        bits(&got[v * len..(v + 1) * len]),
                        "vector {v}, {what}"
                    );
                }
            }
        }
    }
}

#[test]
fn p2m_within_the_contract_f64() {
    p2m_charges::<f64>("p2m_within_the_contract_f64");
}

#[test]
fn p2m_within_the_contract_f32() {
    p2m_charges::<f32>("p2m_within_the_contract_f32");
}

fn p2m_dipoles<T: SimdScalar>(test: &str) {
    let kernels = kernels::<T>(test);
    let mut rng = SplitMix64::new(11);
    for p in degrees() {
        let len = (p + 1) * (p + 1);
        let mut ws = Workspace::<T>::new(p);
        let mut scratch = LeafScratch::<T>::new(p, 1);
        let (mut values, mut gx, mut gy, mut gz) = (
            vec![T::zero(); len],
            vec![T::zero(); len],
            vec![T::zero(); len],
            vec![T::zero(); len],
        );
        for n in [1, 9, 16, 33, 70] {
            let (frame, sources) = frame_and_points::<T>(&mut rng, n);
            let dipoles: Vec<[T; 3]> = (0..n)
                .map(|_| core::array::from_fn(|_| T::from_f64(2.0 * rng.uniform() - 1.0)))
                .collect();
            let start: Vec<T> = (0..len).map(|_| T::from_f64(rng.uniform() - 0.5)).collect();
            let mut expected = start.clone();
            leaf::p2m_dipoles(p, &frame, &sources, &dipoles, &mut ws, &mut expected);
            let mut magnitude: Vec<f64> =
                start.iter().map(|&x| RealScalar::to_f64(x).abs()).collect();
            for (y, d) in sources.iter().zip(&dipoles) {
                harmonics::regular_grad(
                    p,
                    frame.scaled(*y),
                    &mut values,
                    [&mut gx, &mut gy, &mut gz],
                );
                let r = RealScalar::to_f64(frame.radius);
                for i in 0..len {
                    let terms = [&gx, &gy, &gz]
                        .iter()
                        .zip(d)
                        .map(|(g, dk)| {
                            (RealScalar::to_f64(*dk) / r * RealScalar::to_f64(g[i])).abs()
                        })
                        .sum::<f64>();
                    magnitude[i] += terms;
                }
            }
            let mut first: Option<Vec<T>> = None;
            for kernel in &kernels {
                let mut got = start.clone();
                kernel.p2m_dipoles(
                    p,
                    frame.centre,
                    frame.radius,
                    &sources,
                    &dipoles,
                    &mut scratch,
                    &mut got,
                );
                let what = format!("{} p = {p}, n = {n}", kernel.isa());
                within(&got, &expected, &magnitude, n + 2, &what);
                match &first {
                    None => first = Some(got.clone()),
                    Some(f) => assert_eq!(bits(&got), bits(f), "every ISA the same bits, {what}"),
                }
            }
        }
    }
}

#[test]
fn p2m_dipoles_within_the_contract_f64() {
    p2m_dipoles::<f64>("p2m_dipoles_within_the_contract_f64");
}

#[test]
fn p2m_dipoles_within_the_contract_f32() {
    p2m_dipoles::<f32>("p2m_dipoles_within_the_contract_f32");
}

#[test]
#[should_panic(expected = "the scratch holds degrees up to 3, not 4")]
fn a_scratch_of_a_lower_degree_is_refused() {
    let kernel = LeafKernel::<f64>::detect();
    let mut scratch = LeafScratch::new(3, 1);
    kernel.p2m(
        4,
        [0.0; 3],
        1.0,
        &[[0.0; 3]],
        &[1.0],
        &mut scratch,
        &mut [0.0; 25],
    );
}
