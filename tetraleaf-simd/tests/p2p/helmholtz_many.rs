//! The Helmholtz family's several charge vectors (Helmholtz CH9.2b):
//! `P2pKernel::evaluate_helmholtz_many` against `P2pKernel::evaluate_helmholtz` vector by
//! vector, and `P2pKernel::evaluate_yukawa_many` against `P2pKernel::evaluate_yukawa` column by
//! column, on every ISA, in f32 and f64, real and complex charges, real and damped k, potential
//! only and with gradients, from nonzero initial outputs.
//!
//! Error measure: exact equality of the bits of every output (as their f64 widening): vector v
//! of the several-vector call must be the one-vector call on vector v's charges. The sizes cover
//! every block and tail of the targets (whole vectors and the padded tail) and of the vector
//! groups (the shipped 8, and the remainders 4, 2 and 1, with and without gradients; every group
//! size and K is `src/arch/tests.rs`' `p2p_shared_many_is_the_single_skeleton_vector_by_vector`),
//! with sources that coincide
//! with targets (r² = 0) and repeated sources.

use tetraleaf_math::Complex;
use tetraleaf_simd::{HelmholtzCharges, P2pKernel, SimdScalar};

use crate::common::kernels;
use tetraleaf_test_support::SplitMix64;

/// k 2⁻¹⁰ for k uniform in [−4096, 4096]: exact in f32 and f64.
fn grid<T: SimdScalar>(rng: &mut SplitMix64) -> T {
    let k = (rng.next_u64() % 8193) as i32 - 4096;
    T::from_f64(f64::from(k) / 1024.0)
}

fn point<T: SimdScalar>(rng: &mut SplitMix64) -> [T; 3] {
    [grid(rng), grid(rng), grid(rng)]
}

/// The bits of `values`, widened to f64.
fn bits<T: SimdScalar>(values: &[T]) -> Vec<u64> {
    values.iter().map(|&v| v.to_f64().to_bits()).collect()
}

fn gradient_bits<T: SimdScalar>(values: &[[T; 3]]) -> Vec<u64> {
    values
        .iter()
        .flatten()
        .map(|&v| v.to_f64().to_bits())
        .collect()
}

/// Sources with a repeated one, targets with some at sources (r² = 0).
fn points<T: SimdScalar>(
    rng: &mut SplitMix64,
    n_s: usize,
    n_t: usize,
) -> (Vec<[T; 3]>, Vec<[T; 3]>) {
    let mut sources: Vec<[T; 3]> = (0..n_s).map(|_| point(rng)).collect();
    if n_s > 2 {
        sources[2] = sources[0];
    }
    let mut targets: Vec<[T; 3]> = (0..n_t).map(|_| point(rng)).collect();
    for (i, target) in targets.iter_mut().enumerate().step_by(3) {
        if n_s > 0 {
            *target = sources[i % n_s];
        }
    }
    (sources, targets)
}

const SOURCES: [usize; 3] = [0, 1, 40];
const TARGETS: [usize; 5] = [0, 1, 7, 9, 33];
const VECTORS: [usize; 6] = [1, 2, 3, 5, 8, 9];

#[test]
fn helmholtz_vectors_are_evaluate_helmholtz_vector_by_vector_bit_for_bit() {
    helmholtz_vectors::<f32>();
    helmholtz_vectors::<f64>();
}

fn helmholtz_vectors<T: SimdScalar>() {
    let mut rng = SplitMix64::new(0x92b);
    let kernels =
        kernels::<T>("helmholtz_vectors_are_evaluate_helmholtz_vector_by_vector_bit_for_bit");
    let ks =
        [(2.0, 0.0), (3.0, 0.75)].map(|(re, im)| Complex::new(T::from_f64(re), T::from_f64(im)));
    for kernel in &kernels {
        for n_s in SOURCES {
            for n_t in TARGETS {
                for m in VECTORS {
                    let (sources, targets) = points::<T>(&mut rng, n_s, n_t);
                    for complex in [false, true] {
                        let c = if complex { 2 } else { 1 };
                        let charges: Vec<T> = (0..c * m * n_s).map(|_| grid(&mut rng)).collect();
                        let potential0: Vec<T> = (0..2 * m * n_t).map(|_| grid(&mut rng)).collect();
                        let gradient0: Vec<[T; 3]> =
                            (0..2 * m * n_t).map(|_| point(&mut rng)).collect();
                        for k in ks {
                            for gradients in [false, true] {
                                let what = format!(
                                    "{} {}: {n_s} sources, {n_t} targets, m = {m}, complex \
                                     {complex}, k = {} + {}i, gradients {gradients}",
                                    kernel.isa(),
                                    core::any::type_name::<T>(),
                                    k.re.to_f64(),
                                    k.im.to_f64()
                                );
                                check_helmholtz(
                                    kernel,
                                    k,
                                    (&sources, &targets),
                                    (&charges, complex, m),
                                    (&potential0, &gradient0, gradients),
                                    &what,
                                );
                            }
                        }
                    }
                }
            }
        }
    }
}

fn wrap<T>(q: &[T], complex: bool) -> HelmholtzCharges<'_, T> {
    if complex {
        HelmholtzCharges::Complex(q)
    } else {
        HelmholtzCharges::Real(q)
    }
}

fn check_helmholtz<T: SimdScalar>(
    kernel: &P2pKernel<T>,
    k: Complex<T>,
    (sources, targets): (&[[T; 3]], &[[T; 3]]),
    (charges, complex, m): (&[T], bool, usize),
    (potential0, gradient0, gradients): (&[T], &[[T; 3]], bool),
    what: &str,
) {
    let (n_s, n_t, c) = (sources.len(), targets.len(), if complex { 2 } else { 1 });
    let (mut potential, mut gradient) = (potential0.to_vec(), gradient0.to_vec());
    kernel.evaluate_helmholtz_many(
        k,
        sources,
        wrap(charges, complex),
        m,
        targets,
        &mut potential,
        gradients.then_some(&mut gradient[..]),
    );
    for v in 0..m {
        let q: Vec<T> = (0..n_s)
            .flat_map(|j| {
                charges[(j * m + v) * c..(j * m + v + 1) * c]
                    .iter()
                    .copied()
            })
            .collect();
        let planes = 2 * v * n_t..2 * (v + 1) * n_t;
        let mut phi = potential0[planes.clone()].to_vec();
        let mut g = gradient0[planes.clone()].to_vec();
        kernel.evaluate_helmholtz(
            k,
            sources,
            wrap(&q, complex),
            targets,
            &mut phi,
            gradients.then_some(&mut g[..]),
        );
        assert_eq!(
            bits(&potential[planes.clone()]),
            bits(&phi),
            "{what}: vector {v}'s potential"
        );
        let got = &gradient[planes];
        assert_eq!(
            gradient_bits(got),
            gradient_bits(&g),
            "{what}: vector {v}'s gradient"
        );
    }
}

#[test]
fn yukawa_columns_are_evaluate_yukawa_column_by_column_bit_for_bit() {
    yukawa_columns::<f32>();
    yukawa_columns::<f64>();
}

fn yukawa_columns<T: SimdScalar>() {
    let mut rng = SplitMix64::new(0x92c);
    let kernels = kernels::<T>("yukawa_columns_are_evaluate_yukawa_column_by_column_bit_for_bit");
    for kernel in &kernels {
        for n_s in SOURCES {
            for n_t in TARGETS {
                for m in VECTORS {
                    let (sources, targets) = points::<T>(&mut rng, n_s, n_t);
                    let charges: Vec<T> = (0..m * n_s).map(|_| grid(&mut rng)).collect();
                    let potential0: Vec<T> = (0..m * n_t).map(|_| grid(&mut rng)).collect();
                    let gradient0: Vec<[T; 3]> = (0..m * n_t).map(|_| point(&mut rng)).collect();
                    for kappa in [0.0, 1.5].map(T::from_f64) {
                        for gradients in [false, true] {
                            let what = format!(
                                "{} {}: {n_s} sources, {n_t} targets, m = {m}, κ = {}, \
                                 gradients {gradients}",
                                kernel.isa(),
                                core::any::type_name::<T>(),
                                kappa.to_f64()
                            );
                            let (mut potential, mut gradient) =
                                (potential0.clone(), gradient0.clone());
                            kernel.evaluate_yukawa_many(
                                kappa,
                                &sources,
                                &charges,
                                m,
                                &targets,
                                &mut potential,
                                gradients.then_some(&mut gradient[..]),
                            );
                            for v in 0..m {
                                let q: Vec<T> = (0..n_s).map(|j| charges[j * m + v]).collect();
                                let column = v * n_t..(v + 1) * n_t;
                                let mut phi = potential0[column.clone()].to_vec();
                                let mut g = gradient0[column.clone()].to_vec();
                                kernel.evaluate_yukawa(
                                    kappa,
                                    &sources,
                                    &q,
                                    &targets,
                                    &mut phi,
                                    gradients.then_some(&mut g[..]),
                                );
                                assert_eq!(
                                    bits(&potential[column.clone()]),
                                    bits(&phi),
                                    "{what}: column {v}'s potential"
                                );
                                assert_eq!(
                                    gradient_bits(&gradient[column]),
                                    gradient_bits(&g),
                                    "{what}: column {v}'s gradient"
                                );
                            }
                        }
                    }
                }
            }
        }
    }
}

/// The several-vector kernels' panics on bad input (the messages of the one-vector ones).
fn kernel() -> P2pKernel<f64> {
    P2pKernel::<f64>::detect()
}

const K2: Complex<f64> = Complex::new(2.0, 0.0);

#[test]
#[should_panic(expected = "`vectors` must be at least 1")]
fn evaluate_helmholtz_many_rejects_no_vector() {
    kernel().evaluate_helmholtz_many(K2, &[], HelmholtzCharges::Real(&[]), 0, &[], &mut [], None);
}

#[test]
#[should_panic(
    expected = "`sources × vectors × 2` and `charges` must have the same length, got 8 and 6"
)]
fn evaluate_helmholtz_many_rejects_short_charges() {
    let q = [1.0; 6];
    kernel().evaluate_helmholtz_many(
        K2,
        &[[0.0; 3]; 2],
        HelmholtzCharges::Complex(&q),
        2,
        &[],
        &mut [],
        None,
    );
}

#[test]
#[should_panic(
    expected = "`targets × vectors × 2` and `potential` must have the same length, got 12 and 6"
)]
fn evaluate_helmholtz_many_rejects_short_potential() {
    kernel().evaluate_helmholtz_many(
        K2,
        &[],
        HelmholtzCharges::Real(&[]),
        2,
        &[[0.0; 3]; 3],
        &mut [0.0; 6],
        None,
    );
}

#[test]
#[should_panic(
    expected = "`targets × vectors × 2` and `gradient` must have the same length, got 12 and 6"
)]
fn evaluate_helmholtz_many_rejects_short_gradient() {
    kernel().evaluate_helmholtz_many(
        K2,
        &[],
        HelmholtzCharges::Real(&[]),
        2,
        &[[0.0; 3]; 3],
        &mut [0.0; 12],
        Some(&mut [[0.0; 3]; 6]),
    );
}

#[test]
#[should_panic(expected = "Helmholtz P2P needs a finite wavenumber k with Re k ≥ 0 and Im k ≥ 0")]
fn evaluate_helmholtz_many_rejects_negative_k() {
    let k = Complex::new(2.0, -1.0);
    kernel().evaluate_helmholtz_many(k, &[], HelmholtzCharges::Real(&[]), 2, &[], &mut [], None);
}

#[test]
#[should_panic(expected = "`columns` must be at least 1")]
fn evaluate_yukawa_many_rejects_no_column() {
    kernel().evaluate_yukawa_many(1.0, &[], &[], 0, &[], &mut [], None);
}

#[test]
#[should_panic(
    expected = "`sources × columns` and `charges` must have the same length, got 4 and 3"
)]
fn evaluate_yukawa_many_rejects_short_charges() {
    kernel().evaluate_yukawa_many(1.0, &[[0.0; 3]; 2], &[1.0; 3], 2, &[], &mut [], None);
}

#[test]
#[should_panic(
    expected = "`targets × columns` and `gradient` must have the same length, got 6 and 3"
)]
fn evaluate_yukawa_many_rejects_short_gradient() {
    kernel().evaluate_yukawa_many(
        1.0,
        &[],
        &[],
        2,
        &[[0.0; 3]; 3],
        &mut [0.0; 6],
        Some(&mut [[0.0; 3]; 3]),
    );
}

#[test]
#[should_panic(expected = "Yukawa P2P needs a finite wavenumber κ ≥ 0")]
fn evaluate_yukawa_many_rejects_negative_kappa() {
    kernel().evaluate_yukawa_many(-1.0, &[], &[], 2, &[], &mut [], None);
}
