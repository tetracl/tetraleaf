//! `DiagonalKernel` (Helmholtz CH4.2d) on every available ISA against the scalar loops it
//! restates, bit for bit: the product against tetraleaf-tables' `gemm_acc` chain (restated here:
//! this crate cannot depend on tetraleaf-tables), the pair against num-complex's `g + w * f`, both
//! directions. The shapes cover the tiles and their tails on every ISA.

use tetraleaf_math::Complex;
use tetraleaf_simd::{DiagonalKernel, Isa, SimdScalar};
use tetraleaf_test_support::SplitMix64;

/// A value of either sign of magnitude in [2⁻⁶, 2⁶), with a random significand.
fn value<T: SimdScalar>(rng: &mut SplitMix64) -> T {
    let magnitude = 2f64.powf(12.0 * rng.uniform() - 6.0);
    let sign = if rng.next_u64() & 1 == 0 { 1.0 } else { -1.0 };
    T::from_f64(sign * magnitude)
}

/// The kernels of every available ISA, after printing them under the test's name.
fn kernels<T: SimdScalar>(test: &str) -> Vec<DiagonalKernel<T>> {
    let kernels: Vec<DiagonalKernel<T>> = Isa::available()
        .map(|isa| DiagonalKernel::new(isa).expect("an available ISA"))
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

/// The bits of every value.
fn bits<T: SimdScalar>(values: &[T]) -> Vec<u64> {
    values.iter().map(|&v| v.to_f64().to_bits()).collect()
}

/// `gemm_acc`'s chain: c[i ldc + j] ← c + a[i lda + l] · x[l ldx + j] for l ascending.
#[allow(clippy::too_many_arguments)]
fn naive_product<T: SimdScalar>(
    m: usize,
    n: usize,
    k: usize,
    a: &[T],
    lda: usize,
    x: &[T],
    ldx: usize,
    c: &mut [T],
    ldc: usize,
) {
    for i in 0..m {
        for j in 0..n {
            let mut acc = c[i * ldc + j];
            for l in 0..k {
                acc = acc + a[i * lda + l] * x[l * ldx + j];
            }
            c[i * ldc + j] = acc;
        }
    }
}

fn products_bit_for_bit<T: SimdScalar>(test: &str) {
    let kernels = kernels::<T>(test);
    let mut rng = SplitMix64::new(4242);
    for m in [1, 2, 3, 4, 5, 7, 9] {
        for n in [1, 2, 3, 4, 7, 8, 9, 15, 16, 17, 31, 32, 33, 64, 65] {
            for k in [1, 2, 5, 13] {
                let (lda, ldx, ldc) = (k + m % 3, n + k % 2, n + 1);
                let a: Vec<T> = (0..m * lda).map(|_| value(&mut rng)).collect();
                let x: Vec<T> = (0..k * ldx).map(|_| value(&mut rng)).collect();
                let c0: Vec<T> = (0..m * ldc).map(|_| value(&mut rng)).collect();
                let mut expected = c0.clone();
                naive_product(m, n, k, &a, lda, &x, ldx, &mut expected, ldc);
                for kernel in &kernels {
                    let mut c = c0.clone();
                    kernel.product(m, n, k, &a, lda, &x, ldx, &mut c, ldc);
                    assert_eq!(
                        bits(&c),
                        bits(&expected),
                        "{} m = {m}, n = {n}, k = {k}",
                        kernel.isa()
                    );
                }
            }
        }
    }
}

#[test]
fn products_equal_the_chain_f32() {
    products_bit_for_bit::<f32>("products_equal_the_chain_f32");
}

#[test]
fn products_equal_the_chain_f64() {
    products_bit_for_bit::<f64>("products_equal_the_chain_f64");
}

fn complex<T: SimdScalar>(rng: &mut SplitMix64) -> Complex<T> {
    Complex::new(value(rng), value(rng))
}

fn complex_bits<T: SimdScalar>(values: &[Complex<T>]) -> Vec<(u64, u64)> {
    values
        .iter()
        .map(|v| (v.re.to_f64().to_bits(), v.im.to_f64().to_bits()))
        .collect()
}

fn pairs_bit_for_bit<T: SimdScalar>(test: &str) {
    let kernels = kernels::<T>(test);
    let mut rng = SplitMix64::new(77);
    for len in [0, 1, 2, 3, 4, 5, 7, 8, 9, 15, 16, 17, 31, 33, 64, 100] {
        let f: Vec<Complex<T>> = (0..len).map(|_| complex(&mut rng)).collect();
        let w: Vec<Complex<T>> = (0..len).map(|_| complex(&mut rng)).collect();
        let g0: Vec<Complex<T>> = (0..len).map(|_| complex(&mut rng)).collect();
        for reverse in [false, true] {
            let expected: Vec<Complex<T>> = (0..len)
                .map(|j| g0[j] + w[if reverse { len - 1 - j } else { j }] * f[j])
                .collect();
            for kernel in &kernels {
                let mut g = g0.clone();
                kernel.pair(&mut g, &f, &w, reverse);
                assert_eq!(
                    complex_bits(&g),
                    complex_bits(&expected),
                    "{} length {len}, reverse {reverse}",
                    kernel.isa()
                );
            }
        }
    }
}

#[test]
fn pairs_equal_num_complex_f32() {
    pairs_bit_for_bit::<f32>("pairs_equal_num_complex_f32");
}

#[test]
fn pairs_equal_num_complex_f64() {
    pairs_bit_for_bit::<f64>("pairs_equal_num_complex_f64");
}

#[test]
fn signed_zeros_and_specials_follow_the_chain() {
    let kernels = kernels::<f64>("signed_zeros_and_specials_follow_the_chain");
    let specials = [
        0.0,
        -0.0,
        1.0,
        -1.0,
        f64::INFINITY,
        f64::MIN_POSITIVE,
        1e300,
    ];
    let mut values = Vec::new();
    for &a in &specials {
        for &b in &specials {
            values.push(Complex::new(a, b));
        }
    }
    let len = values.len();
    let f: Vec<Complex<f64>> = values.iter().rev().copied().collect();
    let w = values.clone();
    let g0: Vec<Complex<f64>> = values.iter().map(|v| Complex::new(-v.im, v.re)).collect();
    for reverse in [false, true] {
        let expected: Vec<Complex<f64>> = (0..len)
            .map(|j| g0[j] + w[if reverse { len - 1 - j } else { j }] * f[j])
            .collect();
        for kernel in &kernels {
            let mut g = g0.clone();
            kernel.pair(&mut g, &f, &w, reverse);
            for (j, (got, want)) in g.iter().zip(&expected).enumerate() {
                let same =
                    |a: f64, b: f64| a.to_bits() == b.to_bits() || (a.is_nan() && b.is_nan());
                assert!(
                    same(got.re, want.re) && same(got.im, want.im),
                    "{} value {j}, reverse {reverse}: {got} against {want}",
                    kernel.isa()
                );
            }
        }
    }
}

#[test]
#[should_panic(expected = "`w` must hold as many values as `g`")]
fn pairs_refuse_runs_of_different_lengths() {
    let kernel = DiagonalKernel::<f64>::detect();
    let mut g = [Complex::new(0.0, 0.0); 2];
    kernel.pair(
        &mut g,
        &[Complex::new(0.0, 0.0); 2],
        &[Complex::new(0.0, 0.0); 1],
        false,
    );
}

#[test]
#[should_panic(expected = "the leading dimension of `x`, 1, is below its rows' 2")]
fn products_refuse_a_short_leading_dimension() {
    let kernel = DiagonalKernel::<f64>::detect();
    kernel.product(1, 2, 2, &[1.0; 2], 2, &[1.0; 4], 1, &mut [0.0; 2], 2);
}
