//! The diagonal form on every ISA (Helmholtz CH4.2d): S → F, F → R and the pair step through
//! `tetraleaf_simd::DiagonalKernel` on every available ISA give `Isa::Scalar`'s bits, and the
//! pair by the kernel (`DiagonalM2l::pair_with`) gives the scalar `pair`'s bits for every V
//! offset, f64 and f32. The conversions' values against the reference are `diagonal.rs`'.

use tetraleaf_math::Complex;
use tetraleaf_simd::{DiagonalKernel, Isa, SimdScalar};
use tetraleaf_tables::geometry::M2L_OFFSET_COUNT;
use tetraleaf_tables::helmholtz::diagonal::{
    ConversionScratch, Conversions, DiagonalM2l, TransferBuild,
};
use tetraleaf_tables::parts::Serial;
use tetraleaf_test_support::SplitMix64;

/// Every class of the 34.
const ALL: [usize; 34] = {
    let mut all = [0; 34];
    let mut i = 0;
    while i < 34 {
        all[i] = i;
        i += 1;
    }
    all
};

fn bits<T: SimdScalar>(values: &[T]) -> Vec<u64> {
    values.iter().map(|&v| v.to_f64().to_bits()).collect()
}

fn complex_bits<T: SimdScalar>(values: &[Complex<T>]) -> Vec<u64> {
    values
        .iter()
        .flat_map(|v| [v.re.to_f64().to_bits(), v.im.to_f64().to_bits()])
        .collect()
}

fn available() -> Vec<Isa> {
    let isas: Vec<Isa> = Isa::available().collect();
    println!("ISAs run: {isas:?}");
    isas
}

fn conversions_on_every_isa<T: SimdScalar>() {
    let isas = available();
    let mut rng = SplitMix64::new(11);
    for p in [3, 8, 17] {
        let conversions = Conversions::<T>::new(p, 0.75);
        let (len, samples) = (conversions.expansion_len(), conversions.samples());
        for boxes in [1, 3, 9] {
            let multipoles: Vec<T> = (0..boxes * len)
                .map(|_| T::from_f64(rng.uniform() - 0.5))
                .collect();
            let signatures: Vec<Complex<T>> = (0..boxes * samples)
                .map(|_| Complex::new(T::from_f64(rng.uniform() - 0.5), T::from_f64(rng.uniform())))
                .collect();
            let run = |isa: Isa| {
                let mut scratch = ConversionScratch::new(&conversions).with_isa(isa).unwrap();
                assert_eq!(scratch.isa(), isa);
                let zero = Complex::new(T::zero(), T::zero());
                let mut f = vec![zero; boxes * samples];
                conversions.s2f(&multipoles, &mut f, &mut scratch);
                let mut locals = vec![T::zero(); boxes * len];
                conversions.f2r(&signatures, &mut locals, &mut scratch);
                (complex_bits(&f), bits(&locals))
            };
            let expected = run(Isa::Scalar);
            for &isa in &isas {
                assert_eq!(run(isa), expected, "{isa} p = {p}, {boxes} boxes");
            }
        }
    }
}

#[test]
fn conversions_on_every_isa_f64() {
    conversions_on_every_isa::<f64>();
}

#[test]
fn conversions_on_every_isa_f32() {
    conversions_on_every_isa::<f32>();
}

fn pairs_on_every_isa<T: SimdScalar>() {
    let isas = available();
    let mut rng = SplitMix64::new(12);
    for p in [3, 9] {
        let m2l = DiagonalM2l::<T>::build(
            p,
            Complex::new(3.0, 0.0),
            &ALL,
            TransferBuild::Direct,
            &Serial,
            None,
        );
        let samples = m2l.samples();
        let f: Vec<Complex<T>> = (0..samples)
            .map(|_| Complex::new(T::from_f64(rng.uniform() - 0.5), T::from_f64(rng.uniform())))
            .collect();
        let g0: Vec<Complex<T>> = (0..samples)
            .map(|_| Complex::new(T::from_f64(rng.uniform()), T::from_f64(rng.uniform() - 0.5)))
            .collect();
        for offset in 0..M2L_OFFSET_COUNT {
            let mut expected = g0.clone();
            m2l.pair(offset, &f, &mut expected);
            for &isa in &isas {
                let mut g = g0.clone();
                m2l.pair_with(&DiagonalKernel::new(isa).unwrap(), offset, &f, &mut g);
                assert_eq!(
                    complex_bits(&g),
                    complex_bits(&expected),
                    "{isa} p = {p}, offset {offset}"
                );
            }
        }
    }
}

#[test]
fn pairs_on_every_isa_f64() {
    pairs_on_every_isa::<f64>();
}

#[test]
fn pairs_on_every_isa_f32() {
    pairs_on_every_isa::<f32>();
}
