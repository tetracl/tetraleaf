//! The diagonal form's tables from values a caller holds (Helmholtz CH8.0c1,
//! `tetraleaf_tables::helmholtz::shared`): `DiagonalM2l` and `Conversions` made by `from_shared` over a
//! test holder of copies of the built tables' values are the built tables bit for bit (every class's
//! samples, the conversions' values, the pair on every V offset, S → F and F → R), by both builds of
//! the transfer functions, for real and complex k, in f64 and f32; the report passed through; the bytes
//! on the rank the holder's; values of the wrong length refused. A share of a level's classes built alone
//! (Helmholtz CH8.0c2b) is the full build's, with and without a store.
//!
//! Error measure: none; every comparison is bit for bit (each value's bits through f64, exact for
//! f32 and f64).

use std::sync::Arc;

use tetraleaf_math::{Complex, RealScalar};
use tetraleaf_simd::SimdScalar;
use tetraleaf_tables::geometry::M2L_OFFSET_COUNT;
use tetraleaf_tables::helmholtz::diagonal::{
    ConversionScratch, Conversions, DiagonalM2l, TransferBuild,
};
use tetraleaf_tables::helmholtz::shared::{SharedValues, ValuesHolder};
use tetraleaf_tables::helmholtz::store::{LevelBuild, TableStore};
use tetraleaf_tables::parts::Serial;

/// Deterministic values in [−1, 1).
fn input(count: usize, seed: u64) -> Vec<f64> {
    let mut state = seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1;
    (0..count)
        .map(|_| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state >> 11) as f64 / (1u64 << 52) as f64 - 1.0
        })
        .collect()
}

/// A test holder: a copy of the values, and the bytes it reports on the rank.
struct Copied<T>(Vec<T>, usize);

impl<T: Send + Sync> ValuesHolder<T> for Copied<T> {
    fn values(&self) -> &[T] {
        &self.0
    }

    fn bytes_on_rank(&self) -> usize {
        self.1
    }
}

/// Values held by a [`Copied`] of `values`, reporting `bytes` on the rank.
fn held<T: Copy + Send + Sync + 'static>(values: &[T], bytes: usize) -> SharedValues<T> {
    SharedValues::held(Arc::new(Copied(values.to_vec(), bytes)))
}

fn same<T: RealScalar>(a: &[T], b: &[T]) -> bool {
    a.len() == b.len()
        && a.iter()
            .zip(b)
            .all(|(x, y)| x.to_f64().unwrap().to_bits() == y.to_f64().unwrap().to_bits())
}

fn same_complex<T: RealScalar>(a: &[Complex<T>], b: &[Complex<T>]) -> bool {
    let flat = |v: &[Complex<T>]| v.iter().flat_map(|c| [c.re, c.im]).collect::<Vec<T>>();
    same(&flat(a), &flat(b))
}

/// The transfer functions of `classes` from held copies of `built`'s classes, with a marked report.
fn transfer_from_held<T: RealScalar>(built: &DiagonalM2l<T>, classes: &[usize]) -> DiagonalM2l<T> {
    let values: Vec<SharedValues<Complex<T>>> = classes
        .iter()
        .map(|&c| held(built.class_samples(c).expect("a stored class"), 0))
        .collect();
    DiagonalM2l::from_shared(
        built.degree(),
        built.k_hat(),
        classes,
        values,
        LevelBuild {
            built: 5,
            ..LevelBuild::default()
        },
    )
}

/// `from_shared` against the build, at T, for both builds and two wavenumbers.
fn transfer_case<T: RealScalar>() {
    let classes = [0, 3, 7, 20, 33];
    for (k, p) in [(Complex::new(9.0, 0.0), 9), (Complex::new(6.0, 0.7), 7)] {
        for build in [TransferBuild::Direct, TransferBuild::Interpolated] {
            let built = DiagonalM2l::<T>::build(p, k, &classes, build, &Serial, None);
            let shared = transfer_from_held(&built, &classes);
            assert_eq!(shared.stored_classes(), built.stored_classes());
            assert_eq!(shared.samples(), built.samples());
            assert_eq!(shared.build_report().built, 5, "the report passed through");
            assert_eq!(shared.bytes(), built.bytes());
            assert_eq!(shared.bytes_on_rank(), M2L_OFFSET_COUNT * size_of_map());
            assert_eq!(built.bytes_on_rank(), built.bytes());
            for c in 0..tetraleaf_tables::helmholtz::diagonal::CLASS_COUNT {
                match (built.class_samples(c), shared.class_samples(c)) {
                    (Some(a), Some(b)) => {
                        assert_eq!(a.len(), DiagonalM2l::<T>::class_len_for(p));
                        assert!(same_complex(a, b), "class {c} at {k:?}, {build:?}");
                    }
                    (None, None) => {}
                    _ => panic!("class {c} stored in one table only"),
                }
            }
            // The pair on every offset the classes hold, into an accumulator of the same start.
            let n = built.samples();
            let signature: Vec<Complex<T>> = input(2 * n, 41)
                .chunks(2)
                .map(|v| Complex::new(T::from_f64(v[0]), T::from_f64(v[1])))
                .collect();
            for d in (0..M2L_OFFSET_COUNT).filter(|&d| built.has_offset(d)) {
                let start: Vec<Complex<T>> = input(2 * n, 43 + d as u64)
                    .chunks(2)
                    .map(|v| Complex::new(T::from_f64(v[0]), T::from_f64(v[1])))
                    .collect();
                let (mut a, mut b) = (start.clone(), start);
                built.pair(d, &signature, &mut a);
                shared.pair(d, &signature, &mut b);
                assert!(same_complex(&a, &b), "the pair on offset {d}");
            }
        }
    }
}

/// A class built alone or with any subset of the classes is the full build's class bit for bit
/// (Helmholtz CH8.0c2b: the node's ranks each build a share of a level's classes), by both builds,
/// with and without a store (the share's store holding only the share's classes).
fn subset_case<T: RealScalar>() {
    let classes = [0, 3, 7, 20, 33];
    let shares: [&[usize]; 4] = [&[7], &[0, 33], &[3, 7, 20], &[33]];
    for (k, p) in [(Complex::new(9.0, 0.0), 9), (Complex::new(6.0, 0.7), 7)] {
        for build in [TransferBuild::Direct, TransferBuild::Interpolated] {
            let full = DiagonalM2l::<T>::build(p, k, &classes, build, &Serial, None);
            for share in shares {
                let alone = DiagonalM2l::<T>::build(p, k, share, build, &Serial, None);
                let store = TableStore::<T>::unbounded();
                let stored = DiagonalM2l::<T>::build(p, k, share, build, &Serial, Some(&store));
                let again = DiagonalM2l::<T>::build(p, k, share, build, &Serial, Some(&store));
                assert_eq!(alone.stored_classes(), share);
                assert_eq!(alone.build_report().built, share.len());
                assert_eq!(again.build_report().reused, share.len(), "the share reused");
                for &c in share {
                    let reference = full.class_samples(c).expect("a stored class");
                    for table in [&alone, &stored, &again] {
                        let values = table.class_samples(c).expect("the share's class");
                        assert!(
                            same_complex(reference, values),
                            "class {c} of the share {share:?} at {k:?}, {build:?}"
                        );
                    }
                }
            }
        }
    }
}

#[test]
fn a_share_of_the_classes_is_the_full_builds() {
    subset_case::<f64>();
    subset_case::<f32>();
}

/// The bytes of one offset's map, which every rank holds.
fn size_of_map() -> usize {
    size_of::<tetraleaf_tables::helmholtz::diagonal::OffsetMap>()
}

#[test]
fn transfer_functions_from_held_values_are_the_built_ones() {
    transfer_case::<f64>();
    transfer_case::<f32>();
}

/// `from_shared` against `new`, at T: the values, S → F and F → R of a batch.
fn conversions_case<T: SimdScalar>() {
    for (p, scale) in [(9, 1.0), (14, 1.0), (6, 0.37)] {
        let built = Conversions::<T>::new(p, scale);
        let (legendre, phi) = Conversions::<T>::values_len_for(p);
        assert_eq!(built.legendre_values().len(), legendre);
        assert_eq!(built.phi_values().len(), phi);
        let shared = Conversions::from_shared(
            p,
            held(built.legendre_values(), 0),
            held(built.phi_values(), 0),
        );
        assert!(same(built.legendre_values(), shared.legendre_values()));
        assert!(same(built.phi_values(), shared.phi_values()));
        assert_eq!(shared.bytes(), built.bytes());
        assert_eq!(built.bytes_on_rank(), built.bytes());
        assert!(
            shared.bytes_on_rank() < built.bytes(),
            "the values not counted"
        );
        assert_eq!(
            (shared.degree(), shared.azimuths(), shared.samples()),
            (built.degree(), built.azimuths(), built.samples())
        );
        let boxes = 3;
        let multipoles: Vec<T> = input(boxes * built.expansion_len(), 7)
            .iter()
            .map(|&v| T::from_f64(v))
            .collect();
        let zero = Complex::new(T::zero(), T::zero());
        let mut a = vec![zero; boxes * built.samples()];
        let mut b = a.clone();
        built.s2f(&multipoles, &mut a, &mut ConversionScratch::new(&built));
        shared.s2f(&multipoles, &mut b, &mut ConversionScratch::new(&shared));
        assert!(same_complex(&a, &b), "S → F at p = {p}");
        let start: Vec<T> = input(multipoles.len(), 9)
            .iter()
            .map(|&v| T::from_f64(v))
            .collect();
        let (mut la, mut lb) = (start.clone(), start);
        built.f2r(&a, &mut la, &mut ConversionScratch::new(&built));
        shared.f2r(&a, &mut lb, &mut ConversionScratch::new(&shared));
        assert!(same(&la, &lb), "F → R at p = {p}");
    }
}

#[test]
fn conversions_from_held_values_are_the_built_ones() {
    conversions_case::<f64>();
    conversions_case::<f32>();
}

#[test]
#[should_panic(expected = "values")]
fn transfer_functions_of_the_wrong_length_are_refused() {
    let built = DiagonalM2l::<f64>::build(
        5,
        Complex::new(9.0, 0.0),
        &[1],
        TransferBuild::Direct,
        &Serial,
        None,
    );
    let samples = built.class_samples(1).unwrap();
    DiagonalM2l::from_shared(
        5,
        built.k_hat(),
        &[1],
        vec![held(&samples[1..], 0)],
        LevelBuild::default(),
    );
}

#[test]
#[should_panic(expected = "values")]
fn conversions_of_the_wrong_length_are_refused() {
    let built = Conversions::<f64>::new(5, 1.0);
    Conversions::from_shared(
        5,
        held(built.legendre_values(), 0),
        held(&built.phi_values()[1..], 0),
    );
}
