//! The matrix M2L families from values a caller holds (Helmholtz CH8.0b,
//! `tetraleaf_tables::helmholtz::shared`): Dense, Batched and Classes made by `from_shared` over a
//! test holder of copies of the built tables' values are the built tables bit for bit, every matrix
//! and every application, for real and complex k and Yukawa, in f64 and f32; the reports passed
//! through; the bytes on the rank the holder's; a holder of the wrong length refused.
//!
//! Error measure: none; every comparison is bit for bit (each value's bits through f64, exact for
//! f32 and f64).

use std::sync::Arc;
use tetraleaf_tables::parts::Serial;

use tetraleaf_math::{Complex, Layout, RealScalar};
use tetraleaf_tables::geometry::M2L_OFFSET_COUNT;
use tetraleaf_tables::helmholtz::batched::BatchedM2l;
use tetraleaf_tables::helmholtz::classes::ClassM2l;
use tetraleaf_tables::helmholtz::dense::DenseM2l;
use tetraleaf_tables::helmholtz::shared::{SharedValues, ValuesHolder};
use tetraleaf_tables::helmholtz::store::TableBuild;

use super::input;

const DEGREES: [usize; 5] = [0, 0, 5, 4, 3];
const LEVELS: [bool; 5] = [false, false, true, false, true];

/// k̂₀ of the tests: real, complex and Yukawa's iκ̂₀.
const K_ROOTS: [(f64, f64); 3] = [(2.0, 0.0), (2.0, 0.5), (0.0, 3.0)];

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

fn cast<T: RealScalar>(values: &[f64]) -> Vec<T> {
    values.iter().map(|&v| T::from_f64(v)).collect()
}

/// A report that no build makes, to see it passed through.
fn marked(levels: usize) -> TableBuild {
    let mut report = TableBuild {
        levels: vec![Default::default(); levels],
        store_bytes: Some(17),
    };
    report.levels[2].built = 3;
    report
}

#[test]
fn values_owned_and_held_read_the_same() {
    let values: Vec<f64> = (0..10).map(|i| i as f64 * 0.5 - 1.0).collect();
    let owned = SharedValues::owned(Arc::new(values.clone()));
    let copied = held(&values, 0);
    assert!(same(&owned, &copied));
    assert!(!owned.is_held() && copied.is_held());
    assert_eq!(owned.bytes_on_rank(), 80);
    assert_eq!(copied.bytes_on_rank(), 0);
    assert_eq!(format!("{owned:?}"), format!("{values:?}"));
    assert_eq!(format!("{copied:?}"), format!("{values:?}"));
    assert!(same(&copied.clone(), &values));
}

/// Dense from held copies against the built tables, at T.
fn dense_at<T: RealScalar + Send + Sync + 'static>() {
    for (re, im) in K_ROOTS {
        let k = Complex::new(re, im);
        let built = DenseM2l::<T>::build(k, &DEGREES, &LEVELS, &Serial, None);
        let values: Vec<_> = (0..DEGREES.len())
            .map(|l| built.level_values(l).map(|v| held(v, 5)))
            .collect();
        let shared = DenseM2l::from_shared(k, &DEGREES, values, marked(DEGREES.len()));
        assert_eq!(shared.local_planes(), built.local_planes());
        assert_eq!(shared.bytes(), built.bytes());
        assert_eq!(shared.bytes_on_rank(), 10);
        assert_eq!(built.bytes_on_rank(), built.bytes());
        assert_eq!(shared.build_report().levels[2].built, 3);
        assert_eq!(shared.build_report().store_bytes, Some(17));
        let planes = if built.local_planes() == 1 { 1 } else { 2 };
        for (l, &p) in DEGREES.iter().enumerate() {
            assert_eq!(shared.is_dense(l), built.is_dense(l), "level {l}");
            if !built.is_dense(l) {
                continue;
            }
            let n = Layout::new(p).len();
            for d in 0..M2L_OFFSET_COUNT {
                assert!(
                    same(shared.matrix(l, d), built.matrix(l, d)),
                    "{k} l {l} d {d}"
                );
            }
            let multipole: Vec<T> = cast(&input(p, 2 * planes, l as u64));
            let rows = built.local_planes() * n;
            let mut a = vec![T::zero(); 2 * rows];
            let mut b = a.clone();
            for d in [0, 157, 315] {
                built.m2l(l, d, &multipole, planes, &mut a, 2);
                shared.m2l(l, d, &multipole, planes, &mut b, 2);
            }
            assert!(same(&a, &b), "{k} level {l}: the M2L");
        }
    }
}

#[test]
fn dense_from_shared_is_the_built_tables() {
    dense_at::<f64>();
    dense_at::<f32>();
}

/// Batched from held copies against the built tables, at T.
fn batched_at<T: RealScalar + Send + Sync + 'static>() {
    for (re, im) in K_ROOTS {
        let k = Complex::new(re, im);
        let built = BatchedM2l::<T>::build(k, &DEGREES, &LEVELS, &Serial, None);
        let values: Vec<_> = (0..DEGREES.len())
            .map(|l| built.level_values(l).map(|v| held(v, 0)))
            .collect();
        let shared = BatchedM2l::from_shared(k, &DEGREES, values, marked(DEGREES.len()));
        assert_eq!(shared.local_planes(), built.local_planes());
        assert_eq!(shared.bytes(), built.bytes());
        assert_eq!(shared.bytes_on_rank(), 0);
        assert_eq!(shared.build_report().store_bytes, Some(17));
        for l in 0..DEGREES.len() {
            assert_eq!(shared.is_batched(l), built.is_batched(l), "level {l}");
            if !built.is_batched(l) {
                continue;
            }
            for d in 0..M2L_OFFSET_COUNT {
                assert!(
                    same(shared.matrix(l, d), built.matrix(l, d)),
                    "{k} l {l} d {d}"
                );
                if built.local_planes() == 2 {
                    let (a, b) = (shared.planes(l, d), built.planes(l, d));
                    assert!(same(a.0, b.0) && same(a.1, b.1), "{k} l {l} d {d}: planes");
                }
            }
        }
    }
}

#[test]
fn batched_from_shared_is_the_built_tables() {
    batched_at::<f64>();
    batched_at::<f32>();
}

/// Classes from held copies against the built tables, at T.
fn classes_at<T: RealScalar + Send + Sync + 'static>() {
    for (re, im) in K_ROOTS {
        let k = Complex::new(re, im);
        let built = ClassM2l::<T>::build(k, &DEGREES, &LEVELS, &Serial, None);
        let values: Vec<_> = (0..DEGREES.len())
            .map(|l| built.level_values(l).map(|v| held(v, 0)))
            .collect();
        let shared = ClassM2l::from_shared(k, &DEGREES, values, marked(DEGREES.len()));
        assert_eq!(shared.local_planes(), built.local_planes());
        assert_eq!(shared.bytes(), built.bytes());
        assert_eq!(
            built.bytes_on_rank(),
            built.bytes(),
            "a built table owns every byte"
        );
        // The transforms stay on the rank: its bytes on the rank are the transforms' alone.
        let matrices: usize = (0..DEGREES.len())
            .filter_map(|l| built.level_values(l))
            .map(size_of_val)
            .sum();
        assert_eq!(shared.bytes_on_rank(), built.bytes() - matrices);
        assert_eq!(
            shared.transforms().map(|t| t.p()),
            built.transforms().map(|t| t.p())
        );
        let planes = if built.local_planes() == 1 { 1 } else { 2 };
        let mut s_built = built.scratch();
        let mut s_shared = shared.scratch();
        for (l, &p) in DEGREES.iter().enumerate() {
            assert_eq!(shared.is_class(l), built.is_class(l), "level {l}");
            if !built.is_class(l) {
                continue;
            }
            for class in 0..16 {
                assert!(same(shared.matrix(l, class), built.matrix(l, class)));
            }
            let n = Layout::new(p).len();
            let multipole: Vec<T> = cast(&input(p, planes, 3 + l as u64));
            let rows = built.local_planes() * n;
            let mut a = vec![T::zero(); rows];
            let mut b = a.clone();
            for d in 0..M2L_OFFSET_COUNT {
                built.m2l(l, d, &multipole, planes, &mut a, 1, &mut s_built);
                shared.m2l(l, d, &multipole, planes, &mut b, 1, &mut s_shared);
            }
            assert!(same(&a, &b), "{k} level {l}: the M2L over every offset");
        }
    }
}

#[test]
fn classes_from_shared_is_the_built_tables() {
    classes_at::<f64>();
    classes_at::<f32>();
}

#[test]
#[should_panic(expected = "the dense values of level 4 (degree 3)")]
fn values_of_the_wrong_length_are_refused() {
    let k = Complex::new(2.0, 0.0);
    let built = DenseM2l::<f64>::build(k, &DEGREES, &LEVELS, &Serial, None);
    let mut values: Vec<_> = (0..DEGREES.len())
        .map(|l| built.level_values(l).map(|v| held(v, 0)))
        .collect();
    values[4] = values[2].clone();
    DenseM2l::from_shared(k, &DEGREES, values, marked(DEGREES.len()));
}

#[test]
#[should_panic(expected = "no dense M2L on levels 0 and 1")]
fn values_on_level_1_are_refused() {
    let k = Complex::new(2.0, 0.0);
    let mut values: Vec<Option<SharedValues<f64>>> = vec![None; DEGREES.len()];
    values[1] = Some(held(&[0.0], 0));
    DenseM2l::from_shared(k, &DEGREES, values, marked(DEGREES.len()));
}
