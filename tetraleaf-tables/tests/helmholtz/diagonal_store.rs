//! The diagonal form's tables in the store (Helmholtz CH2.2b2; `tetraleaf_tables::helmholtz::store`,
//! "Keys"; docs/helmholtz/tasks/CH2.2b2.md): `DiagonalM2l::build` and `Conversions::build` with a
//! store against the builds without one, cold and warm, and the keys, the reports and the cap.
//!
//! Error measure: bit for bit (`to_bits`), every class's samples, every offset's samples and the
//! conversions' applications.

use std::sync::Arc;

use tetraleaf_math::{Complex, RealScalar};
use tetraleaf_simd::SimdScalar;
use tetraleaf_tables::geometry::M2L_OFFSET_COUNT;
use tetraleaf_tables::helmholtz::diagonal::{
    CLASS_COUNT, ConversionScratch, Conversions, DiagonalM2l, TransferBuild,
};
use tetraleaf_tables::helmholtz::store::TableStore;
use tetraleaf_tables::helmholtz::{DEFAULT_BLOCK_BUDGET, HelmholtzTables, TableChoice};
use tetraleaf_tables::parts::Serial;

use super::parts::Threads;

type C = Complex<f64>;

const BUILDS: [TransferBuild; 2] = [TransferBuild::Direct, TransferBuild::Interpolated];

/// Every class's samples and every offset's samples, as bits.
pub(super) fn bits<T: RealScalar>(m2l: &DiagonalM2l<T>) -> Vec<u64> {
    let mut out = Vec::new();
    let mut push = |values: &[Complex<T>]| {
        out.extend(
            values
                .iter()
                .flat_map(|v| [v.re.to_f64().to_bits(), v.im.to_f64().to_bits()]),
        );
    };
    for c in 0..CLASS_COUNT {
        if let Some(samples) = m2l.class_samples(c) {
            push(samples);
        }
    }
    let mut w = vec![Complex::new(T::zero(), T::zero()); m2l.samples()];
    for d in 0..M2L_OFFSET_COUNT {
        if m2l.has_offset(d) {
            m2l.offset_samples(d, &mut w);
            push(&w);
        }
    }
    out
}

/// The bytes of `classes` classes' samples at degree p, the maps left out.
fn sample_bytes<T: RealScalar>(p: usize, classes: usize) -> usize {
    DiagonalM2l::<T>::bytes_for(p, classes) - DiagonalM2l::<T>::bytes_for(p, 0)
}

fn check_cold_and_warm<T: RealScalar>(p: usize, k: C, classes: &[usize], build: TransferBuild) {
    let what = format!(
        "p = {p}, k̂ = {k}, {build:?}, {}",
        std::any::type_name::<T>()
    );
    let plain = DiagonalM2l::<T>::build(p, k, classes, build, &Serial, None);
    let expected = bits(&plain);
    assert_eq!(plain.build_report().built, classes.len(), "{what}");
    assert_eq!(plain.build_report().reused, 0, "{what}");
    assert_eq!(plain.build_report().bytes, plain.bytes(), "{what}");
    let store = TableStore::<T>::unbounded();
    let cold = DiagonalM2l::<T>::build(p, k, classes, build, &Threads, Some(&store));
    let warm = DiagonalM2l::<T>::build(p, k, classes, build, &Serial, Some(&store));
    for (m2l, name) in [(&cold, "cold"), (&warm, "warm")] {
        assert_eq!(m2l.stored_classes(), classes, "{what}: {name}");
        assert_eq!(m2l.degree(), p);
        assert_eq!(m2l.k_hat(), k);
        assert_eq!(m2l.bytes(), plain.bytes(), "{what}: {name}");
        assert!(bits(m2l) == expected, "{what}: {name}, the samples");
        for d in 0..M2L_OFFSET_COUNT {
            assert_eq!(m2l.offset_map(d), plain.offset_map(d));
        }
    }
    let (cold, warm) = (cold.build_report(), warm.build_report());
    assert_eq!((cold.built, cold.reused), (classes.len(), 0), "{what}");
    assert!(cold.seconds > std::time::Duration::ZERO, "{what}");
    assert_eq!((warm.built, warm.reused), (0, classes.len()), "{what}");
    assert_eq!(warm.seconds, std::time::Duration::ZERO, "{what}");
    assert_eq!(store.entries(), classes.len(), "{what}");
    assert_eq!(store.bytes(), sample_bytes::<T>(p, classes.len()), "{what}");
}

/// Cold and warm, every class's and every offset's samples the storeless build's bit for bit, both
/// builds, real and damped k̂, f64 and f32, serially and on the reversed three-thread map; the
/// reports and the store's bytes.
#[test]
fn a_diagonal_build_in_a_store_is_the_build_without_one() {
    let some: Vec<usize> = (12..CLASS_COUNT).collect();
    let all: Vec<usize> = (0..CLASS_COUNT).collect();
    for build in BUILDS {
        check_cold_and_warm::<f64>(6, C::new(20.0, 0.0), &all, build);
        check_cold_and_warm::<f64>(8, C::new(12.0, 1.5), &some, build);
        check_cold_and_warm::<f32>(6, C::new(20.0, 0.0), &some, build);
    }
}

/// The samples are shared by `Arc` with the store: a warm build holds the cold build's.
#[test]
fn a_warm_build_shares_the_cold_builds_samples() {
    let store = TableStore::<f64>::unbounded();
    let classes = [3, 17, 33];
    let k = C::new(15.0, 0.0);
    let cold =
        DiagonalM2l::<f64>::build(6, k, &classes, TransferBuild::Direct, &Serial, Some(&store));
    let warm =
        DiagonalM2l::<f64>::build(6, k, &classes, TransferBuild::Direct, &Serial, Some(&store));
    for c in classes {
        let (a, b) = (
            cold.class_samples(c).unwrap(),
            warm.class_samples(c).unwrap(),
        );
        assert!(std::ptr::eq(a.as_ptr(), b.as_ptr()), "class {c}");
    }
}

/// A build with more classes takes those the store holds and builds the others alone.
#[test]
fn a_superset_builds_only_the_new_classes() {
    for build in BUILDS {
        let store = TableStore::<f64>::unbounded();
        let k = C::new(18.0, 0.5);
        let first: Vec<usize> = (10..20).collect();
        let second: Vec<usize> = (5..25).collect();
        DiagonalM2l::<f64>::build(6, k, &first, build, &Serial, Some(&store));
        let m2l = DiagonalM2l::<f64>::build(6, k, &second, build, &Threads, Some(&store));
        let report = m2l.build_report();
        assert_eq!((report.built, report.reused), (10, 10), "{build:?}");
        let plain = DiagonalM2l::<f64>::build(6, k, &second, build, &Serial, None);
        assert!(bits(&m2l) == bits(&plain), "{build:?}");
        // A subset takes every class.
        let third: Vec<usize> = (7..12).collect();
        let m2l = DiagonalM2l::<f64>::build(6, k, &third, build, &Serial, Some(&store));
        assert_eq!(
            (m2l.build_report().built, m2l.build_report().reused),
            (0, 5)
        );
        assert_eq!(store.entries(), 20, "{build:?}");
    }
}

/// Every input of a class's samples is in its key: another k̂ (by one bit), another degree and
/// the other build each build their own classes, and each is the storeless build's.
#[test]
fn every_input_is_in_the_key() {
    let store = TableStore::<f64>::unbounded();
    let classes: Vec<usize> = (20..CLASS_COUNT).collect();
    let n = classes.len();
    let k = C::new(16.0, 0.0);
    let next = C::new(f64::from_bits(16.0f64.to_bits() + 1), 0.0);
    DiagonalM2l::<f64>::build(6, k, &classes, TransferBuild::Direct, &Serial, Some(&store));
    for (p, k, build) in [
        (6, next, TransferBuild::Direct),
        (6, C::new(16.0, 1e-3), TransferBuild::Direct),
        (7, k, TransferBuild::Direct),
        (6, k, TransferBuild::Interpolated),
    ] {
        let what = format!("p = {p}, k̂ = {k:?}, {build:?}");
        let m2l = DiagonalM2l::<f64>::build(p, k, &classes, build, &Serial, Some(&store));
        assert_eq!(m2l.build_report().built, n, "{what}");
        let plain = DiagonalM2l::<f64>::build(p, k, &classes, build, &Serial, None);
        assert!(bits(&m2l) == bits(&plain), "{what}");
    }
    assert_eq!(store.entries(), 5 * n);
}

/// The conversions' applications: S → F of a batch, then F → R of those signatures, as bits.
fn applications<T: SimdScalar>(conversions: &Conversions<T>) -> Vec<u64> {
    let len = conversions.expansion_len();
    let boxes = 3;
    let multipoles: Vec<T> = (0..boxes * len)
        .map(|i| T::from_f64(((i * 7919) % 101) as f64 / 101.0 - 0.5))
        .collect();
    let mut scratch = ConversionScratch::new(conversions);
    let zero = Complex::new(T::zero(), T::zero());
    let mut signatures = vec![zero; boxes * conversions.samples()];
    conversions.s2f(&multipoles, &mut signatures, &mut scratch);
    let mut locals = vec![T::from_f64(0.25); boxes * len];
    conversions.f2r(&signatures, &mut locals, &mut scratch);
    signatures
        .iter()
        .flat_map(|s| [s.re.to_f64().to_bits(), s.im.to_f64().to_bits()])
        .chain(locals.iter().map(|&x| RealScalar::to_f64(x).to_bits()))
        .collect()
}

fn check_conversions<T: SimdScalar>() {
    let store = TableStore::<T>::unbounded();
    let cases = [(6, 1.0), (6, 0.375), (9, 1.0)];
    for (p, scale) in cases {
        let what = format!("p = {p}, s = {scale}, {}", std::any::type_name::<T>());
        let expected = applications(&Conversions::<T>::new(p, scale));
        let (cold, report) = Conversions::<T>::build(p, scale, Some(&store));
        assert_eq!((report.built, report.reused), (1, 0), "{what}");
        assert_eq!(report.bytes, cold.bytes(), "{what}");
        let (warm, report) = Conversions::<T>::build(p, scale, Some(&store));
        assert_eq!((report.built, report.reused), (0, 1), "{what}");
        assert_eq!(report.seconds, std::time::Duration::ZERO, "{what}");
        assert!(Arc::ptr_eq(&cold, &warm), "{what}");
        assert!(applications(&*cold) == expected, "{what}: cold");
        assert!(applications(&*warm) == expected, "{what}: warm");
    }
    assert_eq!(store.entries(), cases.len());
    let held: usize = cases
        .iter()
        .map(|&(p, s)| Conversions::<T>::new(p, s).bytes())
        .sum();
    assert_eq!(store.bytes(), held);
}

/// `Conversions::build` with a store: cold and warm the applications of `Conversions::new`'s tables bit
/// for bit, the warm one the cold one's `Arc`; another scale or degree its own; f64 and f32.
#[test]
fn the_conversions_in_a_store() {
    check_conversions::<f64>();
    check_conversions::<f32>();
}

/// A cap of 0 keeps nothing, and the tables stay whole; the RCR tables' and the diagonal form's
/// parts share one store and its count of bytes.
#[test]
fn the_cap_and_the_rcr_parts_in_one_store() {
    let none = TableStore::<f64>::new(0);
    let classes: Vec<usize> = (0..CLASS_COUNT).collect();
    let k = C::new(20.0, 0.0);
    for _ in 0..2 {
        let m2l =
            DiagonalM2l::<f64>::build(6, k, &classes, TransferBuild::Direct, &Serial, Some(&none));
        assert_eq!(m2l.build_report().built, CLASS_COUNT);
        let plain = DiagonalM2l::<f64>::build(6, k, &classes, TransferBuild::Direct, &Serial, None);
        assert!(bits(&m2l) == bits(&plain));
        let (_, report) = Conversions::<f64>::build(6, 1.0, Some(&none));
        assert_eq!(report.built, 1);
        assert_eq!((none.entries(), none.bytes()), (0, 0));
    }

    let store = TableStore::<f64>::unbounded();
    let degrees = [0, 0, 6, 5];
    let choice = TableChoice::new(DEFAULT_BLOCK_BUDGET);
    let tables =
        HelmholtzTables::<f64>::build(C::new(80.0, 0.0), &degrees, &choice, &Serial, Some(&store));
    let (rcr_entries, rcr_bytes) = (store.entries(), store.bytes());
    assert_eq!(tables.build_report().store_bytes, Some(rcr_bytes));
    // Level 2's k̂ is the RCR tables' own.
    let k2 = tables.k_hat(2);
    let m2l = DiagonalM2l::<f64>::build(
        6,
        k2,
        &classes,
        TransferBuild::Direct,
        &Serial,
        Some(&store),
    );
    let (conversions, _) = Conversions::<f64>::build(6, 1.0, Some(&store));
    assert_eq!(store.entries(), rcr_entries + CLASS_COUNT + 1);
    assert_eq!(
        store.bytes(),
        rcr_bytes + sample_bytes::<f64>(6, CLASS_COUNT) + conversions.bytes()
    );
    assert_eq!(m2l.build_report().bytes, m2l.bytes());
    // A build of the RCR tables again takes its parts, the diagonal parts kept.
    let again =
        HelmholtzTables::<f64>::build(C::new(80.0, 0.0), &degrees, &choice, &Serial, Some(&store));
    assert_eq!(again.build_report().built(), 0);
    assert_eq!(store.entries(), rcr_entries + CLASS_COUNT + 1);
}
