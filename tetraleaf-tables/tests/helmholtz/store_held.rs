//! The store's held parts (Helmholtz CH8.4; `HelmholtzTables::parts_held`,
//! `DiagonalM2l::classes_held`, `Conversions::held`): what a store holds before and after builds,
//! that a later build takes exactly the held parts from it, that every input of a key decides
//! whether it is held, and that a query marks nothing used (the eviction is the same with and
//! without queries).
//!
//! Error measure: none; counts and keys only.

use tetraleaf_math::Complex;
use tetraleaf_tables::helmholtz::diagonal::{Conversions, DiagonalM2l, TransferBuild};
use tetraleaf_tables::helmholtz::store::TableStore;
use tetraleaf_tables::helmholtz::{HelmholtzTables, TableChoice};
use tetraleaf_tables::parts::Serial;

/// The levels' degrees of the RCR tests: the octant blocks of levels 2 and 3 share a degree, so
/// some parts share a key.
const DEGREES: [usize; 5] = [0, 0, 6, 6, 4];

/// k̂₀ of the RCR tests: real, complex and Yukawa's iκ̂₀.
const K_ROOTS: [(f64, f64); 3] = [(2.0, 0.0), (2.0, 0.5), (0.0, 3.0)];

fn k(k: (f64, f64)) -> Complex<f64> {
    Complex::new(k.0, k.1)
}

/// The RCR tables: none held in an empty store; after a share's build every part of the share
/// held, and a part outside it only where another part of the share has its key; a build of every
/// part then takes exactly the held ones from the store (built: the distinct keys of the others);
/// after it every part held.
#[test]
fn the_held_parts_are_those_a_build_takes() {
    for &root in &K_ROOTS {
        let root = k(root);
        let choice = TableChoice::new(usize::MAX);
        let n = HelmholtzTables::<f64>::part_lens(root, &DEGREES, &choice).len();
        assert!(n > 8, "{root}: {n} parts");
        let store = TableStore::<f64>::unbounded();
        let held = HelmholtzTables::parts_held(root, &DEGREES, &choice, &store);
        assert_eq!(held, vec![false; n], "{root}: an empty store");

        // Every third part.
        let share: Vec<usize> = (0..n).step_by(3).collect();
        let _ =
            HelmholtzTables::build_share(root, &DEGREES, &choice, &share, &Serial, Some(&store));
        let held = HelmholtzTables::parts_held(root, &DEGREES, &choice, &store);
        assert!(share.iter().all(|&i| held[i]), "{root}: the share held");
        let count = held.iter().filter(|&&h| h).count();
        assert!(count >= share.len() && count < n, "{root}: {count} of {n}");

        // A build of the held parts alone builds nothing.
        let mine: Vec<usize> = (0..n).filter(|&i| held[i]).collect();
        let (_, report) =
            HelmholtzTables::build_share(root, &DEGREES, &choice, &mine, &Serial, Some(&store));
        assert_eq!(report.built(), 0, "{root}: the held parts built");
        assert_eq!(report.reused(), mine.len(), "{root}: the held parts taken");

        // A build of every part takes each held part from the store.
        let (_, report) = HelmholtzTables::build_share(
            root,
            &DEGREES,
            &choice,
            &(0..n).collect::<Vec<_>>(),
            &Serial,
            Some(&store),
        );
        assert_eq!(report.built() + report.reused(), n, "{root}");
        assert!(
            report.built() > 0 && report.built() <= n - count,
            "{root}: built {} of the {} not held",
            report.built(),
            n - count
        );
        let held = HelmholtzTables::parts_held(root, &DEGREES, &choice, &store);
        assert_eq!(held, vec![true; n], "{root}: after every part");
    }
}

/// k̂ and the degrees are in the RCR parts' keys: none of k̂₀'s parts but the octant blocks (keyed
/// by degree and angle alone) is held at 3k̂₀, and none at other degrees but the blocks of a
/// degree both have.
#[test]
fn the_rcr_keys_decide_what_is_held() {
    let root = k((2.0, 0.5));
    let choice = TableChoice::new(usize::MAX);
    let store = TableStore::<f64>::unbounded();
    let _ = HelmholtzTables::build(root, &DEGREES, &choice, &Serial, Some(&store));
    let n = HelmholtzTables::<f64>::part_lens(root, &DEGREES, &choice).len();
    let other = HelmholtzTables::parts_held(root * 3.0, &DEGREES, &choice, &store);
    let held = other.iter().filter(|&&h| h).count();
    assert!(held > 0 && held < n, "3k̂₀: {held} of {n} held (the blocks)");
    let degrees = [0, 0, 7, 5, 3];
    let other = HelmholtzTables::parts_held(root, &degrees, &choice, &store);
    assert!(
        other.iter().filter(|&&h| h).count() < held,
        "other degrees: {other:?}"
    );
}

/// The diagonal form's classes and conversions: held exactly as built, each key's every input
/// deciding (k̂, p, the class, the build; p and the scale).
#[test]
fn the_held_classes_and_conversions() {
    let (p, k_hat) = (8, Complex::new(6.0, 0.0));
    let store = TableStore::<f64>::unbounded();
    let classes = [0, 3, 5];
    let none = DiagonalM2l::classes_held(p, k_hat, &classes, TransferBuild::Direct, &store);
    assert_eq!(none, vec![false; 3]);
    let _ = DiagonalM2l::build(
        p,
        k_hat,
        &[0, 5],
        TransferBuild::Direct,
        &Serial,
        Some(&store),
    );
    let held = |p, k_hat, build| DiagonalM2l::classes_held(p, k_hat, &classes, build, &store);
    assert_eq!(
        held(p, k_hat, TransferBuild::Direct),
        vec![true, false, true]
    );
    assert_eq!(
        held(p, k_hat, TransferBuild::Interpolated),
        vec![false; 3],
        "the build in the key"
    );
    assert_eq!(
        held(p, k_hat * 2.0, TransferBuild::Direct),
        vec![false; 3],
        "k̂ in the key"
    );
    assert_eq!(
        held(p + 1, k_hat, TransferBuild::Direct),
        vec![false; 3],
        "p in the key"
    );
    // A build after the query takes the held classes and builds the other.
    let m2l = DiagonalM2l::build(
        p,
        k_hat,
        &classes,
        TransferBuild::Direct,
        &Serial,
        Some(&store),
    );
    assert_eq!(
        (m2l.build_report().built, m2l.build_report().reused),
        (1, 2)
    );

    assert!(!Conversions::<f64>::held(p, 0.5, &store));
    let _ = Conversions::build(p, 0.5, Some(&store));
    assert!(Conversions::held(p, 0.5, &store));
    assert!(!Conversions::held(p, 0.25, &store), "the scale in the key");
    assert!(!Conversions::held(p + 1, 0.5, &store), "p in the key");
}

/// A query marks nothing used: two capped stores given the same builds, one queried between them,
/// keep the same parts after an evicting build (least recently used by build).
#[test]
fn a_query_leaves_the_eviction() {
    let choice = TableChoice::new(usize::MAX);
    let roots = [k((2.0, 0.0)), k((3.0, 0.0)), k((5.0, 0.0))];
    // A cap of one and a half builds' parts (the octant blocks, keyed by degree alone, are shared):
    // the second build keeps the first's, the third evicts some of them.
    let probe = TableStore::<f64>::unbounded();
    let _ = HelmholtzTables::build(roots[0], &DEGREES, &choice, &Serial, Some(&probe));
    let cap = probe.bytes() * 3 / 2;
    let stores = [TableStore::<f64>::new(cap), TableStore::<f64>::new(cap)];
    for (s, store) in stores.iter().enumerate() {
        let _ = HelmholtzTables::build(roots[0], &DEGREES, &choice, &Serial, Some(store));
        let _ = HelmholtzTables::build(roots[1], &DEGREES, &choice, &Serial, Some(store));
        if s == 1 {
            // Under `get` this would make roots[0]'s parts the most recently used.
            let held = HelmholtzTables::parts_held(roots[0], &DEGREES, &choice, store);
            assert!(
                held.iter().all(|&h| h),
                "the cap kept the first build's parts: {held:?}"
            );
        }
        let _ = HelmholtzTables::build(roots[2], &DEGREES, &choice, &Serial, Some(store));
    }
    for root in roots {
        assert_eq!(
            HelmholtzTables::parts_held(root, &DEGREES, &choice, &stores[0]),
            HelmholtzTables::parts_held(root, &DEGREES, &choice, &stores[1]),
            "{root}"
        );
    }
    assert_eq!(stores[0].bytes(), stores[1].bytes());
    assert!(
        HelmholtzTables::parts_held(roots[0], &DEGREES, &choice, &stores[0])
            .iter()
            .any(|&h| !h),
        "the cap evicted the first build's parts"
    );
}
