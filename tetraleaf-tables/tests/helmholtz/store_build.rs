//! A store build over several build calls with the store (Helmholtz CH2.2c;
//! `tetraleaf_tables::helmholtz::store`,
//! "Memory and eviction"; docs/helmholtz/tasks/CH2.2c.md): inside `TableStore::begin_build` every
//! call takes one number of the least-recently-used order and puts its parts without evicting, and
//! the store evicts when the last open build ends. So a store capped below one operator's tables
//! keeps the octave's reuse (the loss of CH2.2b3b's report §5), and the tables are the storeless
//! ones bit for bit.
//!
//! Error measure: bit for bit (`to_bits`), the RCR tables' applications and the diagonal form's
//! samples.

use tetraleaf_math::Complex;
use tetraleaf_tables::helmholtz::diagonal::{CLASS_COUNT, Conversions, DiagonalM2l, TransferBuild};
use tetraleaf_tables::helmholtz::store::TableStore;
use tetraleaf_tables::helmholtz::{DEFAULT_BLOCK_BUDGET, HelmholtzTables, TableChoice};
use tetraleaf_tables::parts::Serial;

use super::diagonal_store::bits;
use super::store::applications;

type C = Complex<f64>;

/// k̂₀ and the degrees per level; k̂₀ doubled with the degrees one level down.
const K: (f64, f64) = (40.0, 0.0);
const COARSE: [usize; 4] = [0, 0, 8, 6];
const FINE: [usize; 5] = [0, 0, 10, 8, 6];

/// One operator's builds in `store`, in `select_tables`' order for the diagonal form and RCR
/// (`tetraleaf-exec`): per level from 2, coarse first, every class's transfer functions and the
/// conversions, each its own build call; then the RCR tables, one call over every level.
struct Operator {
    /// Per level from 2: the diagonal tables (classes and conversions).
    diagonal: Vec<DiagonalM2l<f64>>,
    /// Per level from 2: the parts (built, reused) of its classes and conversions.
    diagonal_parts: Vec<(usize, usize)>,
    rcr: HelmholtzTables<f64>,
}

impl Operator {
    fn build(k_root: C, degrees: &[usize], store: &TableStore<f64>) -> Self {
        let classes: Vec<usize> = (0..CLASS_COUNT).collect();
        let mut diagonal = Vec::new();
        let mut diagonal_parts = Vec::new();
        for (l, &p) in degrees.iter().enumerate().skip(2) {
            let k_hat = k_root / f64::from(1u32 << l);
            let m2l = DiagonalM2l::build(
                p,
                k_hat,
                &classes,
                TransferBuild::Direct,
                &Serial,
                Some(store),
            );
            let (_, conversions) = Conversions::<f64>::build(p, 1.0, Some(store));
            let report = m2l.build_report();
            diagonal_parts.push((
                report.built + conversions.built,
                report.reused + conversions.reused,
            ));
            diagonal.push(m2l);
        }
        let rcr = HelmholtzTables::build(
            k_root,
            degrees,
            &TableChoice::new(DEFAULT_BLOCK_BUDGET),
            &Serial,
            Some(store),
        );
        Self {
            diagonal,
            diagonal_parts,
            rcr,
        }
    }

    /// The RCR parts (built, reused) per level.
    fn rcr_parts(&self) -> Vec<(usize, usize)> {
        let report = self.rcr.build_report();
        report.levels.iter().map(|l| (l.built, l.reused)).collect()
    }

    /// Every part built and reused, over the families.
    fn built(&self) -> usize {
        self.diagonal_parts.iter().map(|p| p.0).sum::<usize>() + self.rcr.build_report().built()
    }

    /// Its tables as bits: the RCR applications, then every diagonal level's samples.
    fn bits(&self) -> Vec<u64> {
        let mut out = applications(&self.rcr);
        for m2l in &self.diagonal {
            out.extend(bits(m2l));
        }
        out
    }
}

/// The storeless operator's tables as bits.
fn plain_bits(k_root: C, degrees: &[usize]) -> Vec<u64> {
    let classes: Vec<usize> = (0..CLASS_COUNT).collect();
    let mut out = applications(&HelmholtzTables::<f64>::build(
        k_root,
        degrees,
        &TableChoice::new(DEFAULT_BLOCK_BUDGET),
        &Serial,
        None,
    ));
    for (l, &p) in degrees.iter().enumerate().skip(2) {
        let k_hat = k_root / f64::from(1u32 << l);
        out.extend(bits(&DiagonalM2l::<f64>::build(
            p,
            k_hat,
            &classes,
            TransferBuild::Direct,
            &Serial,
            None,
        )));
    }
    out
}

/// The octave in a store capped at the bytes of the operator at k̂₀ (it fits) but below the
/// operator at 2k̂₀: each build call its own build loses the finer levels' parts to the new coarse
/// level's insert (CH2.2b3b's report §5); one store build over the operator keeps every reuse of
/// the unbounded store, and the store fits its cap once the build ends.
#[test]
fn a_store_build_spans_several_builds() {
    let k_root = C::new(K.0, K.1);
    let k_double = 2.0 * k_root;
    let full = TableStore::<f64>::unbounded();
    Operator::build(k_root, &COARSE, &full);
    let cap = full.bytes();
    let reference = Operator::build(k_double, &FINE, &full);
    assert!(full.bytes() > cap);
    // The finer levels at 2k̂₀ are the levels at k̂₀: nothing built there.
    for (i, parts) in reference.diagonal_parts.iter().enumerate().skip(1) {
        assert_eq!(parts.0, 0, "level {}: {parts:?}", i + 2);
    }

    // Each build call a build of its own: level 2's insert evicts level 3's parts before they
    // are read (level 3 at 2k̂₀ is level 2 at k̂₀, the oldest parts).
    let store = TableStore::<f64>::new(cap);
    Operator::build(k_root, &COARSE, &store);
    assert_eq!(store.bytes(), cap);
    let lost = Operator::build(k_double, &FINE, &store);
    assert!(lost.diagonal_parts[1].0 > 0, "{:?}", lost.diagonal_parts);
    assert!(store.bytes() <= cap);

    // One store build over the operator.
    let store = TableStore::<f64>::new(cap);
    Operator::build(k_root, &COARSE, &store);
    let kept = {
        let _build = store.begin_build();
        let kept = Operator::build(k_double, &FINE, &store);
        assert!(store.bytes() > cap, "no eviction inside the build");
        kept
    };
    assert!(store.bytes() <= cap, "{} > {cap}", store.bytes());
    assert_eq!(kept.diagonal_parts, reference.diagonal_parts);
    assert_eq!(kept.rcr_parts(), reference.rcr_parts());
    assert!(
        kept.bits() == plain_bits(k_double, &FINE),
        "the tables' bits"
    );
}

/// Eviction waits for the outermost store build; within one build every call shares the parts the
/// earlier calls put, even under a cap of 0; after it the store keeps the most recent parts (ties
/// in key order), the same on every run, and the next build finds them.
#[test]
fn eviction_at_the_end_of_a_store_build() {
    // A cap of 0, nested builds.
    let none = TableStore::<f64>::new(0);
    {
        let _outer = none.begin_build();
        {
            let _inner = none.begin_build();
            let (_, report) = Conversions::<f64>::build(6, 1.0, Some(&none));
            assert_eq!((report.built, report.reused), (1, 0));
        }
        assert_eq!(none.entries(), 1, "kept while the outer build is open");
        let (_, report) = Conversions::<f64>::build(6, 1.0, Some(&none));
        assert_eq!((report.built, report.reused), (0, 1));
    }
    assert_eq!((none.entries(), none.bytes()), (0, 0));
    // Without a store build each call is its own: nothing shared under a cap of 0.
    for _ in 0..2 {
        let (_, report) = Conversions::<f64>::build(6, 1.0, Some(&none));
        assert_eq!(report.built, 1);
    }

    // A store holding A (k̂₀) and then, in one store build, B (2k̂₀) under B's bytes alone:
    // the parts B used are kept (those it shares with A included), A's others evicted, the same on
    // every run; a cap of half B's keeps the same parts on every run, and the next B builds only
    // what the store dropped.
    let k_root = C::new(K.0, K.1);
    let k_double = 2.0 * k_root;
    let alone = TableStore::<f64>::unbounded();
    let cold = Operator::build(k_double, &FINE, &alone);
    assert_eq!(cold.built(), alone.entries());
    for cap in [alone.bytes(), alone.bytes() / 2] {
        let mut runs = Vec::new();
        for _ in 0..2 {
            let store = TableStore::<f64>::new(cap);
            Operator::build(k_root, &COARSE, &store);
            {
                let _build = store.begin_build();
                Operator::build(k_double, &FINE, &store);
            }
            assert!(store.bytes() <= cap);
            if cap == alone.bytes() {
                assert_eq!(
                    (store.bytes(), store.entries()),
                    (alone.bytes(), alone.entries())
                );
            }
            let entries = store.entries();
            runs.push((store.bytes(), entries));
            let warm = {
                let _build = store.begin_build();
                Operator::build(k_double, &FINE, &store)
            };
            assert_eq!(warm.built(), cold.built() - entries, "cap {cap}");
            assert!(warm.bits() == plain_bits(k_double, &FINE));
        }
        assert_eq!(runs[0], runs[1], "cap {cap}");
    }
}

/// `ClassM2l::build` with a store puts its matrices and then looks its transforms up: one store
/// build over
/// both (Helmholtz CH2.2c), so the matrices' insert never evicts the transforms before their lookup
/// (each call was one LRU number already since CH2.2b3a, but the matrices' insert evicted).
#[test]
fn the_class_matrices_never_evict_their_transforms() {
    use tetraleaf_tables::helmholtz::classes::ClassM2l;
    let degrees = [0, 0, 5, 4, 3];
    // A store holding level 2's class matrices at k̂₀ = 6 and the transforms of degree 5, capped at
    // its bytes; then Classes at k̂₀ = 9 on levels 2–4 (largest degree 5 again): three new levels of
    // matrices, more than the cap holds besides the transforms.
    let first = [false, false, true, false, false];
    let every = [false, false, true, true, true];
    let full = TableStore::<f64>::unbounded();
    ClassM2l::build(C::new(6.0, 0.0), &degrees, &first, &Serial, Some(&full));
    let store = TableStore::<f64>::new(full.bytes());
    ClassM2l::build(C::new(6.0, 0.0), &degrees, &first, &Serial, Some(&store));
    assert_eq!(store.bytes(), full.bytes());
    let classes = ClassM2l::build(C::new(9.0, 0.0), &degrees, &every, &Serial, Some(&store));
    let report = classes.build_report();
    // Level 2: its matrices built, the transforms reused.
    assert_eq!((report.levels[2].built, report.levels[2].reused), (1, 1));
    assert!(store.bytes() <= full.bytes());
    let plain = ClassM2l::<f64>::build(C::new(9.0, 0.0), &degrees, &every, &Serial, None);
    assert_eq!(classes.bytes(), plain.bytes());
}
