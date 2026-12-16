//! The RCR tables from values a caller holds, and built in shares (Helmholtz CH8.0c3,
//! `HelmholtzTables::part_lens`, `build_share` and `from_shared`): tables made by `from_shared` over a
//! test holder of copies of a share-built build's part values are the built tables bit for bit, every
//! M2M, L2L, M2L and M2L contribution, for real and complex k and Yukawa, in f64 and f32, with and
//! without translations, with those of some level pairs alone (Helmholtz CH8.3), M2L tables on some
//! levels, and M2L blocks stored on some levels and formed per call on others; each part of any share
//! is the full build's part bit for bit, with and without a store; the report passed through, its
//! bytes this process's; wrong values refused.
//!
//! Error measure: none; every comparison is bit for bit (each value's bits through f64, exact for f32
//! and f64).

use std::sync::Arc;

use tetraleaf_math::{Complex, Layout, RealScalar};
use tetraleaf_tables::geometry::{M2L_OFFSET_COUNT, OCTANT_COUNT};
use tetraleaf_tables::helmholtz::shared::{SharedValues, ValuesHolder};
use tetraleaf_tables::helmholtz::store::{TableBuild, TableStore};
use tetraleaf_tables::helmholtz::{HelmholtzTables, TableChoice};
use tetraleaf_tables::parts::Serial;

use super::input;

/// The translations' degrees p_l and the expansions' q_l ≥ p_l (a raised level, CH6.1h).
const DEGREES: [usize; 5] = [0, 0, 5, 4, 3];
const M2L_DEGREES: [usize; 5] = [0, 0, 6, 4, 3];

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

/// The choices of the tests: every table with blocks on every level; the M2L tables of levels 2
/// and 4 alone with blocks stored on level 4 alone (level 2 forms them per call); the translations
/// of the level pairs from 2 alone (Helmholtz CH8.3); and no translations.
fn choices() -> Vec<(&'static str, TableChoice<'static>)> {
    const SOME: [bool; 5] = [false, false, true, false, true];
    const BLOCKS: [bool; 5] = [false, false, false, false, true];
    const PAIRS: [bool; 5] = [false, false, true, true, true];
    vec![
        (
            "every table",
            TableChoice {
                m2l_degrees: Some(&M2L_DEGREES),
                ..TableChoice::new(usize::MAX)
            },
        ),
        (
            "some M2L levels, blocks on one",
            TableChoice {
                m2l_degrees: Some(&M2L_DEGREES),
                m2l_levels: Some(&SOME),
                block_levels: Some(&BLOCKS),
                ..TableChoice::new(usize::MAX)
            },
        ),
        (
            "the translations of some level pairs",
            TableChoice {
                m2l_degrees: Some(&M2L_DEGREES),
                translation_levels: Some(&PAIRS),
                ..TableChoice::new(usize::MAX)
            },
        ),
        (
            "no translations",
            TableChoice {
                m2l_degrees: Some(&M2L_DEGREES),
                translations: false,
                ..TableChoice::new(0)
            },
        ),
    ]
}

fn bits<T: RealScalar>(values: &[T]) -> Vec<u64> {
    values
        .iter()
        .map(|x| x.to_f64().unwrap().to_bits())
        .collect()
}

fn cast<T: RealScalar>(values: &[f64]) -> Vec<T> {
    values.iter().map(|&v| T::from_f64(v)).collect()
}

/// Every application of `tables` on fixed inputs, each output's bits in turn: M2M and L2L on
/// every octant of every level pair built, M2L and its contribution at every
/// offset of every level with M2L tables.
fn outputs<T: RealScalar>(tables: &HelmholtzTables<T>) -> Vec<u64> {
    let mut scratch = tables.scratch();
    let yukawa = tables.is_yukawa();
    // Yukawa's expansions have one plane; complex k's shifts take two.
    let planes = if yukawa { 1 } else { 2 };
    let local_planes = tables.local_planes();
    let mut out = Vec::new();
    for l in 0..tables.nlevels() {
        let q = tables.m2l_degree(l);
        if tables.has_translation(l) {
            let qc = tables.m2l_degree(l + 1);
            for o in 0..OCTANT_COUNT {
                let child: Vec<T> = cast(&input(qc, planes, (10 * l + o) as u64));
                let mut parent = vec![T::zero(); planes * Layout::new(q).len()];
                tables.m2m(l, o, &child, &mut parent, planes, 1, &mut scratch);
                out.extend(bits(&parent));
                let parent: Vec<T> = cast(&input(q, planes, (100 + 10 * l + o) as u64));
                let mut child = vec![T::zero(); planes * Layout::new(qc).len()];
                tables.l2l(l + 1, o, &parent, &mut child, planes, 1, &mut scratch);
                out.extend(bits(&child));
            }
        }
        if tables.has_m2l(l) {
            for d in 0..M2L_OFFSET_COUNT {
                let multipole: Vec<T> = cast(&input(q, planes, (1000 + d) as u64));
                let mut local = vec![T::zero(); local_planes * Layout::new(q).len()];
                tables.m2l(l, d, &multipole, planes, &mut local, 1, &mut scratch);
                out.extend(bits(&local));
                let mut contribution = vec![T::one(); tables.m2l_contribution_len(l, 1)];
                tables.m2l_contribution(
                    l,
                    d,
                    &multipole,
                    planes,
                    &mut contribution,
                    1,
                    &mut scratch,
                );
                out.extend(bits(&contribution));
            }
        }
    }
    out
}

/// The parts' values of a build of `choice` in shares: part i on "rank" i mod `ranks`, each rank's
/// share built alone, put back in the parts' order.
fn in_shares<T: RealScalar>(
    k: Complex<f64>,
    choice: &TableChoice<'_>,
    ranks: usize,
    store: Option<&TableStore<T>>,
) -> (Vec<SharedValues<T>>, Vec<TableBuild>) {
    let n = HelmholtzTables::<T>::part_lens(k, &DEGREES, choice).len();
    let mut values: Vec<Option<SharedValues<T>>> = vec![None; n];
    let mut reports = Vec::new();
    for rank in 0..ranks {
        let share: Vec<usize> = (rank..n).step_by(ranks).collect();
        let (got, report) =
            HelmholtzTables::<T>::build_share(k, &DEGREES, choice, &share, &Serial, store);
        assert_eq!(
            got.len(),
            share.len(),
            "one run of values per part of the share"
        );
        for (&i, v) in share.iter().zip(got) {
            values[i] = Some(v);
        }
        reports.push(report);
    }
    (
        values
            .into_iter()
            .map(|v| v.expect("every part in a share"))
            .collect(),
        reports,
    )
}

/// Copies of `values` in holders reporting `bytes_on_rank(i)` bytes for part i.
fn held<T: RealScalar + Send + Sync + 'static>(
    values: &[SharedValues<T>],
    bytes_on_rank: impl Fn(usize) -> usize,
) -> Vec<SharedValues<T>> {
    values
        .iter()
        .enumerate()
        .map(|(i, v)| SharedValues::held(Arc::new(Copied(v.to_vec(), bytes_on_rank(i)))))
        .collect()
}

/// A report that no build makes, to see it passed through.
fn marked(levels: usize) -> TableBuild {
    let mut report = TableBuild {
        levels: vec![Default::default(); levels],
        store_bytes: Some(17),
    };
    report.levels[2].built = 3;
    report.levels[3].reused = 5;
    report
}

fn check_held<T: RealScalar + Send + Sync + 'static>() {
    for (kr, ki) in K_ROOTS {
        let k = Complex::new(kr, ki);
        for (name, choice) in choices() {
            let built = HelmholtzTables::<T>::build(k, &DEGREES, &choice, &Serial, None);
            let lens = HelmholtzTables::<T>::part_lens(k, &DEGREES, &choice);
            for ranks in [1, 3] {
                let (values, _) = in_shares::<T>(k, &choice, ranks, None);
                assert_eq!(
                    values.iter().map(|v| v.len()).collect::<Vec<_>>(),
                    lens,
                    "{name}, k̂₀ = {k}: part_lens is each part's values"
                );
                // The holder on "rank 0" reports its parts' bytes, elsewhere none.
                let size = size_of::<T>();
                let holders = held(&values, |i| if i % 2 == 0 { lens[i] * size } else { 0 });
                let tables = HelmholtzTables::<T>::from_shared(
                    k,
                    &DEGREES,
                    &choice,
                    holders,
                    marked(DEGREES.len()),
                );
                let what = format!("{name}, k̂₀ = {k}, {ranks} shares");
                assert!(tables.is_held() && !built.is_held(), "{what}");
                assert_eq!(
                    outputs(&tables),
                    outputs(&built),
                    "{what}: every application"
                );
                assert_eq!(tables.bytes(), built.bytes(), "{what}: the bytes");
                assert_eq!(built.bytes_on_rank(), built.bytes(), "{what}");
                let on_rank: usize = (0..lens.len())
                    .filter(|i| i % 2 == 0)
                    .map(|i| lens[i] * size)
                    .sum();
                assert_eq!(
                    tables.bytes_on_rank(),
                    on_rank,
                    "{what}: the bytes on the rank"
                );
                let report = tables.build_report();
                assert_eq!(report.store_bytes, Some(17), "{what}: the report passed");
                assert_eq!((report.levels[2].built, report.levels[3].reused), (3, 5));
                for l in 0..DEGREES.len() {
                    assert_eq!(report.levels[l].bytes, tables.level_bytes_on_rank(l));
                    assert_eq!(
                        tables.m2l_blocks_stored(l),
                        built.m2l_blocks_stored(l),
                        "{what}: level {l}'s blocks"
                    );
                }
                // Owned values (the shares' own) make the built tables too, not held.
                let owned = HelmholtzTables::<T>::from_shared(
                    k,
                    &DEGREES,
                    &choice,
                    values,
                    TableBuild {
                        levels: vec![Default::default(); DEGREES.len()],
                        store_bytes: None,
                    },
                );
                assert!(!owned.is_held(), "{what}");
                assert_eq!(outputs(&owned), outputs(&built), "{what}: owned");
                assert_eq!(owned.bytes_on_rank(), built.bytes(), "{what}: owned bytes");
            }
        }
    }
}

#[test]
fn held_tables_are_the_built_tables_f64() {
    check_held::<f64>();
}

#[test]
fn held_tables_are_the_built_tables_f32() {
    check_held::<f32>();
}

/// The choices above store blocks where they may, and leave some levels without, and some level
/// pairs without translations: the test is not vacuous.
#[test]
fn the_choices_store_and_form_blocks() {
    let k = Complex::new(2.0, 0.5);
    let levels: Vec<Vec<(bool, bool)>> = choices()
        .iter()
        .map(|(_, choice)| {
            let tables = HelmholtzTables::<f64>::build(k, &DEGREES, choice, &Serial, None);
            (0..DEGREES.len())
                .map(|l| (tables.has_m2l(l), tables.m2l_blocks_stored(l)))
                .collect()
        })
        .collect();
    let [every, some, pairs, none] = &levels[..] else {
        unreachable!("four choices")
    };
    assert_eq!(
        pairs, every,
        "some pairs' translations: every M2L table and block"
    );
    assert_eq!(
        every[..],
        [
            (false, false),
            (false, false),
            (true, true),
            (true, true),
            (true, true)
        ]
    );
    assert_eq!(
        some[..],
        [
            (false, false),
            (false, false),
            (true, false),
            (false, false),
            (true, true)
        ]
    );
    assert!(none.iter().all(|&(_, stored)| !stored));
    let tables = HelmholtzTables::<f64>::build(k, &DEGREES, &choices()[2].1, &Serial, None);
    let translated: Vec<bool> = (0..DEGREES.len())
        .map(|l| tables.has_translation(l))
        .collect();
    assert_eq!(translated, [false, false, true, true, false]);
}

/// Each part of a share, built with a store, is the storeless full build's; a second build of
/// the same share takes every part from the store; the reports count the share's parts.
#[test]
fn a_share_with_a_store_is_the_full_builds() {
    for (kr, ki) in K_ROOTS {
        let k = Complex::new(kr, ki);
        let choice = &choices()[0].1;
        let built = HelmholtzTables::<f64>::build(k, &DEGREES, choice, &Serial, None);
        let n = HelmholtzTables::<f64>::part_lens(k, &DEGREES, choice).len();
        let store = TableStore::<f64>::new(usize::MAX);
        let (values, reports) = in_shares(k, choice, 3, Some(&store));
        let built_parts: usize = reports.iter().map(TableBuild::built).sum();
        let reused: usize = reports.iter().map(TableBuild::reused).sum();
        assert_eq!(built_parts + reused, n, "k̂₀ = {k}: every part once");
        assert!(built_parts > 0, "k̂₀ = {k}: the first shares compute");
        let tables = HelmholtzTables::from_shared(k, &DEGREES, choice, values, reports[0].clone());
        assert_eq!(outputs(&tables), outputs(&built), "k̂₀ = {k}: with a store");
        let (again, reports) = in_shares(k, choice, 3, Some(&store));
        assert_eq!(
            reports.iter().map(TableBuild::built).sum::<usize>(),
            0,
            "k̂₀ = {k}: the second shares from the store"
        );
        let tables = HelmholtzTables::from_shared(k, &DEGREES, choice, again, reports[0].clone());
        assert_eq!(
            outputs(&tables),
            outputs(&built),
            "k̂₀ = {k}: from the store"
        );
        // The share's bytes per level are its values'.
        let (one, report) =
            HelmholtzTables::<f64>::build_share(k, &DEGREES, choice, &[0, 1], &Serial, None);
        let bytes: usize = one.iter().map(|v| v.len() * 8).sum();
        assert_eq!(report.levels.iter().map(|l| l.bytes).sum::<usize>(), bytes);
        assert_eq!(report.built(), 2);
    }
}

#[test]
#[should_panic(expected = "strictly increasing")]
fn a_share_out_of_order_is_refused() {
    let choice = TableChoice::new(0);
    let _ = HelmholtzTables::<f64>::build_share(
        Complex::new(2.0, 0.0),
        &DEGREES,
        &choice,
        &[1, 0],
        &Serial,
        None,
    );
}

#[test]
#[should_panic(expected = "strictly increasing")]
fn a_share_out_of_range_is_refused() {
    let k = Complex::new(2.0, 0.0);
    let choice = TableChoice::new(0);
    let n = HelmholtzTables::<f64>::part_lens(k, &DEGREES, &choice).len();
    let _ = HelmholtzTables::<f64>::build_share(k, &DEGREES, &choice, &[n], &Serial, None);
}

/// Each part alone is the full build's part: `from_shared` over parts built one at a time.
#[test]
fn each_part_alone_is_the_full_builds() {
    let k = Complex::new(2.0, 0.5);
    let choice = &choices()[1].1;
    let built = HelmholtzTables::<f64>::build(k, &DEGREES, choice, &Serial, None);
    let n = HelmholtzTables::<f64>::part_lens(k, &DEGREES, choice).len();
    let values: Vec<SharedValues<f64>> = (0..n)
        .map(|i| {
            let (mut one, report) =
                HelmholtzTables::<f64>::build_share(k, &DEGREES, choice, &[i], &Serial, None);
            assert_eq!(report.built(), 1, "part {i}");
            one.pop().expect("one part")
        })
        .collect();
    let report = TableBuild {
        levels: vec![Default::default(); DEGREES.len()],
        store_bytes: None,
    };
    let tables = HelmholtzTables::from_shared(k, &DEGREES, choice, values, report);
    assert_eq!(outputs(&tables), outputs(&built));
    for l in 0..DEGREES.len() {
        assert_eq!(tables.level_bytes(l), built.level_bytes(l), "level {l}");
    }
}

#[test]
#[should_panic(expected = "one run of values per part")]
fn too_few_values_are_refused() {
    let k = Complex::new(2.0, 0.0);
    let choice = TableChoice::new(0);
    let (mut values, report) = in_shares::<f64>(k, &choice, 1, None);
    values.pop();
    let _ = HelmholtzTables::from_shared(k, &DEGREES, &choice, values, report[0].clone());
}

#[test]
#[should_panic(expected = "a coaxial step")]
fn values_of_the_wrong_length_are_refused() {
    let k = Complex::new(2.0, 0.5);
    let choice = TableChoice::new(0);
    let (mut values, report) = in_shares::<f64>(k, &choice, 1, None);
    let short = values[0][1..].to_vec();
    values[0] = SharedValues::owned(Arc::new(short));
    let _ = HelmholtzTables::from_shared(k, &DEGREES, &choice, values, report[0].clone());
}
