//! The operator's tables built once (Helmholtz CH4.0h): an operator from
//! `HelmholtzOperator::unbuilt` with the settings, then a pool and `build_tables`, has the
//! tables of `with_block_budget`'s operator with the same settings applied after it (the
//! chain of setters that rebuilds its tables, on a pool of the same threads, so that the
//! scratch sets compare), level for level and bit for bit through the
//! pair bodies; its RCR tables store M2L blocks only on the levels whose M2L is RCR's, and
//! the unbuilt operator reports the degrees given and no table. And (Helmholtz CH2.2a) the
//! operator's RCR tables in a store: the operator without one bit for bit, cold, warm and at
//! k doubled, and the parts reused per level. And (Helmholtz CH2.2b1) RCR's M2L tables only on
//! the levels with an RCR pair, every pair body the bits of the tables on every level. And
//! (Helmholtz CH2.2b2) the diagonal form's tables in the store: the operator without one bit for
//! bit, cold, warm and at k doubled, and the diagonal parts reused per level. And (Helmholtz
//! CH2.2c) a store capped below one operator's tables: the octave's reuse kept, warm the parts the
//! store dropped built again, bit for bit. And (Helmholtz CH8.3) the translations from the first
//! far level alone.

use std::sync::Arc;

use tetraleaf_exec::geometry::Domain;
use tetraleaf_exec::helmholtz::{
    ChargeKind, Densities, HelmholtzDiagonal, HelmholtzM2l, HelmholtzOperator, TransferBuild,
    Wavenumber,
};
use tetraleaf_math::Layout;
use tetraleaf_octree::{MortonKey, PhysicalBox, morton};
use tetraleaf_plan::operator::{FmmSizes, PairOperator};
use tetraleaf_tables::geometry::{M2L_OFFSET_COUNT, m2l_offsets};
use tetraleaf_tables::helmholtz::DEFAULT_BLOCK_BUDGET;
use tetraleaf_tables::helmholtz::store::TableStore;

use super::common::Rng;

fn domain() -> Domain {
    Domain::new(&PhysicalBox::new([0.0, 0.0, 0.0, 1.0, 1.0, 1.0])).unwrap()
}

/// A source and a target on `level` whose offset is the V-list offset d.
fn pair(level: usize, d: usize) -> (MortonKey, MortonKey) {
    let offset = m2l_offsets()[d];
    let target = offset.map(|x| x.max(0) as usize);
    let source: [usize; 3] = core::array::from_fn(|a| (target[a] as i64 - offset[a]) as usize);
    let key = |i: [usize; 3]| morton::from_index_and_level(i, level);
    (key(source), key(target))
}

/// The dense budget of the cases: Batched's, Dense's and Classes' tables on the two finest
/// levels (p = 6 and 4), so that the debug run stays short.
const DENSE_BUDGET: usize = 64 << 20;

/// The settings of a case, applied in the builder's order.
fn settings(
    op: HelmholtzOperator<f64>,
    m2l: HelmholtzM2l,
    tolerance: Option<f64>,
) -> HelmholtzOperator<f64> {
    op.with_m2l_max_degree(Some(10))
        .with_m2l_plane_wave_min_degree(Some(11))
        .with_plane_wave_tolerance(tolerance)
        .with_m2l(m2l, DENSE_BUDGET)
}

/// Every M2L pair body on every level, every seventh offset, on random multipoles; then
/// every M2M and L2L pair body of one child per level.
fn pair_outputs(op: &mut HelmholtzOperator<f64>) -> Vec<f64> {
    let mut rng = Rng(11);
    let mut out = Vec::new();
    for level in 2..op.nlevels() {
        let multipole: Vec<f64> = (0..op.multipole_size(level)).map(|_| rng.next()).collect();
        for d in (0..M2L_OFFSET_COUNT).step_by(7) {
            let (source, target) = pair(level, d);
            let mut local = vec![0.0; op.local_size(level)];
            op.m2l(source, target, d, &multipole, &mut local);
            out.extend(local);
        }
    }
    for level in 1..op.nlevels() {
        let child = morton::from_index_and_level([1, 0, 1], level);
        let parent = morton::parent(child).expect("level ≥ 1");
        let multipole: Vec<f64> = (0..op.multipole_size(level)).map(|_| rng.next()).collect();
        let mut up = vec![0.0; op.multipole_size(level - 1)];
        op.m2m(
            child,
            parent,
            morton::child_index(child),
            &multipole,
            &mut up,
        );
        out.extend(up);
        let local: Vec<f64> = (0..op.local_size(level - 1)).map(|_| rng.next()).collect();
        let mut down = vec![0.0; op.local_size(level)];
        op.l2l(parent, child, morton::child_index(child), &local, &mut down);
        out.extend(down);
    }
    out
}

#[test]
fn the_unbuilt_operator_builds_the_settings_tables() {
    // k̂₀ = 15; below 10⁻⁷ Auto raises its levels with waves to 32.
    let k = Wavenumber::new(30.0, 0.0).unwrap();
    let degrees = [0, 0, 14, 9, 6, 4];
    let pool = Arc::new(
        rayon::ThreadPoolBuilder::new()
            .num_threads(3)
            .build()
            .unwrap(),
    );
    let cases = [
        (HelmholtzM2l::Rotation, None),
        (HelmholtzM2l::Auto, Some(1e-6)),
        (HelmholtzM2l::Auto, Some(5e-8)),
        (HelmholtzM2l::PlaneWave, Some(1e-6)),
        (HelmholtzM2l::Batched, None),
        (HelmholtzM2l::Dense, None),
        (HelmholtzM2l::Classes, None),
    ];
    for (m2l, tolerance) in cases {
        let what = format!("{m2l:?} at {tolerance:?}");
        let densities = Densities::new(k.kind(), ChargeKind::Complex, 1);
        let mut chain = settings(
            HelmholtzOperator::with_block_budget(
                k,
                densities,
                &domain(),
                &degrees,
                false,
                8,
                DEFAULT_BLOCK_BUDGET,
            )
            .unwrap()
            .with_pool(Arc::clone(&pool)),
            m2l,
            tolerance,
        );
        let unbuilt = settings(
            HelmholtzOperator::unbuilt(
                k,
                densities,
                &domain(),
                &degrees,
                false,
                8,
                DEFAULT_BLOCK_BUDGET,
            )
            .unwrap(),
            m2l,
            tolerance,
        );
        // Unbuilt: the degrees given, no M2L table, nothing timed.
        for (l, &p) in degrees.iter().enumerate() {
            assert_eq!(unbuilt.degree(l), p, "{what}");
            assert!(!unbuilt.tables().has_m2l(l), "{what}");
        }
        assert!(!unbuilt.tables().has_translations(), "{what}");
        assert_eq!(unbuilt.table_timings().rcr.as_nanos(), 0, "{what}");
        let mut once = unbuilt.with_pool(Arc::clone(&pool)).build_tables();
        assert_eq!(once.nlevels(), chain.nlevels());
        for l in 0..degrees.len() {
            assert_eq!(once.degree(l), chain.degree(l), "{what}, level {l}");
            assert_eq!(
                once.translation_degree(l),
                chain.translation_degree(l),
                "{what}, level {l}"
            );
            assert_eq!(once.m2l_on(l), chain.m2l_on(l), "{what}, level {l}");
            let stored = once.tables().m2l_blocks_stored(l);
            assert_eq!(
                stored,
                chain.tables().m2l_blocks_stored(l),
                "{what}, level {l}"
            );
            // Blocks only where the M2L is RCR's, and there within the budget (these fit).
            assert_eq!(
                stored,
                l >= 2 && once.m2l_on(l) == HelmholtzM2l::Rotation,
                "{what}, level {l}"
            );
        }
        // Each M2L of its own runs on some level (so its tables were built).
        if m2l != HelmholtzM2l::Auto {
            assert!((2..degrees.len()).any(|l| once.m2l_on(l) == m2l), "{what}");
        }
        // And RCR on the levels Batched's and Dense's budget leaves out (Auto and PlaneWave
        // may give every level waves or Batched, and the class tables fit every level).
        if matches!(m2l, HelmholtzM2l::Batched | HelmholtzM2l::Dense) {
            assert!(
                (2..degrees.len()).any(|l| once.m2l_on(l) == HelmholtzM2l::Rotation),
                "{what}: some level on RCR"
            );
        }
        assert_eq!(once.tables().bytes(), chain.tables().bytes(), "{what}");
        assert_eq!(once.dense_bytes(), chain.dense_bytes(), "{what}");
        assert_eq!(once.class_bytes(), chain.class_bytes(), "{what}");
        assert_eq!(once.batched_bytes(), chain.batched_bytes(), "{what}");
        assert_eq!(once.plane_wave_bytes(), chain.plane_wave_bytes(), "{what}");
        let (a, b) = (pair_outputs(&mut once), pair_outputs(&mut chain));
        assert_eq!(a.len(), b.len());
        for (i, (x, y)) in a.iter().zip(&b).enumerate() {
            assert!(x == y, "{what}: value {i}: {x:e} against {y:e}");
        }
        let n = Layout::new(degrees[2]).len();
        assert!(a.len() > n, "{what}");
    }
}

/// RCR's M2L tables only where an RCR pair reads them (Helmholtz CH2.2b1): under every M2L
/// setting, and with the diagonal form at a tolerance that takes every class of levels 4 and 5
/// and 32 of levels 2 and 3 (10⁻¹⁰ at these degrees), the levels with M2L tables are those from 2 whose M2L is Rotation's
/// and that the form does not take whole (all 34 classes), the M2L blocks stored only there;
/// with `with_m2l_tables_everywhere` (the tables before CH2.2b1) every level from 2 has them;
/// and every pair body is that operator's bit for bit, with fewer table bytes where a level
/// lost its tables.
#[test]
fn the_rcr_m2l_tables_are_built_where_read() {
    let k = Wavenumber::new(30.0, 0.0).unwrap();
    let degrees = [0, 0, 14, 9, 6, 4];
    let pool = Arc::new(
        rayon::ThreadPoolBuilder::new()
            .num_threads(3)
            .build()
            .unwrap(),
    );
    let cases = [
        (HelmholtzM2l::Rotation, None, HelmholtzDiagonal::Off),
        (HelmholtzM2l::Auto, Some(1e-6), HelmholtzDiagonal::Off),
        (HelmholtzM2l::Auto, Some(5e-8), HelmholtzDiagonal::Off),
        (HelmholtzM2l::PlaneWave, Some(1e-6), HelmholtzDiagonal::Off),
        (HelmholtzM2l::Batched, None, HelmholtzDiagonal::Off),
        (HelmholtzM2l::Dense, None, HelmholtzDiagonal::Off),
        (HelmholtzM2l::Classes, None, HelmholtzDiagonal::Off),
        (
            HelmholtzM2l::Rotation,
            None,
            HelmholtzDiagonal::Tolerance(1e-10),
        ),
    ];
    let (mut whole, mut part, mut dropped) = (0, 0, 0);
    for (m2l, tolerance, diagonal) in cases {
        let what = format!("{m2l:?} at {tolerance:?}, diagonal {diagonal:?}");
        let densities = Densities::new(k.kind(), ChargeKind::Complex, 1);
        let build = |everywhere: bool| {
            settings(
                HelmholtzOperator::unbuilt(
                    k,
                    densities,
                    &domain(),
                    &degrees,
                    false,
                    8,
                    DEFAULT_BLOCK_BUDGET,
                )
                .unwrap()
                .with_m2l_tables_everywhere(everywhere),
                m2l,
                tolerance,
            )
            .with_diagonal(diagonal)
            .with_pool(Arc::clone(&pool))
            .build_tables()
        };
        let (mut op, mut all) = (build(false), build(true));
        for l in 0..degrees.len() {
            let classes = op.diagonal_classes(l).map_or(0, |c| c.len());
            assert_eq!(classes, all.diagonal_classes(l).map_or(0, |c| c.len()));
            assert_eq!(op.m2l_on(l), all.m2l_on(l), "{what}, level {l}");
            let read = l >= 2 && op.m2l_on(l) == HelmholtzM2l::Rotation && classes < 34;
            assert_eq!(op.tables().has_m2l(l), read, "{what}, level {l}");
            assert_eq!(all.tables().has_m2l(l), l >= 2, "{what}, level {l}");
            // Blocks only where read, and there within the budget (these fit).
            assert_eq!(op.tables().m2l_blocks_stored(l), read, "{what}, level {l}");
            whole += usize::from(classes == 34);
            part += usize::from(classes > 0 && classes < 34);
            dropped += usize::from(l >= 2 && !read);
        }
        // Fewer bytes where a level lost its tables: every block set fits the budget here, so
        // no freed budget stores another level's blocks in their place.
        let some_dropped = (2..degrees.len()).any(|l| !op.tables().has_m2l(l));
        if some_dropped {
            assert!(op.tables().bytes() < all.tables().bytes(), "{what}");
        } else {
            assert_eq!(op.tables().bytes(), all.tables().bytes(), "{what}");
        }
        let (a, b) = (pair_outputs(&mut op), pair_outputs(&mut all));
        assert_eq!(a.len(), b.len());
        for (i, (x, y)) in a.iter().zip(&b).enumerate() {
            assert!(x == y, "{what}: value {i}: {x:e} against {y:e}");
        }
    }
    assert!(whole > 0, "no level the diagonal form takes whole");
    assert!(part > 0, "no level the diagonal form takes in part");
    assert!(dropped > whole, "no level of another M2L lost its tables");
}

/// The M2M into `level` and the L2L out of it, through the pair bodies, of one child per octant,
/// on random expansions.
fn translation_outputs(op: &mut HelmholtzOperator<f64>, level: usize) -> Vec<f64> {
    let mut rng = Rng(23);
    let mut out = Vec::new();
    for o in 0..8 {
        let child = morton::from_index_and_level([o & 1, (o >> 1) & 1, o >> 2], level + 1);
        let parent = morton::parent(child).expect("level ≥ 1");
        let multipole: Vec<f64> = (0..op.multipole_size(level + 1))
            .map(|_| rng.next())
            .collect();
        let mut up = vec![0.0; op.multipole_size(level)];
        op.m2m(
            child,
            parent,
            morton::child_index(child),
            &multipole,
            &mut up,
        );
        out.extend(up);
        let local: Vec<f64> = (0..op.local_size(level)).map(|_| rng.next()).collect();
        let mut down = vec![0.0; op.local_size(level + 1)];
        op.l2l(parent, child, morton::child_index(child), &local, &mut down);
        out.extend(down);
    }
    out
}

/// The translations from the first far level alone (Helmholtz CH8.3,
/// `HelmholtzOperator::with_first_far_level`): above it, and above the pruned levels, no level pair
/// has translation tables, its M2M and L2L calls do nothing (the pair bodies leave the output
/// untouched; `level_work` skips them, as `planned_level_work`), and its levels' bytes drop; every
/// other pair's translations, and every level's degrees, M2L and M2L tables, are the operator's
/// without it, bit for bit; `with_translations_everywhere` builds and runs every pair again.
#[test]
fn the_translations_from_the_first_far_level() {
    use tetraleaf_exec::fmm::OperatorKind;
    let k = Wavenumber::new(20.0, 0.0).unwrap();
    let degrees = [0, 0, 9, 8, 7, 6];
    let n = degrees.len();
    let densities = Densities::new(k.kind(), ChargeKind::Complex, 1);
    let make = || {
        HelmholtzOperator::<f64>::new(k, densities, &domain(), &degrees, false, 8)
            .unwrap()
            .with_m2l(HelmholtzM2l::Rotation, 0)
    };
    let report = |op: &HelmholtzOperator<f64>| -> Vec<_> {
        (0..n)
            .map(|l| {
                (
                    op.m2l_on(l),
                    op.degree(l),
                    op.translation_degree(l),
                    op.tables().m2l_degree(l),
                    op.tables().has_m2l(l),
                )
            })
            .collect()
    };
    let mut full = make();
    assert_eq!(full.first_far_level(), 0, "every pair by default");
    let full_bytes: Vec<usize> = (0..n).map(|l| full.tables().level_bytes(l)).collect();
    let reference: Vec<Vec<f64>> = (0..n - 1)
        .map(|l| translation_outputs(&mut full, l))
        .collect();
    let m2m = OperatorKind::M2m as usize;
    let l2l = OperatorKind::L2l as usize;
    // (first far level, pruned levels): the pairs from the larger of the two.
    for (first, pruned) in [(2, 0), (3, 0), (4, 0), (2, 3), (4, 3)] {
        let what = format!("first far level {first}, {pruned} levels pruned");
        let from = first.max(pruned);
        // The same pruned levels, every pair's tables (before CH8.3 a pruned level kept them).
        let base = make()
            .with_pruned_levels(pruned)
            .with_translations_everywhere(true);
        let base_work = base.level_work(false);
        let mut op = make()
            .with_pruned_levels(pruned)
            .with_first_far_level(first);
        assert_eq!(op.first_far_level(), first, "{what}");
        assert_eq!(report(&op), report(&base), "{what}");
        let work = op.level_work(false);
        assert_eq!(op.planned_level_work(false), work, "{what}");
        for l in 0..n {
            let kept = l >= from && l + 1 < n;
            assert_eq!(op.tables().has_translation(l), kept, "{what}: pair {l}");
            assert_eq!(work[l].skipped[m2m], l < from, "{what}: M2M into level {l}");
            assert_eq!(
                work[l].skipped[l2l],
                l > 0 && l <= from,
                "{what}: L2L into {l}"
            );
            for kind in OperatorKind::ALL.map(|kind| kind as usize) {
                if kind != m2m && kind != l2l {
                    assert_eq!(work[l].skipped[kind], base_work[l].skipped[kind], "{what}");
                }
            }
            assert_eq!(work[l].m2l, base_work[l].m2l, "{what}: level {l}");
            if l + 1 == n {
                continue;
            }
            let out = translation_outputs(&mut op, l);
            if kept {
                assert!(out == reference[l], "{what}: pair {l}'s bits");
                assert_eq!(op.tables().level_bytes(l), full_bytes[l], "{what}");
            } else {
                assert!(out.iter().all(|&x| x == 0.0), "{what}: pair {l} ran");
                assert!(
                    op.tables().level_bytes(l) < base.tables().level_bytes(l),
                    "{what}: level {l}"
                );
            }
        }
        // The test hook: every pair's tables, and the calls but the pruned levels'.
        let mut hook = make()
            .with_pruned_levels(pruned)
            .with_first_far_level(first)
            .with_translations_everywhere(true);
        let work = hook.level_work(false);
        for l in 0..n - 1 {
            assert!(
                hook.tables().has_translation(l),
                "{what}, the hook: pair {l}"
            );
            assert_eq!(work[l].skipped[m2m], l < pruned, "{what}, the hook");
            assert_eq!(
                hook.tables().level_bytes(l),
                base.tables().level_bytes(l),
                "{what}, the hook"
            );
            if l >= pruned {
                assert!(
                    translation_outputs(&mut hook, l) == reference[l],
                    "{what}, the hook: pair {l}'s bits"
                );
            }
        }
    }
}

/// A V pair above the first far level is refused (Helmholtz CH8.3): its multipoles would come from
/// no M2M.
#[test]
#[should_panic(expected = "above the first far level 3")]
fn a_v_pair_above_the_first_far_level_is_refused() {
    let k = Wavenumber::new(20.0, 0.0).unwrap();
    let densities = Densities::new(k.kind(), ChargeKind::Complex, 1);
    let mut op = HelmholtzOperator::<f64>::new(k, densities, &domain(), &[0, 0, 9, 8], false, 8)
        .unwrap()
        .with_first_far_level(3);
    let (source, target) = pair(2, 0);
    let multipole = vec![1.0; op.multipole_size(2)];
    let mut local = vec![0.0; op.local_size(2)];
    op.m2l(source, target, 0, &multipole, &mut local);
}

/// An operator from `with_block_budget` is built: `build_tables` changes nothing.
#[test]
fn build_tables_on_a_built_operator_does_nothing() {
    let k = Wavenumber::new(4.0, 0.5).unwrap();
    let densities = Densities::new(k.kind(), ChargeKind::Complex, 1);
    let op =
        HelmholtzOperator::<f64>::new(k, densities, &domain(), &[0, 0, 6, 5], false, 8).unwrap();
    let before = op.table_timings();
    let op = op.build_tables();
    assert_eq!(op.table_timings(), before);
    assert!(op.tables().has_translations());
}

/// An operator of `k`'s kind and `degrees`, under `m2l` at `tolerance`, its tables built on
/// `pool` in `store` (none: without one).
fn built(
    k: Wavenumber,
    degrees: &[usize],
    m2l: HelmholtzM2l,
    tolerance: Option<f64>,
    pool: &Arc<rayon::ThreadPool>,
    store: Option<&Arc<TableStore<f64>>>,
) -> HelmholtzOperator<f64> {
    let densities = Densities::new(k.kind(), ChargeKind::Complex, 1);
    let op = HelmholtzOperator::unbuilt(
        k,
        densities,
        &domain(),
        degrees,
        false,
        8,
        DEFAULT_BLOCK_BUDGET,
    )
    .unwrap()
    .with_table_store_option(store.cloned());
    settings(op, m2l, tolerance)
        .with_pool(Arc::clone(pool))
        .build_tables()
}

/// The operator's RCR tables in a store (Helmholtz CH2.2a): cold and warm, every pair body,
/// level and byte count the operator's without a store, bit for bit; warm, every part from
/// the store; and at k doubled on the same domain, with the degrees moved down one level,
/// every RCR part of the levels below the new coarse one taken from the store.
#[test]
fn the_operator_builds_its_tables_in_a_store() {
    let pool = Arc::new(
        rayon::ThreadPoolBuilder::new()
            .num_threads(3)
            .build()
            .unwrap(),
    );
    let cases = [
        (30.0, 2.0, HelmholtzM2l::Rotation, None),
        (30.0, 0.0, HelmholtzM2l::Auto, Some(1e-6)),
        (0.0, 30.0, HelmholtzM2l::Rotation, None),
    ];
    let degrees = [0, 0, 14, 9, 6, 4];
    for (re, im, m2l, tolerance) in cases {
        let what = format!("k = {re} + {im}i, {m2l:?} at {tolerance:?}");
        let k = Wavenumber::new(re, im).unwrap();
        let mut plain = built(k, &degrees, m2l, tolerance, &pool, None);
        assert_eq!(plain.table_build().reused(), 0, "{what}");
        assert!(plain.table_store().is_none());
        let expected = pair_outputs(&mut plain);
        let store = Arc::new(TableStore::<f64>::unbounded());
        let mut cold = built(k, &degrees, m2l, tolerance, &pool, Some(&store));
        let mut warm = built(k, &degrees, m2l, tolerance, &pool, Some(&store));
        for op in [&mut cold, &mut warm] {
            assert_eq!(op.nlevels(), plain.nlevels());
            for l in 0..degrees.len() {
                assert_eq!(op.degree(l), plain.degree(l), "{what}");
                assert_eq!(op.m2l_on(l), plain.m2l_on(l), "{what}");
                assert_eq!(
                    op.tables().m2l_blocks_stored(l),
                    plain.tables().m2l_blocks_stored(l),
                    "{what}"
                );
            }
            assert_eq!(op.tables().bytes(), plain.tables().bytes(), "{what}");
            let got = pair_outputs(op);
            assert_eq!(got.len(), expected.len());
            assert!(
                got.iter()
                    .zip(&expected)
                    .all(|(a, b)| a.to_bits() == b.to_bits()),
                "{what}: the pair bodies with a store"
            );
        }
        let parts = plain.table_build().built();
        assert!(cold.table_build().built() > 0, "{what}");
        assert_eq!(
            cold.table_build().built() + cold.table_build().reused(),
            parts,
            "{what}"
        );
        assert_eq!(warm.table_build().built(), 0, "{what}: warm");
        assert_eq!(warm.table_build().reused(), parts, "{what}: warm");
        assert_eq!(warm.table_build().store_bytes, Some(store.bytes()));
        // The octave: k doubled, the degrees one level down.
        if m2l == HelmholtzM2l::Rotation {
            let double = Wavenumber::new(2.0 * re, 2.0 * im).unwrap();
            let finer = [0, 0, 20, 14, 9, 6, 4];
            let mut octave = built(double, &finer, m2l, tolerance, &pool, Some(&store));
            let mut fresh = built(double, &finer, m2l, tolerance, &pool, None);
            let report = octave.table_build();
            for l in 3..finer.len() {
                assert_eq!(report.levels[l].built, 0, "{what}: level {l}: {report:?}");
                assert!(report.levels[l].reused > 0, "{what}: level {l}");
            }
            assert!(report.levels[2].built > 0, "{what}: the new coarse level");
            let (a, b) = (pair_outputs(&mut octave), pair_outputs(&mut fresh));
            assert!(
                a.iter().zip(&b).all(|(x, y)| x.to_bits() == y.to_bits()),
                "{what}: the octave's pair bodies"
            );
        }
    }
}

/// The operator under Rotation with the diagonal form at 10⁻¹⁰ (levels taken whole and in part),
/// its tables in a store (Helmholtz CH2.2b2), both builds of the transfer functions: cold and
/// warm, the levels, classes, bytes and every pair body the operator's without a store, bit for
/// bit; warm, every diagonal part from the store; at k doubled on the same domain, the degrees
/// one level down, every diagonal level from 3 takes its parts from the store, and its pair
/// bodies are the storeless operator's at 2k.
#[test]
fn the_operator_builds_its_diagonal_tables_in_a_store() {
    let pool = Arc::new(
        rayon::ThreadPoolBuilder::new()
            .num_threads(3)
            .build()
            .unwrap(),
    );
    let build = |k: Wavenumber,
                 degrees: &[usize],
                 transfer: TransferBuild,
                 store: Option<&Arc<TableStore<f64>>>| {
        let densities = Densities::new(k.kind(), ChargeKind::Complex, 1);
        HelmholtzOperator::unbuilt(
            k,
            densities,
            &domain(),
            degrees,
            false,
            8,
            DEFAULT_BLOCK_BUDGET,
        )
        .unwrap()
        .with_table_store_option(store.cloned())
        .with_m2l(HelmholtzM2l::Rotation, DENSE_BUDGET)
        .with_diagonal(HelmholtzDiagonal::Tolerance(1e-10))
        .with_diagonal_build(transfer)
        .with_pool(Arc::clone(&pool))
        .build_tables()
    };
    let k = Wavenumber::new(30.0, 0.0).unwrap();
    let degrees = [0, 0, 14, 9, 6, 4];
    for transfer in [TransferBuild::Direct, TransferBuild::Interpolated] {
        let what = format!("{transfer:?}");
        let mut plain = build(k, &degrees, transfer, None);
        let diagonal: Vec<usize> = (0..degrees.len())
            .filter(|&l| plain.diagonal_classes(l).is_some())
            .collect();
        assert!(diagonal.len() >= 2, "{what}: diagonal levels {diagonal:?}");
        let classes = |l: usize| plain.diagonal_classes(l).map_or(0, |c| c.len());
        assert!(
            diagonal.iter().any(|&l| classes(l) == 34) && diagonal.iter().any(|&l| classes(l) < 34),
            "{what}: no level taken whole, or none in part"
        );
        let report = plain.diagonal_table_build().clone();
        assert_eq!(report.store_bytes, None, "{what}");
        assert_eq!(report.reused(), 0, "{what}");
        assert_eq!(report.levels.len(), degrees.len(), "{what}");
        for (l, level) in report.levels.iter().enumerate() {
            match plain.diagonal_classes(l) {
                Some(classes) => {
                    // The classes and the conversions, one part each.
                    assert_eq!(level.built, classes.len() + 1, "{what}, level {l}");
                    assert!(level.bytes > 0, "{what}, level {l}");
                }
                None => assert_eq!(level, &Default::default(), "{what}, level {l}"),
            }
        }
        let parts = report.built();
        let expected = pair_outputs(&mut plain);
        let store = Arc::new(TableStore::<f64>::unbounded());
        let mut cold = build(k, &degrees, transfer, Some(&store));
        let mut warm = build(k, &degrees, transfer, Some(&store));
        for (op, name) in [(&mut cold, "cold"), (&mut warm, "warm")] {
            for l in 0..degrees.len() {
                assert_eq!(
                    op.diagonal_classes(l),
                    plain.diagonal_classes(l),
                    "{what}: {name}, level {l}"
                );
            }
            // The levels' degrees differ, so no two share conversions.
            assert_eq!(
                op.diagonal_bytes(),
                plain.diagonal_bytes(),
                "{what}: {name}"
            );
            let got = pair_outputs(op);
            assert_eq!(got.len(), expected.len());
            assert!(
                got.iter()
                    .zip(&expected)
                    .all(|(a, b)| a.to_bits() == b.to_bits()),
                "{what}: {name}, the pair bodies with a store"
            );
        }
        // Cold: the levels of one degree share their conversions (and the scale 1 of the
        // high-frequency levels), so some part may come from another level of the build.
        let (cold, warm) = (
            cold.diagonal_table_build().clone(),
            warm.diagonal_table_build().clone(),
        );
        assert!(cold.built() > 0, "{what}");
        assert_eq!(cold.built() + cold.reused(), parts, "{what}");
        assert_eq!(warm.built(), 0, "{what}: warm {warm:?}");
        assert_eq!(warm.reused(), parts, "{what}: warm");
        assert_eq!(warm.store_bytes, Some(store.bytes()), "{what}");
        for l in 0..degrees.len() {
            assert_eq!(
                warm.levels[l].bytes, report.levels[l].bytes,
                "{what}, level {l}"
            );
        }

        // The octave: k doubled, the degrees one level down.
        let double = Wavenumber::new(60.0, 0.0).unwrap();
        let finer = [0, 0, 20, 14, 9, 6, 4];
        let mut octave = build(double, &finer, transfer, Some(&store));
        let mut fresh = build(double, &finer, transfer, None);
        let report = octave.diagonal_table_build().clone();
        let mut shared = 0;
        for l in 3..finer.len() {
            assert_eq!(
                octave.diagonal_classes(l),
                plain.diagonal_classes(l - 1),
                "{what}: level {l} at 2k"
            );
            if octave.diagonal_classes(l).is_some() {
                assert_eq!(report.levels[l].built, 0, "{what}: level {l}: {report:?}");
                assert!(report.levels[l].reused > 0, "{what}: level {l}");
                shared += 1;
            }
        }
        assert!(shared >= 2, "{what}: {shared} diagonal levels from 3 at 2k");
        let (a, b) = (pair_outputs(&mut octave), pair_outputs(&mut fresh));
        assert!(
            a.iter().zip(&b).all(|(x, y)| x.to_bits() == y.to_bits()),
            "{what}: the octave's pair bodies"
        );
    }
}

/// The M2L families' tables in a store (Helmholtz CH2.2b3a): under Dense, Classes, Batched,
/// PlaneWave and Auto at 10⁻⁶ (waves and Batched), and Dense on Yukawa, cold and warm, every pair
/// body, level choice and byte count the storeless operator's bit for bit; warm, every part of the
/// matrices and the waves from the store; at k doubled on the same domain, the degrees one level
/// down, every level from 3 with a family's tables takes them from the store, and its pair bodies
/// are the storeless operator's at 2k.
#[test]
fn the_operator_builds_its_m2l_tables_in_a_store() {
    let pool = Arc::new(
        rayon::ThreadPoolBuilder::new()
            .num_threads(3)
            .build()
            .unwrap(),
    );
    let cases = [
        (30.0, 0.0, HelmholtzM2l::Dense, None),
        (30.0, 2.0, HelmholtzM2l::Classes, None),
        (30.0, 0.0, HelmholtzM2l::Batched, None),
        (30.0, 0.0, HelmholtzM2l::PlaneWave, Some(1e-6)),
        (30.0, 2.0, HelmholtzM2l::Auto, Some(1e-6)),
        (0.0, 30.0, HelmholtzM2l::Dense, None),
    ];
    let degrees = [0, 0, 14, 9, 6, 4];
    // The families' reports summed per level: (built, reused) and the bytes.
    let families = |op: &HelmholtzOperator<f64>| {
        let (m, w) = (op.matrix_table_build(), op.plane_wave_table_build());
        assert_eq!(m.levels.len(), w.levels.len());
        m.levels
            .iter()
            .zip(&w.levels)
            .map(|(a, b)| (a.built + b.built, a.reused + b.reused, a.bytes + b.bytes))
            .collect::<Vec<_>>()
    };
    for (re, im, m2l, tolerance) in cases {
        let what = format!("k = {re} + {im}i, {m2l:?} at {tolerance:?}");
        let k = Wavenumber::new(re, im).unwrap();
        let mut plain = built(k, &degrees, m2l, tolerance, &pool, None);
        let report = families(&plain);
        let parts: usize = report.iter().map(|l| l.0).sum();
        assert!(parts > 0, "{what}: no family's tables");
        assert!(report.iter().all(|l| l.1 == 0), "{what}");
        assert_eq!(plain.matrix_table_build().store_bytes, None, "{what}");
        assert_eq!(plain.plane_wave_table_build().store_bytes, None, "{what}");
        // The matrices' bytes the families'; the waves' within `plane_wave_bytes`.
        let bytes = plain.dense_bytes() + plain.class_bytes() + plain.batched_bytes();
        let matrix_bytes: usize = plain
            .matrix_table_build()
            .levels
            .iter()
            .map(|l| l.bytes)
            .sum();
        assert_eq!(matrix_bytes, bytes, "{what}");
        let wave_bytes: usize = (plain.plane_wave_table_build().levels.iter())
            .map(|l| l.bytes)
            .sum();
        assert!(wave_bytes <= plain.plane_wave_bytes(), "{what}");
        let bytes = bytes + wave_bytes;
        let expected = pair_outputs(&mut plain);
        let store = Arc::new(TableStore::<f64>::unbounded());
        let mut cold = built(k, &degrees, m2l, tolerance, &pool, Some(&store));
        let mut warm = built(k, &degrees, m2l, tolerance, &pool, Some(&store));
        for (op, name) in [(&mut cold, "cold"), (&mut warm, "warm")] {
            for l in 0..degrees.len() {
                assert_eq!(op.m2l_on(l), plain.m2l_on(l), "{what}: {name}, level {l}");
                assert_eq!(
                    op.plane_wave_precision(l),
                    plain.plane_wave_precision(l),
                    "{what}: {name}"
                );
            }
            assert_eq!(op.dense_bytes(), plain.dense_bytes(), "{what}: {name}");
            assert_eq!(op.class_bytes(), plain.class_bytes(), "{what}: {name}");
            assert_eq!(op.batched_bytes(), plain.batched_bytes(), "{what}: {name}");
            let got = pair_outputs(op);
            assert_eq!(got.len(), expected.len());
            assert!(
                got.iter()
                    .zip(&expected)
                    .all(|(a, b)| a.to_bits() == b.to_bits()),
                "{what}: {name}, the pair bodies with a store"
            );
        }
        let (c, w) = (families(&cold), families(&warm));
        assert_eq!(
            c.iter().map(|l| (l.0, l.1)).collect::<Vec<_>>(),
            report.iter().map(|l| (l.0, l.1)).collect::<Vec<_>>(),
            "{what}: cold"
        );
        assert!(
            w.iter().zip(&report).all(|(w, r)| *w == (0, r.0, r.2)),
            "{what}: warm {w:?}, plain {report:?}"
        );
        assert!(store.bytes() >= bytes, "{what}: the store's bytes");

        // The octave: k doubled, the degrees one level down.
        let double = Wavenumber::new(2.0 * re, 2.0 * im).unwrap();
        let finer = [0, 0, 20, 14, 9, 6, 4];
        let mut octave = built(double, &finer, m2l, tolerance, &pool, Some(&store));
        let mut fresh = built(double, &finer, m2l, tolerance, &pool, None);
        let report = families(&octave);
        let shared: Vec<usize> = (3..finer.len())
            .filter(|&l| report[l].0 + report[l].1 > 0)
            .collect();
        assert!(!shared.is_empty(), "{what}: no family level from 3 at 2k");
        for &l in &shared {
            assert_eq!(report[l].0, 0, "{what}: level {l} at 2k: {report:?}");
        }
        let (a, b) = (pair_outputs(&mut octave), pair_outputs(&mut fresh));
        assert!(
            a.iter().zip(&b).all(|(x, y)| x.to_bits() == y.to_bits()),
            "{what}: the octave's pair bodies"
        );
    }
}

/// A store capped below one operator's tables (Helmholtz CH2.2c): the operator's table builds are
/// one store build, evicting at its end. Under Rotation with the diagonal form at 10⁻¹⁰ (the form
/// level by level, coarse first, then the RCR tables), at k doubled in a store capped at the bytes of
/// the operator at k (it fits) but below the operator at 2k, every family's parts per level are the
/// unbounded store's (CH2.2b3b's report §5 found none reused at such a cap) and the store fits its cap
/// after the build; warm under half the operator's bytes, the second operator builds exactly the
/// parts the store did not keep. Every pair body is the storeless operator's, bit for bit.
#[test]
fn a_capped_store_keeps_the_octave() {
    let pool = Arc::new(
        rayon::ThreadPoolBuilder::new()
            .num_threads(3)
            .build()
            .unwrap(),
    );
    let build = |k: Wavenumber, degrees: &[usize], store: Option<&Arc<TableStore<f64>>>| {
        let densities = Densities::new(k.kind(), ChargeKind::Complex, 1);
        HelmholtzOperator::unbuilt(
            k,
            densities,
            &domain(),
            degrees,
            false,
            8,
            DEFAULT_BLOCK_BUDGET,
        )
        .unwrap()
        .with_table_store_option(store.cloned())
        .with_m2l(HelmholtzM2l::Rotation, DENSE_BUDGET)
        .with_diagonal(HelmholtzDiagonal::Tolerance(1e-10))
        .with_diagonal_build(TransferBuild::Direct)
        .with_pool(Arc::clone(&pool))
        .build_tables()
    };
    // Per family (RCR, diagonal) and level, the parts built and reused.
    let parts = |op: &HelmholtzOperator<f64>| -> Vec<(usize, usize)> {
        [op.table_build(), op.diagonal_table_build()]
            .iter()
            .flat_map(|report| report.levels.iter().map(|l| (l.built, l.reused)))
            .collect()
    };
    let built =
        |op: &HelmholtzOperator<f64>| op.table_build().built() + op.diagonal_table_build().built();
    let (k, degrees) = (Wavenumber::new(30.0, 0.0).unwrap(), [0, 0, 14, 9, 6, 4]);
    let (double, finer) = (Wavenumber::new(60.0, 0.0).unwrap(), [0, 0, 20, 14, 9, 6, 4]);

    // The unbounded store: the octave's reuse, and the bytes of the operator at k.
    let full = Arc::new(TableStore::<f64>::unbounded());
    let first = build(k, &degrees, Some(&full));
    assert!(first.diagonal_classes(2).is_some() && first.diagonal_classes(3).is_some());
    assert_eq!(first.table_store_bytes(), Some(full.bytes()));
    let cap = full.bytes();
    let reference = build(double, &finer, Some(&full));
    assert!(full.bytes() > cap, "the operator at 2k exceeds the cap");
    assert!(reference.diagonal_table_build().levels[3].reused > 0);

    // The octave under the cap.
    let store = Arc::new(TableStore::<f64>::new(cap));
    let first = build(k, &degrees, Some(&store));
    assert_eq!(first.table_store_bytes(), Some(cap));
    let mut octave = build(double, &finer, Some(&store));
    assert_eq!(
        parts(&octave),
        parts(&reference),
        "the capped octave's parts"
    );
    assert_eq!(octave.table_store_bytes(), Some(store.bytes()));
    assert!(store.bytes() <= cap, "{} > {cap}", store.bytes());
    let mut fresh = build(double, &finer, None);
    assert_eq!(fresh.table_store_bytes(), None);
    let (a, b) = (pair_outputs(&mut octave), pair_outputs(&mut fresh));
    assert!(
        a.iter().zip(&b).all(|(x, y)| x.to_bits() == y.to_bits()),
        "the capped octave's pair bodies"
    );

    // Warm under half the operator's bytes.
    let alone = Arc::new(TableStore::<f64>::unbounded());
    let cold = build(k, &degrees, Some(&alone));
    assert_eq!(
        built(&cold),
        alone.entries(),
        "each distinct part built once"
    );
    let mut plain = build(k, &degrees, None);
    let expected = pair_outputs(&mut plain);
    let half = cap / 2;
    let store = Arc::new(TableStore::<f64>::new(half));
    let mut first = build(k, &degrees, Some(&store));
    assert_eq!(built(&first), built(&cold));
    assert!(store.bytes() <= half && store.entries() > 0);
    let kept = store.entries();
    let mut warm = build(k, &degrees, Some(&store));
    assert_eq!(
        built(&warm),
        built(&cold) - kept,
        "warm builds what the store dropped"
    );
    assert!(store.bytes() <= half);
    for (op, name) in [(&mut first, "first"), (&mut warm, "warm")] {
        let got = pair_outputs(op);
        assert!(
            got.iter()
                .zip(&expected)
                .all(|(x, y)| x.to_bits() == y.to_bits()),
            "{name}: the pair bodies under half the bytes"
        );
    }
}

/// `TableStores` (Helmholtz CH2.2a): one store per precision, each with the cap, shared by the
/// handle's clones and equal only to them.
#[test]
fn table_stores_hold_a_store_per_precision() {
    use tetraleaf_exec::helmholtz::TableStores;
    let stores = TableStores::new(1 << 20);
    assert_eq!(stores.of::<f32>().cap(), 1 << 20);
    assert_eq!(stores.of::<f64>().cap(), 1 << 20);
    let clone = stores.clone();
    assert!(Arc::ptr_eq(stores.of::<f32>(), clone.of::<f32>()));
    assert!(Arc::ptr_eq(stores.of::<f64>(), clone.of::<f64>()));
    assert_eq!(stores, clone);
    assert_ne!(stores, TableStores::new(1 << 20));
    // An f32 operator builds its tables in the f32 store, the f64 store untouched.
    let k = Wavenumber::new(30.0, 2.0).unwrap();
    let densities = Densities::new(k.kind(), ChargeKind::Complex, 1);
    let op = HelmholtzOperator::<f32>::unbuilt(
        k,
        densities,
        &domain(),
        &[0, 0, 8, 6],
        false,
        8,
        DEFAULT_BLOCK_BUDGET,
    )
    .unwrap()
    .with_table_store(Arc::clone(stores.of::<f32>()))
    .build_tables();
    assert!(op.table_build().built() > 0);
    assert!(stores.of::<f32>().entries() > 0);
    assert_eq!(stores.of::<f64>().entries(), 0);
}
