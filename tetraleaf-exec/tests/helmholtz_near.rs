//! The Helmholtz FMM's near rules on any number of ranks (Helmholtz CHA.8a, split from
//! `tests/helmholtz_fmm.rs`): its own executable, whose one test initialises MPI at
//! `Threading::Funneled`, over the scenarios and checks of `helmholtz_common/`.
//!
//! The V pairs between leaves as near pairs (Helmholtz CH4.0d2, `check_near_v`) on the cube with
//! rank 0 empty and the sphere, the W and X pairs as near pairs (Helmholtz CH4.0d3,
//! `check_near_wx`) on the clusters with separate targets and the sphere, and the V rule's price
//! per box on raised levels (Helmholtz CH4.3b2d, `check_v_raised`): each function's docs say what
//! it checks.
//!
//! The V rule after the plan (Helmholtz CH4.3b2b, `check_v_after_plan`): on the sphere at
//! kD = 30 (ε ≥ 10⁻⁶, no raised level) under the cost model's V rule, Auto with waves from degree
//! 0 and the time rule at named costs (the form taking the levels with waves with a dear pair; the
//! form dearer than the waves) and under Rotation, `VAfterPlan::RaisedLevels` raises nothing: the
//! M2L per level and the crossovers the setting off's, no second plan, its output bit for bit. Its
//! second plan on raised levels is `check_v_raised`'s; CH4.3b2b's `TakenLevels` and `AllLevels`
//! went at Helmholtz CHA.5b. The raised levels it leaves with no V pair take no waves' tables
//! (Helmholtz CH4.7a, `check_v_free_after_plan`).
//!
//! Every comparison is agreed by an all-reduce, so a failure fails every rank. Run by hand as
//! `helmholtz_fmm.rs`'s module docs say.

use std::time::{Duration, Instant};

use mpi::Threading;
use mpi::collective::SystemOperation;
use mpi::topology::SimpleCommunicator;
use mpi::traits::{Communicator, CommunicatorCollectives};
use tetraleaf_exec::fmm::OperatorKind;
use tetraleaf_exec::helmholtz::rules::{DIAGONAL_COSTS_NEON, V_COSTS_NEON, raised_crossover};
use tetraleaf_exec::helmholtz::{
    Degrees, DiagonalCosts, DipolePrices, DipolePricing, HelmholtzDiagonal, HelmholtzFmm,
    HelmholtzM2l, LeafVShape, PointsPerThread, SourceType, VAfterPlan, VNear, VRaisedPrice,
    WorkPerThread, WxNear,
};
use tetraleaf_octree::octree::KeyType;

#[allow(
    dead_code,
    reason = "shared by the four Helmholtz FMM executables, each using a part"
)]
mod helmholtz_common;
use helmholtz_common::checks::check_global_locals;
use helmholtz_common::*;

/// Costs under which the form takes every level with waves where a class passes (the waves and
/// RCR far dearer) with a pair far dearer than the V rule's per-pair constant of the waves (under
/// CH4.3b2b's `TakenLevels`, removed at CHA.5b, the crossover after the plan rose on those
/// levels).
const DEAR_FORM_PAIR: DiagonalCosts = DiagonalCosts {
    s2f: [0.0, 0.0],
    f2r: [0.0, 0.0],
    pair: [1e4, 0.0],
    rotation: [1e12, 1e12],
    plane_wave: [1e12, 1e12],
};

/// Costs under which every level keeps its waves (the form dearer still): on raised levels
/// `VAfterPlan::RaisedLevels` prices them by the waves' level cost over their pairs.
const DEARER_FORM: DiagonalCosts = DiagonalCosts {
    pair: [1e14, 1e14],
    ..DEAR_FORM_PAIR
};

/// The V rule after the plan (Helmholtz CH4.3b2b, CH4.3b2d; `HelmholtzTuning::v_after_plan`)
/// on `scenario`, a scenario without raised levels (ε ≥ 10⁻⁶), under the cost model's V rule:
/// `RaisedLevels` with Auto's waves from degree 0 and the time rule at [`DEAR_FORM_PAIR`] (the
/// form takes levels with waves) and at [`DEARER_FORM`] (the waves kept), and under Rotation,
/// names no level, so nothing rises: the M2L per level and the crossovers before the plan the
/// setting off's, the crossovers after it the same, no second plan, the setting off's output bit
/// for bit. And `VRaisedPrice::PerBox` counts nothing there, the per-pair price's output bit for
/// bit. The second plan on raised levels is [`check_v_raised`]'s. The V costs are named (NEON's),
/// so the plans do not depend on the machine class.
fn check_v_after_plan(scenario: &Scenario, comm: &SimpleCommunicator) {
    let inputs = &Inputs::new(scenario, 1, comm);
    let kind = scenario.charges;
    // NEON's V costs named, so that the plans (and the levels left with leaf pairs to raise)
    // are the same on every machine class: x86's waves' crossover is about 11 times NEON's,
    // and its first plan converts every leaf pair of the sphere's level 3.
    let base = default_builder(scenario).tune(|t| {
        t.near_v(VNear::CostModel)
            .v_raised_price(VRaisedPrice::PerPair)
            .v_costs(Some(V_COSTS_NEON))
    });
    let auto = base
        .clone()
        .tune(|t| t.m2l_plane_wave_min_degree(0))
        .diagonal(HelmholtzDiagonal::Auto);
    for (setting, off) in [
        (
            "the form taking the waves",
            auto.clone()
                .tune(|t| t.diagonal_costs(Some(DEAR_FORM_PAIR))),
        ),
        (
            "the waves kept",
            auto.clone().tune(|t| t.diagonal_costs(Some(DEARER_FORM))),
        ),
        ("Rotation", base.clone().m2l(HelmholtzM2l::Rotation)),
    ] {
        let choice = VAfterPlan::RaisedLevels;
        let what = format!(
            "{}, {setting}, the V rule after the plan {choice}",
            scenario.name
        );
        let (fmm_off, output_off) = run(&off, inputs, kind, comm);
        assert_eq!(fmm_off.report().v_after_plan(), VAfterPlan::Off, "{what}");
        assert!(
            !fmm_off.report().replanned() && fmm_off.report().v_crossovers_after_plan().is_none(),
            "{what}"
        );
        let nlevels = fmm_off.nlevels();
        let op = fmm_off.report().operator();
        let m2l_off: Vec<(HelmholtzM2l, Option<Vec<usize>>, bool)> = (0..nlevels)
            .map(|l| (op.m2l_on(l), op.diagonal_classes(l), op.taken_from_waves(l)))
            .collect();
        let planned = fmm_off.report().v_crossovers().to_vec();
        drop(fmm_off);

        let on = off.clone().tune(|t| t.v_after_plan(choice));
        let (fmm, output) = run(&on, inputs, kind, comm);
        assert_eq!(fmm.report().v_after_plan(), choice, "{what}");
        let op = fmm.report().operator();
        let m2l: Vec<(HelmholtzM2l, Option<Vec<usize>>, bool)> = (0..nlevels)
            .map(|l| (op.m2l_on(l), op.diagonal_classes(l), op.taken_from_waves(l)))
            .collect();
        assert_eq!(m2l, m2l_off, "{what}: the M2L per level");
        assert_eq!(
            fmm.report().v_crossovers(),
            &planned[..],
            "{what}: the crossovers before the plan"
        );
        // The scenario raises no level (ε ≥ 10⁻⁶), so `RaisedLevels` names none.
        let after = fmm
            .report()
            .v_crossovers_after_plan()
            .unwrap_or_else(|| panic!("{what}: no crossovers after the plan"))
            .to_vec();
        assert_eq!(after, planned, "{what}: a crossover rose");
        assert!(!fmm.report().replanned(), "{what}: a second plan");
        drop(fmm);
        assert_same(
            &format!("{what}: nothing raised"),
            &output,
            &output_off,
            comm,
        );
        if comm.rank() == 0 {
            println!("{what}: crossovers {planned:.0?}, nothing raised");
        }
    }
    // The per-box price (CH4.3b2d) without a raised level: nothing counted, one plan, the
    // per-pair price's output bit for bit.
    let what = format!("{}, the V rule's price per box", scenario.name);
    let kept = auto.clone().tune(|t| t.diagonal_costs(Some(DEARER_FORM)));
    let (_, output_pair) = run(&kept, inputs, kind, comm);
    let (fmm, output) = run(
        &kept.tune(|t| t.v_raised_price(VRaisedPrice::PerBox)),
        inputs,
        kind,
        comm,
    );
    assert!(
        fmm.report().raised_v_shapes().is_none() && !fmm.report().replanned(),
        "{what}: counted or planned again"
    );
    drop(fmm);
    assert_same(&what, &output, &output_pair, comm);
}

/// The raised levels that the V rule after the plan leaves with no V pair (Helmholtz CH4.7a,
/// `HelmholtzOperator::with_v_free_levels`) on `scenario` (a sphere at ε = 10⁻⁷ with raised levels
/// with waves), under [`check_v_raised`]'s settings with `VAfterPlan::RaisedLevels` and the time
/// rule's waves dear per box ([`DEAR_WAVES_BOX`]), so that the rule after the plan converts every V
/// pair of each raised level while the plan before it, priced per pair, keeps some: a second plan;
/// the M2L and degree per level the rule off's; on each raised level whose second plan holds no V
/// pair (at least one) no waves' tables (`plane_wave_table_build`) on any rank, where the rule off
/// builds them; the test hook (`m2l_tables_everywhere`) builds them there and gives the same output
/// bit for bit; the errors within `NEAR_ERROR_BOUND` of the rule off's (the pairs converted are
/// exact); 2 threads and the one-rank FMM bit for bit.
fn check_v_free_after_plan(scenario: &Scenario, comm: &SimpleCommunicator) {
    let inputs = &Inputs::new(scenario, 1, comm);
    let kind = scenario.charges;
    let what = format!(
        "{}, the levels the V rule after the plan empties",
        scenario.name
    );
    let sum = |x: u64| {
        let mut total = 0u64;
        comm.all_reduce_into(&x, &mut total, SystemOperation::sum());
        total
    };
    let base = default_builder(scenario)
        .max_points_per_leaf(128)
        .tune(|t| {
            t.near_v(VNear::CostModel)
                .v_raised_price(VRaisedPrice::PerPair)
                .v_costs(Some(V_COSTS_NEON))
                .diagonal_costs(Some(DEAR_WAVES_BOX))
                .m2l_plane_wave_min_degree(0)
        });
    // Under `NodeTables::Auto` (`PerNode` on multi-rank nodes), only the node leader reports
    // non-zero `LevelBuild::bytes`; reduce all levels unconditionally across ranks before any
    // short-circuiting predicate so every rank executes the same collective.
    let built_levels = |fmm: &HelmholtzFmm<'_, f64>, nlevels: usize| {
        let local: Vec<u64> = (0..nlevels)
            .map(|l| {
                fmm.report()
                    .operator()
                    .plane_wave_table_build()
                    .levels
                    .get(l)
                    .map_or(0, |b| b.bytes as u64)
            })
            .collect();
        let mut max_bytes = vec![0u64; nlevels];
        comm.all_reduce_into(&local[..], &mut max_bytes[..], SystemOperation::max());
        max_bytes.into_iter().map(|b| b > 0).collect::<Vec<_>>()
    };
    let (off, output_off) = run(&base, inputs, kind, comm);
    let nlevels = off.nlevels();
    let m2l_off: Vec<(HelmholtzM2l, usize)> = (0..nlevels)
        .map(|l| {
            (
                off.report().operator().m2l_on(l),
                off.report().operator().degree(l),
            )
        })
        .collect();
    let pairs_off: Vec<u64> = (0..nlevels)
        .map(|l| sum(off.plan().level(l).v().len() as u64))
        .collect();
    let built_off = built_levels(&off, nlevels);
    drop(off);
    let errors_off = errors(scenario, inputs, &output_off, 0, comm);

    let on = base
        .clone()
        .tune(|t| t.v_after_plan(VAfterPlan::RaisedLevels));
    let (fmm, output) = run(&on, inputs, kind, comm);
    assert!(fmm.report().replanned(), "{what}: no second plan");
    let m2l: Vec<(HelmholtzM2l, usize)> = (0..nlevels)
        .map(|l| {
            (
                fmm.report().operator().m2l_on(l),
                fmm.report().operator().degree(l),
            )
        })
        .collect();
    assert_eq!(m2l, m2l_off, "{what}: the M2L and degree per level");
    let pairs: Vec<u64> = (0..nlevels)
        .map(|l| sum(fmm.plan().level(l).v().len() as u64))
        .collect();
    let emptied: Vec<bool> = (0..nlevels)
        .map(|l| m2l[l].0 == HelmholtzM2l::PlaneWave && pairs_off[l] > 0 && pairs[l] == 0)
        .collect();
    assert!(
        emptied.contains(&true),
        "{what}: no level emptied (V pairs {pairs_off:?} → {pairs:?}, M2L {m2l:?})"
    );
    let built_on = built_levels(&fmm, nlevels);
    let ok = (0..nlevels).all(|l| !emptied[l] || (built_off[l] && !built_on[l]));
    assert!(
        everywhere(ok, comm),
        "{what}: waves' tables on an emptied level, or none without the rule ({emptied:?})"
    );
    // No quadrature for an emptied level in the build (Helmholtz CH4.7b1a): neither CH8.5's
    // left-out count nor, on several ranks, the assigned `Global` locals' weights count its waves.
    let counted = fmm.report().operator().counted_wave_levels();
    let ok = (0..nlevels).all(|l| !emptied[l] || !counted[l]);
    assert!(
        everywhere(ok, comm),
        "{what}: the build counted an emptied level's waves ({counted:?}, emptied {emptied:?})"
    );
    let assignees = |fmm: &HelmholtzFmm<'_, f64>| -> Vec<Vec<(u32, u32)>> {
        (0..nlevels)
            .map(|l| fmm.plan().global_assignees(l).to_vec())
            .collect()
    };
    let assigned = assignees(&fmm);
    let errors = errors(scenario, inputs, &output, 0, comm);
    assert!(
        errors.0 <= NEAR_ERROR_BOUND * errors_off.0 && errors.1 <= NEAR_ERROR_BOUND * errors_off.1,
        "{what}: errors {errors:?} against the rule off's {errors_off:?}"
    );
    let hook = on.clone().tune(|t| t.m2l_tables_everywhere(true));
    let (hooked, everywhere_output) = run(&hook, inputs, kind, comm);
    let built_hooked = built_levels(&hooked, nlevels);
    let ok = (0..nlevels).all(|l| !emptied[l] || built_hooked[l]);
    assert!(everywhere(ok, comm), "{what}: the hook left the waves out");
    // The hook counts every level's waves: the assignment it weighs is the same, and the counts
    // a report asks for later are its counts.
    let ok = assignees(&hooked) == assigned;
    assert!(
        everywhere(ok, comm),
        "{what}: the assigned `Global` locals differ from the hook's"
    );
    let waves: Vec<usize> = (0..nlevels)
        .map(|l| fmm.report().operator().plane_wave_waves(l))
        .collect();
    let hooked_waves: Vec<usize> = (0..nlevels)
        .map(|l| hooked.report().operator().plane_wave_waves(l))
        .collect();
    let counted = fmm.report().operator().counted_wave_levels();
    let ok = waves == hooked_waves && (0..nlevels).all(|l| !emptied[l] || counted[l]);
    assert!(
        everywhere(ok, comm),
        "{what}: the waves counted on demand {waves:?} against the hook's {hooked_waves:?} \
         (counted {counted:?})"
    );
    let ok =
        fmm.report().operator().level_work(false) == hooked.report().operator().level_work(false);
    assert!(
        everywhere(ok, comm),
        "{what}: the level work against the hook's"
    );
    drop((fmm, hooked));
    assert_same(
        &format!("{what}: the hook"),
        &everywhere_output,
        &output,
        comm,
    );
    let (_, threaded) = run(&on.clone().threads(2), inputs, kind, comm);
    assert_same(&format!("{what}, 2 threads"), &threaded, &output, comm);
    check_one_rank(&what, &on, inputs, kind, &output, comm);
    if comm.rank() == 0 {
        println!(
            "{what}: V pairs per level {pairs_off:?} → {pairs:?}, emptied {emptied:?}; φ {:.3e} \
             against {:.3e}, ∇φ {:.3e} against {:.3e}",
            errors.0, errors_off.0, errors.1, errors_off.1
        );
    }
}

/// NEON's time-rule costs with the waves dear per box: the V rule after the plan, which prices a
/// raised level's pair by the waves per box over its pairs, converts every pair of it; the rule
/// before the plan prices pairs by the V costs and keeps some (Helmholtz CH4.7a).
const DEAR_WAVES_BOX: DiagonalCosts = DiagonalCosts {
    plane_wave: [1e12, 1e12],
    ..DIAGONAL_COSTS_NEON
};

/// The scenario of [`check_v_raised`]: 3,000 points on the sphere at kD = 30 under the leaf
/// rule at ε = 10⁻⁷ (level 3's leaves hold about 18 points, so that NEON's per-pair crossover
/// keeps some of their V pairs),
/// whose levels with waves run at p_w = 28 above the degrees given, with V pairs between
/// leaves.
fn raised_v_scenario() -> Scenario {
    Scenario {
        name: "sphere, kD = 30, ε = 1e-7, complex charges, gradients",
        n: (3000, None),
        degrees: Degrees::Tolerance(1e-7),
        bound: ERROR_FACTOR * 1e-7,
        ..sphere_scenario()
    }
}

/// The pool before the plan under a work cap (Helmholtz CH4.7b2d1, `HelmholtzTuning::work_per_thread`)
/// on `scenario` (raised levels with waves, priced per box: `near_prices` runs the V shapes per leaf on
/// the points cap's pool, built after step 2) at 4 threads asked for: the work cap's count replaces
/// the points cap's pool where they differ (4 by points, 1 by work; 1 by points, 4 by work) and keeps
/// it where they agree (4 and 4); every output bit for bit the uncapped build's, and the one-rank
/// FMM's. On every rank or none.
fn check_early_pool(scenario: &Scenario, comm: &SimpleCommunicator) {
    let inputs = &Inputs::new(scenario, 1, comm);
    let kind = scenario.charges;
    let what = format!("{}, the early pool under a work cap", scenario.name);
    let builder = |points, work| {
        default_builder(scenario)
            .max_points_per_leaf(128)
            .threads(4)
            .tune(|t| {
                t.near_v(VNear::CostModel)
                    .v_raised_price(VRaisedPrice::PerBox)
                    .v_costs(Some(V_COSTS_NEON))
                    .diagonal_costs(Some(DIAGONAL_COSTS_NEON))
                    .m2l_plane_wave_min_degree(0)
                    .points_per_thread(points)
                    .work_per_thread(work)
            })
    };
    let (off, reference) = run(
        &builder(PointsPerThread::Off, WorkPerThread::Off),
        inputs,
        kind,
        comm,
    );
    assert!(
        off.report().raised_v_shapes().is_some(),
        "{what}: no raised level priced per box"
    );
    drop(off);
    let (probe, _) = run(
        &builder(PointsPerThread::Off, WorkPerThread::Seconds(1e-12)),
        inputs,
        kind,
        comm,
    );
    let work = probe
        .report()
        .pool_work()
        .expect("a work cap reports its work");
    drop(probe);
    let mut lines = Vec::new();
    for (label, points, w, want) in [
        (
            "4 by points, 1 by work",
            PointsPerThread::Points(1),
            work * 2.0,
            1,
        ),
        (
            "1 by points, 4 by work",
            PointsPerThread::Points(usize::MAX),
            work / 100.0,
            4,
        ),
        (
            "4 by points, 4 by work",
            PointsPerThread::Points(1),
            work / 100.0,
            4,
        ),
    ] {
        let label = &format!("{what}: {label}");
        let (fmm, output) = run(
            &builder(points, WorkPerThread::Seconds(w)),
            inputs,
            kind,
            comm,
        );
        let threads = fmm.report().threads();
        assert!(
            everywhere(threads == want, comm),
            "{label}: {threads} threads, {want} wanted"
        );
        drop(fmm);
        assert_same(label, &output, &reference, comm);
        lines.push(format!("{label}: {threads} threads"));
    }
    check_one_rank(
        &what,
        &builder(
            PointsPerThread::Points(1),
            WorkPerThread::Seconds(work * 2.0),
        ),
        inputs,
        kind,
        &reference,
        comm,
    );
    if comm.rank() == 0 {
        for line in lines {
            println!("{line} on {} ranks", comm.size());
        }
    }
}

/// The V rule's price on raised levels (Helmholtz CH4.3b2d, `VRaisedPrice`) on `scenario`, under
/// Auto with waves from degree 0, the empty-box rule and NEON's V and time-rule costs named (so
/// that the plans are the same on every machine class):
/// - the counts before the plan against the plan: the computed local leaves with a V row and
///   their entries on each raised level of `PerPair`'s plan (what the per-pair crossover
///   leaves), summed over the ranks;
/// - `PerBox` against `PerPair`: the M2L per level unchanged; the crossovers the higher of the
///   per-pair one and `raised_crossover` of the counts exactly on the raised levels with entries,
///   unchanged elsewhere, raised on some level; V pairs per level at most and conversions at
///   least `PerPair`'s; one plan; the errors within `NEAR_ERROR_BOUND`; 2 threads and on P
///   ranks the one-rank FMM bit for bit;
/// - under Rotation (no waves) `PerBox` counts nothing and is `PerPair`'s output bit for bit;
/// - `VAfterPlan::RaisedLevels` (CH4.3b2d's trusted measure) under `PerPair`: the crossovers
///   before the plan and the M2L per level `PerPair`'s; raised exactly the raised levels with
///   waves and V pairs between leaves, none fallen, a second plan; V pairs per level at most and
///   conversions and near interactions at least `PerPair`'s; the errors within
///   `NEAR_ERROR_BOUND`; 2 threads and the one-rank FMM bit for bit.
fn check_v_raised(scenario: &Scenario, comm: &SimpleCommunicator) {
    let inputs = &Inputs::new(scenario, 1, comm);
    let kind = scenario.charges;
    let sum = |x: u64| {
        let mut total = 0u64;
        comm.all_reduce_into(&x, &mut total, SystemOperation::sum());
        total
    };
    // Leaves of up to 128 points, so that the per-pair crossover leaves leaf pairs to convert.
    let base = default_builder(scenario)
        .max_points_per_leaf(128)
        .tune(|t| {
            t.near_v(VNear::CostModel)
                .v_raised_price(VRaisedPrice::PerPair)
                .v_costs(Some(V_COSTS_NEON))
                .diagonal_costs(Some(DIAGONAL_COSTS_NEON))
                .m2l_plane_wave_min_degree(0)
        });
    // The degrees given: Rotation's (no waves, nothing raised).
    let (rotation, rotation_output) = run(
        &base.clone().m2l(HelmholtzM2l::Rotation),
        inputs,
        kind,
        comm,
    );
    let nlevels = rotation.nlevels();
    let given: Vec<usize> = (0..nlevels)
        .map(|l| rotation.report().operator().degree(l))
        .collect();
    drop(rotation);
    let (rotation_box, output) = run(
        &base
            .clone()
            .m2l(HelmholtzM2l::Rotation)
            .tune(|t| t.v_raised_price(VRaisedPrice::PerBox)),
        inputs,
        kind,
        comm,
    );
    assert!(
        rotation_box.report().raised_v_shapes().is_none(),
        "{}: Rotation counted",
        scenario.name
    );
    drop(rotation_box);
    assert_same(
        &format!("{}: Rotation, PerBox", scenario.name),
        &output,
        &rotation_output,
        comm,
    );

    let what = format!("{}, the V rule's price per box", scenario.name);
    let (fmm_pair, output_pair) = run(&base, inputs, kind, comm);
    assert_eq!(
        fmm_pair.report().v_raised_price(),
        VRaisedPrice::PerPair,
        "{what}"
    );
    assert!(fmm_pair.report().raised_v_shapes().is_none(), "{what}");
    let op = fmm_pair.report().operator();
    let m2l_pair: Vec<(HelmholtzM2l, usize)> =
        (0..nlevels).map(|l| (op.m2l_on(l), op.degree(l))).collect();
    let raised: Vec<bool> = (0..nlevels)
        .map(|l| m2l_pair[l].0 == HelmholtzM2l::PlaneWave && m2l_pair[l].1 > given[l])
        .collect();
    assert!(raised.contains(&true), "{what}: no raised level");
    let pairs_pair: Vec<u64> = (0..nlevels)
        .map(|l| sum(fmm_pair.plan().level(l).v().len() as u64))
        .collect();
    let converted_pair = sum(fmm_pair.plan().near_pairs().v_converted as u64);
    let interactions_pair = sum(fmm_pair.report().near_interactions().iter().sum());
    let crossovers_pair = fmm_pair.report().v_crossovers().to_vec();
    // The counts against the per-pair plan's own V rows: per level its computed local leaves
    // with a V entry left, and those entries.
    let plan = fmm_pair.plan();
    let index = plan.index();
    let counted: Vec<LeafVShape> = (0..nlevels)
        .map(|l| {
            let v = plan.level(l).v();
            let rows: Vec<u64> = (0..v.nrows())
                .filter(|&t| plan.computes(l, t) && index.kind(l, t) == KeyType::LocalLeaf)
                .map(|t| v.row(t).0.len() as u64)
                .filter(|&n| n > 0)
                .collect();
            LeafVShape {
                leaves: sum(rows.len() as u64),
                pairs: sum(rows.iter().sum()),
            }
        })
        .collect();
    drop(fmm_pair);
    let errors_pair = errors(scenario, inputs, &output_pair, 0, comm);

    let on = base
        .clone()
        .tune(|t| t.v_raised_price(VRaisedPrice::PerBox));
    let (fmm, output) = run(&on, inputs, kind, comm);
    assert_eq!(
        fmm.report().v_raised_price(),
        VRaisedPrice::PerBox,
        "{what}"
    );
    assert!(!fmm.report().replanned(), "{what}: a second plan");
    let op = fmm.report().operator();
    let m2l: Vec<(HelmholtzM2l, usize)> =
        (0..nlevels).map(|l| (op.m2l_on(l), op.degree(l))).collect();
    assert_eq!(m2l, m2l_pair, "{what}: the M2L and degree per level");
    let shapes = fmm
        .report()
        .raised_v_shapes()
        .unwrap_or_else(|| panic!("{what}: nothing counted"))
        .to_vec();
    for l in 0..nlevels {
        let want = if raised[l] {
            counted[l]
        } else {
            LeafVShape::default()
        };
        assert_eq!(
            shapes[l], want,
            "{what}: level {l}'s counts against the plan"
        );
    }
    let crossovers = fmm.report().v_crossovers().to_vec();
    for l in 0..nlevels {
        let want = if raised[l] && shapes[l].pairs > 0 {
            crossovers_pair[l].max(raised_crossover(
                &V_COSTS_NEON,
                &DIAGONAL_COSTS_NEON,
                m2l[l].1,
                shapes[l],
                scenario.gradients,
            ))
        } else {
            crossovers_pair[l]
        };
        assert!(
            (crossovers[l] - want).abs() <= 1e-12 * want.max(1.0),
            "{what}: level {l}'s crossover {} against {want}",
            crossovers[l]
        );
    }
    assert!(
        crossovers.iter().zip(&crossovers_pair).any(|(a, b)| a > b),
        "{what}: no crossover rose ({crossovers_pair:?} → {crossovers:?})"
    );
    let pairs: Vec<u64> = (0..nlevels)
        .map(|l| sum(fmm.plan().level(l).v().len() as u64))
        .collect();
    assert!(
        pairs.iter().zip(&pairs_pair).all(|(a, b)| a <= b),
        "{what}: V pairs per level {pairs:?} against {pairs_pair:?}"
    );
    let converted = sum(fmm.plan().near_pairs().v_converted as u64);
    assert!(
        converted > converted_pair,
        "{what}: {converted} converted against {converted_pair}; counts {shapes:?}; \
         crossovers {crossovers_pair:.0?} → {crossovers:.0?}; V pairs {pairs_pair:?} → {pairs:?}; \
         raised {raised:?}"
    );
    drop(fmm);
    let errors = errors(scenario, inputs, &output, 0, comm);
    if comm.rank() == 0 {
        println!(
            "{what}: counts {shapes:?}; crossovers {crossovers_pair:.0?} → {crossovers:.0?}; V \
             pairs per level {pairs_pair:?} → {pairs:?}; converted {converted_pair} → \
             {converted}; φ {:.3e} against {:.3e}, ∇φ {:.3e} against {:.3e}",
            errors.0, errors_pair.0, errors.1, errors_pair.1
        );
    }
    assert!(
        errors.0 <= NEAR_ERROR_BOUND * errors_pair.0
            && errors.1 <= NEAR_ERROR_BOUND * errors_pair.1,
        "{what}: errors {errors:?} against PerPair's {errors_pair:?}"
    );
    // The counts on the pool (chunks of leaves) the serial counts.
    let (fmm, threaded) = run(&on.clone().threads(2), inputs, kind, comm);
    assert_eq!(
        fmm.report().raised_v_shapes(),
        Some(&shapes[..]),
        "{what}, 2 threads: the counts"
    );
    drop(fmm);
    assert_same(&format!("{what}, 2 threads"), &threaded, &output, comm);
    check_one_rank(&what, &on, inputs, kind, &output, comm);

    // The trusted measure: the second plan on the raised levels that keep their waves.
    let what = format!(
        "{}, the V rule after the plan on raised levels",
        scenario.name
    );
    let trusted = base
        .clone()
        .tune(|t| t.v_after_plan(VAfterPlan::RaisedLevels));
    let (fmm, output) = run(&trusted, inputs, kind, comm);
    // The first plan's crossovers and the operator's M2L per level: `PerPair`'s (Helmholtz
    // CHA.5b moved these assertions here from `check_v_after_plan`'s removed `AllLevels` cases).
    assert_eq!(
        fmm.report().v_crossovers(),
        &crossovers_pair[..],
        "{what}: before"
    );
    let op = fmm.report().operator();
    let m2l_after: Vec<(HelmholtzM2l, usize)> =
        (0..nlevels).map(|l| (op.m2l_on(l), op.degree(l))).collect();
    assert_eq!(m2l_after, m2l_pair, "{what}: the M2L and degree per level");
    let after = fmm
        .report()
        .v_crossovers_after_plan()
        .unwrap_or_else(|| panic!("{what}: no crossovers after the plan"))
        .to_vec();
    let leaf_pairs_named: Vec<bool> = (0..nlevels)
        .map(|l| raised[l] && counted[l].pairs > 0)
        .collect();
    let rose: Vec<bool> = after
        .iter()
        .zip(&crossovers_pair)
        .map(|(a, p)| a > p)
        .collect();
    // A raised level rises where its first plan kept a V pair between leaves: on this tree
    // every raised level with entries left.
    assert_eq!(
        rose, leaf_pairs_named,
        "{what}: {crossovers_pair:?} → {after:?}"
    );
    assert!(fmm.report().replanned(), "{what}: no second plan");
    assert!(
        after.iter().zip(&crossovers_pair).all(|(a, p)| a >= p),
        "{what}: a crossover fell: {crossovers_pair:?} → {after:?}"
    );
    // The second plan's V lists within the first plan's (the operator's buffers hold), and at
    // least its conversions.
    let pairs_after: Vec<u64> = (0..nlevels)
        .map(|l| sum(fmm.plan().level(l).v().len() as u64))
        .collect();
    assert!(
        pairs_after.iter().zip(&pairs_pair).all(|(a, b)| a <= b),
        "{what}: V pairs per level {pairs_after:?} against {pairs_pair:?}"
    );
    let converted_after = sum(fmm.plan().near_pairs().v_converted as u64);
    let interactions_after = sum(fmm.report().near_interactions().iter().sum());
    assert!(
        converted_after >= converted_pair && interactions_after >= interactions_pair,
        "{what}: {converted_after} converted and {interactions_after} near interactions against \
         {converted_pair} and {interactions_pair}"
    );
    // The per-box price before the plan counts what the per-pair plan leaves, so where a
    // raised level's boxes with a V row are leaves (on this tree), it is the trusted measure's
    // crossover after the plan.
    for l in (0..nlevels).filter(|&l| leaf_pairs_named[l]) {
        assert!(
            (after[l] - crossovers[l]).abs() <= 1e-9 * after[l],
            "{what}: level {l}: after the plan {} against {} per box before it",
            after[l],
            crossovers[l]
        );
    }
    drop(fmm);
    let errors_after = helmholtz_common::errors(scenario, inputs, &output, 0, comm);
    if comm.rank() == 0 {
        println!(
            "{what}: crossovers {crossovers_pair:.0?} → {after:.0?}; V pairs per level \
             {pairs_pair:?} → {pairs_after:?}; converted {converted_pair} → {converted_after}"
        );
    }
    assert!(
        errors_after.0 <= NEAR_ERROR_BOUND * errors_pair.0
            && errors_after.1 <= NEAR_ERROR_BOUND * errors_pair.1,
        "{what}: errors {errors_after:?} against PerPair's {errors_pair:?}"
    );
    let (_, threaded) = run(&trusted.clone().threads(2), inputs, kind, comm);
    assert_same(&format!("{what}, 2 threads"), &threaded, &output, comm);
    check_one_rank(&what, &trusted, inputs, kind, &output, comm);
}

/// The V pairs between leaves as near pairs (Helmholtz CH4.0d2;
/// `HelmholtzTuning::near_v`), under Rotation, PlaneWave (whose levels with waves decide
/// per parent and source: converted alone, a pair's source would still reach its target
/// through the parent's waves), the default and Auto with waves from degree 0, at a
/// crossover of n_s n_t
/// that converts some pairs and keeps others and at one that converts every V pair between
/// leaves, and with the cost model's crossovers: the errors against the direct sum within
/// [`NEAR_ERROR_BOUND`] of the rule off's,
/// 2 threads the one-thread output bit for bit, on P ranks the one-rank FMM's of the same
/// rule bit for bit, and the ghost leaves' points received at least the rule off's. A
/// crossover of 0 converts nothing: the rule off's output bit for bit. Returns the V pairs
/// between leaves offered and converted at the middle crossover under Rotation, the source
/// points received beyond the rule off's, and the V pairs offered and converted under
/// PlaneWave, over every rank.
fn check_near_v(scenario: &Scenario, crossover: f64, comm: &SimpleCommunicator) -> [usize; 5] {
    let inputs = Inputs::new(scenario, 1, comm);
    let kind = scenario.charges;
    let mut totals = [0usize; 5];
    for (setting, off) in [
        ("Rotation", builder(scenario)),
        (
            "PlaneWave",
            default_builder(scenario).m2l(HelmholtzM2l::PlaneWave),
        ),
        ("the default", default_builder(scenario)),
        // Auto with waves from degree 0, so that Auto's levels with waves (predicted before
        // the plan, asserted against the operator's) take part at ε = 10⁻³.
        (
            "Auto with waves",
            default_builder(scenario).tune(|t| t.m2l_plane_wave_min_degree(0)),
        ),
    ] {
        let (fmm_off, output_off) = run(&off, &inputs, kind, comm);
        assert_eq!(
            fmm_off.report().near_v(),
            VNear::Off,
            "the rule off as named"
        );
        if setting == "Auto with waves" || setting == "PlaneWave" {
            let waves = (0..fmm_off.nlevels()).any(|l| {
                fmm_off
                    .report()
                    .operator()
                    .plane_wave_precision(l)
                    .is_some()
            });
            assert!(waves, "{}, {setting}: a level with waves", scenario.name);
        }
        let (phi_off, grad_off) = errors(scenario, &inputs, &output_off, 0, comm);
        let received_off = fmm_off.report().source_points_exchanged().1;
        let interactions = |fmm: &HelmholtzFmm<'_, f64>| {
            let local: u64 = fmm.report().near_interactions().iter().sum();
            let mut total = 0u64;
            comm.all_reduce_into(&local, &mut total, SystemOperation::sum());
            total
        };
        let interactions_off = interactions(&fmm_off);
        drop(fmm_off);

        let name = &format!("{}, V pairs at 0, {setting}", scenario.name);
        let (fmm, output) = run(
            &off.clone().tune(|t| t.near_v(VNear::Crossover(0.0))),
            &inputs,
            kind,
            comm,
        );
        assert_eq!(fmm.plan().near_pairs().v_converted, 0, "{name}");
        assert_same(name, &output, &output_off, comm);
        drop(fmm);

        let choices = [
            VNear::Crossover(crossover),
            VNear::Crossover(f64::INFINITY),
            VNear::CostModel,
        ];
        for choice in choices {
            let name = &format!("{}, V pairs {choice}, {setting}", scenario.name);
            let on = off.clone().tune(|t| t.near_v(choice));
            let (fmm, output) = run(&on, &inputs, kind, comm);
            assert_eq!(fmm.report().near_v(), choice, "{name}");
            let pairs = fmm.plan().near_pairs();
            let (offered, converted) = (pairs.v_leaf_pairs, pairs.v_converted);
            if choice == VNear::Crossover(f64::INFINITY) {
                assert_eq!(converted, offered, "{name}: every V pair between leaves");
            }
            assert_eq!(
                pairs.w_converted + pairs.x_converted,
                0,
                "{name}: V pairs only"
            );
            let (phi, grad) = errors(scenario, &inputs, &output, 0, comm);
            if comm.rank() == 0 {
                println!(
                    "{name}: relative L2 φ {phi:.3e} (off {phi_off:.3e}), ∇φ {grad:.3e} \
                     (off {grad_off:.3e})"
                );
            }
            assert!(
                phi <= NEAR_ERROR_BOUND * phi_off && grad <= NEAR_ERROR_BOUND * grad_off,
                "{name}: φ {phi:.3e}, ∇φ {grad:.3e} against the rule off's {phi_off:.3e}, \
                 {grad_off:.3e}"
            );
            // The P2P level calls timed per level (CH4.0d2): an entry on every level with
            // near rows.
            let times = level_times(&fmm, OperatorKind::P2p);
            let ok = times.len() == fmm.nlevels()
                && (0..fmm.nlevels()).all(|level| {
                    fmm.plan().level(level).near().nrows() == 0 || times[level] > Duration::ZERO
                });
            assert!(everywhere(ok, comm), "{name}: P2P times {times:?}");
            // The near interactions grow by n_s n_t per converted pair (summed over the
            // ranks, so the verdict is the same on every rank).
            let more = interactions(&fmm);
            assert!(
                more >= interactions_off,
                "{name}: {more} near interactions, the rule off {interactions_off}"
            );
            let received = fmm.report().source_points_exchanged().1;
            assert!(
                everywhere(received >= received_off, comm),
                "{name}: fewer ghost points than the rule off's"
            );
            let (_, threaded) = run(&on.clone().threads(2), &inputs, kind, comm);
            assert_same(&format!("{name}: 2 threads"), &threaded, &output, comm);
            check_one_rank(name, &on, &inputs, kind, &output, comm);
            if setting == "Rotation" && choice == VNear::Crossover(crossover) {
                let local = [offered, converted, received - received_off];
                comm.all_reduce_into(&local[..], &mut totals[..3], SystemOperation::sum());
            }
            if setting == "PlaneWave" && choice == VNear::Crossover(crossover) {
                let local = [offered, converted];
                comm.all_reduce_into(&local[..], &mut totals[3..], SystemOperation::sum());
            }
        }
    }
    if comm.rank() == 0 {
        println!(
            "{}, V pairs below {crossover}: {} of {} converted, {} more source points received; \
             under PlaneWave (by parent and source on the levels with waves) {} of {}",
            scenario.name, totals[1], totals[0], totals[2], totals[4], totals[3]
        );
    }
    totals
}

/// The W and X pairs between leaves as near pairs (Helmholtz CH4.0d3;
/// `HelmholtzTuning::near_wx`), under Rotation and the default, at crossovers that
/// convert some pairs and keep others, at ∞ (every W and X pair between leaves), by the cost
/// model, and by the cost model with the V rule's: the errors against the direct sum within
/// [`NEAR_ERROR_BOUND`] of the rule off's, 2 threads the one-thread output bit for bit, on P
/// ranks the one-rank FMM's of the same rule bit for bit, and the P2L and M2P interactions at
/// most the rule off's. Crossovers of 0 convert nothing: the rule off's output bit for bit.
/// Returns the W pairs between leaves offered and converted and the X pairs offered and
/// converted at the middle crossover under Rotation, over every rank.
fn check_near_wx(scenario: &Scenario, crossover: f64, comm: &SimpleCommunicator) -> [usize; 4] {
    let inputs = Inputs::new(scenario, 1, comm);
    let kind = scenario.charges;
    let mut totals = [0usize; 4];
    let far = |fmm: &HelmholtzFmm<'_, f64>| {
        let local: Vec<u64> = fmm
            .report()
            .far_interactions()
            .iter()
            .flatten()
            .copied()
            .collect();
        let mut summed = vec![0u64; local.len()];
        comm.all_reduce_into(&local[..], &mut summed[..], SystemOperation::sum());
        summed.iter().sum::<u64>()
    };
    for (setting, off) in [
        ("Rotation", builder(scenario)),
        ("the default", default_builder(scenario)),
    ] {
        let (fmm_off, output_off) = run(&off, &inputs, kind, comm);
        assert_eq!(
            fmm_off.report().near_wx(),
            WxNear::Off,
            "the rule off as named"
        );
        let (phi_off, grad_off) = errors(scenario, &inputs, &output_off, 0, comm);
        let far_off = far(&fmm_off);
        drop(fmm_off);

        let name = &format!("{}, W and X pairs at 0, {setting}", scenario.name);
        let zero = WxNear::Crossovers { w: 0.0, x: 0.0 };
        let (fmm, output) = run(&off.clone().tune(|t| t.near_wx(zero)), &inputs, kind, comm);
        let pairs = fmm.plan().near_pairs();
        assert_eq!(pairs.w_converted + pairs.x_converted, 0, "{name}");
        assert_same(name, &output, &output_off, comm);
        drop(fmm);

        let choices = [
            (
                WxNear::Crossovers {
                    w: crossover,
                    x: crossover,
                },
                VNear::Off,
            ),
            (
                WxNear::Crossovers {
                    w: f64::INFINITY,
                    x: f64::INFINITY,
                },
                VNear::Off,
            ),
            (WxNear::CostModel, VNear::Off),
            (WxNear::CostModel, VNear::CostModel),
        ];
        for (choice, near_v) in choices {
            let name = &format!(
                "{}, W and X pairs {choice}, V {near_v}, {setting}",
                scenario.name
            );
            let on = off.clone().tune(|t| t.near_wx(choice).near_v(near_v));
            let (fmm, output) = run(&on, &inputs, kind, comm);
            assert_eq!(fmm.report().near_wx(), choice, "{name}");
            let pairs = fmm.plan().near_pairs();
            if matches!(choice, WxNear::Crossovers { w, .. } if w == f64::INFINITY) {
                assert_eq!(
                    pairs.w_converted, pairs.w_leaf_pairs,
                    "{name}: every W pair"
                );
                assert_eq!(
                    pairs.x_converted, pairs.x_leaf_pairs,
                    "{name}: every X pair"
                );
            }
            if near_v == VNear::Off {
                assert_eq!(pairs.v_converted, 0, "{name}: W and X pairs only");
            }
            let (phi, grad) = errors(scenario, &inputs, &output, 0, comm);
            if comm.rank() == 0 {
                println!(
                    "{name}: relative L2 φ {phi:.3e} (off {phi_off:.3e}), ∇φ {grad:.3e} \
                     (off {grad_off:.3e})"
                );
            }
            assert!(
                phi <= NEAR_ERROR_BOUND * phi_off && grad <= NEAR_ERROR_BOUND * grad_off,
                "{name}: φ {phi:.3e}, ∇φ {grad:.3e} against the rule off's {phi_off:.3e}, \
                 {grad_off:.3e}"
            );
            let far_on = far(&fmm);
            assert!(
                far_on <= far_off,
                "{name}: {far_on} P2L and M2P interactions, off {far_off}"
            );
            let (_, threaded) = run(&on.clone().threads(2), &inputs, kind, comm);
            assert_same(&format!("{name}: 2 threads"), &threaded, &output, comm);
            check_one_rank(name, &on, &inputs, kind, &output, comm);
            if setting == "Rotation"
                && choice
                    == (WxNear::Crossovers {
                        w: crossover,
                        x: crossover,
                    })
            {
                let local = [
                    pairs.w_leaf_pairs,
                    pairs.w_converted,
                    pairs.x_leaf_pairs,
                    pairs.x_converted,
                ];
                comm.all_reduce_into(&local[..], &mut totals[..], SystemOperation::sum());
            }
        }
    }
    if comm.rank() == 0 {
        println!(
            "{}, W and X pairs below {crossover}: W {} of {}, X {} of {} converted",
            scenario.name, totals[1], totals[0], totals[3], totals[2]
        );
    }
    totals
}

/// The dipoles' prices (Helmholtz CH9.0c2b; `HelmholtzTuning::dipole_prices`): with charges alone
/// the default's crossovers are `DipolePricing::Charges`' bit for bit and no prices apply; for each
/// source type with dipoles, named ratios against `Charges`: the V crossovers divided by the P2P's
/// factor (the potential's without gradients), W's by it, X's times the P2L's factor over it, to
/// rounding; the outputs of both within [`NEAR_ERROR_BOUND`] of the rules off against the direct
/// sum; on P ranks the one-rank FMM bit for bit; the converted pairs printed.
fn check_dipole_prices(scenario: &Scenario, comm: &SimpleCommunicator) {
    use helmholtz_common::dipoles::{
        DIPOLE_TYPES, DipoleInputs, check_one_rank_sources, dipole_errors, run_sources,
    };
    let inputs = DipoleInputs::new(scenario, comm);
    let kind = scenario.charges;
    let base = builder(scenario).tune(|t| t.near_v(VNear::CostModel).near_wx(WxNear::CostModel));
    let charges_priced = base
        .clone()
        .tune(|t| t.dipole_prices(DipolePricing::Charges));
    let prices = DipolePrices {
        p2p: 1.5,
        p2p_potential: 1.25,
        p2m: 4.0,
        p2l: 2.0,
    };
    let named = base
        .clone()
        .tune(|t| t.dipole_prices(DipolePricing::Named(prices)));
    let crossovers = |fmm: &HelmholtzFmm<'_, f64>| {
        (
            fmm.report().v_crossovers().to_vec(),
            fmm.report().wx_crossovers().to_vec(),
        )
    };
    // Charges alone: nothing applies.
    let (fmm, _) = run_sources(&base, &inputs, (kind, SourceType::Charges), comm);
    assert_eq!(
        fmm.report().dipole_prices(),
        None,
        "{}: charges alone",
        scenario.name
    );
    let default = crossovers(&fmm);
    drop(fmm);
    let (fmm, _) = run_sources(&charges_priced, &inputs, (kind, SourceType::Charges), comm);
    assert_eq!(
        crossovers(&fmm),
        default,
        "{}: charges alone",
        scenario.name
    );
    drop(fmm);
    let close = |got: f64, want: f64| (got - want).abs() <= 1e-12 * want.abs();
    for sources in DIPOLE_TYPES {
        let what = format!("{}, {sources}", scenario.name);
        let off = base
            .clone()
            .tune(|t| t.near_v(VNear::Off).near_wx(WxNear::Off));
        let (_, output_off) = run_sources(&off, &inputs, (kind, sources), comm);
        let (phi_off, grad_off) = dipole_errors(scenario, &inputs, sources, &output_off, comm);
        let (fmm, output_charges) = run_sources(&charges_priced, &inputs, (kind, sources), comm);
        assert_eq!(fmm.report().dipole_prices(), None, "{what}: Charges");
        let (v_charges, wx_charges) = crossovers(&fmm);
        let pairs_charges = fmm.plan().near_pairs();
        drop(fmm);
        let (fmm, output) = run_sources(&named, &inputs, (kind, sources), comm);
        assert_eq!(fmm.report().dipole_prices(), Some(prices), "{what}: named");
        let (v, wx) = crossovers(&fmm);
        let pairs = fmm.plan().near_pairs();
        drop(fmm);
        let p2p = if scenario.gradients {
            prices.p2p
        } else {
            prices.p2p_potential
        };
        let f_p2p = DipolePrices::factor(p2p, sources);
        let f_wx = DipolePrices::factor(prices.p2p, sources);
        let f_p2l = DipolePrices::factor(prices.p2l, sources);
        for (l, (&got, &want)) in v.iter().zip(&v_charges).enumerate() {
            assert!(
                close(got, want / f_p2p),
                "{what}: level {l}'s V crossover {got} against {want} / {f_p2p}"
            );
        }
        for (l, (&[w, x], &[w0, x0])) in wx.iter().zip(&wx_charges).enumerate() {
            assert!(
                close(w, w0 / f_wx) && close(x, x0 * f_p2l / f_wx),
                "{what}: level {l}'s W and X crossovers {w}, {x} against {w0}, {x0}"
            );
        }
        for (label, out) in [("Charges", &output_charges), ("named", &output)] {
            let (phi, grad) = dipole_errors(scenario, &inputs, sources, out, comm);
            if comm.rank() == 0 {
                println!(
                    "{what}, {label}: relative L2 φ {phi:.3e} (rules off {phi_off:.3e}), ∇φ \
                     {grad:.3e} (off {grad_off:.3e})"
                );
            }
            assert!(
                phi <= NEAR_ERROR_BOUND * phi_off && grad <= NEAR_ERROR_BOUND * grad_off,
                "{what}, {label}: φ {phi:.3e}, ∇φ {grad:.3e} against the rules off's"
            );
        }
        let count = |p: &tetraleaf_plan::near::NearPairs| {
            let local = [p.v_converted, p.w_converted, p.x_converted];
            let mut summed = [0usize; 3];
            comm.all_reduce_into(&local[..], &mut summed[..], SystemOperation::sum());
            summed
        };
        let (c, n) = (count(&pairs_charges), count(&pairs));
        if comm.rank() == 0 {
            println!(
                "{what}: converted V, W, X pairs: Charges {c:?}, named {n:?} (P2P × {f_p2p}, P2L × {f_p2l})"
            );
        }
        check_one_rank_sources(&what, &named, &inputs, (kind, sources), &output, comm);
    }
}

#[test]
fn helmholtz_near() {
    let (universe, provided) = mpi::initialize_with_threading(Threading::Funneled)
        .expect("MPI initialises once per test executable");
    assert!(
        provided >= Threading::Funneled,
        "MPI provides {provided:?}, below Funneled"
    );
    let comm = universe.world();
    let start = Instant::now();
    // The V pairs between leaves as near pairs (CH4.0d2): the cube with rank 0 empty and
    // the sphere under the leaf rule.
    for scenario in [&scenarios()[0], &sphere_scenario()] {
        let [offered, converted, received, pw_offered, pw_converted] =
            check_near_v(scenario, 100.0, &comm);
        // On the sphere the levels with waves convert some groups and keep others.
        if matches!(scenario.layout, Layout::Sphere) {
            assert!(
                0 < pw_converted && pw_converted < pw_offered,
                "{}: under PlaneWave {pw_converted} of {pw_offered} converted",
                scenario.name
            );
        }
        assert!(
            0 < converted && converted < offered,
            "{}: the V rule converted nothing or everything ({converted} of {offered})",
            scenario.name
        );
        assert!(
            comm.size() == 1 || received > 0,
            "{}: no ghost leaf's points for a converted V pair",
            scenario.name
        );
    }
    // The W and X pairs as near pairs (CH4.0d3): the clusters with separate targets and the
    // sphere under the leaf rule, adaptive trees with W and X lists.
    let mut wx = [0usize; 4];
    for scenario in [&scenarios()[2], &sphere_scenario()] {
        let totals = check_near_wx(scenario, 12.0, &comm);
        for (sum, total) in wx.iter_mut().zip(totals) {
            *sum += total;
        }
    }
    assert!(
        0 < wx[1] && wx[1] < wx[0] && 0 < wx[3] && wx[3] < wx[2],
        "the W and X rule converted none or all: W {} of {}, X {} of {}",
        wx[1],
        wx[0],
        wx[3],
        wx[2]
    );
    // The dipoles' prices (CH9.0c2b): the clusters with separate targets (W and X lists, the
    // potential alone) and the sphere under the leaf rule.
    check_dipole_prices(&scenarios()[2], &comm);
    check_dipole_prices(&sphere_scenario(), &comm);
    // The V rule after the plan (CH4.3b2b): the sphere under the leaf rule.
    check_v_after_plan(&sphere_scenario(), &comm);
    // The V rule's price per box on raised levels (CH4.3b2d): the sphere at 10⁻⁷.
    check_v_raised(&raised_v_scenario(), &comm);
    // The raised levels the V rule after the plan empties take no tables (CH4.7a).
    check_v_free_after_plan(&raised_v_scenario(), &comm);
    check_early_pool(&raised_v_scenario(), &comm);
    // The assigned `Global` locals sharing `VAfterPlan`'s second plan (CH8.6b; the core's
    // `check_global_locals` runs the other paths): `check_v_raised`'s settings with
    // `VAfterPlan::RaisedLevels` (the one setting that plans twice since CHA.5b) on the sphere and
    // the cube and blob at ε = 10⁻⁷ (raised levels with waves), at 8 points per leaf (deep blocks)
    // and at 128, until a build plans twice (and from 4 ranks leaves a box to another rank).
    let mut after = None;
    let blob = Scenario {
        name: "cube and blob, kD = 20, ε = 1e-7, complex charges, gradients",
        degrees: Degrees::Tolerance(1e-7),
        bound: ERROR_FACTOR * 1e-7,
        ..blob_scenario()
    };
    'search: for scenario in [raised_v_scenario(), blob] {
        for leaf in [8, 128] {
            let builder = default_builder(&scenario)
                .max_points_per_leaf(leaf)
                .tune(|t| {
                    t.near_v(VNear::CostModel)
                        .v_raised_price(VRaisedPrice::PerPair)
                        .v_costs(Some(V_COSTS_NEON))
                        .diagonal_costs(Some(DIAGONAL_COSTS_NEON))
                        .m2l_plane_wave_min_degree(0)
                        .v_after_plan(VAfterPlan::RaisedLevels)
                });
            let label = format!("VAfterPlan, {leaf} points per leaf");
            let got = check_global_locals(&label, &scenario, builder, &comm);
            if got.replanned && (comm.size() < 4 || got.left > 0) {
                after = Some(got);
                break 'search;
            }
        }
    }
    assert!(
        after.is_some(),
        "no VAfterPlan case of the assigned locals planned twice (and left a box from 4 ranks)"
    );
    if comm.rank() == 0 {
        println!(
            "helmholtz_near on {} ranks: {:.1?}",
            comm.size(),
            start.elapsed()
        );
    }
}
