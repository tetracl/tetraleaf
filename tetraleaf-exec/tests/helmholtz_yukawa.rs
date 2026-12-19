//! Yukawa's FMM on any number of ranks (Helmholtz CHA.8a, split from `tests/helmholtz_fmm.rs`):
//! its own executable, whose one test initialises MPI at `Threading::Funneled`, over the
//! scenarios and checks of `helmholtz_common/`.
//!
//! Yukawa (Helmholtz CH2.1b, `yukawa_scenarios`, `check_yukawa`): the cube at κD = 1 (real
//! charges, gradients, rank 0 empty) and κD = 0.01 (degree 8, the Laplace limit) and the
//! clusters at κD = 30 (complex charges, separate targets), each with `check`'s and
//! `check_vectors`' checks, and `check`'s under the library's defaults on the κD = 1 cube
//! (`check_shipped`, group H); the library's Auto by Yukawa's Batched rule (Helmholtz CH2.1d3a: its
//! own crossover and m*, agreed; Batched exactly where the rule says, Rotation elsewhere, no waves;
//! within `DENSE_TOLERANCE` of Rotation); the library's defaults by the same rule with no diagonal
//! class, within the bound and on P ranks the one-rank FMM; `check_auto` on the κD = 0.01 cube and
//! `check_batched_term` on the κD = 1 cube with Yukawa's constants; complex charges bit for bit the real path's two real vectors; the
//! P2P kernels on the κD = 1 cube; Dense within `DENSE_TOLERANCE` of Rotation on the κD = 0.01
//! cube, and Classes and Batched there (Helmholtz CH2.1d1; Batched Dense's output bit for bit,
//! one plane), Dense and Batched on the clusters; RCR by pairs (`check_rcr_split`) on the
//! clusters with complex charges; on each scenario the batched P2M and L2P (`check_leaf_kernel`,
//! as `helmholtz_fmm.rs`'s module docs say). The M2L without Yukawa tables (the exponential M2L)
//! refused: `check_errors` in the core (`helmholtz_fmm.rs`).
//!
//! Yukawa's waves by the degree rule's term (Helmholtz CH2.1d2b, `check_yukawa_term_waves`),
//! Auto's waves by the cost model (Helmholtz CH2.1d3b, `check_yukawa_auto_waves`), the near rules'
//! constants (Helmholtz CH2.1d3c1, `check_yukawa_near_costs`, with real and complex k keeping the
//! complex path's, `check_complex_near_costs`), the V rule priced by the M2L run (Helmholtz
//! CH2.1d3c2, `check_yukawa_v_chosen`, ignored on real and complex k,
//! `check_yukawa_v_price_ignored`) and the pruning of the coarse levels (Helmholtz CH2.3a,
//! `check_pruning` of `helmholtz_common/checks.rs`, none on real k, `check_no_pruning`) and its
//! levels left out of the exchanges (Helmholtz CH2.3e, `check_pruned_exchanges`): each function's
//! docs say what it checks.
//!
//! Every comparison is agreed by an all-reduce, so a failure fails every rank. Run by hand as
//! `helmholtz_fmm.rs`'s module docs say.

use std::time::Instant;

use mpi::Threading;
use mpi::collective::SystemOperation;
use mpi::topology::SimpleCommunicator;
use mpi::traits::{Communicator, CommunicatorCollectives};
use tetraleaf_exec::helmholtz::rules::{
    CH2_3D2_YUKAWA, CH2_3K_SPARSE, DEFAULT_PRUNING_THRESHOLD, V_COSTS_NEON,
    YUKAWA_M2L_COST_CONSTANTS, auto_yukawa_batched_max_degree, pruned_levels,
    pruned_levels_by_spacing, v_costs, v_costs_for, v_crossover, wx_costs, wx_costs_for,
    wx_crossovers, yukawa_m2l_costs, yukawa_raised_crossover, yukawa_wave_choice,
};
use tetraleaf_exec::helmholtz::{
    ChargeKind, DegreeRule, Degrees, HelmholtzDiagonal, HelmholtzFmm, HelmholtzFmmBuilder,
    HelmholtzM2l, LeafVShape, PlaneWavePrecision, Pruning, VAfterPlan, VCosts, VNear, VRaisedPrice,
    WaveFloor, Wavenumber, WavenumberKind, WxCosts, WxNear, YukawaLevelShape, YukawaM2lCosts,
    YukawaVPrice,
};
use tetraleaf_exec::operator::{Isa, M2L_BLOCK_TARGETS};
use tetraleaf_octree::PhysicalBox;
use tetraleaf_tables::helmholtz::plane_wave::Precision;
use tetraleaf_tables::helmholtz::plane_wave::merge::{
    plane_wave_degree, precision_for_tolerance, select,
};

#[allow(
    dead_code,
    reason = "shared by the four Helmholtz FMM executables, each using a part"
)]
mod helmholtz_common;
use helmholtz_common::checks::*;
use helmholtz_common::m2l::*;
use helmholtz_common::*;

/// Yukawa's near-rule constants (Helmholtz CH2.1d3c1) on `scenario`, a Yukawa scenario, under
/// `default_builder`'s M2L with the V, W and X rules of the cost model: the library's constants
/// are `v_costs_for` and `wx_costs_for` Yukawa and the machine class (named, the same crossovers
/// and output bit for bit), the W and X crossovers per level `wx_crossovers` of them at the
/// level's degree, the complex path's named give their own W and X crossovers (and different V or
/// W and X crossovers where the constants differ); under both the errors within
/// [`NEAR_ERROR_BOUND`] of the rules off, 2 threads and on P ranks the one-rank FMM bit for bit.
/// Returns the V, W and X pairs converted under Yukawa's constants, over every rank.
fn check_yukawa_near_costs(scenario: &Scenario, comm: &SimpleCommunicator) -> usize {
    assert_eq!(scenario.k.0, 0.0, "a Yukawa scenario");
    let inputs = Inputs::new(scenario, 1, comm);
    let kind = scenario.charges;
    let isa = Isa::detect();
    let off = default_builder(scenario);
    let (fmm_off, output_off) = run(&off, &inputs, kind, comm);
    let (phi_off, grad_off) = errors(scenario, &inputs, &output_off, 0, comm);
    drop(fmm_off);
    let on = off
        .clone()
        .tune(|t| t.near_v(VNear::CostModel).near_wx(WxNear::CostModel));
    let (fmm, output) = run(&on, &inputs, kind, comm);
    let degrees = fmm.degrees().to_vec();
    let crossovers = fmm.report().v_crossovers().to_vec();
    let wx = fmm.report().wx_crossovers().to_vec();
    let pairs = fmm.plan().near_pairs();
    let local = [pairs.v_converted + pairs.w_converted + pairs.x_converted];
    let mut converted = [0usize];
    comm.all_reduce_into(&local[..], &mut converted[..], SystemOperation::sum());
    drop(fmm);
    let yukawa = (
        v_costs_for(WavenumberKind::Yukawa, isa),
        wx_costs_for(WavenumberKind::Yukawa, isa),
    );
    let complex = (v_costs(isa), wx_costs(isa));
    // The W and X crossovers of each level by hand from the constants at its degree.
    let by_hand = |costs: &(VCosts, WxCosts)| -> Vec<[f64; 2]> {
        degrees
            .iter()
            .map(|&p| wx_crossovers(&costs.1, &costs.0, p))
            .collect()
    };
    assert_eq!(
        wx,
        by_hand(&yukawa),
        "{}: Yukawa's W and X crossovers",
        scenario.name
    );
    // Yukawa's constants named: the same crossovers and output.
    let named = on
        .clone()
        .tune(|t| t.v_costs(Some(yukawa.0)).wx_costs(Some(yukawa.1)));
    let (fmm_named, output_named) = run(&named, &inputs, kind, comm);
    assert_eq!(
        fmm_named.report().v_crossovers(),
        &crossovers[..],
        "{}",
        scenario.name
    );
    assert_eq!(
        fmm_named.report().wx_crossovers(),
        &wx[..],
        "{}",
        scenario.name
    );
    drop(fmm_named);
    assert_same(
        &format!("{}: Yukawa's constants named", scenario.name),
        &output_named,
        &output,
        comm,
    );
    // The complex path's constants named.
    let complex_builder = on
        .clone()
        .tune(|t| t.v_costs(Some(complex.0)).wx_costs(Some(complex.1)));
    let (fmm_complex, output_complex) = run(&complex_builder, &inputs, kind, comm);
    assert_eq!(
        fmm_complex.report().wx_crossovers(),
        &by_hand(&complex)[..],
        "{}: the complex path's W and X crossovers",
        scenario.name
    );
    if yukawa != complex {
        assert!(
            fmm_complex.report().v_crossovers() != &crossovers[..]
                || fmm_complex.report().wx_crossovers() != &wx[..],
            "{}: the complex path's constants give Yukawa's crossovers",
            scenario.name
        );
    }
    drop(fmm_complex);
    for (setting, builder, output) in [
        ("Yukawa's constants", &on, &output),
        (
            "the complex path's constants",
            &complex_builder,
            &output_complex,
        ),
    ] {
        let name = &format!("{}, near rules by {setting}", scenario.name);
        let (phi, grad) = errors(scenario, &inputs, output, 0, comm);
        if comm.rank() == 0 {
            println!(
                "{name}: relative L2 φ {phi:.3e} (off {phi_off:.3e}), ∇φ {grad:.3e} \
                 (off {grad_off:.3e})"
            );
        }
        assert!(
            phi <= NEAR_ERROR_BOUND * phi_off && grad <= NEAR_ERROR_BOUND * grad_off,
            "{name}: φ {phi:.3e}, ∇φ {grad:.3e} against the rules off's {phi_off:.3e}, \
             {grad_off:.3e}"
        );
        let (_, threaded) = run(&builder.clone().threads(2), &inputs, kind, comm);
        assert_same(&format!("{name}: 2 threads"), &threaded, output, comm);
        check_one_rank(name, builder, &inputs, kind, output, comm);
    }
    converted[0]
}

/// The V rule on Yukawa priced by the M2L the operator runs (Helmholtz CH2.1d3c2,
/// `YukawaVPrice::Chosen`) on `scenario`, under the default degree rule (its Yukawa term), Auto's
/// waves and the cost model's V rule with NEON's V costs named (so the plan does not depend on the
/// machine class), at the machine's, free and dear waves: the operator runs the M2L per level the
/// crossovers were priced on (`yukawa_planned_m2l`); each level's crossover by hand from it (the
/// waves per pair at p_w, on a raised level at least Yukawa's per-box price of the counted leaves,
/// Batched's and Rotation's pair at the degree given); without a second plan the output is
/// `YukawaVPrice::Before`'s bit for bit, with one some level changed its price or grouping; within
/// the bound; where the rules off run the same M2L and degree on every level, the errors within
/// `NEAR_ERROR_BOUND` of theirs; at the machine's costs 2 threads and the one-rank FMM bit for bit,
/// and named Rotation `Before`'s bits; with Batched's sparse-level term and Auto's waves off (Batched
/// to the crossover, Rotation above: `Before`'s prices) one plan and `Before`'s bits. Returns whether
/// some run built a second plan and whether some run was compared with the rules off. Also: the
/// buffers sized from the plan evaluated (the evaluation grew none); at the machine's costs
/// `VAfterPlan::RaisedLevels` on top within the bound and the one-rank FMM, `Chosen`'s output bit
/// for bit where it plans once (`AllLevels` until CHA.5b; the fourth value returned: some run
/// planned twice); named PlaneWave's raised
/// levels priced per box by `yukawa_raised_crossover` (the third value returned: some level was).
fn check_yukawa_v_chosen(
    scenario: &Scenario,
    comm: &SimpleCommunicator,
) -> (bool, bool, bool, bool) {
    assert_eq!(scenario.k.0, 0.0, "a Yukawa scenario");
    let inputs = Inputs::new(scenario, 1, comm);
    let kind = scenario.charges;
    let gradients = scenario.gradients;
    let base = default_builder(scenario).tune(|t| {
        t.degree_rule(DegreeRule::CALIBRATED)
            .auto_plane_wave(true)
            .near_v(VNear::CostModel)
            .v_costs(Some(V_COSTS_NEON))
            .v_raised_price(VRaisedPrice::PerBox)
    });
    let (mut replanned, mut compared, mut raised_named) = (false, false, false);
    let mut after_replanned = false;
    // Batched's term and Auto's waves off: the operator runs the M2L `Before` prices by, so one
    // plan and `Before`'s bits.
    let plain = base
        .clone()
        .tune(|t| t.batched_term(false).auto_plane_wave(false));
    let (fmm, plain_chosen) = run(
        &plain
            .clone()
            .tune(|t| t.yukawa_v_price(YukawaVPrice::Chosen)),
        &inputs,
        kind,
        comm,
    );
    assert!(
        !fmm.report().yukawa_replanned(),
        "{}: a second plan under Before's prices",
        scenario.name
    );
    drop(fmm);
    let (_, plain_before) = run(&plain, &inputs, kind, comm);
    assert_same(
        &format!("{}: one plan under Before's prices", scenario.name),
        &plain_chosen,
        &plain_before,
        comm,
    );
    for (costs_name, costs) in [
        ("the machine's", None),
        ("free", Some(FREE_YUKAWA_WAVES)),
        ("dear", Some(DEAR_YUKAWA_WAVES)),
    ] {
        let name = format!(
            "{}: the V rule by the M2L run, {costs_name} waves",
            scenario.name
        );
        let before = base.clone().tune(|t| t.yukawa_m2l_costs(costs));
        let chosen = before
            .clone()
            .tune(|t| t.yukawa_v_price(YukawaVPrice::Chosen));
        let (fmm_before, output_before) = run(&before, &inputs, kind, comm);
        assert_eq!(
            fmm_before.report().yukawa_v_price(),
            YukawaVPrice::Before,
            "{name}"
        );
        assert!(fmm_before.report().yukawa_planned_m2l().is_none(), "{name}");
        assert!(!fmm_before.report().yukawa_replanned(), "{name}");
        let crossovers_before = fmm_before.report().v_crossovers().to_vec();
        let candidates: Vec<bool> = (0..fmm_before.nlevels())
            .map(|l| {
                fmm_before
                    .report()
                    .operator()
                    .yukawa_wave_choice(l)
                    .is_some()
            })
            .collect();
        drop(fmm_before);
        let (fmm, output) = run(&chosen, &inputs, kind, comm);
        let op = fmm.report().operator();
        let planned = fmm
            .report()
            .yukawa_planned_m2l()
            .expect("Chosen applies on Yukawa under Auto")
            .to_vec();
        let degrees = fmm.degrees().to_vec();
        for (level, &m2l) in planned.iter().enumerate() {
            assert_eq!(op.m2l_on(level), m2l, "{name}, level {level}");
            let p = op.base_degree(level);
            let per_pair = if m2l == HelmholtzM2l::PlaneWave {
                v_crossover(&V_COSTS_NEON, m2l, degrees[level], gradients)
            } else {
                v_crossover(&V_COSTS_NEON, m2l, p, gradients)
            };
            let want = if m2l == HelmholtzM2l::PlaneWave && degrees[level] > p {
                let shapes = fmm
                    .report()
                    .raised_v_shapes()
                    .expect("a raised level counted");
                per_pair.max(yukawa_raised_crossover(
                    &V_COSTS_NEON,
                    &op.yukawa_m2l_costs(),
                    degrees[level],
                    op.plane_wave_waves(level),
                    shapes[level],
                    gradients,
                ))
            } else {
                per_pair
            };
            assert_eq!(
                fmm.report().v_crossovers()[level],
                want,
                "{name}: the crossover, level {level}"
            );
        }
        let again = fmm.report().yukawa_replanned();
        replanned |= again;
        if again {
            assert!(
                (0..planned.len()).any(|l| fmm.report().v_crossovers()[l] != crossovers_before[l]
                    || (planned[l] == HelmholtzM2l::PlaneWave) != candidates[l]),
                "{name}: a second plan with every price and grouping unchanged"
            );
        }
        // The buffers sized from the plan evaluated: the evaluation grew none of them.
        assert_eq!(
            op.plane_wave_buffer_peak_bytes(),
            op.plane_wave_buffer_bytes(),
            "{name}: the waves buffer"
        );
        assert_eq!(
            op.rcr_buffer_peak_bytes(),
            op.rcr_buffer_bytes(),
            "{name}: the RCR buffer"
        );
        drop(fmm);
        if !again {
            assert_same(
                &format!("{name}: one plan, Before's"),
                &output,
                &output_before,
                comm,
            );
        }
        let (phi, grad) = errors(scenario, &inputs, &output, 0, comm);
        assert!(
            phi < scenario.bound && grad < scenario.bound,
            "{name}: φ {phi:.2e}, ∇φ {grad:.2e} against the direct sum"
        );
        // The rules off: compared where they run the same M2L and degree on every level.
        let (fmm_off, output_off) = run(
            &before.clone().tune(|t| t.near_v(VNear::Off)),
            &inputs,
            kind,
            comm,
        );
        let same = (0..planned.len()).all(|l| {
            fmm_off.report().operator().m2l_on(l) == planned[l]
                && fmm_off.degrees()[l] == degrees[l]
        });
        drop(fmm_off);
        let (phi_off, grad_off) = errors(scenario, &inputs, &output_off, 0, comm);
        if comm.rank() == 0 {
            println!(
                "{name} (second plan {again}, the rules off's M2L {same}): φ {phi:.3e} (off \
                 {phi_off:.3e}), ∇φ {grad:.3e} (off {grad_off:.3e})"
            );
        }
        if same {
            compared = true;
            assert!(
                phi <= NEAR_ERROR_BOUND * phi_off && grad <= NEAR_ERROR_BOUND * grad_off,
                "{name}: φ {phi:.3e}, ∇φ {grad:.3e} against the rules off's {phi_off:.3e}, \
                 {grad_off:.3e}"
            );
        }
        if costs.is_none() {
            let (_, threaded) = run(&chosen.clone().threads(2), &inputs, kind, comm);
            assert_same(&format!("{name}, 2 threads"), &threaded, &output, comm);
            check_one_rank(&name, &chosen, &inputs, kind, &output, comm);
            // With the V rule after the plan on top (its second plan from `Chosen`'s rule).
            let after = chosen
                .clone()
                .tune(|t| t.v_after_plan(VAfterPlan::RaisedLevels));
            let (fmm_after, output_after) = run(&after, &inputs, kind, comm);
            let planned_twice = fmm_after.report().replanned();
            drop(fmm_after);
            after_replanned |= planned_twice;
            // Where no raised level rises, `Chosen`'s output bit for bit.
            if !planned_twice {
                assert_same(
                    &format!("{name}, VAfterPlan: nothing raised"),
                    &output_after,
                    &output,
                    comm,
                );
            }
            let (phi_after, grad_after) = errors(scenario, &inputs, &output_after, 0, comm);
            assert!(
                phi_after < scenario.bound && grad_after < scenario.bound,
                "{name}, VAfterPlan: φ {phi_after:.2e}, ∇φ {grad_after:.2e}"
            );
            check_one_rank(
                &format!("{name}, VAfterPlan"),
                &after,
                &inputs,
                kind,
                &output_after,
                comm,
            );
            // A named M2L ignores the setting.
            let rotation = |b: &HelmholtzFmmBuilder| b.clone().m2l(HelmholtzM2l::Rotation);
            let (fmm_rotation, rotation_chosen) = run(&rotation(&chosen), &inputs, kind, comm);
            assert!(
                fmm_rotation.report().yukawa_planned_m2l().is_none(),
                "{name}"
            );
            drop(fmm_rotation);
            let (_, rotation_before) = run(&rotation(&before), &inputs, kind, comm);
            assert_same(
                &format!("{name}, Rotation named"),
                &rotation_chosen,
                &rotation_before,
                comm,
            );
        }
    }
    // Named PlaneWave on Yukawa: a raised level's crossover per box from Yukawa's own model of the
    // waves (`yukawa_raised_crossover`), not the complex path's.
    let (fmm, _) = run(
        &base.clone().m2l(HelmholtzM2l::PlaneWave),
        &inputs,
        kind,
        comm,
    );
    let op = fmm.report().operator();
    for level in 0..fmm.nlevels() {
        let (p_w, p) = (fmm.degrees()[level], op.base_degree(level));
        if op.m2l_on(level) != HelmholtzM2l::PlaneWave || p_w <= p {
            continue;
        }
        raised_named = true;
        let shapes = fmm
            .report()
            .raised_v_shapes()
            .expect("a raised level counted");
        let want = v_crossover(&V_COSTS_NEON, HelmholtzM2l::PlaneWave, p_w, gradients).max(
            yukawa_raised_crossover(
                &V_COSTS_NEON,
                &op.yukawa_m2l_costs(),
                p_w,
                op.plane_wave_waves(level),
                shapes[level],
                gradients,
            ),
        );
        assert_eq!(
            fmm.report().v_crossovers()[level],
            want,
            "{}: named PlaneWave, level {level}",
            scenario.name
        );
    }
    drop(fmm);
    (replanned, compared, raised_named, after_replanned)
}

/// Real and complex k ignore `YukawaVPrice` (Helmholtz CH2.1d3c2): `scenario` under the cost
/// model's V rule with `Chosen` named, `Before`'s output bit for bit, no planned M2L, one plan.
fn check_yukawa_v_price_ignored(scenario: &Scenario, comm: &SimpleCommunicator) {
    assert_ne!(scenario.k.0, 0.0, "real or complex k");
    let inputs = Inputs::new(scenario, 1, comm);
    let kind = scenario.charges;
    let before = default_builder(scenario).tune(|t| t.near_v(VNear::CostModel));
    let chosen = before
        .clone()
        .tune(|t| t.yukawa_v_price(YukawaVPrice::Chosen));
    let (fmm, output) = run(&chosen, &inputs, kind, comm);
    assert!(
        fmm.report().yukawa_planned_m2l().is_none(),
        "{}",
        scenario.name
    );
    assert!(!fmm.report().yukawa_replanned(), "{}", scenario.name);
    drop(fmm);
    let (_, output_before) = run(&before, &inputs, kind, comm);
    assert_same(
        &format!("{}: YukawaVPrice ignored", scenario.name),
        &output,
        &output_before,
        comm,
    );
}

/// Real and complex k keep the complex path's near-rule constants (Helmholtz CH2.1d3c1):
/// `scenario`'s crossovers under the cost model's rules those of `v_costs` and `wx_costs` named,
/// and its output bit for bit.
fn check_complex_near_costs(scenario: &Scenario, comm: &SimpleCommunicator) {
    assert_ne!(scenario.k.0, 0.0, "real or complex k");
    let inputs = Inputs::new(scenario, 1, comm);
    let kind = scenario.charges;
    let isa = Isa::detect();
    let on =
        default_builder(scenario).tune(|t| t.near_v(VNear::CostModel).near_wx(WxNear::CostModel));
    let (fmm, output) = run(&on, &inputs, kind, comm);
    let named = on
        .clone()
        .tune(|t| t.v_costs(Some(v_costs(isa))).wx_costs(Some(wx_costs(isa))));
    let (fmm_named, output_named) = run(&named, &inputs, kind, comm);
    assert_eq!(
        fmm.report().v_crossovers(),
        fmm_named.report().v_crossovers(),
        "{}",
        scenario.name
    );
    assert_eq!(
        fmm.report().wx_crossovers(),
        fmm_named.report().wx_crossovers(),
        "{}",
        scenario.name
    );
    drop((fmm, fmm_named));
    assert_same(
        &format!("{}: the complex path's near-rule constants", scenario.name),
        &output_named,
        &output,
        comm,
    );
}

/// Yukawa's scenarios of `check_yukawa_term_waves` (Helmholtz CH2.1d2b): the cube at κD = 1 (c κ a₀
/// ≤ 1: the term leaves ε), the clusters at κD = 30, 10⁻⁶ (the term tightens every level with waves
/// to iprec 3, raised), and a sphere of 2,000 points at κD = 30, 10⁻⁶ with real charges and
/// gradients (`default_builder`'s 32-point leaves).
fn yukawa_term_scenarios() -> Vec<Scenario> {
    let scenarios = yukawa_scenarios();
    vec![
        Scenario {
            name: "Yukawa, cube, κD = 1, ε = 1e-3, real charges, gradients, rank 0 empty",
            ..scenarios[0].clone()
        },
        Scenario {
            name: "Yukawa, clusters, κD = 30, ε = 1e-6, complex charges, separate targets",
            ..scenarios[1].clone()
        },
        Scenario {
            name: "Yukawa, sphere, κD = 30, ε = 1e-6, real charges, gradients",
            layout: Layout::Sphere,
            n: (2000, None),
            k: (0.0, 30.0),
            degrees: Degrees::Tolerance(1e-6),
            bound: ERROR_FACTOR * 1e-6,
            charges: ChargeKind::Real,
            gradients: true,
            debug: true,
            empty_rank0: false,
        },
    ]
}

/// Yukawa's waves by the degree rule's term (Helmholtz CH2.1d2b) on `scenario` under the rule with its
/// Yukawa term read alike with and without gradients (`DegreeRule::CH5_4B`, the default's before Helmholtz
/// CH2.3h, which drops the term without gradients): each level's tolerance by hand, ε_l = ε
/// min(1, e^{c₂ κ a}/max(1, c κ a₀)) at κ a = √3 κ̂₀ 2⁻ˡ and κ a₀ = √3 κ̂₀ (κ̂₀ = κ/2 on the unit
/// cube), kept at min(ε, 10⁻⁸) or above; the precision and the degree of each level with waves
/// from it; the errors against the direct sum within the bound and within `PLANE_WAVE_RATIO` of
/// Rotation's under the same rule; 2 threads and the one-rank FMM bit for bit; under the V rule of the
/// cost model with the per-box price, the builder's raised levels (`raised_v_shapes`) the operator's,
/// within the bound. Prints the errors of
/// the precision ε gives (named, at the degrees given: CH2.1d2's rule at ε ≥ 10⁻⁶), the cause this
/// task removes. Returns whether a level's tolerance lay below ε.
fn check_yukawa_term_waves(scenario: &Scenario, comm: &SimpleCommunicator) -> bool {
    let rank = comm.rank();
    let name = format!("{}: PlaneWave by the term", scenario.name);
    let inputs = Inputs::new(scenario, 1, comm);
    let kind = scenario.charges;
    let rule = builder(scenario).tune(|t| t.degree_rule(DegreeRule::CH5_4B));
    let (fmm, rotation) = run(&rule, &inputs, kind, comm);
    let base = fmm.degrees().to_vec();
    drop(fmm);
    let epsilon = match scenario.degrees {
        Degrees::Tolerance(epsilon) => epsilon,
        Degrees::PerLevel(_) => panic!("{name}: a tolerance"),
    };
    let kappa_hat = scenario.k.1 / 2.0;
    let k_root = C::new(0.0, kappa_hat);
    let tolerance = |l: usize| {
        let kappa_a0 = 3f64.sqrt() * kappa_hat;
        CH2_3D2_YUKAWA
            .tolerance(kappa_a0 / f64::from(1u32 << l), kappa_a0, epsilon)
            .max(epsilon.min(1e-8))
    };
    let tables = rule.clone().m2l(HelmholtzM2l::PlaneWave);
    let (fmm, output) = run(&tables, &inputs, kind, comm);
    let op = fmm.report().operator();
    // The operator's tolerances are the degrees' (Helmholtz CHA.7f), the by-hand values below.
    let k = Wavenumber::new(scenario.k.0, scenario.k.1).unwrap();
    let handed = Degrees::Tolerance(epsilon)
        .resolve_levels(&DegreeRule::CH5_4B, &k, fmm.domain(), fmm.nlevels())
        .unwrap()
        .tolerances;
    assert_eq!(op.level_tolerances(), handed.as_ref(), "{name}");
    let mask = select(k_root, &base, Some(epsilon));
    let mut tightened = false;
    for l in 2..base.len() {
        let want = mask[l].and(precision_for_tolerance(tolerance(l)));
        assert_eq!(
            op.plane_wave_tolerance(l),
            Some(tolerance(l)),
            "{name}, level {l}"
        );
        assert_eq!(op.plane_wave_precision(l), want, "{name}, level {l}");
        let degree = match want {
            Some(_) => plane_wave_degree(base[l], tolerance(l)),
            None => base[l],
        };
        assert_eq!(fmm.degrees()[l], degree, "{name}, level {l}");
        tightened |= want.is_some() && tolerance(l) < epsilon;
    }
    let precisions: Vec<Option<Precision>> = (0..base.len())
        .map(|l| op.plane_wave_precision(l))
        .collect();
    assert!(
        precisions.iter().any(Option::is_some),
        "{name}: a level with waves"
    );
    let degrees = fmm.degrees().to_vec();
    let raised: Vec<bool> = (0..base.len()).map(|l| degrees[l] > base[l]).collect();
    drop(fmm);
    // The builder's raised levels, the V rule's per-box price's (CH4.3b2d), read the same tolerance
    // (its `wave_degree`): counted exactly on the operator's raised levels, none counted where none
    // is raised. NEON's costs named, so the plan is the same on every machine class.
    let priced = tables.clone().tune(|t| {
        t.near_v(VNear::CostModel)
            .v_costs(Some(V_COSTS_NEON))
            .v_raised_price(VRaisedPrice::PerBox)
    });
    let (fmm, near) = run(&priced, &inputs, kind, comm);
    assert_eq!(
        fmm.degrees(),
        &degrees[..],
        "{name}: the degrees under the V rule"
    );
    match fmm.report().raised_v_shapes() {
        None => assert!(
            !raised.contains(&true),
            "{name}: raised {raised:?}, nothing counted"
        ),
        Some(shapes) => {
            assert!(raised.contains(&true), "{name}: counted, nothing raised");
            for (l, shape) in shapes.iter().enumerate() {
                assert!(
                    raised[l] || *shape == LeafVShape::default(),
                    "{name}: level {l} counted, not raised"
                );
            }
        }
    }
    drop(fmm);
    let (near_phi, near_grad) = errors(scenario, &inputs, &near, 0, comm);
    assert!(
        near_phi < scenario.bound && near_grad < scenario.bound,
        "{name}, the V rule: φ {near_phi:.2e}, ∇φ {near_grad:.2e}"
    );
    let (error_phi, error_grad) = errors(scenario, &inputs, &output, 0, comm);
    let (rotation_phi, rotation_grad) = errors(scenario, &inputs, &rotation, 0, comm);
    // ε's precision on every level with waves, at the degrees given: CH2.1d2's rule at ε ≥ 10⁻⁶.
    let before = (epsilon >= 1e-6 && tightened).then(|| {
        let named = precision_for_tolerance(epsilon);
        let named = PlaneWavePrecision::PerLevel(mask.iter().map(|m| m.and(named)).collect());
        let (_, before) = run(
            &tables.clone().tune(|t| t.plane_wave_precision(named)),
            &inputs,
            kind,
            comm,
        );
        errors(scenario, &inputs, &before, 0, comm)
    });
    if rank == 0 {
        let ratio = |a: f64, b: f64| if b > 0.0 { a / b } else { 0.0 };
        let before = before.map_or("–".to_string(), |(phi, grad)| {
            format!(
                "{:.3}× and {:.3}×",
                ratio(phi, rotation_phi),
                ratio(grad, rotation_grad)
            )
        });
        println!(
            "{name} (precisions {precisions:?}, tolerances {:?}): φ {error_phi:.2e}, ∇φ \
             {error_grad:.2e}, {:.3}× and {:.3}× Rotation's; ε's precision {before}",
            (2..base.len())
                .map(|l| format!("{:.1e}", tolerance(l)))
                .collect::<Vec<_>>(),
            ratio(error_phi, rotation_phi),
            ratio(error_grad, rotation_grad),
        );
    }
    assert!(
        error_phi < scenario.bound && error_grad < scenario.bound,
        "{name}: φ {error_phi:.2e}, ∇φ {error_grad:.2e} against the direct sum"
    );
    assert!(
        error_phi <= PLANE_WAVE_RATIO * rotation_phi
            && error_grad <= PLANE_WAVE_RATIO * rotation_grad,
        "{name}: φ {error_phi:.2e}, ∇φ {error_grad:.2e} against Rotation's {rotation_phi:.2e}, \
         {rotation_grad:.2e}"
    );
    let (_, threaded) = run(&tables.clone().threads(2), &inputs, kind, comm);
    assert_same(&format!("{name}, 2 threads"), &threaded, &output, comm);
    check_one_rank(&name, &tables, &inputs, kind, &output, comm);
    tightened
}

/// The degrees of a build without gradients (Helmholtz CH2.3h) on `scenario`, under each of
/// CH2.3h's candidate rules: without gradients the degrees and the levels' tolerances are those
/// `DegreeRule::for_outputs(false)` resolves (Yukawa on the plateau at ε; complex k at Re(k) a, or
/// at the field-norm part), never above the rule's degrees with gradients (also resolved here, the
/// same scenario with gradients); φ within the bound against the direct sum; 2 threads and the
/// one-rank FMM bit for bit. Returns whether some level's degree fell.
fn check_potentials_degrees(scenario: &Scenario, comm: &SimpleCommunicator) -> bool {
    let k = Wavenumber::new(scenario.k.0, scenario.k.1).unwrap();
    let epsilon = match scenario.degrees {
        Degrees::Tolerance(epsilon) => epsilon,
        Degrees::PerLevel(_) => panic!("{}: a tolerance", scenario.name),
    };
    let potentials = Scenario {
        gradients: false,
        ..scenario.clone()
    };
    let gradients = Scenario {
        gradients: true,
        ..scenario.clone()
    };
    let inputs = Inputs::new(&potentials, 1, comm);
    let kind = scenario.charges;
    let mut fell = false;
    for (rule_name, rule) in [
        ("plateau", DegreeRule::CH2_3H_PLATEAU),
        ("field norm", DegreeRule::CH2_3H_FIELD_NORM),
    ] {
        let name = format!("{}: without gradients, {rule_name}", scenario.name);
        let with = builder(&gradients).tune(|t| t.degree_rule(rule));
        let (fmm, _) = run(&with, &inputs, kind, comm);
        let full = fmm.degrees().to_vec();
        drop(fmm);
        let without = builder(&potentials).tune(|t| t.degree_rule(rule));
        let (fmm, output) = run(&without, &inputs, kind, comm);
        let want = Degrees::Tolerance(epsilon)
            .resolve_levels(&rule.for_outputs(false), &k, fmm.domain(), fmm.nlevels())
            .unwrap();
        assert_eq!(fmm.degrees(), &want.degrees[..], "{name}: the degrees");
        assert_eq!(
            fmm.report().operator().level_tolerances(),
            want.tolerances.as_ref(),
            "{name}: the tolerances"
        );
        let with_want = Degrees::Tolerance(epsilon)
            .resolve_levels(&rule, &k, fmm.domain(), fmm.nlevels())
            .unwrap();
        assert_eq!(
            full, with_want.degrees,
            "{name}: the degrees with gradients"
        );
        for (l, (&p, &q)) in fmm.degrees().iter().zip(&full).enumerate() {
            assert!(p <= q, "{name}, level {l}: {p} above {q} with gradients");
            fell |= p < q;
        }
        drop(fmm);
        let (phi, _) = errors(&potentials, &inputs, &output, 0, comm);
        if comm.rank() == 0 {
            println!(
                "{name}: degrees {:?} ({full:?} with gradients), φ {phi:.2e}",
                want.degrees
            );
        }
        assert!(
            phi < scenario.bound,
            "{name}: φ {phi:.2e} against the direct sum"
        );
        let (_, threaded) = run(&without.clone().threads(2), &inputs, kind, comm);
        assert_same(&format!("{name}, 2 threads"), &threaded, &output, comm);
        check_one_rank(&name, &without, &inputs, kind, &output, comm);
    }
    fell
}

/// Yukawa's waves halved by their conjugate symmetry (Helmholtz CH2.1d3d) on `scenario` under named
/// PlaneWave and the default rule: every level with waves halved where a node's α count is even, its
/// wave count per direction the halved one (`plane_wave_waves`); the errors against the direct sum
/// within the bound and within 1.01× of the full waves' (φ and ∇φ); 2 threads and on P ranks the
/// one-rank FMM bit for bit. On real k (the cube at kD = 1 of `scenarios()`, Auto's waves) the setting
/// changes no bit. Under Auto every level's M2L is the full waves' (the rules price the full count).
/// Returns whether a level was halved.
fn check_wave_halving(scenario: &Scenario, comm: &SimpleCommunicator) -> bool {
    let name = format!("{}: the waves halved", scenario.name);
    let inputs = Inputs::new(scenario, 1, comm);
    let kind = scenario.charges;
    let full = builder(scenario)
        .m2l(HelmholtzM2l::PlaneWave)
        .tune(|t| t.degree_rule(DegreeRule::CALIBRATED));
    let halved = full.clone().tune(|t| t.wave_halving(true));
    let (fmm, full_output) = run(&full, &inputs, kind, comm);
    let full_waves: Vec<usize> = (0..fmm.nlevels())
        .map(|l| fmm.report().operator().plane_wave_waves(l))
        .collect();
    let degrees = fmm.degrees().to_vec();
    drop(fmm);
    let (fmm, output) = run(&halved, &inputs, kind, comm);
    let op = fmm.report().operator();
    assert!(op.wave_halving(), "{name}: the setting");
    assert_eq!(fmm.degrees(), &degrees[..], "{name}: the degrees");
    let mut any = false;
    for (l, &full) in full_waves.iter().enumerate() {
        let waves = op.plane_wave_waves(l);
        assert!(
            waves <= full && 2 * waves >= full,
            "{name}, level {l}: {waves} of {full} waves"
        );
        any |= waves < full;
    }
    drop(fmm);
    let (phi, grad) = errors(scenario, &inputs, &output, 0, comm);
    let (full_phi, full_grad) = errors(scenario, &inputs, &full_output, 0, comm);
    if comm.rank() == 0 {
        println!(
            "{name}: waves {full_waves:?} full, φ {phi:.3e} ({full_phi:.3e} full), ∇φ {grad:.3e} \
             ({full_grad:.3e} full)"
        );
    }
    assert!(
        phi < scenario.bound && grad < scenario.bound,
        "{name}: φ {phi:.2e}, ∇φ {grad:.2e} against the direct sum"
    );
    assert!(
        phi <= 1.01 * full_phi && grad <= 1.01 * full_grad,
        "{name}: φ {phi:.3e}, ∇φ {grad:.3e} against the full waves' {full_phi:.3e}, {full_grad:.3e}"
    );
    let (_, threaded) = run(&halved.clone().threads(2), &inputs, kind, comm);
    assert_same(&format!("{name}, 2 threads"), &threaded, &output, comm);
    check_one_rank(&name, &halved, &inputs, kind, &output, comm);
    // Under Auto (free waves, so that some level keeps them) the rules price the waves at their full
    // count, so every level's choice is the full waves' (group D's decision 8).
    let auto = default_builder(scenario).tune(|t| {
        t.degree_rule(DegreeRule::CALIBRATED)
            .auto_plane_wave(true)
            .yukawa_m2l_costs(Some(FREE_YUKAWA_WAVES))
    });
    let (fmm, _) = run(&auto, &inputs, kind, comm);
    let full_m2l: Vec<HelmholtzM2l> = (0..fmm.nlevels())
        .map(|l| fmm.report().operator().m2l_on(l))
        .collect();
    drop(fmm);
    let (fmm, _) = run(&auto.tune(|t| t.wave_halving(true)), &inputs, kind, comm);
    let halved_m2l: Vec<HelmholtzM2l> = (0..fmm.nlevels())
        .map(|l| fmm.report().operator().m2l_on(l))
        .collect();
    assert_eq!(
        halved_m2l, full_m2l,
        "{name}: Auto's choice under the halving"
    );
    any
}

/// Real k under Auto's waves (D8) with the halving on: the full waves' output bit for bit (the setting
/// is Yukawa's alone; Helmholtz CH2.1d3d).
fn check_wave_halving_real(scenario: &Scenario, comm: &SimpleCommunicator) {
    let inputs = Inputs::new(scenario, 1, comm);
    let kind = scenario.charges;
    let base = default_builder(scenario).m2l(HelmholtzM2l::PlaneWave);
    let (_, full) = run(&base, &inputs, kind, comm);
    let (_, halved) = run(
        &base.clone().tune(|t| t.wave_halving(true)),
        &inputs,
        kind,
        comm,
    );
    assert_same(
        &format!("{}: the halving on real or complex k", scenario.name),
        &halved,
        &full,
        comm,
    );
}

/// `YukawaVPrice::Predicted` (Helmholtz CH2.1d3c3) on `scenario` against `Chosen`, its oracle, at the
/// machine's, free and dear waves: the prediction counted from the keys gives `Chosen`'s choice per
/// level on its first plan (`yukawa_planned_m2l`), so its one plan is `Chosen`'s plan (the same
/// crossovers) and its output `Chosen`'s bit for bit; it builds no second plan; the levels where the
/// plan's own shapes choose otherwise are reported (printed); 2 threads and on P ranks the one-rank
/// FMM bit for bit. Returns whether some level differed.
fn check_yukawa_v_predicted(scenario: &Scenario, comm: &SimpleCommunicator) -> bool {
    let inputs = Inputs::new(scenario, 1, comm);
    let kind = scenario.charges;
    let base = default_builder(scenario).tune(|t| {
        t.degree_rule(DegreeRule::CALIBRATED)
            .auto_plane_wave(true)
            .near_v(VNear::CostModel)
            .v_costs(Some(V_COSTS_NEON))
            .v_raised_price(VRaisedPrice::PerBox)
    });
    let mut differed = false;
    for (costs_name, costs) in [
        ("the machine's", None),
        ("free", Some(FREE_YUKAWA_WAVES)),
        ("dear", Some(DEAR_YUKAWA_WAVES)),
    ] {
        let name = format!(
            "{}: the V rule predicted, {costs_name} waves",
            scenario.name
        );
        let chosen = base.clone().tune(|t| {
            t.yukawa_m2l_costs(costs)
                .yukawa_v_price(YukawaVPrice::Chosen)
        });
        let predicted = chosen
            .clone()
            .tune(|t| t.yukawa_v_price(YukawaVPrice::Predicted));
        let (fmm, chosen_output) = run(&chosen, &inputs, kind, comm);
        let chosen_m2l = fmm
            .report()
            .yukawa_planned_m2l()
            .expect("Chosen applies")
            .to_vec();
        let chosen_crossovers = fmm.report().v_crossovers().to_vec();
        drop(fmm);
        let (fmm, output) = run(&predicted, &inputs, kind, comm);
        assert_eq!(fmm.report().yukawa_v_price(), YukawaVPrice::Predicted);
        assert!(!fmm.report().yukawa_replanned(), "{name}: a second plan");
        assert_eq!(
            fmm.report().yukawa_planned_m2l(),
            Some(&chosen_m2l[..]),
            "{name}: the prediction against Chosen's choice on its first plan"
        );
        assert_eq!(
            fmm.report().v_crossovers(),
            &chosen_crossovers[..],
            "{name}: the crossovers"
        );
        let differs = fmm
            .report()
            .yukawa_predicted_differs()
            .expect("Predicted applies")
            .to_vec();
        differed |= !differs.is_empty();
        if comm.rank() == 0 {
            println!(
                "{name}: M2L {chosen_m2l:?}, the plan's own shapes differ on levels {differs:?}"
            );
        }
        drop(fmm);
        assert_same(
            &format!("{name}: Chosen's output"),
            &output,
            &chosen_output,
            comm,
        );
        let (_, threaded) = run(&predicted.clone().threads(2), &inputs, kind, comm);
        assert_same(&format!("{name}, 2 threads"), &threaded, &output, comm);
        check_one_rank(&name, &predicted, &inputs, kind, &output, comm);
    }
    differed
}

/// Yukawa's scenarios of `check_plane_wave` (Helmholtz CH2.1d2): [`yukawa_scenarios`], a strongly
/// damped cube at κD = 150 and ε = 10⁻⁶ (κ₂ = 37.5i in FMM3D's last row of domains, κ₃ = 18.75i;
/// pruning off as `default_builder` names it; 0.33× Rotation's errors on the M6), and the clusters
/// at κD = 30 at ε = 10⁻⁷, where the rule raises the levels with waves to iprec 3 at max(p_l, 28).
/// A cube at κD = 300, whose one level with waves is its leaf level at κ₃ = 37.5i, errs 9–10×
/// Rotation's at 10⁻⁶ and 10⁻³ (the level's own degree), both errors 10⁵–10⁸ below ε, the level's
/// V field about e⁻⁷⁵ of its near field (0.003× at 10⁻⁸, raised): the record's finding (CH2.1d2's
/// report), not a check here.
fn yukawa_plane_wave_scenarios() -> Vec<Scenario> {
    let mut scenarios = yukawa_scenarios();
    scenarios.push(Scenario {
        name: "Yukawa, cube, κD = 150, ε = 1e-6, real charges, gradients",
        layout: Layout::Cube,
        n: (2000, None),
        k: (0.0, 150.0),
        degrees: Degrees::Tolerance(1e-6),
        bound: ERROR_FACTOR * 1e-6,
        charges: ChargeKind::Real,
        gradients: true,
        debug: true,
        empty_rank0: false,
    });
    scenarios.push(Scenario {
        name: "Yukawa, clusters, κD = 30, ε = 1e-7, real charges, gradients",
        layout: Layout::Clusters,
        n: (1000, None),
        k: (0.0, 30.0),
        degrees: Degrees::Tolerance(1e-7),
        bound: ERROR_FACTOR * 1e-7,
        charges: ChargeKind::Real,
        gradients: true,
        debug: true,
        empty_rank0: false,
    });
    scenarios
}

/// Yukawa's own checks (Helmholtz CH2.1b) beside `check` and `check_vectors`: the library's
/// Auto (diagonal form off, as `default_builder` names it) Rotation's output bit for bit and
/// Rotation on every level; the library's defaults (the leaf size, c_leaf, the near rules and
/// the diagonal form's time rule) Rotation on every level with no diagonal class, within the
/// scenario's bound of the direct sum, and on P ranks the one-rank FMM bit for bit; complex
/// charges q the real path's FMM of the two real vectors Re q and Im q, bit for bit.
/// Auto's level on Yukawa by its Batched rule (Helmholtz CH2.1d3a), from the FMM's degrees, agreed
/// crossover and m*, and level shapes: Batched on an unpruned level from 2 of degree at most the
/// crossover whose estimate of the columns per read reaches m* of its degree (the budget holds them
/// all here), Rotation elsewhere; the waves exactly where the cost model kept a candidate's
/// (Helmholtz CH2.1d3b), whose other M2L is the rule's. Returns each level's method.
fn check_yukawa_auto_levels(name: &str, fmm: &HelmholtzFmm<'_, f64>) -> Vec<HelmholtzM2l> {
    let op = fmm.report().operator();
    let crossover = fmm.report().m2l_max_degree().expect("Auto has a crossover");
    let shapes = fmm
        .report()
        .level_shapes()
        .expect("the term is on by default");
    let levels: Vec<HelmholtzM2l> = (0..fmm.nlevels()).map(|l| op.m2l_on(l)).collect();
    for (level, &m2l) in levels.iter().enumerate() {
        let p = op.base_degree(level);
        let batched = level >= 2
            && level >= fmm.report().pruned_levels()
            && p <= crossover
            && shapes[level].targets > M2L_BLOCK_TARGETS as u64
            && shapes[level].batched_columns() >= op.m2l_min_columns(p);
        let rule = if batched {
            HelmholtzM2l::Batched
        } else {
            HelmholtzM2l::Rotation
        };
        let want = match op.yukawa_wave_choice(level) {
            Some(choice) => {
                assert_eq!(choice.other, rule, "{name}, level {level} (p = {p})");
                if choice.taken {
                    HelmholtzM2l::PlaneWave
                } else {
                    rule
                }
            }
            None => rule,
        };
        assert_eq!(m2l, want, "{name}, level {level} (p = {p})");
    }
    levels
}

/// Costs under which Auto's cost model on Yukawa keeps every candidate level's waves.
const FREE_YUKAWA_WAVES: YukawaM2lCosts = YukawaM2lCosts {
    waves: [0.0; 3],
    rotation: [1.0; 3],
    batched: [1.0; 4],
};

/// Costs under which it keeps none.
const DEAR_YUKAWA_WAVES: YukawaM2lCosts = YukawaM2lCosts {
    waves: [1e9; 3],
    rotation: [1.0; 3],
    batched: [1.0; 4],
};

/// Auto's waves on Yukawa by the cost model (Helmholtz CH2.1d3b) on `scenario` under the default
/// degree rule (its Yukawa term) with Auto's waves on: the machine's costs agreed over the ranks
/// (the largest of each constant); each candidate's choice the model's by hand on the FMM's agreed
/// shapes, the quadrature's wave count and the degrees; the waves exactly where it kept them, the
/// rule's Batched or Rotation elsewhere (`check_yukawa_auto_levels`); the errors against the direct
/// sum within the bound and within `PLANE_WAVE_RATIO` of Rotation's under the same rule; 2 threads
/// and the one-rank FMM bit for bit; at free waves PlaneWave's levels with waves, and its output bit
/// for bit where Auto runs no level Batched; at dear waves Auto without waves bit for bit. Returns
/// whether the machine's costs kept some level's waves and left some candidate.
fn check_yukawa_auto_waves(scenario: &Scenario, comm: &SimpleCommunicator) -> (bool, bool, bool) {
    let rank = comm.rank();
    let name = format!("{}: Auto's waves", scenario.name);
    let inputs = Inputs::new(scenario, 1, comm);
    let kind = scenario.charges;
    let rule = default_builder(scenario).tune(|t| t.degree_rule(DegreeRule::CALIBRATED));
    let auto = rule.clone().tune(|t| t.auto_plane_wave(true));
    let (_, rotation) = run(
        &rule.clone().m2l(HelmholtzM2l::Rotation),
        &inputs,
        kind,
        comm,
    );
    let (fmm, output) = run(&auto, &inputs, kind, comm);
    let op = fmm.report().operator();
    // The machine's costs, agreed.
    let local = yukawa_m2l_costs(Isa::detect()).to_array();
    let mut agreed = [0.0f64; YUKAWA_M2L_COST_CONSTANTS];
    comm.all_reduce_into(&local[..], &mut agreed[..], SystemOperation::max());
    let costs = YukawaM2lCosts::from_array(agreed);
    assert_eq!(op.yukawa_m2l_costs(), costs, "{name}");
    // Each candidate's choice by hand on the agreed shapes.
    let diagonal = op.diagonal_shapes().expect("the builder's shapes");
    let shapes = fmm
        .report()
        .level_shapes()
        .expect("the term is on by default");
    let crossover = fmm.report().m2l_max_degree().expect("Auto has a crossover");
    let (mut kept, mut left) = (false, false);
    for level in 0..fmm.nlevels() {
        let Some(choice) = op.yukawa_wave_choice(level) else {
            continue;
        };
        let p = op.base_degree(level);
        let columns = shapes[level].batched_columns();
        let batched = p <= crossover
            && shapes[level].targets > M2L_BLOCK_TARGETS as u64
            && columns >= op.m2l_min_columns(p);
        let shape = YukawaLevelShape {
            targets: diagonal[level].targets,
            pairs: diagonal[level].pairs(),
            columns,
        };
        let want = yukawa_wave_choice(&costs, p, choice.degree, choice.waves, batched, &shape);
        assert_eq!(choice, want, "{name}, level {level}");
        if choice.taken {
            assert_eq!(fmm.degrees()[level], choice.degree, "{name}, level {level}");
            assert_eq!(
                op.plane_wave_waves(level),
                choice.waves,
                "{name}, level {level}"
            );
        } else {
            assert_eq!(fmm.degrees()[level], p, "{name}, level {level}");
        }
        kept |= choice.taken;
        left |= !choice.taken && shape.pairs > 0;
    }
    let levels = check_yukawa_auto_levels(&name, &fmm);
    drop(fmm);
    let (error_phi, error_grad) = errors(scenario, &inputs, &output, 0, comm);
    let (rotation_phi, rotation_grad) = errors(scenario, &inputs, &rotation, 0, comm);
    if rank == 0 {
        let ratio = |a: f64, b: f64| if b > 0.0 { a / b } else { 0.0 };
        println!(
            "{name} (levels {levels:?}): φ {error_phi:.2e}, ∇φ {error_grad:.2e}, {:.3}× and \
             {:.3}× Rotation's",
            ratio(error_phi, rotation_phi),
            ratio(error_grad, rotation_grad),
        );
    }
    assert!(
        error_phi < scenario.bound && error_grad < scenario.bound,
        "{name}: φ {error_phi:.2e}, ∇φ {error_grad:.2e} against the direct sum"
    );
    assert!(
        error_phi <= PLANE_WAVE_RATIO * rotation_phi
            && error_grad <= PLANE_WAVE_RATIO * rotation_grad,
        "{name}: φ {error_phi:.2e}, ∇φ {error_grad:.2e} against Rotation's {rotation_phi:.2e}, \
         {rotation_grad:.2e}"
    );
    let (_, threaded) = run(&auto.clone().threads(2), &inputs, kind, comm);
    assert_same(&format!("{name}, 2 threads"), &threaded, &output, comm);
    check_one_rank(&name, &auto, &inputs, kind, &output, comm);
    // Free waves: PlaneWave's levels with waves and their degrees, on the levels with V pairs (a
    // level without them takes no waves and no raise), its output where every level runs as
    // PlaneWave's.
    let free = auto
        .clone()
        .tune(|t| t.yukawa_m2l_costs(Some(FREE_YUKAWA_WAVES)));
    let (fmm, free_output) = run(&free, &inputs, kind, comm);
    // The candidates' wave counts, for the split below.
    let mut counts: Vec<(usize, usize)> = (0..fmm.nlevels())
        .filter_map(|l| {
            fmm.report()
                .operator()
                .yukawa_wave_choice(l)
                .map(|c| (c.waves, l))
        })
        .filter(|&(_, l)| fmm.report().operator().m2l_on(l) == HelmholtzM2l::PlaneWave)
        .collect();
    counts.sort();
    let shapes = fmm
        .report()
        .operator()
        .diagonal_shapes()
        .expect("the builder's shapes");
    let free_levels: Vec<(HelmholtzM2l, usize, bool)> = (0..fmm.nlevels())
        .map(|l| {
            (
                fmm.report().operator().m2l_on(l),
                fmm.degrees()[l],
                shapes[l].pairs() > 0,
            )
        })
        .collect();
    drop(fmm);
    let (fmm, plane_wave) = run(
        &rule.clone().m2l(HelmholtzM2l::PlaneWave),
        &inputs,
        kind,
        comm,
    );
    let mut same = true;
    for (level, &(m2l, degree, pairs)) in free_levels.iter().enumerate() {
        let waves = fmm.report().operator().m2l_on(level) == HelmholtzM2l::PlaneWave;
        assert_eq!(
            m2l == HelmholtzM2l::PlaneWave,
            waves && pairs,
            "{name}, free waves, level {level}"
        );
        if waves && pairs {
            assert_eq!(
                degree,
                fmm.degrees()[level],
                "{name}, free waves, level {level}"
            );
        }
        same &= m2l == fmm.report().operator().m2l_on(level) && degree == fmm.degrees()[level];
    }
    drop(fmm);
    if same {
        assert_same(
            &format!("{name}, free waves"),
            &free_output,
            &plane_wave,
            comm,
        );
    }
    if rank == 0 {
        println!("{name}: free waves PlaneWave's levels; its bits checked: {same}");
    }
    // The V rule of the cost model (NEON's costs named, so the plan is the same on every machine
    // class) prices a candidate as the rule's M2L at p_l, as Auto without waves does, never as the
    // waves (per pair or per box at p_w); within the bound.
    let priced = auto.clone().tune(|t| {
        t.near_v(VNear::CostModel)
            .v_costs(Some(V_COSTS_NEON))
            .v_raised_price(VRaisedPrice::PerBox)
    });
    let (fmm, near) = run(&priced, &inputs, kind, comm);
    assert!(
        fmm.report().raised_v_shapes().is_none(),
        "{name}: nothing priced per box"
    );
    let crossover = fmm.report().m2l_max_degree().expect("Auto has a crossover");
    for level in 2..fmm.nlevels() {
        let op = fmm.report().operator();
        let p = op.base_degree(level);
        let rule = if p <= crossover {
            HelmholtzM2l::Batched
        } else {
            HelmholtzM2l::Rotation
        };
        // A candidate or not: the rule's M2L.
        let want = v_crossover(&V_COSTS_NEON, rule, p, scenario.gradients);
        assert_eq!(
            fmm.report().v_crossovers()[level],
            want,
            "{name}: the V rule, level {level}"
        );
    }
    drop(fmm);
    let (near_phi, near_grad) = errors(scenario, &inputs, &near, 0, comm);
    assert!(
        near_phi < scenario.bound && near_grad < scenario.bound,
        "{name}, the V rule: φ {near_phi:.2e}, ∇φ {near_grad:.2e}"
    );
    // Named costs that split the candidates with V pairs by their wave counts, whatever the
    // machine: the waves at P W, Rotation (the crossover named 0) at P R, R between two counts;
    // the levels kept exactly where W ≤ R, within the bound and `PLANE_WAVE_RATIO` of Rotation's,
    // the one-rank FMM bit for bit.
    let split = match (counts.first(), counts.last()) {
        (Some(&(low, _)), Some(&(high, _))) if low < high => Some((low + high) as f64 / 2.0),
        _ => None,
    };
    if let Some(r) = split {
        let named = auto.clone().tune(|t| {
            t.m2l_max_degree(0).yukawa_m2l_costs(Some(YukawaM2lCosts {
                waves: [0.0, 0.0, 1.0],
                rotation: [0.0, r, 0.0],
                batched: [0.0; 4],
            }))
        });
        let (fmm, output) = run(&named, &inputs, kind, comm);
        let (mut some_kept, mut some_left) = (false, false);
        for &(waves, level) in &counts {
            let kept = fmm.report().operator().m2l_on(level) == HelmholtzM2l::PlaneWave;
            assert_eq!(
                kept,
                waves as f64 <= r,
                "{name}, split at {r}, level {level}"
            );
            some_kept |= kept;
            some_left |= !kept;
        }
        assert!(
            some_kept && some_left,
            "{name}: the split keeps some and leaves some"
        );
        drop(fmm);
        let (phi, grad) = errors(scenario, &inputs, &output, 0, comm);
        assert!(
            phi < scenario.bound && grad < scenario.bound,
            "{name}, split: φ {phi:.2e}, ∇φ {grad:.2e}"
        );
        assert!(
            phi <= PLANE_WAVE_RATIO * rotation_phi && grad <= PLANE_WAVE_RATIO * rotation_grad,
            "{name}, split: φ {phi:.2e}, ∇φ {grad:.2e} against Rotation's {rotation_phi:.2e}, \
             {rotation_grad:.2e}"
        );
        check_one_rank(
            &format!("{name}, split"),
            &named,
            &inputs,
            kind,
            &output,
            comm,
        );
        if rank == 0 {
            println!("{name}: split at {r} waves per direction, levels {counts:?}");
        }
    }
    // Dear waves: Auto without waves.
    let (_, dear) = run(
        &auto
            .clone()
            .tune(|t| t.yukawa_m2l_costs(Some(DEAR_YUKAWA_WAVES))),
        &inputs,
        kind,
        comm,
    );
    let (_, without) = run(&rule, &inputs, kind, comm);
    assert_same(&format!("{name}, dear waves"), &dear, &without, comm);
    (kept, left, same)
}

fn check_yukawa(scenario: &Scenario, comm: &SimpleCommunicator) {
    let rank = comm.rank();
    let kind = scenario.charges;
    let inputs = Inputs::new(scenario, 1, comm);
    let (_, rotation) = run(&builder(scenario), &inputs, kind, comm);
    let (fmm, auto) = run(&default_builder(scenario), &inputs, kind, comm);
    assert_eq!(fmm.report().operator().m2l_choice(), HelmholtzM2l::Auto);
    // Yukawa's Batched rule (Helmholtz CH2.1d3a): its own crossover and m*, agreed over the
    // ranks; no waves under Auto.
    let own = auto_yukawa_batched_max_degree(Isa::detect()) as u64;
    let mut agreed = 0u64;
    comm.all_reduce_into(&own, &mut agreed, SystemOperation::min());
    assert_eq!(
        fmm.report().m2l_max_degree(),
        Some(agreed as usize),
        "Yukawa's crossover"
    );
    assert_eq!(
        fmm.report().m2l_plane_wave_min_degree(),
        None,
        "no waves under Auto"
    );
    let levels = check_yukawa_auto_levels(scenario.name, &fmm);
    drop(fmm);
    let (phi, grad) = difference(&auto, &rotation, comm);
    if rank == 0 {
        println!(
            "{}: Auto's levels {levels:?}, against Rotation φ {phi:.2e}, ∇φ {grad:.2e}",
            scenario.name
        );
    }
    assert!(
        phi <= DENSE_TOLERANCE && grad <= DENSE_TOLERANCE,
        "{}: Auto against Rotation: φ {phi:e}, ∇φ {grad:e}",
        scenario.name
    );

    let k = Wavenumber::new(scenario.k.0, scenario.k.1).unwrap();
    let defaults = HelmholtzFmmBuilder::new(k, scenario.degrees.clone())
        .charges(kind)
        .gradients(scenario.gradients)
        .domain(PhysicalBox::new([0.0, 0.0, 0.0, 1.0, 1.0, 1.0]));
    let (fmm, output) = run(&defaults, &inputs, kind, comm);
    assert_eq!(fmm.report().operator().diagonal(), HelmholtzDiagonal::Auto);
    check_yukawa_auto_levels(&format!("{}: the defaults", scenario.name), &fmm);
    for level in 0..fmm.nlevels() {
        assert!(
            fmm.report().operator().diagonal_classes(level).is_none(),
            "level {level}"
        );
    }
    // Pruning by default on Yukawa with a tolerance (Helmholtz CH2.3c): the default threshold,
    // the levels its rule gives from the agreed coarsest occupied leaf level.
    assert_eq!(
        fmm.report().pruning(),
        Pruning::Threshold(DEFAULT_PRUNING_THRESHOLD)
    );
    // The agreed coarsest occupied leaf level (every rank's leaves summed), before any assert.
    let local: Vec<u64> = fmm
        .report()
        .leaves_by_level()
        .iter()
        .map(|counts| counts[1] as u64)
        .collect();
    let mut occupied = vec![0u64; local.len()];
    comm.all_reduce_into(&local[..], &mut occupied[..], SystemOperation::sum());
    let leaf_level = occupied
        .iter()
        .position(|&c| c > 0)
        .expect("an occupied leaf");
    // At least the first clause's levels (the spacing clause's, the default since Helmholtz group D,
    // can only add; `check_pruning_spacing` checks its exact levels).
    let first = match scenario.degrees {
        Degrees::Tolerance(epsilon) => pruned_levels(
            &k,
            fmm.domain(),
            epsilon,
            DEFAULT_PRUNING_THRESHOLD,
            leaf_level,
        ),
        _ => 0,
    };
    if rank == 0 {
        println!(
            "{}: the library's defaults prune {} levels (the first clause {first})",
            scenario.name,
            fmm.report().pruned_levels()
        );
    }
    assert!(
        fmm.report().pruned_levels() >= first && fmm.report().pruned_levels() <= fmm.nlevels(),
        "{}: the default's levels {} against the first clause's {first}",
        scenario.name,
        fmm.report().pruned_levels()
    );
    // The default's degrees carry the Yukawa term with gradients (CH2.3d1's, its damping lowered and
    // made the default in Helmholtz CH2.3d2) and the plateau without (Helmholtz CH2.3h): the default
    // rule's degrees for the outputs asked on the FMM's domain, never below the plateau.
    if let Degrees::Tolerance(epsilon) = scenario.degrees {
        let expected = scenario
            .degrees
            .resolve_with(
                &DegreeRule::CALIBRATED.for_outputs(scenario.gradients),
                &k,
                fmm.domain(),
                fmm.nlevels(),
            )
            .unwrap();
        assert_eq!(fmm.degrees(), &expected[..], "{}", scenario.name);
        let plateau = DegreeRule::CH4_8B.plateau(epsilon);
        assert!(
            fmm.degrees()[2..].iter().all(|&p| p >= plateau),
            "{}: {:?} below the plateau {plateau}",
            scenario.name,
            fmm.degrees()
        );
        if rank == 0 {
            println!(
                "{}: the library's defaults' degrees {:?} (plateau {plateau})",
                scenario.name,
                fmm.degrees()
            );
        }
    }
    drop(fmm);
    let (phi, grad) = errors(scenario, &inputs, &output, 0, comm);
    if rank == 0 {
        println!(
            "{}: the library's defaults: relative L2 φ {phi:.2e}, ∇φ {grad:.2e}",
            scenario.name
        );
    }
    assert!(
        phi < scenario.bound && grad < scenario.bound,
        "{}: the defaults: φ {phi:.2e}, ∇φ {grad:.2e} against the direct sum",
        scenario.name
    );
    check_one_rank(
        &format!("{}: defaults", scenario.name),
        &defaults,
        &inputs,
        kind,
        &output,
        comm,
    );

    if kind == ChargeKind::Complex {
        let (re, im) = &inputs.charges[0];
        let split = Inputs {
            sources: inputs.sources.clone(),
            targets: inputs.targets.clone(),
            charges: vec![
                (re.clone(), vec![0.0; re.len()]),
                (im.clone(), vec![0.0; im.len()]),
            ],
        };
        let real = builder(&Scenario {
            charges: ChargeKind::Real,
            ..scenario.clone()
        })
        .vectors(2);
        let (_, as_real) = run(&real, &split, ChargeKind::Real, comm);
        assert_same(
            &format!(
                "{}: complex charges against two real vectors",
                scenario.name
            ),
            &rotation,
            &as_real,
            comm,
        );
    }
    if rank == 0 {
        println!("{}: Yukawa's checks passed", scenario.name);
    }
}

/// Yukawa's scenarios with pruned levels (Helmholtz CH2.3a): the cube with its leaves on level 3
/// (4,000 points, at most 32 per leaf), at κD = 300 and 10⁻⁶, where levels 0–2 go with a far field
/// e^{−37.5} below the kernel at the leaf width, and at κD = 100 and 10⁻³ with separate targets,
/// where they go at e^{−12.5} / 2 ≈ 1.9·10⁻⁶, so that level 2's V pairs are a measurable part of
/// the unpruned output; and the cube with a dense blob (8,000 points), whose coarsest occupied
/// leaves lie on level 3 but on the rank that holds the blob deeper, so that the ranks' own
/// coarsest levels differ from the agreed one.
fn pruning_scenarios() -> Vec<Scenario> {
    vec![
        Scenario {
            name: "Yukawa, cube, κD = 300, ε = 1e-6, real charges, gradients",
            layout: Layout::Cube,
            n: (4000, None),
            k: (0.0, 300.0),
            degrees: Degrees::Tolerance(1e-6),
            bound: ERROR_FACTOR * 1e-6,
            charges: ChargeKind::Real,
            gradients: true,
            debug: true,
            empty_rank0: false,
        },
        Scenario {
            name: "Yukawa, cube, κD = 100, ε = 1e-3, complex charges, separate targets",
            layout: Layout::Cube,
            n: (4000, Some(1500)),
            k: (0.0, 100.0),
            degrees: Degrees::Tolerance(1e-3),
            bound: ERROR_FACTOR * 1e-3,
            charges: ChargeKind::Complex,
            gradients: false,
            debug: true,
            empty_rank0: true,
        },
        Scenario {
            name: "Yukawa, cube and blob, κD = 300, ε = 1e-6, real charges",
            layout: Layout::CubeAndBlob,
            n: (8000, None),
            k: (0.0, 300.0),
            degrees: Degrees::Tolerance(1e-6),
            bound: ERROR_FACTOR * 1e-6,
            charges: ChargeKind::Real,
            gradients: false,
            debug: true,
            empty_rank0: false,
        },
    ]
}

/// The pruning's second clause, by the points' spacing (Helmholtz CH2.3g), on `scenario` (sources and
/// targets the same points) at the default θ_D: the pruned levels `pruned_levels_by_spacing`'s from
/// the coarsest occupied leaf and the mean points per occupied leaf (summed over the ranks), the same
/// on every rank and at least the first clause's; within the bound against the direct sum; the pair
/// bodies and 2 threads bit for bit, and on P ranks the one-rank FMM. Returns whether a level holding
/// a leaf was pruned.
fn check_pruning_spacing(scenario: &Scenario, comm: &SimpleCommunicator) -> bool {
    assert!(
        scenario.n.1.is_none(),
        "{}: targets the sources",
        scenario.name
    );
    let name = format!("{}: pruning by the spacing", scenario.name);
    let kind = scenario.charges;
    let inputs = Inputs::new(scenario, 1, comm);
    let first = builder(scenario).tune(|t| t.pruning(Pruning::default()));
    let spacing = first.clone().tune(|t| t.pruning_spacing(true));
    let (fmm, _) = run(&first, &inputs, kind, comm);
    let n_first = fmm.report().pruned_levels();
    drop(fmm);
    let (fmm, output) = run(&spacing, &inputs, kind, comm);
    let n = fmm.report().pruned_levels();
    let local: Vec<u64> = fmm
        .report()
        .leaves_by_level()
        .iter()
        .map(|counts| counts[1] as u64)
        .collect();
    let mut occupied = vec![0u64; local.len()];
    comm.all_reduce_into(&local[..], &mut occupied[..], SystemOperation::sum());
    let leaf_level = occupied
        .iter()
        .position(|&c| c > 0)
        .expect("a leaf holds a point");
    let leaves: u64 = occupied.iter().sum();
    let points = global_sum(inputs.sources.len() as f64, comm);
    let Degrees::Tolerance(epsilon) = scenario.degrees else {
        panic!("{name}: a tolerance")
    };
    let k = Wavenumber::new(scenario.k.0, scenario.k.1).unwrap();
    let want = pruned_levels_by_spacing(
        &k,
        fmm.domain(),
        epsilon,
        DEFAULT_PRUNING_THRESHOLD,
        leaf_level,
        fmm.nlevels(),
        points / leaves as f64,
    );
    let (mut low, mut high) = (0u64, 0u64);
    comm.all_reduce_into(&(n as u64), &mut low, SystemOperation::min());
    comm.all_reduce_into(&(n as u64), &mut high, SystemOperation::max());
    assert_eq!(
        (low, high),
        (n as u64, n as u64),
        "{name}: the levels differ over the ranks"
    );
    assert_eq!(n, want, "{name}: the rule's levels");
    assert!(
        n >= n_first,
        "{name}: {n} below the first clause's {n_first}"
    );
    let nlevels = fmm.nlevels();
    drop(fmm);
    let (phi, grad) = errors(scenario, &inputs, &output, 0, comm);
    if comm.rank() == 0 {
        println!(
            "{name}: {n} levels pruned of {nlevels} (the first clause {n_first}; occupied leaves \
             from level {leaf_level}, {:.1} points each), φ {phi:.2e}, ∇φ {grad:.2e}",
            points / leaves as f64
        );
    }
    assert!(
        phi < scenario.bound && grad < scenario.bound,
        "{name}: φ {phi:.2e}, ∇φ {grad:.2e} against the direct sum"
    );
    let (_, pairs) = run(
        &spacing.clone().tune(|t| t.pair_calls(true)),
        &inputs,
        kind,
        comm,
    );
    assert_same(&format!("{name}, the pair bodies"), &pairs, &output, comm);
    let (_, threaded) = run(&spacing.clone().threads(2), &inputs, kind, comm);
    assert_same(&format!("{name}, 2 threads"), &threaded, &output, comm);
    check_one_rank(&name, &spacing, &inputs, kind, &output, comm);
    n > leaf_level
}

/// Yukawa's term on trees sparser than its calibration's (Helmholtz CH2.3i, CH2.3k) on `scenario` (sources
/// and targets the same points, a Yukawa tolerance) under Rotation, at 2 points per leaf. The tree's counts
/// (`HelmholtzReport::tree_shape`): its mean points per occupied leaf the test's (summed over the ranks), its
/// growth that of the one-rank FMM over the union of the points (the counts are the tree's on any rank count),
/// below g_c on a surface and at least g_c in a volume (`volume`). The default rule's degrees
/// `DegreeRule::for_leaves`' at those counts. On a surface they are at least the rule before CH2.3i's
/// (`DegreeRule::CH2_3H`) on every level, within the bound against the direct sum, and 2 threads the one-thread
/// output bit for bit; at the scenario's own 32-point leaves (mean above the factor's reference) the
/// default's output is CH2.3h's bit for bit. In a volume the default's output is CH2.3h's bit for bit. On P ranks
/// both the one-rank FMM bit for bit. In a volume CH2.3i's
/// rule (`DegreeRule::CH2_3I`, the factor on every tree) has degrees at least the default's. Returns whether a
/// level's degree rose: above CH2.3h's on a surface, under CH2.3i's rule in a volume.
fn check_sparse_leaves(scenario: &Scenario, volume: bool, comm: &SimpleCommunicator) -> bool {
    assert!(
        scenario.n.1.is_none(),
        "{}: targets the sources",
        scenario.name
    );
    let name = format!("{}: the term on sparse trees", scenario.name);
    let kind = scenario.charges;
    let inputs = Inputs::new(scenario, 1, comm);
    let k = Wavenumber::new(scenario.k.0, scenario.k.1).unwrap();
    assert_eq!(k.kind(), WavenumberKind::Yukawa, "{name}: Yukawa");
    let Degrees::Tolerance(epsilon) = scenario.degrees else {
        panic!("{name}: a tolerance")
    };
    let dense = builder(scenario).tune(|t| t.degree_rule(DegreeRule::CALIBRATED));
    if !volume {
        // The scenario's own leaves: the factor is 1, so the default is CH2.3h's rule bit for bit.
        let (fmm, dense_output) = run(&dense, &inputs, kind, comm);
        let dense_degrees = fmm.degrees().to_vec();
        drop(fmm);
        let (fmm, before) = run(
            &builder(scenario).tune(|t| t.degree_rule(DegreeRule::CH2_3H)),
            &inputs,
            kind,
            comm,
        );
        assert_eq!(
            fmm.degrees(),
            &dense_degrees[..],
            "{name}: dense, the degrees"
        );
        drop(fmm);
        assert_same(&format!("{name}, dense"), &dense_output, &before, comm);
    }
    // Two points per leaf.
    let sparse = dense.clone().max_points_per_leaf(2);
    let (fmm, before) = run(
        &sparse.clone().tune(|t| t.degree_rule(DegreeRule::CH2_3H)),
        &inputs,
        kind,
        comm,
    );
    let old = fmm.degrees().to_vec();
    drop(fmm);
    let (fmm, output) = run(&sparse, &inputs, kind, comm);
    let local: u64 = fmm
        .report()
        .leaves_by_level()
        .iter()
        .map(|counts| counts[1] as u64)
        .sum();
    let mut occupied = 0u64;
    comm.all_reduce_into(&local, &mut occupied, SystemOperation::sum());
    let mean = global_sum(inputs.sources.len() as f64, comm) / occupied as f64;
    let tree = fmm.report().tree_shape();
    assert_eq!(tree.mean_points, mean, "{name}: the mean points");
    let g_c = CH2_3K_SPARSE.volume_growth.expect("a volume growth");
    let growth = tree.growth.expect("a growth");
    assert_eq!(growth >= g_c, volume, "{name}: the growth {growth}");
    // The one-rank FMM over the union of the points reads the same counts.
    if comm.size() > 1 {
        let union_inputs = Inputs {
            sources: union_points(&inputs.sources, comm).0,
            targets: union_points(&inputs.targets, comm).0,
            charges: inputs
                .charges
                .iter()
                .map(|(re, im)| (union(re, comm).0, union(im, comm).0))
                .collect(),
        };
        let one = SimpleCommunicator::self_comm();
        let (single, _) = run(&sparse.clone().threads(1), &union_inputs, kind, &one);
        assert_eq!(
            single.report().tree_shape(),
            tree,
            "{name}: the counts on one rank"
        );
    }
    check_one_rank(&name, &sparse, &inputs, kind, &output, comm);
    let want = Degrees::Tolerance(epsilon)
        .resolve_levels(
            &DegreeRule::CALIBRATED.for_leaves(tree),
            &k,
            fmm.domain(),
            fmm.nlevels(),
        )
        .unwrap();
    assert_eq!(fmm.degrees(), &want.degrees[..], "{name}: the degrees");
    assert_eq!(
        fmm.report().operator().level_tolerances(),
        want.tolerances.as_ref(),
        "{name}: the tolerances"
    );
    let degrees = fmm.degrees().to_vec();
    drop(fmm);
    let mut rose = false;
    if volume {
        assert_eq!(degrees, old, "{name}: a volume keeps CH2.3h's degrees");
        assert_same(&format!("{name}, CH2.3h's"), &output, &before, comm);
        let (fmm, _) = run(
            &sparse.clone().tune(|t| t.degree_rule(DegreeRule::CH2_3I)),
            &inputs,
            kind,
            comm,
        );
        for (l, (&p, &q)) in fmm.degrees().iter().zip(&degrees).enumerate() {
            assert!(p >= q, "{name}, level {l}: CH2.3i's {p} below {q}");
            rose |= p > q;
        }
        if comm.rank() == 0 {
            println!(
                "{name}: {mean:.2} points per occupied leaf, growth {growth:.2}, degrees {degrees:?} \
                 (CH2.3i's {:?})",
                fmm.degrees()
            );
        }
        return rose;
    }
    for (l, (&p, &q)) in degrees.iter().zip(&old).enumerate() {
        assert!(p >= q, "{name}, level {l}: {p} below CH2.3h's {q}");
        rose |= p > q;
    }
    let (phi, grad) = errors(scenario, &inputs, &output, 0, comm);
    if comm.rank() == 0 {
        println!(
            "{name}: {mean:.2} points per occupied leaf, growth {growth:.2}, degrees {degrees:?} \
             (CH2.3h's {old:?}), φ {phi:.2e}, ∇φ {grad:.2e}"
        );
    }
    assert!(
        phi < scenario.bound && grad < scenario.bound,
        "{name}: φ {phi:.2e}, ∇φ {grad:.2e} against the direct sum"
    );
    let (_, threaded) = run(&sparse.clone().threads(2), &inputs, kind, comm);
    assert_same(&format!("{name}, 2 threads"), &threaded, &output, comm);
    rose
}

/// Auto's waves near their floor (Helmholtz CH2.3j) on a Yukawa `scenario` at a tolerance, at
/// `leaf` points per leaf, under Auto with the waves (every candidate kept, `FREE_YUKAWA_WAVES`) and
/// the calibrated degree rule: under `floor`
/// (the default [`WaveFloor`], or a named factor) each level keeps [`WaveFloor::Kept`]'s precision but where `below_range` reads its
/// ε_l (Kept's own tolerances) below the waves' range, where it has none; Kept's output bit for bit
/// where no level is left out; within the scenario's bound against the direct sum (ERROR_FACTOR ε;
/// within ε on the campaign's trees is the report's, CH2.3j); 2 threads and the one-rank FMM bit for
/// bit. Prints the smallest ε_l / ε of Kept's wave levels. Returns whether some level's waves were
/// left out.
fn check_wave_floor(
    scenario: &Scenario,
    leaf: usize,
    floor: WaveFloor,
    comm: &SimpleCommunicator,
) -> bool {
    let name = format!("{}: the waves' floor", scenario.name);
    let inputs = Inputs::new(scenario, 1, comm);
    let kind = scenario.charges;
    let Degrees::Tolerance(epsilon) = scenario.degrees else {
        panic!("{name}: a tolerance")
    };
    let auto = default_builder(scenario)
        .max_points_per_leaf(leaf)
        .tune(|t| {
            t.degree_rule(DegreeRule::CALIBRATED)
                .auto_plane_wave(true)
                .wave_floor(floor)
                // Every candidate level keeps its waves, so the levels do not read the machine class
                // (on x86 the class's costs take the sphere's tightest level off the waves).
                .yukawa_m2l_costs(Some(FREE_YUKAWA_WAVES))
        });
    let kept = auto.clone().tune(|t| t.wave_floor(WaveFloor::Kept));
    let (fmm, kept_output) = run(&kept, &inputs, kind, comm);
    let op = fmm.report().operator();
    assert_eq!(op.wave_floor(), WaveFloor::Kept, "{name}: Kept named");
    let kept_precisions: Vec<Option<Precision>> = (0..fmm.nlevels())
        .map(|l| op.plane_wave_precision(l))
        .collect();
    let tolerances = op.level_tolerances().cloned().expect("a tolerance");
    let tightest = (0..kept_precisions.len())
        .filter(|&l| kept_precisions[l].is_some())
        .map(|l| tolerances.level(l) / epsilon)
        .fold(f64::INFINITY, f64::min);
    drop(fmm);
    let (fmm, output) = run(&auto, &inputs, kind, comm);
    let op = fmm.report().operator();
    assert_eq!(op.wave_floor(), floor, "{name}: the setting");
    let mut left = Vec::new();
    for (l, kept) in kept_precisions.iter().enumerate() {
        let below = floor.below_range(epsilon, tolerances.level(l));
        assert_eq!(
            op.plane_wave_precision(l),
            kept.filter(|_| !below),
            "{name}, level {l}: ε_l {:.2e}",
            tolerances.level(l)
        );
        if kept.is_some() && below {
            left.push(l);
        }
    }
    drop(fmm);
    if left.is_empty() {
        assert_same(&format!("{name}, Kept's"), &output, &kept_output, comm);
    }
    let (phi, grad) = errors(scenario, &inputs, &output, 0, comm);
    let (kept_phi, kept_grad) = errors(scenario, &inputs, &kept_output, 0, comm);
    if comm.rank() == 0 {
        println!(
            "{name}: Kept's smallest ε_l / ε on its wave levels {tightest:.2e}, waves left out on \
             levels {left:?}, φ {phi:.3e} (Kept {kept_phi:.3e}), ∇φ {grad:.3e} (Kept {kept_grad:.3e})"
        );
    }
    assert!(
        phi < scenario.bound && grad < scenario.bound,
        "{name}: φ {phi:.2e}, ∇φ {grad:.2e} against the direct sum"
    );
    let (_, threaded) = run(&auto.clone().threads(2), &inputs, kind, comm);
    assert_same(&format!("{name}, 2 threads"), &threaded, &output, comm);
    check_one_rank(&name, &auto, &inputs, kind, &output, comm);
    !left.is_empty()
}

/// Real k with a pruning threshold (Helmholtz CH2.3a): nothing pruned, the output the setting
/// off's bit for bit. Complex k prunes since Helmholtz CH5.1a (`check_pruning` in the core,
/// `helmholtz_fmm.rs`).
fn check_no_pruning(scenario: &Scenario, comm: &SimpleCommunicator) {
    let kind = scenario.charges;
    let inputs = Inputs::new(scenario, 1, comm);
    let off = builder(scenario);
    let (_, unpruned) = run(&off, &inputs, kind, comm);
    let (fmm, output) = run(
        &off.clone().tune(|t| t.pruning(Pruning::Threshold(1e10))),
        &inputs,
        kind,
        comm,
    );
    assert_eq!(fmm.report().pruned_levels(), 0, "{}", scenario.name);
    drop(fmm);
    assert_same(
        &format!("{}: a pruning threshold", scenario.name),
        &output,
        &unpruned,
        comm,
    );
}

/// The pruned levels left out of the exchanges (Helmholtz CH2.3e) on `scenario` at θ_D = 1 (more than
/// levels 0 and 1 pruned): the output `exchange_zeros(true)`'s (the exchanges before CH2.3e) bit for bit
/// on every rank, and the values the exchanges send per evaluation (`HelmholtzReport::exchange_values`,
/// the reduction's, the top's, the multipole exchange's and the assigned locals', summed over the ranks)
/// no more than theirs, the same on one rank (nothing exchanged). Returns the values left out, summed
/// over the ranks.
fn check_pruned_exchanges(scenario: &Scenario, comm: &SimpleCommunicator) -> usize {
    let kind = scenario.charges;
    let inputs = Inputs::new(scenario, 1, comm);
    let pruning = builder(scenario).tune(|t| t.pruning(Pruning::Threshold(1.0)));
    let zeros = pruning.clone().tune(|t| t.exchange_zeros(true));
    let sent = |fmm: &HelmholtzFmm<'_, f64>| {
        let x = fmm.report().exchange_values();
        global_sum(
            (x.sent_reduction + x.sent_multipoles + x.sent_locals) as f64,
            comm,
        ) as usize
    };
    let (fmm, output) = run(&pruning, &inputs, kind, comm);
    let n = fmm.report().pruned_levels();
    assert!(
        n > 2,
        "{}: no level with V pairs pruned ({n})",
        scenario.name
    );
    let left_out = sent(&fmm);
    drop(fmm);
    let (fmm, with_zeros) = run(&zeros, &inputs, kind, comm);
    let moved = sent(&fmm);
    drop(fmm);
    assert_same(
        &format!("{}: the pruned levels' zeros exchanged", scenario.name),
        &output,
        &with_zeros,
        comm,
    );
    assert!(
        left_out <= moved,
        "{}: {left_out} values sent without the zeros, {moved} with them",
        scenario.name
    );
    if comm.size() == 1 {
        assert_eq!(moved, 0, "{}: an exchange on one rank", scenario.name);
    }
    if comm.rank() == 0 {
        println!(
            "{}: {n} levels pruned, values sent per evaluation {moved} with their zeros, {left_out} \
             without",
            scenario.name
        );
    }
    moved - left_out
}

#[test]
fn helmholtz_yukawa() {
    let (universe, provided) = mpi::initialize_with_threading(Threading::Funneled)
        .expect("MPI initialises once per test executable");
    assert!(
        provided >= Threading::Funneled,
        "MPI provides {provided:?}, below Funneled"
    );
    let comm = universe.world();
    let start = Instant::now();
    // Yukawa (CH2.1b): every scenario's checks, two vectors and its own; the P2P kernels with
    // real charges and gradients; Dense against Rotation in the Laplace limit at degree 8.
    for scenario in yukawa_scenarios() {
        check(&scenario, &comm);
        check_vectors(&scenario, &comm);
        check_yukawa(&scenario, &comm);
        check_leaf_kernel(&scenario, &comm);
    }
    // `check`'s guarantees under the library's defaults, only the tree named (review 2026-12-08,
    // T10; group H): κD = 1 with rank 0 empty.
    check_shipped(&yukawa_scenarios()[0], &comm);
    // Auto's Batched rule on Yukawa (CH2.1d3a): the split by degree on the κD = 0.01 cube (levels
    // 2 and 3 with M2L), the term on the κD = 1 cube with rank 0 empty.
    check_auto(&yukawa_scenarios()[2], &comm);
    check_batched_term(&yukawa_scenarios()[0], &comm);
    check_kernels(&yukawa_scenarios()[0], &comm);
    let dense = check_tables(&yukawa_scenarios()[2], HelmholtzM2l::Dense, None, &comm);
    // Yukawa's Classes and Batched (CH2.1d1): Batched Dense's output bit for bit (one plane).
    check_tables(&yukawa_scenarios()[2], HelmholtzM2l::Classes, None, &comm);
    check_tables(
        &yukawa_scenarios()[2],
        HelmholtzM2l::Batched,
        Some(&dense),
        &comm,
    );
    let dense = check_tables(&yukawa_scenarios()[1], HelmholtzM2l::Dense, None, &comm);
    check_tables(
        &yukawa_scenarios()[1],
        HelmholtzM2l::Batched,
        Some(&dense),
        &comm,
    );
    check_rcr_split(&yukawa_scenarios()[1], &comm);
    // Yukawa's exponential M2L (CH2.1d2): `check_plane_wave` on Yukawa's scenarios, a strongly
    // damped cube and the clusters at 10⁻⁷ (raised levels).
    for scenario in yukawa_plane_wave_scenarios() {
        check_plane_wave(&scenario, false, &comm);
    }
    // Yukawa's waves by the degree rule's term (CH2.1d2b): the default rule's degrees, each
    // level's precision and resolving degree by the term's tolerance.
    let mut tightened = false;
    for scenario in yukawa_term_scenarios() {
        tightened |= check_yukawa_term_waves(&scenario, &comm);
    }
    assert!(tightened, "no level's waves took a tolerance below ε");
    // Auto's waves on Yukawa by the cost model (CH2.1d3b): the term's scenarios and the strongly
    // damped cube at κD = 150.
    let (mut kept, mut left, mut same) = (false, false, false);
    for scenario in yukawa_term_scenarios()
        .into_iter()
        .chain([yukawa_plane_wave_scenarios()[3].clone()])
    {
        let (k, l, s) = check_yukawa_auto_waves(&scenario, &comm);
        kept |= k;
        left |= l;
        same |= s;
    }
    assert!(same, "free waves ran PlaneWave's levels on no scenario");
    // Yukawa's near-rule constants (CH2.1d3c1) on the cube at κD = 1 (gradients, rank 0 empty)
    // and the clusters at κD = 30 (complex charges, no gradients); real and complex k keep the
    // complex path's.
    let mut converted = 0;
    for scenario in &yukawa_scenarios()[..2] {
        converted += check_yukawa_near_costs(scenario, &comm);
    }
    assert!(converted > 0, "Yukawa's near rules converted no pair");
    // The V rule on Yukawa priced by the M2L run (CH2.1d3c2): the term's scenarios and the
    // strongly damped cube at κD = 150; real and complex k ignore it.
    let (mut replanned, mut compared, mut raised_named) = (false, false, false);
    let mut after_replanned = false;
    for scenario in yukawa_term_scenarios()
        .into_iter()
        .chain([yukawa_plane_wave_scenarios()[3].clone()])
    {
        let (r, c, n, a) = check_yukawa_v_chosen(&scenario, &comm);
        replanned |= r;
        compared |= c;
        raised_named |= n;
        after_replanned |= a;
    }
    assert!(
        after_replanned,
        "VAfterPlan::RaisedLevels on top of Chosen built no second plan"
    );
    assert!(replanned, "Chosen built no second plan");
    assert!(raised_named, "named PlaneWave raised no Yukawa level");
    assert!(compared, "no Chosen run had the rules off's M2L per level");
    // The assigned `Global` locals (CH8.6b; the core's `check_global_locals` runs the other paths) under
    // `YukawaVPrice::Chosen`, whose replan the rule's plan follows: the V rule by the M2L run at the
    // machine's, free and dear waves on a cube and blob at κD = 30 and the term's scenarios, 8 points
    // per leaf (deep blocks), until a build plans twice (and from 4 ranks leaves a box to another rank).
    let blob = Scenario {
        name: "Yukawa, cube and blob, κD = 30, ε = 1e-6, complex charges, gradients",
        k: (0.0, 30.0),
        degrees: Degrees::Tolerance(1e-6),
        bound: ERROR_FACTOR * 1e-6,
        ..blob_scenario()
    };
    let mut chosen = None;
    'search: for scenario in [blob].into_iter().chain(yukawa_term_scenarios()) {
        for (costs_name, costs) in [
            ("the machine's", None),
            ("free", Some(FREE_YUKAWA_WAVES)),
            ("dear", Some(DEAR_YUKAWA_WAVES)),
        ] {
            let builder = default_builder(&scenario)
                .tune(|t| {
                    t.degree_rule(DegreeRule::CALIBRATED)
                        .auto_plane_wave(true)
                        .near_v(VNear::CostModel)
                        .v_costs(Some(V_COSTS_NEON))
                        .v_raised_price(VRaisedPrice::PerBox)
                        .yukawa_m2l_costs(costs)
                        .yukawa_v_price(YukawaVPrice::Chosen)
                })
                .max_points_per_leaf(8);
            let label = format!("Chosen, {costs_name} waves");
            let got = check_global_locals(&label, &scenario, builder, &comm);
            if got.yukawa_replanned && (comm.size() < 4 || got.left > 0) {
                chosen = Some(got);
                break 'search;
            }
        }
    }
    assert!(
        chosen.is_some(),
        "no Chosen case of the assigned locals planned twice (and left a box from 4 ranks)"
    );
    check_yukawa_v_price_ignored(&scenarios()[0], &comm);
    check_yukawa_v_price_ignored(&scenarios()[1], &comm);
    // Complex k (the cube at kD = 20 + 2i) and real k (the cube at kD = 1).
    check_complex_near_costs(&scenarios()[0], &comm);
    check_complex_near_costs(&scenarios()[1], &comm);
    if comm.rank() == 0 {
        println!(
            "Auto's waves on Yukawa at the machine's costs: kept some {kept}, left some {left}"
        );
    }
    // The pruning of Yukawa's coarse levels (CH2.3a); real k prunes nothing (complex k: the core).
    let mut differs = false;
    for scenario in pruning_scenarios() {
        differs |= check_pruning(&scenario, &comm);
    }
    // The blob's rank holds only deep leaves, so the agreement over the ranks decides.
    assert!(
        comm.size() == 1 || differs,
        "every rank's own coarsest occupied leaf level is the agreed one"
    );
    check_no_pruning(&scenarios()[1], &comm);
    // The pruned levels left out of the exchanges (CH2.3e): on several ranks some zeros left out.
    let mut zeros_left_out = 0usize;
    for scenario in [
        pruning_scenarios()[0].clone(),
        pruning_scenarios()[2].clone(),
    ] {
        zeros_left_out += check_pruned_exchanges(&scenario, &comm);
    }
    assert!(
        comm.size() == 1 || zeros_left_out > 0,
        "the pruned levels' zeros were exchanged"
    );
    // The second clause (CH2.3g): the dense cube at κD = 300 (its leaf level pruned) and the cube and
    // blob (leaves on several levels).
    let mut leaf_pruned = false;
    for scenario in [
        pruning_scenarios()[0].clone(),
        pruning_scenarios()[2].clone(),
    ] {
        leaf_pruned |= check_pruning_spacing(&scenario, &comm);
    }
    assert!(leaf_pruned, "the spacing pruned no level holding a leaf");
    // Yukawa's term on sparse trees (CH2.3i): the sphere at κD = 300 and 10⁻⁶, real charges and
    // gradients, at 2 points per leaf.
    let sparse = Scenario {
        name: "Yukawa, sphere, κD = 300, ε = 1e-6, real charges, gradients",
        k: (0.0, 300.0),
        ..yukawa_term_scenarios()[2].clone()
    };
    assert!(
        check_sparse_leaves(&sparse, false, &comm),
        "no level's degree rose on the sparse tree"
    );
    // On a sparse volume (CH2.3k): the cube of 3,000 points at κD = 300 and 10⁻⁶, the factor dropped.
    let cube = Scenario {
        name: "Yukawa, cube, κD = 300, ε = 1e-6, real charges, gradients",
        layout: Layout::Cube,
        n: (3000, None),
        empty_rank0: false,
        ..sparse.clone()
    };
    assert!(
        check_sparse_leaves(&cube, true, &comm),
        "CH2.3i's rule raised no level of the sparse volume"
    );
    // Auto's waves near their floor (CH2.3j): the sparse sphere at κD = 1000 and 10⁻⁸ under F = 1000
    // leaves some levels' waves out (its tightest wave level reads ε_l / ε = 8.2·10⁻⁴: the default's
    // F = 1500 leaves none on a tree this small, and at κD = 2000 the tightest levels are pruned or
    // past the damping bound); under the default at 10⁻⁷, and the dense sphere at 10⁻⁸, none
    // (Kept's bits).
    let floor = Scenario {
        name: "Yukawa, sphere, κD = 1000, ε = 1e-8, real charges, gradients, 2 per leaf",
        k: (0.0, 1000.0),
        degrees: Degrees::Tolerance(1e-8),
        bound: ERROR_FACTOR * 1e-8,
        ..sparse.clone()
    };
    assert!(
        check_wave_floor(&floor, 2, WaveFloor::Below(1000.0), &comm),
        "no level's waves were left out below their range"
    );
    for scenario in [
        Scenario {
            name: "Yukawa, sphere, κD = 1000, ε = 1e-7, real charges, gradients, 2 per leaf",
            degrees: Degrees::Tolerance(1e-7),
            bound: ERROR_FACTOR * 1e-7,
            ..floor.clone()
        },
        Scenario {
            name: "Yukawa, sphere, κD = 300, ε = 1e-8, real charges, gradients",
            k: (0.0, 300.0),
            degrees: Degrees::Tolerance(1e-8),
            bound: ERROR_FACTOR * 1e-8,
            ..yukawa_term_scenarios()[2].clone()
        },
    ] {
        let leaf = if scenario.k.1 == 1000.0 { 2 } else { 32 };
        assert!(
            !check_wave_floor(&scenario, leaf, WaveFloor::default(), &comm),
            "{}: waves left out",
            scenario.name
        );
    }
    // The degrees without gradients (CH2.3h): Yukawa on the sphere at κD = 30 and the clusters at
    // κD = 30 (whose term tightens the levels), complex k on the cube at kD = 20 + 2i.
    let mut fell = false;
    for scenario in [
        yukawa_term_scenarios()[2].clone(),
        yukawa_term_scenarios()[1].clone(),
        scenarios()[0].clone(),
    ] {
        fell |= check_potentials_degrees(&scenario, &comm);
    }
    assert!(fell, "no level's degree fell without gradients");
    // Yukawa's waves halved (CH2.1d3d): the term's scenarios and the strongly damped cube at κD = 150;
    // real and complex k unchanged.
    let mut halved = false;
    for scenario in yukawa_term_scenarios()
        .into_iter()
        .chain([yukawa_plane_wave_scenarios()[3].clone()])
    {
        halved |= check_wave_halving(&scenario, &comm);
    }
    assert!(halved, "no level's waves were halved");
    check_wave_halving_real(&scenarios()[0], &comm);
    check_wave_halving_real(&scenarios()[1], &comm);
    // The V rule predicted before the one plan (CH2.1d3c3), against Chosen: the term's scenarios and
    // the strongly damped cube at κD = 150.
    let mut differed = false;
    for scenario in yukawa_term_scenarios()
        .into_iter()
        .chain([yukawa_plane_wave_scenarios()[3].clone()])
    {
        differed |= check_yukawa_v_predicted(&scenario, &comm);
    }
    if comm.rank() == 0 {
        println!(
            "the plan's own shapes chose otherwise than a prediction on some level: {differed}"
        );
    }
    if comm.rank() == 0 {
        println!(
            "helmholtz_yukawa on {} ranks: {:.1?}",
            comm.size(),
            start.elapsed()
        );
    }
}
