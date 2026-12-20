//! The Helmholtz FMM's M2L families on any number of ranks (Helmholtz CHA.8a, split from
//! `tests/helmholtz_fmm.rs`): its own executable, whose one test initialises MPI at
//! `Threading::Funneled`, over the scenarios and checks of `helmholtz_common/`.
//!
//! On two scenarios of `scenarios()` (the cube at kD = 20 + 2i with rank 0 empty, the clusters
//! at kD = 20 with p = 8 and separate targets) the Dense M2L (Helmholtz CH3.2a): within
//! `DENSE_TOLERANCE` of Rotation's output (relative L2 over every rank's targets) and the
//! scenario's bound of the
//! direct sum, 2 threads, pair by pair and the one-rank FMM bit for bit, and on the deeper
//! tree with the finest level's tables alone (RCR above) within `DENSE_TOLERANCE` of
//! Rotation's (at opt-level 0 every Dense check of the deeper tree runs that way: the dense
//! builds of p = 8 on four levels took about 20 s there). The Classes M2L (Helmholtz
//! CH3.2b) on the same two scenarios with the same checks within `DENSE_TOLERANCE`, every
//! level and the finest level alone in every build (16 offsets a level to build). The
//! Batched M2L (Helmholtz CH3.2c) on the same two scenarios with Dense's checks and its
//! opt-level-0 reduction (it builds Dense's tables), and against Dense's output of the same
//! levels: bit for bit with real multipoles (real k, real charges), within
//! `DENSE_TOLERANCE` with complex ones; with two vectors the level call against the pair
//! body bit for bit; and in the fused mode within `DENSE_TOLERANCE` of Rotation and Dense
//! and the one-rank FMM bit for bit. The rule per level (Helmholtz CH3.2d), `Auto`, on the
//! same two scenarios with one degree more on every level but the finest and the finest
//! level's degree as the crossover (fused Batched there, Rotation above, a split by degree on
//! the deeper tree): each level's M2L as the rule says, the fused mode, within
//! `DENSE_TOLERANCE` of Rotation of the same degrees and the scenario's bound of the direct
//! sum, 2 threads, pair by pair and the one-rank FMM bit for bit; the rule's
//! own crossover agreed alike on every rank, a named mode kept, and Auto the builder's
//! default (every other check names Rotation, its reference); these with the term of the
//! levels' V lists off (CH3.2d's rule). The term (Helmholtz CH4.0, `check_batched_term`):
//! the levels' shapes the same on every rank and the one-rank FMM's, m* the table agreed over
//! the ranks, each level Batched exactly where its estimate of the columns per read reaches it
//! (some level Rotation by the term alone), within `DENSE_TOLERANCE` of Rotation, 2 threads
//! and the one-rank FMM bit for bit; the library's default against the direct sum and the
//! one-rank FMM; Batched's blocks of 1, 7 and 64 targets at 1 and 2 threads (at opt-level 0
//! 1 at 1 and 7 at 2) the default's bits; the dense budget per rank the node budget over the
//! ranks per node. The exponential M2L
//! (Helmholtz CH6.1d), `PlaneWave`, on the same two scenarios: each level's precision as
//! the rule gives it (`tetraleaf_tables::helmholtz::plane_wave::merge::select`, at the
//! scenario's tolerance or its named degrees), the scenario's bound of the direct sum and
//! the errors within `PLANE_WAVE_RATIO` of Rotation's (Helmholtz CH6.1e), the level call
//! by merge and shift within `PLANE_PAIR_TOLERANCE` of its pair path (CH6.1c's
//! translation along the merge's direction), 2 threads and the one-rank FMM bit
//! for bit, vector v of two the one-vector FMM bit for bit, precisions named per level
//! (Rotation's level call bit for bit where every level names none). At opt-level 0 the
//! pair path of a tree with waves on several levels runs on the finest level's alone.
//! Merge and shift split by child and by parents (Helmholtz CH6.2f): each the default bit
//! for bit at 1 and 2 threads, by child at the buffer's floor and on P ranks the one-rank
//! FMM; the default split by child at 2 threads and never at 1; its parts timed.
//!
//! Below ε = 10⁻⁶ (Helmholtz CH6.1g, `check_resolving_degree`): the clusters at kD = 1 and
//! the cube at kD = 20 + 2i at 10⁻⁷ and 10⁻⁸ under PlaneWave's rule, each level with waves
//! at the resolving degree, within `PLANE_WAVE_RATIO` of Rotation's errors at the degrees
//! given, 2 threads and the one-rank FMM bit for bit, and the default (Auto) PlaneWave's
//! output at 10⁻⁸ and Rotation's at 10⁻⁷, bit for bit; and the same under
//! `PlaneWaveRaise::Leaves` and `PlaneWaveRaise::M2l` (Helmholtz CH6.1h: the raised levels'
//! translations to and from the parent, and under `M2l` their leaves' operators, at the
//! degrees given), each with its own errors within `PLANE_WAVE_RATIO` of Rotation's.
//!
//! The Rotation M2L by pairs (Helmholtz CH4.0i, `check_rcr_split`): on two scenarios
//! (complex k with complex charges and rank 0 empty; real k with real charges and separate
//! targets) `RcrSplit::Pairs` serially, on 2 threads with the default buffer and on 3 at the
//! budget's floor (one pair per thread, so rows span chunks), and `RcrSplit::Auto` at 20
//! threads (no level by pairs below the rule's degree), each bit for bit `RcrSplit::Boxes` at
//! one thread, with the counts of the level calls by pairs; two vectors; the library's M2L (Auto: waves and
//! Batched on some levels, Rotation on the rest); on P ranks the one-rank FMM.
//!
//! The diagonal M2L (Helmholtz CH4.2b1, `check_diagonal`): on the cube at kD = 40 + 2i and the
//! clusters at kD = 20, ε = 10⁻⁴ (the clusters' level 4 mixes the diagonal form and RCR),
//! under Rotation and the library's Auto, the errors against the direct sum within
//! `DIAGONAL_RATIO` (1.1) of the setting's without it, the classes the same on every rank,
//! 2 threads (4 in optimised builds) and chunk widths bit for bit, the one-rank FMM, two vectors each
//! the one-vector FMM, and the budget's floor Rotation's bits; where Auto leaves no RCR level,
//! the setting's output unchanged. Its opt-level-0 cost: about 110 s of the one-rank run on a loaded
//! M6 (load about 23), 8 s at CI's opt-level 1. Under Rotation also with interpolated transfer
//! functions, the library's default build since CH4.2c2's sign-off (Helmholtz CH4.2c2,
//! `check_interpolated`; the other checks name the direct build): each level's classes within
//! the direct build's, the errors within `DIAGONAL_RATIO` of Rotation's, 2 threads and the one-rank FMM bit
//! for bit. Under both settings the time rule (Helmholtz CH4.3b1, `check_diagonal_auto`), at
//! the machine's costs and at free ones (every level the bound reaches, Auto's levels with waves
//! included): the agreed shapes, the classes the same on every rank, the errors within
//! `DIAGONAL_RATIO` of the setting's without the form, the one-rank FMM bit for bit with its
//! shapes, and at free costs 2 threads and chunk widths bit for bit.
//!
//! The M2L overrides (Helmholtz CH4.4b, `check_m2l_override`; a measurement setting): on the
//! cube at kD = 40 + 2i and 10⁻⁷ under Auto at free form costs (level 2 the form, taken from the
//! waves; deeper levels with waves): no override the setting's bits; RCR on the form's level the
//! output of the time rule's RCR there (free RCR costs) bit for bit, and all its classes off the
//! same; some classes off: the rest on the form, the errors within `DIAGONAL_RATIO`; RCR on a
//! level with waves: no waves, the degree as run, the errors within `PLANE_WAVE_RATIO`; a degree
//! above it under the setting's M2L there: that degree, the other levels the setting's; under
//! Rotation with the form off, a level's degree named (RCR or the setting) the named degrees'
//! FMM (`Degrees::PerLevel`) bit for bit; 2 threads and the one-rank FMM bit for bit; a level
//! below 2 refused on every rank.
//!
//! An M2L left out (Helmholtz CH2.3f1, `check_m2l_off`; `OverrideM2l::Off`, a measurement setting):
//! on the cube at kD = 60 and at κD = 60 (Yukawa), 10⁻⁶, gradients, under Rotation with every leaf on
//! one level (the leaf rule's; on Yukawa level 3, named): every level's M2L left out the near field (the direct sum over each
//! target's leaf and its neighbours) within 10⁻¹² relative ℓ2; the near field plus each level's part
//! the output within 10⁻¹², every part above 10⁻¹⁰; a level beyond the tree the output bit for bit;
//! the one-rank FMM bit for bit.
//!
//! The bound's damping factor (Helmholtz CH5.1c2, `check_diagonal_damping`): on the cube at kD = 40 +
//! 30i, 10⁻⁴, under Rotation with the rule (the direct build) and under the library's Auto at free form
//! costs, `DampingFactor::RADII` takes every class S6's factor takes and more on some level, the errors
//! against the direct sum within `DIAGONAL_RATIO` of the form off, 2 threads and the one-rank FMM bit
//! for bit; S6's factor named is the default's bits.
//!
//! The waves only on the levels with V pairs (Helmholtz CH8.5, `check_wave_tables`): on the 10⁻⁸
//! scenarios of the resolving degree, under PlaneWave and the library's Auto with every V pair
//! between leaves converted (`VNear::Crossover(∞)`), a level with waves holds its tables exactly
//! where some rank has a V pair there, and keeps its M2L either way; the FMM with the tables on
//! every level with waves (the test hook, the tables before CH8.5) bit for bit with at least the
//! bytes; 2 threads and the one-rank FMM bit for bit.
//!
//! The diagonal form's time rule on raised levels (Helmholtz CH4.3b2a, `check_time_rule_raised`),
//! leaves on the form's levels (Helmholtz CH4.3e, `check_form_leaves`), the RCR tables in a store
//! (Helmholtz CH2.2a, `check_table_store`) and the M2L families in a store (Helmholtz CH2.2b3a,
//! `check_m2l_store`): each function's docs say what it checks.
//!
//! Every comparison is agreed by an all-reduce, so a failure fails every rank. Run by hand as
//! `helmholtz_fmm.rs`'s module docs say.

use std::time::{Duration, Instant};

use mpi::Threading;
use mpi::collective::SystemOperation;
use mpi::topology::SimpleCommunicator;
use mpi::traits::{Communicator, CommunicatorCollectives};
use tetraleaf_exec::fmm::OperatorKind;
use tetraleaf_exec::helmholtz::rules::{
    D11_C_LEAF, DEFAULT_C_LEAF, DEFAULT_DIAGONAL_BUILD, auto_plane_wave_min_degree,
    build_load_factor, default_form_choice, table_build_costs,
};
use tetraleaf_exec::helmholtz::{
    ChargeKind, DampingFactor, DegreeRule, Degrees, DiagonalCosts, DiagonalTimes, FormChoice,
    HelmholtzDiagonal, HelmholtzFmm, HelmholtzFmmBuilder, HelmholtzFmmError, HelmholtzM2l,
    HelmholtzTuning, LevelM2l, M2lOverride, NodeTables, Output, OverrideError, OverrideM2l,
    Pruning, TableStores, TransferBuild, VNear, Wavenumber, WxNear,
};
use tetraleaf_exec::operator::{Isa, P2pChoice};
use tetraleaf_node::Node;
use tetraleaf_octree::PhysicalBox;
use tetraleaf_ref::helmholtz::p2p;
use tetraleaf_tables::helmholtz::plane_wave::merge::{plane_wave_degree, select};

#[allow(
    dead_code,
    reason = "shared by the four Helmholtz FMM executables, each using a part"
)]
mod helmholtz_common;
use helmholtz_common::m2l::*;
use helmholtz_common::*;

/// Auto with the exponential M2L (Helmholtz CH6.2h, D8), on the scenario's degrees with one
/// added on levels 2 to the finest but one (as `check_auto`), so that levels differ: with
/// the crossover and the smallest degree named 0 it is PlaneWave bit for bit; with the
/// crossover at the finest level's degree and the smallest degree one above it, each level's
/// method by the rule, against the direct sum within `PLANE_WAVE_RATIO` of Rotation's error,
/// 2 threads and the one-rank FMM bit for bit; the rule's smallest degree agreed over the
/// ranks, on by default (D8) and none while off.
fn check_auto_plane_wave(scenario: &Scenario, comm: &SimpleCommunicator) {
    let start = Instant::now();
    let rank = comm.rank();
    let name = format!("{}: Auto with waves", scenario.name);
    let inputs = Inputs::new(scenario, 1, comm);
    let kind = scenario.charges;
    let built = |builder: &HelmholtzFmmBuilder| {
        builder
            .clone()
            .dense_budget(0)
            .build::<f64, _>(&inputs.sources, &inputs.targets, comm)
            .unwrap_or_else(|error| panic!("rank {rank}: the build: {error}"))
    };
    let mut degrees = built(&builder(scenario)).degrees().to_vec();
    let finest = degrees.len() - 1;
    let crossover = degrees[finest];
    for p in &mut degrees[2..finest] {
        *p += 1;
    }
    let scenario = &Scenario {
        degrees: Degrees::PerLevel(degrees.clone()),
        ..scenario.clone()
    };
    let k_root = C::new(scenario.k.0, scenario.k.1) * 0.5;
    let rule = select(k_root, &degrees, None);
    // The levels split by degree alone: the term of the levels' V lists off (its check is
    // `check_batched_term`).
    let auto = builder(scenario)
        .m2l(HelmholtzM2l::Auto)
        .tune(|t| t.auto_plane_wave(true).batched_term(false));

    // Every level the rule gives waves: PlaneWave's output.
    let (_, plane_wave) = run(
        &builder(scenario).m2l(HelmholtzM2l::PlaneWave),
        &inputs,
        kind,
        comm,
    );
    let every = auto
        .clone()
        .tune(|t| t.m2l_max_degree(0).m2l_plane_wave_min_degree(0));
    let (fmm, output) = run(&every, &inputs, kind, comm);
    assert_eq!(fmm.report().m2l_plane_wave_min_degree(), Some(0));
    for (level, &precision) in rule.iter().enumerate().skip(2) {
        assert_eq!(
            fmm.report().operator().plane_wave_precision(level),
            precision
        );
    }
    drop(fmm);
    assert_same(&format!("{name}, PlaneWave"), &output, &plane_wave, comm);

    // The rule: Batched to the finest level's degree, waves above it.
    let (_, rotation) = run(&builder(scenario), &inputs, kind, comm);
    let split = auto.clone().tune(|t| {
        t.m2l_max_degree(crossover)
            .m2l_plane_wave_min_degree(crossover + 1)
    });
    let (fmm, output) = run(&split, &inputs, kind, comm);
    let op = fmm.report().operator();
    let mut methods = Vec::new();
    for level in 2..degrees.len() {
        let want = if degrees[level] > crossover && rule[level].is_some() {
            HelmholtzM2l::PlaneWave
        } else if degrees[level] <= crossover {
            HelmholtzM2l::Batched
        } else {
            HelmholtzM2l::Rotation
        };
        assert_eq!(op.m2l_on(level), want, "{name}, level {level}");
        methods.push(want);
    }
    check_m2l_times(&name, &fmm, comm);
    drop(fmm);
    let (error_phi, error_grad) = errors(scenario, &inputs, &output, 0, comm);
    let (rotation_phi, rotation_grad) = errors(scenario, &inputs, &rotation, 0, comm);
    if rank == 0 {
        println!(
            "{name} (degrees {degrees:?}, levels 2– {methods:?}) against the direct sum: φ \
             {error_phi:.2e}, ∇φ {error_grad:.2e}; Rotation's φ {rotation_phi:.2e}, ∇φ \
             {rotation_grad:.2e}"
        );
    }
    assert!(
        error_phi <= PLANE_WAVE_RATIO * rotation_phi
            && error_grad <= PLANE_WAVE_RATIO * rotation_grad,
        "{name}: φ {error_phi:.2e}, ∇φ {error_grad:.2e} against Rotation's {rotation_phi:.2e}, \
         {rotation_grad:.2e}"
    );
    let (_, threaded) = run(&split.clone().threads(2), &inputs, kind, comm);
    assert_same(&format!("{name}, 2 threads"), &threaded, &output, comm);
    check_one_rank(&name, &split, &inputs, kind, &output, comm);

    // The smallest degree above every level's: today's Auto bit for bit.
    let above = degrees.iter().max().unwrap() + 1;
    let (_, none) = run(
        &split.clone().tune(|t| t.m2l_plane_wave_min_degree(above)),
        &inputs,
        kind,
        comm,
    );
    let today = builder(scenario).m2l(HelmholtzM2l::Auto).tune(|t| {
        t.auto_plane_wave(false)
            .batched_term(false)
            .m2l_max_degree(crossover)
    });
    let (_, today) = run(&today, &inputs, kind, comm);
    assert_same(&format!("{name}, above every degree"), &none, &today, comm);

    // The rule's smallest degree, agreed over the ranks; on by default (D8), none while off.
    let planes = match (scenario.k.1 == 0.0, kind) {
        (true, ChargeKind::Real) => 1,
        _ => 2,
    };
    let own = auto_plane_wave_min_degree(Isa::detect(), planes);
    let mut smallest = 0u64;
    comm.all_reduce_into(&(own as u64), &mut smallest, SystemOperation::min());
    assert_eq!(
        built(&auto)
            .report()
            .m2l_plane_wave_min_degree()
            .map(|d| d as u64),
        Some(smallest),
        "{name}: the agreed smallest degree"
    );
    assert_eq!(
        built(&default_builder(scenario))
            .report()
            .m2l_plane_wave_min_degree(),
        Some(smallest as usize),
        "{name}: on by default"
    );
    assert_eq!(
        built(&default_builder(scenario).tune(|t| t.auto_plane_wave(false)))
            .report()
            .m2l_plane_wave_min_degree(),
        None,
        "{name}: off"
    );
    if rank == 0 {
        println!(
            "{name}: the rule's smallest degree {smallest} ({planes} planes); checks passed in \
             {:.1?}",
            start.elapsed()
        );
    }
}

/// The exponential M2L below ε = 10⁻⁶ (Helmholtz CH6.1g; CH6.1f's resolving degree): at
/// ε = 10⁻⁷ and 10⁻⁸ under PlaneWave's rule every level with a quadrature runs iprec 3, at
/// max(p_l, 28) and at max(p_l, 32), the others at the degrees
/// given; the errors against the direct sum within [`PLANE_WAVE_RATIO`] of Rotation's at
/// the degrees given (CH6.1's acceptance) and within the scenario's bound; 2 threads and,
/// on several ranks, the one-rank FMM bit for bit. The clusters at kD = 1 have levels with
/// waves at κ_l ≤ 0.08, the clustered trees' deep levels where CH6.1e's iprec 3 at p_l
/// missed 1.1×; the smallest |κ_l| of a level with waves and M2L pairs is agreed over the
/// ranks. PlaneWave runs the default `PlaneWaveRaise::Rule` (CH6.1h: the M2L alone at 10⁻⁷,
/// the leaves too at 10⁻⁸), its translations at the degrees given; [`check_m2l_raise`] the
/// named forms. The default M2L (Auto, D8's bound lifted at 10⁻⁸ ≤ ε < 10⁻⁷ by CH6.1g's
/// sign-off and at 10⁻⁷ ≤ ε < 10⁻⁶ by CH6.1h's, 2026-11-11): PlaneWave's output bit for bit
/// (every level's degree above Batched's crossover). Returns the smallest |κ_l| of a level
/// with waves and M2L pairs.
fn check_resolving_degree(scenario: &Scenario, comm: &SimpleCommunicator) -> f64 {
    let start = Instant::now();
    let rank = comm.rank();
    let Degrees::Tolerance(epsilon) = scenario.degrees else {
        panic!("{}: the rule reads a tolerance", scenario.name);
    };
    let name = format!("{}: PlaneWave at the resolving degree", scenario.name);
    let inputs = Inputs::new(scenario, 1, comm);
    let kind = scenario.charges;
    let (fmm, rotation) = run(&builder(scenario), &inputs, kind, comm);
    let given = fmm.degrees().to_vec();
    drop(fmm);
    // The domain is the unit cube, r₀ = ½, so κ_l = 2 k r_l = k 2⁻ˡ.
    let k = C::new(scenario.k.0, scenario.k.1);
    let rule = select(k * 0.5, &given, Some(epsilon));
    let tables = builder(scenario).m2l(HelmholtzM2l::PlaneWave);
    let (fmm, output) = run(&tables, &inputs, kind, comm);
    let op = fmm.report().operator();
    let mut deep = f64::INFINITY;
    for (level, &precision) in rule.iter().enumerate() {
        assert_eq!(
            op.plane_wave_precision(level),
            precision,
            "{name}, level {level}"
        );
        let want = match precision {
            Some(_) => plane_wave_degree(given[level], epsilon),
            None => given[level],
        };
        assert_eq!(fmm.degrees()[level], want, "{name}, level {level}");
        assert_eq!(op.base_degree(level), given[level], "{name}, level {level}");
        assert_eq!(
            op.translation_degree(level),
            given[level],
            "{name}, level {level}"
        );
        if precision.is_some() && level_times(&fmm, OperatorKind::M2l)[level] > Duration::ZERO {
            deep = deep.min((k * 0.5f64.powi(level as i32)).norm());
        }
    }
    assert!(
        rule.iter().any(|&q| q.is_some()) && fmm.degrees() != given,
        "{name}: a raised level with waves"
    );
    let raised = fmm.degrees().to_vec();
    drop(fmm);
    // The deepest level with waves and M2L pairs on any rank, so that every rank asserts on
    // the same value.
    let mut deepest = f64::INFINITY;
    comm.all_reduce_into(&deep, &mut deepest, SystemOperation::min());
    let deep = deepest;
    let (error_phi, error_grad) = errors(scenario, &inputs, &output, 0, comm);
    let (rotation_phi, rotation_grad) = errors(scenario, &inputs, &rotation, 0, comm);
    let ratio = |a: f64, b: f64| if b > 0.0 { a / b } else { 0.0 };
    if rank == 0 {
        println!(
            "{name} (degrees {given:?} → {raised:?}, precisions {rule:?}, smallest |κ_l| with \
             M2L pairs {deep:.3}) against the direct sum: φ {error_phi:.2e}, ∇φ \
             {error_grad:.2e}, {:.3}× and {:.3}× Rotation's",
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
    check_m2l_raise(
        scenario,
        &tables,
        (&inputs, &given, &raised, &output),
        (rotation_phi, rotation_grad),
        comm,
    );
    let (fmm, auto) = run(&default_builder(scenario), &inputs, kind, comm);
    assert_eq!(fmm.report().operator().m2l_choice(), HelmholtzM2l::Auto);
    let max_degree = fmm.report().m2l_max_degree().expect("Auto's crossover");
    assert!(
        given.iter().skip(2).all(|&p| p > max_degree),
        "{name}: above the crossover"
    );
    assert_eq!(fmm.degrees(), raised, "{name}: Auto's degrees");
    assert_same(&format!("{name}, Auto"), &auto, &output, comm);
    drop(fmm);
    // The cubes at kD = 20 + 2i pass no class at p_w, so their levels keep the waves: in
    // optimised builds only (not at opt-level 0, `tetraleaf_unoptimized`).
    if matches!(scenario.layout, Layout::Cube) && !cfg!(tetraleaf_unoptimized) {
        check_time_rule_raised(scenario, comm);
    }
    if rank == 0 {
        println!("{name}: {:.1?}", start.elapsed());
    }
    deep
}

/// The diagonal form's time rule at matched accuracy (Helmholtz CH4.3b2a) on a scenario whose
/// levels raised by the defaults' waves lie in the rule's range (the cubes of
/// [`check_resolving_degree`] at kD = 20 + 2i, level 2 at k a 4.3, where no class passes at p_w,
/// in optimised builds;
/// [`time_rule_scenario`] at kD = 40 + 2i, level 2 at k a 8.7, where some do), under the
/// defaults: at the machine's costs, at free form costs (the form where a class passes at p_w)
/// and at free RCR costs (RCR on the same levels, no other), the degrees and translation degrees
/// the defaults', the errors within [`DIAGONAL_RATIO`] of the defaults', 2 threads, chunks of 3
/// at free form costs and on P ranks the one-rank FMM bit for bit; on the cubes at kD = 20 + 2i
/// no level taken and the defaults' output bit for bit. Returns the most classes a raised level
/// took from the waves at free form costs.
fn check_time_rule_raised(scenario: &Scenario, comm: &SimpleCommunicator) -> usize {
    let inputs = &Inputs::new(scenario, 1, comm);
    let kind = scenario.charges;
    let defaults = default_builder(scenario);
    let (fmm, auto) = run(&defaults, inputs, kind, comm);
    let nlevels = fmm.nlevels();
    let op = fmm.report().operator();
    let waves: Vec<bool> = (0..nlevels)
        .map(|l| op.m2l_on(l) == HelmholtzM2l::PlaneWave)
        .collect();
    let translations: Vec<usize> = (0..nlevels).map(|l| op.translation_degree(l)).collect();
    let given: Vec<usize> = (0..nlevels).map(|l| op.base_degree(l)).collect();
    let raised = fmm.degrees().to_vec();
    drop(fmm);
    let plain = errors(scenario, inputs, &auto, 0, comm);
    let mut most = 0;
    let mut form_levels: Option<Vec<usize>> = None;
    // At opt-level 0 (`tetraleaf_unoptimized`) the forced costs alone, and 2 threads at free form
    // costs alone (each build at p_w = 28 costs seconds there).
    let unoptimized = cfg!(tetraleaf_unoptimized);
    let all = [
        ("its machine's costs", None),
        ("free form costs", Some(FREE_DIAGONAL)),
        ("free RCR costs", Some(FREE_RCR)),
    ];
    for &(costs_name, costs) in &all[usize::from(unoptimized)..] {
        let what = format!(
            "{}: the time rule at the resolving degree, {costs_name}",
            scenario.name
        );
        let rule = defaults
            .clone()
            .diagonal(HelmholtzDiagonal::Auto)
            .tune(|t| t.diagonal_costs(costs));
        let (fmm, want) = run(&rule, inputs, kind, comm);
        let op = fmm.report().operator();
        assert_eq!(fmm.degrees(), &raised[..], "{what}: the degrees");
        let got: Vec<usize> = (0..nlevels).map(|l| op.translation_degree(l)).collect();
        assert_eq!(got, translations, "{what}: the translation degrees");
        let taken: Vec<(usize, usize, usize)> = (0..nlevels)
            .filter(|&l| waves[l] && op.m2l_on(l) != HelmholtzM2l::PlaneWave)
            .map(|l| {
                let classes = op.diagonal_classes(l).map_or(0, |c| c.len());
                (l, raised[l], classes)
            })
            .collect();
        let any_form = (0..nlevels).any(|l| op.diagonal_classes(l).is_some());
        drop(fmm);
        // These scenarios run at 10⁻⁷ and 10⁻⁸ with p_l below 28: every level with waves raised.
        assert!(
            taken.iter().all(|&(l, p_w, _)| p_w > given[l]),
            "{what}: a level taken from the waves not raised: {taken:?}"
        );
        let levels: Vec<usize> = taken.iter().map(|&(l, ..)| l).collect();
        if costs == Some(FREE_DIAGONAL) {
            // The form where a class passes at p_w, the waves where none does.
            assert!(
                taken.iter().all(|&(_, _, c)| c > 0),
                "{what}: a level taken without a class: {taken:?}"
            );
            most = taken.iter().map(|&(_, _, c)| c).max().unwrap_or(0);
            form_levels = Some(levels.clone());
        }
        if costs == Some(FREE_RCR) {
            // RCR on the levels the form would take, never against the waves alone.
            assert!(
                taken.iter().all(|&(_, _, c)| c == 0),
                "{what}: the form at free RCR costs: {taken:?}"
            );
            if let Some(form) = &form_levels {
                assert_eq!(&levels, form, "{what}: not the form's levels");
            }
        }
        if taken.is_empty() && !any_form {
            assert_same(&format!("{what}: no level changed"), &want, &auto, comm);
        }
        let errors = errors(scenario, inputs, &want, 0, comm);
        if comm.rank() == 0 {
            println!(
                "{what}: (level, p_w, classes) taken from the waves {taken:?}; φ {:.3e} against \
                 the defaults' {:.3e} ({:.3}×), ∇φ {:.3e} against {:.3e}",
                errors.0,
                plain.0,
                errors.0 / plain.0,
                errors.1,
                plain.1
            );
        }
        assert!(
            errors.0 <= DIAGONAL_RATIO * plain.0 && errors.1 <= DIAGONAL_RATIO * plain.1,
            "{what}: errors {errors:?} against the defaults' {plain:?}"
        );
        if costs == Some(FREE_DIAGONAL) || (costs.is_some() && !unoptimized) {
            let (_, threaded) = run(&rule.clone().threads(2), inputs, kind, comm);
            assert_same(&format!("{what}, 2 threads"), &threaded, &want, comm);
        }
        if costs == Some(FREE_DIAGONAL) {
            let (_, chunked) = run(
                &rule.clone().tune(|t| t.diagonal_chunk(Some(3))),
                inputs,
                kind,
                comm,
            );
            assert_same(&format!("{what}, chunks of 3"), &chunked, &want, comm);
        }
        if costs.is_some() {
            check_one_rank(&what, &rule, inputs, kind, &want, comm);
        }
    }
    most
}

/// The M2L overrides (Helmholtz CH4.4b; the module documentation) on `scenario`, whose level
/// 2 the form takes from the waves at free form costs. Returns the overrides checked.
fn check_m2l_override(scenario: &Scenario, comm: &SimpleCommunicator) -> usize {
    let inputs = &Inputs::new(scenario, 1, comm);
    let kind = scenario.charges;
    // At opt-level 0 (`tetraleaf_unoptimized`) two overrides' one-rank FMM left out.
    let unoptimized = cfg!(tetraleaf_unoptimized);
    let rule = default_builder(scenario)
        .diagonal(HelmholtzDiagonal::Auto)
        .tune(|t| t.diagonal_costs(Some(FREE_DIAGONAL)));
    let (fmm, base) = run(&rule, inputs, kind, comm);
    let op = fmm.report().operator();
    let nlevels = fmm.nlevels();
    let m2l: Vec<HelmholtzM2l> = (0..nlevels).map(|l| op.m2l_on(l)).collect();
    let classes: Vec<Option<Vec<usize>>> = (0..nlevels).map(|l| op.diagonal_classes(l)).collect();
    let degrees = fmm.degrees().to_vec();
    let translations: Vec<usize> = (0..nlevels).map(|l| op.translation_degree(l)).collect();
    drop(fmm);
    let plain = errors(scenario, inputs, &base, 0, comm);
    let form = (2..nlevels)
        .find(|&l| classes[l].as_ref().is_some_and(|c| c.len() > 1))
        .unwrap_or_else(|| panic!("{}: no level of the form: {classes:?}", scenario.name));
    let waves = (2..nlevels)
        .find(|&l| m2l[l] == HelmholtzM2l::PlaneWave)
        .unwrap_or_else(|| panic!("{}: no level with waves: {m2l:?}", scenario.name));
    let mut checked = 0;
    // Each override's run: the other levels' M2L, classes and degrees the setting's.
    let others_same = |what: &str, fmm: &HelmholtzFmm<'_, f64>, level: usize| {
        let op = fmm.report().operator();
        for l in (2..nlevels).filter(|&l| l != level) {
            assert_eq!(op.m2l_on(l), m2l[l], "{what}: level {l}'s M2L");
            assert_eq!(
                op.diagonal_classes(l),
                classes[l],
                "{what}: level {l}'s classes"
            );
            assert_eq!(fmm.degrees()[l], degrees[l], "{what}: level {l}'s degree");
        }
    };
    let overridden = |o: M2lOverride| rule.clone().tune(|t| t.m2l_overrides(vec![o]));

    // No override: the setting's bits.
    let (_, none) = run(
        &rule.clone().tune(|t| t.m2l_overrides(Vec::new())),
        inputs,
        kind,
        comm,
    );
    assert_same("no override", &none, &base, comm);

    // RCR on the form's level: the time rule's own RCR there (free RCR costs, which put RCR on
    // the levels the form takes, at the same degree), bit for bit; all its classes off the same.
    let what = format!("{}: RCR on level {form} (the form's)", scenario.name);
    let rcr = overridden(M2lOverride {
        level: form,
        degree: None,
        m2l: OverrideM2l::Rcr,
    });
    let (fmm, got) = run(&rcr, inputs, kind, comm);
    assert_eq!(
        fmm.report().operator().m2l_on(form),
        HelmholtzM2l::Rotation,
        "{what}"
    );
    assert_eq!(
        fmm.report().operator().diagonal_classes(form),
        None,
        "{what}"
    );
    assert_eq!(
        fmm.degrees()[form],
        degrees[form],
        "{what}: the degree as run"
    );
    assert_eq!(
        fmm.report().operator().translation_degree(form),
        translations[form],
        "{what}: the translations' degree"
    );
    others_same(&what, &fmm, form);
    drop(fmm);
    let free_rcr = default_builder(scenario)
        .diagonal(HelmholtzDiagonal::Auto)
        .tune(|t| t.diagonal_costs(Some(FREE_RCR)));
    let (fmm, want) = run(&free_rcr, inputs, kind, comm);
    let only_form = (2..nlevels).all(|l| {
        let op = fmm.report().operator();
        l == form || (op.m2l_on(l) == m2l[l] && op.diagonal_classes(l) == classes[l])
    });
    drop(fmm);
    assert!(only_form, "{what}: free RCR costs changed another level");
    assert_same(&format!("{what}: the time rule's RCR"), &got, &want, comm);
    let all = overridden(M2lOverride {
        level: form,
        degree: None,
        m2l: OverrideM2l::RcrClasses((0..34).collect()),
    });
    let (_, every) = run(&all, inputs, kind, comm);
    assert_same(&format!("{what}: every class off"), &every, &got, comm);
    check_one_rank(&what, &rcr, inputs, kind, &got, comm);
    let (_, threaded) = run(&rcr.clone().threads(2), inputs, kind, comm);
    assert_same(&format!("{what}, 2 threads"), &threaded, &got, comm);
    checked += 2;

    // Some classes off the form's level: the rest on the form.
    let level_classes = classes[form].clone().expect("the form's classes");
    let off: Vec<usize> = level_classes.iter().step_by(2).copied().collect();
    let what = format!("{}: classes {off:?} off level {form}", scenario.name);
    let some = overridden(M2lOverride {
        level: form,
        degree: None,
        m2l: OverrideM2l::RcrClasses(off.clone()),
    });
    let (fmm, got) = run(&some, inputs, kind, comm);
    let rest: Vec<usize> = level_classes
        .iter()
        .copied()
        .filter(|c| !off.contains(c))
        .collect();
    assert_eq!(
        fmm.report().operator().diagonal_classes(form),
        Some(rest),
        "{what}"
    );
    others_same(&what, &fmm, form);
    drop(fmm);
    let e = errors(scenario, inputs, &got, 0, comm);
    assert!(
        e.0 <= DIAGONAL_RATIO * plain.0 && e.1 <= DIAGONAL_RATIO * plain.1,
        "{what}: errors {e:?} against the setting's {plain:?}"
    );
    if !unoptimized {
        check_one_rank(&what, &some, inputs, kind, &got, comm);
    }
    checked += 1;

    // RCR on a level with waves: no waves, the degree as run.
    let what = format!("{}: RCR on level {waves} (waves)", scenario.name);
    let rcr = overridden(M2lOverride {
        level: waves,
        degree: None,
        m2l: OverrideM2l::Rcr,
    });
    let (fmm, got) = run(&rcr, inputs, kind, comm);
    assert_eq!(
        fmm.report().operator().m2l_on(waves),
        HelmholtzM2l::Rotation,
        "{what}"
    );
    assert_eq!(
        fmm.degrees()[waves],
        degrees[waves],
        "{what}: the degree as run"
    );
    others_same(&what, &fmm, waves);
    drop(fmm);
    let e = errors(scenario, inputs, &got, 0, comm);
    if comm.rank() == 0 {
        println!(
            "{what}: φ {:.3e} against {:.3e} ({:.3}×), ∇φ {:.3e} against {:.3e}",
            e.0,
            plain.0,
            e.0 / plain.0,
            e.1,
            plain.1
        );
    }
    assert!(
        e.0 <= PLANE_WAVE_RATIO * plain.0 && e.1 <= PLANE_WAVE_RATIO * plain.1,
        "{what}: errors {e:?} against the setting's {plain:?}"
    );
    check_one_rank(&what, &rcr, inputs, kind, &got, comm);
    checked += 1;

    // A degree under the setting's M2L on the waves' level, through the builder (the remedy
    // runs' path): the level at that degree (above p_w, so the waves' raise keeps it), every
    // other level the setting's, 2 threads and the one-rank FMM bit for bit.
    let raised = degrees[waves] + 1;
    let what = format!(
        "{}: level {waves} at degree {raised}, the setting",
        scenario.name
    );
    let setting = overridden(M2lOverride {
        level: waves,
        degree: Some(raised),
        m2l: OverrideM2l::Setting,
    });
    let (fmm, got) = run(&setting, inputs, kind, comm);
    assert_eq!(fmm.degrees()[waves], raised, "{what}");
    others_same(&what, &fmm, waves);
    drop(fmm);
    let e = errors(scenario, inputs, &got, 0, comm);
    assert!(
        e.0 <= scenario.bound && e.1 <= scenario.bound,
        "{what}: errors {e:?}"
    );
    let (_, threaded) = run(&setting.clone().threads(2), inputs, kind, comm);
    assert_same(&format!("{what}, 2 threads"), &threaded, &got, comm);
    check_one_rank(&what, &setting, inputs, kind, &got, comm);
    checked += 1;

    // Under Rotation with the form off, a level's degree named: the named degrees' FMM.
    let rotation = builder(scenario);
    let (fmm, _) = run(&rotation, inputs, kind, comm);
    let given = fmm.degrees().to_vec();
    drop(fmm);
    let level = nlevels - 1;
    let raised = given[level] + 2;
    let mut named = given.clone();
    named[level] = raised;
    let named_scenario = Scenario {
        degrees: Degrees::PerLevel(named),
        ..scenario.clone()
    };
    let (_, want) = run(&builder(&named_scenario), inputs, kind, comm);
    for m2l in [OverrideM2l::Rcr, OverrideM2l::Setting] {
        let what = format!(
            "{}: level {level} at degree {raised}, {m2l:?}",
            scenario.name
        );
        let raise = rotation.clone().tune(|t| {
            t.m2l_overrides(vec![M2lOverride {
                level,
                degree: Some(raised),
                m2l,
            }])
        });
        let (fmm, got) = run(&raise, inputs, kind, comm);
        assert_eq!(fmm.degrees()[level], raised, "{what}");
        assert_eq!(
            fmm.report().operator().translation_degree(level),
            raised,
            "{what}"
        );
        drop(fmm);
        assert_same(&format!("{what}: the named degrees"), &got, &want, comm);
        if !unoptimized {
            check_one_rank(&what, &raise, inputs, kind, &got, comm);
        }
        checked += 1;
    }

    // Refused on every rank, before any collective.
    let refused = rule
        .clone()
        .tune(|t| {
            t.m2l_overrides(vec![M2lOverride {
                level: 1,
                degree: None,
                m2l: OverrideM2l::Rcr,
            }])
        })
        .build::<f64, _>(&inputs.sources, &inputs.targets, comm);
    assert!(
        matches!(
            refused,
            Err(HelmholtzFmmError::M2lOverride(OverrideError::Level(1)))
        ),
        "level 1 refused"
    );
    checked
}

/// The scenarios of [`check_m2l_off`]: k = 60 and Yukawa at κD = 60 on the cube, gradients.
fn m2l_off_scenarios() -> Vec<Scenario> {
    let scenario = |name, k, charges| Scenario {
        name,
        layout: Layout::Cube,
        n: (1500, None),
        k,
        degrees: Degrees::Tolerance(1e-6),
        bound: ERROR_FACTOR * 1e-6,
        charges,
        gradients: true,
        debug: true,
        empty_rank0: false,
    };
    vec![
        scenario(
            "cube, kD = 60, ε = 1e-6, complex charges, uniform leaves",
            (60.0, 0.0),
            ChargeKind::Complex,
        ),
        scenario(
            "Yukawa, cube, κD = 60, ε = 1e-6, real charges, uniform leaves",
            (0.0, 60.0),
            ChargeKind::Real,
        ),
    ]
}

/// The relative L2 errors of φ and ∇φ of `output` against the near field at the targets: the
/// direct sum over the sources in the target's leaf and its neighbours on `level` of the unit
/// cube (the domain `default_builder` names), over every rank's sources, summed over the ranks.
fn near_field_errors(
    scenario: &Scenario,
    inputs: &Inputs,
    output: &Output<f64>,
    level: usize,
    comm: &SimpleCommunicator,
) -> (f64, f64) {
    let k = C::new(scenario.k.0, scenario.k.1);
    let (sources, _) = union_points(&inputs.sources, comm);
    let (re, im) = &inputs.charges[0];
    let (re, _) = union(re, comm);
    let (im, _) = union(im, comm);
    let side = 1u64 << level;
    let cell = |x: &[f64; 3]| x.map(|c| ((c * side as f64) as u64).min(side - 1) as i64);
    let cells: Vec<[i64; 3]> = sources.iter().map(cell).collect();
    let zero = C::new(0.0, 0.0);
    let scale = 1.0 / (4.0 * std::f64::consts::PI);
    let potential = output.potential_of(0);
    let gradient = output.gradient_of(0).expect("gradients");
    let mut sums = [0.0f64; 4];
    for (i, target) in inputs.targets.iter().enumerate() {
        let at = cell(target);
        let near: Vec<usize> = (0..sources.len())
            .filter(|&j| (0..3).all(|a| (cells[j][a] - at[a]).abs() <= 1))
            .collect();
        let points: Vec<[f64; 3]> = near.iter().map(|&j| sources[j]).collect();
        let charges: Vec<C> = near.iter().map(|&j| C::new(re[j], im[j])).collect();
        let (mut phi, mut grad) = ([zero], [[zero; 3]]);
        p2p::direct_sum(k, &points, &charges, &[*target], &mut phi, Some(&mut grad));
        let got = C::new(potential.re[i], potential.im.map_or(0.0, |im| im[i]));
        sums[0] += (got - phi[0] * scale).norm_sqr();
        sums[1] += (phi[0] * scale).norm_sqr();
        for a in 0..3 {
            let got = C::new(gradient.re[i][a], gradient.im.map_or(0.0, |im| im[i][a]));
            sums[2] += (got - grad[0][a] * scale).norm_sqr();
            sums[3] += (grad[0][a] * scale).norm_sqr();
        }
    }
    let sums = sums.map(|s| global_sum(s, comm));
    ((sums[0] / sums[1]).sqrt(), (sums[2] / sums[3]).sqrt())
}

/// The form choice on the build (Helmholtz CH4.7b2a; `FormChoice`), on the time rule's scenario with
/// the form's free costs (the waves and the form hold levels; the near rules off, `default_builder`'s,
/// so the override's plan is the rule's):
/// - `FormChoice::Rules` is the setting's output, bit for bit;
/// - `FormChoice::Build { evaluations: 1 }` moves some level to RCR, and its output is bit for bit the
///   setting with `M2lOverride::Rcr` on the moved levels, with errors within `NEAR_ERROR_BOUND` of the
///   setting's (RCR is the reference);
/// - every level weighed moves exactly where RCR's modelled cost is the lower, and with 10¹⁸ evaluations
///   (the evaluation alone deciding) only levels that moved at one evaluation move: where the cost model
///   puts RCR's evaluation below the form's (here the form forced by free time-rule costs), RCR wins at
///   any n;
/// - each level's modelled costs at one and two evaluations give its build part, λ times the built
///   operator's `modelled_table_builds` for the form (the rules' run) and λ times `rcr_m2l` for RCR;
/// - on several ranks the one-rank FMM's.
///
/// Returns the levels moved.
fn check_form_choice(scenario: &Scenario, comm: &SimpleCommunicator) -> usize {
    let inputs = &Inputs::new(scenario, 1, comm);
    let kind = scenario.charges;
    let rule = default_builder(scenario)
        .diagonal(HelmholtzDiagonal::Auto)
        .tune(|t| t.diagonal_costs(Some(FREE_DIAGONAL)));
    let (fmm, base) = run(&rule, inputs, kind, comm);
    assert!(
        fmm.report().form_choices().is_empty(),
        "{}: the rules weighed a level",
        scenario.name
    );
    // The built forms' modelled builds, of the class the builder reads (the P2P kernel's ISA).
    let isa = match fmm.report().p2p_kernel() {
        P2pChoice::Isa(isa) => isa,
        _ => Isa::detect(),
    };
    // `Machine` (the default since Helmholtz CH4.7b2b) is the class's choice, bit for bit.
    {
        let (_, machine) = run(
            &rule.clone().tune(|t| t.form_choice(FormChoice::Machine)),
            inputs,
            kind,
            comm,
        );
        let (_, class) = run(
            &rule
                .clone()
                .tune(|t| t.form_choice(default_form_choice(isa))),
            inputs,
            kind,
            comm,
        );
        assert_same(
            &format!("{}: the machine's form choice", scenario.name),
            &machine,
            &class,
            comm,
        );
    }
    let modelled = fmm
        .report()
        .operator()
        .modelled_table_builds(&table_build_costs(isa));
    let degrees_run: Vec<usize> = (0..fmm.nlevels())
        .map(|l| fmm.report().operator().degree(l))
        .collect();
    drop(fmm);
    let plain = errors(scenario, inputs, &base, 0, comm);
    let what = format!("{}: the form choice", scenario.name);
    let (_, rules) = run(
        &rule.clone().tune(|t| t.form_choice(FormChoice::Rules)),
        inputs,
        kind,
        comm,
    );
    assert_same(&format!("{what}, the rules"), &rules, &base, comm);

    let build = rule
        .clone()
        .tune(|t| t.form_choice(FormChoice::Build { evaluations: 1 }));
    let (fmm, got) = run(&build, inputs, kind, comm);
    let choices = fmm.report().form_choices().to_vec();
    let moved: Vec<usize> = choices
        .iter()
        .filter(|c| c.to_rcr)
        .map(|c| c.level)
        .collect();
    let ran: Vec<HelmholtzM2l> = (0..fmm.nlevels())
        .map(|l| fmm.report().operator().m2l_on(l))
        .collect();
    // Under `BuildDecided` (Helmholtz CH4.7b2b) the same levels weighed at the same costs, and a level
    // moved only where `Build` moves it.
    let decided = {
        let (fmm, _) = run(
            &rule
                .clone()
                .tune(|t| t.form_choice(FormChoice::BuildDecided { evaluations: 1 })),
            inputs,
            kind,
            comm,
        );
        fmm.report().form_choices().to_vec()
    };
    assert_eq!(
        decided.len(),
        choices.len(),
        "{what}: the levels weighed when decided"
    );
    for (d, b) in decided.iter().zip(&choices) {
        assert!(
            d.level == b.level
                && d.form_cost == b.form_cost
                && d.rcr_cost == b.rcr_cost
                && (!d.to_rcr || b.to_rcr),
            "{what}: decided {d:?} against build {b:?}"
        );
    }
    // The rule priced every waves level with V pairs by its quadrature's waves, and the build took
    // that count (Helmholtz CH4.7b2c): no waves level built counted its nodes a second time.
    let waves_build = fmm.report().operator().plane_wave_table_build();
    let built_waves: Vec<usize> = (0..fmm.nlevels())
        .filter(|&l| waves_build.levels[l].built > 0)
        .collect();
    assert_eq!(
        fmm.report().operator().plane_wave_counted_levels(),
        built_waves,
        "{}: a waves level counted twice",
        scenario.name
    );
    drop(fmm);
    assert!(
        !moved.is_empty(),
        "{what}: no level moved to RCR at one evaluation ({choices:?})"
    );
    assert!(
        moved.iter().all(|&l| ran[l] == HelmholtzM2l::Rotation),
        "{what}: a moved level does not run RCR ({moved:?}, {ran:?})"
    );
    let overrides: Vec<M2lOverride> = moved
        .iter()
        .map(|&level| M2lOverride {
            level,
            degree: None,
            m2l: OverrideM2l::Rcr,
        })
        .collect();
    let (_, want) = run(
        &rule.clone().tune(|t| t.m2l_overrides(overrides)),
        inputs,
        kind,
        comm,
    );
    assert_same(&format!("{what}, the override's RCR"), &got, &want, comm);
    let moved_errors = errors(scenario, inputs, &got, 0, comm);
    assert!(
        moved_errors.0 <= NEAR_ERROR_BOUND * plain.0
            && moved_errors.1 <= NEAR_ERROR_BOUND * plain.1,
        "{what}: errors {moved_errors:?} against the setting's {plain:?}"
    );
    check_one_rank(&what, &build, inputs, kind, &got, comm);

    let many = rule.clone().tune(|t| {
        t.form_choice(FormChoice::Build {
            evaluations: 1_000_000_000_000_000_000,
        })
    });
    // The build parts: cost(1) = λ b + e and cost(2) = λ b + 2 e, so λ b = 2 cost(1) − cost(2).
    let (fmm, _) = run(
        &rule
            .clone()
            .tune(|t| t.form_choice(FormChoice::Build { evaluations: 2 })),
        inputs,
        kind,
        comm,
    );
    let twice = fmm.report().form_choices().to_vec();
    drop(fmm);
    let load = build_load_factor(isa);
    let close = |a: f64, b: f64| (a - b).abs() <= 1e-9 * b.abs().max(1e-12);
    for (one, two) in choices.iter().zip(&twice) {
        assert_eq!(one.level, two.level, "{what}: the levels weighed");
        let l = one.level;
        let rcr_build = table_build_costs(isa).rcr_m2l(degrees_run[l]);
        // The form's tables as the build makes them (Helmholtz CH4.7b2b's one planned build model):
        // the waves' without the quadrature the choice's pricing counted (CH4.7b2c), the diagonal
        // form's with RCR's M2L tables, which it builds for its other classes.
        let form_build = match one.form {
            LevelM2l::PlaneWave { .. } => modelled.plane_waves[l] - modelled.quadrature[l],
            LevelM2l::Batched => modelled.matrices[l],
            LevelM2l::Diagonal { .. } => modelled.diagonal[l] + rcr_build,
            other => panic!("{what}: level {l} weighed with {other:?}"),
        };
        assert!(
            close(2.0 * one.form_cost - two.form_cost, load * form_build)
                && close(2.0 * one.rcr_cost - two.rcr_cost, load * rcr_build),
            "{what}: level {l}'s build parts against the model ({one:?}, {two:?}, form {form_build}, \
             RCR {rcr_build})"
        );
    }
    let consistent = choices
        .iter()
        .all(|c| c.to_rcr == (c.rcr_cost < c.form_cost));
    assert!(
        consistent,
        "{what}: a level's move against its costs ({choices:?})"
    );
    let (fmm, _) = run(&many, inputs, kind, comm);
    let many_moved: Vec<usize> = fmm
        .report()
        .form_choices()
        .iter()
        .filter(|c| c.to_rcr)
        .map(|c| c.level)
        .collect();
    drop(fmm);
    let subset = many_moved.iter().all(|l| moved.contains(l));
    assert!(
        everywhere(subset, comm),
        "{what}: levels moved at 10¹⁸ evaluations {many_moved:?} beyond those at one {moved:?}"
    );
    if comm.rank() == 0 {
        let forms: Vec<String> = choices
            .iter()
            .map(|c| {
                format!(
                    "{} {:?} {:.3e}/{:.3e}{}",
                    c.level,
                    c.form,
                    c.form_cost,
                    c.rcr_cost,
                    if c.to_rcr { " → RCR" } else { "" }
                )
            })
            .collect();
        println!("{what}: {forms:?}; errors {moved_errors:?} against {plain:?}");
    }
    moved.len()
}

/// An M2L left out (Helmholtz CH2.3f1; [`OverrideM2l::Off`]) on `scenario` under Rotation, its
/// leaves all on one level (N + 1 points per leaf on the leaf rule's level; on Yukawa, whose rule
/// bounds no width, level 3 named with 4 points per leaf: no W or X list): every level's M2L
/// left out gives the near field (the direct sum over each target's leaf and its neighbours) to
/// rounding; the near field plus each level's part (the full output less the output with that
/// level left out) gives the full output to rounding, every part nonzero; a level beyond the tree
/// changes no bit; on several ranks the one-rank FMM bit for bit. Returns the levels left out.
fn check_m2l_off(scenario: &Scenario, comm: &SimpleCommunicator) -> usize {
    let kind = scenario.charges;
    let inputs = Inputs::new(scenario, 1, comm);
    // Yukawa's leaf rule bounds no leaf width: level 3 named, every level-2 box (about 23
    // points) refined.
    let uniform = if scenario.k.0 == 0.0 {
        builder(scenario).max_level(3).max_points_per_leaf(4)
    } else {
        builder(scenario).max_points_per_leaf(scenario.n.0 + 1)
    };
    let (fmm, full) = run(&uniform, &inputs, kind, comm);
    let nlevels = fmm.degrees().len();
    drop(fmm);
    assert!(
        nlevels >= 4,
        "{}: {nlevels} levels, too few for two levels with V pairs",
        scenario.name
    );
    let off = |levels: std::ops::Range<usize>| {
        uniform.clone().tune(|t| {
            t.m2l_overrides(
                levels
                    .map(|level| M2lOverride {
                        level,
                        degree: None,
                        m2l: OverrideM2l::Off,
                    })
                    .collect(),
            )
        })
    };
    // Every level left out: the near field.
    let all_off = off(2..nlevels);
    let (fmm, near) = run(&all_off, &inputs, kind, comm);
    for l in 2..nlevels {
        assert_eq!(
            fmm.report().operator().m2l_on(l),
            HelmholtzM2l::Rotation,
            "{}: level {l}",
            scenario.name
        );
    }
    drop(fmm);
    let (phi, grad) = near_field_errors(scenario, &inputs, &near, nlevels - 1, comm);
    if comm.rank() == 0 {
        println!(
            "{}: every M2L left out, against the near field: φ {phi:.2e}, ∇φ {grad:.2e}",
            scenario.name
        );
    }
    assert!(
        phi <= 1e-12 && grad <= 1e-12,
        "{}: every M2L left out is not the near field: φ {phi:e}, ∇φ {grad:e}",
        scenario.name
    );
    check_one_rank(
        &format!("{}: every M2L left out", scenario.name),
        &all_off,
        &inputs,
        kind,
        &near,
        comm,
    );
    // Each level's part, and their sum with the near field.
    let mut sum = near.clone();
    for l in 2..nlevels {
        let (_, without) = run(&off(l..l + 1), &inputs, kind, comm);
        let (phi, grad) = difference(&without, &full, comm);
        if comm.rank() == 0 {
            println!(
                "{}: level {l} left out, its part: φ {phi:.2e}, ∇φ {grad:.2e}",
                scenario.name
            );
        }
        assert!(
            phi > 1e-10 && grad > 1e-10,
            "{}: level {l}'s M2L has no part: φ {phi:e}, ∇φ {grad:e}",
            scenario.name
        );
        for (s, (f, w)) in sum
            .potential
            .iter_mut()
            .zip(full.potential.iter().zip(&without.potential))
        {
            *s += f - w;
        }
        let (sum_g, full_g, without_g) = (
            sum.gradient.as_mut().unwrap().as_flattened_mut(),
            full.gradient.as_ref().unwrap().as_flattened(),
            without.gradient.as_ref().unwrap().as_flattened(),
        );
        for (s, (f, w)) in sum_g.iter_mut().zip(full_g.iter().zip(without_g)) {
            *s += f - w;
        }
    }
    let (phi, grad) = difference(&sum, &full, comm);
    assert!(
        phi <= 1e-12 && grad <= 1e-12,
        "{}: the near field and the levels' parts are not the output: φ {phi:e}, ∇φ {grad:e}",
        scenario.name
    );
    // A level beyond the tree is ignored.
    let (_, beyond) = run(&off(nlevels..nlevels + 1), &inputs, kind, comm);
    assert_same(
        &format!("{}: a level beyond the tree left out", scenario.name),
        &beyond,
        &full,
        comm,
    );
    nlevels - 2
}

/// The scenario of [`check_time_rule_raised`] whose raised level passes classes at p_w: the
/// cube at kD = 40 + 2i, ε = 10⁻⁷ (level 2 at k a 8.7, p_l 20 raised to 28).
fn time_rule_scenario() -> Scenario {
    Scenario {
        name: "cube, kD = 40 + 2i, ε = 1e-7, complex charges",
        layout: Layout::Cube,
        n: (600, None),
        k: (40.0, 2.0),
        degrees: Degrees::Tolerance(1e-7),
        bound: ERROR_FACTOR * 1e-7,
        charges: ChargeKind::Complex,
        gradients: false,
        debug: true,
        empty_rank0: false,
    }
}

/// The diagonal M2L (Helmholtz CH4.2b1) under Rotation and under the library's Auto, against
/// the setting without it: some level diagonal, and (summed over the scenarios, returned)
/// whether a level mixed classes on both forms; the errors against the direct sum within
/// [`DIAGONAL_RATIO`] of the setting's without it; 2 threads (and 4 in optimised builds) bit for
/// bit one; chunks of 1, 2, 3, 5 and 7 targets (1 and 3 at opt-level 0) and 3 at 2 threads bit
/// for bit the default; on P ranks the one-rank
/// FMM bit for bit; two vectors each the one-vector FMM; the budget's floor (every level RCR)
/// Rotation's bits; a second evaluation the same bits, the signature buffer not grown. Returns the levels that mixed the two forms on some rank.
fn check_diagonal(scenario: &Scenario, comm: &SimpleCommunicator) -> usize {
    let name = scenario.name;
    let kind = scenario.charges;
    let inputs = Inputs::new(scenario, 1, comm);
    let sum = |local: &[usize], nlevels: usize| -> Vec<usize> {
        let mut local = local.to_vec();
        local.resize(nlevels, 0);
        let mut summed = vec![0usize; nlevels];
        comm.all_reduce_into(&local[..], &mut summed[..], SystemOperation::sum());
        summed
    };
    let mut mixed = 0;
    let mut taken = 0;
    // The tables per rank named: `check_diagonal_times` reads each rank's own build of the form's
    // tables (`default_builder` names no node tables since group H; per node, `helmholtz_node`).
    let per_rank = |t: HelmholtzTuning| t.node_tables(NodeTables::PerRank);
    for (setting, base) in [
        ("Rotation", builder(scenario).tune(per_rank)),
        (
            "Auto",
            default_builder(scenario).tune(|t| per_rank(t).near_v(VNear::Off)),
        ),
    ] {
        let (fmm, plain) = run(&base, &inputs, kind, comm);
        let plain_errors = errors(scenario, &inputs, &plain, 0, comm);
        drop(fmm);
        // The direct build named: the trusted path (the library's default build, interpolated
        // since Helmholtz CH4.2c2's sign-off, is `check_interpolated`'s).
        let ruled = base.clone().diagonal(HelmholtzDiagonal::Rule);
        let diagonal = ruled
            .clone()
            .tune(|t| t.diagonal_build(TransferBuild::Direct));
        let (mut fmm, want) = run(&diagonal, &inputs, kind, comm);
        let what = format!("{name}, {setting} with the diagonal M2L");
        // The times of the one evaluation, before the second: the diagonal times since the
        // build within the M2L times of the last evaluation (Helmholtz CHA.7c).
        check_diagonal_times(&what, &fmm, 1, 1, comm);
        // A second evaluation: the same bits, and the buffer sized by the build holds every
        // level (no growth between the levels' layouts).
        let peak = fmm.report().operator().diagonal_buffer_peak_bytes();
        let again = fmm
            .evaluate(&inputs.charges(kind))
            .unwrap_or_else(|error| panic!("rank {}: the evaluation: {error}", comm.rank()));
        assert_same(&format!("{what}: evaluated again"), &again, &want, comm);
        assert!(
            everywhere(
                fmm.report().operator().diagonal_buffer_peak_bytes() == peak,
                comm
            ),
            "{what}: the buffer grew in an evaluation"
        );
        check_m2l_tables(&what, &fmm, &diagonal, &inputs, kind, &want, comm);
        let op = fmm.report().operator();
        let nlevels = fmm.nlevels();
        let direct_classes: Vec<Vec<usize>> = (0..nlevels)
            .map(|l| op.diagonal_classes(l).unwrap_or_default())
            .collect();
        let counts = op.diagonal_counts().clone();
        let (diagonal_pairs, rcr_pairs) = (
            sum(&counts.diagonal_pairs, nlevels),
            sum(&counts.rcr_pairs, nlevels),
        );
        let levels: Vec<(usize, usize)> = (2..nlevels)
            .filter_map(|l| op.diagonal_classes(l).map(|c| (l, c.len())))
            .collect();
        // The classes are the same on every rank (constraint 9).
        let mut flat: Vec<u64> = (0..nlevels)
            .flat_map(|l| {
                let mut row = [0u64; 34];
                for c in op.diagonal_classes(l).unwrap_or_default() {
                    row[c] = 1;
                }
                row
            })
            .collect();
        let mut agreed = flat.clone();
        comm.all_reduce_into(&flat[..], &mut agreed[..], SystemOperation::max());
        let same = agreed == flat;
        flat.clear();
        assert!(
            everywhere(same, comm),
            "{what}: the classes differ between ranks"
        );
        // The time rule (Helmholtz CH4.3b1).
        taken += check_diagonal_auto(&what, scenario, &base, &inputs, plain_errors, comm);
        // Under Auto a level with waves or batched tables takes no diagonal form; with no RCR
        // level the setting changes nothing.
        if levels.is_empty() {
            assert!(setting == "Auto", "{what}: no level diagonal");
            drop(fmm);
            assert_same(&format!("{what}: no RCR level"), &want, &plain, comm);
            if comm.rank() == 0 {
                println!("{what}: no RCR level, the output unchanged");
            }
            continue;
        }
        for &(l, _) in &levels {
            assert!(
                diagonal_pairs[l] > 0,
                "{what}: level {l} took no diagonal pair"
            );
            assert_eq!(op.m2l_on(l), HelmholtzM2l::Rotation, "{what}: level {l}");
        }
        mixed += levels
            .iter()
            .filter(|&&(l, classes)| classes < 34 && rcr_pairs[l] > 0)
            .count();
        let diagonal_errors = errors(scenario, &inputs, &want, 0, comm);
        if comm.rank() == 0 {
            println!(
                "{what}: levels (level, classes) {levels:?}, diagonal pairs {diagonal_pairs:?}, \
                 RCR pairs {rcr_pairs:?}; φ {:.3e} against {:.3e} ({:.3}×), ∇φ {:.3e} against \
                 {:.3e}",
                diagonal_errors.0,
                plain_errors.0,
                diagonal_errors.0 / plain_errors.0,
                diagonal_errors.1,
                plain_errors.1,
            );
        }
        assert!(
            diagonal_errors.0 <= DIAGONAL_RATIO * plain_errors.0
                && diagonal_errors.1 <= DIAGONAL_RATIO * plain_errors.1,
            "{what}: errors {diagonal_errors:?} against {plain_errors:?} without it"
        );
        drop(fmm);
        // Threads and chunks.
        let mut runs: Vec<(usize, Option<usize>)> = vec![(2, None)];
        if !cfg!(tetraleaf_unoptimized) {
            runs.push((4, None));
        }
        // Every width in optimised builds; 1 and 3 at opt-level 0 (`tetraleaf_unoptimized`: each
        // run there takes up to 5 s on the cube on the M6).
        let widths: &[usize] = if cfg!(tetraleaf_unoptimized) {
            &[1, 3]
        } else {
            &[1, 2, 3, 5, 7]
        };
        for &chunk in widths {
            runs.push((1, Some(chunk)));
        }
        runs.push((2, Some(3)));
        for (threads, chunk) in runs {
            let named = diagonal
                .clone()
                .threads(threads)
                .tune(|t| t.diagonal_chunk(chunk));
            let (fmm, got) = run(&named, &inputs, kind, comm);
            check_diagonal_times(&what, &fmm, threads, 1, comm);
            drop(fmm);
            assert_same(
                &format!("{what} at {threads} threads, chunks of {chunk:?}"),
                &got,
                &want,
                comm,
            );
        }
        check_one_rank(&what, &diagonal, &inputs, kind, &want, comm);
        if setting == "Rotation" {
            #[cfg(feature = "rustfft")]
            check_phi_step(
                &what,
                tetraleaf_exec::helmholtz::HelmholtzPhiStep::RustFft,
                scenario,
                &diagonal,
                &inputs,
                &want,
                comm,
            );
            #[cfg(feature = "fftw")]
            check_phi_step(
                &what,
                tetraleaf_exec::helmholtz::HelmholtzPhiStep::Fftw,
                scenario,
                &diagonal,
                &inputs,
                &want,
                comm,
            );
            check_interpolated(
                &what,
                scenario,
                &ruled,
                &inputs,
                &direct_classes,
                plain_errors,
                comm,
            );
            for build in [TransferBuild::Direct, TransferBuild::Interpolated] {
                check_diagonal_store(&what, scenario, build, &inputs, comm);
            }
            // The budget's floor: every level falls back to RCR, Rotation's bits.
            let (fmm, floor) = run(
                &diagonal.clone().tune(|t| t.diagonal_budget(0)),
                &inputs,
                kind,
                comm,
            );
            assert!(
                (0..fmm.nlevels()).all(|l| fmm.report().operator().diagonal_classes(l).is_none()),
                "{what}: a level diagonal at the budget's floor"
            );
            drop(fmm);
            assert_same(
                &format!("{what} at the budget's floor"),
                &floor,
                &plain,
                comm,
            );
            // Two vectors, each the one-vector FMM.
            let two = Inputs::new(scenario, 2, comm);
            let (fmm, both) = run(&diagonal.clone().vectors(2), &two, kind, comm);
            check_diagonal_times(&format!("{what}, two vectors"), &fmm, 1, 2, comm);
            drop(fmm);
            for v in 0..2 {
                let one = Inputs {
                    sources: two.sources.clone(),
                    targets: two.targets.clone(),
                    charges: vec![two.charges[v].clone()],
                };
                let (_, single) = run(&diagonal, &one, kind, comm);
                let column = |output: &Output<f64>, v: usize| {
                    let phi = output.potential_of(v);
                    let mut bits: Vec<u64> = phi
                        .re
                        .iter()
                        .chain(phi.im.unwrap_or(&[]))
                        .map(|x| x.to_bits())
                        .collect();
                    if let Some(g) = output.gradient_of(v) {
                        let im = g.im.unwrap_or(&[]);
                        bits.extend(g.re.iter().chain(im).flatten().map(|x| x.to_bits()));
                    }
                    bits
                };
                assert!(
                    everywhere(column(&both, v) == column(&single, 0), comm),
                    "{what}: vector {v} of two is not the one-vector FMM bit for bit"
                );
            }
        }
    }
    assert!(
        everywhere(taken > 0, comm),
        "{name}: the time rule took no level at free costs"
    );
    // A tolerance the form meets on every class of some level (Helmholtz CH2.2b1): that level
    // has no RCR pair, so no RCR M2L tables.
    let whole = builder(scenario).diagonal(HelmholtzDiagonal::Tolerance(WHOLE_LEVEL_TOLERANCE));
    let (fmm, want) = run(&whole, &inputs, kind, comm);
    let what = format!("{name}, Rotation with the diagonal M2L at {WHOLE_LEVEL_TOLERANCE}");
    let whole_levels = check_m2l_tables(&what, &fmm, &whole, &inputs, kind, &want, comm);
    assert!(
        everywhere(whole_levels > 0, comm),
        "{what}: no level took every class"
    );
    drop(fmm);
    let (fmm, two) = run(&whole.clone().threads(2), &inputs, kind, comm);
    drop(fmm);
    assert_same(&format!("{what} at 2 threads"), &two, &want, comm);
    check_one_rank(&what, &whole, &inputs, kind, &want, comm);
    let mut mixed_anywhere = 0;
    comm.all_reduce_into(&mixed, &mut mixed_anywhere, SystemOperation::max());
    mixed_anywhere
}

/// The exponential M2L's tables, buffer and scratch only on the levels with V pairs (Helmholtz
/// CH8.5), on `scenario` under PlaneWave and under the library's Auto, each with every V pair
/// between leaves converted (`VNear::Crossover(∞)`: a level whose parents have leaves alone for
/// children loses every pair): on every rank a level with waves (`m2l_on`) has its tables
/// (`plane_wave_table_build`) exactly where some rank's plan has a V pair on it; the FMM with
/// the test hook (`m2l_tables_everywhere`: the waves' tables on every level with waves, the
/// tables before CH8.5) has them on every such level, the same M2L per level, at least the
/// waves' bytes and buffer, and the output bit for bit; 2 threads and the one-rank FMM bit for
/// bit. Returns the levels left out (with waves, without V pairs) over both settings.
fn check_wave_tables(scenario: &Scenario, comm: &SimpleCommunicator) -> usize {
    let start = Instant::now();
    let inputs = Inputs::new(scenario, 1, comm);
    let kind = scenario.charges;
    let mut left_out = 0;
    for (setting, base) in [
        ("PlaneWave", builder(scenario).m2l(HelmholtzM2l::PlaneWave)),
        ("Auto", default_builder(scenario)),
    ] {
        let what = format!("{}: the waves where V pairs, {setting}", scenario.name);
        let settings = base.tune(|t| t.near_v(VNear::Crossover(f64::INFINITY)));
        let (fmm, output) = run(&settings, &inputs, kind, comm);
        let op = fmm.report().operator();
        let nlevels = fmm.nlevels();
        // Under `NodeTables::Auto` (`PerNode` on multi-rank nodes), only the node leader
        // reports non-zero `LevelBuild::bytes`; reduce across ranks so every rank checks
        // whether the node built wave tables on level `l`.
        let built = |op: &tetraleaf_exec::helmholtz::HelmholtzOperator<f64>| {
            let local_bytes: Vec<u64> = (0..nlevels)
                .map(|l| {
                    op.plane_wave_table_build()
                        .levels
                        .get(l)
                        .map_or(0, |b| b.bytes as u64)
                })
                .collect();
            let mut max_bytes = vec![0u64; nlevels];
            comm.all_reduce_into(&local_bytes[..], &mut max_bytes[..], SystemOperation::max());
            max_bytes.into_iter().map(|b| b > 0).collect::<Vec<_>>()
        };
        let built_op = built(op);
        // The plan the evaluator runs is the one the tables were sized from: no V rule after the
        // plan runs under a named crossover (`VAfterPlan` reads `VNear::CostModel`'s), and the
        // assigned `Global` locals only move rows, never a pair between ranks' unions.
        let local: Vec<u64> = (0..nlevels)
            .map(|l| fmm.plan().level(l).v().len() as u64)
            .collect();
        let mut pairs = vec![0u64; nlevels];
        comm.all_reduce_into(&local[..], &mut pairs[..], SystemOperation::max());
        let waves: Vec<bool> = (0..nlevels)
            .map(|l| op.m2l_on(l) == HelmholtzM2l::PlaneWave)
            .collect();
        let ok = (0..nlevels).all(|l| built_op[l] == (waves[l] && pairs[l] > 0));
        assert!(
            everywhere(ok, comm),
            "{what}: waves' tables on a level without V pairs, or none on one with \
             (waves {waves:?}, V pairs {pairs:?})"
        );
        let here = (0..nlevels).filter(|&l| waves[l] && pairs[l] == 0).count();
        left_out += here;
        // No quadrature for a level left out (Helmholtz CH4.7b1a): neither CH8.5's left-out count
        // nor, on several ranks, the assigned `Global` locals' weights count its waves (Yukawa's
        // Auto choice reads every candidate level's).
        let counted = op.counted_wave_levels();
        let ok = scenario.k.0 == 0.0
            || (0..nlevels).all(|l| !(waves[l] && pairs[l] == 0) || !counted[l]);
        assert!(
            everywhere(ok, comm),
            "{what}: the build counted a left-out level's waves (counted {counted:?}, waves \
             {waves:?}, V pairs {pairs:?})"
        );
        // Nor the form choice on the build (Helmholtz CH4.7b2a), which weighs no level without V pairs.
        if setting == "Auto" && scenario.k.0 != 0.0 {
            let (built, _) = run(
                &settings
                    .clone()
                    .tune(|t| t.form_choice(FormChoice::Build { evaluations: 1 })),
                &inputs,
                kind,
                comm,
            );
            let counted = built.report().operator().counted_wave_levels();
            let ok = (0..nlevels).all(|l| !(waves[l] && pairs[l] == 0) || !counted[l]);
            assert!(
                everywhere(ok, comm),
                "{what}: the form choice counted a left-out level's waves ({counted:?})"
            );
        }
        let (bytes, buffer) = (op.plane_wave_bytes(), op.plane_wave_buffer_bytes());
        let (all, got) = run(
            &settings.clone().tune(|t| t.m2l_tables_everywhere(true)),
            &inputs,
            kind,
            comm,
        );
        let hook = all.report().operator();
        // The hook counts every level: the same assignment, and the counts a report asks for.
        let ok = (0..nlevels).all(|l| {
            fmm.plan().global_assignees(l) == all.plan().global_assignees(l)
                && op.plane_wave_waves(l) == hook.plane_wave_waves(l)
        });
        assert!(
            everywhere(ok, comm),
            "{what}: the assignment or the waves counted on demand against the hook's"
        );
        let built_hook = built(hook);
        let ok = (0..nlevels).all(|l| hook.m2l_on(l) == op.m2l_on(l) && built_hook[l] == waves[l])
            && hook.plane_wave_bytes() >= bytes
            && hook.plane_wave_buffer_bytes() >= buffer
            && (here == 0 || hook.plane_wave_bytes() > bytes);
        assert!(
            everywhere(ok, comm),
            "{what}: the hook's waves not on every level with waves, or not more bytes"
        );
        let hook_bytes = hook.plane_wave_bytes();
        drop(all);
        drop(fmm);
        assert_same(&format!("{what}: the hook"), &got, &output, comm);
        let (_, threaded) = run(&settings.clone().threads(2), &inputs, kind, comm);
        assert_same(&format!("{what}, 2 threads"), &threaded, &output, comm);
        check_one_rank(&what, &settings, &inputs, kind, &output, comm);
        if comm.rank() == 0 {
            println!(
                "{what}: {here} levels with waves left out (waves {waves:?}, V pairs {pairs:?}), \
                 {bytes} bytes of waves against {hook_bytes} with them everywhere"
            );
        }
    }
    if comm.rank() == 0 {
        println!(
            "{}: the waves where V pairs, checks passed in {:.1?}",
            scenario.name,
            start.elapsed()
        );
    }
    left_out
}

/// The diagonal form's tolerance at which some level of each diagonal scenario takes all 34
/// classes (Helmholtz CH2.2b1; its errors are not checked).
const WHOLE_LEVEL_TOLERANCE: f64 = 0.1;

/// RCR's M2L tables only on the levels with an RCR pair (Helmholtz CH2.2b1), on `fmm`, built by
/// `builder`, whose output is `want`: on every rank the levels with M2L tables are those from 2
/// whose M2L is Rotation's and that the diagonal form does not take whole (all 34 classes), the
/// M2L blocks stored only there; and the FMM with M2L tables on every level from 2
/// (`m2l_tables_everywhere`, the tables before CH2.2b1) gives `want` bit for bit, with at least
/// the tables' bytes. Returns the levels the form takes whole.
fn check_m2l_tables(
    what: &str,
    fmm: &HelmholtzFmm<'_, f64>,
    builder: &HelmholtzFmmBuilder,
    inputs: &Inputs,
    kind: ChargeKind,
    want: &Output<f64>,
    comm: &SimpleCommunicator,
) -> usize {
    let op = fmm.report().operator();
    let whole = |l: usize| op.diagonal_classes(l).is_some_and(|c| c.len() == 34);
    let read = |l: usize| l >= 2 && op.m2l_on(l) == HelmholtzM2l::Rotation && !whole(l);
    let ok = (0..fmm.nlevels()).all(|l| {
        op.tables().has_m2l(l) == read(l) && (read(l) || !op.tables().m2l_blocks_stored(l))
    });
    assert!(
        everywhere(ok, comm),
        "{what}: M2L tables or blocks on a level without an RCR pair, or none on one with"
    );
    let wholes = (2..fmm.nlevels()).filter(|&l| whole(l)).count();
    let dropped: Vec<usize> = (2..fmm.nlevels())
        .filter(|&l| !op.tables().has_m2l(l))
        .collect();
    let bytes = op.tables().bytes();
    let (all, got) = run(
        &builder.clone().tune(|t| t.m2l_tables_everywhere(true)),
        inputs,
        kind,
        comm,
    );
    let tables = all.report().operator().tables();
    let all_bytes = tables.bytes();
    // Fewer bytes where a level lost its tables: these trees' blocks fit the budget, so no
    // freed budget stores another level's blocks in their place (which could outweigh them).
    let ok = (0..all.nlevels()).all(|l| tables.has_m2l(l) == (l >= 2))
        && all_bytes >= bytes
        && (dropped.is_empty() || all_bytes > bytes);
    assert!(
        everywhere(ok, comm),
        "{what}: the hook's tables not on every level from 2, or not more bytes"
    );
    drop(all);
    assert_same(
        &format!("{what}: M2L tables on every level"),
        &got,
        want,
        comm,
    );
    if comm.rank() == 0 {
        println!(
            "{what}: RCR M2L tables left out on levels {dropped:?} ({wholes} taken whole by the \
             diagonal form), {bytes} table bytes against {all_bytes} with them on every level"
        );
    }
    wholes
}

/// The diagonal form's φ step by the FFT `step` (rustfft, Helmholtz CH4.6a1, feature `rustfft`;
/// FFTW, CH4.6b, feature `fftw`) on `diagonal`'s settings, against the product's output `want` of
/// the same settings: every diagonal level runs `step`; the output's distance from the product's (relative ℓ2 over every value) within
/// `PHI_SHARE` of the product's error against the direct sum (each conversion is the product's
/// within a few u, and the form's low-frequency conditioning amplifies that as it does the
/// product's own rounding: the operator's unit test `the_fft_within_the_forms_own_rounding`;
/// rustfft 4.8·10⁻¹² and 1.8·10⁻⁸ here, at most 3.1·10⁻³ of the error), and its errors within
/// `PHI_RATIO` of the product's; 2 threads (4 in optimised builds) and
/// chunks of 3 bit for bit; on several ranks the one-rank FMM bit for bit; and the test hook: one
/// rank's fingerprints salted, every level runs the product on every rank, the product's output
/// bit for bit (on one rank the salt changes nothing).
#[cfg(any(feature = "rustfft", feature = "fftw"))]
fn check_phi_step(
    what: &str,
    step: tetraleaf_exec::helmholtz::HelmholtzPhiStep,
    scenario: &Scenario,
    diagonal: &HelmholtzFmmBuilder,
    inputs: &Inputs,
    want: &Output<f64>,
    comm: &SimpleCommunicator,
) {
    use tetraleaf_exec::helmholtz::HelmholtzPhiStep;
    const PHI_SHARE: f64 = 0.03;
    const PHI_RATIO: f64 = 1.01;
    let kind = scenario.charges;
    let what = format!("{what}, φ step by {step}");
    let fft = diagonal.clone().phi_step(step);
    let steps = |fmm: &HelmholtzFmm<'_, f64>| -> Vec<Option<HelmholtzPhiStep>> {
        (0..fmm.nlevels())
            .map(|l| fmm.report().operator().phi_step_on(l))
            .collect()
    };
    let (fmm, got) = run(&fft, inputs, kind, comm);
    let on = steps(&fmm);
    check_diagonal_times(&what, &fmm, 1, 1, comm);
    drop(fmm);
    assert!(
        everywhere(
            on.iter().any(Option::is_some) && on.iter().flatten().all(|&s| s == step),
            comm
        ),
        "{what}: the levels' φ steps {on:?}"
    );
    // Round-off against the product.
    let values =
        |o: &Output<f64>| -> Vec<f64> { bits(o).into_iter().map(f64::from_bits).collect() };
    let (g, w) = (values(&got), values(want));
    let difference = global_sum(g.iter().zip(&w).map(|(a, b)| (a - b) * (a - b)).sum(), comm);
    let norm = global_sum(w.iter().map(|b| b * b).sum(), comm);
    let relative = (difference / norm).sqrt();
    let (fft_errors, product_errors) = (
        errors(scenario, inputs, &got, 0, comm),
        errors(scenario, inputs, want, 0, comm),
    );
    if comm.rank() == 0 {
        println!(
            "{what}: levels {on:?}; {relative:.2e} from the product; φ {:.3e} against the \
             product's {:.3e} ({:.4}×)",
            fft_errors.0,
            product_errors.0,
            fft_errors.0 / product_errors.0
        );
    }
    assert!(
        relative <= PHI_SHARE * product_errors.0,
        "{what}: {relative:.2e} from the product, its error {:.2e}",
        product_errors.0
    );
    assert!(
        fft_errors.0 <= PHI_RATIO * product_errors.0
            && fft_errors.1 <= PHI_RATIO * product_errors.1,
        "{what}: errors {fft_errors:?} against the product's {product_errors:?}"
    );
    // Threads and chunks (4 threads in optimised builds, not at opt-level 0).
    let mut runs = vec![(2, None), (2, Some(3)), (1, Some(1))];
    if !cfg!(tetraleaf_unoptimized) {
        runs.push((4, None));
    }
    for (threads, chunk) in runs {
        let (_, again) = run(
            &fft.clone()
                .threads(threads)
                .tune(|t| t.diagonal_chunk(chunk)),
            inputs,
            kind,
            comm,
        );
        assert_same(
            &format!("{what} at {threads} threads, chunks of {chunk:?}"),
            &again,
            &got,
            comm,
        );
    }
    check_one_rank(&what, &fft, inputs, kind, &got, comm);
    // The hook: rank 0's fingerprints salted.
    let salted = fft
        .clone()
        .tune(|t| t.phi_fingerprint_salt(if comm.rank() == 0 { 0x5a17 } else { 0 }));
    let (fmm, product) = run(&salted, inputs, kind, comm);
    let on = steps(&fmm);
    drop(fmm);
    if comm.size() > 1 {
        assert!(
            everywhere(
                on.iter().flatten().all(|&s| s == HelmholtzPhiStep::Product),
                comm
            ),
            "{what}: one rank's fingerprints differ, yet the levels run {on:?}"
        );
        assert_same(
            &format!("{what}: one rank's fingerprints differ, the product"),
            &product,
            want,
            comm,
        );
    } else {
        assert_same(
            &format!("{what}: salted on one rank, {step}"),
            &product,
            &got,
            comm,
        );
    }
    if comm.rank() == 0 {
        println!("{what}: threads, chunks, one rank and the fingerprints' agreement checked");
    }
}

/// The diagonal form's time rule (Helmholtz CH4.3b1, `HelmholtzDiagonal::Auto`) on `base`'s
/// settings, at the machine's costs and at free ones (where the form takes every level the
/// bound's classes reach, the levels with waves under Auto included): the builder's shapes on
/// every rank the same, their pairs the plan's V pairs (`LevelShape`), the classes the same on
/// every rank, the errors against the direct sum within [`DIAGONAL_RATIO`] of `plain` (the
/// setting's without the form), on P ranks the one-rank FMM bit for bit and its shapes (the
/// decision a function of rank-invariant counts); at free costs also 2 threads and chunk widths
/// bit for bit. Returns the levels taken at free costs.
fn check_diagonal_auto(
    what: &str,
    scenario: &Scenario,
    base: &HelmholtzFmmBuilder,
    inputs: &Inputs,
    plain: (f64, f64),
    comm: &SimpleCommunicator,
) -> usize {
    let kind = scenario.charges;
    let mut taken_free = 0;
    for (costs_name, costs) in [
        ("its machine's costs", None),
        ("free costs", Some(FREE_DIAGONAL)),
    ] {
        let what = format!("{what}, the time rule at {costs_name}");
        let auto = base
            .clone()
            .diagonal(HelmholtzDiagonal::Auto)
            .tune(|t| t.diagonal_costs(costs));
        let (fmm, want) = run(&auto, inputs, kind, comm);
        let op = fmm.report().operator();
        let nlevels = fmm.nlevels();
        if let Some(costs) = costs {
            assert_eq!(op.diagonal_costs(), costs, "{what}");
        }
        let shapes = op
            .diagonal_shapes()
            .unwrap_or_else(|| panic!("{what}: the builder gave no shapes"))
            .to_vec();
        let flat: Vec<u64> = shapes
            .iter()
            .flat_map(|s| [s.targets, s.sources].into_iter().chain(s.class_pairs))
            .collect();
        let mut agreed = flat.clone();
        comm.all_reduce_into(&flat[..], &mut agreed[..], SystemOperation::max());
        assert!(
            everywhere(agreed == flat, comm),
            "{what}: the shapes differ between ranks"
        );
        // The distinct sources whose waves the ranks compute (Helmholtz CH4.3f): not counted by
        // default (no decision reads the partition); under `rank_wave_sources` some on every level
        // with a V row, at most every rank's sources of its pairs, the rest of the shapes the same.
        assert!(
            shapes.iter().all(|s| s.sources == 0),
            "{what}: sources counted by default"
        );
        let (ranked, _) = run(
            &auto.clone().tune(|t| t.rank_wave_sources(true)),
            inputs,
            kind,
            comm,
        );
        let counted = ranked
            .report()
            .operator()
            .diagonal_shapes()
            .unwrap_or_else(|| panic!("{what}: the builder gave no shapes"))
            .to_vec();
        drop(ranked);
        for (l, (shape, plain)) in counted.iter().zip(&shapes).enumerate() {
            assert!(
                (shape.targets == 0) == (shape.sources == 0)
                    && shape.sources <= shape.pairs()
                    && (shape.targets, shape.class_pairs) == (plain.targets, plain.class_pairs),
                "{what}: level {l}'s {} sources for {} targets and {} pairs",
                shape.sources,
                shape.targets,
                shape.pairs()
            );
        }
        if let Some(levels) = fmm.report().level_shapes() {
            for (l, (shape, level)) in shapes.iter().zip(levels).enumerate() {
                assert_eq!(shape.pairs(), level.pairs, "{what}: level {l}'s V pairs");
                assert!(
                    shape.targets <= level.targets,
                    "{what}: level {l}'s targets"
                );
            }
        }
        let classes: Vec<Vec<usize>> = (0..nlevels)
            .map(|l| op.diagonal_classes(l).unwrap_or_default())
            .collect();
        let flat: Vec<u64> = classes
            .iter()
            .flat_map(|level| {
                let mut row = [0u64; 34];
                for &c in level {
                    row[c] = 1;
                }
                row
            })
            .collect();
        let mut agreed = flat.clone();
        comm.all_reduce_into(&flat[..], &mut agreed[..], SystemOperation::max());
        assert!(
            everywhere(agreed == flat, comm),
            "{what}: the classes differ between ranks"
        );
        let levels: Vec<(usize, usize, HelmholtzM2l)> = (0..nlevels)
            .filter(|&l| !classes[l].is_empty())
            .map(|l| (l, classes[l].len(), op.m2l_on(l)))
            .collect();
        drop(fmm);
        let errors = errors(scenario, inputs, &want, 0, comm);
        if comm.rank() == 0 {
            println!(
                "{what}: (level, classes, M2L) {levels:?}; φ {:.3e} against {:.3e} ({:.3}×), ∇φ \
                 {:.3e} against {:.3e}",
                errors.0,
                plain.0,
                errors.0 / plain.0,
                errors.1,
                plain.1,
            );
        }
        assert!(
            errors.0 <= DIAGONAL_RATIO * plain.0 && errors.1 <= DIAGONAL_RATIO * plain.1,
            "{what}: errors {errors:?} against {plain:?} without the diagonal form"
        );
        // On P ranks the one-rank FMM's bits (the choice a function of rank-invariant counts),
        // and its shapes.
        check_one_rank(&what, &auto, inputs, kind, &want, comm);
        if comm.size() > 1 {
            let one = SimpleCommunicator::self_comm();
            let union_inputs = Inputs {
                sources: union_points(&inputs.sources, comm).0,
                targets: union_points(&inputs.targets, comm).0,
                charges: inputs
                    .charges
                    .iter()
                    .map(|(re, im)| (union(re, comm).0, union(im, comm).0))
                    .collect(),
            };
            let (fmm, _) = run(&auto.clone().threads(1), &union_inputs, kind, &one);
            let same = fmm.report().operator().diagonal_shapes() == Some(&shapes[..]);
            drop(fmm);
            assert!(
                everywhere(same, comm),
                "{what}: the shapes differ from the one-rank FMM's"
            );
        }
        if costs.is_some() {
            taken_free = levels.len();
            for (threads, chunk) in [(2, None), (1, Some(3)), (2, Some(1))] {
                let named = auto
                    .clone()
                    .threads(threads)
                    .tune(|t| t.diagonal_chunk(chunk));
                let (fmm, got) = run(&named, inputs, kind, comm);
                drop(fmm);
                assert_same(
                    &format!("{what} at {threads} threads, chunks of {chunk:?}"),
                    &got,
                    &want,
                    comm,
                );
            }
        }
    }
    taken_free
}

/// The diagonal M2L with interpolated transfer functions (Helmholtz CH4.2c2) on `diagonal`'s
/// settings, the build not named: the library's default ([`DEFAULT_DIAGONAL_BUILD`],
/// interpolated since CH4.2c2's sign-off) reported, each level's classes within the direct build's
/// (`direct_classes`; C_T = 0.23 against 0.15) and the same on every rank, the errors against
/// the direct sum within [`DIAGONAL_RATIO`] of Rotation's (`plain`), 2 threads bit for bit one,
/// on P ranks the one-rank FMM bit for bit.
fn check_interpolated(
    what: &str,
    scenario: &Scenario,
    diagonal: &HelmholtzFmmBuilder,
    inputs: &Inputs,
    direct_classes: &[Vec<usize>],
    plain: (f64, f64),
    comm: &SimpleCommunicator,
) {
    let kind = scenario.charges;
    let what = format!("{what}, interpolated");
    let interpolated = diagonal.clone();
    let (fmm, want) = run(&interpolated, inputs, kind, comm);
    let op = fmm.report().operator();
    assert_eq!(DEFAULT_DIAGONAL_BUILD, TransferBuild::Interpolated);
    assert_eq!(
        op.diagonal_build(),
        TransferBuild::Interpolated,
        "{what}: the default"
    );
    let classes: Vec<Vec<usize>> = (0..fmm.nlevels())
        .map(|l| op.diagonal_classes(l).unwrap_or_default())
        .collect();
    drop(fmm);
    let within = classes
        .iter()
        .zip(direct_classes)
        .all(|(i, d)| i.iter().all(|c| d.contains(c)));
    assert!(
        everywhere(within, comm),
        "{what}: classes {classes:?} not within the direct build's {direct_classes:?}"
    );
    let flat: Vec<u64> = classes
        .iter()
        .flat_map(|level| {
            let mut row = [0u64; 34];
            for &c in level {
                row[c] = 1;
            }
            row
        })
        .collect();
    let mut agreed = flat.clone();
    comm.all_reduce_into(&flat[..], &mut agreed[..], SystemOperation::max());
    assert!(
        everywhere(agreed == flat, comm),
        "{what}: the classes differ between ranks"
    );
    assert!(
        classes.iter().any(|c| !c.is_empty()),
        "{what}: no level diagonal"
    );
    let errors = errors(scenario, inputs, &want, 0, comm);
    if comm.rank() == 0 {
        let counts: Vec<(usize, usize, usize)> = classes
            .iter()
            .zip(direct_classes)
            .enumerate()
            .filter(|(_, (i, d))| !i.is_empty() || !d.is_empty())
            .map(|(l, (i, d))| (l, i.len(), d.len()))
            .collect();
        println!(
            "{what}: (level, classes, direct's) {counts:?}; φ {:.3e} against {:.3e} ({:.3}×), ∇φ \
             {:.3e} against {:.3e}",
            errors.0,
            plain.0,
            errors.0 / plain.0,
            errors.1,
            plain.1,
        );
    }
    assert!(
        errors.0 <= DIAGONAL_RATIO * plain.0 && errors.1 <= DIAGONAL_RATIO * plain.1,
        "{what}: errors {errors:?} against {plain:?} without the diagonal form"
    );
    let (fmm, two) = run(&interpolated.clone().threads(2), inputs, kind, comm);
    drop(fmm);
    assert_same(&format!("{what} at 2 threads"), &two, &want, comm);
    check_one_rank(&what, &interpolated, inputs, kind, &want, comm);
}

/// Checks the diagonal level call's times and counts (Helmholtz CH4.2b2) after the evaluations
/// of `fmm` on `threads` threads with `vectors` vectors: on every diagonal level where this rank
/// has V pairs both passes timed and within the level's M2L time, S → F, the pairs and F → R
/// timed, the RCR pairs exactly where some pair stayed RCR, the threads' parts within the
/// threads × the passes; the parts zero on every other level; each level call converts back
/// one accumulator per target with a diagonal pair and vector (all its V rows where the level
/// takes every class, at most those elsewhere); the build times and the multiply-adds on the
/// diagonal levels alone; on every rank or none.
fn check_diagonal_times(
    what: &str,
    fmm: &HelmholtzFmm<'_, f64>,
    threads: usize,
    vectors: usize,
    comm: &SimpleCommunicator,
) {
    let op = fmm.report().operator();
    let times = level_times(fmm, OperatorKind::M2l);
    let (parts, counts) = (op.diagonal_times(), op.diagonal_counts());
    let mut problems: Vec<String> = Vec::new();
    if parts.len() != fmm.nlevels() || counts.back.len() != fmm.nlevels() {
        problems.push(format!("{} levels of times", parts.len()));
    }
    for level in 0..fmm.nlevels().min(parts.len()) {
        let t = parts[level];
        let view = fmm.plan().level(level).v();
        let rows = (0..view.nrows())
            .filter(|&r| !view.row(r).0.is_empty())
            .count();
        let calls = counts.level_calls[level];
        let built = op.diagonal_build_time(level);
        let adds = op.diagonal_multiply_adds(level);
        match op.diagonal_classes(level) {
            Some(classes) => {
                let thread_time = t.s2f + t.pairs + t.f2r + t.rcr;
                let wall = threads as u32 * (t.signatures + t.targets);
                let (diagonal, rcr) = (
                    counts.diagonal_pairs[level] > 0,
                    counts.rcr_pairs[level] > 0,
                );
                let ok = if rows == 0 {
                    thread_time.is_zero() && counts.back[level] == 0
                } else {
                    !t.targets.is_zero()
                        && t.signatures + t.targets <= times[level]
                        && t.signatures.is_zero() != diagonal
                        && t.s2f.is_zero() != diagonal
                        && t.pairs.is_zero() != diagonal
                        && t.f2r.is_zero() != diagonal
                        && (counts.back[level] > 0) == diagonal
                        && t.rcr.is_zero() != rcr
                        && thread_time <= wall
                        && match classes.len() {
                            34 => counts.back[level] == calls * rows * vectors,
                            _ => counts.back[level] <= calls * rows * vectors,
                        }
                };
                if !ok || built.is_none_or(|(w, c)| w.is_zero() || c.is_zero()) || adds.is_none() {
                    problems.push(format!(
                        "level {level}: {t:?}, M2L {:?}, {rows} rows, {calls} calls, back {}, \
                         RCR pairs {}, built {built:?}, multiply-adds {adds:?}",
                        times[level], counts.back[level], counts.rcr_pairs[level]
                    ));
                }
            }
            None => {
                if t != DiagonalTimes::default() || built.is_some() || adds.is_some() {
                    problems.push(format!("level {level} not diagonal: {t:?}, {built:?}"));
                }
            }
        }
    }
    assert!(
        everywhere(problems.is_empty(), comm),
        "{what} at {threads} threads: the diagonal times (rank {}: {problems:?})",
        comm.rank()
    );
}

/// The bound's damping factor (Helmholtz CH5.1c2; module documentation): under each setting (Rotation
/// with the rule and the direct build; the library's Auto with the waves at free form costs) the
/// factor of the radii takes a superset of S6's classes on every level, more on some, the errors within
/// `DIAGONAL_RATIO` of the form off, 2 threads and the one-rank FMM bit for bit. Returns the levels on
/// which it took more classes.
fn check_diagonal_damping(scenario: &Scenario, comm: &SimpleCommunicator) -> usize {
    let kind = scenario.charges;
    let inputs = Inputs::new(scenario, 1, comm);
    let free = DiagonalCosts {
        s2f: [0.0, 0.0],
        f2r: [0.0, 0.0],
        pair: [0.0, 0.0],
        rotation: [1.0, 1.0],
        plane_wave: [1e12, 1e12],
    };
    let mut more = 0;
    for (setting, base, form) in [
        ("Rotation", builder(scenario), HelmholtzDiagonal::Rule),
        (
            "Auto",
            default_builder(scenario).tune(|t| t.diagonal_costs(Some(free))),
            HelmholtzDiagonal::Auto,
        ),
    ] {
        let what = format!("{}, {setting}, the damping factor", scenario.name);
        let (fmm, plain) = run(&base, &inputs, kind, comm);
        drop(fmm);
        let plain_errors = errors(scenario, &inputs, &plain, 0, comm);
        let ruled = base
            .clone()
            .diagonal(form)
            .tune(|t| t.diagonal_build(TransferBuild::Direct));
        let (fmm, s6) = run(&ruled, &inputs, kind, comm);
        let s6_classes: Vec<Vec<usize>> = (0..fmm.nlevels())
            .map(|l| {
                fmm.report()
                    .operator()
                    .diagonal_classes(l)
                    .unwrap_or_default()
            })
            .collect();
        drop(fmm);
        // S6's factor named: the default's bits.
        let (fmm, named) = run(
            &ruled
                .clone()
                .tune(|t| t.diagonal_damping(DampingFactor::S6)),
            &inputs,
            kind,
            comm,
        );
        drop(fmm);
        assert_same(&format!("{what}: S6's named"), &named, &s6, comm);
        let radii = ruled
            .clone()
            .tune(|t| t.diagonal_damping(DampingFactor::RADII));
        let (fmm, want) = run(&radii, &inputs, kind, comm);
        assert_eq!(
            fmm.report().operator().diagonal_damping(),
            DampingFactor::RADII
        );
        let radii_classes: Vec<Vec<usize>> = (0..fmm.nlevels())
            .map(|l| {
                fmm.report()
                    .operator()
                    .diagonal_classes(l)
                    .unwrap_or_default()
            })
            .collect();
        drop(fmm);
        let mut levels_more = 0;
        for (l, (before, after)) in s6_classes.iter().zip(&radii_classes).enumerate() {
            assert!(
                before.iter().all(|c| after.contains(c)),
                "{what}: level {l}: {before:?} not within {after:?}"
            );
            levels_more += usize::from(after.len() > before.len());
        }
        let got = errors(scenario, &inputs, &want, 0, comm);
        if comm.rank() == 0 {
            println!(
                "{what}: classes by level S6 {:?}, radii {:?}; φ {:.3e} against {:.3e} the form \
                 off ({:.3}×), ∇φ {:.3e} against {:.3e}",
                s6_classes.iter().map(Vec::len).collect::<Vec<_>>(),
                radii_classes.iter().map(Vec::len).collect::<Vec<_>>(),
                got.0,
                plain_errors.0,
                got.0 / plain_errors.0,
                got.1,
                plain_errors.1,
            );
        }
        assert!(
            got.0 <= DIAGONAL_RATIO * plain_errors.0 && got.1 <= DIAGONAL_RATIO * plain_errors.1,
            "{what}: errors {got:?} against {plain_errors:?} with the form off"
        );
        let (fmm, threaded) = run(&radii.clone().threads(2), &inputs, kind, comm);
        drop(fmm);
        assert_same(&format!("{what} at 2 threads"), &threaded, &want, comm);
        check_one_rank(&what, &radii, &inputs, kind, &want, comm);
        assert!(levels_more > 0, "{what}: no level took more classes");
        more += levels_more;
    }
    more
}

/// Complex k's f64 range on the form's levels (Helmholtz CH5.5, the H5 gate's G1), on
/// [`range_scenario`] (level 2: k̂ = 3.75 + 125i, where e^{ik̂|t|} underflows on 25 classes), four
/// settings: the library's defaults (with 32 points per leaf, so that the tree does not depend on the
/// machine class); the defaults with the time rule at free form costs (the
/// defaults' route to the form wherever the bound allows it); Rotation with pruning off and the form
/// by the rule under S6's factor (the default); the same under the factor of the radii. Each: level 2
/// in the tree and not pruned (the rule judges it), every output finite, φ and ∇φ within the
/// scenario's bound in relative ℓ2 against the direct sum over every rank's sources, 2 threads and
/// the one-rank FMM bit for bit. S6's factor takes no class on any level; the radii's takes level 2
/// with its farthest class (|t| = 2√27, Im k̂|t| = 1,299: its table from the series formed without
/// e^{Im z}). Before CH5.5 the second, third and fourth settings returned NaN (the bound at its floor
/// C₀ u, the tables 0 · ∞); the first keeps level 2 on RCR by the time rule with or without CH5.5.
/// Returns the levels on the form under the radii's factor.
fn check_diagonal_range(scenario: &Scenario, comm: &SimpleCommunicator) -> usize {
    let kind = scenario.charges;
    let inputs = Inputs::new(scenario, 1, comm);
    let k = Wavenumber::new(scenario.k.0, scenario.k.1).unwrap();
    // The leaf size named: the library's reads the machine class (on x86 this tree has no level 2).
    let defaults = HelmholtzFmmBuilder::new(k, scenario.degrees.clone())
        .charges(scenario.charges)
        .gradients(scenario.gradients)
        .domain(PhysicalBox::new([0.0, 0.0, 0.0, 1.0, 1.0, 1.0]))
        .max_points_per_leaf(32)
        // The first clause alone: the spacing clause (the default since Helmholtz group D) prunes
        // level 2 here, whose range this check reaches.
        .tune(|t| t.pruning_spacing(false));
    // The time rule at free form costs: W1 at §9.1's N (7,162 points) took level 2 to the form under
    // the defaults (CH5.4b2); on this smaller tree the time rule keeps it on RCR at the default costs.
    let free = defaults.clone().tune(|t| {
        t.diagonal_costs(Some(DiagonalCosts {
            s2f: [0.0, 0.0],
            f2r: [0.0, 0.0],
            pair: [0.0, 0.0],
            rotation: [1.0, 1.0],
            plane_wave: [1e12, 1e12],
        }))
    });
    let off = builder(scenario)
        .tune(|t| t.pruning(Pruning::Off))
        .diagonal(HelmholtzDiagonal::Rule);
    let radii = off
        .clone()
        .tune(|t| t.diagonal_damping(DampingFactor::RADII));
    let mut levels_on_the_form = 0;
    for (setting, settings, s6) in [
        ("the defaults", &defaults, true),
        ("the defaults, free form costs", &free, true),
        ("Rotation, pruning off, the rule", &off, true),
        (
            "Rotation, pruning off, the rule, the radii's factor",
            &radii,
            false,
        ),
    ] {
        let what = format!("{}, {setting}", scenario.name);
        let (fmm, output) = run(settings, &inputs, kind, comm);
        let form: Vec<usize> = (0..fmm.nlevels())
            .map(|l| {
                fmm.report()
                    .operator()
                    .diagonal_classes(l)
                    .map_or(0, |c| c.len())
            })
            .collect();
        let pruned = fmm.report().pruned_levels();
        let level_2 = fmm
            .report()
            .operator()
            .diagonal_classes(2)
            .unwrap_or_default();
        assert!(
            fmm.nlevels() > 2 && pruned <= 2,
            "{what}: level 2 not judged by the rule ({} levels, {pruned} pruned)",
            fmm.nlevels()
        );
        drop(fmm);
        let finite = bits(&output)
            .into_iter()
            .all(|b| f64::from_bits(b).is_finite());
        assert!(everywhere(finite, comm), "{what}: an output is not finite");
        let (phi, grad) = errors(scenario, &inputs, &output, 0, comm);
        if comm.rank() == 0 {
            println!(
                "{what}: levels pruned {pruned}, classes on the form by level {form:?}; φ {phi:.3e}, \
                 ∇φ {grad:.3e}"
            );
        }
        assert!(
            phi <= scenario.bound && grad <= scenario.bound,
            "{what}: errors φ {phi:e}, ∇φ {grad:e} above {:e}",
            scenario.bound
        );
        if s6 {
            assert!(
                form.iter().all(|&c| c == 0),
                "{what}: S6's factor took classes {form:?}"
            );
        } else {
            let farthest = tetraleaf_ref::helmholtz::diagonal::classes().len() - 1;
            assert!(
                level_2.contains(&farthest),
                "{what}: level 2's classes {level_2:?} without the farthest"
            );
            levels_on_the_form += form.iter().filter(|&&c| c > 0).count();
        }
        let (fmm, threaded) = run(&settings.clone().threads(2), &inputs, kind, comm);
        drop(fmm);
        assert_same(&format!("{what} at 2 threads"), &threaded, &output, comm);
        check_one_rank(&what, settings, &inputs, kind, &output, comm);
    }
    levels_on_the_form
}

/// The scenario of [`check_diagonal_range`]: points on the sphere (W1's shape) at kD = 30 + 1000i,
/// ε = 10⁻⁶, whose level 2 (k a 6.5) took 25 classes by the bound's underflow before Helmholtz CH5.5.
fn range_scenario() -> Scenario {
    Scenario {
        name: "sphere, kD = 30 + 1000i, ε = 1e-6, complex charges, gradients",
        layout: Layout::Sphere,
        n: (1500, None),
        k: (30.0, 1000.0),
        degrees: Degrees::Tolerance(1e-6),
        bound: ERROR_FACTOR * 1e-6,
        charges: ChargeKind::Complex,
        gradients: true,
        debug: true,
        empty_rank0: false,
    }
}

/// The scenarios of [`check_diagonal`], at ε = 10⁻⁴: the cube at complex k, whose levels 2 and
/// 3 (k a 8.7 and 4.3) take every class, and the clusters at kD = 20, whose level 4 (k a 1.1)
/// leaves the nearest classes on RCR.
fn diagonal_scenarios() -> Vec<Scenario> {
    vec![
        Scenario {
            name: "cube, kD = 40 + 2i, ε = 1e-4, complex charges, gradients, rank 0 empty",
            layout: Layout::Cube,
            n: (1500, None),
            k: (40.0, 2.0),
            degrees: Degrees::Tolerance(1e-4),
            bound: ERROR_FACTOR * 1e-4,
            charges: ChargeKind::Complex,
            gradients: true,
            debug: true,
            empty_rank0: true,
        },
        Scenario {
            name: "clusters, kD = 20, ε = 1e-4, real charges",
            layout: Layout::Clusters,
            n: (1200, None),
            k: (20.0, 0.0),
            degrees: Degrees::Tolerance(1e-4),
            bound: ERROR_FACTOR * 1e-4,
            charges: ChargeKind::Real,
            gradients: false,
            debug: true,
            empty_rank0: false,
        },
    ]
}

/// The scenario of [`check_diagonal_damping`]: the cube at kD = 40 + 30i, ε = 10⁻⁴, whose level 2
/// (k a 8.7) takes 29 classes under S6's factor and all 34 under the factor of the radii.
fn damping_scenario() -> Scenario {
    Scenario {
        name: "cube, kD = 40 + 30i, ε = 1e-4, complex charges, gradients",
        layout: Layout::Cube,
        n: (1500, None),
        k: (40.0, 30.0),
        degrees: Degrees::Tolerance(1e-4),
        bound: ERROR_FACTOR * 1e-4,
        charges: ChargeKind::Complex,
        gradients: true,
        debug: true,
        empty_rank0: false,
    }
}

/// The RCR tables in a store (Helmholtz CH2.2a; `HelmholtzFmmBuilder::table_store`): under the
/// library's defaults and under Rotation, the FMM with a store, cold and warm (at 2 threads),
/// the FMM without one bit for bit, the warm build taking every part from the store; and at k
/// doubled on the same points and domain under Rotation, the output without a store bit for
/// bit, every RCR part of the levels below the new coarse level 2 taken from the store, and under the
/// tables per node bit for bit, the node's reuse printed (`check_octave_per_node`, Helmholtz CH8.4). On every
/// rank or none (each rank keeps its own store).
///
/// The defaults take the tables per node above one rank per node (Helmholtz CH8.0d), where each
/// rank builds its share of the RCR parts (CH8.0c3) and its report counts that share: a rank's
/// share may be empty (at 8 ranks on a node), so the cold build's parts are counted over the node
/// (Helmholtz CHA.18); Rotation names the tables per rank and counts each rank's.
///
/// The defaults run here with every level pair's translations (the hook `translations_everywhere`):
/// under the defaults alone the sphere builds no RCR part (no translation above its first far
/// level, Helmholtz CH8.3, and its M2L levels take other families), so the store would hold
/// nothing to count.
fn check_table_store(scenario: &Scenario, comm: &SimpleCommunicator) {
    let kind = scenario.charges;
    let node = Node::split(comm);
    let inputs = Inputs::new(scenario, 1, comm);
    let k = Wavenumber::new(scenario.k.0, scenario.k.1).unwrap();
    let defaults = HelmholtzFmmBuilder::new(k, scenario.degrees.clone())
        .charges(scenario.charges)
        .gradients(scenario.gradients)
        .domain(PhysicalBox::new([0.0, 0.0, 0.0, 1.0, 1.0, 1.0]))
        .tune(|t| t.translations_everywhere(true));
    // Rotation with the tables per rank named (`default_builder` names no node tables since group H).
    let rotation = builder(scenario).tune(|t| t.node_tables(NodeTables::PerRank));
    for (setting, plain) in [("the defaults", defaults), ("Rotation", rotation)] {
        let name = &format!("{}, the table store, {setting}", scenario.name);
        let (fmm, expected) = run(&plain, &inputs, kind, comm);
        let parts = fmm.report().table_build().built();
        assert_eq!(fmm.report().table_build().store_bytes, None, "{name}");
        // The tables per node where the defaults resolve them so (CH8.0d), else per rank.
        let tables = fmm.report().node_tables();
        let expected_tables = if setting == "Rotation" || fmm.report().ranks_per_node() == 1 {
            NodeTables::PerRank
        } else {
            NodeTables::PerNode
        };
        drop(fmm);
        let stores = TableStores::unbounded();
        let stored = plain.clone().table_store(stores.clone());
        let (cold, output) = run(&stored, &inputs, kind, comm);
        assert_same(&format!("{name}: cold"), &output, &expected, comm);
        // The parts the cold build made: this rank's, or under the tables per node the node's
        // (summed over its ranks; a rank's share may be empty).
        let built = cold.report().table_build().built();
        let counted = if tables == NodeTables::PerNode {
            let mut sum = 0u64;
            node.communicator()
                .all_reduce_into(&(built as u64), &mut sum, SystemOperation::sum());
            sum
        } else {
            built as u64
        };
        let cold_ok = tables == expected_tables
            && counted > 0
            && cold.report().table_build().built() + cold.report().table_build().reused() == parts
            && cold.report().table_build().store_bytes == Some(stores.of::<f64>().bytes());
        drop(cold);
        let (warm, output) = run(&stored.clone().threads(2), &inputs, kind, comm);
        assert_same(&format!("{name}: warm"), &output, &expected, comm);
        let warm_ok = warm.report().table_build().built() == 0
            && warm.report().table_build().reused() == parts;
        if !(cold_ok && warm_ok) {
            eprintln!(
                "rank {}: {name}: {tables:?} (expected {expected_tables:?}), {parts} parts, {counted} \
                 counted; cold {:?}; warm {:?}",
                comm.rank(),
                (cold_ok, stores.of::<f64>().bytes()),
                warm.report().table_build()
            );
        }
        assert!(everywhere(cold_ok && warm_ok, comm), "{name}: the parts");
        drop(warm);
        if setting != "Rotation" {
            continue;
        }
        // The octave: k doubled, the tree's levels and degrees one level down.
        let double = Wavenumber::new(2.0 * scenario.k.0, 2.0 * scenario.k.1).unwrap();
        let doubled = HelmholtzFmmBuilder::new(double, scenario.degrees.clone())
            .charges(scenario.charges)
            .gradients(scenario.gradients)
            .domain(PhysicalBox::new([0.0, 0.0, 0.0, 1.0, 1.0, 1.0]))
            .max_points_per_leaf(32)
            .tune(|t| t.c_leaf(D11_C_LEAF).near_v(VNear::Off).near_wx(WxNear::Off))
            .diagonal(HelmholtzDiagonal::Off)
            // The degrees of `default_builder` (Helmholtz CH2.3d2): under the default's Yukawa
            // term the degrees vary with κ a₀, so the doubled κ's levels would not match the
            // first κ's octave.
            .tune(|t| t.degree_rule(DegreeRule::CH4_8B))
            .m2l(HelmholtzM2l::Rotation)
            // `builder`'s tables per rank (`default_builder`; Helmholtz CH8.0d's default takes them
            // per node, each rank's store its share).
            .tune(|t| t.node_tables(NodeTables::PerRank));
        let (_, fresh) = run(&doubled, &inputs, kind, comm);
        let (fmm, output) = run(
            &doubled.clone().table_store(stores.clone()),
            &inputs,
            kind,
            comm,
        );
        assert_same(&format!("{name}: k doubled"), &output, &fresh, comm);
        let report = fmm.report().table_build();
        let levels = report.levels.len();
        let ok = levels > 3
            && report.levels[2].built > 0
            && report.levels[3..]
                .iter()
                .all(|l| l.built == 0 && l.reused > 0);
        if !ok || comm.rank() == 0 {
            println!(
                "rank {}: {name}: k doubled, {levels} levels, (built, reused) per level {:?}",
                comm.rank(),
                report
                    .levels
                    .iter()
                    .map(|l| (l.built, l.reused))
                    .collect::<Vec<_>>()
            );
        }
        assert!(
            everywhere(ok, comm),
            "{name}: k doubled reuses every level below level 2"
        );
        // The same octave under the tables per node (Helmholtz CH8.4).
        let per_node = |b: HelmholtzFmmBuilder| b.tune(|t| t.node_tables(NodeTables::PerNode));
        check_octave_per_node(
            &format!("{name}, the RCR tables"),
            (per_node(plain.clone()), per_node(doubled)),
            |fmm| {
                fmm.report()
                    .table_build()
                    .levels
                    .iter()
                    .map(|l| (l.built, l.reused))
                    .collect()
            },
            |fmm| (3..fmm.nlevels()).collect(),
            &inputs,
            kind,
            comm,
        );
    }
}

/// An octave under the tables per node (Helmholtz CH8.4): `builders` at k and at 2k with the same
/// points (the degrees a tolerance, so one level down), each with `NodeTables::PerNode` named, built
/// with one store per rank, at k then at 2k: each output the storeless one's bit for bit, and `taken`
/// (the levels below the new coarse one with the family's tables) not empty. Each rank's store holds
/// its share of the parts (`assign_units`, by the units alone), and at 2k the shares fall to other
/// ranks (CH8.0d's finding): the node's parts built and taken per level of the family that `levels`
/// reports (this rank's share, summed over the node) are printed, the loss CH8.4 measured and left
/// (`tetraleaf-validate/results/helmholtz-ch8-4.md`); on a node of one rank its store holds every part,
/// so every level of `taken` builds nothing and takes something.
fn check_octave_per_node(
    name: &str,
    builders: (HelmholtzFmmBuilder, HelmholtzFmmBuilder),
    levels: impl Fn(&HelmholtzFmm<'_, f64>) -> Vec<(usize, usize)>,
    taken: impl Fn(&HelmholtzFmm<'_, f64>) -> Vec<usize>,
    inputs: &Inputs,
    kind: ChargeKind,
    comm: &SimpleCommunicator,
) {
    let node = Node::split(comm);
    let stores = TableStores::unbounded();
    let (first, second) = builders;
    let (_, plain) = run(&first, inputs, kind, comm);
    let (fmm, output) = run(&first.table_store(stores.clone()), inputs, kind, comm);
    assert_same(&format!("{name}: per node, cold"), &output, &plain, comm);
    let per_node = fmm.report().node_tables() == NodeTables::PerNode;
    drop(fmm);
    let (_, fresh) = run(&second, inputs, kind, comm);
    let (fmm, output) = run(&second.table_store(stores.clone()), inputs, kind, comm);
    assert_same(
        &format!("{name}: per node, k doubled"),
        &output,
        &fresh,
        comm,
    );
    let local: Vec<u64> = levels(&fmm)
        .iter()
        .flat_map(|&(built, reused)| [built as u64, reused as u64])
        .collect();
    let mut sum = vec![0u64; local.len()];
    node.communicator()
        .all_reduce_into(&local[..], &mut sum[..], SystemOperation::sum());
    let taken = taken(&fmm);
    drop(fmm);
    let ok = per_node
        && !taken.is_empty()
        && taken.iter().all(|&l| sum[2 * l] + sum[2 * l + 1] > 0)
        && (node.size() > 1 || taken.iter().all(|&l| sum[2 * l] == 0));
    if !ok || comm.rank() == 0 {
        println!(
            "rank {}: {name}: per node, k doubled, levels {taken:?}, (built, reused) per level over \
             the node {:?}",
            comm.rank(),
            sum.chunks(2).map(|c| (c[0], c[1])).collect::<Vec<_>>()
        );
    }
    assert!(
        everywhere(ok, comm),
        "{name}: per node, k doubled, the levels {taken:?}"
    );
}

/// The diagonal form's tables in the table store (Helmholtz CH2.2b2), under Rotation with the
/// rule and the transfer functions' `build`: cold at one thread and warm at two, each the
/// storeless output bit for bit; cold, every part built or taken from another level of the build
/// (the conversions of one degree), warm every part taken from the store, on every rank; at k
/// doubled with the same points (the degrees a tolerance, so one level down), the storeless output
/// at 2k bit for bit, every diagonal level from 3 taken from the store whole, and at least one
/// such level; the same octave under the tables per node bit for bit, the node's reuse printed
/// (`check_octave_per_node`, Helmholtz CH8.4). The degree rule is named CH2.3d2's (complex k at Re(k) a): the default's complex-k
/// term (Helmholtz CH5.1b) reads Im(k) a₀, which doubling k doubles, so under it the degrees at 2k
/// are not those of k one level down, as Yukawa's term's are not.
fn check_diagonal_store(
    what: &str,
    scenario: &Scenario,
    build: TransferBuild,
    inputs: &Inputs,
    comm: &SimpleCommunicator,
) {
    let kind = scenario.charges;
    let name = &format!("{what}, the table store, {build:?}");
    let at = |k: Wavenumber| {
        HelmholtzFmmBuilder::new(k, scenario.degrees.clone())
            .charges(scenario.charges)
            .gradients(scenario.gradients)
            .domain(PhysicalBox::new([0.0, 0.0, 0.0, 1.0, 1.0, 1.0]))
            .max_points_per_leaf(32)
            .tune(|t| {
                t.c_leaf(D11_C_LEAF)
                    .near_v(VNear::Off)
                    .near_wx(WxNear::Off)
                    .degree_rule(DegreeRule::CH2_3D2)
            })
            .m2l(HelmholtzM2l::Rotation)
            .diagonal(HelmholtzDiagonal::Rule)
            .tune(|t| t.diagonal_build(build))
            // The tables per rank, the default before Helmholtz CH8.0d, whose reports count every
            // part on every rank; the octave per node, each rank's store its share, is
            // `check_octave_per_node` below (Helmholtz CH8.4).
            .tune(|t| t.node_tables(NodeTables::PerRank))
    };
    let plain = at(Wavenumber::new(scenario.k.0, scenario.k.1).unwrap());
    let (fmm, expected) = run(&plain, inputs, kind, comm);
    let parts = fmm.report().diagonal_table_build().built();
    let diagonal_levels = (0..fmm.nlevels())
        .filter(|&l| fmm.report().operator().diagonal_classes(l).is_some())
        .count();
    drop(fmm);
    let stores = TableStores::unbounded();
    let stored = plain.clone().table_store(stores.clone());
    let (cold, output) = run(&stored, inputs, kind, comm);
    assert_same(&format!("{name}: cold"), &output, &expected, comm);
    let report = cold.report().diagonal_table_build().clone();
    drop(cold);
    let cold_ok = diagonal_levels > 0
        && report.built() > 0
        && report.built() + report.reused() == parts
        && report.store_bytes.is_some();
    let (warm, output) = run(&stored.clone().threads(2), inputs, kind, comm);
    assert_same(&format!("{name}: warm"), &output, &expected, comm);
    let warm_report = warm.report().diagonal_table_build().clone();
    drop(warm);
    let warm_ok = warm_report.built() == 0 && warm_report.reused() == parts;
    if !(cold_ok && warm_ok) {
        eprintln!(
            "rank {}: {name}: {parts} parts on {diagonal_levels} levels; cold {report:?}; warm \
             {warm_report:?}",
            comm.rank()
        );
    }
    assert!(everywhere(cold_ok && warm_ok, comm), "{name}: the parts");

    // The octave: k doubled, the tree's levels and degrees one level down.
    let doubled = at(Wavenumber::new(2.0 * scenario.k.0, 2.0 * scenario.k.1).unwrap());
    let (_, fresh) = run(&doubled, inputs, kind, comm);
    let (fmm, output) = run(
        &doubled.clone().table_store(stores.clone()),
        inputs,
        kind,
        comm,
    );
    assert_same(&format!("{name}: k doubled"), &output, &fresh, comm);
    let report = fmm.report().diagonal_table_build();
    let taken: Vec<usize> = (3..fmm.nlevels())
        .filter(|&l| fmm.report().operator().diagonal_classes(l).is_some())
        .collect();
    let ok = !taken.is_empty()
        && taken
            .iter()
            .all(|&l| report.levels[l].built == 0 && report.levels[l].reused > 0);
    if !ok || comm.rank() == 0 {
        println!(
            "rank {}: {name}: k doubled, diagonal levels from 3 {taken:?}, (built, reused) per \
             level {:?}",
            comm.rank(),
            report
                .levels
                .iter()
                .map(|l| (l.built, l.reused))
                .collect::<Vec<_>>()
        );
    }
    assert!(
        everywhere(ok, comm),
        "{name}: k doubled takes every diagonal level from 3 from the store"
    );
    drop(fmm);
    // The same octave under the tables per node (Helmholtz CH8.4).
    let per_node = |b: HelmholtzFmmBuilder| b.tune(|t| t.node_tables(NodeTables::PerNode));
    check_octave_per_node(
        name,
        (per_node(plain), per_node(doubled)),
        |fmm| {
            let report = fmm.report().diagonal_table_build();
            report.levels.iter().map(|l| (l.built, l.reused)).collect()
        },
        |fmm| {
            (3..fmm.nlevels())
                .filter(|&l| fmm.report().operator().diagonal_classes(l).is_some())
                .collect()
        },
        inputs,
        kind,
        comm,
    );
}

/// The M2L families' tables in the table store (Helmholtz CH2.2b3a), under Batched (Auto's matrices;
/// Dense and Classes share its build, `dense::level_parts`, and the operator test
/// `the_operator_builds_its_m2l_tables_in_a_store` holds them) and PlaneWave: cold at one thread and
/// warm at two, each the storeless output bit for bit; cold, every family part built, warm every part
/// taken from the store, on every rank; and at k doubled with the same points (the degrees a tolerance, so one level down),
/// the storeless output at 2k bit for bit, every level from 3 whose level below at k had the
/// family's tables taking them from the store, and at least one such level. On every rank or
/// none (each rank keeps its own store).
fn check_m2l_store(scenario: &Scenario, comm: &SimpleCommunicator) {
    let kind = scenario.charges;
    let inputs = Inputs::new(scenario, 1, comm);
    // Per level the families' (built, reused).
    let families = |fmm: &HelmholtzFmm<'_, f64>| {
        let (m, w) = (
            fmm.report().matrix_table_build(),
            fmm.report().plane_wave_table_build(),
        );
        m.levels
            .iter()
            .zip(&w.levels)
            .map(|(a, b)| (a.built + b.built, a.reused + b.reused))
            .collect::<Vec<_>>()
    };
    for m2l in [HelmholtzM2l::Batched, HelmholtzM2l::PlaneWave] {
        let name = &format!("{}, the table store, {m2l:?}", scenario.name);
        let at = |k: (f64, f64)| {
            let mut scenario = scenario.clone();
            scenario.k = k;
            // The tables per rank named: each rank's store holds its own parts
            // (`default_builder` names no node tables since group H).
            default_builder(&scenario)
                .m2l(m2l)
                .tune(|t| t.node_tables(NodeTables::PerRank))
        };
        let plain = at(scenario.k);
        let (fmm, expected) = run(&plain, &inputs, kind, comm);
        let report = families(&fmm);
        drop(fmm);
        let parts: usize = report.iter().map(|l| l.0).sum();
        let stores = TableStores::unbounded();
        let stored = plain.clone().table_store(stores.clone());
        let (cold, output) = run(&stored, &inputs, kind, comm);
        assert_same(&format!("{name}: cold"), &output, &expected, comm);
        let cold_report = families(&cold);
        drop(cold);
        let (warm, output) = run(&stored.clone().threads(2), &inputs, kind, comm);
        assert_same(&format!("{name}: warm"), &output, &expected, comm);
        let warm_report = families(&warm);
        drop(warm);
        let ok = parts > 0
            && report.iter().all(|l| l.1 == 0)
            && cold_report == report
            && warm_report.iter().zip(&report).all(|(w, r)| *w == (0, r.0));
        if !ok {
            eprintln!(
                "rank {}: {name}: plain {report:?}; cold {cold_report:?}; warm {warm_report:?}",
                comm.rank()
            );
        }
        assert!(everywhere(ok, comm), "{name}: the parts");
        // The octave: k doubled, the tree's levels and degrees one level down.
        let doubled = at((2.0 * scenario.k.0, 2.0 * scenario.k.1));
        let (_, fresh) = run(&doubled, &inputs, kind, comm);
        let (fmm, output) = run(
            &doubled.clone().table_store(stores.clone()),
            &inputs,
            kind,
            comm,
        );
        assert_same(&format!("{name}: k doubled"), &output, &fresh, comm);
        let octave = families(&fmm);
        drop(fmm);
        let shared: Vec<usize> = (3..octave.len())
            .filter(|&l| octave[l] != (0, 0) && report.get(l - 1).is_some_and(|r| *r != (0, 0)))
            .collect();
        let ok = !shared.is_empty() && shared.iter().all(|&l| octave[l] == (0, 1));
        if !ok || comm.rank() == 0 {
            println!(
                "rank {}: {name}: k doubled, levels from 3 shared {shared:?}, (built, reused) per \
                 level {octave:?}",
                comm.rank()
            );
        }
        assert!(
            everywhere(ok, comm),
            "{name}: k doubled takes every shared level from 3 from the store"
        );
    }
}

/// The scenario of [`check_form_leaves`] (Helmholtz CH4.3e): Gaussian clusters at kD = 40,
/// whose leaves under [`DEFAULT_C_LEAF`] (4: at most 4 λ = 0.63 wide, the leaf rule's level 1;
/// the clusters' leaves are split further by points) lie on levels 2–5, levels 2 and 3 at k a 8.7
/// and 4.3, in the diagonal form's range at ε = 10⁻⁴.
fn form_leaves_scenario() -> Scenario {
    Scenario {
        name: "clusters, kD = 40, ε = 1e-4, complex charges, gradients",
        layout: Layout::Clusters,
        n: (2000, None),
        k: (40.0, 0.0),
        degrees: Degrees::Tolerance(1e-4),
        bound: ERROR_FACTOR * 1e-4,
        charges: ChargeKind::Complex,
        gradients: true,
        debug: true,
        empty_rank0: false,
    }
}

/// Leaves on the diagonal form's levels (Helmholtz CH4.3e; proposal §3.7): under
/// [`DEFAULT_C_LEAF`] with leaves of up to 64 points and the W and X rules off (so their pairs
/// stay far), the time rule at [`FREE_DIAGONAL`] (the form wherever the bound passes a class)
/// puts the form on a level that holds occupied leaves, into which M2P and out of which P2L
/// compute (their point interactions, `HelmholtzReport::far_interactions`, summed over the ranks;
/// the caller asserts both). The errors against the direct sum within the scenario's bound and
/// within [`DIAGONAL_RATIO`] of the same tree with the form off; 2 threads and on P ranks the
/// one-rank FMM bit for bit. The machine's costs printed. Returns the occupied leaves on the
/// form's levels and the M2P and P2L point interactions touching them, summed over the ranks.
fn check_form_leaves(scenario: &Scenario, comm: &SimpleCommunicator) -> [usize; 3] {
    let name = scenario.name;
    let kind = scenario.charges;
    let inputs = Inputs::new(scenario, 1, comm);
    let base = default_builder(scenario)
        .max_points_per_leaf(64)
        .tune(|t| t.c_leaf(DEFAULT_C_LEAF));
    let (fmm, plain) = run(&base, &inputs, kind, comm);
    let plain_errors = errors(scenario, &inputs, &plain, 0, comm);
    drop(fmm);
    let mut found = [0usize; 3];
    for (costs_name, costs) in [
        ("free form costs", Some(FREE_DIAGONAL)),
        ("its machine's costs", None),
    ] {
        let what = format!("{name}, c_leaf {DEFAULT_C_LEAF}, the time rule at {costs_name}");
        let form = base
            .clone()
            .diagonal(HelmholtzDiagonal::Auto)
            .tune(|t| t.diagonal_costs(costs));
        let (fmm, want) = run(&form, &inputs, kind, comm);
        let nlevels = fmm.nlevels();
        let op = fmm.report().operator();
        let classes: Vec<usize> = (0..nlevels)
            .map(|l| op.diagonal_classes(l).map_or(0, |c| c.len()))
            .collect();
        let by_level = fmm.report().leaves_by_level();
        // Per level: occupied leaves, the M2P point interactions into its leaves (Σ_W n_t), and
        // the P2L point interactions out of its leaves (Σ_X n_s of the next finer level, whose X
        // entries are leaves of this level), so that leaves without points count no work.
        let far = fmm.report().far_interactions();
        let mut local = vec![0u64; 3 * nlevels];
        for l in 0..nlevels {
            local[3 * l] = by_level[l][1] as u64;
            local[3 * l + 1] = far[l][1];
            if l + 1 < nlevels {
                local[3 * l + 2] = far[l + 1][0];
            }
        }
        let mut summed = vec![0u64; 3 * nlevels];
        comm.all_reduce_into(&local[..], &mut summed[..], SystemOperation::sum());
        let form_levels: Vec<(usize, usize, [u64; 3])> = (0..nlevels)
            .filter(|&l| classes[l] > 0)
            .map(|l| {
                (
                    l,
                    classes[l],
                    [summed[3 * l], summed[3 * l + 1], summed[3 * l + 2]],
                )
            })
            .collect();
        drop(fmm);
        let errors = errors(scenario, &inputs, &want, 0, comm);
        if comm.rank() == 0 {
            println!(
                "{what}: (level, classes, [occupied leaves, M2P into them, P2L out of them]) \
                 {form_levels:?}; φ {:.3e} against {:.3e} ({:.3}×), ∇φ {:.3e} against {:.3e}",
                errors.0,
                plain_errors.0,
                errors.0 / plain_errors.0,
                errors.1,
                plain_errors.1,
            );
        }
        assert!(
            errors.0 < scenario.bound && errors.1 < scenario.bound,
            "{what}: errors {errors:?}, bound {:.1e}",
            scenario.bound
        );
        assert!(
            errors.0 <= DIAGONAL_RATIO * plain_errors.0
                && errors.1 <= DIAGONAL_RATIO * plain_errors.1,
            "{what}: errors {errors:?} against {plain_errors:?} without the diagonal form"
        );
        if costs.is_some() {
            for (_, _, counts) in &form_levels {
                if counts[0] > 0 {
                    found[0] += counts[0] as usize;
                    found[1] += counts[1] as usize;
                    found[2] += counts[2] as usize;
                }
            }
        }
        let (_, threaded) = run(&form.clone().threads(2), &inputs, kind, comm);
        assert_same(&format!("{what}: 2 threads"), &threaded, &want, comm);
        check_one_rank(&what, &form, &inputs, kind, &want, comm);
    }
    found
}

#[test]
fn helmholtz_m2l() {
    let (universe, provided) = mpi::initialize_with_threading(Threading::Funneled)
        .expect("MPI initialises once per test executable");
    assert!(
        provided >= Threading::Funneled,
        "MPI provides {provided:?}, below Funneled"
    );
    let comm = universe.world();
    let start = Instant::now();
    let unoptimized = cfg!(tetraleaf_unoptimized);
    // The Dense, Classes and Batched M2L: complex k with complex charges, real k with real
    // charges (real multipoles, one plane).
    let mut chunked = false;
    let mut by_term = false;
    for i in [0, 2] {
        let scenario = &scenarios()[i];
        let dense = check_tables(scenario, HelmholtzM2l::Dense, None, &comm);
        check_tables(scenario, HelmholtzM2l::Classes, None, &comm);
        check_tables(scenario, HelmholtzM2l::Batched, Some(&dense), &comm);
        check_auto(scenario, &comm);
        by_term |= check_batched_term(scenario, &comm);
        check_auto_plane_wave(scenario, &comm);
        // The bounded buffer at opt-level 0 (`tetraleaf_unoptimized`) on the clusters alone
        // (scenario 2), whose finest level with waves chunks at the floor.
        chunked |= check_plane_wave(scenario, !unoptimized || i == 2, &comm);
    }
    // The term sent a level to Rotation (the clusters' finest level, about one column per
    // read, below m* of every class).
    assert!(by_term, "the term chose Rotation on no level");
    // The exponential M2L below 10⁻⁶ at the resolving degree (CH6.1g), the clusters' deep
    // levels included.
    for scenario in resolving_scenarios() {
        let deep = check_resolving_degree(&scenario, &comm);
        if matches!(scenario.layout, Layout::Clusters) {
            assert!(
                deep <= 0.08,
                "{}: a deep level, |κ_l| {deep}",
                scenario.name
            );
        }
    }
    // The waves only on the levels with V pairs (CH8.5): some level left out at 10⁻⁸.
    let left_out: usize = resolving_scenarios()
        .iter()
        .filter(|scenario| matches!(scenario.degrees, Degrees::Tolerance(e) if e < 1e-7))
        .map(|scenario| check_wave_tables(scenario, &comm))
        .sum();
    assert!(left_out > 0, "no level with waves lost every V pair");
    // The exponential M2L's bounded buffer chunked a level call (CH6.2a): on one rank the
    // clusters' finest level with waves has more sources than the floor holds; on several
    // ranks the one-rank reference of the floor chunks it.
    assert!(
        comm.size() > 1 || chunked,
        "the floor bound chunks a level call"
    );
    // The Rotation M2L by pairs (CH4.0i): complex k and charges with rank 0 empty, real k
    // and charges with separate targets.
    check_rcr_split(&scenarios()[0], &comm);
    check_rcr_split(&scenarios()[2], &comm);
    // The diagonal M2L (CH4.2b1): some level mixes the diagonal form and RCR.
    let mixed: usize = diagonal_scenarios()
        .iter()
        .map(|scenario| check_diagonal(scenario, &comm))
        .sum();
    assert!(mixed > 0, "no level mixed the diagonal form and RCR");
    // The bound's damping factor (CH5.1c2): the factor of the radii takes more classes.
    let more = check_diagonal_damping(&damping_scenario(), &comm);
    assert!(
        more > 0,
        "the factor of the radii took more classes on no level"
    );
    // Complex k's f64 range on the form's levels (CH5.5): no NaN at kD = 30 + 1000i.
    let on_the_form = check_diagonal_range(&range_scenario(), &comm);
    assert!(
        on_the_form > 0,
        "the factor of the radii took no level at kD = 30 + 1000i"
    );
    // The time rule at matched accuracy (CH4.3b2a): the form on a raised level.
    let classes = check_time_rule_raised(&time_rule_scenario(), &comm);
    assert!(classes > 0, "no raised level took the form");
    // The M2L overrides (CH4.4b), a measurement setting, on the same scenario.
    check_m2l_override(&time_rule_scenario(), &comm);
    // The form choice on the build (CH4.7b2a), on the same scenario.
    let moved = check_form_choice(&time_rule_scenario(), &comm);
    assert!(moved > 0, "the form choice moved no level");
    // An M2L left out (CH2.3f1), a measurement setting: real k and Yukawa.
    for scenario in m2l_off_scenarios() {
        check_m2l_off(&scenario, &comm);
    }
    // Leaves on the form's levels under the default c_leaf (CH4.3e): occupied, and touched by
    // M2P and by P2L (level 3 on the M6: 84 leaves, 7,660 point interactions each way).
    let [occupied, m2p, p2l] = check_form_leaves(&form_leaves_scenario(), &comm);
    assert!(
        occupied > 0 && m2p > 0 && p2l > 0,
        "no occupied leaf on a level of the form with M2P and P2L work: {occupied} leaves, \
         {m2p} M2P and {p2l} P2L point interactions"
    );
    // The RCR tables in a store (CH2.2a): real k and Yukawa, cold, warm and at k doubled.
    check_table_store(&sphere_scenario(), &comm);
    check_table_store(&yukawa_scenarios()[1], &comm);
    // The M2L families in a store (CH2.2b3a): Batched and PlaneWave; cold, warm, k doubled.
    check_m2l_store(&sphere_scenario(), &comm);
    if comm.rank() == 0 {
        println!(
            "helmholtz_m2l on {} ranks: {:.1?}",
            comm.size(),
            start.elapsed()
        );
    }
}
