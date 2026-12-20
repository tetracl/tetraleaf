//! The Helmholtz FMM (Helmholtz CH3.1b; docs/helmholtz/tasks/CH3.1b.md) on any number of
//! ranks, its core: its own executable, whose one test initialises MPI at `Threading::Funneled`.
//! The M2L families, the near rules and Yukawa have executables of their own
//! (`helmholtz_m2l.rs`, `helmholtz_near.rs`, `helmholtz_yukawa.rs`), and all four share
//! `helmholtz_common/` (Helmholtz CHA.8a, which split this file).
//!
//! Every scenario generates its points and charges by index from a seed (the same on every
//! rank), and each rank passes every P-th of them (`share`). Per scenario:
//!
//! - against the direct sum (`tetraleaf_ref::helmholtz::p2p::direct_sum` in f64, 1/(4π)
//!   included, over every rank's sources): the relative L2 error of φ and ∇φ over every
//!   rank's targets within `ERROR_FACTOR` times ε for the default degree rule, or within
//!   `P8_BOUND` for degree 8 on every level;
//! - the output pass bit for bit the reference pass of `Densities::write_leaf_output`;
//! - 4 threads bit for bit one (2 and 4 in optimised builds, not at opt-level 0);
//! - the operator pair by pair (`PerPair`) bit for bit its level calls;
//! - on several ranks, the one-rank FMM over the union of every rank's points and charges
//!   in rank order (`SimpleCommunicator::self_comm()`, on every rank) bit for bit.
//!
//! Every scenario runs the default P2P kernel (`P2pChoice::Auto`, the vectorised kernel of
//! `tetraleaf-simd` on the default ISA), and with it the batched P2M and L2P (Helmholtz CH4.9a2b
//! and CH4.9b2). On two scenarios the P2P kernels (Helmholtz CH3.4c): `Reference` and every ISA
//! this machine offers, `Isa::Scalar` with the reference's P2M and L2P (`reference_leaves`) bit for
//! bit `Reference`, `Auto`
//! bit for bit `Isa(Isa::detect())`, and every ISA within `KERNEL_TOLERANCE` of `Reference`
//! (relative L2 over every rank's targets) and within the scenario's bound of the direct sum.
//! On every scenario, a cube of complex k with real charges and Yukawa's three scenarios (Helmholtz
//! CH2.1c's P2M, CH2.1e's L2P; those in `helmholtz_yukawa.rs`) the batched P2M and L2P (`check_leaf_kernel`): against the reference's on the same ISA within
//! `LEAF_TOLERANCE`, the errors against the direct sum within `LEAF_RATIO` (1.01) of the
//! reference's, and on P ranks the one-rank FMM bit for bit under both.
//!
//! Then vectors (vector v of an FMM of two bit for bit the one-vector FMM, of complex and
//! of real charges), real charges against complex ones with Im q = 0, and the errors (an
//! ISA this machine lacks among them), each on every rank or on none. One scenario leaves
//! rank 0 without points.
//!
//! The empty-box rule (Helmholtz CH4.0d1, `check_empty_boxes`), the leaf size and c_leaf
//! (Helmholtz CH4.0d3, `check_leaf_sizes`), the library's defaults (Helmholtz CH4.0d3,
//! `check_defaults`, with the build's timings; `check`'s guarantees under them on complex k,
//! `check_shipped`, group H) and complex k's pruning and regimes (Helmholtz
//! CH5.1a: `check_pruning` of `helmholtz_common/checks.rs` at θ_D = 1, and
//! `check_complex_pruning_default`), the multipole exchange's routing by node (Helmholtz CHA.7b,
//! `check_routing`) and the work counts per level and kind (Helmholtz CHA.7d1, `check_level_counts`,
//! with the cost model's constants per level since CHA.7d2) and the work-weighted cut (Helmholtz
//! CHA.7e2, `check_work_cut`) and what a rank holds per level (Helmholtz CH8.1a,
//! `check_level_memory`) and the assigned `Global` locals (Helmholtz CH8.6b, `check_global_locals`)
//! and the multipole exchange's buffers (Helmholtz CH8.8, `check_multipole_buffers`): each
//! function's docs say what it checks.
//!
//! Every comparison is agreed by an all-reduce, so a failure fails every rank. Run by hand
//! at several ranks under a timeout, e.g. on macOS
//! `cargo test -p tetraleaf-exec --test helmholtz_fmm --no-run`, then
//! `timeout 600 mpirun -n 4 --mca btl_tcp_if_include lo0 --mca oob_tcp_if_include lo0
//! <binary> --test-threads=1 --nocapture` (CI: `.github/scripts/run-mpi-tests.sh`); the same
//! for `helmholtz_m2l`, `helmholtz_near` and `helmholtz_yukawa`.

use std::time::{Duration, Instant};

use mpi::Threading;
use mpi::collective::SystemOperation;
use mpi::topology::SimpleCommunicator;
use mpi::traits::{Communicator, CommunicatorCollectives, Group};
use tetraleaf_exec::cost::M2lUnit;
use tetraleaf_exec::fmm::{FmmError, MultipoleRouting, OperatorKind, SettingsError};
use tetraleaf_exec::helmholtz::rules::{
    DEFAULT_C_LEAF, DEFAULT_PRUNING_THRESHOLD, F32_MIN_TOLERANCE, HELMHOLTZ_COSTS_AVX2,
    HELMHOLTZ_COSTS_NEON, HELMHOLTZ_COSTS_X86, TOP_MAX_BOXES, TOP_NODE_BYTES, V_COSTS_X86,
    WX_COSTS_X86, capped_threads, default_max_points_per_leaf, helmholtz_costs,
    pruned_levels_by_spacing, table_build_costs, work_capped_threads,
};
use tetraleaf_exec::helmholtz::{
    ChargeKind, Charges, DegreeRule, Degrees, DensityError, DiagonalCosts, DiagonalTolerance,
    HelmholtzDiagonal, HelmholtzFmm, HelmholtzFmmBuilder, HelmholtzFmmError, HelmholtzM2l,
    LevelM2l, MultipoleBuffers, NodeTables, OperatorError, Output, PointsPerThread, Pruning,
    RangeLimit, Regime, TopBytes, TopCap, VNear, VRaisedPrice, Wavenumber, WavenumberKind, Width,
    WorkPerThread, WxNear,
};
use tetraleaf_exec::operator::{Isa, P2pChoice};
use tetraleaf_octree::PhysicalBox;
use tetraleaf_plan::evaluator::EvaluatorError;
use tetraleaf_plan::exchange::ExchangeError;
use tetraleaf_ref::helmholtz::diagonal::azimuth_count;

#[path = "helmholtz_common/cost_model.rs"]
mod cost_model;
#[allow(
    dead_code,
    reason = "shared by the four Helmholtz FMM executables, each using a part"
)]
mod helmholtz_common;
use helmholtz_common::checks::*;
use helmholtz_common::dipoles::{
    check_dipole_defaults, check_dipole_errors, check_dipole_kernels, check_dipole_leaves,
    check_dipole_raise, check_dipoles,
};
use helmholtz_common::*;

/// Real charges against complex ones with Im q = 0.
fn check_real_charges(scenario: &Scenario, comm: &SimpleCommunicator) {
    let real = Scenario {
        charges: ChargeKind::Real,
        ..scenario.clone()
    };
    let inputs = Inputs::new(&real, 1, comm);
    let (_, as_real) = run(&builder(&real), &inputs, ChargeKind::Real, comm);
    let complex = builder(&Scenario {
        charges: ChargeKind::Complex,
        ..scenario.clone()
    });
    let (_, as_complex) = run(&complex, &inputs, ChargeKind::Complex, comm);
    let diff = |a: &[f64], b: &[f64]| -> [f64; 2] {
        let d = a.iter().zip(b).map(|(x, y)| (x - y) * (x - y)).sum();
        [d, b.iter().map(|y| y * y).sum()]
    };
    let [d, n] = diff(&as_real.potential, &as_complex.potential).map(|s| global_sum(s, comm));
    let relative = (d / n).sqrt();
    if comm.rank() == 0 {
        println!(
            "{}: real charges against complex ones with Im q = 0: relative L2 {relative:.1e}",
            scenario.name
        );
    }
    assert!(
        relative < 1e-13,
        "{}: real charges differ from complex ones with Im q = 0 by {relative:.1e}",
        scenario.name
    );
}

/// The errors, each on every rank alike (or, for one rank's input, on that rank and
/// `OtherRank` elsewhere).
fn check_errors(comm: &SimpleCommunicator) {
    let scenario = &scenarios()[1];
    let inputs = Inputs::new(scenario, 1, comm);
    let ok = builder(scenario);
    let rank = comm.rank();

    let k = Wavenumber::new(1.0, 0.0).unwrap();
    let error = HelmholtzFmmBuilder::new(k, Degrees::Tolerance(2.0))
        .build::<f64, _>(&inputs.sources, &inputs.targets, comm)
        .err();
    assert!(
        matches!(error, Some(HelmholtzFmmError::Degree(_))),
        "rank {rank}: a tolerance of 2: {error:?}"
    );

    let error = builder(scenario)
        .tune(|t| t.c_leaf(0.0))
        .build::<f64, _>(&inputs.sources, &inputs.targets, comm)
        .err();
    assert!(
        matches!(error, Some(HelmholtzFmmError::LeafWidth(_))),
        "rank {rank}: c_leaf = 0: {error:?}"
    );

    // A pruning threshold that is not finite and positive (CH2.3a).
    for theta in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        let error = builder(scenario)
            .tune(|t| t.pruning(Pruning::Threshold(theta)))
            .build::<f64, _>(&inputs.sources, &inputs.targets, comm)
            .err();
        assert!(
            matches!(error, Some(HelmholtzFmmError::Pruning(_))),
            "rank {rank}: θ_D = {theta}: {error:?}"
        );
    }

    // Degrees past the f64 range of the RCR tables (CH2.3b), refused on every rank before any
    // table is built: level 2's M2L at degree 120 (2q = 240, beyond the start column) at
    // κD = 0.08, and level 2's translations at degree 60 at κD = 10⁻⁸ (s_P ≈ 2 · 10⁻⁹, so q ≤ 35),
    // on a tree to level 3 at least (leaves of 8 points); then each level 2 at the largest degree
    // in range builds, the levels below it low.
    let deep = |kappa: f64, degrees: Vec<usize>| {
        HelmholtzFmmBuilder::new(
            Wavenumber::new(0.0, kappa).unwrap(),
            Degrees::PerLevel(degrees),
        )
        .max_points_per_leaf(8)
        .build::<f64, _>(&inputs.sources, &inputs.targets, comm)
    };
    for (kappa, degree, limit) in [
        (0.08, 120, RangeLimit::M2l),
        (1e-8, 60, RangeLimit::Translations),
    ] {
        let mut degrees = vec![degree; 17];
        degrees[..2].fill(0);
        let error = match deep(kappa, degrees.clone()) {
            Err(HelmholtzFmmError::Operator(OperatorError::Range(error))) => error,
            other => panic!(
                "rank {rank}: κD = {kappa}, degree {degree}: {:?}",
                other.err()
            ),
        };
        assert_eq!(
            (error.level, error.limit, error.degree),
            (2, limit, degree),
            "rank {rank}: {error}"
        );
        let max = error.max_degree.expect("a degree in range");
        degrees[2] = max;
        degrees[3..].fill(6);
        let fmm = deep(kappa, degrees)
            .unwrap_or_else(|e| panic!("rank {rank}: κD = {kappa} at degree {max}: {e}"));
        assert_eq!(fmm.degrees()[2], max);
        assert!(fmm.degrees().len() > 3, "rank {rank}: a tree to level 3");
    }
    // f32 (Helmholtz CH7.7): the M2L tables in f32 stop at q = 17 on level 2 at κD = 0.08 (CH2.3b's
    // probe; f64's limit above 80), refused before any table with the f32 width; 17 builds, and
    // f64 builds 18.
    let deep_in = |degree: usize, f32: bool| {
        let mut degrees = vec![6; 17];
        degrees[..2].fill(0);
        degrees[2] = degree;
        let builder = HelmholtzFmmBuilder::new(
            Wavenumber::new(0.0, 0.08).unwrap(),
            Degrees::PerLevel(degrees),
        )
        .max_points_per_leaf(8);
        if f32 {
            builder
                .build::<f32, _>(&inputs.sources, &inputs.targets, comm)
                .map(|fmm| fmm.degrees()[2])
        } else {
            builder
                .build::<f64, _>(&inputs.sources, &inputs.targets, comm)
                .map(|fmm| fmm.degrees()[2])
        }
    };
    match deep_in(18, true) {
        Err(HelmholtzFmmError::Operator(OperatorError::Range(error))) => {
            assert_eq!(
                (
                    error.level,
                    error.limit,
                    error.degree,
                    error.max_degree,
                    error.width
                ),
                (2, RangeLimit::M2l, 18, Some(17), Width::F32),
                "rank {rank}: {error}"
            );
        }
        other => panic!("rank {rank}: f32 at degree 18: {:?}", other.err()),
    }
    assert_eq!(deep_in(17, true).ok(), Some(17), "rank {rank}: f32 at 17");
    assert_eq!(deep_in(18, false).ok(), Some(18), "rank {rank}: f64 at 18");
    // f32's tolerance floor (Helmholtz CH7.7): below `F32_MIN_TOLERANCE` refused in step 1, on
    // every rank; at it, and f64 below it, the build goes on.
    let at = |epsilon: f64, f32: bool| {
        let builder = builder(&Scenario {
            degrees: Degrees::Tolerance(epsilon),
            ..scenario.clone()
        });
        if f32 {
            builder
                .build::<f32, _>(&inputs.sources, &inputs.targets, comm)
                .err()
        } else {
            builder
                .build::<f64, _>(&inputs.sources, &inputs.targets, comm)
                .err()
        }
    };
    let below = F32_MIN_TOLERANCE / 10.0;
    assert!(
        matches!(at(below, true), Some(HelmholtzFmmError::F32Tolerance(e)) if e == below),
        "rank {rank}: f32 at {below:e}"
    );
    assert!(
        at(F32_MIN_TOLERANCE, true).is_none(),
        "rank {rank}: f32 at the floor"
    );
    assert!(
        at(below, false).is_none(),
        "rank {rank}: f64 below the floor"
    );

    // A V crossover below 0 or not a number (CH4.0d2).
    for n in [-1.0, f64::NAN] {
        let error = builder(scenario)
            .tune(|t| t.near_v(VNear::Crossover(n)))
            .build::<f64, _>(&inputs.sources, &inputs.targets, comm)
            .err();
        assert!(
            matches!(error, Some(HelmholtzFmmError::VCrossover(_))),
            "rank {rank}: a V crossover of {n}: {error:?}"
        );
    }

    // W and X crossovers below 0 or not a number (CH4.0d3).
    for (w, x) in [(-1.0, 1.0), (1.0, f64::NAN)] {
        let error = builder(scenario)
            .tune(|t| t.near_wx(WxNear::Crossovers { w, x }))
            .build::<f64, _>(&inputs.sources, &inputs.targets, comm)
            .err();
        assert!(
            matches!(error, Some(HelmholtzFmmError::WxCrossover(..))),
            "rank {rank}: W and X crossovers of {w} and {x}: {error:?}"
        );
    }

    // An ISA this machine lacks, on every rank: its own error everywhere.
    if let Some(isa) = Isa::all().find(|isa| !isa.is_available()) {
        let error = builder(scenario)
            .p2p_kernel(P2pChoice::Isa(isa))
            .build::<f64, _>(&inputs.sources, &inputs.targets, comm)
            .err();
        assert!(
            matches!(
                error,
                Some(HelmholtzFmmError::Build(FmmError::InvalidSettings(
                    SettingsError::P2pIsaUnavailable { isa: refused }
                ))) if refused == isa
            ),
            "rank {rank}: the unavailable ISA {isa}: {error:?}"
        );
    }

    // A point that is not finite on rank 0 only: its error there, `OtherRank` elsewhere.
    let mut bad = inputs.sources.clone();
    if rank == 0 {
        bad[0][1] = f64::NAN;
    }
    let error = ok.build::<f64, _>(&bad, &inputs.targets, comm).err();
    if rank == 0 {
        assert!(
            matches!(
                error,
                Some(HelmholtzFmmError::Build(
                    tetraleaf_exec::fmm::FmmError::NonFinitePoint { .. }
                ))
            ),
            "rank 0: a point that is not finite: {error:?}"
        );
    } else {
        assert!(
            matches!(error, Some(HelmholtzFmmError::OtherRank)),
            "rank {rank}: another rank's point that is not finite: {error:?}"
        );
    }

    let error = ok.build::<f64, _>(&[], &[], comm).err();
    assert!(
        matches!(
            error,
            Some(HelmholtzFmmError::Build(
                tetraleaf_exec::fmm::FmmError::NoPoints
            ))
        ),
        "rank {rank}: no points: {error:?}"
    );

    let mut fmm = ok
        .build::<f64, _>(&inputs.sources, &inputs.targets, comm)
        .unwrap();
    let error = fmm.evaluate(&[]).err();
    assert!(
        matches!(
            error,
            Some(HelmholtzFmmError::Charges(DensityError::VectorCount { .. }))
        ),
        "rank {rank}: no charge vector: {error:?}"
    );
    let (re, _) = &inputs.charges[0];
    let error = fmm.evaluate(&[Charges::Real(re)]).err();
    assert!(
        matches!(
            error,
            Some(HelmholtzFmmError::Charges(DensityError::ChargeKind { .. }))
        ),
        "rank {rank}: real charges to a complex FMM: {error:?}"
    );
    if comm.size() > 1 {
        // Rank 0 alone passes a short vector.
        let (re, im) = &inputs.charges[0];
        let n = if rank == 0 { re.len() - 1 } else { re.len() };
        let error = fmm
            .evaluate(&[Charges::Complex {
                re: &re[..n],
                im: &im[..n],
            }])
            .err();
        if rank == 0 {
            assert!(
                matches!(
                    error,
                    Some(HelmholtzFmmError::Charges(DensityError::Length { .. }))
                ),
                "rank 0: a short vector: {error:?}"
            );
        } else {
            assert!(
                matches!(error, Some(HelmholtzFmmError::OtherRank)),
                "rank {rank}: another rank's short vector: {error:?}"
            );
        }
    }
    // The FMM still evaluates after refused inputs.
    fmm.evaluate(&inputs.charges(ChargeKind::Complex))
        .expect("an evaluation after the errors");
    if rank == 0 {
        println!("errors passed");
    }
}

/// Asserts on every rank that `got` equals `want` as values (−0 and +0 equal) on every
/// rank: the empty-box rule leaves out exact zeros only.
fn assert_same_values(
    what: &str,
    got: &Output<f64>,
    want: &Output<f64>,
    comm: &SimpleCommunicator,
) {
    let values = |output: &Output<f64>| {
        let mut values = output.potential.clone();
        if let Some(gradient) = &output.gradient {
            values.extend(gradient.as_flattened());
        }
        values
    };
    let same = values(got) == values(want);
    if !same {
        eprintln!("rank {}: {what}: the values differ", comm.rank());
    }
    assert!(
        everywhere(same, comm),
        "{what}: not the same values on every rank"
    );
}

/// The empty-box rule (Helmholtz CH4.0d1; `HelmholtzTuning::empty_boxes`, on by
/// default): under Rotation, Batched, PlaneWave and Auto with the term off (whose levels'
/// M2L do not depend on the rule) the output equals the rule off's as values (−0 and +0
/// equal), at 2 threads the one-thread output bit for bit and on P ranks the one-rank FMM's;
/// under the default the same where every level runs the M2L it runs with the rule off.
/// Returns what the rule left out over every rank, `[boxes without targets, entries
/// without sources]`.
fn check_empty_boxes(scenario: &Scenario, comm: &SimpleCommunicator) -> [usize; 2] {
    let inputs = Inputs::new(scenario, 1, comm);
    let kind = scenario.charges;
    let mut left_out = [0usize; 2];
    let settings: [(&str, HelmholtzFmmBuilder); 5] = [
        ("Rotation", builder(scenario)),
        (
            "Batched",
            default_builder(scenario).m2l(HelmholtzM2l::Batched),
        ),
        (
            "PlaneWave",
            default_builder(scenario).m2l(HelmholtzM2l::PlaneWave),
        ),
        (
            "Auto without the term",
            default_builder(scenario).tune(|t| t.batched_term(false)),
        ),
        ("the default", default_builder(scenario)),
    ];
    for (setting, on) in settings {
        let name = &format!("{}, empty boxes, {setting}", scenario.name);
        let (fmm, output) = run(&on, &inputs, kind, comm);
        assert!(
            fmm.report().empty_boxes(),
            "{name}: the rule is on by default"
        );
        let off = on.clone().tune(|t| t.empty_boxes(false));
        let (fmm_off, output_off) = run(&off, &inputs, kind, comm);
        assert!(!fmm_off.report().empty_boxes(), "{name}");
        assert_eq!(fmm_off.plan().empty_boxes(), Default::default(), "{name}");
        let same_m2l = (0..fmm.nlevels()).all(|level| {
            fmm.report().operator().m2l_on(level) == fmm_off.report().operator().m2l_on(level)
        });
        if setting != "the default" || everywhere(same_m2l, comm) {
            assert_same_values(
                &format!("{name}: against the rule off"),
                &output,
                &output_off,
                comm,
            );
        } else if comm.rank() == 0 {
            println!("{name}: a level's M2L differs from the rule off's, values not compared");
        }
        let (_, threaded) = run(&on.clone().threads(2), &inputs, kind, comm);
        assert_same(&format!("{name}: 2 threads"), &threaded, &output, comm);
        check_one_rank(name, &on, &inputs, kind, &output, comm);
        if setting == "Rotation" {
            let e = fmm.plan().empty_boxes();
            let local = [
                e.target_boxes,
                e.v_without_sources + e.w_without_sources + e.m2m_without_sources,
            ];
            comm.all_reduce_into(&local[..], &mut left_out[..], SystemOperation::sum());
        }
    }
    if comm.rank() == 0 {
        println!(
            "{}, empty boxes: {} boxes without targets, {} entries without sources",
            scenario.name, left_out[0], left_out[1]
        );
    }
    left_out
}

/// The leaf size and c_leaf (Helmholtz CH4.0d3): under the default M2L, at 8 and 512 points
/// per leaf and c_leaf 1 and 2 (on the sphere the leaf rule binds at 1, and 2 lets the
/// leaves be one level coarser), the errors against the direct sum within the scenario's
/// bound, the settings reported as built, the leaves by level summing to the leaves, 2
/// threads the one-thread output bit for bit and on P ranks the one-rank FMM's bit for bit:
/// deterministic and rank-invariant at each leaf size; and the other kinds' level calls timed
/// (`HelmholtzFmm::kind_timings`).
fn check_leaf_sizes(scenario: &Scenario, comm: &SimpleCommunicator) {
    let inputs = Inputs::new(scenario, 1, comm);
    let kind = scenario.charges;
    let mut levels = Vec::new();
    for (points, c_leaf) in [(8, 1.0), (512, 1.0), (512, 2.0)] {
        let name = &format!(
            "{}, {points} points per leaf, c_leaf {c_leaf}",
            scenario.name
        );
        let built = default_builder(scenario)
            .max_points_per_leaf(points)
            .tune(|t| t.c_leaf(c_leaf));
        let (fmm, output) = run(&built, &inputs, kind, comm);
        assert_eq!(fmm.max_points_per_leaf(), points, "{name}");
        assert_eq!(fmm.report().c_leaf(), c_leaf, "{name}");
        let by_level = fmm.report().leaves_by_level();
        assert_eq!(by_level.len(), fmm.nlevels(), "{name}");
        assert_eq!(
            by_level.iter().map(|c| c[0]).sum::<usize>(),
            fmm.report().nleaves(),
            "{name}"
        );
        assert!(
            by_level.iter().all(|c| c[1] <= c[0]),
            "{name}: {by_level:?}"
        );
        // The other kinds timed (CH4.0d3), on this rank: L2P on every level with a leaf
        // holding a point (the sphere's targets are its sources, so every such leaf holds a
        // target; with separate targets a leaf of sources alone runs no L2P under the
        // empty-box rule), P2L on every level whose plan has X entries; agreed.
        let (l2p, p2l) = (
            level_times(&fmm, OperatorKind::L2p),
            level_times(&fmm, OperatorKind::P2l),
        );
        let timed = l2p.len() == fmm.nlevels()
            && p2l.len() == fmm.nlevels()
            && by_level.iter().enumerate().all(|(level, count)| {
                (count[1] == 0 || !l2p[level].is_zero())
                    && (fmm.plan().level(level).x().is_empty() || !p2l[level].is_zero())
            });
        if !timed {
            eprintln!("rank {}: {name}: L2P {l2p:?}, P2L {p2l:?}", comm.rank());
        }
        assert!(everywhere(timed, comm), "{name}: a level call not timed");
        let (phi, grad) = errors(scenario, &inputs, &output, 0, comm);
        if comm.rank() == 0 {
            println!(
                "{name}: {} levels, leaf level {}, largest leaf {}: φ {phi:.2e}, ∇φ {grad:.2e}",
                fmm.nlevels(),
                fmm.report().min_leaf_level(),
                fmm.report().max_leaf_points(),
            );
        }
        assert!(
            phi < scenario.bound && grad < scenario.bound,
            "{name}: φ {phi:.2e}, ∇φ {grad:.2e}, bound {:.1e}",
            scenario.bound
        );
        levels.push(fmm.report().min_leaf_level());
        drop(fmm);
        let (_, threaded) = run(&built.clone().threads(2), &inputs, kind, comm);
        assert_same(&format!("{name}: 2 threads"), &threaded, &output, comm);
        check_one_rank(name, &built, &inputs, kind, &output, comm);
    }
    assert_eq!(
        levels[2] + 1,
        levels[1],
        "c_leaf 2: the leaf rule's level one coarser"
    );
}

/// The library's defaults of Helmholtz CH4.0d3: the builder naming nothing but the scenario
/// builds the leaf size of `default_max_points_per_leaf` (the scenario's tolerance, or
/// none for named degrees, and this machine's ISA), `DEFAULT_C_LEAF` and the V, W and X
/// rules of the cost model, and its output is that of the same settings named bit for bit;
/// the errors against the direct sum within the scenario's bound, 2 threads and on P ranks
/// the one-rank FMM bit for bit. Since Helmholtz CH4.0h also the build by part
/// ([`check_build_timings`]); the 2 threads build the tables on the pool, the one thread
/// serially, so the two outputs' bits also hold the parallel tables to the serial ones. Since
/// Helmholtz CH4.3b2c the default diagonal M2L is the time rule ([`HelmholtzDiagonal::Auto`]),
/// named in the same settings.
fn check_defaults(scenario: &Scenario, comm: &SimpleCommunicator) {
    let inputs = Inputs::new(scenario, 1, comm);
    let kind = scenario.charges;
    let name = &format!("{}, the defaults", scenario.name);
    let k = Wavenumber::new(scenario.k.0, scenario.k.1).unwrap();
    let defaults = HelmholtzFmmBuilder::new(k, scenario.degrees.clone())
        .charges(scenario.charges)
        .gradients(scenario.gradients)
        .domain(PhysicalBox::new([0.0, 0.0, 0.0, 1.0, 1.0, 1.0]));
    let (fmm, output) = run(&defaults, &inputs, kind, comm);
    let tolerance = match scenario.degrees {
        Degrees::Tolerance(epsilon) => Some(epsilon),
        Degrees::PerLevel(_) => None,
    };
    let points = default_max_points_per_leaf(tolerance, Isa::detect());
    assert_eq!(fmm.max_points_per_leaf(), points, "{name}");
    assert_eq!(fmm.report().c_leaf(), DEFAULT_C_LEAF, "{name}");
    assert_eq!(fmm.report().near_v(), VNear::CostModel, "{name}");
    assert_eq!(fmm.report().near_wx(), WxNear::CostModel, "{name}");
    assert_eq!(
        fmm.report().v_raised_price(),
        VRaisedPrice::PerBox,
        "{name}"
    );
    assert_eq!(
        fmm.report().operator().diagonal(),
        HelmholtzDiagonal::Auto,
        "{name}"
    );
    // `NodeTables::Auto` (Helmholtz CH8.0d): per node where a node holds more than one rank.
    let node_tables = if fmm.report().ranks_per_node() > 1 {
        NodeTables::PerNode
    } else {
        NodeTables::PerRank
    };
    assert_eq!(fmm.report().node_tables(), node_tables, "{name}");
    check_build_timings(name, &defaults, &inputs, comm);
    let (phi, grad) = errors(scenario, &inputs, &output, 0, comm);
    // The levels the default's time rule put on the diagonal form, and its classes there
    // (depending on the machine class's costs; printed, not asserted).
    let diagonal: Vec<(usize, usize)> = (0..fmm.nlevels())
        .filter_map(|level| {
            let classes = fmm.report().operator().diagonal_classes(level)?;
            (!classes.is_empty()).then_some((level, classes.len()))
        })
        .collect();
    if comm.rank() == 0 {
        println!(
            "{name}: {points} points per leaf, {} levels, leaf level {}, (level, classes) on \
             the diagonal form {diagonal:?}: φ {phi:.2e}, ∇φ {grad:.2e}",
            fmm.nlevels(),
            fmm.report().min_leaf_level(),
        );
    }
    assert!(
        phi < scenario.bound && grad < scenario.bound,
        "{name}: φ {phi:.2e}, ∇φ {grad:.2e}, bound {:.1e}",
        scenario.bound
    );
    drop(fmm);
    let named = default_builder(scenario)
        .max_points_per_leaf(points)
        .tune(|t| {
            t.c_leaf(DEFAULT_C_LEAF)
                .near_v(VNear::CostModel)
                .v_raised_price(VRaisedPrice::PerBox)
                .near_wx(WxNear::CostModel)
        })
        .diagonal(HelmholtzDiagonal::Auto)
        .tune(|t| t.pruning(Pruning::default()).node_tables(node_tables));
    let (_, output_named) = run(&named, &inputs, kind, comm);
    assert_same(&format!("{name}: named"), &output_named, &output, comm);
    // Two threads whatever the caps give this small tree (Helmholtz CH4.7a, CH4.7b2d1).
    let two = defaults.clone().threads(2).tune(|t| {
        t.points_per_thread(PointsPerThread::Off)
            .work_per_thread(WorkPerThread::Off)
    });
    let (fmm, threaded) = run(&two, &inputs, kind, comm);
    assert!(
        everywhere(fmm.report().threads() == 2, comm),
        "{name}: {} threads with both caps off",
        fmm.report().threads()
    );
    drop(fmm);
    assert_same(&format!("{name}: 2 threads"), &threaded, &output, comm);
    check_one_rank(name, &defaults, &inputs, kind, &output, comm);
}

/// The FMM in f32 under the library's defaults (Helmholtz CH7.7; docs/helmholtz/tasks/CH7.7.md):
/// within the scenario's bound against the f64 direct sum (φ and ∇φ, relative L2 at every target),
/// 2 threads and the one-rank FMM bit for bit (constraint 2), the f64 FMM's errors printed beside.
fn check_f32(scenario: &Scenario, comm: &SimpleCommunicator) {
    let inputs = Inputs::new(scenario, 1, comm);
    let kind = scenario.charges;
    let name = &format!("{}, f32", scenario.name);
    let shipped = shipped_builder(scenario);
    let (fmm, output) = run_in::<f32>(&shipped, &inputs, kind, comm);
    let (phi, grad) = errors(scenario, &inputs, &output, 0, comm);
    let degrees = fmm.degrees().to_vec();
    drop(fmm);
    let (_, output64) = run(&shipped, &inputs, kind, comm);
    let (phi64, grad64) = errors(scenario, &inputs, &output64, 0, comm);
    if comm.rank() == 0 {
        println!(
            "{name}: degrees {degrees:?}: φ {phi:.2e}, ∇φ {grad:.2e} (f64 {phi64:.2e}, {grad64:.2e})"
        );
    }
    assert!(
        phi < scenario.bound && grad < scenario.bound,
        "{name}: φ {phi:.2e}, ∇φ {grad:.2e}, bound {:.1e}",
        scenario.bound
    );
    let two = shipped.clone().threads(2).tune(|t| {
        t.points_per_thread(PointsPerThread::Off)
            .work_per_thread(WorkPerThread::Off)
    });
    let (_, threaded) = run_in::<f32>(&two, &inputs, kind, comm);
    assert_same(&format!("{name}: 2 threads"), &threaded, &output, comm);
    check_one_rank_in::<f32>(name, &shipped, &inputs, kind, &output, comm);
}

/// Complex k with strong damping (Helmholtz CH5.1a): the cube at kD = 30 + 300i, ε = 10⁻⁶, which
/// `check_pruning` prunes at θ_D = 1 and the library's default at θ_D = 0.01.
fn complex_pruning_scenario() -> Scenario {
    Scenario {
        name: "cube, kD = 30 + 300i, ε = 1e-6, complex charges, gradients",
        layout: Layout::Cube,
        n: (4000, None),
        k: (30.0, 300.0),
        degrees: Degrees::Tolerance(1e-6),
        bound: ERROR_FACTOR * 1e-6,
        charges: ChargeKind::Complex,
        gradients: true,
        debug: true,
        empty_rank0: false,
    }
}

/// The library's defaults on complex k (Helmholtz CH5.1a), the tree named (32 points per leaf, so
/// that the coarse levels hold V pairs; the defaults' leaves put 4,000 points on level 2): pruning
/// on (`Pruning::default()`), the pruned levels `pruned_levels`' at `DEFAULT_PRUNING_THRESHOLD`
/// from the coarsest occupied leaf level over every rank, more than levels 0 and 1, the same on
/// every rank; each
/// level's regime `Decaying` where pruned, `High` where the diagonal form takes a class (none on a
/// pruned level), `Low` elsewhere, the same on every rank; within the scenario's bound of the
/// direct sum, and within `PRUNING_RATIO` of the errors of the same settings with `Pruning::Off`,
/// which prunes nothing and has no level `Decaying`. Since Helmholtz CH5.1b also the default degree
/// rule's complex-k term: the degrees `DegreeRule::CALIBRATED`'s (`Scaled(CH5_4B_COMPLEX)` since
/// Helmholtz CH5.4b2), at least CH5.1b's (`DegreeRule::CH5_1B`) on every level, above CH2.3d2's at
/// Re(k) a on some level, the waves at the same term and, since CH5.4b2, the diagonal form's classes
/// at its ε_l (`DiagonalTolerance::Level`). On every rank or none.
fn check_complex_pruning_default(scenario: &Scenario, comm: &SimpleCommunicator) {
    let inputs = Inputs::new(scenario, 1, comm);
    let kind = scenario.charges;
    let name = &format!("{}, the defaults' pruning", scenario.name);
    let k = Wavenumber::new(scenario.k.0, scenario.k.1).unwrap();
    assert_eq!(k.kind(), WavenumberKind::Complex, "{name}");
    let Degrees::Tolerance(epsilon) = scenario.degrees else {
        panic!("{name}: pruning needs a tolerance")
    };
    let defaults = HelmholtzFmmBuilder::new(k, scenario.degrees.clone())
        .charges(scenario.charges)
        .gradients(scenario.gradients)
        .domain(PhysicalBox::new([0.0, 0.0, 0.0, 1.0, 1.0, 1.0]))
        .max_points_per_leaf(32);
    let (fmm, output) = run(&defaults, &inputs, kind, comm);
    assert_eq!(fmm.report().pruning(), Pruning::default(), "{name}");
    let resolve = |rule: &DegreeRule| {
        scenario
            .degrees
            .resolve_with(rule, &k, fmm.domain(), fmm.nlevels())
            .unwrap()
    };
    let (scaled, before, real_part) = (
        resolve(&DegreeRule::CALIBRATED),
        resolve(&DegreeRule::CH5_1B),
        resolve(&DegreeRule::CH2_3D2),
    );
    assert_eq!(fmm.degrees(), &scaled[..], "{name}: the default's degrees");
    // CH5.4b2's rule (the ramp beside the field-norm part) never below CH5.1b's, and the default since
    // CH2.3h (the field-norm part alone) never above CH5.4b2's.
    let ch5_4b = resolve(&DegreeRule::CH5_4B);
    assert!(
        ch5_4b.iter().zip(&before).all(|(s, b)| s >= b)
            && scaled.iter().zip(&ch5_4b).all(|(s, o)| s <= o),
        "{name}: the default's degrees {scaled:?}, CH5.4b2's {ch5_4b:?}, CH5.1b's {before:?}"
    );
    assert_eq!(
        fmm.report().operator().diagonal_tolerance(),
        DiagonalTolerance::Level,
        "{name}: the form's tolerance"
    );
    assert!(
        scaled.iter().zip(&real_part).all(|(s, r)| s >= r) && scaled != real_part,
        "{name}: the complex-k term's degrees {scaled:?}, at Re(k) a {real_part:?}"
    );
    // The waves and the form read the levels' tolerances of the default's degrees, handed over once
    // (Helmholtz CHA.7f): the complex-k term's (`CH5_4B_COMPLEX`) ε_l, the tolerance each degree meets.
    let levels = scenario
        .degrees
        .resolve_levels(&DegreeRule::CALIBRATED, &k, fmm.domain(), fmm.nlevels())
        .unwrap();
    assert_eq!(levels.degrees, scaled, "{name}");
    assert_eq!(
        fmm.report().operator().level_tolerances(),
        levels.tolerances.as_ref(),
        "{name}: the waves' and the form's tolerances"
    );
    assert!(
        levels
            .tolerances
            .as_ref()
            .is_some_and(|t| (2..fmm.nlevels()).any(|l| t.level(l) < epsilon)),
        "{name}: the complex-k term tightens a level"
    );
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
    // Both clauses (the spacing's the default since Helmholtz group D): the sources are the targets, so
    // the mean points per occupied leaf is the points over the occupied leaves.
    let points = global_sum(inputs.sources.len() as f64, comm);
    let leaves: u64 = occupied.iter().sum();
    let rule = pruned_levels_by_spacing(
        &k,
        fmm.domain(),
        epsilon,
        DEFAULT_PRUNING_THRESHOLD,
        leaf_level,
        fmm.nlevels(),
        points / leaves as f64,
    );
    let regimes = fmm.report().regimes();
    let op = fmm.report().operator();
    let consistent = regimes.len() == fmm.nlevels()
        && regimes.iter().enumerate().all(|(l, &r)| {
            let high = op.diagonal_classes(l).is_some();
            r == match () {
                _ if l < n => Regime::Decaying,
                _ if high => Regime::High,
                _ => Regime::Low,
            } && !(l < n && high)
        });
    let letters: String = regimes.iter().map(|r| r.letter()).collect();
    // The regimes as a number per level (0, 1, 2), agreed over the ranks.
    let local_regimes: Vec<u64> = regimes.iter().map(|&r| r as u64).collect();
    let (mut low, mut high) = (
        vec![0u64; local_regimes.len()],
        vec![0u64; local_regimes.len()],
    );
    comm.all_reduce_into(&local_regimes[..], &mut low[..], SystemOperation::min());
    comm.all_reduce_into(&local_regimes[..], &mut high[..], SystemOperation::max());
    let ok = n == rule && n > 2 && consistent && low == high;
    assert!(
        everywhere(ok, comm),
        "{name}: {n} levels pruned (the rule's {rule}, occupied leaves from level {leaf_level}), \
         regimes {letters} (consistent {consistent}, the same on every rank {}; rank {})",
        low == high,
        comm.rank()
    );
    // The cost model per level (Helmholtz CHA.7d2): a pruned level's calls do no work, so its
    // constants are 0 but P2P's (and L2L's into the first level below the pruned ones), and but the
    // last pruned level's M2P, whose W sources lie on the first unpruned level (Helmholtz CH2.3g: M2P
    // skips by its sources' level; the first clause leaves no leaf there, so no W row).
    let costs = fmm.report().level_costs(&HELMHOLTZ_COSTS_X86);
    let free = costs.iter().take(n).enumerate().all(|(l, c)| {
        c.m2l_box == 0.0
            && c.m2l_call == 0.0
            && OperatorKind::ALL
                .into_iter()
                .filter(|&kind| kind != OperatorKind::P2p)
                .filter(|&kind| kind != OperatorKind::M2p || l + 1 < n)
                .all(|kind| c.alpha[kind as usize] == 0.0)
    }) && costs
        .get(n)
        .is_none_or(|c| c.alpha[OperatorKind::L2l as usize] == 0.0);
    assert!(
        everywhere(free, comm),
        "{name}: the pruned levels' constants {:?}",
        &costs[..(n + 1).min(costs.len())]
    );
    drop(fmm);
    let (phi, grad) = errors(scenario, &inputs, &output, 0, comm);
    let (fmm_off, unpruned) = run(
        &defaults.clone().tune(|t| t.pruning(Pruning::Off)),
        &inputs,
        kind,
        comm,
    );
    assert_eq!(fmm_off.report().pruned_levels(), 0, "{name}: off");
    assert!(
        !fmm_off.report().regimes().contains(&Regime::Decaying),
        "{name}: off, a level Decaying"
    );
    drop(fmm_off);
    let (off_phi, off_grad) = errors(scenario, &inputs, &unpruned, 0, comm);
    if comm.rank() == 0 {
        println!(
            "{name}: levels 0–{} pruned (occupied leaves from level {leaf_level}), regimes \
             {letters}: φ {phi:.2e}, ∇φ {grad:.2e} (unpruned {off_phi:.2e}, {off_grad:.2e})",
            n - 1
        );
    }
    assert!(
        phi < scenario.bound && grad < scenario.bound,
        "{name}: φ {phi:.2e}, ∇φ {grad:.2e}, bound {:.1e}",
        scenario.bound
    );
    assert!(
        phi <= PRUNING_RATIO * off_phi && grad <= PRUNING_RATIO * off_grad,
        "{name}: φ {phi:.2e}, ∇φ {grad:.2e} against {off_phi:.2e}, {off_grad:.2e} unpruned"
    );
    check_one_rank(name, &defaults, &inputs, kind, &output, comm);
}

/// The default pruning's errors over the unpruned FMM's (Helmholtz CH5.1a): θ_D = 0.01 leaves out
/// contributions below a hundredth of ε, so the errors stay within this ratio.
const PRUNING_RATIO: f64 = 1.1;

/// The build by part (Helmholtz CH4.0h; `HelmholtzFmm::build_timings`) of `builder`, built
/// once more under a wall clock: the octree, the routes, the plan, the operator and its RCR
/// tables timed, the tables within the operator, the steps' sum within the wall time of
/// `build`; and the operator's RCR tables store M2L blocks only on the levels whose M2L is
/// RCR's. On every rank or none.
fn check_build_timings(
    name: &str,
    builder: &HelmholtzFmmBuilder,
    inputs: &Inputs,
    comm: &SimpleCommunicator,
) {
    let start = Instant::now();
    let fmm: HelmholtzFmm<'_, f64> = builder
        .build(&inputs.sources, &inputs.targets, comm)
        .unwrap_or_else(|error| panic!("rank {}: the build: {error}", comm.rank()));
    let wall = start.elapsed();
    let timings = fmm.build_timings();
    let timed = [
        timings.octree,
        timings.routes,
        timings.plan,
        timings.operator,
        timings.tables.rcr,
        timings.evaluator,
    ]
    .iter()
    .all(|&t| t > Duration::ZERO);
    let within = timings.tables.total() <= timings.operator && timings.total() <= wall;
    let op = fmm.report().operator();
    let blocks = (0..fmm.nlevels())
        .all(|l| !op.tables().m2l_blocks_stored(l) || op.m2l_on(l) == HelmholtzM2l::Rotation);
    assert!(
        everywhere(timed && within && blocks, comm),
        "{name}: the build by part (rank {}: timed {timed}, within {within}, blocks {blocks}: \
         {timings:?})",
        comm.rank()
    );
    if comm.rank() == 0 {
        println!(
            "{name}: build {:.3} s, the operator {:.3} s (RCR tables {:.3} s)",
            timings.total().as_secs_f64(),
            timings.operator.as_secs_f64(),
            timings.tables.rcr.as_secs_f64()
        );
    }
}

// For A2 keep the rank concatenation fixed, including the order of sources
// inside each leaf. The ordinary checks also exercise the cyclic distribution.
fn contiguous(scenario: &Scenario, comm: &SimpleCommunicator) -> Inputs {
    let mut all = Inputs::new(scenario, 1, &SimpleCommunicator::self_comm());
    let (r, p) = (comm.rank() as usize, comm.size() as usize);
    let n = all.sources.len();
    assert_eq!(n, all.targets.len());
    let range = r * n / p..(r + 1) * n / p;
    let (re, im) = all.charges.pop().unwrap();
    Inputs {
        sources: all.sources[range.clone()].to_vec(),
        targets: all.targets[range.clone()].to_vec(),
        charges: vec![(re[range.clone()].to_vec(), im[range].to_vec())],
    }
}

// CONVENTIONS §3.15. Concatenate each complex plane separately.
fn save_build(case: &str, route: &str, output: &Output<f64>, comm: &SimpleCommunicator) {
    let gradients = output.gradient.as_ref().unwrap().as_flattened();
    let mut bytes = Vec::new();
    for values in [&output.potential[..], gradients] {
        assert!(everywhere(values.len().is_multiple_of(2), comm));
        let (real, imag) = values.split_at(values.len() / 2);
        for plane in [real, imag] {
            for value in union(plane, comm).0 {
                bytes.extend_from_slice(&value.to_le_bytes());
            }
        }
    }
    let dir = std::path::PathBuf::from(std::env::var_os("M1_RESULTS").unwrap());
    let file = dir.join(format!("{case}.{route}-{}", comm.size()));
    let written = comm.rank() != 0 || std::fs::write(&file, bytes).is_ok();
    assert!(everywhere(written, comm), "writing {file:?}");
}

fn distributed_build(comm: &SimpleCommunicator) {
    for (case, scenario) in [
        ("check_routing-cube", scenarios()[1].clone()),
        ("check_routing-sphere", sphere_scenario()),
    ] {
        let inputs = contiguous(&scenario, comm);
        check_routing_inputs(&scenario, inputs, Some(case), comm);
    }
    let blob = blob_scenario();
    let moved = check_cut_inputs(&blob, contiguous(&blob, comm), true, comm);
    assert!(comm.size() == 1 || moved);
}

/// The points per leaf of `check_routing`: at `default_builder`'s 32 the cube's 1,500 points leave
/// no box with three readers on 4 ranks, so the narrow tree would forward nothing.
const ROUTING_LEAF_POINTS: usize = 8;

/// The multipole exchange's routing (Helmholtz CHA.7b; `mpi_exec`'s **multipole routing** for
/// Laplace), under `default_builder`'s settings with `ROUTING_LEAF_POINTS` points per leaf: the
/// narrow tree (`Tree { fan_out: 2 }`), the default (the tree with `TREE_FAN_OUT`) and `Direct`, the
/// oracle. Each FMM reports its routing and the node of this rank's `split_shared` as the node of the
/// forwarding tree; under a tree no rank sends a box to more than F ranks, under `Direct` nothing is
/// forwarded; the three outputs are bit for bit the same, and the narrow tree's output bit for bit
/// the one-rank FMM's; at 4 to 8 ranks the narrow tree forwards some box (printed at every rank
/// count). A fan-out of 1 fails the build on every rank. On every rank or none.
fn check_routing(scenario: &Scenario, comm: &SimpleCommunicator) {
    check_routing_inputs(scenario, Inputs::new(scenario, 1, comm), None, comm)
}

fn check_routing_inputs(
    scenario: &Scenario,
    inputs: Inputs,
    case: Option<&str>,
    comm: &SimpleCommunicator,
) {
    let (rank, size) = (comm.rank(), comm.size());
    let kind = scenario.charges;
    let name = &format!("{}, the multipole routing", scenario.name);
    let narrow = MultipoleRouting::Tree { fan_out: 2 };
    // The node of the forwarding tree: the communicator's rank of the first rank of this rank's
    // `split_shared` node (on one machine 0 on every rank, where every rank was its own node before
    // CHA.7b).
    let node = comm
        .split_shared(rank)
        .group()
        .translate_rank(0, &comm.group())
        .expect("the node's ranks are ranks of the communicator") as usize;
    let mut outputs = Vec::new();
    let mut lines = Vec::new();
    for routing in [
        narrow,
        MultipoleRouting::default(),
        MultipoleRouting::Direct,
    ] {
        let builder = default_builder(scenario)
            .max_points_per_leaf(ROUTING_LEAF_POINTS)
            .tune(|t| t.multipole_routing(routing));
        let (fmm, output) = run(&builder, &inputs, kind, comm);
        let traffic = fmm.report().exchange_traffic();
        let reported =
            fmm.report().multipole_routing() == routing && fmm.report().multipole_node() == node;
        let bounded = match routing {
            MultipoleRouting::Tree { fan_out } => traffic.multipole_fan_out <= fan_out,
            MultipoleRouting::Direct => traffic.multipole_forwarded == 0,
        };
        assert!(
            everywhere(reported && bounded, comm),
            "{name}: {routing:?} (rank {rank}: reported {:?} on node {}, the split's {node}, fan-out {}, \
             forwarded {})",
            fmm.report().multipole_routing(),
            fmm.report().multipole_node(),
            traffic.multipole_fan_out,
            traffic.multipole_forwarded
        );
        let forwarded = global_sum(traffic.multipole_forwarded as f64, comm) as usize;
        if routing == narrow {
            check_one_rank(
                &format!("{name}: {routing:?}"),
                &builder,
                &inputs,
                kind,
                &output,
                comm,
            );
            if (4..=8).contains(&size) {
                assert!(
                    forwarded > 0,
                    "{name}: the narrow tree forwarded nothing on {size} ranks"
                );
            }
        }
        lines.push(format!("{routing:?}: {forwarded} chunks forwarded"));
        if let Some(case) = case {
            if routing == narrow {
                save_build(case, "tree", &output, comm);
            } else if size == 1 && routing == MultipoleRouting::Direct {
                save_build(case, "direct", &output, comm);
            }
        }
        outputs.push(output);
    }
    for (output, routing) in outputs[1..].iter().zip(["the default", "Direct"]) {
        assert_same(
            &format!("{name}: {routing} against the narrow tree"),
            output,
            &outputs[0],
            comm,
        );
    }
    let error = default_builder(scenario)
        .max_points_per_leaf(ROUTING_LEAF_POINTS)
        .tune(|t| t.multipole_routing(MultipoleRouting::Tree { fan_out: 1 }))
        .build::<f64, _>(&inputs.sources, &inputs.targets, comm)
        .err();
    let refused = matches!(
        error,
        Some(HelmholtzFmmError::Build(FmmError::Evaluator(
            EvaluatorError::Exchange(ExchangeError::FanOut { fan_out: 1 })
        )))
    );
    assert!(
        everywhere(refused, comm),
        "{name}: a fan-out of 1 on rank {rank}: {error:?}"
    );
    if rank == 0 {
        for line in lines {
            println!("{name} on {size} ranks: {line}");
        }
    }
}

/// The pool's cap by the points (Helmholtz CH4.7a, `HelmholtzTuning::points_per_thread`) on
/// `scenario` at 4 threads asked for: with the cap off every rank's pool has 4 threads; with n the
/// most points (sources plus targets) any rank passes, `Points(g)` for g = n, ⌈n / 2⌉, ⌈n / 3⌉ and 1
/// builds `capped_threads(4, n, g)` threads (1, 2, 3 and 4) and the default
/// ([`PointsPerThread::Machine`]) between 1 and 4; every output bit for bit the cap off's, and the
/// one-thread cap's the one-rank FMM's. On every rank or none.
fn check_thread_cap(scenario: &Scenario, comm: &SimpleCommunicator) {
    let inputs = Inputs::new(scenario, 1, comm);
    let kind = scenario.charges;
    let name = &format!("{}, the pool's cap by the points", scenario.name);
    let local = (inputs.sources.len() + inputs.targets.len()) as u64;
    let mut n = 0u64;
    comm.all_reduce_into(&local, &mut n, SystemOperation::max());
    let n = n as usize;
    let builder = |cap| {
        default_builder(scenario)
            .threads(4)
            .tune(|t| t.points_per_thread(cap))
    };
    let (off, reference) = run(&builder(PointsPerThread::Off), &inputs, kind, comm);
    assert!(
        everywhere(off.report().threads() == 4, comm),
        "{name}: the cap off built {} threads",
        off.report().threads()
    );
    drop(off);
    let mut lines = Vec::new();
    for (label, cap) in [
        ("n", PointsPerThread::Points(n)),
        ("n/2", PointsPerThread::Points(n.div_ceil(2))),
        ("n/3", PointsPerThread::Points(n.div_ceil(3))),
        ("1", PointsPerThread::Points(1)),
        ("the default", PointsPerThread::default()),
    ] {
        let label = &format!("{name}: {label}");
        let (fmm, output) = run(&builder(cap), &inputs, kind, comm);
        let threads = fmm.report().threads();
        let want = match cap {
            PointsPerThread::Points(g) => Some(capped_threads(4, n, Some(g))),
            _ => None,
        };
        let good = match want {
            Some(want) => threads == want,
            None => (1..=4).contains(&threads),
        };
        assert!(
            everywhere(good, comm),
            "{label}: {threads} threads, {want:?} wanted (n = {n})"
        );
        drop(fmm);
        assert_same(label, &output, &reference, comm);
        lines.push(format!("{label}: {threads} threads"));
    }
    check_one_rank(
        name,
        &builder(PointsPerThread::Points(n)),
        &inputs,
        kind,
        &reference,
        comm,
    );
    if comm.rank() == 0 {
        let size = comm.size();
        for line in lines {
            println!("{line} on {size} ranks (n = {n})");
        }
    }
}

/// The planned work of a one-rank FMM recomputed from its report (Helmholtz CH4.7b2d1;
/// `HelmholtzFmmBuilder`'s `planned_pool_work`, which reads the settings before the tables): per
/// level the class's cost model (`helmholtz_costs` of the P2P kernel's ISA, charges) over
/// `level_counts`, every kind but a waves level's M2L, which the time rule's per-box model prices at
/// the level's degree over its boxes with a V row (none where its M2L does no work); and on each
/// level with a V pair the M2L tables' modelled build (`modelled_table_builds` of the class's
/// `table_build_costs`: the waves with their quadrature, Batched's matrices, the diagonal form)
/// plus RCR's M2L tables on the levels from 2 that run neither waves nor a matrix family. On one
/// rank the ghost leaves the build prices at the mean are none, so the two agree to rounding.
fn pool_work_model(fmm: &HelmholtzFmm<'_, f64>) -> f64 {
    let report = fmm.report();
    let isa = match report.p2p_kernel() {
        P2pChoice::Isa(isa) => isa,
        _ => Isa::Scalar,
    };
    let operator = report.operator();
    let costs = report.level_costs(&helmholtz_costs(isa));
    let counts = report.level_counts();
    let work = operator.level_work(false);
    let tables = operator.modelled_table_builds(&table_build_costs(isa));
    let build = table_build_costs(isa);
    let waves = operator.diagonal_costs().plane_wave;
    let m2l = OperatorKind::M2l as usize;
    (0..counts.len())
        .map(|l| {
            let c = &costs[l];
            let n = &counts[l];
            let other: f64 = n
                .kinds
                .iter()
                .filter(|&(kind, _)| kind as usize != m2l)
                .map(|(kind, count)| c.alpha[kind as usize] * count as f64)
                .sum();
            let pairs = n.kinds.get(OperatorKind::M2l);
            let wave_level = matches!(work[l].m2l, LevelM2l::PlaneWave { .. });
            let m2l_cost = if !wave_level {
                c.alpha[m2l] * pairs as f64 + c.m2l_boxes(n.v_boxes)
            } else if work[l].skipped[m2l] {
                0.0
            } else {
                n.v_boxes as f64 * DiagonalCosts::unit(waves, work[l].degree)
            };
            let built = if pairs == 0 {
                0.0
            } else {
                let rcr = match operator.m2l_on(l) {
                    HelmholtzM2l::PlaneWave
                    | HelmholtzM2l::Batched
                    | HelmholtzM2l::Dense
                    | HelmholtzM2l::Classes => 0.0,
                    _ if l < 2 => 0.0,
                    _ => build.rcr_m2l(operator.degree(l)),
                };
                tables.plane_waves[l] + tables.matrices[l] + tables.diagonal[l] + rcr
            };
            (other + m2l_cost) * 1e-9 + built
        })
        .sum()
}

/// The build without a far field (Helmholtz CH4.7b2d2): on a tree of depth at most 1 (one leaf,
/// or the root's children, which all touch) the build counts no box's subtree and prices no near
/// rule, and the output is that of the build with the far field's steps (`far_steps_everywhere`,
/// the trusted path) bit for bit, under the library's near rules and empty-box rule, at every rank
/// count and against the one-rank FMM, and within the scenario's bound of the direct sum: one leaf by
/// a leaf size of every point, and the root's
/// children by a quarter of them (a cube's octant holds about an eighth).
fn check_one_leaf(scenario: &Scenario, comm: &SimpleCommunicator) {
    let inputs = Inputs::new(scenario, 1, comm);
    let kind = scenario.charges;
    let all = scenario.n.0 + scenario.n.1.unwrap_or(0);
    for (leaf, levels) in [(all, 1), (all / 4, 2)] {
        let name = &format!("{}, {levels} levels", scenario.name);
        let builder = |everywhere: bool| {
            default_builder(scenario)
                .max_points_per_leaf(leaf)
                .tune(|t| {
                    t.empty_boxes(true)
                        .near_v(VNear::CostModel)
                        .near_wx(WxNear::CostModel)
                        .far_steps_everywhere(everywhere)
                })
        };
        let (fmm, reference) = run(&builder(true), &inputs, kind, comm);
        let got_levels = fmm.nlevels();
        drop(fmm);
        if levels == 2 && got_levels > 2 {
            if comm.rank() == 0 {
                println!(
                    "{name}: {got_levels} levels at a quarter of the points per leaf, not run"
                );
            }
            continue;
        }
        assert_eq!(got_levels, levels, "{name}: the tree's levels");
        let (_, got) = run(&builder(false), &inputs, kind, comm);
        assert_same(name, &got, &reference, comm);
        check_one_rank(name, &builder(false), &inputs, kind, &got, comm);
        // Against the direct sum (relative ℓ2 of φ and ∇φ over every target): the P2P alone.
        let (phi, grad) = errors(scenario, &inputs, &got, 0, comm);
        assert!(
            phi <= scenario.bound && grad <= scenario.bound,
            "{name}: errors {phi:e}, {grad:e} against the bound {:e}",
            scenario.bound
        );
        if comm.rank() == 0 {
            println!("{name}: the build without a far field bit for bit the far field's steps");
        }
    }
}

/// The pool's cap by the planned work (Helmholtz CH4.7b2d1, `HelmholtzTuning::work_per_thread`) on
/// `scenario` at 4 threads asked for, the points cap off: without a work cap no planned work is
/// reported; under `Seconds(w)` the planned work W is reported, positive, finite and the same on
/// every rank, and on one rank within 10⁻⁹ of [`pool_work_model`] (the model recomputed from the
/// report); for w = W, W / 2, W / 2.5, W / 100 the pool has `work_capped_threads(4, W, w)` threads
/// (1, 2, 3 and 4), also under the points cap's `Points(1)` (4 threads by points: the work cap
/// decides); every output bit for bit the uncapped build's, and the two-thread cap's the one-rank
/// FMM's. On every rank or none.
fn check_work_cap(scenario: &Scenario, comm: &SimpleCommunicator) {
    let inputs = Inputs::new(scenario, 1, comm);
    let kind = scenario.charges;
    let name = &format!("{}, the pool's cap by the planned work", scenario.name);
    let builder = |cap, points| {
        default_builder(scenario)
            .threads(4)
            .tune(|t| t.points_per_thread(points).work_per_thread(cap))
    };
    let (off, reference) = run(
        &builder(WorkPerThread::Off, PointsPerThread::Off),
        &inputs,
        kind,
        comm,
    );
    assert!(
        everywhere(
            off.report().threads() == 4 && off.report().pool_work().is_none(),
            comm
        ),
        "{name}: no work cap built {} threads, planned work {:?}",
        off.report().threads(),
        off.report().pool_work()
    );
    drop(off);
    // The planned work, from a build under a work cap that leaves every thread.
    let (probe, output) = run(
        &builder(WorkPerThread::Seconds(1e-12), PointsPerThread::Off),
        &inputs,
        kind,
        comm,
    );
    let work = probe.report().pool_work().unwrap_or(f64::NAN);
    let mut agreed = [0.0f64; 2];
    comm.all_reduce_into(&work, &mut agreed[0], SystemOperation::max());
    comm.all_reduce_into(&work, &mut agreed[1], SystemOperation::min());
    assert!(
        everywhere(
            work.is_finite()
                && work > 0.0
                && agreed[0] == agreed[1]
                && probe.report().threads() == 4,
            comm
        ),
        "{name}: planned work {work} (largest {}, smallest {}), {} threads",
        agreed[0],
        agreed[1],
        probe.report().threads()
    );
    if comm.size() == 1 {
        let model = pool_work_model(&probe);
        assert!(
            (work - model).abs() <= 1e-9 * model,
            "{name}: planned work {work} against the model's {model}"
        );
    }
    drop(probe);
    assert_same(&format!("{name}: every thread"), &output, &reference, comm);
    let mut lines = vec![format!("{name}: planned work {work:.3e} s")];
    for (label, w, points) in [
        ("W", work, PointsPerThread::Off),
        ("W/2", work / 2.0, PointsPerThread::Off),
        ("W/2.5", work / 2.5, PointsPerThread::Off),
        ("W/100", work / 100.0, PointsPerThread::Off),
        (
            "W/2 with the points cap at 1",
            work / 2.0,
            PointsPerThread::Points(1),
        ),
    ] {
        let label = &format!("{name}: {label}");
        let (fmm, output) = run(
            &builder(WorkPerThread::Seconds(w), points),
            &inputs,
            kind,
            comm,
        );
        let threads = fmm.report().threads();
        let want = work_capped_threads(4, work, w);
        assert!(
            everywhere(
                threads == want && fmm.report().pool_work() == Some(work),
                comm
            ),
            "{label}: {threads} threads, {want} wanted, planned work {:?} against {work}",
            fmm.report().pool_work()
        );
        drop(fmm);
        assert_same(label, &output, &reference, comm);
        lines.push(format!("{label}: {threads} threads"));
    }
    check_one_rank(
        name,
        &builder(WorkPerThread::Seconds(work / 2.0), PointsPerThread::Off),
        &inputs,
        kind,
        &reference,
        comm,
    );
    if comm.rank() == 0 {
        let size = comm.size();
        for line in lines {
            println!("{line} on {size} ranks");
        }
    }
}

/// The replicated top's byte cap (Helmholtz CH8.1b, `HelmholtzTuning::top_bytes`), under
/// `default_builder`'s settings with `ROUTING_LEAF_POINTS` points per leaf: `TopBytes::Unbounded`
/// (the top before CH8.1b), the default (1 GiB per node, which CI's small trees never reach), a cap
/// per node of half the unbounded top's buffer times the ranks per node, and `PerNode(0)`. Each
/// FMM's cap is the one passed over `ranks_per_node` (none under `Unbounded`), its gathered buffer
/// (`level_memory`'s top boxes times the multipole sizes, in bytes) within it, `PerNode(0)` holds no
/// box of R, and its multipole exchange receives at least the unbounded's and at most that plus the
/// slots the unbounded top wrote; the four outputs are bit for bit the same, and the half cap's the
/// one-rank FMM's. From 4 to 8 ranks the half cap leaves some box out of R (printed at every rank
/// count). Returns nothing; on every rank or none.
fn check_top_cap(scenario: &Scenario, comm: &SimpleCommunicator) {
    let (rank, size) = (comm.rank(), comm.size());
    let inputs = Inputs::new(scenario, 1, comm);
    let kind = scenario.charges;
    let name = &format!("{}, the top's byte cap", scenario.name);
    let builder = |bytes| {
        default_builder(scenario)
            .max_points_per_leaf(ROUTING_LEAF_POINTS)
            .tune(|t| t.top_bytes(bytes))
    };
    // The gathered buffer's bytes, R's boxes and the slots the gather wrote, on this rank.
    let top = |fmm: &HelmholtzFmm<'_, f64>| {
        let levels = fmm.report().level_memory();
        let values: usize = levels.iter().map(|l| l.top_boxes * l.multipole_size).sum();
        let boxes: usize = levels.iter().map(|l| l.top_boxes).sum();
        let written: usize = levels.iter().map(|l| l.top_written).sum();
        (values * size_of::<f64>(), boxes, written)
    };
    let received = |fmm: &HelmholtzFmm<'_, f64>| -> usize {
        let traffic = fmm.report().exchange_traffic();
        traffic.multipoles.iter().map(|t| t.values_received).sum()
    };

    let (unbounded, reference) = run(&builder(TopBytes::Unbounded), &inputs, kind, comm);
    let (bytes, boxes, written) = top(&unbounded);
    let ranks_per_node = unbounded.report().ranks_per_node();
    let exchanged = received(&unbounded);
    assert!(
        everywhere(unbounded.report().top_cap() == TopCap::default(), comm),
        "{name}: unbounded cap {:?}",
        unbounded.report().top_cap()
    );
    drop(unbounded);
    let half = TopBytes::PerNode(bytes / 2 * ranks_per_node);
    let mut lines = Vec::new();
    for (label, bytes_per_node) in [
        ("the default", TopBytes::default()),
        ("half", half),
        ("0 bytes", TopBytes::PerNode(0)),
    ] {
        let label = &format!("{name}: {label}");
        let capped = builder(bytes_per_node);
        let (fmm, output) = run(&capped, &inputs, kind, comm);
        let (top_bytes, top_boxes, _) = top(&fmm);
        let per_node = match bytes_per_node {
            TopBytes::PerNode(bytes) => bytes,
            TopBytes::Unbounded => unreachable!(),
        };
        let cap = TopCap {
            boxes: TOP_MAX_BOXES,
            bytes: Some(per_node / ranks_per_node),
        };
        let mut good = fmm.report().top_cap() == cap && top_bytes <= per_node / ranks_per_node;
        if per_node == 0 {
            // At least the unbounded exchange's values, and, where nothing is forwarded (a box
            // with more readers than the fan-out), at most those plus the top's written slots.
            let moved = received(&fmm);
            let forwarded = fmm.report().exchange_traffic().multipole_forwarded;
            good &= top_boxes == 0
                && exchanged <= moved
                && (forwarded > 0 || moved <= exchanged + written);
        }
        assert!(
            everywhere(good, comm),
            "{label} (rank {rank}: cap {:?}, buffer {top_bytes} bytes in {top_boxes} boxes, \
             unbounded {bytes} bytes in {boxes} boxes, threshold {})",
            fmm.report().top_cap(),
            fmm.report().top_threshold()
        );
        assert_same(label, &output, &reference, comm);
        let left_out = global_sum(boxes.saturating_sub(top_boxes) as f64, comm) as usize;
        if bytes_per_node == half {
            check_one_rank(label, &capped, &inputs, kind, &output, comm);
            if (4..=8).contains(&size) {
                assert!(
                    left_out > 0,
                    "{label}: the half cap left no box out of R on {size} ranks"
                );
            }
        }
        lines.push(format!(
            "{label}: threshold {}, {left_out} boxes of R left out over the ranks",
            fmm.report().top_threshold()
        ));
    }
    assert_eq!(TopBytes::default(), TopBytes::PerNode(TOP_NODE_BYTES));
    if rank == 0 {
        for line in lines {
            println!("{line} on {size} ranks");
        }
    }
}

/// The multipole exchange's buffers (Helmholtz CH8.8, `HelmholtzTuning::multipole_buffers`),
/// under `default_builder`'s settings with `ROUTING_LEAF_POINTS` points per leaf, under the default
/// routing and the narrow tree (`Tree { fan_out: 2 }`): `MultipoleBuffers::Shared` (the library's
/// default, which `default_builder` keeps) and `PerLevel` each report their setting, give the same
/// output bit for bit, and `Shared`'s is the one-rank FMM's; `Shared` holds at most `PerLevel`'s
/// values, and fewer on every rank whose exchange receives on two levels or more (printed, summed
/// over the ranks). Ranks that pass different settings fail the build on every rank. On every rank
/// or none.
fn check_multipole_buffers(scenario: &Scenario, comm: &SimpleCommunicator) {
    let (rank, size) = (comm.rank(), comm.size());
    let inputs = Inputs::new(scenario, 1, comm);
    let kind = scenario.charges;
    let name = &format!("{}, the multipole exchange's buffers", scenario.name);
    let k = Wavenumber::new(scenario.k.0, scenario.k.1).unwrap();
    let defaults = HelmholtzFmmBuilder::new(k, scenario.degrees.clone())
        .charges(scenario.charges)
        .build::<f64, _>(&inputs.sources, &inputs.targets, comm);
    assert!(
        everywhere(
            defaults.is_ok_and(|fmm| fmm.report().multipole_buffers() == MultipoleBuffers::Shared),
            comm
        ),
        "{name}: the library's default"
    );
    let mut lines = Vec::new();
    for routing in [
        MultipoleRouting::default(),
        MultipoleRouting::Tree { fan_out: 2 },
    ] {
        let builder = |buffers| {
            default_builder(scenario)
                .max_points_per_leaf(ROUTING_LEAF_POINTS)
                .tune(|t| t.multipole_routing(routing).multipole_buffers(buffers))
        };
        let (per_level, reference) = run(&builder(MultipoleBuffers::PerLevel), &inputs, kind, comm);
        let shared_builder = builder(MultipoleBuffers::Shared);
        let (shared, output) = run(&shared_builder, &inputs, kind, comm);
        let levels = shared
            .report()
            .exchange_traffic()
            .multipoles
            .iter()
            .filter(|t| t.values_received > 0)
            .count();
        let (held, every) = (
            shared.report().exchange_held(),
            per_level.report().exchange_held(),
        );
        let good = per_level.report().multipole_buffers() == MultipoleBuffers::PerLevel
            && shared.report().multipole_buffers() == MultipoleBuffers::Shared
            && held <= every
            && (levels < 2 || held < every);
        assert!(
            everywhere(good, comm),
            "{name}: {routing:?} (rank {rank}: {:?} and {:?}, {held} against {every} values held, \
             {levels} levels received)",
            per_level.report().multipole_buffers(),
            shared.report().multipole_buffers()
        );
        let label = &format!("{name}: {routing:?}, shared against per level");
        assert_same(label, &output, &reference, comm);
        check_one_rank(label, &shared_builder, &inputs, kind, &output, comm);
        lines.push(format!(
            "{routing:?}: {} against {} values held over the ranks",
            global_sum(held as f64, comm) as usize,
            global_sum(every as f64, comm) as usize
        ));
    }
    let buffers = if rank == 0 {
        MultipoleBuffers::PerLevel
    } else {
        MultipoleBuffers::Shared
    };
    if size > 1 {
        let error = default_builder(scenario)
            .tune(|t| t.multipole_buffers(buffers))
            .build::<f64, _>(&inputs.sources, &inputs.targets, comm)
            .err();
        let refused = matches!(
            error,
            Some(HelmholtzFmmError::Build(FmmError::Evaluator(
                EvaluatorError::Exchange(ExchangeError::SizesDisagree | ExchangeError::OtherRank)
            )))
        );
        assert!(
            everywhere(refused, comm),
            "{name}: buffers that differ on rank {rank}: {error:?}"
        );
    }
    if rank == 0 {
        for line in lines {
            println!("{name} on {size} ranks: {line}");
        }
    }
}

/// The translations from the first far level alone (Helmholtz CH8.3), under `default_builder` or
/// (`defaults`) the library's defaults with 32 points per leaf (the near rules, the pruning and the
/// tables per node on): the operator's first far level is the coarsest level of the FMM's plan with a
/// V pair, an X pair into it or a W pair from it (M2P's level + 1), the smallest over the ranks, at
/// least 2; the tables hold exactly the translations of the level pairs from the larger of it and the
/// pruned levels; the output is the test hook's (`translations_everywhere`, every pair's tables,
/// more bytes) bit for bit, and at 2 threads, and the one-rank FMM's. The points are the scenario's
/// times `scale` in the unit domain (below 1: a corner of it, so that the coarse levels hold no V
/// pair). Returns the first level translated and the first far level. On every rank or none.
fn check_translations(
    scenario: &Scenario,
    defaults: bool,
    scale: f64,
    comm: &SimpleCommunicator,
) -> (usize, usize) {
    let rank = comm.rank();
    let mut inputs = Inputs::new(scenario, 1, comm);
    for point in inputs.sources.iter_mut().chain(inputs.targets.iter_mut()) {
        *point = point.map(|x| x * scale);
    }
    let kind = scenario.charges;
    let what = if defaults {
        "the defaults"
    } else {
        "default_builder"
    };
    let name = &format!(
        "{}, {what}, scaled by {scale}: the translations from the first far level",
        scenario.name
    );
    let builder = if defaults {
        let k = Wavenumber::new(scenario.k.0, scenario.k.1).unwrap();
        HelmholtzFmmBuilder::new(k, scenario.degrees.clone())
            .charges(scenario.charges)
            .gradients(scenario.gradients)
            .domain(PhysicalBox::new([0.0, 0.0, 0.0, 1.0, 1.0, 1.0]))
            .max_points_per_leaf(32)
    } else {
        default_builder(scenario)
    };
    let (fmm, output) = run(&builder, &inputs, kind, comm);
    // The tables' plan is the FMM's: no setting here builds a second plan after the tables but the
    // assigned `Global` locals', which moves a pair from one rank to another.
    let plan = fmm.plan();
    let nlevels = plan.nlevels();
    let local = (0..nlevels)
        .filter_map(|l| {
            let lists = plan.level(l);
            if !lists.v().is_empty() || !lists.x().is_empty() {
                Some(l)
            } else {
                (!lists.w().is_empty()).then_some(l + 1)
            }
        })
        .min()
        .unwrap_or(nlevels) as u64;
    let mut expected = 0u64;
    comm.all_reduce_into(&local, &mut expected, SystemOperation::min());
    let op = fmm.report().operator();
    let first = op.first_far_level();
    let from = first.max(op.pruned_levels());
    let pairs: Vec<bool> = (0..nlevels)
        .map(|l| op.tables().has_translation(l))
        .collect();
    let good = first as u64 == expected
        && first >= 2
        && (0..nlevels).all(|l| pairs[l] == (l >= from && l + 1 < nlevels));
    assert!(
        everywhere(good, comm),
        "{name}: rank {rank}: first far level {first}, the plan's {expected}, {} pruned, pairs \
         {pairs:?}",
        op.pruned_levels()
    );
    let bytes = op.tables().bytes();
    let hook = builder.clone().tune(|t| t.translations_everywhere(true));
    let (all, reference) = run(&hook, &inputs, kind, comm);
    let every = (0..nlevels - 1).all(|l| all.report().operator().tables().has_translation(l));
    let more = all.report().operator().tables().bytes() > bytes;
    assert!(
        everywhere(every && more, comm),
        "{name}: the hook on rank {rank}: every pair {every}, {} against {bytes} bytes",
        all.report().operator().tables().bytes()
    );
    assert_same(&format!("{name}: the hook"), &output, &reference, comm);
    let (_, threaded) = run(&builder.clone().threads(2), &inputs, kind, comm);
    assert_same(&format!("{name}: 2 threads"), &threaded, &output, comm);
    check_one_rank(name, &builder, &inputs, kind, &output, comm);
    if rank == 0 {
        println!(
            "{name}: from level {from} (first far level {first}, {} pruned), {:.1} against {:.1} \
             kB of tables on rank 0",
            op.pruned_levels(),
            bytes as f64 / 1e3,
            all.report().operator().tables().bytes() as f64 / 1e3
        );
    }
    (from, first)
}

/// The work counts per level and kind (Helmholtz CHA.7d1, `HelmholtzReport::level_counts`), under
/// `default_builder` and the library's defaults (the near rules on): on every rank, level by level,
/// P2P is `near_interactions`, P2L and M2P are `far_interactions`, and M2L is the V rows' pairs,
/// and `v_boxes` the rows with a V entry; on P ranks P2M, M2M, L2P, M2P and P2P summed over the ranks are the
/// one-rank FMM's over the union of the points level by level (M2L, P2L and L2L at least its: the
/// `Global` boxes count on every rank that holds them). The cost model's constants per level
/// (Helmholtz CHA.7d2, `HelmholtzReport::level_costs` with x86's and NEON's): one per level, finite and
/// non-negative, the same bits on every rank, M2L per box exactly on the levels with the waves or
/// the diagonal form, and the modelled compute positive.
fn check_level_counts(case: &str, scenario: &Scenario, comm: &SimpleCommunicator) {
    let (rank, size) = (comm.rank(), comm.size());
    let inputs = Inputs::new(scenario, 1, comm);
    let kind = scenario.charges;
    let k = Wavenumber::new(scenario.k.0, scenario.k.1).unwrap();
    let defaults = HelmholtzFmmBuilder::new(k, scenario.degrees.clone())
        .charges(scenario.charges)
        .gradients(scenario.gradients)
        .domain(PhysicalBox::new([0.0, 0.0, 0.0, 1.0, 1.0, 1.0]));
    for (setting, builder) in [
        ("default_builder", default_builder(scenario)),
        ("defaults", defaults),
    ] {
        let name = &format!("{}, the level counts under {setting}", scenario.name);
        // The d2 reference prices gradient work with level calls.
        let builder = builder.tune(|t| t.pair_calls(false));
        let (fmm, _) = run(&builder, &inputs, kind, comm);
        assert!(
            everywhere(fmm.gradients(), comm),
            "{name}: gradients required"
        );
        let counts = fmm.report().level_counts();
        let near = fmm.report().near_interactions();
        let far = fmm.report().far_interactions();
        let plan = fmm.plan();
        let mut differ = Vec::new();
        if counts.len() != plan.nlevels() {
            differ.push(format!(
                "{} levels, the plan's {}",
                counts.len(),
                plan.nlevels()
            ));
        }
        for (level, count) in counts.iter().enumerate() {
            let v = plan.level(level).v();
            let rows = (0..v.nrows()).filter(|&t| !v.row(t).0.is_empty()).count() as u64;
            let pairs: usize = (0..v.nrows()).map(|t| v.row(t).0.len()).sum();
            let got = [
                count.kinds.get(OperatorKind::P2p),
                count.kinds.get(OperatorKind::P2l),
                count.kinds.get(OperatorKind::M2p),
                count.m2l(M2lUnit::Pairs),
                count.m2l(M2lUnit::Boxes),
            ];
            let want = [
                near[level],
                far[level][0],
                far[level][1],
                pairs as u64,
                rows,
            ];
            if got != want {
                differ.push(format!(
                    "level {level}: [P2P, P2L, M2P, V pairs, V boxes] {got:?}, want {want:?}"
                ));
            }
        }
        assert!(
            everywhere(differ.is_empty(), comm),
            "{name}: rank {rank}: {differ:?}"
        );
        let leaf_kinds = [
            OperatorKind::P2m,
            OperatorKind::M2m,
            OperatorKind::L2p,
            OperatorKind::M2p,
            OperatorKind::P2p,
        ];
        let replicated = [OperatorKind::M2l, OperatorKind::P2l, OperatorKind::L2l];
        let key = format!("check_level_counts-{case}-{setting}");
        if size == 1 {
            cost_model::check(&fmm, &inputs, &key, comm);
        } else {
            let (sources, _) = union_points(&inputs.sources, comm);
            let (targets, _) = union_points(&inputs.targets, comm);
            let charges = inputs
                .charges
                .iter()
                .map(|(re, im)| (union(re, comm).0, union(im, comm).0))
                .collect();
            let union_inputs = Inputs {
                sources,
                targets,
                charges,
            };
            let one = SimpleCommunicator::self_comm();
            let (reference, _) = run(&builder.clone().threads(1), &union_inputs, kind, &one);
            cost_model::check(&reference, &union_inputs, &key, comm);
            let reference = reference.report().level_counts();
            let mut wrong = Vec::new();
            for (level, want) in reference.iter().enumerate() {
                let mine = counts.get(level).copied().unwrap_or_default();
                for kind in leaf_kinds.iter().chain(&replicated) {
                    let total = global_sum(mine.kinds.get(*kind) as f64, comm) as u64;
                    let one_rank = want.kinds.get(*kind);
                    let ok = if replicated.contains(kind) {
                        total >= one_rank
                    } else {
                        total == one_rank
                    };
                    if !ok {
                        wrong.push(format!(
                            "level {level}: {kind} {total} over the ranks, {one_rank} on one"
                        ));
                    }
                }
            }
            assert!(
                everywhere(wrong.is_empty(), comm),
                "{name}: against the one-rank FMM: {wrong:?}"
            );
        }
        // The cost model per level (Helmholtz CHA.7d2): a level's constants for each class, the
        // same on every rank (min = max bit for bit), finite and non-negative, M2L per box exactly
        // on the levels with the waves or the diagonal form, and a positive modelled compute.
        let mut wrong = Vec::new();
        let mut modelled = 0.0;
        for (class, costs) in [
            ("x86", HELMHOLTZ_COSTS_X86),
            ("AVX2", HELMHOLTZ_COSTS_AVX2),
            ("NEON", HELMHOLTZ_COSTS_NEON),
        ] {
            let levels = fmm.report().level_costs(&costs);
            if levels.len() != plan.nlevels() {
                wrong.push(format!("{class}: {} levels", levels.len()));
            }
            let op = fmm.report().operator();
            for (l, c) in levels.iter().enumerate() {
                let values: Vec<f64> = c
                    .alpha
                    .iter()
                    .copied()
                    .chain([c.m2l_box, c.m2l_call])
                    .collect();
                if values.iter().any(|v| !(v.is_finite() && *v >= 0.0)) {
                    wrong.push(format!("{class}: level {l}: {values:?}"));
                }
                let per_box =
                    op.m2l_on(l) == HelmholtzM2l::PlaneWave || op.diagonal_classes(l).is_some();
                if (c.m2l_box > 0.0) != (per_box && counts[l].v_boxes > 0) && counts[l].v_boxes > 0
                {
                    wrong.push(format!("{class}: level {l}: M2L per box {}", c.m2l_box));
                }
                // A per-call term only on Batched's levels (Helmholtz CHA.7d3).
                if c.m2l_call > 0.0 && op.m2l_on(l) != HelmholtzM2l::Batched {
                    wrong.push(format!("{class}: level {l}: M2L per call {}", c.m2l_call));
                }
                let bits: Vec<u64> = values.iter().map(|v| v.to_bits()).collect();
                let (mut low, mut high) = (vec![0u64; bits.len()], vec![0u64; bits.len()]);
                comm.all_reduce_into(&bits[..], &mut low[..], SystemOperation::min());
                comm.all_reduce_into(&bits[..], &mut high[..], SystemOperation::max());
                if low != high {
                    wrong.push(format!("{class}: level {l}: differs over the ranks"));
                }
                modelled += c.cost(&counts[l]);
            }
        }
        let modelled = global_sum(modelled, comm);
        if !(modelled.is_finite() && modelled > 0.0) {
            wrong.push(format!("modelled compute {modelled} ns"));
        }
        assert!(
            everywhere(wrong.is_empty(), comm),
            "{name}: the cost model per level: {wrong:?}"
        );
        if rank == 0 {
            let v: u64 = counts.iter().map(|c| c.v_boxes).sum();
            println!(
                "{name} on {size} ranks: {} levels, rank 0's boxes with a V row {v}, modelled \
                 compute summed over the ranks and both classes {:.3} ms",
                counts.len(),
                1e-6 * modelled
            );
        }
    }
}

/// The work-weighted cut (Helmholtz CHA.7e2, `HelmholtzTuning::work_cut`; `mpi_exec`'s
/// **work-weighted cut** for Laplace), with x86's constants named (`cost_model`, so that the
/// weights' constants do not depend on the machine), under `default_builder`, the library's
/// defaults (the near rules and the empty-box rule, whose box counts a recut's second plan takes
/// again), the pair bodies, Rotation, and Rotation with the near rules (their costs named): the cut on reports `work_cut` on several ranks only, and `recut`
/// alike on every rank and never on one; the build's `cut` time is non-zero exactly with the cut
/// on several ranks; the output is the cut off's bit for bit, and the one-rank FMM's; the counts by
/// block (`HelmholtzReport::block_level_counts`, the cut's) sum per level to the rank's
/// (`level_counts`) for P2M, L2P, M2P and P2P and to at most them for the rest. Under Rotation
/// everywhere (`default_builder` with `HelmholtzM2l::Rotation`, also with the near rules by x86's
/// costs: neither the plan nor the weights read the machine) the cut moves blocks on several ranks and the busiest rank's modelled
/// compute (`HelmholtzReport::level_costs` with x86's constants on the built FMM) does not rise; under
/// the other settings both are printed, not asserted: the model on the built FMM holds what the
/// weights leave out (the `Global` boxes' rows, M2L's per-call term on Batched's levels), which on
/// this small tree can outweigh the gain. Returns whether some setting moved blocks. On every rank
/// or none.
fn check_work_cut(scenario: &Scenario, comm: &SimpleCommunicator) -> bool {
    check_cut_inputs(scenario, Inputs::new(scenario, 1, comm), false, comm)
}

fn check_cut_inputs(
    scenario: &Scenario,
    inputs: Inputs,
    export: bool,
    comm: &SimpleCommunicator,
) -> bool {
    let (rank, size) = (comm.rank(), comm.size());
    let kind = scenario.charges;
    let k = Wavenumber::new(scenario.k.0, scenario.k.1).unwrap();
    let defaults = HelmholtzFmmBuilder::new(k, scenario.degrees.clone())
        .charges(scenario.charges)
        .gradients(scenario.gradients)
        .domain(PhysicalBox::new([0.0, 0.0, 0.0, 1.0, 1.0, 1.0]));
    let modelled = |fmm: &HelmholtzFmm<'_, f64>| -> f64 {
        let counts = fmm.report().level_counts();
        fmm.report()
            .level_costs(&HELMHOLTZ_COSTS_X86)
            .iter()
            .zip(&counts)
            .map(|(c, n)| c.cost(n))
            .sum()
    };
    let mut any = false;
    let mut lines = Vec::new();
    for (setting, builder) in [
        ("default_builder", default_builder(scenario)),
        ("the defaults", defaults),
        (
            "pair bodies",
            default_builder(scenario).tune(|t| t.pair_calls(true)),
        ),
        (
            "Rotation",
            default_builder(scenario).m2l(HelmholtzM2l::Rotation),
        ),
        (
            "Rotation with the near rules",
            default_builder(scenario)
                .m2l(HelmholtzM2l::Rotation)
                .tune(|t| {
                    t.near_v(VNear::CostModel)
                        .near_wx(WxNear::CostModel)
                        .v_costs(Some(V_COSTS_X86))
                        .wx_costs(Some(WX_COSTS_X86))
                }),
        ),
    ] {
        let name = &format!("{}, the work-weighted cut under {setting}", scenario.name);
        let builder = builder.tune(|t| t.cost_model(HELMHOLTZ_COSTS_X86));
        let (fmm, off) = run(&builder, &inputs, kind, comm);
        let off_ok = !fmm.report().work_cut()
            && !fmm.report().recut()
            && fmm.build_timings().cut == Duration::ZERO;
        let off_model = modelled(&fmm);
        drop(fmm);
        let on = builder.tune(|t| t.work_cut(true));
        let (fmm, output) = run(&on, &inputs, kind, comm);
        let recut = fmm.report().recut();
        let agreed = everywhere(recut, comm) == !everywhere(!recut, comm);
        let on_ok = fmm.report().work_cut() == (size > 1)
            && (size > 1 || !recut)
            && (fmm.build_timings().cut > Duration::ZERO) == (size > 1);
        assert!(
            everywhere(off_ok && on_ok, comm) && agreed,
            "{name}: rank {rank}: off {off_ok}, on {on_ok} (work_cut {}, recut {recut}, cut {:?}), \
             recut agreed {agreed}",
            fmm.report().work_cut(),
            fmm.build_timings().cut
        );
        if export && matches!(setting, "Rotation" | "the defaults") {
            let label = if setting == "Rotation" {
                "check_work_cut-blob"
            } else {
                "check_work_cut-blob-defaults"
            };
            assert!(everywhere(
                matches!(
                    fmm.report().multipole_routing(),
                    MultipoleRouting::Tree { .. }
                ),
                comm
            ));
            save_build(label, "routed-cut", &output, comm);
            if size == 1 {
                let direct = on.clone().tune(|t| {
                    t.work_cut(false)
                        .multipole_routing(MultipoleRouting::Direct)
                });
                let (_, reference) = run(&direct, &inputs, kind, comm);
                save_build(label, "direct", &reference, comm);
            }
        }
        let on_model = modelled(&fmm);
        // The counts by block (the cut's): per level the leaf kinds' sum over the blocks is the
        // rank's, the others' at most it (the `Global` boxes' rows left out).
        let blocks = fmm.report().block_level_counts();
        let levels = fmm.report().level_counts();
        let exact = [
            OperatorKind::P2m,
            OperatorKind::L2p,
            OperatorKind::M2p,
            OperatorKind::P2p,
        ];
        let mut wrong = Vec::new();
        for (l, total) in levels.iter().enumerate() {
            for kind in OperatorKind::ALL {
                let sum: u64 = blocks.iter().map(|b| b[l].kinds.get(kind)).sum();
                let want = total.kinds.get(kind);
                if (exact.contains(&kind) && sum != want) || sum > want {
                    wrong.push(format!("level {l}: {kind} {sum} over the blocks, {want}"));
                }
            }
        }
        assert!(
            everywhere(wrong.is_empty(), comm),
            "{name}: the counts by block, rank {rank}: {wrong:?}"
        );
        drop(fmm);
        assert_same(&format!("{name}: on against off"), &output, &off, comm);
        check_one_rank(name, &on, &inputs, kind, &output, comm);
        any |= recut;
        let mut models = vec![0.0; 2 * size as usize];
        comm.all_gather_into(&[off_model, on_model][..], &mut models[..]);
        let busiest = |i: usize| models.chunks(2).map(|m| m[i]).fold(0.0f64, f64::max);
        // Under Rotation (with the near rules' costs named) the plan and the weights read nothing
        // of the machine: the cut moves blocks on several ranks (with the near rules, the recut's
        // second plan takes their box counts again) and the busiest rank's modelled compute does
        // not rise.
        if setting.starts_with("Rotation") && size > 1 {
            assert!(
                recut && busiest(1) <= busiest(0),
                "{name}: recut {recut}, the busiest rank's modelled compute {} ns off, {} ns on",
                busiest(0),
                busiest(1)
            );
        }
        lines.push(format!(
            "{setting}: recut {recut}, the busiest rank's modelled compute {:.3} ms off, {:.3} ms on",
            1e-6 * busiest(0),
            1e-6 * busiest(1)
        ));
    }
    if rank == 0 {
        for line in lines {
            println!("{} on {size} ranks: {line}", scenario.name);
        }
    }
    any
}

/// What a rank holds per level (Helmholtz CH8.1a, `HelmholtzReport::level_memory`), under
/// `default_builder`, the library's defaults and `default_builder` with Rotation and the diagonal
/// form by its rule (`HelmholtzDiagonal::Rule`, which reads the tolerance alone, so some level runs
/// the form on every machine class): on every rank, per level, `held` the plan's boxes and
/// `computed` those it computes, `ghosts` its ghosts (none on one rank; computed and ghosts at most
/// held); the stores' values `held` times the sizes, the sizes those of the
/// operator's degrees (`Densities`); the top's boxes
/// the same on every rank, none on one rank, each rank's sent values summed over the ranks the top's
/// boxes times the size, and per rank summed over the levels `exchange_traffic`'s `top_sent`, the
/// written values at most its `top_received`; a signature's values exactly on the levels whose M2L
/// calls reach the diagonal form, 2 (2p + 1) N_φ per vector (`azimuth_count`). On one rank every
/// held box is computed and none is a ghost. A second evaluation after the accessor is the first's bits.
/// Returns whether some level ran the form. On every rank or none.
fn check_level_memory(scenario: &Scenario, comm: &SimpleCommunicator) -> bool {
    let (rank, size) = (comm.rank(), comm.size());
    let inputs = Inputs::new(scenario, 1, comm);
    let kind = scenario.charges;
    let k = Wavenumber::new(scenario.k.0, scenario.k.1).unwrap();
    let defaults = HelmholtzFmmBuilder::new(k, scenario.degrees.clone())
        .charges(scenario.charges)
        .gradients(scenario.gradients)
        .domain(PhysicalBox::new([0.0, 0.0, 0.0, 1.0, 1.0, 1.0]));
    let mut form = false;
    let mut lines = Vec::new();
    for (setting, builder) in [
        ("default_builder", default_builder(scenario)),
        ("the defaults", defaults),
        // Rotation everywhere, so that the levels the rule gives the form do not depend on the
        // machine class (Auto's Batched and waves read it, and the form takes RCR's levels only).
        (
            "the diagonal form by its rule",
            default_builder(scenario)
                .m2l(HelmholtzM2l::Rotation)
                .diagonal(HelmholtzDiagonal::Rule),
        ),
    ] {
        let name = &format!("{}, the level memory under {setting}", scenario.name);
        let (mut fmm, first) = run(&builder, &inputs, kind, comm);
        let memory = fmm.report().level_memory();
        let plan = fmm.plan();
        let op = fmm.report().operator();
        let traffic = fmm.report().exchange_traffic();
        let mut wrong = Vec::new();
        if memory.len() != plan.nlevels() {
            wrong.push(format!(
                "{} levels, the plan's {}",
                memory.len(),
                plan.nlevels()
            ));
        }
        for (level, m) in memory.iter().enumerate() {
            let held = plan.index().len(level);
            let computed = (0..held).filter(|&i| plan.computes(level, i)).count();
            let ghosts = (0..held)
                .filter(|&i| plan.index().kind(level, i).is_ghost())
                .count();
            let sizes = [
                op.densities().multipole_size(op.degree(level)),
                op.densities().local_size(op.degree(level)),
            ];
            // The local window (Helmholtz CH8.1d): no ghost inside it.
            let window = plan.local_window(level);
            let got = [
                m.held,
                m.computed,
                m.ghosts,
                m.multipole_size,
                m.local_size,
                m.multipoles,
                m.locals,
                m.local_boxes,
                m.window_ghosts,
            ];
            let want = [
                held,
                computed,
                ghosts,
                sizes[0],
                sizes[1],
                held * sizes[0],
                window.len() * sizes[1],
                window.len(),
                0,
            ];
            let one_rank = size == 1 && (ghosts != 0 || computed != held);
            if got != want || one_rank || computed + ghosts > held || window.len() + ghosts > held {
                wrong.push(format!(
                    "level {level}: [held, computed, ghosts, sizes, stores, window, its ghosts] \
                     {got:?}, want {want:?}"
                ));
            }
            if size == 1 && (m.top_boxes, m.top_sent, m.top_written) != (0, 0, 0) {
                wrong.push(format!(
                    "level {level}: a replicated top on one rank: {m:?}"
                ));
            }
            // The form where the level's M2L calls reach it: tables of the form, not pruned, not on
            // the waves (no override here); its signature 2 (2p + 1) N_φ values per vector.
            let form_here = op.diagonal_classes(level).is_some()
                && level >= op.pruned_levels()
                && op.m2l_on(level) != HelmholtzM2l::PlaneWave;
            form |= form_here;
            let p = op.degree(level);
            let signature = 2 * (2 * p + 1) * azimuth_count(p) * op.densities().vectors();
            let signature_ok = match m.signature_values {
                Some(values) => form_here && values == signature,
                None => !form_here,
            };
            if !signature_ok {
                wrong.push(format!(
                    "level {level}: signature values {:?}, the form {form_here}",
                    m.signature_values
                ));
            }
        }
        let sent: usize = memory.iter().map(|m| m.top_sent).sum();
        let written: usize = memory.iter().map(|m| m.top_written).sum();
        if sent != traffic.top_sent || written > traffic.top_received {
            wrong.push(format!(
                "the top's values sent {sent}, written {written}; the traffic's {} and {}",
                traffic.top_sent, traffic.top_received
            ));
        }
        // The top's boxes the same on every rank; each level's sent values summed over the ranks
        // its boxes' multipoles.
        for (level, m) in memory.iter().enumerate() {
            let mut range = [0u64; 2];
            comm.all_reduce_into(&(m.top_boxes as u64), &mut range[0], SystemOperation::min());
            comm.all_reduce_into(&(m.top_boxes as u64), &mut range[1], SystemOperation::max());
            let total = global_sum(m.top_sent as f64, comm) as usize;
            if range[0] != range[1] || total != m.top_boxes * m.multipole_size {
                wrong.push(format!(
                    "level {level}: the top's boxes {range:?} over the ranks, sent {total} values \
                     over the ranks for {} boxes of {}",
                    m.top_boxes, m.multipole_size
                ));
            }
        }
        assert!(
            everywhere(wrong.is_empty(), comm),
            "{name}: rank {rank}: {wrong:?}"
        );
        let second = fmm
            .evaluate(&inputs.charges(kind))
            .unwrap_or_else(|error| panic!("rank {rank}: {name}: the second evaluation: {error}"));
        assert_same(
            &format!("{name}: a second evaluation"),
            &second,
            &first,
            comm,
        );
        let top: usize = memory.iter().map(|m| m.top_boxes).sum();
        let values: usize = memory.iter().map(|m| m.top_boxes * m.multipole_size).sum();
        let form_levels: Vec<usize> = (0..memory.len())
            .filter(|&l| memory[l].signature_values.is_some())
            .collect();
        lines.push(format!(
            "{setting}: the replicated top {top} boxes, {values} values; the form on levels \
             {form_levels:?}"
        ));
    }
    if rank == 0 {
        for line in lines {
            println!("{} on {size} ranks: {line}", scenario.name);
        }
    }
    form
}

#[test]
fn helmholtz_fmm() {
    let (universe, provided) = mpi::initialize_with_threading(Threading::Funneled)
        .expect("MPI initialises once per test executable");
    assert!(
        provided >= Threading::Funneled,
        "MPI provides {provided:?}, below Funneled"
    );
    let comm = universe.world();
    if let Some(dir) = std::env::var_os("TETRALEAF_A2_ONLY") {
        assert_eq!(std::env::var_os("M1_RESULTS"), Some(dir));
        distributed_build(&comm);
        return;
    }
    // Only the one-rank subprocess started by m1_cost_model requests
    // this filter. Setting M1_RESULTS alone still runs the full suite.
    if comm.size() == 1
        && let Some(dir) = std::env::var_os("TETRALEAF_A1_ONLY")
    {
        assert_eq!(std::env::var_os("M1_RESULTS"), Some(dir));
        check_level_counts("sphere", &sphere_scenario(), &comm);
        check_level_counts("cube", &scenarios()[1], &comm);
        return;
    }
    let start = Instant::now();
    // At opt-level 0 (`tetraleaf_unoptimized`) the scenarios marked `debug: false` are left to
    // the optimised runs (CI's and Kathleen's at opt-level 1), each named.
    let unoptimized = cfg!(tetraleaf_unoptimized);
    for scenario in scenarios() {
        if unoptimized && !scenario.debug {
            if comm.rank() == 0 {
                println!(
                    "{}: left to the optimised runs (this build is opt-level 0)",
                    scenario.name
                );
            }
            continue;
        }
        check(&scenario, &comm);
    }
    // The P2P kernels: complex k with complex charges and gradients, real k with real
    // charges and separate targets.
    check_kernels(&scenarios()[0], &comm);
    check_kernels(&scenarios()[2], &comm);
    // The batched P2M and L2P (CH4.9a2b, CH4.9b2): every scenario (complex k with complex charges, real k with
    // complex and with real charges), and complex k with real charges.
    for scenario in scenarios()
        .iter()
        .filter(|s| !unoptimized || s.debug)
        .chain(&resolving_scenarios()[1..2])
    {
        check_leaf_kernel(scenario, &comm);
    }
    // The empty-box rule (CH4.0d1): the sphere under the leaf rule and the clusters with
    // separate targets (boxes with sources and no target, and the reverse).
    let sphere = check_empty_boxes(&sphere_scenario(), &comm);
    check(&sphere_scenario(), &comm);
    let clusters = check_empty_boxes(&scenarios()[2], &comm);
    assert!(
        sphere[0] > 0 && sphere[1] > 0 && clusters[0] > 0 && clusters[1] > 0,
        "the empty-box rule left out nothing: sphere {sphere:?}, clusters {clusters:?}"
    );
    // The leaf size and c_leaf (CH4.0d3): the sphere under the leaf rule.
    check_leaf_sizes(&sphere_scenario(), &comm);
    // The library's defaults (CH4.0d3): a tolerance and named degrees.
    check_defaults(&sphere_scenario(), &comm);
    check_defaults(&scenarios()[2], &comm);
    // f32 (Helmholtz CH7.7): real k (the sphere; the clusters at p = 8, real charges), complex k
    // (rank 0 empty), Yukawa, and real and complex k at f32's floor.
    let floor = |scenario: Scenario, name| Scenario {
        name,
        degrees: Degrees::Tolerance(F32_MIN_TOLERANCE),
        bound: ERROR_FACTOR * F32_MIN_TOLERANCE,
        ..scenario
    };
    for scenario in [
        sphere_scenario(),
        scenarios().swap_remove(2),
        scenarios().swap_remove(0),
        yukawa_scenarios().swap_remove(0),
        floor(
            sphere_scenario(),
            "sphere, kD = 30, ε = 1e-4, complex charges, gradients",
        ),
        floor(
            scenarios().swap_remove(0),
            "cube, kD = 20 + 2i, ε = 1e-4, complex charges, gradients, rank 0 empty",
        ),
    ] {
        check_f32(&scenario, &comm);
    }
    // `check`'s guarantees under the library's defaults, only the tree named (review 2026-12-08,
    // T10; group H): complex k with rank 0 empty (real k's are `check_defaults`').
    check_shipped(&scenarios()[0], &comm);
    // Two vectors of complex and of real charges.
    check_vectors(&scenarios()[1], &comm);
    check_vectors(&scenarios()[2], &comm);
    check_real_charges(&scenarios()[2], &comm);
    check_real_charges(&scenarios()[3], &comm);
    // Complex k's pruning (CH5.1a): the rule at θ_D = 1 and the library's default.
    check_pruning(&complex_pruning_scenario(), &comm);
    check_complex_pruning_default(&complex_pruning_scenario(), &comm);
    // The multipole exchange's routing by node (CHA.7b): a cube and the sphere.
    check_routing(&scenarios()[1], &comm);
    check_routing(&sphere_scenario(), &comm);
    // The replicated top's byte cap (CH8.1b): a cube and the sphere.
    check_top_cap(&scenarios()[1], &comm);
    check_top_cap(&sphere_scenario(), &comm);
    // The pool's cap by the points (CH4.7a): a cube and the sphere.
    check_thread_cap(&scenarios()[1], &comm);
    check_thread_cap(&sphere_scenario(), &comm);
    check_work_cap(&scenarios()[1], &comm);
    check_work_cap(&sphere_scenario(), &comm);
    // The one-leaf build (CH4.7b2d2): complex k (rank 0 empty), real k, real k with separate targets,
    // Yukawa; at kD ≤ 2, where the leaf rule leaves the domain one box.
    let one_leaf = [
        Scenario {
            name: "cube, kD = 2 + 0.5i, ε = 1e-3, complex charges, gradients, rank 0 empty",
            k: (2.0, 0.5),
            ..scenarios().swap_remove(0)
        },
        scenarios().swap_remove(1),
        Scenario {
            name: "clusters, kD = 2, p = 8, real charges, separate targets",
            k: (2.0, 0.0),
            ..scenarios().swap_remove(2)
        },
        yukawa_scenarios().swap_remove(0),
    ];
    for scenario in &one_leaf {
        check_one_leaf(scenario, &comm);
    }
    // The multipole exchange's buffers (CH8.8): a cube and the sphere.
    check_multipole_buffers(&scenarios()[1], &comm);
    check_multipole_buffers(&sphere_scenario(), &comm);
    // The assigned `Global` locals (CH8.6b), `ROUTING_LEAF_POINTS` per leaf (so that the blocks lie deep
    // enough to leave shared ancestors of level ≥ 2): complex k (rank 0 empty), real k on the cube and
    // blob with the near rules (the library's) and with the work-weighted cut (Rotation, x86's constants:
    // it moves blocks on several ranks), Yukawa with the near rules. The rule sharing `VAfterPlan`'s
    // second plan is `helmholtz_near`'s, under `YukawaVPrice::Chosen`'s `helmholtz_yukawa`'s.
    let leaves = |builder: HelmholtzFmmBuilder| builder.max_points_per_leaf(ROUTING_LEAF_POINTS);
    let near = |scenario: &Scenario| {
        leaves(default_builder(scenario))
            .tune(|t| t.near_v(VNear::CostModel).near_wx(WxNear::CostModel))
    };
    let blob = &blob_scenario();
    let yukawa = &yukawa_scenarios()[1];
    let several = comm.size() > 1;
    let mut assigned = (0, 0);
    for (label, scenario, builder, reaches) in [
        (
            "default_builder",
            &scenarios()[0],
            leaves(default_builder(&scenarios()[0])),
            None,
        ),
        ("the near rules", blob, near(blob), None),
        (
            "the work-weighted cut",
            blob,
            leaves(default_builder(blob))
                .m2l(HelmholtzM2l::Rotation)
                .tune(|t| t.work_cut(true).cost_model(HELMHOLTZ_COSTS_X86)),
            several.then_some(Reached::Recut),
        ),
        ("the near rules", yukawa, near(yukawa), None),
    ] {
        let got = check_global_locals(label, scenario, builder, &comm);
        if let Some(reached) = reaches {
            assert!(
                got.reached(reached),
                "{}, the assigned locals, {label}: {reached:?} not reached ({got:?})",
                scenario.name
            );
        }
        assigned = (assigned.0 + got.left, assigned.1 + got.sent);
    }
    if (4..=8).contains(&comm.size()) {
        assert!(
            assigned.0 > 0 && assigned.1 > 0,
            "the assigned locals left no box or copied no local on {} ranks: {assigned:?}",
            comm.size()
        );
    }
    // The translations from the first far level alone (Helmholtz CH8.3): the coarse levels of a
    // tree in a corner of its domain hold no V pair (first far level above 2), and complex k's
    // pruning leaves out more.
    let (_, cornered) = check_translations(&scenarios()[1], false, 0.2, &comm);
    assert!(
        cornered > 2,
        "the cornered tree's first far level {cornered}"
    );
    check_translations(&scenarios()[1], false, 1.0, &comm);
    check_translations(&sphere_scenario(), true, 1.0, &comm);
    check_translations(&scenarios()[2], true, 1.0, &comm);
    let (from, _) = check_translations(&complex_pruning_scenario(), true, 1.0, &comm);
    assert!(from > 2, "complex k's pruned levels: from level {from}");
    // The work counts per level and kind (CHA.7d1): the sphere and a cube.
    check_level_counts("sphere", &sphere_scenario(), &comm);
    check_level_counts("cube", &scenarios()[1], &comm);
    // The work-weighted cut (CHA.7e2): the cube and blob.
    let recut = check_work_cut(&blob_scenario(), &comm);
    if comm.rank() == 0 {
        println!(
            "the work-weighted cut moved blocks on {} ranks: {recut}",
            comm.size()
        );
    }
    // What a rank holds per level (CH8.1a): the sphere and the cube and blob.
    let form = check_level_memory(&sphere_scenario(), &comm);
    let form = check_level_memory(&blob_scenario(), &comm) || form;
    assert!(form, "no level of check_level_memory ran the diagonal form");
    check_errors(&comm);
    // Dipoles (CH9.0b1), within the charges' bounds: complex k with complex moments (rank 0 empty)
    // and at degree 8, real k with real moments (the clusters, separate targets: W and X lists),
    // real k with complex moments, Yukawa with real (rank 0 empty) and complex moments (the
    // clusters, separate targets); the defaults on complex, real and imaginary k;
    // PlaneWaveRaise::M2l; the errors.
    for (scenario, bound) in [
        (&scenarios()[0], ERROR_FACTOR * 1e-3),
        (&scenarios()[3], P8_BOUND),
        (&scenarios()[2], P8_BOUND),
        // Real k with real moments and gradients (the real multipole's ∇φ).
        (
            &Scenario {
                name: "clusters, kD = 20, p = 8, real charges, separate targets, gradients",
                gradients: true,
                ..scenarios()[2].clone()
            },
            P8_BOUND,
        ),
        (&scenarios()[1], ERROR_FACTOR * 1e-3),
        (&yukawa_scenarios()[0], ERROR_FACTOR * 1e-3),
        (&yukawa_scenarios()[1], ERROR_FACTOR * 1e-6),
    ] {
        check_dipoles(scenario, bound, &comm);
    }
    // The dipoles' P2P kernels against the reference's (CH9.0c2a): complex k with complex moments,
    // real k with real moments and gradients, Yukawa with real and with complex moments (its second
    // column).
    check_dipole_kernels(&scenarios()[0], ERROR_FACTOR * 1e-3, &comm);
    check_dipole_kernels(
        &Scenario {
            name: "clusters, kD = 20, p = 8, real charges, separate targets, gradients",
            gradients: true,
            ..scenarios()[2].clone()
        },
        P8_BOUND,
        &comm,
    );
    check_dipole_kernels(&yukawa_scenarios()[0], ERROR_FACTOR * 1e-3, &comm);
    check_dipole_kernels(&yukawa_scenarios()[1], ERROR_FACTOR * 1e-6, &comm);
    // The batched dipole P2M and P2L against the reference's per point (CH9.0c3): complex k with
    // complex moments, real k with real moments and gradients (one plane), Yukawa with real and with
    // complex moments; P2L rows on each clusters scenario (real k, damped complex k, Yukawa).
    check_dipole_leaves(&scenarios()[0], &comm);
    check_dipole_leaves(&yukawa_scenarios()[0], &comm);
    for scenario in [
        Scenario {
            name: "clusters, kD = 20, p = 8, real charges, separate targets, gradients",
            gradients: true,
            ..scenarios()[2].clone()
        },
        Scenario {
            name: "clusters, kD = 20 + 2i, p = 8, complex charges, separate targets, gradients",
            k: (20.0, 2.0),
            charges: ChargeKind::Complex,
            gradients: true,
            ..scenarios()[2].clone()
        },
        yukawa_scenarios()[1].clone(),
    ] {
        let p2l = check_dipole_leaves(&scenario, &comm);
        assert!(p2l > 0, "{}: no P2L row", scenario.name);
    }
    check_dipole_defaults(&scenarios()[0], ERROR_FACTOR * 1e-3, &comm);
    check_dipole_defaults(&sphere_scenario(), ERROR_FACTOR * 1e-3, &comm);
    check_dipole_defaults(&yukawa_scenarios()[1], ERROR_FACTOR * 1e-6, &comm);
    check_dipole_raise(&resolving_scenarios()[3], ERROR_FACTOR * 1e-8, &comm);
    check_dipole_errors(&scenarios()[1], &comm);
    check_dipole_errors(&yukawa_scenarios()[0], &comm);
    if comm.rank() == 0 {
        println!(
            "helmholtz_fmm on {} ranks: {:.1?}",
            comm.size(),
            start.elapsed()
        );
    }
}
