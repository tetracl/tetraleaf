//! The accuracy harness of the Helmholtz FMM (Helmholtz CH3.1c,
//! `tetraleaf_validate::helmholtz_accuracy`) on small cases: the checksum independent of the
//! partition and sensitive to one bit, the blocks a partition, the sharded oracle the
//! unsharded one bit for bit at any thread count, and the FMM within ε of the oracle with
//! the same checksum at 1 and 2 threads and, on several ranks, on one rank. A smoke run of
//! the calibration's plateau scan (Helmholtz CH3.3, `tetraleaf_validate::helmholtz_calibration`):
//! the errors fall with the degree, the smallest degree at ε/2 meets it, and the default
//! rule's degrees are at most S7's at the levels' circumradii. The FMM3D comparison's
//! measures (Helmholtz CH3.6, `tetraleaf_validate::helmholtz_fmm3d`) on a stand-in for FMM3D,
//! the direct sum at every point in the driver's files: its sampled errors zero, our
//! FMM's full-target error its error at the samples (which are every point), the same on
//! one rank and on several. The M2L rule per level (Helmholtz CH3.2d): `Auto` at a named
//! crossover reported in the row, within ε at 1 and 2 threads and on one rank; below every
//! degree Rotation's checksum, above every degree Batched on every level with tables (the
//! term of the levels' V lists off, Helmholtz CH4.0; with it on, reported, and the levels'
//! boxes, estimate and visits consistent with their pairs). The
//! exponential M2L (Helmholtz CH6.1e): under the precision rule within
//! [`PLANE_WAVE_RATIO`] of Rotation's errors on small cases of CH3.1c's matrix, each level's
//! precision in the row, within ε at 1 and 2 threads and on one rank, and Rotation's output
//! below the rule's tolerance. Yukawa (Helmholtz CH2.1b) through `check_fmm` on W1's sphere at a
//! fixed N and on W4's Plummer sphere. The table store (Helmholtz CH2.2a): a sweep of two
//! octaves sharing one store, each row the storeless row's checksum, the second's levels below
//! the new coarse one taken from the store.
//!
//! The pruning of Yukawa's coarse levels (Helmholtz CH2.3c): `Case::pruning` and the rows'
//! levels pruned, the multipoles read from other ranks by level, `check_fmm` with a threshold, the
//! library's default, and real k unchanged.
//!
//! What a rank holds per level (Helmholtz CH8.1a, `Row::rank_memory`): `check_top`.
//!
//! One test initialises MPI (at `Funneled`); it passes on any number of ranks, each check
//! on every rank or on none.

use std::time::Duration;

use mpi::Threading;
use mpi::topology::SimpleCommunicator;
use mpi::traits::Communicator;
use tetraleaf_exec::cost::M2lUnit;
use tetraleaf_exec::fmm::{FmmError, MultipoleRouting, OperatorKind, SettingsError};
use tetraleaf_exec::helmholtz::rules::{
    DEFAULT_C_LEAF, DEFAULT_DIAGONAL_BUILD, DEFAULT_DIAGONAL_DAMPING, TOP_NODE_BYTES, V_COSTS_NEON,
    auto_m2l_mul_add, dipole_prices_for, s7_degree, v_costs, v_costs_for, wx_costs, wx_costs_for,
    wx_crossovers,
};
use tetraleaf_exec::helmholtz::{
    ChargeKind, Charges, DampingFactor, Degrees, Densities, DipolePricing, Dipoles,
    GlobalAssignment, GlobalLocalsReport, HelmholtzDiagonal, HelmholtzFmmBuilder,
    HelmholtzFmmError, HelmholtzM2l, HelmholtzPhiStep, HelmholtzSources, LevelShape, M2lOverride,
    MultipoleBuffers, NodeTables, Output, OverrideM2l, PlaneWavePrecision, PlaneWaveRaise,
    PlaneWaveSplit, RcrSplit, SourceType, TableStores, TopBytes, TopCap, TransferBuild, VAfterPlan,
    VNear, VRaisedPrice, Wavenumber, WavenumberKind, WxNear, YukawaVPrice,
};
use tetraleaf_exec::operator::Isa;
use tetraleaf_tables::helmholtz::plane_wave::merge::{plane_wave_degree, precision_for_tolerance};
use tetraleaf_tables::helmholtz::plane_wave::quadrature::RHO_MAX;
use tetraleaf_validate::fmm_accuracy::Distribution;
use tetraleaf_validate::helmholtz_accuracy::{
    BUILD_PARTS, Case, DIPOLE_SEED_OFFSET, Density, FORM_COSTS, Moments, Oracle,
    PLANE_WAVE_DIRECTION, Problem, RCR_COSTS, RankWork, Row, TableFamily, checksum, complex_k,
    peak_resident, reduce_checksum, reset_peak_resident, run, run_output, sweep_crossovers,
};
use tetraleaf_validate::helmholtz_boxes::{Errors, Reference, box_sample};
use tetraleaf_validate::helmholtz_calibration::Curve;
use tetraleaf_validate::helmholtz_fmm3d::{
    DIPOLE_PROBLEM_MAGIC, Grid, PROBLEM_MAGIC, VECTORS_PROBLEM_MAGIC, Values, crosscheck,
    crosscheck_values, full_bytes, parse_full, parse_full_vectors, parse_sampled,
    parse_sampled_vectors, problem_bytes, sample_errors, sample_errors_all, sampled_bytes,
    vectors_full_bytes, vectors_problem_bytes, vectors_sampled_bytes,
};
use tetraleaf_validate::helmholtz_workloads::{SEED, Workload};
use tetraleaf_validate::{SplitMix64, points};

/// An output of `n` targets, 2 complex vectors with gradients, filled with random values.
fn random_output(n: usize, rng: &mut SplitMix64) -> Output<f64> {
    let densities = Densities::new(WavenumberKind::Real, ChargeKind::Complex, 2);
    let mut output = Output::new(&densities, n, true);
    for v in &mut output.potential {
        *v = rng.range(-1.0, 1.0);
    }
    for g in output.gradient.as_mut().expect("gradients") {
        *g = [
            rng.range(-1.0, 1.0),
            rng.range(-1.0, 1.0),
            rng.range(-1.0, 1.0),
        ];
    }
    output
}

/// Targets `range` of `output` as an output of their own.
fn part(output: &Output<f64>, range: std::ops::Range<usize>) -> Output<f64> {
    let densities = Densities::new(WavenumberKind::Real, ChargeKind::Complex, 2);
    let n = output.ntargets();
    let mut part = Output::new(&densities, range.len(), true);
    let columns = output.potential.len() / n;
    for o in 0..columns {
        let (from, to) = (o * n, o * range.len());
        part.potential[to..to + range.len()]
            .copy_from_slice(&output.potential[from + range.start..from + range.end]);
        part.gradient.as_mut().expect("gradients")[to..to + range.len()].copy_from_slice(
            &output.gradient.as_ref().expect("gradients")[from + range.start..from + range.end],
        );
    }
    part
}

/// The checksum, the blocks and the oracle (no FMM).
fn check_harness(world: &SimpleCommunicator) {
    let mut rng = SplitMix64::new(11);
    let output = random_output(37, &mut rng);
    let whole = checksum(&output, 0);
    let split =
        checksum(&part(&output, 0..20), 0).wrapping_add(checksum(&part(&output, 20..37), 20));
    assert_eq!(split, whole, "the checksum depends on the partition");
    // The same values at shifted positions, and one changed bit, change it.
    assert_ne!(checksum(&output, 1), whole);
    let mut changed = output.clone();
    changed.gradient.as_mut().expect("gradients")[40][2] =
        f64::from_bits(changed.gradient.as_ref().expect("gradients")[40][2].to_bits() ^ 1);
    assert_ne!(checksum(&changed, 0), whole);

    let case = case(
        Workload::W4 {
            distribution: Distribution::Plummer,
            n: 500,
        },
        (10.0, 2.0),
        Degrees::Tolerance(1e-3),
    );
    let problem = Problem::new(&case);
    assert_eq!(problem.sample.len(), 500, "at most N samples");
    let mut sorted = problem.sample.clone();
    sorted.sort_unstable();
    sorted.dedup();
    assert_eq!(sorted.len(), 500, "distinct samples");
    for size in [1, 3, 7] {
        let blocks: Vec<_> = (0..size).map(|r| problem.block(r, size)).collect();
        assert_eq!(blocks[0].start, 0);
        assert_eq!(blocks[size - 1].end, 500);
        for pair in blocks.windows(2) {
            assert_eq!(pair[0].end, pair[1].start);
            assert!(pair[0].len().abs_diff(pair[1].len()) <= 1);
        }
    }
    let k = complex_k(&case);
    let all: Vec<usize> = (0..problem.sample.len()).collect();
    let serial = Oracle::of_samples(k, &problem, &all, true, 1);
    assert_eq!(Oracle::of_samples(k, &problem, &all, true, 3), serial);
    assert_eq!(Oracle::sharded(k, &problem, true, 2, world), serial);
}

/// `Case::new` on the tree before Helmholtz CH4.0d3's defaults (64 points per leaf, D11's
/// c_leaf), on which these checks were written; `check_leaves` checks the library's.
fn case(workload: Workload, k: (f64, f64), degrees: Degrees) -> Case {
    Case {
        max_points_per_leaf: Some(64),
        c_leaf: Some(tetraleaf_exec::helmholtz::rules::D11_C_LEAF),
        ..Case::new(workload, k, degrees)
    }
}

/// The per-level columns of a row (Helmholtz CH6.2b): an entry per level, no V pairs on
/// levels 0 and 1, no M2L time on level 0 (the downward pass calls M2L from level 1), a
/// time on every level with V pairs; the exponential M2L's two passes (Helmholtz CH6.2d)
/// timed on every level with waves and V pairs, each within the level's M2L time, and zero
/// on the others.
fn check_levels(row: &Row) {
    assert_eq!(row.m2l_seconds.len(), row.levels);
    assert_eq!(row.plane_wave_seconds.len(), row.levels);
    assert_eq!(row.plane_wave_parts.len(), row.levels);
    for (l, &[waves, parents]) in row.plane_wave_seconds.iter().enumerate() {
        let [busy, shifts, children, conversions] = row.plane_wave_parts[l];
        if row.plane_wave[l].is_some() && row.v_pairs[l] > 0 {
            assert!(
                waves > 0.0 && parents > 0.0,
                "level {l}: passes {waves} s, {parents} s"
            );
            // The parts (CH6.2f), each rank's within its busy time, the slowest of each.
            assert!(
                busy > 0.0 && conversions > 0.0 && shifts.max(children).max(conversions) <= busy,
                "level {l}: parts {:?}",
                row.plane_wave_parts[l]
            );
            assert!(
                waves <= row.m2l_seconds[l] && parents <= row.m2l_seconds[l],
                "level {l}: passes {waves} s, {parents} s within {} s",
                row.m2l_seconds[l]
            );
        } else {
            assert_eq!(
                [waves, parents],
                [0.0, 0.0],
                "level {l}: no merge and shift"
            );
            assert_eq!(row.plane_wave_parts[l], [0.0; 4], "level {l}: no parts");
        }
    }
    assert_eq!(row.v_pairs.len(), row.levels);
    assert_eq!(&row.v_pairs[..2], &[0, 0], "no V pairs on levels 0 and 1");
    // The diagonal form's scratch (Helmholtz CH4.1b): targets with a V row and their sources
    // on a level with V pairs, a source per pair at most, every rank within its budget on
    // these small trees, all of a rank's targets in one chunk.
    assert_eq!(row.signature_scratch.len(), row.levels);
    for (l, s) in row.signature_scratch.iter().enumerate() {
        if row.v_pairs[l] == 0 {
            assert_eq!((s.targets, s.sources, s.bytes), (0, 0, 0), "level {l}");
            continue;
        }
        assert!(
            s.targets > 0 && s.targets <= row.v_targets[l],
            "level {l}: {s:?}"
        );
        assert!(
            s.sources > 0 && s.sources <= row.v_pairs[l],
            "level {l}: {s:?}"
        );
        assert_eq!(s.over_budget, 0, "level {l}: {s:?}");
        assert!(
            s.source_bytes < s.bytes && s.bytes <= s.budget,
            "level {l}: {s:?}"
        );
        assert!(s.chunk > 0 && s.chunk <= s.targets, "level {l}: {s:?}");
        assert_eq!(s.chunks, 1, "level {l}: {s:?}");
    }
    // The shapes (Helmholtz CH4.0): a box per target, a visit for at most 64 pairs (a block
    // of 64 targets) and at least one pair, m̂ from the shape.
    assert_eq!(row.v_targets.len(), row.levels);
    assert_eq!(row.block_visits.len(), row.levels);
    assert_eq!(row.batched_columns.len(), row.levels);
    assert_eq!(row.v_targets[0], 1, "the root");
    for l in 0..row.levels {
        let (pairs, visits) = (row.v_pairs[l], row.block_visits[l]);
        assert!(
            visits <= pairs && pairs <= 64 * visits,
            "level {l}: {pairs} pairs in {visits} visits"
        );
        assert!(
            pairs <= 189 * row.v_targets[l],
            "level {l}: V rows of at most 189"
        );
        assert_eq!(
            row.batched_columns[l],
            LevelShape {
                pairs: pairs as u64,
                targets: row.v_targets[l] as u64
            }
            .batched_columns()
        );
    }
    assert_eq!(row.m2l_seconds[0], 0.0, "no M2L on level 0");
    assert!(
        row.v_pairs.iter().any(|&n| n > 0),
        "V pairs: {:?}",
        row.v_pairs
    );
    for (l, (&seconds, &pairs)) in row.m2l_seconds.iter().zip(&row.v_pairs).enumerate() {
        // A pruned level (Helmholtz CH2.3c) keeps its plan's V pairs and does no M2L.
        assert!(
            pairs == 0 || seconds > 0.0 || l < row.pruned_levels,
            "level {l}: {pairs} V pairs in {seconds} s"
        );
    }
}

/// The FMM within ε, at 1 and 2 threads with one checksum, and on several ranks the
/// checksum of one rank; the per-level columns, the same V pairs on one rank, and two
/// evaluations of one build the same checksum.
fn check_fmm(world: &SimpleCommunicator, case: &Case) {
    let problem = Problem::new(case);
    let oracle = Oracle::sharded(complex_k(case), &problem, case.gradients, 2, world);
    let rows: Vec<_> = [1, 2]
        .into_iter()
        .map(|threads| run(case, &problem, &oracle, threads, world).expect("the FMM runs"))
        .collect();
    let Degrees::Tolerance(eps) = case.degrees else {
        panic!("a tolerance")
    };
    for row in &rows {
        for (v, errors) in row.errors.iter().enumerate() {
            assert!(
                errors[0] <= eps && errors[1] <= eps,
                "{:?} k = {:?}, vector {v}: errors {errors:?} above ε = {eps}",
                case.workload,
                case.k,
            );
        }
        assert_eq!(row.errors.len(), case.vectors + 1);
        check_levels(row);
        assert_eq!(row.first_evaluate, row.evaluate, "one evaluation");
    }
    assert_eq!(
        rows[0].checksum, rows[1].checksum,
        "threads change the output"
    );
    let twice = Case {
        evaluations: 2,
        ..case.clone()
    };
    let row = run(&twice, &problem, &oracle, 1, world).expect("the FMM runs");
    assert_eq!(row.checksum, rows[0].checksum, "the second evaluation");
    assert_eq!(row.errors, rows[0].errors);
    assert!(row.first_evaluate > 0.0);
    check_levels(&row);
    if world.size() > 1 {
        let one = SimpleCommunicator::self_comm();
        let row = run(case, &problem, &oracle, 1, &one).expect("the one-rank FMM runs");
        assert_eq!(row.checksum, rows[0].checksum, "ranks change the output");
        assert_eq!(row.v_pairs, rows[0].v_pairs, "the V pairs of one rank");
        // The same output; the error sums are reduced in another order (relative 1e-12).
        for (one, many) in row.errors.iter().zip(&rows[0].errors) {
            for (a, b) in one.iter().zip(many) {
                assert!(
                    (a - b).abs() <= 1e-12 * a.abs(),
                    "errors {one:?} and {many:?}"
                );
            }
        }
    }
}

/// Auto on W1 at kD = 10: at a crossover below every degree the row reports it and the
/// output is Rotation's bit for bit (the checksum); above every degree every level with M2L
/// runs Batched; at either, `check_fmm`'s checks. With the exponential M2L (Helmholtz
/// CH6.2h) from degree 0 and no Batched level, the exponential M2L's checksum, the agreed
/// degree reported and the errors within [`PLANE_WAVE_RATIO`] of Rotation's; off, none.
fn check_auto(world: &SimpleCommunicator) {
    let mut case = case(Workload::W1, (10.0, 0.0), Degrees::Tolerance(1e-3));
    let problem = Problem::new(&case);
    let oracle = Oracle::sharded(complex_k(&case), &problem, case.gradients, 2, world);
    let rotation = run(&case, &problem, &oracle, 1, world).expect("the FMM runs");
    assert_eq!(rotation.m2l_max_degree, None);
    let smallest = rotation.degrees[2..]
        .iter()
        .min()
        .copied()
        .expect("levels with M2L");
    case.m2l = HelmholtzM2l::Auto;
    // CH3.2d's rule: the exponential M2L, the default since D8, named off (with it below).
    assert!(case.auto_plane_wave);
    case.auto_plane_wave = false;
    // And without the term of the levels' V lists (Helmholtz CH4.0), so that every level
    // runs Batched above every degree; with it, below.
    assert!(case.batched_term);
    case.batched_term = false;
    case.m2l_max_degree = Some(smallest - 1);
    let below = run(&case, &problem, &oracle, 1, world).expect("the FMM runs");
    assert_eq!(below.m2l, HelmholtzM2l::Auto);
    assert_eq!(below.m2l_max_degree, Some(smallest - 1));
    assert!(!below.dense_levels.contains(&true));
    assert_eq!(below.checksum, rotation.checksum, "Auto below every degree");
    check_fmm(world, &case);
    case.m2l_max_degree = Some(usize::MAX);
    let every = run(&case, &problem, &oracle, 1, world).expect("the FMM runs");
    assert!(every.dense_levels[2..].iter().all(|&on| on));
    assert_eq!(every.m2l_mul_add, auto_m2l_mul_add(Isa::detect()));
    check_fmm(world, &case);
    // Above every degree: Batched in Auto's mode, bit for bit.
    let mut batched = case.clone();
    (batched.m2l, batched.m2l_mul_add, batched.m2l_max_degree) =
        (HelmholtzM2l::Batched, Some(every.m2l_mul_add), None);
    let fused = run(&batched, &problem, &oracle, 1, world).expect("the FMM runs");
    assert_eq!(every.checksum, fused.checksum, "Auto above every degree");
    assert_eq!(every.m2l_plane_wave_min_degree, None, "off");
    assert!(!every.batched_term);
    // The term on: reported, and at a named block width and two threads the same output.
    let mut term = case.clone();
    term.batched_term = true;
    let on = run(&term, &problem, &oracle, 1, world).expect("the FMM runs");
    assert!(on.batched_term);
    term.m2l_block_targets = Some(3);
    let narrow = run(&term, &problem, &oracle, 2, world).expect("the FMM runs");
    assert_eq!(narrow.m2l_block_targets, Some(3));
    assert_eq!(narrow.checksum, on.checksum, "blocks of 3 at 2 threads");
    // With waves from degree 0 and no Batched level: PlaneWave's output.
    let mut plane_wave = case.clone();
    (plane_wave.m2l, plane_wave.m2l_max_degree) = (HelmholtzM2l::PlaneWave, None);
    let plane_wave = run(&plane_wave, &problem, &oracle, 1, world).expect("the FMM runs");
    let mut waves = case.clone();
    waves.m2l_max_degree = Some(0);
    waves.auto_plane_wave = true;
    waves.m2l_plane_wave_min_degree = Some(0);
    let row = run(&waves, &problem, &oracle, 1, world).expect("the FMM runs");
    assert_eq!(row.m2l_plane_wave_min_degree, Some(0));
    assert_eq!(row.plane_wave, plane_wave.plane_wave);
    assert!(row.plane_wave.iter().any(Option::is_some));
    assert_eq!(row.checksum, plane_wave.checksum, "Auto with every wave");
    check_levels(&row);
    let ([phi, grad], [rotation_phi, rotation_grad]) = (
        *row.errors.last().expect("errors"),
        *rotation.errors.last().expect("errors"),
    );
    assert!(
        phi <= PLANE_WAVE_RATIO * rotation_phi && grad <= PLANE_WAVE_RATIO * rotation_grad,
        "Auto with waves: {phi:e}, {grad:e} against Rotation's {rotation_phi:e}, \
         {rotation_grad:e}"
    );
    // The sweep's crossovers: every choice once, from every level to none.
    let sweep = sweep_crossovers(&rotation.degrees);
    assert_eq!(sweep.first(), Some(&usize::MAX));
    assert_eq!(sweep.last(), Some(&(smallest - 1)));
    assert_eq!(
        sweep_crossovers(&[0, 0, 30, 18, 11, 7]),
        [usize::MAX, 18, 11, 7, 6]
    );
    assert_eq!(sweep_crossovers(&[0, 0, 15, 15, 15]), [usize::MAX, 14]);
    assert_eq!(sweep_crossovers(&[0, 0, 12, 16, 8]), [usize::MAX, 12, 8, 7]);
    assert_eq!(sweep_crossovers(&[0, 0, 0]), [usize::MAX]);
    assert!(sweep_crossovers(&[0, 0]).is_empty());
}

/// The largest ratio of the exponential M2L's errors to Rotation's under the precision rule
/// (CH6.1's acceptance, "within about 1.1× Rotation's").
const PLANE_WAVE_RATIO: f64 = 1.1;

/// The exponential M2L under the precision rule on small cases of CH3.1c's matrix (W1 at
/// kD = 10 at ε = 10⁻³, 10⁻⁶ and 10⁻⁸; W4's clusters at N = 2,000, complex k, real
/// charges, ε = 10⁻³): φ and ∇φ within [`PLANE_WAVE_RATIO`] of Rotation's errors, the row's
/// precisions the rule's (`precision_for_tolerance` of ε on every level with waves), and
/// named precisions as named; at ε = 10⁻⁶ also `check_fmm`'s checks. At ε = 10⁻⁸ the rule
/// takes iprec 3 at the resolving degree (Helmholtz CH6.1g): each level with waves at
/// max(p_l, 32), the others at Rotation's degrees, the translations at Rotation's (the
/// default `PlaneWaveRaise::Rule`, `Leaves` there; Helmholtz CH6.1h); `Level` within
/// [`PLANE_WAVE_RATIO`] of Rotation's errors, `M2l` printed. The counts' reach (Helmholtz CH6.2e): the corner's by default, with waves exactly on the
/// levels with a precision; at reach 4 at most the corner's waves per level and fewer in all,
/// and on W1 within [`PLANE_WAVE_RATIO`] of Rotation's errors. The split by child
/// (Helmholtz CH6.2f) at 2 threads the default's checksum.
fn check_plane_wave(world: &SimpleCommunicator) {
    let clusters = Workload::W4 {
        distribution: Distribution::Clusters,
        n: 2000,
    };
    for (workload, k, eps) in [
        (Workload::W1, (10.0, 0.0), 1e-3),
        (Workload::W1, (10.0, 0.0), 1e-6),
        (Workload::W1, (10.0, 0.0), 1e-8),
        (clusters, (10.0, 1.0), 1e-3),
    ] {
        let mut case = case(workload, k, Degrees::Tolerance(eps));
        if let Workload::W4 { .. } = workload {
            case.charges = ChargeKind::Real;
        }
        let problem = Problem::new(&case);
        let oracle = Oracle::sharded(complex_k(&case), &problem, case.gradients, 2, world);
        let rotation = run(&case, &problem, &oracle, 1, world).expect("the FMM runs");
        assert!(rotation.plane_wave.iter().all(Option::is_none));
        case.m2l = HelmholtzM2l::PlaneWave;
        let row = run(&case, &problem, &oracle, 1, world).expect("the FMM runs");
        assert_eq!(row.m2l, HelmholtzM2l::PlaneWave);
        check_levels(&row);
        for (l, precision) in row.plane_wave.iter().enumerate() {
            assert_eq!(row.dense_levels[l], precision.is_some(), "level {l}");
        }
        let want = precision_for_tolerance(eps).expect("a precision at every ε of the list");
        for (l, precision) in row.plane_wave.iter().enumerate() {
            let degree = match precision {
                Some(_) => plane_wave_degree(rotation.degrees[l], eps),
                None => rotation.degrees[l],
            };
            assert_eq!(row.degrees[l], degree, "ε = {eps}, level {l}");
        }
        assert!(
            row.plane_wave.iter().any(Option::is_some),
            "{workload:?} at ε = {eps}: a level with waves, {:?}",
            row.plane_wave
        );
        assert!(
            row.plane_wave.iter().flatten().all(|&q| q == want),
            "{workload:?} at ε = {eps}: the rule's precision, {:?}",
            row.plane_wave
        );
        let (all, reference) = (row.errors.last().unwrap(), rotation.errors.last().unwrap());
        for j in 0..2 {
            assert!(
                all[j] <= PLANE_WAVE_RATIO * reference[j],
                "{workload:?} at ε = {eps}, precisions {:?}: errors {all:?} against \
                 Rotation's {reference:?}",
                row.plane_wave
            );
        }
        if eps == 1e-6 {
            check_fmm(world, &case);
        }
        // The counts' reach (Helmholtz CH6.2e): the corner's, the one left since CHA.5b removed
        // the setting; each level with waves has waves.
        assert_eq!(row.plane_wave_reach, RHO_MAX);
        for (l, &w) in row.plane_wave_waves.iter().enumerate() {
            assert_eq!(w > 0, row.plane_wave[l].is_some(), "level {l}");
        }
        // The split by child (CH6.2f): the default's output at 2 threads.
        assert_eq!(row.plane_wave_split, PlaneWaveSplit::Auto);
        case.plane_wave_split = Some(PlaneWaveSplit::Children);
        let children = run(&case, &problem, &oracle, 2, world).expect("the FMM runs");
        case.plane_wave_split = None;
        assert_eq!(children.plane_wave_split, PlaneWaveSplit::Children);
        assert_eq!(
            children.checksum, row.checksum,
            "{workload:?} at ε = {eps}: the split by child"
        );
        // The raised levels' translations at the degrees given (CH6.1h): the rule's form, and
        // each named one.
        assert_eq!(row.plane_wave_raise, PlaneWaveRaise::Rule);
        assert_eq!(row.translation_degrees, rotation.degrees);
        let resolved = PlaneWaveRaise::Rule.resolved(Some(eps));
        for raise in [
            PlaneWaveRaise::Level,
            PlaneWaveRaise::Leaves,
            PlaneWaveRaise::M2l,
        ] {
            if eps >= 1e-6 {
                break;
            }
            case.plane_wave_raise = Some(raise);
            let named = run(&case, &problem, &oracle, 1, world).expect("the FMM runs");
            case.plane_wave_raise = None;
            assert_eq!(named.plane_wave_raise, raise);
            assert_eq!(named.degrees, row.degrees);
            let translations = match raise {
                PlaneWaveRaise::Level => &row.degrees,
                _ => &rotation.degrees,
            };
            assert_eq!(&named.translation_degrees, translations);
            if raise == resolved {
                assert_eq!(named.checksum, row.checksum, "{raise:?}: the rule's form");
            }
            let all = named.errors.last().unwrap();
            println!(
                "{workload:?} at ε = {eps}, {raise:?}: errors {all:?}, Rotation's {reference:?}"
            );
            // M2l outside the rule's band (10⁻⁷ ≤ ε < 10⁻⁶) is not held to the ratio.
            if raise == PlaneWaveRaise::M2l && eps < 1e-7 {
                continue;
            }
            for j in 0..2 {
                assert!(
                    all[j] <= PLANE_WAVE_RATIO * reference[j],
                    "{workload:?} at ε = {eps}, raised by {raise:?}: errors {all:?} against \
                     Rotation's {reference:?}"
                );
            }
        }
        // Named: one precision on the finest level alone.
        let finest = row.levels - 1;
        let mut named = vec![None; row.levels];
        named[finest] = row.plane_wave[finest];
        case.plane_wave = PlaneWavePrecision::PerLevel(named.clone());
        let one = run(&case, &problem, &oracle, 1, world).expect("the FMM runs");
        assert_eq!(one.plane_wave, named);
    }
}

/// The plateau scan of the calibration on W1 at kD = 10: one degree p = 1..=8 on every
/// level ≥ 2, as the `helmholtz_calibrate` example runs it.
fn check_calibration_scan(world: &SimpleCommunicator) {
    let mut case = case(Workload::W1, (10.0, 0.0), Degrees::Tolerance(1e-3));
    let problem = Problem::new(&case);
    let oracle = Oracle::sharded(complex_k(&case), &problem, true, 2, world);
    let default = run(&case, &problem, &oracle, 2, world).expect("the FMM runs");
    // The circumradii are √3 r_l of the run's domain, halving per level.
    let k = Wavenumber::new(10.0, 0.0).unwrap();
    assert_eq!(default.circumradii.len(), default.levels);
    for l in 1..default.levels {
        assert_eq!(default.circumradii[l], default.circumradii[l - 1] / 2.0);
    }
    // The default rule never above S7's.
    for (l, &p) in default.degrees.iter().enumerate().skip(2) {
        assert!(
            p <= s7_degree(&k, default.circumradii[l], 1e-3),
            "level {l}: {p}"
        );
    }
    let mut curve = Curve::new(1);
    while curve.next_degree() <= 8 {
        let mut degrees = vec![curve.next_degree(); 64];
        degrees[..2].fill(0);
        case.degrees = Degrees::PerLevel(degrees);
        let row = run(&case, &problem, &oracle, 2, world).expect("the FMM runs");
        curve.push(*row.errors.last().unwrap());
    }
    let largest = |e: &[f64; 2]| e[0].max(e[1]);
    assert!(
        largest(&curve.errors[7]) < 1e-3 * largest(&curve.errors[0]),
        "{curve:?}"
    );
    let p = curve.smallest_degree(0.5e-3).expect("p ≤ 8 meets 5e-4");
    for e in &curve.errors[p - 1..] {
        assert!(largest(e) <= 0.5e-3, "{curve:?}");
    }
}

/// The FMM3D comparison's measures on W1 at kD = 10 with every point sampled, the
/// direct sum standing in for FMM3D's output (module documentation). Helmholtz CH2.5: the same
/// on Yukawa as CH2.5 runs it, W1's sphere at 2,000 points at κD = 30 (k = 30i) with real charges
/// under the library's defaults at 10⁻⁶, the problem file's charges real. Helmholtz CH5.3: complex k
/// as CH5.3 runs it, W1 at 2,000 points at 30 + 10i with the constant density under the library's
/// defaults at 10⁻⁶.
fn check_fmm3d_measures(world: &SimpleCommunicator) {
    let mut helmholtz = case(Workload::W1, (10.0, 0.0), Degrees::Tolerance(1e-3));
    helmholtz.samples = usize::MAX;
    fmm3d_measures(world, &helmholtz, 1e-3);
    let mut yukawa = Case::defaults(
        Workload::W1n { n: 2000 },
        (0.0, 30.0),
        Degrees::Tolerance(1e-6),
    );
    yukawa.charges = ChargeKind::Real;
    yukawa.samples = usize::MAX;
    let problem = Problem::new(&yukawa);
    assert!(problem.complex_charges(0).iter().all(|q| q.im == 0.0));
    let bytes = problem_bytes(&problem, 0, SEED);
    let charges = &bytes[bytes.len() - 16 * problem.len() - 8 * problem.sample.len()..];
    assert!(
        charges
            .as_chunks::<16>()
            .0
            .iter()
            .take(problem.len())
            .all(|q| q[8..] == 0.0f64.to_le_bytes()),
        "a real charge's imaginary part in the problem file is not 0"
    );
    fmm3d_measures(world, &yukawa, 1e-6);
    // Helmholtz CH5.3: complex k under the library's defaults (CH5.1b's complex degree term,
    // pruning by Im k), the constant density, complex charges.
    let mut damped = Case::defaults(
        Workload::W1n { n: 2000 },
        (30.0, 10.0),
        Degrees::Tolerance(1e-6),
    );
    damped.density = Density::Constant;
    damped.samples = usize::MAX;
    fmm3d_measures(world, &damped, 1e-6);
    fmm3d_vectors(world);
}

/// Helmholtz CH9.1a2a: the driver's files of several vectors and of potentials only, and the
/// errors over all vectors, against the one-vector files and [`sample_errors`].
fn fmm3d_vectors(world: &SimpleCommunicator) {
    let mut case = Case::defaults(
        Workload::W1n { n: 3000 },
        (10.0, 0.0),
        Degrees::Tolerance(1e-3),
    );
    case.vectors = 3;
    case.samples = 40;
    let problem = Problem::new(&case);
    let (n, s) = (problem.len(), problem.sample.len());

    // The problem file: the header, then the charges in FMM3D's (m, n) order.
    let bytes = vectors_problem_bytes(&problem, SEED);
    assert_eq!(&bytes[..8], VECTORS_PROBLEM_MAGIC);
    let word = |i: usize| i64::from_le_bytes(bytes[8 + 8 * i..16 + 8 * i].try_into().unwrap());
    assert_eq!(
        [word(0), word(1), word(2), word(3), word(4)],
        [n as i64, s as i64, 0, SEED as i64, 3]
    );
    assert_eq!(bytes.len(), 48 + 24 * n + 16 * 3 * n + 8 * s);
    let charges = &bytes[48 + 24 * n..48 + 24 * n + 48 * n];
    let float = |at: usize| f64::from_le_bytes(charges[at..at + 8].try_into().unwrap());
    for v in 0..3 {
        let want = problem.complex_charges(v);
        for j in [0, 1, n / 2, n - 1] {
            let at = 16 * (v + 3 * j);
            assert_eq!(
                (float(at).to_bits(), float(at + 8).to_bits()),
                (want[j].re.to_bits(), want[j].im.to_bits()),
                "vector {v}, point {j}"
            );
        }
    }

    // The outputs: the oracle's values written and read back, with and without gradients.
    let oracle = Oracle::sharded(complex_k(&case), &problem, true, 2, world);
    let exact: Vec<Values> = (0..3)
        .map(|v| Values {
            potential: oracle.potential[v].clone(),
            gradient: oracle.gradient[v].clone(),
        })
        .collect();
    let path = std::path::Path::new("stand-in");
    assert_eq!(
        parse_sampled_vectors(path, &vectors_sampled_bytes(&exact)).unwrap(),
        exact
    );
    assert_eq!(
        parse_full_vectors(path, &vectors_full_bytes(&exact)).unwrap(),
        exact
    );
    let potentials: Vec<Values> = exact
        .iter()
        .map(|v| Values {
            potential: v.potential.clone(),
            gradient: Vec::new(),
        })
        .collect();
    assert_eq!(
        parse_sampled_vectors(path, &vectors_sampled_bytes(&potentials)).unwrap(),
        potentials
    );
    assert_eq!(
        parse_full_vectors(path, &vectors_full_bytes(&potentials)).unwrap(),
        potentials
    );
    // The one-vector files read as one vector.
    assert_eq!(
        parse_sampled_vectors(path, &sampled_bytes(&exact[0])).unwrap(),
        vec![parse_sampled(path, &sampled_bytes(&exact[0])).unwrap()]
    );
    assert_eq!(
        parse_full_vectors(path, &full_bytes(&exact[1])).unwrap(),
        vec![exact[1].clone()]
    );
    // Refused: a short file, another magic, a header naming no gradients flag.
    let good = vectors_sampled_bytes(&exact);
    assert!(parse_sampled_vectors(path, &good[..good.len() - 8]).is_err());
    let mut other = good.clone();
    other[..8].copy_from_slice(b"NDFMMHX1");
    assert!(parse_sampled_vectors(path, &other).is_err());
    let mut flag = good.clone();
    flag[32..40].copy_from_slice(&3i64.to_le_bytes());
    assert!(parse_sampled_vectors(path, &flag).is_err());

    // The errors over all vectors: the summed squares of the vectors' own parts.
    let mut rng = SplitMix64::new(SEED ^ 0xC491_A2A0);
    let perturbed: Vec<Values> = exact
        .iter()
        .map(|v| {
            let mut jitter = |z: tetraleaf_math::Complex<f64>| {
                z * tetraleaf_math::Complex::new(1.0 + 1e-6 * rng.range(-1.0, 1.0), 0.0)
            };
            Values {
                potential: v.potential.iter().map(|&z| jitter(z)).collect(),
                gradient: v.gradient.iter().map(|g| g.map(&mut jitter)).collect(),
            }
        })
        .collect();
    let all = sample_errors_all(&perturbed, &oracle);
    let parts = |j: usize| -> (f64, f64) {
        (0..3).fold((0.0, 0.0), |(e, r), v| {
            let reference: f64 = if j == 0 {
                oracle.potential[v].iter().map(|z| z.norm_sqr()).sum()
            } else {
                oracle.gradient[v]
                    .iter()
                    .flatten()
                    .map(|z| z.norm_sqr())
                    .sum()
            };
            let error = sample_errors(&perturbed[v], &oracle, v)[j];
            (e + error * error * reference, r + reference)
        })
    };
    for j in 0..2 {
        let (e, r) = parts(j);
        let want = (e / r).sqrt();
        assert!(
            (all[j] - want).abs() <= 1e-12 * want,
            "{all:?} against {want} ({j})"
        );
        assert!(all[j] > 1e-7 && all[j] < 2e-6, "{all:?}");
    }
    let without = sample_errors_all(&potentials, &oracle);
    assert_eq!(without[0], 0.0);
    assert!(without[1].is_nan());
}

/// [`check_fmm3d_measures`] on one case, every point sampled, our errors within `epsilon`.
fn fmm3d_measures(world: &SimpleCommunicator, case: &Case, epsilon: f64) {
    let problem = Problem::new(case);
    assert_eq!(problem.sample.len(), problem.len());
    let oracle = Oracle::sharded(complex_k(case), &problem, true, 2, world);
    // The direct sum at every point, in point order (the samples are a permutation).
    let zero = tetraleaf_math::Complex::new(0.0, 0.0);
    let mut direct = Values {
        potential: vec![zero; problem.len()],
        gradient: vec![[zero; 3]; problem.len()],
    };
    for (s, &i) in problem.sample.iter().enumerate() {
        direct.potential[i] = oracle.potential[0][s];
        direct.gradient[i] = oracle.gradient[0][s];
    }
    let path = std::path::Path::new("stand-in");
    let full = parse_full(path, &full_bytes(&direct)).unwrap();
    let sampled = parse_sampled(path, &sampled_bytes(&full.at(&problem.sample))).unwrap();
    assert_eq!(full, direct);
    assert_eq!(sample_errors(&sampled, &oracle, 0), [0.0, 0.0]);

    let ours = run_output(case, &problem, &oracle, 2, world).expect("the FMM runs");
    let grid = Grid {
        domain: ours.domain,
        level: ours.row.levels - 1,
    };
    let block = problem.block(world.rank() as usize, world.size() as usize);
    let check = crosscheck(&ours.output, 0, &problem, &block, &full, &grid, world);
    let at_samples = ours.row.errors[0];
    for j in 0..2 {
        assert!(
            (check.errors[j] - at_samples[j]).abs() <= 1e-12 * at_samples[j],
            "{:?} against {at_samples:?}",
            check.errors
        );
        assert!(check.errors[j] > 0.0 && check.errors[j] <= epsilon);
    }
    // One entry per box that holds a point; the worst at least the ℓ2 error.
    let mut occupied: Vec<u64> = problem.points.iter().map(|&x| grid.box_of(x)).collect();
    occupied.sort_unstable();
    occupied.dedup();
    let keys: Vec<u64> = check.boxes.iter().map(|&(k, _)| k).collect();
    assert_eq!(keys, occupied);
    let worst = check.worst();
    assert!(worst[0] >= check.errors[0] && worst[1] >= check.errors[1]);
    assert_eq!(
        crosscheck_values(&full, &full, &problem.points, &grid).worst(),
        [0.0, 0.0]
    );
    if world.size() > 1 {
        let one = SimpleCommunicator::self_comm();
        let single = run_output(case, &problem, &oracle, 2, &one).expect("the one-rank FMM runs");
        let all = 0..problem.len();
        let alone = crosscheck(&single.output, 0, &problem, &all, &full, &grid, &one);
        assert_eq!(alone.boxes, check.boxes, "ranks change the box errors");
        for j in 0..2 {
            assert!((alone.errors[j] - check.errors[j]).abs() <= 1e-12 * alone.errors[j]);
        }
    }
}

#[test]
fn helmholtz_accuracy_harness() {
    let (universe, _) =
        mpi::initialize_with_threading(Threading::Funneled).expect("MPI initialises once");
    let world = universe.world();
    check_harness(&world);

    // W1 at kD = 10 (796 points), two complex vectors with gradients.
    let mut w1 = case(Workload::W1, (10.0, 0.0), Degrees::Tolerance(1e-3));
    w1.vectors = 2;
    check_fmm(&world, &w1);
    // W4's clusters, complex k, real charges, no gradients.
    let mut w4 = case(
        Workload::W4 {
            distribution: Distribution::Clusters,
            n: 2000,
        },
        (10.0, 1.0),
        Degrees::Tolerance(1e-3),
    );
    w4.charges = ChargeKind::Real;
    w4.gradients = false;
    check_fmm(&world, &w4);
    // Yukawa (Helmholtz CH2.1b): W1's sphere at 2,000 points at κD = 10, two real vectors with
    // gradients, under the library's Auto (Rotation on Yukawa); W4's Plummer sphere at κD = 0.1
    // with complex charges.
    let mut yukawa = case(
        Workload::W1n { n: 2000 },
        (0.0, 10.0),
        Degrees::Tolerance(1e-6),
    );
    yukawa.charges = ChargeKind::Real;
    yukawa.vectors = 2;
    yukawa.m2l = HelmholtzM2l::Auto;
    check_fmm(&world, &yukawa);
    let plummer = case(
        Workload::W4 {
            distribution: Distribution::Plummer,
            n: 2000,
        },
        (0.0, 0.1),
        Degrees::Tolerance(1e-3),
    );
    check_fmm(&world, &plummer);
    check_auto(&world);
    check_plane_wave(&world);
    check_calibration_scan(&world);
    check_fmm3d_measures(&world);
    check_densities(&world);
    check_box_study(&world);
    check_empty_boxes(&world);
    check_near_v(&world);
    check_leaves(&world);
    check_near_wx(&world);
    check_near_costs(&world);
    check_block_budget(&world);
    check_node_tables(&world);
    check_node_memory(&world);
    check_work(&world);
    check_top(&world);
    check_table_store(&world);
    check_family_tables(&world);
    check_rcr_split(&world);
    check_diagonal(&world);
    check_diagonal_damping(&world);
    check_defaults(&world);
    check_pruning(&world);
    check_yukawa_rule(&world);
    check_yukawa_plane_wave(&world);
    check_dipoles(&world);
    check_defaults_dipoles(&world);
    check_oracle_cache(&world);
    check_grid(&world);
}

/// The bound's damping factor (Helmholtz CH5.1c2; `Case::diagonal_damping`) on W1 at 4,000 points, kD =
/// 60 + 30i, ε = 10⁻⁴, under the rule: S6's in `Case::new`, as built; the factor of the radii as built,
/// each level's classes at least S6's and more on level 2, the errors within 1.1× the form off's, the
/// same checksum at 1 and 2 threads.
fn check_diagonal_damping(world: &SimpleCommunicator) {
    let off = case(
        Workload::W1n { n: 4000 },
        (60.0, 30.0),
        Degrees::Tolerance(1e-4),
    );
    assert_eq!(off.diagonal_damping, Some(DampingFactor::S6), "Case::new's");
    let s6 = Case {
        diagonal: HelmholtzDiagonal::Rule,
        ..off.clone()
    };
    let radii = Case {
        diagonal_damping: Some(DampingFactor::RADII),
        ..s6.clone()
    };
    let problem = Problem::new(&off);
    let oracle = Oracle::sharded(complex_k(&off), &problem, off.gradients, 2, world);
    let row_off = run(&off, &problem, &oracle, 1, world).expect("the FMM runs");
    let row_s6 = run(&s6, &problem, &oracle, 1, world).expect("the FMM runs");
    let row_radii = run(&radii, &problem, &oracle, 1, world).expect("the FMM runs");
    let row_two = run(&radii, &problem, &oracle, 2, world).expect("the FMM runs");
    assert_eq!(row_s6.diagonal_damping, DampingFactor::S6);
    assert_eq!(row_radii.diagonal_damping, DampingFactor::RADII);
    assert!(
        row_s6
            .diagonal_classes
            .iter()
            .zip(&row_radii.diagonal_classes)
            .all(|(s6, radii)| s6 <= radii),
        "{:?} against {:?}",
        row_s6.diagonal_classes,
        row_radii.diagonal_classes
    );
    assert!(
        row_radii.diagonal_classes[2] > row_s6.diagonal_classes[2],
        "level 2: {:?} against {:?}",
        row_radii.diagonal_classes,
        row_s6.diagonal_classes
    );
    for (got, want) in row_radii.errors.iter().zip(&row_off.errors) {
        assert!(
            got[0] <= 1.1 * want[0] && got[1] <= 1.1 * want[1],
            "{got:?} against {want:?}"
        );
    }
    assert_eq!(row_two.checksum, row_radii.checksum);
    if world.rank() == 0 {
        println!(
            "the damping factor on W1 (4,000 points) at 60 + 30i, 1e-4: classes S6 {:?}, radii {:?}, \
             errors {:?} against {:?} with the form off",
            row_s6.diagonal_classes, row_radii.diagonal_classes, row_radii.errors, row_off.errors
        );
    }
}

/// Helmholtz CH4.4a: [`Case::defaults`] runs the library's defaults. On W1 at kD = 30 and
/// 10⁻⁷ (a tree where the time rule weighs the diagonal form), the harness's checksum is that
/// of an FMM built by `HelmholtzFmmBuilder::new` with nothing set but the charges, the
/// gradients and the threads (the trusted path for "the defaults"), within ε; the settings
/// as built are the library's; `Row::memory` is read on Linux (the growth within the peak,
/// consistent but possibly 0, and the peak itself by [`check_peak_probe`]) and absent on macOS,
/// which has no peak to reset. Helmholtz CH4.4b: `Case::m2l_overrides`
/// reaches the builder (level 2 on RCR, the other levels' M2L unchanged, within ε).
fn check_defaults(world: &SimpleCommunicator) {
    let (k, epsilon, threads) = ((30.0, 0.0), 1e-7, 2);
    let defaults = Case::defaults(Workload::W1, k, Degrees::Tolerance(epsilon));
    assert_eq!(defaults.charges, ChargeKind::Complex);
    assert!(defaults.gradients);
    let problem = Problem::new(&defaults);
    let oracle = Oracle::sharded(complex_k(&defaults), &problem, true, threads, world);
    let ours = run_output(&defaults, &problem, &oracle, threads, world).expect("the FMM runs");
    let row = &ours.row;
    let errors = row.errors.last().expect("over all vectors");
    assert!(errors[0] <= epsilon && errors[1] <= epsilon, "{errors:?}");
    assert_eq!(row.m2l, HelmholtzM2l::Auto);
    assert_eq!(row.diagonal, HelmholtzDiagonal::Auto);
    assert_eq!(row.diagonal_build_kind, DEFAULT_DIAGONAL_BUILD);
    assert_eq!(defaults.diagonal_damping, None);
    assert_eq!(row.diagonal_damping, DEFAULT_DIAGONAL_DAMPING);
    assert_eq!(row.near_v, VNear::CostModel);
    assert_eq!(row.near_wx, WxNear::CostModel);
    assert_eq!(row.c_leaf, DEFAULT_C_LEAF);
    assert_eq!(row.v_after_plan, VAfterPlan::Off);
    assert_eq!(row.v_raised_price, VRaisedPrice::PerBox);

    let block = problem.block(world.rank() as usize, world.size() as usize);
    let points = &problem.points[block.clone()];
    let mut fmm = HelmholtzFmmBuilder::new(
        Wavenumber::new(k.0, k.1).expect("a wavenumber"),
        Degrees::Tolerance(epsilon),
    )
    .charges(ChargeKind::Complex)
    .gradients(true)
    .threads(threads)
    .build(points, points, world)
    .expect("the library's defaults build");
    let output = fmm
        .evaluate(&[Charges::Complex {
            re: &problem.re[0][block.clone()],
            im: &problem.im[0][block.clone()],
        }])
        .expect("the library's defaults evaluate");
    assert_eq!(
        reduce_checksum(checksum(&output, block.start), world),
        row.checksum,
        "Case::defaults is not the library's defaults"
    );

    if cfg!(target_os = "linux") {
        // The growth is measured and consistent, but it may be 0 (main's CI after #268): it is
        // the growth of the resident size, and this FMM, built after the harness's earlier
        // ones in the same process, can fit in pages the allocator kept from them (on locust
        // the same case grew 59 MB alone and 16-28 MB after the other checks, 40 runs). The probe holds
        // the peak itself to a growth that must happen.
        let memory = row.memory.expect("Linux resets and reads the peak");
        assert!(memory.before_sum > 0, "{memory:?}");
        assert!(memory.peak_sum >= memory.before_sum, "{memory:?}");
        assert!(memory.growth_max <= memory.growth_sum, "{memory:?}");
        assert_eq!(memory.growth_sum, memory.peak_sum - memory.before_sum);
        check_peak_probe();
    } else if cfg!(target_os = "macos") {
        assert_eq!(row.memory, None);
    }

    // Helmholtz CH4.4b: `Case::m2l_overrides` reaches the builder: level 2 on RCR at its degree
    // as run, every other level the defaults'.
    let level = 2;
    assert!(row.v_pairs[level] > 0, "level 2 has V pairs");
    let rcr = Case {
        m2l_overrides: vec![M2lOverride {
            level,
            degree: None,
            m2l: OverrideM2l::Rcr,
        }],
        ..defaults.clone()
    };
    let overridden = run_output(&rcr, &problem, &oracle, threads, world).expect("the FMM runs");
    let other = &overridden.row;
    assert_eq!(other.degrees, row.degrees, "the degrees as run");
    assert_eq!(other.diagonal_classes[level], 0, "no form on level 2");
    assert!(other.plane_wave[level].is_none(), "no waves on level 2");
    assert!(!other.dense_levels[level], "no tables on level 2");
    for l in (0..row.levels).filter(|&l| l != level) {
        assert_eq!(
            other.diagonal_classes[l], row.diagonal_classes[l],
            "level {l}"
        );
        assert_eq!(other.plane_wave[l], row.plane_wave[l], "level {l}");
        assert_eq!(other.dense_levels[l], row.dense_levels[l], "level {l}");
    }
    let errors = other.errors.last().expect("over all vectors");
    assert!(errors[0] <= epsilon && errors[1] <= epsilon, "{errors:?}");

    check_defaults_damped(world);
}

/// [`check_defaults`] where real k cannot see half of what [`Case::defaults`] sets (Helmholtz
/// CHA.15; review 2026-12-08, T9): `pruning: None` (the library prunes complex k by Im k and
/// Yukawa by κ) and `diagonal_tolerance: None` (the level's tolerance, which also sets complex k's
/// degree term) give the same bits as `Case::new`'s named settings at 30 + 0i. Three cases hold
/// [`Case::defaults`] bit for bit to `HelmholtzFmmBuilder::new` with nothing else set, within ε of
/// the direct sum, and show that `Case::new`'s value of the setting gives other bits: the form
/// tolerance on W1's sphere at 20,000 points at kD = 100 + 10i; the pruning at 50,000 points at
/// 60 + 300i and on Yukawa at κD = 300, each pruning a level that holds V pairs. The task's sweep
/// (`docs/helmholtz/tasks/CHA.15.md`, "Results") chose them to reach their settings on NEON and
/// under x86's leaf size and costs (the library's leaf size, V, W, X and form costs depend on the
/// machine class; smaller trees reached them on NEON only). Each takes its
/// degree term (complex k's, Yukawa's) by the library's rule. The damping factor's default is
/// `Case::new`'s S6, held by [`check_defaults`]' assertion on the row, not by bits.
fn check_defaults_damped(world: &SimpleCommunicator) {
    use tetraleaf_exec::helmholtz::{DiagonalTolerance, Pruning};
    let (epsilon, threads) = (1e-6, 2);
    // 200 samples, and no gradients but on Yukawa: the oracle at 1,000 samples and the gradients'
    // near field at 50,000 points made the check +27 % of the executable's time at opt-level 0. On
    // Yukawa at κD = 300 the pruned levels change the gradients' bits but not the potentials'
    // (CHA.15's record).
    let defaults = |workload, k| Case {
        samples: 200,
        gradients: false,
        ..Case::defaults(workload, k, Degrees::Tolerance(epsilon))
    };
    // With gradients: without them the default takes no complex-k term (Helmholtz CH2.3h), so ε_l = ε and
    // the form's tolerance has nothing to change.
    let tolerance = Case {
        gradients: true,
        ..defaults(Workload::W1n { n: 20000 }, (100.0, 10.0))
    };
    defaults_identity(
        &tolerance,
        &Case {
            diagonal_tolerance: Some(DiagonalTolerance::Fmm),
            ..tolerance.clone()
        },
        epsilon,
        threads,
        world,
    );

    let yukawa = Case {
        charges: ChargeKind::Real,
        gradients: true,
        ..defaults(Workload::W1n { n: 50000 }, (0.0, 300.0))
    };
    for pruned in [defaults(Workload::W1n { n: 50000 }, (60.0, 300.0)), yukawa] {
        let row = defaults_identity(
            &pruned,
            &Case {
                pruning: Some(Pruning::Off),
                ..pruned.clone()
            },
            epsilon,
            threads,
            world,
        );
        assert!(
            (0..row.pruned_levels).any(|l| row.v_pairs[l] > 0),
            "k = {:?} prunes no level with V pairs (ISA {:?}, {} levels): pruned {}, V pairs {:?}",
            pruned.k,
            Isa::detect(),
            row.levels,
            row.pruned_levels,
            row.v_pairs
        );
    }
}

/// `Case::defaults` with dipole sources (Helmholtz CH9.0c2b; W1 at 6,000 points, kD = 30, ε = 10⁻⁶,
/// complex moments): its checksum the library's `HelmholtzFmmBuilder::new` with only the charge kind,
/// the gradients, the threads and the sources set, evaluated by `evaluate_sources` on the same moments;
/// its errors within ε; the library prices dipoles as charges (`DipolePricing::Charges`). Under
/// `DipolePricing::Measured` the errors within ε and the V crossovers divided by the class's P2P ratio.
fn check_defaults_dipoles(world: &SimpleCommunicator) {
    let (epsilon, threads) = (1e-6, 2);
    let case = Case {
        samples: 200,
        sources: SourceType::Dipoles,
        ..Case::defaults(
            Workload::W1n { n: 6000 },
            (30.0, 0.0),
            Degrees::Tolerance(epsilon),
        )
    };
    let problem = Problem::new(&case);
    let oracle = Oracle::sharded(complex_k(&case), &problem, case.gradients, threads, world);
    let row = run(&case, &problem, &oracle, threads, world).expect("the FMM runs");
    let errors = row.errors.last().expect("over all vectors");
    assert!(errors.iter().all(|&e| e <= epsilon), "{errors:?}");
    let block = problem.block(world.rank() as usize, world.size() as usize);
    let points = &problem.points[block.clone()];
    let mut fmm = HelmholtzFmmBuilder::new(
        Wavenumber::new(case.k.0, case.k.1).expect("a wavenumber"),
        Degrees::Tolerance(epsilon),
    )
    .charges(case.charges)
    .gradients(case.gradients)
    .threads(threads)
    .sources(SourceType::Dipoles)
    .build(points, points, world)
    .expect("the library's defaults build");
    assert_eq!(
        fmm.report().dipole_prices(),
        None,
        "the default prices dipoles as charges"
    );
    let output = fmm
        .evaluate_sources(&HelmholtzSources::dipoles(Dipoles::Complex {
            re: &problem.dipole_re[block.clone()],
            im: &problem.dipole_im[block.clone()],
        }))
        .expect("the library's defaults evaluate");
    assert_eq!(
        reduce_checksum(checksum(&output, block.start), world),
        row.checksum,
        "Case::defaults with dipoles is not the library's defaults"
    );
    // `DipolePricing::Measured`: the V crossovers before the plan divided by the class's P2P ratio.
    let measured = Case {
        dipole_prices: Some(DipolePricing::Measured),
        ..case.clone()
    };
    let other = run(&measured, &problem, &oracle, threads, world).expect("the FMM runs");
    let errors = other.errors.last().expect("over all vectors");
    assert!(errors.iter().all(|&e| e <= epsilon), "{errors:?}");
    let ratio = dipole_prices_for(WavenumberKind::Real, Isa::detect()).p2p;
    for (got, want) in other.v_crossovers.iter().zip(&row.v_crossovers) {
        assert!(
            (got[0] - want[0] / ratio).abs() <= 1e-12 * want[0],
            "V crossover {} against {} / {ratio}",
            got[0],
            want[0]
        );
    }
}

/// Runs `case`, a [`Case::defaults`] with one charge vector, and the library's
/// `HelmholtzFmmBuilder::new` on the same points and charges with only the charge kind, the
/// gradients and the threads set; asserts the two checksums equal and the case's errors within
/// `epsilon`. Then runs `changed`, the case with one setting at `Case::new`'s value, and asserts
/// that it gives other bits: the identity can fail for that setting. Returns the case's row.
fn defaults_identity(
    case: &Case,
    changed: &Case,
    epsilon: f64,
    threads: usize,
    world: &SimpleCommunicator,
) -> Row {
    let problem = Problem::new(case);
    let oracle = Oracle::sharded(complex_k(case), &problem, case.gradients, threads, world);
    let row = run(case, &problem, &oracle, threads, world).expect("the FMM runs");
    let errors = row.errors.last().expect("over all vectors");
    assert!(errors.iter().all(|&e| e <= epsilon), "{errors:?}");

    let block = problem.block(world.rank() as usize, world.size() as usize);
    let points = &problem.points[block.clone()];
    let mut fmm = HelmholtzFmmBuilder::new(
        Wavenumber::new(case.k.0, case.k.1).expect("a wavenumber"),
        Degrees::Tolerance(epsilon),
    )
    .charges(case.charges)
    .gradients(case.gradients)
    .threads(threads)
    .build(points, points, world)
    .expect("the library's defaults build");
    let re = &problem.re[0][block.clone()];
    let charges = match case.charges {
        ChargeKind::Real => Charges::Real(re),
        ChargeKind::Complex => Charges::Complex {
            re,
            im: &problem.im[0][block.clone()],
        },
    };
    let output = fmm
        .evaluate(&[charges])
        .expect("the library's defaults evaluate");
    assert_eq!(
        reduce_checksum(checksum(&output, block.start), world),
        row.checksum,
        "Case::defaults is not the library's defaults at k = {:?}",
        case.k
    );

    // The same points, charges and samples: only the setting differs.
    let other = run(changed, &problem, &oracle, threads, world).expect("the FMM runs");
    assert_ne!(
        other.checksum,
        row.checksum,
        "at k = {:?} pruning {:?}, form tolerance {:?} change no bit (ISA {:?}; pruned {}, form \
         classes {:?}, V pairs {:?})",
        changed.k,
        changed.pruning,
        changed.diagonal_tolerance,
        Isa::detect(),
        row.pruned_levels,
        row.diagonal_classes,
        row.v_pairs
    );
    row
}

/// The peak that `Row::memory` reads, on Linux: 128 MiB written and freed between
/// [`reset_peak_resident`] and [`peak_resident`] raise the peak by at least half of it. One
/// allocation larger than glibc's largest mmap threshold (32 MiB) is new pages, whatever pages
/// the process already holds, and its free (an `munmap`) records them in the peak; half leaves
/// room for the kernel's per-CPU batching of the resident count (on locust it read 128 MiB
/// to within 0.6 MiB in 40 runs). The FMM's own growth cannot be held above 0 (see [`check_defaults`]).
fn check_peak_probe() {
    const BYTES: usize = 128 << 20;
    let before = reset_peak_resident().expect("Linux resets the peak");
    let probe = std::hint::black_box(vec![1u8; BYTES]);
    drop(probe);
    let peak = peak_resident().expect("Linux reads the peak");
    assert!(
        peak >= before + BYTES as u64 / 2,
        "the peak {peak} after {BYTES} bytes from {before}"
    );
}

/// Helmholtz CH4.0e: the M2L's rotation blocks formed per V pair (a block budget of 0)
/// against the stored ones (the library's budget), on Rotation: the same bits, and the
/// stored levels reported; and (Helmholtz CH4.0h) the build by part, `Row::build_parts`.
fn check_block_budget(world: &SimpleCommunicator) {
    let stored = case(Workload::W1, (30.0, 0.0), Degrees::Tolerance(1e-6));
    assert_eq!(stored.block_budget, None, "Case::new's");
    assert_eq!(stored.m2l, HelmholtzM2l::Rotation);
    let per_pair = Case {
        block_budget: Some(0),
        ..stored.clone()
    };
    let problem = Problem::new(&stored);
    let oracle = Oracle::sharded(complex_k(&stored), &problem, stored.gradients, 2, world);
    let row_stored = run(&stored, &problem, &oracle, 2, world).expect("the FMM runs");
    let row_per_pair = run(&per_pair, &problem, &oracle, 2, world).expect("the FMM runs");
    let with_pairs: Vec<usize> = (0..row_stored.levels)
        .filter(|&l| row_stored.v_pairs[l] > 0)
        .collect();
    assert!(!with_pairs.is_empty());
    assert!(with_pairs.iter().all(|&l| row_stored.m2l_blocks_stored[l]));
    assert!(
        with_pairs
            .iter()
            .all(|&l| !row_per_pair.m2l_blocks_stored[l])
    );
    assert_eq!(row_stored.m2l_blocks_stored.len(), row_stored.levels);
    assert_eq!(row_per_pair.checksum, row_stored.checksum);
    assert_eq!(row_per_pair.errors, row_stored.errors);
    // The build by part (Helmholtz CH4.0h): the octree, the routes, the plan, the operator
    // and its RCR tables timed; on one rank the tables within the operator and the steps
    // within the build (on several, each part is the slowest rank's, maybe not one rank's).
    let parts = |name: &str| {
        let i = BUILD_PARTS.iter().position(|&p| p == name).expect("a part");
        row_stored.build_parts[i]
    };
    for name in [
        "octree",
        "routes",
        "plan",
        "operator",
        "RCR tables",
        "evaluator",
    ] {
        assert!(parts(name) > 0.0, "{name}: {:?}", row_stored.build_parts);
    }
    let tables = [
        "RCR tables",
        "matrices",
        "plane-wave tables",
        "diagonal tables",
        "scratch",
    ];
    if world.size() == 1 {
        let in_tables: f64 = tables.iter().map(|&n| parts(n)).sum();
        assert!(in_tables <= parts("operator") * (1.0 + 1e-9));
        let steps: f64 = BUILD_PARTS
            .iter()
            .filter(|n| !tables.contains(n))
            .map(|&n| parts(n))
            .sum();
        assert!(
            steps <= row_stored.build * 1.000_001,
            "{steps} > {}",
            row_stored.build
        );
    }
}

/// The matrix families' tables per node (Helmholtz CH8.0b) on W1 at kD = 10 under Dense: `PerRank` in
/// `Case::new` and the library's `Auto` in `Case::defaults` (Helmholtz CH8.0d; reported resolved, per
/// rank on one rank), no node budget in both constructors; with the node budget off, `PerNode` gives the per-rank
/// run's checksum and errors and levels, reports the setting, and its largest rank's bytes of the
/// tables are the tables' (a node's leader holds them; one rank in CI). The diagonal form's tables
/// the same way (Helmholtz CH8.0c1), on W1 (4,000 points) at kD = 60 with the rule, by the ranks'
/// fill and the leader's (Helmholtz CH8.0c2b).
fn check_node_tables(world: &SimpleCommunicator) {
    let defaults = Case::defaults(Workload::W1, (10.0, 0.0), Degrees::Tolerance(1e-3));
    assert_eq!(defaults.node_tables, NodeTables::Auto, "Case::defaults'");
    assert_eq!(defaults.dense_node_budget, None, "Case::defaults'");
    assert_eq!(defaults.diagonal_budget, None, "Case::defaults'");
    let per_rank = Case {
        m2l: HelmholtzM2l::Dense,
        dense_node_budget: Some(usize::MAX),
        ..case(Workload::W1, (10.0, 0.0), Degrees::Tolerance(1e-3))
    };
    assert_eq!(per_rank.node_tables, NodeTables::PerRank, "Case::new's");
    let per_node = Case {
        node_tables: NodeTables::PerNode,
        ..per_rank.clone()
    };
    let problem = Problem::new(&per_rank);
    let oracle = Oracle::sharded(complex_k(&per_rank), &problem, per_rank.gradients, 1, world);
    let row_rank = run(&per_rank, &problem, &oracle, 1, world).expect("the FMM runs");
    let row_node = run(&per_node, &problem, &oracle, 1, world).expect("the FMM runs");
    assert!(
        row_rank.dense_levels.contains(&true),
        "some level runs Dense"
    );
    assert_eq!(row_node.dense_levels, row_rank.dense_levels);
    assert_eq!(row_node.checksum, row_rank.checksum);
    assert_eq!(row_node.errors, row_rank.errors);
    assert_eq!(row_rank.node_tables, NodeTables::PerRank);
    assert_eq!(row_node.node_tables, NodeTables::PerNode);
    // The library's default (Helmholtz CH8.0d): reported resolved, never `Auto`; per rank on one
    // rank; the same checksum and errors either way.
    let auto = Case {
        node_tables: NodeTables::Auto,
        ..per_rank.clone()
    };
    let row_auto = run(&auto, &problem, &oracle, 1, world).expect("the FMM runs");
    assert_ne!(row_auto.node_tables, NodeTables::Auto);
    if world.size() == 1 {
        assert_eq!(row_auto.node_tables, NodeTables::PerRank);
    }
    assert_eq!(row_auto.checksum, row_rank.checksum);
    assert_eq!(row_auto.errors, row_rank.errors);
    assert_eq!(row_rank.matrix_bytes_on_rank, row_rank.dense_bytes);
    assert_eq!(row_node.matrix_bytes_on_rank, row_rank.dense_bytes);
    assert_eq!(
        (row_rank.diagonal_table_bytes, row_node.diagonal_table_bytes),
        (0, 0)
    );
    // The diagonal form's tables per node (Helmholtz CH8.0c1) on W1 (4,000 points) at kD = 60,
    // 10⁻⁴, with the rule: the same checksum, errors and classes, and the bytes of its tables.
    let per_rank = Case {
        diagonal: HelmholtzDiagonal::Rule,
        ..case(
            Workload::W1n { n: 4000 },
            (60.0, 0.0),
            Degrees::Tolerance(1e-4),
        )
    };
    let per_node = Case {
        node_tables: NodeTables::PerNode,
        ..per_rank.clone()
    };
    let problem = Problem::new(&per_rank);
    let oracle = Oracle::sharded(complex_k(&per_rank), &problem, per_rank.gradients, 1, world);
    let row_rank = run(&per_rank, &problem, &oracle, 1, world).expect("the FMM runs");
    let row_node = run(&per_node, &problem, &oracle, 1, world).expect("the FMM runs");
    assert!(
        row_rank.diagonal_classes.iter().any(|&c| c > 0),
        "some level takes the diagonal form"
    );
    assert_eq!(row_node.diagonal_classes, row_rank.diagonal_classes);
    assert_eq!(row_node.checksum, row_rank.checksum);
    assert_eq!(row_node.errors, row_rank.errors);
    assert!(row_rank.diagonal_table_bytes > 0);
    assert_eq!(row_node.diagonal_table_bytes, row_rank.diagonal_table_bytes);
    assert_eq!(
        row_rank.diagonal_bytes_on_rank,
        row_rank.diagonal_table_bytes
    );
    assert_eq!(
        row_node.diagonal_bytes_on_rank,
        row_rank.diagonal_table_bytes
    );
    // The RCR tables per node (Helmholtz CH8.0c3): their bytes per level, the largest rank's (the
    // node's one copy, on its leader), as per rank.
    let rcr = |row: &Row| -> Vec<usize> { row.table_levels.iter().map(|t| t.bytes).collect() };
    assert!(rcr(&row_rank).iter().sum::<usize>() > 0, "RCR tables");
    assert_eq!(rcr(&row_node), rcr(&row_rank));
    // The source signatures per node (Helmholtz CH8.0c2a): the node's buffer and its segments
    // reported, none per rank nor under `signatures_per_rank`, the same checksum under each.
    assert!(!defaults.signatures_per_rank && !per_rank.signatures_per_rank);
    let [node, segment] = row_node.node_signature_bytes;
    assert!(node > 0 && segment > 0 && segment <= node);
    assert_eq!(row_rank.node_signature_bytes, [0, 0]);
    assert!(row_node.diagonal_barriers.iter().all(|&s| s >= 0.0));
    let signatures_per_rank = Case {
        signatures_per_rank: true,
        ..per_node.clone()
    };
    let row = run(&signatures_per_rank, &problem, &oracle, 1, world).expect("the FMM runs");
    assert_eq!(row.node_signature_bytes, [0, 0]);
    assert_eq!(row.checksum, row_rank.checksum);
    assert_eq!(row.diagonal_classes, row_rank.diagonal_classes);
    // The leader's fill (Helmholtz CH8.0c2b): off in both constructors, the same checksum, classes
    // and bytes as the ranks' fill.
    assert!(!defaults.diagonal_tables_by_leader && !per_rank.diagonal_tables_by_leader);
    let by_leader = Case {
        diagonal_tables_by_leader: true,
        ..per_node.clone()
    };
    let row = run(&by_leader, &problem, &oracle, 1, world).expect("the FMM runs");
    assert_eq!(row.checksum, row_rank.checksum);
    assert_eq!(row.diagonal_classes, row_rank.diagonal_classes);
    assert_eq!(row.diagonal_table_bytes, row_node.diagonal_table_bytes);
    assert_eq!(row.diagonal_bytes_on_rank, row_node.diagonal_bytes_on_rank);
}

/// The holdings per level of `--top` (Helmholtz CH8.1a, `Row::rank_memory`), on W1 at 3,000 points
/// at kD = 30 with the diagonal form by its rule: a `RankMemory` per rank with the row's levels; per
/// level the stores the held boxes times the sizes, the top's boxes the same on every rank and its
/// sent values summed over the ranks its all-gather buffer, none on one rank; the largest rank's at
/// most the largest node's, at most the sum over the ranks; the multipoles received at least the top's
/// written slots; a signature's values exactly on the levels whose classes took the form
/// (`Row::diagonal_classes`), and its received boxes as signatures then that many signatures. The
/// byte cap (Helmholtz CH8.1b, `Case::top_bytes`, `Row::top`): `Case::new`'s top unbounded
/// (`TopCap::default()`), the multipole exchange's messages per level and rank; under a cap of 0
/// bytes per node no box of R and at least the unbounded run's exchanged values, under the
/// library's default a cap per rank of `TOP_NODE_BYTES` (1 GiB) over at most the ranks, and both the same checksum.
/// The exchange's buffers (Helmholtz CH8.2, `RankMemory::sent`): per level the values sent summed
/// over the ranks those received, none on one rank. The routing (Helmholtz CH8.2, `Case::routing`,
/// `Row::routing`): the library's tree by default, `Direct` and the tree with fan-out 2 the same
/// checksum and reported as built.
fn check_top(world: &SimpleCommunicator) {
    let case = Case {
        diagonal: HelmholtzDiagonal::Rule,
        ..case(
            Workload::W1n { n: 3000 },
            (30.0, 0.0),
            Degrees::Tolerance(1e-3),
        )
    };
    let problem = Problem::new(&case);
    let oracle = Oracle::sharded(complex_k(&case), &problem, case.gradients, 1, world);
    let row = run(&case, &problem, &oracle, 1, world).expect("the FMM runs");
    let ranks = world.size() as usize;
    assert_eq!(row.rank_memory.len(), ranks, "a RankMemory per rank");
    let mut form = false;
    for (r, rank) in row.rank_memory.iter().enumerate() {
        assert_eq!(
            [rank.levels.len(), rank.received.len()],
            [row.levels; 2],
            "rank {r}'s levels"
        );
        for (l, m) in rank.levels.iter().enumerate() {
            // The locals of the local window only (Helmholtz CH8.1d), no ghost inside it.
            assert_eq!(
                [m.multipoles, m.locals, m.window_ghosts],
                [m.held * m.multipole_size, m.local_boxes * m.local_size, 0],
                "rank {r}, level {l}: the stores"
            );
            assert!(
                m.local_boxes + m.ghosts <= m.held,
                "rank {r}, level {l}: the window"
            );
            assert!(m.computed <= m.held, "rank {r}, level {l}: computed");
            assert!(
                rank.multipoles_received(l) >= m.top_written,
                "rank {r}, level {l}: received"
            );
            // A signature exactly on the levels whose classes took the form (none pruned, no
            // waves at kD = 30 under the rule).
            assert_eq!(
                m.signature_values.is_some(),
                row.diagonal_classes[l] > 0,
                "rank {r}, level {l}: a signature where the form runs"
            );
            match m.signature_values {
                Some(values) => {
                    form = true;
                    let boxes = rank.multipoles_received(l) / m.multipole_size;
                    assert_eq!(
                        rank.signatures_received(l),
                        Some(boxes * values),
                        "rank {r}, level {l}: as signatures"
                    );
                }
                None => assert_eq!(rank.signatures_received(l), None),
            }
        }
    }
    assert!(form, "no level with the diagonal form");
    for l in 0..row.levels {
        let first = row.rank_memory[0].levels[l];
        let sent: usize = row.rank_memory.iter().map(|r| r.levels[l].top_sent).sum();
        assert!(
            row.rank_memory
                .iter()
                .all(|r| r.levels[l].top_boxes == first.top_boxes),
            "level {l}: the top's boxes on every rank"
        );
        assert_eq!(
            sent,
            first.top_boxes * first.multipole_size,
            "level {l}: the top's values"
        );
        if ranks == 1 {
            assert_eq!(first.top_boxes, 0, "level {l}: a top on one rank");
        }
    }
    let total: usize = row.rank_memory.iter().map(|r| r.stores()).sum();
    let node = row.largest_node(|r| r.stores());
    let rank = row.largest_rank(|r| r.stores());
    assert!(
        rank <= node && node <= total && rank > 0,
        "stores: rank {rank}, node {node}, total {total}"
    );
    let node = row.largest_node(|r| r.top());
    let rank = row.largest_rank(|r| r.top());
    assert!(rank <= node, "the top: rank {rank}, node {node}");

    // The byte cap (CH8.1b; its effect on R and the exchange on several ranks is
    // `tetraleaf-exec`'s `check_top_cap`): `Case::new`'s top unbounded, at the smallest threshold
    // (the test's trees stay far below the box cap).
    assert_eq!(row.top.0, TopCap::default(), "Case::new's top");
    assert_eq!(
        row.top.1,
        ranks.div_ceil(16).max(2),
        "the readers' threshold"
    );
    let buffer = |row: &Row| -> usize {
        row.rank_memory[0]
            .levels
            .iter()
            .map(|m| m.top_boxes * m.multipole_size * size_of::<f64>())
            .sum()
    };
    assert!(
        row.rank_memory
            .iter()
            .all(|r| r.messages.len() == row.levels),
        "the exchange's messages per level"
    );
    let exchanged = |row: &Row| -> usize {
        row.rank_memory
            .iter()
            .flat_map(|r| r.received.iter().map(|v| v[0]))
            .sum()
    };
    for top_bytes in [Some(TopBytes::PerNode(0)), None] {
        let capped = Case {
            top_bytes,
            ..case.clone()
        };
        let other = run(&capped, &problem, &oracle, 1, world).expect("the FMM runs");
        assert_eq!(other.checksum, row.checksum, "{top_bytes:?}: the checksum");
        let per_rank = other.top.0.bytes.expect("a byte cap");
        assert!(
            buffer(&other) <= per_rank,
            "{top_bytes:?}: the buffer within the cap"
        );
        match top_bytes {
            Some(_) => {
                assert_eq!(per_rank, 0, "the cap per rank");
                assert!(
                    other
                        .rank_memory
                        .iter()
                        .all(|r| r.levels.iter().all(|m| m.top_boxes == 0)),
                    "a top under a cap of 0 bytes"
                );
                assert!(exchanged(&other) >= exchanged(&row), "the exchanged values");
            }
            None => assert!(
                per_rank <= TOP_NODE_BYTES && per_rank >= TOP_NODE_BYTES / ranks,
                "the default cap per rank {per_rank}"
            ),
        }
    }

    // The assigned `Global` locals (CH8.6b; their bits on several ranks are `tetraleaf-exec`'s
    // `check_global_locals`): `Case::new` names `Shared`, which reports no box; `Assigned` gives the
    // same checksum, reports itself on several ranks (`Shared` on one), and every copy sent is
    // received.
    assert_eq!(case.global_assignment, Some(GlobalAssignment::Shared));
    assert_eq!(
        row.global,
        (GlobalAssignment::Shared, GlobalLocalsReport::default()),
        "Case::new's assignment"
    );
    let assigned = Case {
        global_assignment: Some(GlobalAssignment::Assigned),
        ..case.clone()
    };
    let other = run(&assigned, &problem, &oracle, 1, world).expect("the FMM runs");
    assert_eq!(other.checksum, row.checksum, "Assigned: the checksum");
    let (assignment, report) = other.global;
    assert_eq!(
        assignment,
        if ranks > 1 {
            GlobalAssignment::Assigned
        } else {
            GlobalAssignment::Shared
        },
        "Assigned as built"
    );
    assert_eq!(report.sent, report.received, "Assigned: the copies");
    if ranks == 1 {
        assert_eq!(
            report,
            GlobalLocalsReport::default(),
            "Assigned on one rank"
        );
    }

    // The exchange's buffers (CH8.2): per level every value sent is received once, so the sums over
    // the ranks agree; nothing moves on one rank.
    for l in 0..row.levels {
        let sent: usize = row.rank_memory.iter().map(|r| r.sent[l]).sum();
        let received: usize = row.rank_memory.iter().map(|r| r.received[l][0]).sum();
        assert_eq!(sent, received, "level {l}: the values sent and received");
        if ranks == 1 {
            assert_eq!(sent, 0, "level {l}: an exchange on one rank");
        }
    }
    for rank in &row.rank_memory {
        let received: usize = rank.received.iter().map(|r| r[0]).sum();
        assert_eq!(
            rank.exchange_buffers(),
            rank.sent.iter().sum::<usize>() + 2 * received,
            "the exchange's buffers"
        );
    }

    // The routing (CH8.2): `None` the library's tree; every routing the same bits (`Direct` the
    // oracle), and the routing built reported.
    assert_eq!(
        row.routing,
        MultipoleRouting::default(),
        "the library's routing"
    );
    for routing in [
        MultipoleRouting::Direct,
        MultipoleRouting::Tree { fan_out: 2 },
    ] {
        let routed = Case {
            routing: Some(routing),
            ..case.clone()
        };
        let other = run(&routed, &problem, &oracle, 1, world).expect("the FMM runs");
        assert_eq!(other.checksum, row.checksum, "{routing:?}: the checksum");
        assert_eq!(other.routing, routing, "{routing:?}: the routing built");
        for l in 0..row.levels {
            let sent: usize = other.rank_memory.iter().map(|r| r.sent[l]).sum();
            let received: usize = other.rank_memory.iter().map(|r| r.received[l][0]).sum();
            assert_eq!(sent, received, "{routing:?}, level {l}: sent and received");
        }
    }

    // The exchange's buffers (CH8.8): `Case::new`'s every level's, whose values held under the tree
    // are the counted `exchange_buffers`; the library's one level's at a time (`Shared`), the same
    // checksum, at most as many values held on every rank.
    assert_eq!(
        row.multipole_buffers,
        MultipoleBuffers::PerLevel,
        "Case::new's buffers"
    );
    for rank in &row.rank_memory {
        assert_eq!(
            rank.held,
            rank.exchange_buffers(),
            "the values held per level"
        );
    }
    let shared = Case {
        multipole_buffers: None,
        ..case.clone()
    };
    let other = run(&shared, &problem, &oracle, 1, world).expect("the FMM runs");
    assert_eq!(other.checksum, row.checksum, "shared buffers: the checksum");
    assert_eq!(
        other.multipole_buffers,
        MultipoleBuffers::Shared,
        "the library's buffers"
    );
    for (r, (shared, per_level)) in other.rank_memory.iter().zip(&row.rank_memory).enumerate() {
        assert!(
            shared.held <= per_level.held,
            "rank {r}: {} values held shared, {} per level",
            shared.held,
            per_level.held
        );
    }
}

/// The work per level and kind of every rank (Helmholtz CHA.7d1, `Row::rank_work`) and its per-run
/// fit (`Row::work_fit`): W1 at about 3,000 points, kD = 10, 10⁻³. Every rank's row has the run's
/// levels; per level the slowest rank's seconds are the row's M2L, P2P and other kinds' columns
/// bit for bit, the P2P counts summed over the ranks its near interactions and P2L and M2P its far
/// interactions; with M2L per V pair and per box, the fitted compute summed over the ranks is the
/// measured compute summed over the ranks less the seconds of (level, kind)s without a count, to
/// rounding, and at one rank the fit's deviation from the measured compute is at most 1e-12. The
/// cost model with fixed constants (Helmholtz CHA.7d2, `Row::work_costs`, `Row::work_model`): a
/// level's constants per level, finite and non-negative; per rank the measured compute net of the
/// barriers and the modelled Σ α c from the counts; its deviation printed, not asserted. The rows no
/// block holds (Helmholtz CH8.2, `RankWork::rest`): per level within the counts, no leaf kind among
/// them, and the modelled compute the blocks' plus `modelled_rest` plus `per_call` to 1e-12.
fn check_work(world: &SimpleCommunicator) {
    let case = case(
        Workload::W1n { n: 3000 },
        (10.0, 0.0),
        Degrees::Tolerance(1e-3),
    );
    let problem = Problem::new(&case);
    let oracle = Oracle::sharded(complex_k(&case), &problem, case.gradients, 1, world);
    let row = run(&case, &problem, &oracle, 1, world).expect("the FMM runs");
    let ranks = world.size() as usize;
    assert_eq!(row.rank_work.len(), ranks, "a RankWork per rank");
    for (r, work) in row.rank_work.iter().enumerate() {
        assert_eq!(
            [
                work.counts.len(),
                work.seconds.len(),
                work.barriers.len(),
                work.rest.len()
            ],
            [row.levels; 4],
            "rank {r}'s levels"
        );
        // The rows no block holds (Helmholtz CH8.2): within the level's counts, none of the leaf
        // kinds (a leaf is in a block), and the modelled compute splits into the blocks', the
        // rest's and the per-call terms.
        for (l, (rest, counts)) in work.rest.iter().zip(&work.counts).enumerate() {
            assert!(
                rest.iter().zip(counts).all(|(r, c)| r <= c),
                "rank {r}, level {l}: the rest within the counts"
            );
            for kind in [
                OperatorKind::P2m,
                OperatorKind::L2p,
                OperatorKind::M2p,
                OperatorKind::P2p,
            ] {
                assert_eq!(
                    rest[kind as usize], 0,
                    "rank {r}, level {l}: {kind:?} in the rest"
                );
            }
        }
        let blocks = RankWork {
            counts: work
                .counts
                .iter()
                .zip(&work.rest)
                .map(|(c, r)| core::array::from_fn(|k| c[k] - r[k]))
                .collect(),
            ..RankWork::default()
        };
        let parts = blocks.modelled(&row.work_costs) - blocks.per_call(&row.work_costs)
            + work.modelled_rest(&row.work_costs)
            + work.per_call(&row.work_costs);
        let whole = work.modelled(&row.work_costs);
        assert!(
            (parts - whole).abs() <= 1e-12 * whole.max(1e-300),
            "rank {r}: the modelled compute in parts {parts}, whole {whole}"
        );
    }
    let slowest = |level: usize, kind: OperatorKind| {
        row.rank_work
            .iter()
            .map(|w| w.seconds[level][kind as usize])
            .fold(0.0f64, f64::max)
    };
    let summed = |level: usize, kind: OperatorKind| -> u64 {
        row.rank_work
            .iter()
            .map(|w| w.count(level, kind, M2lUnit::Pairs))
            .sum()
    };
    let others = [
        OperatorKind::P2m,
        OperatorKind::M2m,
        OperatorKind::L2l,
        OperatorKind::L2p,
        OperatorKind::P2l,
        OperatorKind::M2p,
    ];
    for l in 0..row.levels {
        assert_eq!(
            slowest(l, OperatorKind::M2l),
            row.m2l_seconds[l],
            "level {l}: M2L s"
        );
        assert_eq!(
            slowest(l, OperatorKind::P2p),
            row.p2p_seconds[l],
            "level {l}: P2P s"
        );
        assert_eq!(
            others.map(|kind| slowest(l, kind)),
            row.kind_seconds[l],
            "level {l}: the other kinds' s"
        );
        assert_eq!(
            summed(l, OperatorKind::P2p),
            row.near_interactions[l],
            "level {l}: P2P"
        );
        assert_eq!(
            [summed(l, OperatorKind::P2l), summed(l, OperatorKind::M2p)],
            row.far_interactions[l],
            "level {l}: P2L, M2P"
        );
        if ranks == 1 {
            assert_eq!(
                summed(l, OperatorKind::M2l),
                row.v_pairs[l] as u64,
                "level {l}: V pairs"
            );
        }
    }
    assert!(
        row.rank_work.iter().all(|w| w.compute() > 0.0),
        "every rank computes"
    );
    for unit in [M2lUnit::Pairs, M2lUnit::Boxes] {
        let fit = row.work_fit(unit);
        // The seconds of the (level, kind)s without a count, per rank: the fit cannot place them.
        let uncounted: Vec<f64> = row
            .rank_work
            .iter()
            .map(|w| {
                (0..row.levels)
                    .flat_map(|l| OperatorKind::ALL.map(|kind| (l, kind)))
                    .filter(|&(l, kind)| {
                        row.rank_work
                            .iter()
                            .map(|v| v.count(l, kind, unit))
                            .sum::<u64>()
                            == 0
                    })
                    .map(|(l, kind)| w.seconds[l][kind as usize])
                    .sum()
            })
            .collect();
        let close = |a: f64, b: f64| (a - b).abs() <= 1e-12 * b.abs().max(1e-30);
        let fitted: f64 = fit.fitted.iter().sum();
        let measured: f64 = fit.measured.iter().sum::<f64>() - uncounted.iter().sum::<f64>();
        assert!(
            close(fitted, measured),
            "{unit:?}: Σ fitted {fitted}, Σ measured {measured}"
        );
        if ranks == 1 {
            assert!(
                fit.error_max() <= 1e-12,
                "{unit:?}: one rank: deviation {:e} (uncounted {uncounted:?} s)",
                fit.error_max()
            );
            assert!(
                close(fit.fitted[0], fit.measured[0] - uncounted[0]),
                "{unit:?}: one rank: {:?} against {:?} less {uncounted:?}",
                fit.fitted,
                fit.measured
            );
        }
        let alphas = fit.alpha.iter().flatten().filter(|&&a| a > 0.0).count();
        assert!(alphas > 0, "{unit:?}: some constant");
        if world.rank() == 0 {
            println!(
                "work fit, {unit:?}, {ranks} rank(s): deviation {:.2e}, measured max / mean {:.3}, \
                 modelled {:.3}, uncounted {:.2e} s",
                fit.error_max(),
                fit.measured_imbalance(),
                fit.fitted_imbalance(),
                uncounted.iter().sum::<f64>()
            );
        }
    }
    // The cost model per level with fixed constants (Helmholtz CHA.7d2, `Row::work_costs`,
    // `Row::work_model`): one level's constants per level, finite and non-negative, some positive;
    // per rank the measured compute net of the barriers and the modelled Σ α c from the counts.
    assert_eq!(row.work_costs.len(), row.levels, "the model's levels");
    assert!(
        row.work_costs
            .iter()
            .flat_map(|c| c.alpha.iter().chain([&c.m2l_box, &c.m2l_call]))
            .all(|a| a.is_finite() && *a >= 0.0),
        "the model's constants {:?}",
        row.work_costs
    );
    let model = row.work_model();
    assert_eq!(model.measured.len(), ranks, "the model's ranks");
    for (r, work) in row.rank_work.iter().enumerate() {
        let net = work.compute() - work.barriers.iter().sum::<f64>();
        assert_eq!(
            model.measured[r], net,
            "rank {r}: the compute net of the barriers"
        );
        let modelled: f64 = 1e-9
            * (0..row.levels)
                .map(|l| {
                    let c = &row.work_costs[l];
                    let n = &work.counts[l];
                    OperatorKind::ALL
                        .map(|kind| c.alpha[kind as usize] * n[kind as usize] as f64)
                        .iter()
                        .sum::<f64>()
                        + c.m2l_boxes(n[8])
                })
                .sum::<f64>();
        assert!(
            (model.modelled[r] - modelled).abs() <= 1e-12 * modelled,
            "rank {r}: modelled {} against Σ α c {modelled}",
            model.modelled[r]
        );
    }
    assert!(
        model.modelled.iter().all(|&m| m > 0.0) && model.error_max().is_finite(),
        "the model's compute {:?}",
        model.modelled
    );
    if world.rank() == 0 {
        println!(
            "work model, {ranks} rank(s): deviation {:.3}, modelled / measured {:.3}, measured max / \
             mean {:.3}, modelled {:.3}",
            model.error_max(),
            model.ratio(),
            model.measured_imbalance(),
            model.modelled_imbalance()
        );
    }
}

/// The resident memory per node (Helmholtz CH8.0d; `Case::node_memory`): off in both
/// constructors; with the sampler on, the diagonal form's tables per node on W1 at 4,000 points,
/// kD = 60, 10⁻⁴: the same checksum and errors as without it (the sampler only reads `/proc`); on
/// Linux the node's sums consistent (the first and last at most the peak, the ranks' `VmHWM` read,
/// the node's used memory read), elsewhere `None`.
fn check_node_memory(world: &SimpleCommunicator) {
    let defaults = Case::defaults(Workload::W1, (10.0, 0.0), Degrees::Tolerance(1e-3));
    assert_eq!(defaults.node_memory, None, "Case::defaults'");
    let plain = Case {
        diagonal: HelmholtzDiagonal::Rule,
        node_tables: NodeTables::PerNode,
        ..case(
            Workload::W1n { n: 4000 },
            (60.0, 0.0),
            Degrees::Tolerance(1e-4),
        )
    };
    assert_eq!(plain.node_memory, None, "Case::new's");
    let sampled = Case {
        node_memory: Some(Duration::from_millis(1)),
        ..plain.clone()
    };
    let problem = Problem::new(&plain);
    let oracle = Oracle::sharded(complex_k(&plain), &problem, plain.gradients, 1, world);
    let row_plain = run(&plain, &problem, &oracle, 1, world).expect("the FMM runs");
    let row = run(&sampled, &problem, &oracle, 1, world).expect("the FMM runs");
    assert_eq!(row.checksum, row_plain.checksum);
    assert_eq!(row.errors, row_plain.errors);
    assert_eq!(row_plain.node_memory, None);
    if cfg!(target_os = "linux") {
        let m = row.node_memory.expect("Linux reads Pss");
        assert!(m.nodes >= 1 && m.ranks >= 1 && m.ranks <= world.size() as usize);
        assert!(m.samples >= 2 * m.ranks, "{m:?}");
        assert!(
            m.pss[0] > 0 && m.pss[0] <= m.pss[1] && m.pss[2] <= m.pss[1],
            "{m:?}"
        );
        // Not `hwm_sum >= pss[0]`: `VmHWM` comes from the kernel's per-thread RSS counters, which
        // lag the pages (Kathleen job 690393: 113.1 MB against a Pss of 115.4 MB), while `Pss` walks
        // the page tables.
        assert!(m.hwm_sum > 0, "{m:?}");
        let used = m.used.expect("the node's first rank reads /proc/meminfo");
        assert!(used[0] <= used[1] && used[2] <= used[1], "{m:?}");
    } else {
        assert_eq!(row.node_memory, None);
    }
}

/// The Rotation M2L by pairs (Helmholtz CH4.0i) on W1 at kD = 30: `None` in `Case::new` (the
/// library's `Auto`); by pairs at 2 threads the checksum and errors of by boxes, every level
/// with V pairs reported by pairs, none by boxes.
fn check_rcr_split(world: &SimpleCommunicator) {
    let auto = case(Workload::W1, (30.0, 0.0), Degrees::Tolerance(1e-3));
    assert_eq!(auto.rcr_split, None, "Case::new's");
    let boxes = Case {
        rcr_split: Some(RcrSplit::Boxes),
        ..auto.clone()
    };
    let pairs = Case {
        rcr_split: Some(RcrSplit::Pairs),
        ..auto.clone()
    };
    let problem = Problem::new(&auto);
    let oracle = Oracle::sharded(complex_k(&auto), &problem, auto.gradients, 2, world);
    let row_boxes = run(&boxes, &problem, &oracle, 2, world).expect("the FMM runs");
    let row_pairs = run(&pairs, &problem, &oracle, 2, world).expect("the FMM runs");
    let row_auto = run(&auto, &problem, &oracle, 2, world).expect("the FMM runs");
    assert_eq!(row_auto.rcr_split, RcrSplit::Auto);
    assert_eq!(row_boxes.rcr_split, RcrSplit::Boxes);
    assert_eq!(row_pairs.rcr_split, RcrSplit::Pairs);
    for l in 0..row_pairs.levels {
        assert!(!row_boxes.rcr_by_pairs[l], "level {l} by pairs");
        assert_eq!(
            row_pairs.rcr_by_pairs[l],
            row_pairs.v_pairs[l] > 0,
            "level {l}"
        );
    }
    for row in [&row_pairs, &row_auto] {
        assert_eq!(row.checksum, row_boxes.checksum);
        assert_eq!(row.errors, row_boxes.errors);
    }
}

/// The W and X pairs as near pairs (Helmholtz CH4.0d3) on W4's clusters (N = 2,000, kD = 10;
/// an adaptive tree): off in `Case::new` with nothing offered; at `inf` every W and X pair
/// between leaves converted, the P2L and M2P interactions fewer and the near interactions
/// more than off, the errors within 1.1× the rule off's.
fn check_near_wx(world: &SimpleCommunicator) {
    let off = case(
        Workload::W4 {
            distribution: Distribution::Clusters,
            n: 2000,
        },
        (10.0, 0.0),
        Degrees::Tolerance(1e-3),
    );
    assert_eq!(off.near_wx, WxNear::Off, "Case::new's");
    let on = Case {
        near_wx: WxNear::Crossovers {
            w: f64::INFINITY,
            x: f64::INFINITY,
        },
        max_points_per_leaf: Some(16),
        ..off.clone()
    };
    let off = Case {
        max_points_per_leaf: Some(16),
        ..off
    };
    let problem = Problem::new(&off);
    let oracle = Oracle::sharded(complex_k(&off), &problem, off.gradients, 2, world);
    let row_off = run(&off, &problem, &oracle, 1, world).expect("the FMM runs");
    let row_on = run(&on, &problem, &oracle, 1, world).expect("the FMM runs");
    assert_eq!(row_off.near_wx, WxNear::Off);
    assert_eq!(row_on.near_wx, on.near_wx);
    let [w, w_converted, x, x_converted] = row_on.wx_near;
    assert!(
        w + x > 0 && w_converted == w && x_converted == x,
        "{:?}",
        row_on.wx_near
    );
    assert_eq!(row_off.wx_near[1] + row_off.wx_near[3], 0);
    let far = |row: &Row| row.far_interactions.iter().flatten().sum::<u64>();
    assert!(
        far(&row_on) < far(&row_off),
        "{} {}",
        far(&row_on),
        far(&row_off)
    );
    let near = |row: &Row| row.near_interactions.iter().sum::<u64>();
    assert!(near(&row_on) > near(&row_off));
    for (on, off) in row_on.errors.iter().zip(&row_off.errors) {
        assert!(
            on[0] <= 1.1 * off[0] && on[1] <= 1.1 * off[1],
            "{on:?}, {off:?}"
        );
    }
}

/// The near rules' constants (Helmholtz CH2.1d3c1) on Yukawa's W4 clusters at κD = 10, 10⁻³, under
/// the library's defaults (the V, W and X rules of the cost model): unnamed, the machine class's
/// for Yukawa (`v_costs_for`, `wx_costs_for`; the W and X crossovers per level by hand at the
/// degrees as run); the complex path's named (`Case::{v_costs, wx_costs}`, the example's
/// `--near-costs complex`) reported as named, with their own crossovers; both within 1.1× the
/// errors of the rules off. And `YukawaVPrice` (Helmholtz CH2.1d3c2): `Before` by default,
/// `Chosen` named reported with its M2L per level, `Before`'s checksum where it built no second
/// plan, within ε.
fn check_near_costs(world: &SimpleCommunicator) {
    let isa = Isa::detect();
    let workload = Workload::W4 {
        distribution: Distribution::Clusters,
        n: 2000,
    };
    let defaults = Case::defaults(workload, (0.0, 10.0), Degrees::Tolerance(1e-3));
    assert_eq!((defaults.v_costs, defaults.wx_costs), (None, None));
    let off = Case {
        near_v: VNear::Off,
        near_wx: WxNear::Off,
        ..defaults.clone()
    };
    let complex = Case {
        v_costs: Some(v_costs(isa)),
        wx_costs: Some(wx_costs(isa)),
        ..defaults.clone()
    };
    let problem = Problem::new(&defaults);
    let oracle = Oracle::sharded(complex_k(&defaults), &problem, defaults.gradients, 2, world);
    let row_off = run(&off, &problem, &oracle, 1, world).expect("the FMM runs");
    for (case, costs, named) in [
        (
            &defaults,
            (
                v_costs_for(WavenumberKind::Yukawa, isa),
                wx_costs_for(WavenumberKind::Yukawa, isa),
            ),
            false,
        ),
        (&complex, (v_costs(isa), wx_costs(isa)), true),
    ] {
        let row = run(case, &problem, &oracle, 1, world).expect("the FMM runs");
        assert_eq!(row.near_costs_named, named);
        let by_hand: Vec<[f64; 2]> = row
            .degrees
            .iter()
            .map(|&p| wx_crossovers(&costs.1, &costs.0, p))
            .collect();
        assert_eq!(row.wx_crossovers, by_hand, "named {named}");
        for (on, off) in row.errors.iter().zip(&row_off.errors) {
            assert!(
                on[0] <= 1.1 * off[0] && on[1] <= 1.1 * off[1],
                "named {named}: {on:?}, {off:?}"
            );
        }
    }
    // The V rule priced by the M2L run (Helmholtz CH2.1d3c2): the default `Before` reports no
    // planned M2L; `Chosen` one per level, `Before`'s checksum without a second plan, within ε.
    let before = run(&defaults, &problem, &oracle, 1, world).expect("the FMM runs");
    assert_eq!(before.yukawa_v_price, YukawaVPrice::Before);
    assert!(before.yukawa_planned_m2l.is_empty() && !before.yukawa_replanned);
    let chosen = Case {
        yukawa_v_price: Some(YukawaVPrice::Chosen),
        ..defaults.clone()
    };
    let row = run(&chosen, &problem, &oracle, 1, world).expect("the FMM runs");
    assert_eq!(row.yukawa_v_price, YukawaVPrice::Chosen);
    assert_eq!(row.yukawa_planned_m2l.len(), row.degrees.len());
    if !row.yukawa_replanned {
        assert_eq!(row.checksum, before.checksum, "one plan: Before's output");
    }
    for (on, off) in row.errors.iter().zip(&row_off.errors) {
        assert!(on[0] < 1e-3 && on[1] < 1e-3, "chosen: {on:?}");
        if world.rank() == 0 {
            println!(
                "Yukawa's V rule by the M2L run (second plan {}): {on:?}, the rules off {off:?}",
                row.yukawa_replanned
            );
        }
    }
}

/// The leaf size and c_leaf (Helmholtz CH4.0d3) on W1 at kD = 100 (leaves on the leaf
/// rule's level at 64 points per leaf): the library's as built by default (the leaf size
/// rule's and `DEFAULT_C_LEAF`), named values as built, the leaves per level summing to the
/// leaves and the occupied ones to at most those, the phase bound within 22 c_leaf without V
/// pairs made near and twice that with them, and c_leaf = 2 putting the leaf rule's level
/// one level coarser than 1.
fn check_leaves(world: &SimpleCommunicator) {
    let default = Case::new(Workload::W1, (100.0, 0.0), Degrees::Tolerance(1e-3));
    assert_eq!(default.max_points_per_leaf, None, "the library's");
    assert_eq!(default.c_leaf, None, "the library's");
    let problem = Problem::new(&default);
    let oracle = Oracle::sharded(complex_k(&default), &problem, default.gradients, 2, world);
    let row = run(&default, &problem, &oracle, 1, world).expect("the FMM runs");
    assert_eq!(row.c_leaf, tetraleaf_exec::helmholtz::rules::DEFAULT_C_LEAF);
    assert_eq!(
        row.max_points_per_leaf,
        tetraleaf_exec::helmholtz::rules::default_max_points_per_leaf(Some(1e-3), Isa::detect())
    );
    let narrow = Case {
        max_points_per_leaf: Some(64),
        c_leaf: Some(tetraleaf_exec::helmholtz::rules::D11_C_LEAF),
        ..default.clone()
    };
    let narrow = run(&narrow, &problem, &oracle, 1, world).expect("the FMM runs");
    assert_eq!((narrow.max_points_per_leaf, narrow.c_leaf), (64, 1.0));
    let named = Case {
        max_points_per_leaf: Some(256),
        c_leaf: Some(2.0),
        ..default.clone()
    };
    let wide = run(&named, &problem, &oracle, 1, world).expect("the FMM runs");
    assert_eq!((wide.max_points_per_leaf, wide.c_leaf), (256, 2.0));
    assert_eq!(
        wide.min_leaf_level + 1,
        narrow.min_leaf_level,
        "one level coarser"
    );
    let near = Case {
        near_v: VNear::Crossover(f64::INFINITY),
        ..default.clone()
    };
    let converted = run(&near, &problem, &oracle, 1, world).expect("the FMM runs");
    for (row, span) in [(&row, 2.0), (&narrow, 2.0), (&wide, 2.0), (&converted, 4.0)] {
        assert_eq!(row.leaves_by_level.len(), row.levels);
        let leaves: usize = row.leaves_by_level.iter().map(|c| c[0]).sum();
        assert_eq!(leaves, row.leaves);
        assert!(row.leaves_by_level.iter().all(|c| c[1] <= c[0]));
        assert_eq!(row.kind_seconds.len(), row.levels);
        assert_eq!(row.far_leaf_entries.len(), row.levels);
        // Every level with leaves holding points ran L2P (its fourth kind) and, since sources
        // equal targets, P2M (its first; the table "Translations and leaf expansions", Helmholtz
        // CH4.9a1); M2M and L2L ran on some level.
        assert!(
            (0..row.levels).all(|l| row.leaves_by_level[l][1] == 0
                || (row.kind_seconds[l][3] > 0.0 && row.kind_seconds[l][0] > 0.0)),
            "{:?}",
            row.kind_seconds
        );
        assert!(
            row.kind_seconds.iter().any(|k| k[1] > 0.0)
                && row.kind_seconds.iter().any(|k| k[2] > 0.0),
            "{:?}",
            row.kind_seconds
        );
        assert!(row.leaves_by_level.iter().map(|c| c[1]).sum::<usize>() > 0);
        let phase = row.phase_bound(100.0);
        assert!(
            phase > 0.0 && phase <= span * 11.0 * row.c_leaf,
            "{phase} at c_leaf {}",
            row.c_leaf
        );
        for e in row.errors.last().expect("an entry over all vectors") {
            assert!(*e < 1e-3, "{e:e}");
        }
    }
    assert!(converted.v_near[1] > 0);
}

/// The V pairs as near pairs (Helmholtz CH4.0d2) on W1 at kD = 30 under Rotation: off by
/// default with nothing offered; every V pair between leaves converted at `inf`, fewer V
/// pairs and more near interactions than off, the errors within 1.1× the rule off's, and
/// the P2P timed on every level with interactions.
fn check_near_v(world: &SimpleCommunicator) {
    let off = case(Workload::W1, (30.0, 0.0), Degrees::Tolerance(1e-3));
    assert_eq!(off.near_v, VNear::Off, "Case::new's");
    let on = Case {
        near_v: VNear::Crossover(f64::INFINITY),
        ..off.clone()
    };
    let problem = Problem::new(&off);
    let oracle = Oracle::sharded(complex_k(&off), &problem, off.gradients, 2, world);
    let row_off = run(&off, &problem, &oracle, 1, world).expect("the FMM runs");
    let row_on = run(&on, &problem, &oracle, 1, world).expect("the FMM runs");
    assert_eq!(row_off.near_v, VNear::Off);
    assert_eq!(row_off.v_near, [0, 0]);
    assert_eq!(row_on.near_v, on.near_v);
    assert!(
        row_on.v_near[0] > 0 && row_on.v_near[1] == row_on.v_near[0],
        "{:?}",
        row_on.v_near
    );
    let pairs = |row: &Row| row.v_pairs.iter().sum::<usize>();
    assert_eq!(
        pairs(&row_on) + row_on.v_near[1],
        pairs(&row_off),
        "V pairs"
    );
    let interactions = |row: &Row| row.near_interactions.iter().sum::<u64>();
    assert!(interactions(&row_on) > interactions(&row_off));
    for (on, off) in row_on.errors.iter().zip(&row_off.errors) {
        assert!(
            on[0] <= 1.1 * off[0] && on[1] <= 1.1 * off[1],
            "{on:?}, {off:?}"
        );
    }
    for row in [&row_on, &row_off] {
        assert_eq!(row.p2p_seconds.len(), row.levels);
        assert!(
            (0..row.levels).all(|l| row.near_interactions[l] == 0 || row.p2p_seconds[l] > 0.0),
            "{:?}",
            row.p2p_seconds
        );
        // Summed over the ranks, every point sent is received.
        assert_eq!(row.source_points[0], row.source_points[1]);
    }
    if world.size() == 1 {
        assert_eq!(row_on.source_points, [0, 0], "one rank exchanges no point");
    }
    assert!(row_on.remote_multipoles <= row_off.remote_multipoles);
}

/// The empty-box rule (Helmholtz CH4.0d1) on W1 at kD = 30 under Rotation (leaves on
/// level 3, most of it empty): on by default, with entries left out and fewer V pairs than
/// off, the same errors, and nothing left out with it off.
fn check_empty_boxes(world: &SimpleCommunicator) {
    let on = case(Workload::W1, (30.0, 0.0), Degrees::Tolerance(1e-3));
    assert!(on.empty_boxes, "the library's default");
    let off = Case {
        empty_boxes: false,
        ..on.clone()
    };
    let problem = Problem::new(&on);
    let oracle = Oracle::sharded(complex_k(&on), &problem, on.gradients, 2, world);
    let row_on = run(&on, &problem, &oracle, 1, world).expect("the FMM runs");
    let row_off = run(&off, &problem, &oracle, 1, world).expect("the FMM runs");
    assert!(row_on.empty_boxes && !row_off.empty_boxes);
    assert!(
        row_on.left_out[0] > 0 && row_on.left_out[5] > 0,
        "{:?}",
        row_on.left_out
    );
    assert_eq!(row_off.left_out, [0; 8]);
    let pairs = |row: &Row| row.v_pairs.iter().sum::<usize>();
    assert!(pairs(&row_on) < pairs(&row_off), "V pairs");
    assert_eq!(
        row_on.errors, row_off.errors,
        "the rule leaves out exact zeros"
    );
    if world.size() == 1 {
        assert_eq!(
            row_on.remote_multipoles, 0,
            "one rank reads no other's multipole"
        );
    }
    assert!(row_on.remote_multipoles <= row_off.remote_multipoles);
    check_levels(&row_on);
}

/// The smooth densities (Helmholtz CH4.0b) on W1 at kD = 10: the plane wave's trace
/// q_j = e^{ik d·x_j} through `check_fmm`, the constant density (real charges) within ε;
/// §9.1's random charges the same problem with the density named; on W1 at kD = 20 a named
/// domain with a margin and a tree of one leaf level (no leaf size bound) within ε, the
/// domain and the leaves as named.
fn check_densities(world: &SimpleCommunicator) {
    let case = case(Workload::W1, (10.0, 0.0), Degrees::Tolerance(1e-3));
    // §9.1's charges as before the field: Re q then Im q from the generator of seed + 1.
    let random = Problem::new(&case);
    let mut rng = SplitMix64::new(case.seed + 1);
    assert_eq!(random.re[0], points::charges(&mut rng, random.len()));
    assert_eq!(random.im[0], points::charges(&mut rng, random.len()));
    let wave = Case {
        density: Density::PlaneWave,
        ..case.clone()
    };
    let problem = Problem::new(&wave);
    for (i, x) in problem.points.iter().enumerate() {
        let phase = 10.0 * (0..3).map(|a| PLANE_WAVE_DIRECTION[a] * x[a]).sum::<f64>();
        assert_eq!(problem.re[0][i], phase.cos());
        assert_eq!(problem.im[0][i], phase.sin());
    }
    check_fmm(world, &wave);
    let mut constant = Case {
        density: Density::Constant,
        ..case.clone()
    };
    constant.charges = ChargeKind::Real;
    let problem = Problem::new(&constant);
    assert!(problem.re[0].iter().all(|&q| q == 1.0));
    let oracle = Oracle::sharded(complex_k(&constant), &problem, true, 2, world);
    let row = run(&constant, &problem, &oracle, 2, world).expect("the FMM runs");
    let one = run(&constant, &problem, &oracle, 1, world).expect("the FMM runs");
    assert_eq!(one.checksum, row.checksum, "threads change the output");
    assert!(
        row.errors[0][0] <= 1e-3 && row.errors[0][1] <= 1e-3,
        "{:?}",
        row.errors
    );
    for name in ["random", "planewave", "constant"] {
        assert_eq!(Density::from_name(name).map(|d| d.name()), Some(name));
    }

    // At kD = 20 the leaf rule puts the leaves on level 2 of the domain of side 1.2.
    let named = Case {
        k: (20.0, 0.0),
        domain: Some([-0.1, -0.1, -0.1, 1.1, 1.1, 1.1]),
        max_points_per_leaf: Some(usize::MAX),
        ..case.clone()
    };
    let problem = Problem::new(&named);
    let oracle = Oracle::sharded(complex_k(&named), &problem, true, 2, world);
    let run = run_output(&named, &problem, &oracle, 1, world).expect("the FMM runs");
    assert!(run.row.errors[0][0] <= 1e-3 && run.row.errors[0][1] <= 1e-3);
    check_levels(&run.row);
    assert_eq!(run.domain.lower(), [-0.1; 3]);
    assert!((run.domain.side() - 1.2).abs() < 1e-15);
    // One leaf level: every box above the deepest level L that holds points is refined, so
    // the leaves, empty ones included, are Σ_{l<L} 8 occ(l) − Σ_{0<l<L} occ(l); a bound of 16
    // points per leaf refines further.
    let deepest = run.row.levels - 1;
    let occupied = |level: usize| {
        let grid = Grid {
            domain: run.domain,
            level,
        };
        let mut keys: Vec<u64> = problem.points.iter().map(|&x| grid.box_of(x)).collect();
        keys.sort_unstable();
        keys.dedup();
        keys.len()
    };
    let children: usize = (0..deepest).map(|l| 8 * occupied(l)).sum();
    let refined: usize = (1..deepest).map(occupied).sum();
    assert_eq!(run.row.leaves, children - refined);
    let fine = Case {
        max_points_per_leaf: Some(16),
        ..named.clone()
    };
    let refined = run_output(&fine, &problem, &oracle, 1, world).expect("the FMM runs");
    assert!(refined.row.leaves > run.row.leaves);
}

/// The box study's measures (Helmholtz CH4.0b) on W1 at kD = 10 on one rank (each rank its
/// own): the reference at every point equals the sharded oracle at the samples bit for bit,
/// and a per-box sample the reference at every point at its targets; the box measure is the
/// FMM3D comparison's `crosscheck` against the same reference bit for bit, its ℓ2 errors to
/// rounding.
fn check_box_study(world: &SimpleCommunicator) {
    let case = case(Workload::W1, (10.0, 0.0), Degrees::Tolerance(1e-3));
    let problem = Problem::new(&case);
    let k = complex_k(&case);
    let oracle = Oracle::sharded(k, &problem, true, 2, world);
    let every = Reference::every(k, &problem, 0, 3);
    assert_eq!(every.targets, (0..problem.len()).collect::<Vec<_>>());
    assert_eq!(every, Reference::every(k, &problem, 0, 1), "threads");
    for (s, &i) in problem.sample.iter().enumerate() {
        assert_eq!(every.potential[i], oracle.potential[0][s]);
        assert_eq!(every.gradient[i], oracle.gradient[0][s]);
    }

    let one = SimpleCommunicator::self_comm();
    let run = run_output(&case, &problem, &oracle, 2, &one).expect("the FMM runs");
    let grid = Grid {
        domain: run.domain,
        level: run.row.levels - 1,
    };
    let targets = box_sample(&problem.points, &problem.sample[..10], &grid, 2, 7);
    let sampled = Reference::at(k, &problem, 0, targets.clone(), 2);
    assert_eq!(sampled.targets, targets);
    for (j, &i) in targets.iter().enumerate() {
        assert_eq!(sampled.potential[j], every.potential[i]);
        assert_eq!(sampled.gradient[j], every.gradient[i]);
    }

    let errors = Errors::of(&run.output, 0, &every);
    let boxes = errors.boxes(&every, &problem.points, &grid);
    let full = Values {
        potential: every.potential.clone(),
        gradient: every.gradient.clone(),
    };
    let all = 0..problem.len();
    let check = crosscheck(&run.output, 0, &problem, &all, &full, &grid, &one);
    let ours: Vec<(u64, [f64; 2])> = boxes.iter().map(|b| (b.key, b.error)).collect();
    assert_eq!(ours, check.boxes);
    let l2 = errors.l2(&every);
    for (ours, theirs) in l2.iter().zip(check.errors) {
        assert!((ours - theirs).abs() <= 1e-12 * theirs);
    }
    assert!(boxes.iter().all(|b| b.targets > 0));
    assert_eq!(
        boxes.iter().map(|b| b.targets).sum::<usize>(),
        problem.len()
    );
}

/// A row's φ step as built (Helmholtz CH4.6a2): the setting `step`, and on each level `step`
/// exactly where the level took diagonal classes (on one machine class every rank's rustfft
/// agrees, so no level falls back to the product), none elsewhere.
fn check_phi_steps(row: &Row, step: HelmholtzPhiStep) {
    assert_eq!(row.phi_step, step);
    assert_eq!(row.phi_steps.len(), row.levels);
    for l in 0..row.levels {
        let want = (row.diagonal_classes[l] > 0).then_some(step);
        assert_eq!(row.phi_steps[l], want, "level {l}");
    }
}

/// rustfft's φ step in the harness (Helmholtz CH4.6a2, feature `rustfft`): `case` (with the
/// diagonal form) under `HelmholtzPhiStep::RustFft` against its product row `product`: every
/// diagonal level on rustfft, the same classes and pairs (the time rule's costs are the
/// product's), the errors within 1.01× (CH4.6a1's FMM bound), 1 and 2 threads the same checksum.
#[cfg(feature = "rustfft")]
fn check_rustfft(
    case: &Case,
    product: &Row,
    problem: &Problem,
    oracle: &Oracle,
    world: &SimpleCommunicator,
) {
    let fft = Case {
        phi_step: HelmholtzPhiStep::RustFft,
        ..case.clone()
    };
    let row = run(&fft, problem, oracle, 1, world).expect("the FMM runs");
    let row_two = run(&fft, problem, oracle, 2, world).expect("the FMM runs");
    check_phi_steps(&row, HelmholtzPhiStep::RustFft);
    assert_eq!(row.diagonal_classes, product.diagonal_classes);
    assert_eq!(row.diagonal_pairs, product.diagonal_pairs);
    assert_eq!(row.diagonal_conversions, product.diagonal_conversions);
    for (got, want) in row.errors.iter().zip(&product.errors) {
        assert!(
            got[0] <= 1.01 * want[0] && got[1] <= 1.01 * want[1],
            "rustfft: {got:?} against the product's {want:?}"
        );
    }
    assert_eq!(row_two.checksum, row.checksum);
    if world.rank() == 0 {
        println!(
            "rustfft: levels {:?}, errors {:?} against the product's {:?}",
            row.phi_steps, row.errors, product.errors
        );
    }
}

/// The diagonal M2L (Helmholtz CH4.2b2) on W1 at kD = 30, ε = 10⁻⁴: off in `Case::new`, no
/// level and no columns; by the rule some level takes it, the row's columns the operator's
/// counts and times (pairs on the level's V pairs, signatures and conversions back, the parts
/// timed, the multiply-adds and build), the errors within 1.1× Rotation's without it, and the
/// same checksum at 1 and 2 threads; the same with interpolated transfer functions (Helmholtz
/// CH4.2c2), its classes at most the direct build's per level; the φ step as built (Helmholtz
/// CH4.6a2), and with the feature `rustfft` that step on the interpolated case.
fn check_diagonal(world: &SimpleCommunicator) {
    let off = case(Workload::W1, (30.0, 0.0), Degrees::Tolerance(1e-4));
    assert_eq!(off.diagonal, HelmholtzDiagonal::Off, "Case::new's");
    let on = Case {
        diagonal: HelmholtzDiagonal::Rule,
        ..off.clone()
    };
    let problem = Problem::new(&off);
    let oracle = Oracle::sharded(complex_k(&off), &problem, off.gradients, 2, world);
    let row_off = run(&off, &problem, &oracle, 1, world).expect("the FMM runs");
    let row_on = run(&on, &problem, &oracle, 1, world).expect("the FMM runs");
    let row_two = run(&on, &problem, &oracle, 2, world).expect("the FMM runs");
    assert_eq!(row_off.diagonal, HelmholtzDiagonal::Off);
    assert_eq!(row_on.diagonal, HelmholtzDiagonal::Rule);
    assert!(row_off.diagonal_classes.iter().all(|&c| c == 0));
    assert!(row_off.diagonal_seconds.iter().flatten().all(|&t| t == 0.0));
    let levels: Vec<usize> = (0..row_on.levels)
        .filter(|&l| row_on.diagonal_classes[l] > 0)
        .collect();
    assert!(!levels.is_empty(), "no level took the diagonal form");
    for &l in &levels {
        let [diagonal, rcr] = row_on.diagonal_pairs[l];
        let [forward, back] = row_on.diagonal_conversions[l];
        let [signatures, targets, s2f, pairs, f2r, rcr_s] = row_on.diagonal_seconds[l];
        // On one rank the level call's pairs are the plan's (on several, a replicated top
        // box's rows run on every rank).
        if world.size() == 1 {
            assert_eq!(diagonal + rcr, row_on.v_pairs[l], "level {l}");
            assert!(back <= row_on.v_targets[l], "level {l}");
        }
        assert!(diagonal > 0 && forward > 0 && back > 0, "level {l}");
        assert!(forward <= diagonal, "level {l}");
        assert!(signatures > 0.0 && targets > 0.0 && s2f > 0.0 && pairs > 0.0 && f2r > 0.0);
        assert_eq!(rcr_s > 0.0, rcr > 0, "level {l}");
        // Each column is the slowest rank's, so on several ranks the passes' sum may exceed the
        // M2L's maximum.
        if world.size() == 1 {
            assert!(signatures + targets <= row_on.m2l_seconds[l], "level {l}");
        }
        assert!(row_on.diagonal_multiply_adds[l] > 0, "level {l}");
        assert!(
            row_on.diagonal_build[l].iter().all(|&t| t > 0.0),
            "level {l}"
        );
    }
    for l in (0..row_on.levels).filter(|l| !levels.contains(l)) {
        assert_eq!(row_on.diagonal_pairs[l], [0, 0], "level {l}");
        assert_eq!(row_on.diagonal_multiply_adds[l], 0, "level {l}");
    }
    let diagonal = BUILD_PARTS
        .iter()
        .position(|&p| p == "diagonal tables")
        .expect("a part");
    // Off, the rule's choice of no level is timed too (a fraction of a microsecond).
    assert!(row_on.build_parts[diagonal] > row_off.build_parts[diagonal]);
    for (got, want) in row_on.errors.iter().zip(&row_off.errors) {
        assert!(
            got[0] <= 1.1 * want[0] && got[1] <= 1.1 * want[1],
            "{got:?} against {want:?}"
        );
    }
    assert_eq!(row_two.checksum, row_on.checksum);
    if world.rank() == 0 {
        println!(
            "diagonal on W1 at kD = 30, 1e-4: levels {levels:?}, classes {:?}, errors {:?} \
             against {:?}",
            row_on.diagonal_classes, row_on.errors, row_off.errors
        );
    }
    // The interpolated build (Helmholtz CH4.2c2): reported, its classes at most the direct
    // build's per level, within 1.1× Rotation's errors, 1 and 2 threads the same checksum.
    assert_eq!(off.diagonal_build, TransferBuild::Direct, "Case::new's");
    assert_eq!(row_on.diagonal_build_kind, TransferBuild::Direct);
    let interpolated = Case {
        diagonal_build: TransferBuild::Interpolated,
        ..on.clone()
    };
    let row_i = run(&interpolated, &problem, &oracle, 1, world).expect("the FMM runs");
    let row_i_two = run(&interpolated, &problem, &oracle, 2, world).expect("the FMM runs");
    assert_eq!(row_i.diagonal_build_kind, TransferBuild::Interpolated);
    assert!(
        row_i
            .diagonal_classes
            .iter()
            .zip(&row_on.diagonal_classes)
            .all(|(i, d)| i <= d),
        "{:?} against {:?}",
        row_i.diagonal_classes,
        row_on.diagonal_classes
    );
    assert!(row_i.diagonal_classes.iter().any(|&c| c > 0));
    for (got, want) in row_i.errors.iter().zip(&row_off.errors) {
        assert!(
            got[0] <= 1.1 * want[0] && got[1] <= 1.1 * want[1],
            "interpolated: {got:?} against {want:?}"
        );
    }
    assert_eq!(row_i_two.checksum, row_i.checksum);
    if world.rank() == 0 {
        println!(
            "interpolated: classes {:?}, errors {:?}",
            row_i.diagonal_classes, row_i.errors
        );
    }
    // The φ step (Helmholtz CH4.6a2): the setting and each level's step as built, the product
    // by default; with the feature `rustfft`, rustfft on every diagonal level.
    assert_eq!(off.phi_step, HelmholtzPhiStep::Product, "Case::new's");
    assert!(row_off.phi_steps.iter().all(Option::is_none));
    check_phi_steps(&row_i, HelmholtzPhiStep::Product);
    #[cfg(feature = "rustfft")]
    check_rustfft(&interpolated, &row_i, &problem, &oracle, world);
    // The time rule (Helmholtz CH4.3b1): reported, its levels a subset of the rule's with the
    // same classes, within 1.1× Rotation's errors; the model's columns on every level: k a
    // from the level's circumradius, the bound's classes the rule's where it took a level,
    // the modelled seconds positive where the level has V pairs.
    assert_eq!(off.diagonal_costs, None, "Case::new's");
    let auto = Case {
        diagonal: HelmholtzDiagonal::Auto,
        ..on.clone()
    };
    let row_a = run(&auto, &problem, &oracle, 1, world).expect("the FMM runs");
    assert_eq!(row_a.diagonal, HelmholtzDiagonal::Auto);
    for l in 0..row_a.levels {
        let taken = row_a.diagonal_classes[l];
        assert!(
            taken == 0 || taken == row_on.diagonal_classes[l],
            "level {l}"
        );
        let [ka, bound, diagonal, rcr, waves] = row_a.diagonal_model[l];
        let expected = 30.0 * row_a.circumradii[l];
        assert!((ka - expected).abs() <= 1e-12 * expected, "level {l}");
        if l >= 2 && row_on.diagonal_classes[l] > 0 {
            assert_eq!(bound as usize, row_on.diagonal_classes[l], "level {l}");
        }
        if l >= 2 && row_a.v_pairs[l] > 0 {
            assert!(diagonal > 0.0 && rcr > 0.0 && waves > 0.0, "level {l}");
        }
    }
    for (got, want) in row_a.errors.iter().zip(&row_off.errors) {
        assert!(
            got[0] <= 1.1 * want[0] && got[1] <= 1.1 * want[1],
            "time rule: {got:?} against {want:?}"
        );
    }
    if world.rank() == 0 {
        println!(
            "time rule: classes {:?}, model {:?}, errors {:?}",
            row_a.diagonal_classes, row_a.diagonal_model, row_a.errors
        );
    }
    // The time rule at matched accuracy (Helmholtz CH4.3b2a): under Auto at 10⁻⁷, where the
    // waves raise their levels, at the costs that force the form and RCR. The costs reported,
    // the degrees the defaults', some level taken from the waves, within 1.1× the defaults'
    // errors.
    let epsilon = 1e-7;
    let defaults = Case {
        m2l: HelmholtzM2l::Auto,
        degrees: Degrees::Tolerance(epsilon),
        diagonal_build: TransferBuild::Interpolated,
        ..off.clone()
    };
    let problem = Problem::new(&defaults);
    let oracle = Oracle::sharded(complex_k(&defaults), &problem, defaults.gradients, 2, world);
    let row_d = run(&defaults, &problem, &oracle, 1, world).expect("the FMM runs");
    assert!(
        row_d.plane_wave.iter().any(Option::is_some),
        "the defaults run waves"
    );
    for (name, costs) in [("form", FORM_COSTS), ("rcr", RCR_COSTS)] {
        let forced = Case {
            diagonal: HelmholtzDiagonal::Auto,
            diagonal_costs: Some(costs),
            ..defaults.clone()
        };
        let row = run(&forced, &problem, &oracle, 1, world).expect("the FMM runs");
        assert_eq!(row.diagonal_costs, costs, "{name}");
        assert_eq!(row.degrees, row_d.degrees, "{name}: the defaults' degrees");
        assert!(
            row.taken_from_waves.iter().any(|&t| t),
            "{name}: no level taken from the waves"
        );
        for l in 0..row.levels {
            if row.taken_from_waves[l] {
                assert!(row_d.plane_wave[l].is_some(), "{name}, level {l}");
                assert!(row.plane_wave[l].is_none(), "{name}, level {l}");
                assert_eq!(
                    row.diagonal_classes[l] > 0,
                    name == "form",
                    "{name}, level {l}: the form at form costs, RCR at RCR costs"
                );
            }
        }
        for (got, want) in row.errors.iter().zip(&row_d.errors) {
            let within = |g: f64, w: f64| g <= 1.1 * w;
            assert!(
                within(got[0], want[0]) && within(got[1], want[1]),
                "{name}: {got:?} against the defaults' {want:?}"
            );
        }
        if world.rank() == 0 {
            println!(
                "time rule at {name} costs, ε {epsilon:e}: taken from the waves {:?}, classes \
                 {:?}, errors {:?} against the defaults' {:?}",
                row.taken_from_waves, row.diagonal_classes, row.errors, row_d.errors
            );
        }
    }
    // The V rule after the plan (Helmholtz CH4.3b2b, CH4.3b2d): under the defaults at 10⁻⁷ with
    // the cost model's V rule, `RaisedLevels` (`AllLevels` until CHA.5b) keeps the crossovers
    // before the plan, raises those of the raised levels that keep their waves (none falls),
    // builds the plan again (its part timed),
    // converts at least as many V pairs, and errs within 1.1× the setting off's. NEON's V costs
    // named, so the plans are the same on every machine class (x86's first plan converts every
    // leaf pair the raise would add, and nothing rises).
    let near = Case {
        near_v: VNear::CostModel,
        v_costs: Some(V_COSTS_NEON),
        // CH4.3b2d's per-pair price, under which the first plan leaves pairs to raise.
        v_raised_price: Some(VRaisedPrice::PerPair),
        ..defaults.clone()
    };
    assert_eq!(near.v_after_plan, VAfterPlan::Off, "Case::new's");
    let after = Case {
        v_after_plan: VAfterPlan::RaisedLevels,
        ..near.clone()
    };
    let row_n = run(&near, &problem, &oracle, 1, world).expect("the FMM runs");
    let row_v = run(&after, &problem, &oracle, 1, world).expect("the FMM runs");
    assert_eq!(row_n.v_after_plan, VAfterPlan::Off);
    assert!(!row_n.replanned);
    assert!(row_n.v_crossovers.iter().all(|[b, a]| a == b));
    assert_eq!(row_v.v_after_plan, VAfterPlan::RaisedLevels);
    assert!(row_v.replanned, "no second plan: {:?}", row_v.v_crossovers);
    for (l, ([b, a], [n, _])) in row_v
        .v_crossovers
        .iter()
        .zip(&row_n.v_crossovers)
        .enumerate()
    {
        assert_eq!(b, n, "level {l}: the crossover before the plan");
        assert!(a >= b, "level {l}: {b} → {a}");
        if a > b {
            assert!(
                row_n.plane_wave[l].is_some(),
                "level {l} raised without waves"
            );
        }
    }
    assert!(
        row_v.v_near[1] >= row_n.v_near[1],
        "{:?} against {:?}",
        row_v.v_near,
        row_n.v_near
    );
    let replan = BUILD_PARTS
        .iter()
        .position(|&p| p == "replan")
        .expect("a part");
    assert!(row_v.build_parts[replan] > 0.0);
    for (got, want) in row_v.errors.iter().zip(&row_n.errors) {
        assert!(
            got[0] <= 1.1 * want[0] && got[1] <= 1.1 * want[1],
            "after the plan: {got:?} against {want:?}"
        );
    }
    if world.rank() == 0 {
        println!(
            "the V rule after the plan, ε {epsilon:e}: crossovers {:?}, V pairs converted {} → {}, \
             errors {:?} against {:?}",
            row_v.v_crossovers, row_n.v_near[1], row_v.v_near[1], row_v.errors, row_n.errors
        );
    }
    // The V rule's price per box on raised levels (Helmholtz CH4.3b2d): one plan; the leaves
    // and V entries counted on the levels with waves raised (and nowhere else); every crossover
    // at least the per-pair one, raised on some counted level; at least as many V pairs
    // converted; the errors within 1.1× the per-pair price's.
    let per_box = Case {
        v_raised_price: Some(VRaisedPrice::PerBox),
        ..near.clone()
    };
    let row_b = run(&per_box, &problem, &oracle, 1, world).expect("the FMM runs");
    // The degrees given: Rotation's (no waves, nothing raised).
    let given = run(
        &Case {
            m2l: HelmholtzM2l::Rotation,
            ..near.clone()
        },
        &problem,
        &oracle,
        1,
        world,
    )
    .expect("the FMM runs")
    .degrees;
    assert_eq!(row_n.v_raised_price, VRaisedPrice::PerPair, "named");
    assert!(row_n.raised_v_shapes.is_empty());
    assert_eq!(row_b.v_raised_price, VRaisedPrice::PerBox);
    assert!(!row_b.replanned);
    assert_eq!(row_b.raised_v_shapes.len(), row_b.levels);
    let mut rose = false;
    for (l, ([b, _], [n, _])) in row_b
        .v_crossovers
        .iter()
        .zip(&row_n.v_crossovers)
        .enumerate()
    {
        let [leaves, pairs] = row_b.raised_v_shapes[l];
        let raised = row_n.plane_wave[l].is_some() && row_b.degrees[l] > given[l];
        assert!(b >= n, "level {l}: {n} → {b}");
        if b > n {
            assert!(pairs > 0 && leaves > 0, "level {l} raised without counts");
            rose = true;
        }
        if pairs > 0 {
            assert!(raised, "level {l} counted without raised waves");
        }
    }
    assert!(rose, "no crossover rose: {:?}", row_b.v_crossovers);
    // The library's default (Case::new names none) is the price per box.
    let library = Case {
        v_raised_price: None,
        ..near.clone()
    };
    let row_l = run(&library, &problem, &oracle, 1, world).expect("the FMM runs");
    assert_eq!(row_l.v_raised_price, VRaisedPrice::PerBox, "the library's");
    assert_eq!(
        row_l.checksum, row_b.checksum,
        "the library's: PerBox's output"
    );
    assert!(row_b.v_near[1] >= row_n.v_near[1]);
    for (got, want) in row_b.errors.iter().zip(&row_n.errors) {
        assert!(
            got[0] <= 1.1 * want[0] && got[1] <= 1.1 * want[1],
            "per box: {got:?} against {want:?}"
        );
    }
    if world.rank() == 0 {
        println!(
            "the V rule's price per box, ε {epsilon:e}: counts {:?}, crossovers {:?}, V pairs \
             converted {} → {}, errors {:?} against {:?}",
            row_b.raised_v_shapes,
            row_b.v_crossovers,
            row_n.v_near[1],
            row_b.v_near[1],
            row_b.errors,
            row_n.errors
        );
    }
}

/// Helmholtz CH2.2b3b: the M2L families' tables per level (`Row::family_tables`). On W1 at 3,000
/// points, ε = 10⁻⁴, under Batched, PlaneWave and Rotation with the diagonal form by its rule, each
/// sharing a store over kD = 15, 30 and 30 again: the three families on every level of the tree,
/// in the build's order; a family's parts exactly on the levels its M2L runs on; per level the
/// storeless run's parts and bytes; at kD = 30 after 15 Batched's and the waves' levels from 3
/// built 0 and some reused (the octave), at kD = 30 again every part of every family taken from
/// the store; the store's bytes after each family's build in the build's order, growing (equal on
/// the warm run); the checksums and errors the storeless run's.
fn check_family_tables(world: &SimpleCommunicator) {
    let workload = Workload::W1n { n: 3000 };
    let settings = [
        ("Batched", HelmholtzM2l::Batched, HelmholtzDiagonal::Off),
        ("PlaneWave", HelmholtzM2l::PlaneWave, HelmholtzDiagonal::Off),
        ("the form", HelmholtzM2l::Rotation, HelmholtzDiagonal::Rule),
    ];
    // The problem and oracle of each kD, shared by the settings (they read no M2L setting).
    let base = |kd: f64| case(workload, (kd, 0.0), Degrees::Tolerance(1e-4));
    let inputs: Vec<(Problem, Oracle)> = [15.0, 30.0]
        .into_iter()
        .map(|kd| {
            let c = base(kd);
            let problem = Problem::new(&c);
            let oracle = Oracle::sharded(complex_k(&c), &problem, c.gradients, 2, world);
            (problem, oracle)
        })
        .collect();
    for (name, m2l, diagonal) in settings {
        let stores = TableStores::unbounded();
        let mut last_plain: Option<Row> = None;
        for (i, kd) in [15.0, 30.0, 30.0].into_iter().enumerate() {
            let plain = Case {
                m2l,
                diagonal,
                // Batched within 128 MiB (its f64 dense builds dominate debug runs): levels 2 and 3
                // at kD = 15, level 3 alone at 30, which is level 2 of 15, so the octave reads it.
                dense_budget: 128 << 20,
                ..base(kd)
            };
            let stored = Case {
                table_store: Some(stores.clone()),
                ..plain.clone()
            };
            let (problem, oracle) = &inputs[i.min(1)];
            // kD = 30 again: the storeless run is the one before.
            let row_plain = match (i, last_plain.take()) {
                (2, Some(row)) => row,
                _ => run(&plain, problem, oracle, 1, world).expect("the FMM runs"),
            };
            let row = run(&stored, problem, oracle, 2, world).expect("the FMM runs");
            let what = format!("{name}, run {i}, kD = {kd}");
            assert_eq!(row.checksum, row_plain.checksum, "{what}");
            assert_eq!(row.errors, row_plain.errors, "{what}");
            let families: Vec<TableFamily> = row.family_tables.iter().map(|f| f.family).collect();
            assert_eq!(families, TableFamily::ALL, "{what}");
            // Where each family's M2L runs, by the row's own columns.
            let runs_on = |family: TableFamily, l: usize| match family {
                TableFamily::PlaneWaves => row.plane_wave[l].is_some(),
                TableFamily::Matrices => row.dense_levels[l] && row.plane_wave[l].is_none(),
                TableFamily::Diagonal => row.diagonal_classes[l] > 0,
            };
            let mut with_parts = 0;
            for (f, f_plain) in row.family_tables.iter().zip(&row_plain.family_tables) {
                let what = format!("{what}, {}", f.family.name());
                assert_eq!(f.family, f_plain.family, "{what}");
                assert_eq!(f.levels.len(), row.levels, "{what}");
                assert_eq!(f_plain.store_bytes, None, "{what}");
                assert!(f.store_bytes.is_some(), "{what}");
                for (l, (t, t_plain)) in f.levels.iter().zip(&f_plain.levels).enumerate() {
                    assert_eq!(
                        t.built + t.reused > 0,
                        runs_on(f.family, l),
                        "{what}, level {l}: {:?}",
                        f.levels
                    );
                    assert_eq!(t.built + t.reused, t_plain.built + t_plain.reused, "{what}");
                    assert_eq!(t.bytes, t_plain.bytes, "{what}, level {l}");
                    assert_eq!(t.k_hat, row.table_levels[l].k_hat, "{what}, level {l}");
                    if t.built + t.reused > 0 {
                        with_parts += 1;
                        assert!(t.bytes > 0, "{what}, level {l}");
                    }
                    if t.built == 0 {
                        assert_eq!(t.seconds, 0.0, "{what}, level {l}");
                    }
                    let octave = i == 1 && l >= 3 && f.family != TableFamily::Diagonal;
                    if octave || i == 2 {
                        assert_eq!(t.built, 0, "{what}, level {l}: {:?}", f.levels);
                    }
                }
            }
            // The setting's family runs somewhere at kD = 30 (the form passes no class at 15).
            if i > 0 {
                assert!(with_parts > 0, "{what}: {:?}", row.family_tables);
            }
            if i == 2 {
                assert!(row.table_levels.iter().all(|t| t.built == 0), "{what}");
            }
            // The octave reads some level from 3 of the setting's family (the form's octave is
            // tetraleaf-exec's `check_diagonal_store`: here it passes no class at kD = 15).
            let own = match m2l {
                HelmholtzM2l::Batched => Some(TableFamily::Matrices),
                HelmholtzM2l::PlaneWave => Some(TableFamily::PlaneWaves),
                _ => None,
            };
            if let (1, Some(own)) = (i, own) {
                let f = row
                    .family_tables
                    .iter()
                    .find(|f| f.family == own)
                    .expect("the family");
                assert!(
                    f.levels[3..].iter().any(|t| t.reused > 0),
                    "{what}: {:?}",
                    f.levels
                );
            }
            // An unbounded store only grows: each family's bytes after its build at most the next
            // family's, the diagonal form's at most the RCR tables', built last.
            let bytes: Vec<usize> = row
                .family_tables
                .iter()
                .filter_map(|f| f.store_bytes)
                .chain(row.table_store_bytes)
                .collect();
            assert_eq!(bytes.len(), 4, "{what}");
            assert!(bytes.windows(2).all(|w| w[0] <= w[1]), "{what}: {bytes:?}");
            // The store after the operator's build (Helmholtz CH2.2c): this rank's store now, the
            // largest rank's reported.
            let local = stores.of::<f64>().bytes();
            assert!(
                row.table_store_bytes.is_some_and(|b| b >= local),
                "{what}: {:?} < {local}",
                row.table_store_bytes
            );
            if i == 2 {
                assert!(bytes.windows(2).all(|w| w[0] == w[1]), "{what}: {bytes:?}");
            }
            last_plain = Some(row_plain);
        }
    }
}

/// Helmholtz CH2.2a: `Case::table_store` reaches the builder. W1's sphere at a fixed N, kD = 15
/// then 30 (one octave) under Rotation and under the defaults, the two cases sharing one
/// store: each row the checksum and errors of the case without a store; the rows' tables per
/// level (degrees, parts and bytes those of the case without a store); under Rotation the
/// second case takes every part of its levels below the new coarse level 2 from the store,
/// under the defaults (three levels, first far level 2) levels 0–1 hold no part, as no
/// translation is built above the first far level (Helmholtz CH8.3); the store's bytes reported;
/// the sums over the ranks (Helmholtz CH8.4) between the largest rank's and the ranks times it.
fn check_table_store(world: &SimpleCommunicator) {
    let workload = Workload::W1n { n: 3000 };
    for defaults in [false, true] {
        let stores = TableStores::unbounded();
        for (i, kd) in [15.0, 30.0].into_iter().enumerate() {
            let plain = match defaults {
                false => case(workload, (kd, 0.0), Degrees::Tolerance(1e-4)),
                true => Case::defaults(workload, (kd, 0.0), Degrees::Tolerance(1e-4)),
            };
            assert_eq!(plain.table_store, None, "Case::new's and Case::defaults'");
            let stored = Case {
                table_store: Some(stores.clone()),
                ..plain.clone()
            };
            let problem = Problem::new(&plain);
            let oracle = Oracle::sharded(complex_k(&plain), &problem, plain.gradients, 2, world);
            let row_plain = run(&plain, &problem, &oracle, 1, world).expect("the FMM runs");
            let row = run(&stored, &problem, &oracle, 2, world).expect("the FMM runs");
            let what = format!("defaults {defaults}, kD = {kd}");
            assert_eq!(row.checksum, row_plain.checksum, "{what}");
            assert_eq!(row.errors, row_plain.errors, "{what}");
            assert_eq!(row_plain.table_store_bytes, None, "{what}");
            assert!(row.table_store_bytes.is_some_and(|b| b > 0), "{what}");
            assert_eq!(row.table_levels.len(), row.levels, "{what}");
            for (l, t) in row.table_levels.iter().enumerate() {
                assert_eq!(t.m2l_degree, row.degrees[l], "{what}, level {l}");
                assert!(t.degree <= t.m2l_degree, "{what}, level {l}");
                assert_eq!(t.k_hat.1, 0.0, "{what}");
                let plain_level = &row_plain.table_levels[l];
                assert_eq!(t.bytes, plain_level.bytes, "{what}, level {l}");
                assert_eq!(
                    t.built + t.reused,
                    plain_level.built + plain_level.reused,
                    "{what}, level {l}"
                );
            }
            // The sums over the ranks (Helmholtz CH8.4): at least the largest rank's, at most the
            // ranks times it, and at one rank the same.
            let ranks = world.size() as usize;
            let families = row.family_tables.iter().flat_map(|f| &f.levels);
            for t in row.table_levels.iter().chain(families) {
                for (total, largest) in [(t.built_total, t.built), (t.reused_total, t.reused)] {
                    assert!(
                        largest <= total && total <= ranks * largest,
                        "{what}: {t:?}"
                    );
                }
                assert!(
                    t.seconds <= t.seconds_total && t.seconds_total <= ranks as f64 * t.seconds,
                    "{what}: {t:?}"
                );
                if ranks == 1 {
                    assert_eq!(
                        (t.built_total, t.reused_total, t.seconds_total),
                        (t.built, t.reused, t.seconds),
                        "{what}"
                    );
                }
            }
            // The model beside each family's build (Helmholtz CH4.7b1b): none for the RCR tables
            // (their translations are not modelled); for a family's level 0 where it holds no part,
            // and for the waves and the diagonal form positive where it holds one (Dense's and
            // Classes' matrices are not modelled).
            assert!(
                row.table_levels.iter().all(|t| t.modelled.is_none()),
                "{what}"
            );
            for f in &row.family_tables {
                for (l, t) in f.levels.iter().enumerate() {
                    let m = t.modelled.expect("a family's level has the model");
                    let held = t.built + t.reused > 0;
                    let priced = f.family != TableFamily::Matrices;
                    assert!(
                        m.is_finite()
                            && m >= 0.0
                            && (held || m == 0.0)
                            && (!held || !priced || m > 0.0),
                        "{what}, {:?}, level {l}: {t:?}",
                        f.family
                    );
                }
            }
            // Under Rotation every level's RCR parts follow k̂_l and the degrees alone; under the
            // defaults a level's M2L (waves, Batched, the form) also follows the tree's shape and
            // the budgets, so a level may hold RCR M2L tables at one k and none at the other, and
            // the defaults' tree (c_leaf 4, 256 points per leaf) has three levels here, with its
            // first far level 2: no translation is built (Helmholtz CH8.3), so levels 0–1 hold no
            // part, and only level 2's M2L, if RCR, could hold one.
            if i == 1 && !defaults {
                assert!(
                    row.table_levels[2].built > 0,
                    "{what}: {:?}",
                    row.table_levels
                );
                for t in &row.table_levels[3..] {
                    assert_eq!(t.built, 0, "{what}: {:?}", row.table_levels);
                    assert_eq!(t.seconds, 0.0, "{what}");
                }
            }
            if i == 1 && defaults {
                assert_eq!(row.levels, 3, "{what}");
                for t in &row.table_levels[..2] {
                    assert_eq!(
                        (t.built, t.reused, t.bytes),
                        (0, 0, 0),
                        "{what}: {:?}",
                        row.table_levels
                    );
                }
            }
        }
    }
}

/// The pruning (Helmholtz CH2.3c): Yukawa on W3 at 3,000 points, κD = 300, 10⁻⁶, real charges,
/// leaves of 8 points (on level 3). Off by `Case::new`: nothing pruned. At θ_D = 1: the levels of
/// `pruned_levels` from the coarsest occupied leaf level (levels 0–2 here), no M2L timed on the
/// pruned level 2 that holds V pairs, and `check_fmm` (within ε, 1 and 2 threads, the one-rank
/// FMM). The multipoles read from other ranks by level sum to their total. `Case::defaults`
/// prunes as the library's default. Real k with θ_D named prunes nothing, the setting off's
/// checksum; complex k at kD = 30 + 300i prunes the levels of κD = 300, the regimes D there
/// (Helmholtz CH5.1a).
fn check_pruning(world: &SimpleCommunicator) {
    use tetraleaf_exec::helmholtz::pruning::pruned_levels;
    use tetraleaf_exec::helmholtz::{Pruning, Regime};

    let off = Case {
        charges: ChargeKind::Real,
        max_points_per_leaf: Some(8),
        ..Case::new(
            Workload::W3 { n: 3000 },
            (0.0, 300.0),
            Degrees::Tolerance(1e-6),
        )
    };
    assert_eq!(off.pruning, Some(Pruning::Off), "named off in Case::new");
    let on = Case {
        pruning: Some(Pruning::Threshold(1.0)),
        ..off.clone()
    };
    let problem = Problem::new(&off);
    let oracle = Oracle::sharded(complex_k(&off), &problem, off.gradients, 2, world);
    let row_off = run(&off, &problem, &oracle, 1, world).expect("the FMM runs");
    assert_eq!((row_off.pruning, row_off.pruned_levels), (Pruning::Off, 0));
    let run_on = run_output(&on, &problem, &oracle, 1, world).expect("the FMM runs");
    let row = &run_on.row;
    let leaf = row
        .leaves_by_level
        .iter()
        .position(|&[_, occupied]| occupied > 0)
        .expect("occupied leaves");
    let k = Wavenumber::new(0.0, 300.0).unwrap();
    assert_eq!(row.pruning, Pruning::Threshold(1.0));
    assert_eq!(
        row.pruned_levels,
        pruned_levels(&k, &run_on.domain, 1e-6, 1.0, leaf)
    );
    assert_eq!((leaf, row.pruned_levels), (3, 3), "levels 0–2 pruned");
    assert!(row_off.v_pairs[2] > 0 && row_off.m2l_seconds[2] > 0.0);
    assert_eq!(row.m2l_seconds[2], 0.0, "no M2L on a pruned level");
    for r in [&row_off, row] {
        assert_eq!(r.remote_multipoles_by_level.len(), r.levels);
        assert_eq!(
            r.remote_multipoles_by_level.iter().sum::<usize>(),
            r.remote_multipoles
        );
    }
    check_fmm(world, &on);

    let defaults = Case {
        charges: ChargeKind::Real,
        max_points_per_leaf: Some(8),
        ..Case::defaults(
            Workload::W3 { n: 3000 },
            (0.0, 300.0),
            Degrees::Tolerance(1e-6),
        )
    };
    assert_eq!(defaults.pruning, None, "the library's default");
    let row = run(&defaults, &problem, &oracle, 1, world).expect("the FMM runs");
    assert_eq!(row.pruning, Pruning::default());

    let real_off = Case {
        k: (30.0, 0.0),
        ..off.clone()
    };
    let real_on = Case {
        pruning: Some(Pruning::Threshold(1.0)),
        ..real_off.clone()
    };
    let problem = Problem::new(&real_off);
    let oracle = Oracle::sharded(complex_k(&real_off), &problem, true, 2, world);
    let a = run(&real_off, &problem, &oracle, 1, world).expect("the FMM runs");
    let b = run(&real_on, &problem, &oracle, 1, world).expect("the FMM runs");
    assert_eq!(b.pruned_levels, 0, "real k is not pruned");
    assert_eq!(a.checksum, b.checksum, "real k unchanged");
    assert!(!b.regimes.contains(&Regime::Decaying));

    // Complex k (Helmholtz CH5.1a): the rule at κ = Im k, so kD = 30 + 300i prunes Yukawa's levels
    // at κD = 300, and the regimes say so (D on levels 0–2).
    let complex_on = Case {
        k: (30.0, 300.0),
        ..on.clone()
    };
    let problem = Problem::new(&complex_on);
    let oracle = Oracle::sharded(complex_k(&complex_on), &problem, true, 2, world);
    let c = run(&complex_on, &problem, &oracle, 1, world).expect("the FMM runs");
    assert_eq!(c.pruned_levels, 3, "complex k: levels 0–2 pruned");
    assert_eq!(c.regimes.len(), c.levels);
    for (l, r) in c.regimes.iter().enumerate() {
        assert_eq!(
            *r == Regime::Decaying,
            l < 3,
            "complex k: level {l}'s regime {r:?}"
        );
    }
    // A smoke bound (10 ε, the MPI tests' `ERROR_FACTOR`); the accuracy is the grid's (CH5.1a's
    // report).
    assert!(
        c.errors.iter().all(|e| e[0] < 1e-5 && e[1] < 1e-5),
        "{:?}",
        c.errors
    );
}

/// Yukawa's exponential M2L (Helmholtz CH2.1d2) through the harness: W1 at 3,000 points, κD = 30,
/// ε = 10⁻⁶, real charges, and (Helmholtz CH2.1d2b) the constant density on W1 at 3,000 points with
/// 16-point leaves at κD = 3 (CH2.1d2's worst kind, 41.8× Rotation's at 10⁵), under PlaneWave: the
/// rule's precision on every level with waves (κ_l on the imaginary axis), since Helmholtz CH2.1d2b
/// by the degree rule's term's tolerance (below ε on every level with waves here, iprec 3 where ε
/// gave iprec 2), some level with waves, the errors within [`PLANE_WAVE_RATIO`] of Rotation's and
/// within ε. ε's precision named on the same levels at the degrees given (CH2.1d2's rule) is
/// printed beside, the cause CH2.1d2b removes.
fn check_yukawa_plane_wave(world: &SimpleCommunicator) {
    let random = Case {
        charges: ChargeKind::Real,
        ..case(
            Workload::W1n { n: 3000 },
            (0.0, 30.0),
            Degrees::Tolerance(1e-6),
        )
    };
    let constant = Case {
        density: Density::Constant,
        max_points_per_leaf: Some(16),
        ..case(
            Workload::W1n { n: 3000 },
            (0.0, 3.0),
            Degrees::Tolerance(1e-6),
        )
    };
    for mut case in [random, constant] {
        case.charges = ChargeKind::Real;
        let problem = Problem::new(&case);
        let oracle = Oracle::sharded(complex_k(&case), &problem, case.gradients, 2, world);
        let rotation = run(&case, &problem, &oracle, 1, world).expect("the FMM runs");
        case.m2l = HelmholtzM2l::PlaneWave;
        let row = run(&case, &problem, &oracle, 1, world).expect("the FMM runs");
        assert_eq!(row.m2l, HelmholtzM2l::PlaneWave);
        check_levels(&row);
        assert!(
            row.plane_wave.iter().any(Option::is_some),
            "a level with waves: {:?}",
            row.plane_wave
        );
        // Each level's precision by its waves' tolerance, the degree rule's term's (Helmholtz
        // CH2.1d2b): below ε on every level with waves here (c κ a₀ = 13 and 1.3).
        for (l, precision) in row.plane_wave.iter().enumerate() {
            if precision.is_some() {
                let tolerance = row.plane_wave_tolerances[l].expect("a tolerance");
                assert!(tolerance < 1e-6, "level {l}: {tolerance:e}");
                assert_eq!(*precision, precision_for_tolerance(tolerance), "level {l}");
            }
        }
        // ε's precision on the same levels at the degrees given: CH2.1d2's rule.
        let mut before = case.clone();
        before.plane_wave = PlaneWavePrecision::PerLevel(
            row.plane_wave
                .iter()
                .map(|q| q.and(precision_for_tolerance(1e-6)))
                .collect(),
        );
        let before = run(&before, &problem, &oracle, 1, world).expect("the FMM runs");
        let (all, reference) = (row.errors.last().unwrap(), rotation.errors.last().unwrap());
        let earlier = before.errors.last().unwrap();
        if world.rank() == 0 {
            println!(
                "Yukawa {} at κD = {}, 10⁻⁶ under PlaneWave {:?} (tolerances {:?}): errors {all:?} \
                 against Rotation's {reference:?}; ε's precision {earlier:?}, {:.3}× and {:.3}×",
                case.workload.name(),
                case.k.1,
                row.plane_wave,
                row.plane_wave_tolerances,
                earlier[0] / reference[0],
                earlier[1] / reference[1],
            );
        }
        for j in 0..2 {
            assert!(
                all[j] <= PLANE_WAVE_RATIO * reference[j] && all[j] <= 1e-6,
                "{all:?}"
            );
        }
    }
}

/// Helmholtz CH2.3d1 and CH2.3d2: the library's default rule carries a Yukawa term since CH2.3d2
/// (CH2.3d1's with c₂ = 0.10). On W1 at 3,000 points, κD = 30, 10⁻⁶ and 16 points per leaf, every
/// level's degree is the rule's `degree_for` at the level's and the domain's circumradii (κ a,
/// κ a₀), at least the plateau, above it on some level, within ε; `DegreeRule::CH2_3D1` named gives
/// its own `degree_for`, at most the default's; `DegreeRule::CH4_8B` (the default before) gives the
/// plateau on every level.
fn check_yukawa_rule(world: &SimpleCommunicator) {
    use tetraleaf_exec::helmholtz::DegreeRule;

    // The library's default (`Case::new` names no rule): the term since CH2.3d2.
    let with_term = Case {
        charges: ChargeKind::Real,
        max_points_per_leaf: Some(16),
        ..Case::new(
            Workload::W1n { n: 3000 },
            (0.0, 30.0),
            Degrees::Tolerance(1e-6),
        )
    };
    let plain = Case {
        degree_rule: Some(DegreeRule::CH4_8B),
        ..with_term.clone()
    };
    let named = Case {
        degree_rule: Some(DegreeRule::CH2_3D1),
        ..with_term.clone()
    };
    let problem = Problem::new(&plain);
    let oracle = Oracle::sharded(complex_k(&plain), &problem, plain.gradients, 2, world);
    let k = Wavenumber::new(0.0, 30.0).unwrap();
    let a = run(&plain, &problem, &oracle, 1, world).expect("the FMM runs");
    let b = run(&with_term, &problem, &oracle, 1, world).expect("the FMM runs");
    let c = run(&named, &problem, &oracle, 1, world).expect("the FMM runs");
    let all = *c.errors.last().expect("errors over all vectors");
    assert!(all[0] <= 1e-6 && all[1] <= 1e-6, "CH2.3d1's rule: {all:?}");
    let plateau = DegreeRule::CALIBRATED.plateau(1e-6);
    let mut raised = false;
    for l in 2..b.levels {
        let a_l = b.circumradii[l];
        assert_eq!(a.degrees[l], plateau, "level {l}: CH4.8b's plateau");
        assert_eq!(
            b.degrees[l],
            DegreeRule::CALIBRATED.degree_for(&k, a_l, b.circumradii[0], 1e-6),
            "level {l}, κ a = {}",
            30.0 * a_l
        );
        assert_eq!(
            c.degrees[l],
            DegreeRule::CH2_3D1.degree_for(&k, a_l, c.circumradii[0], 1e-6),
            "level {l}: CH2.3d1's rule"
        );
        assert!(b.degrees[l] >= c.degrees[l] && c.degrees[l] >= plateau);
        raised |= b.degrees[l] > plateau;
    }
    assert!(raised, "some level above the plateau: {:?}", b.degrees);
    // The default's c₂ (0.10) below CH2.3d1's (0.15) raises level 2 here (κ a = 6.5: 19 against 18).
    assert!(
        (2..b.levels).any(|l| b.degrees[l] > c.degrees[l]),
        "the default above CH2.3d1's rule on some level: {:?}, {:?}",
        b.degrees,
        c.degrees
    );
    let all = *b.errors.last().expect("errors over all vectors");
    assert!(all[0] <= 1e-6 && all[1] <= 1e-6, "{all:?}");
}

/// Dipoles in the harness (Helmholtz CH9.0b2; `Case::sources`, `Case::moments`): the problem's charge
/// vectors and samples a charges problem's bit for bit and its moments the documented streams (random:
/// Re d of every point, then Im d, from the generator of `seed + DIPOLE_SEED_OFFSET`; normal: μ_j r̂_j);
/// the oracle linear in the two kinds of source and a dipole's term §3.15's closed form; the FMM under
/// the library's defaults within ε = 10⁻⁶ on W1's sphere at 3,000 points for real, complex and
/// imaginary k, the same checksum at 1 and 2 threads; two vectors refused at the build; and the FMM3D
/// driver's dipole problem file.
fn check_dipoles(world: &SimpleCommunicator) {
    let w1 = Workload::W1n { n: 3000 };
    let plain_case = Case::defaults(w1, (20.0, 0.0), Degrees::Tolerance(1e-6));
    assert_eq!(plain_case.sources, SourceType::Charges, "the library's");
    assert_eq!(
        Case::new(w1, (20.0, 0.0), Degrees::Tolerance(1e-6)).sources,
        SourceType::Charges
    );
    let dipole_case = Case {
        sources: SourceType::Dipoles,
        ..plain_case.clone()
    };
    let plain = Problem::new(&plain_case);
    let problem = Problem::new(&dipole_case);
    let n = problem.len();
    assert_eq!(
        (&problem.points, &problem.sample, &problem.re, &problem.im),
        (&plain.points, &plain.sample, &plain.re, &plain.im),
        "the moments moved the charges or the samples"
    );
    assert!(plain.dipole_re.is_empty() && plain.dipole_im.is_empty());
    assert_eq!((problem.dipole_re.len(), problem.dipole_im.len()), (n, n));
    let mut rng = SplitMix64::new(SEED + DIPOLE_SEED_OFFSET);
    let first: [f64; 3] = std::array::from_fn(|_| rng.range(-1.0, 1.0));
    assert_eq!(problem.dipole_re[0], first, "Re d's stream");
    let mut rng = SplitMix64::new(SEED + DIPOLE_SEED_OFFSET);
    let after: Vec<f64> = points::charges(&mut rng, 3 * n + 3);
    assert_eq!(
        problem.dipole_im[0],
        [after[3 * n], after[3 * n + 1], after[3 * n + 2]]
    );
    let real = Problem::new(&Case {
        charges: ChargeKind::Real,
        ..dipole_case.clone()
    });
    assert!(real.dipole_im.is_empty(), "real moments have no Im d");
    assert_eq!(real.dipole_re, problem.dipole_re);
    // The double layer of a density: d_j = μ_j r̂_j, r̂ from the domain's centre.
    for (density, charges) in [
        (Density::Constant, ChargeKind::Real),
        (Density::Random, ChargeKind::Complex),
    ] {
        let normal = Problem::new(&Case {
            moments: Moments::Normal,
            density,
            charges,
            ..dipole_case.clone()
        });
        for (j, x) in normal.points.iter().enumerate() {
            let r = [x[0] - 0.5, x[1] - 0.5, x[2] - 0.5];
            let length = (r[0] * r[0] + r[1] * r[1] + r[2] * r[2]).sqrt();
            let mu = normal.complex_charges(0)[j];
            let d = normal.complex_dipoles()[j];
            for a in 0..3 {
                let expected = mu * (r[a] / length);
                assert!((d[a] - expected).norm() <= 1e-15, "{j}: {d:?} against μ r̂");
            }
        }
        assert_eq!(normal.dipole_im.is_empty(), charges == ChargeKind::Real);
    }

    // The oracle: linear in the sources, and a dipole's term §3.15's closed form.
    let k = complex_k(&dipole_case);
    let both = Problem::new(&Case {
        sources: SourceType::ChargesAndDipoles,
        ..dipole_case.clone()
    });
    let some: Vec<usize> = (0..40).collect();
    let charges_only = Oracle::of_samples(k, &plain, &some, true, 2);
    let dipoles_only = Oracle::of_samples(k, &problem, &some, true, 2);
    let summed = Oracle::of_samples(k, &both, &some, true, 2);
    let (mut error, mut norm) = (0.0f64, 0.0f64);
    for s in 0..some.len() {
        let sum = charges_only.potential[0][s] + dipoles_only.potential[0][s];
        error += (summed.potential[0][s] - sum).norm_sqr();
        norm += sum.norm_sqr();
        for a in 0..3 {
            let sum = charges_only.gradient[0][s][a] + dipoles_only.gradient[0][s][a];
            error += (summed.gradient[0][s][a] - sum).norm_sqr();
            norm += sum.norm_sqr();
        }
    }
    assert!((error / norm).sqrt() <= 1e-14, "{}", (error / norm).sqrt());
    let x = problem.points[problem.sample[0]];
    let zero = tetraleaf_math::Complex::new(0.0, 0.0);
    let (mut phi, mut grad) = (zero, [zero; 3]);
    let moments = problem.complex_dipoles();
    for (y, d) in problem.points.iter().zip(&moments) {
        let w = [x[0] - y[0], x[1] - y[1], x[2] - y[2]];
        let r = (w[0] * w[0] + w[1] * w[1] + w[2] * w[2]).sqrt();
        if r == 0.0 {
            continue;
        }
        let ikr = tetraleaf_math::Complex::new(0.0, 1.0) * k * r;
        let dw = d[0] * w[0] + d[1] * w[1] + d[2] * w[2];
        let e = ikr.exp() / (4.0 * std::f64::consts::PI * r * r * r);
        phi += dw * (1.0 - ikr) * e;
        let radial = dw * (ikr * ikr * -1.0 - 3.0 + 3.0 * ikr) / (r * r);
        for a in 0..3 {
            grad[a] += e * ((1.0 - ikr) * d[a] + radial * w[a]);
        }
    }
    let oracle = dipoles_only.potential[0][0];
    assert!(
        (oracle - phi).norm() <= 1e-12 * phi.norm(),
        "{oracle} against {phi}"
    );
    let gradient = dipoles_only.gradient[0][0];
    let size = grad.iter().map(|g| g.norm_sqr()).sum::<f64>().sqrt();
    for a in 0..3 {
        assert!(
            (gradient[a] - grad[a]).norm() <= 1e-12 * size,
            "∇φ: {gradient:?} against {grad:?}"
        );
    }

    // The FMM under the defaults: real k with complex moments, complex k with real moments, Yukawa
    // with charges and real moments.
    let runs = [
        (20.0, 0.0, ChargeKind::Complex, SourceType::Dipoles),
        (20.0, 2.0, ChargeKind::Real, SourceType::Dipoles),
        (0.0, 10.0, ChargeKind::Real, SourceType::ChargesAndDipoles),
    ];
    for (re, im, charges, sources) in runs {
        let case = Case {
            sources,
            charges,
            samples: 500,
            ..Case::defaults(w1, (re, im), Degrees::Tolerance(1e-6))
        };
        let problem = Problem::new(&case);
        let oracle = Oracle::sharded(complex_k(&case), &problem, true, 2, world);
        let one = run(&case, &problem, &oracle, 1, world).expect("the FMM runs");
        let two = run(&case, &problem, &oracle, 2, world).expect("the FMM runs");
        assert_eq!(one.checksum, two.checksum, "kD = {re} + {im}i: threads");
        assert_eq!(one.sources, sources);
        let all = *one.errors.last().expect("errors over all vectors");
        println!(
            "dipoles: W1 (N = 3000) at kD = {re} + {im}i, {sources}, {charges:?} moments, 10⁻⁶ under the \
             defaults: errors {all:?}, degrees {:?}",
            one.degrees
        );
        assert!(
            all[0] > 0.0 && all[0] <= 1e-6 && all[1] > 0.0 && all[1] <= 1e-6,
            "kD = {re} + {im}i, {sources}: {all:?}"
        );
    }
    let two_vectors = Case {
        vectors: 2,
        ..dipole_case.clone()
    };
    let problem2 = Problem::new(&two_vectors);
    let oracle2 = Oracle {
        potential: vec![Vec::new(); 2],
        gradient: vec![Vec::new(); 2],
    };
    assert!(matches!(
        run(&two_vectors, &problem2, &oracle2, 1, world),
        Err(HelmholtzFmmError::Build(FmmError::InvalidSettings(
            SettingsError::SourcesWithVectors { .. }
        )))
    ));

    // The FMM3D driver's files: a dipole problem in its own layout, a charges problem unchanged.
    let integer =
        |bytes: &[u8], at: usize| i64::from_le_bytes(bytes[at..at + 8].try_into().unwrap());
    let float = |bytes: &[u8], at: usize| f64::from_le_bytes(bytes[at..at + 8].try_into().unwrap());
    let s = problem.sample.len();
    let plain_bytes = problem_bytes(&plain, 0, SEED);
    assert_eq!(&plain_bytes[..8], PROBLEM_MAGIC);
    assert_eq!(plain_bytes.len(), 40 + 40 * n + 8 * s);
    for (problem, kind, charge_bytes) in [(&problem, 1, 0), (&both, 2, 16 * n)] {
        let bytes = problem_bytes(problem, 0, SEED);
        assert_eq!(&bytes[..8], DIPOLE_PROBLEM_MAGIC);
        let header: Vec<i64> = (0..5).map(|i| integer(&bytes, 8 + 8 * i)).collect();
        assert_eq!(header, [n as i64, s as i64, 0, SEED as i64, kind]);
        assert_eq!(bytes.len(), 48 + 24 * n + charge_bytes + 48 * n + 8 * s);
        assert_eq!(
            bytes[48..48 + 24 * n],
            plain_bytes[40..40 + 24 * n],
            "the points"
        );
        if kind == 2 {
            assert_eq!(
                bytes[48 + 24 * n..48 + 40 * n],
                plain_bytes[40 + 24 * n..40 + 40 * n],
                "the charges"
            );
        }
        let moments = 48 + 24 * n + charge_bytes;
        let last = problem.complex_dipoles()[n - 1];
        for (a, d) in last.iter().enumerate() {
            let at = moments + 48 * (n - 1) + 16 * a;
            assert_eq!((float(&bytes, at), float(&bytes, at + 8)), (d.re, d.im));
        }
        assert_eq!(integer(&bytes, moments + 48 * n), problem.sample[0] as i64);
    }
}

/// The oracle's cache (Helmholtz CH9.1a1, `Oracle::cached`) on W1 at 3,000 points with 10 samples:
/// into an empty directory it computes and writes one file, a second call reads it and equals
/// `Oracle::sharded` bit for bit; another k, gradients flag, density or source type is another
/// file; a file whose header disagrees with its name is refused on every rank, never recomputed;
/// the fingerprint tells the charges' stream from the moments'.
fn check_oracle_cache(world: &SimpleCommunicator) {
    use mpi::collective::CommunicatorCollectives;
    use tetraleaf_validate::helmholtz_accuracy::{OracleSource, oracle_path};
    let dir = std::path::Path::new(env!("CARGO_TARGET_TMPDIR")).join("oracle-cache-check");
    if world.rank() == 0 {
        let _ = std::fs::remove_dir_all(&dir);
    }
    world.barrier();
    let mut base = Case::defaults(
        Workload::W1n { n: 3000 },
        (20.0, 0.0),
        Degrees::Tolerance(1e-6),
    );
    base.samples = 10;
    let complex_case = Case {
        k: (20.0, 5.0),
        ..base.clone()
    };
    let dipole_case = Case {
        sources: SourceType::Dipoles,
        ..base.clone()
    };
    let constant_case = Case {
        density: Density::Constant,
        ..base.clone()
    };
    let mut paths = Vec::new();
    for (case, gradients) in [
        (&base, true),
        (&base, false),
        (&complex_case, true),
        (&dipole_case, true),
        (&constant_case, true),
    ] {
        let problem = Problem::new(case);
        let k = complex_k(case);
        let path = oracle_path(&dir, k, &problem, gradients);
        assert!(
            !paths.contains(&path),
            "two oracles share {}",
            path.display()
        );
        paths.push(path.clone());
        let expected = Oracle::sharded(k, &problem, gradients, 2, world);
        let (first, source) =
            Oracle::cached(&dir, k, &problem, gradients, 2, world).expect("computes");
        match source {
            OracleSource::Computed { seconds, written } => {
                assert!(seconds >= 0.0);
                assert_eq!(written.as_ref(), Ok(&path));
            }
            OracleSource::Read(_) => panic!("read from an empty cache"),
        }
        assert_eq!(first, expected, "the computed oracle");
        world.barrier();
        assert!(path.is_file(), "no cache file {}", path.display());
        let (second, source) =
            Oracle::cached(&dir, k, &problem, gradients, 1, world).expect("reads");
        assert_eq!(source, OracleSource::Read(path.clone()));
        assert_eq!(second, expected, "the oracle read back");
        for v in 0..expected.potential.len() {
            for (a, b) in second.potential[v].iter().zip(&expected.potential[v]) {
                assert_eq!(
                    (a.re.to_bits(), a.im.to_bits()),
                    (b.re.to_bits(), b.im.to_bits())
                );
            }
        }
    }
    let charges = Problem::new(&base);
    let dipoles = Problem::new(&dipole_case);
    assert_ne!(charges.fingerprint(), dipoles.fingerprint());
    let mut moved = Problem::new(&dipole_case);
    moved.dipole_im[7][2] = f64::from_bits(moved.dipole_im[7][2].to_bits() ^ 1);
    assert_ne!(
        moved.fingerprint(),
        dipoles.fingerprint(),
        "one moment's bit"
    );
    // Another oracle's file under this one's name: refused on every rank.
    world.barrier();
    if world.rank() == 0 {
        std::fs::copy(&paths[2], &paths[0]).expect("copies");
    }
    world.barrier();
    let k = complex_k(&base);
    let refused = Oracle::cached(&dir, k, &charges, true, 2, world).expect_err("refused");
    assert_eq!(refused.path, paths[0]);
    assert!(refused.reason.contains("key"), "{}", refused.reason);
    world.barrier();
    if world.rank() == 0 {
        std::fs::write(&paths[0], b"NDHORC01").expect("writes");
    }
    world.barrier();
    let refused = Oracle::cached(&dir, k, &charges, true, 2, world).expect_err("refused");
    assert!(refused.reason.contains("header"), "{}", refused.reason);
    world.barrier();
    if world.rank() == 0 {
        let _ = std::fs::remove_dir_all(&dir);
    }
}

/// Helmholtz CH9.1a2b1: the FMM on the regular volume grid (M26, M33) with the constant density,
/// under the library's defaults: the relative ℓ2 errors over every point within ε at real, imaginary
/// (Yukawa) and complex k. Where the machine class's near rules convert every V pair of this small
/// tree (x86's at kD = 10 + 5i: CI's runner and dps31's AVX2; NEON keeps them), the same case runs again
/// with the near rules off, so that the far field is exercised on every class: V pairs and the errors
/// within ε.
fn check_grid(world: &SimpleCommunicator) {
    let grid = Workload::from_name("grid:4096", 10.0).expect("a cube");
    assert_eq!(grid, Workload::Grid { m: 16 });
    let epsilon = 1e-6;
    let within = |row: &Row, what: &str| {
        let errors = *row.errors.last().expect("errors");
        assert!(
            errors.iter().all(|e| e.is_finite() && *e <= epsilon),
            "grid, {what}: {errors:?}"
        );
    };
    for (k, charges) in [
        ((10.0, 0.0), ChargeKind::Complex),
        ((0.0, 10.0), ChargeKind::Real),
        ((10.0, 5.0), ChargeKind::Complex),
    ] {
        let mut case = Case::defaults(grid, k, Degrees::Tolerance(epsilon));
        case.density = Density::Constant;
        case.charges = charges;
        case.samples = usize::MAX;
        let problem = Problem::new(&case);
        assert_eq!(problem.len(), 4096);
        let oracle = Oracle::sharded(complex_k(&case), &problem, true, 2, world);
        let row = run(&case, &problem, &oracle, 2, world).expect("the FMM runs on the grid");
        within(&row, &format!("k = {k:?}, the defaults"));
        if row.v_pairs.iter().all(|&n| n == 0) {
            let far = Case {
                near_v: VNear::Off,
                near_wx: WxNear::Off,
                ..case.clone()
            };
            let row = run(&far, &problem, &oracle, 2, world).expect("the FMM runs on the grid");
            assert!(
                row.v_pairs.iter().any(|&n| n > 0),
                "grid at k = {k:?}: no V pair with the near rules off"
            );
            within(&row, &format!("k = {k:?}, the near rules off"));
        }
    }
}
