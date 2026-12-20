//! The checks of the M2L families (`helmholtz_m2l.rs`) that Yukawa's executable
//! (`helmholtz_yukawa.rs`) repeats on its scenarios: Dense, Classes and Batched
//! ([`check_tables`]), Auto and its term, the exponential M2L ([`check_plane_wave`], with its
//! buffer, split, timings and raised levels) and the Rotation M2L by pairs. What each checks is
//! in `helmholtz_m2l.rs`'s module docs and the function's.

use super::*;
use mpi::traits::{Communicator, CommunicatorCollectives};
use std::time::{Duration, Instant};
use tetraleaf_exec::helmholtz::rules::{
    DEFAULT_DENSE_BUDGET, DEFAULT_DENSE_NODE_BUDGET, DEFAULT_PLANE_WAVE_NODE_BUDGET,
    MIN_BUFFER_BOXES, RCR_PAIR_FEW_DEGREE, auto_batched_max_degree, auto_batched_min_columns,
    auto_m2l_mul_add, auto_yukawa_batched_max_degree, auto_yukawa_batched_min_columns,
};
use tetraleaf_exec::helmholtz::{
    BatchedRows, ChargeKind, Degrees, HelmholtzFmm, HelmholtzFmmBuilder, HelmholtzM2l,
    HelmholtzTuning, NodeTables, Output, PlaneWaveCounts, PlaneWavePrecision, PlaneWaveRaise,
    PlaneWaveSplit, PlaneWaveTimes, RcrSplit,
};
use tetraleaf_exec::operator::{Isa, M2L_BLOCK_TARGETS, MulAdd, P2pChoice};
use tetraleaf_tables::helmholtz::batched::BatchedM2l;
use tetraleaf_tables::helmholtz::classes::{ClassM2l, CubeTransforms};
use tetraleaf_tables::helmholtz::dense::DenseM2l;
use tetraleaf_tables::helmholtz::plane_wave::Precision;
use tetraleaf_tables::helmholtz::plane_wave::merge::select;

/// Checks the M2L times per level (Helmholtz CH6.2b): one entry per level, zero on level 0
/// (the evaluator's downward pass calls M2L from level 1), positive on every level with V
/// pairs on this rank, on every rank or none.
pub fn check_m2l_times(name: &str, fmm: &HelmholtzFmm<'_, f64>, comm: &SimpleCommunicator) {
    let times = level_times(fmm, OperatorKind::M2l);
    let ok = times.len() == fmm.nlevels()
        && times[0] == Duration::ZERO
        && (0..fmm.nlevels())
            .all(|level| fmm.plan().level(level).v().is_empty() || times[level] > Duration::ZERO);
    assert!(
        everywhere(ok, comm),
        "{name}: an M2L time on every level with V pairs (rank {}: {times:?})",
        comm.rank()
    );
}

/// Checks the exponential M2L's passes per level (Helmholtz CH6.2d): one entry per level;
/// on a level with waves and V pairs on this rank both passes timed and within the level's
/// M2L time; zero elsewhere; on every rank or none.
pub fn check_plane_wave_times(name: &str, fmm: &HelmholtzFmm<'_, f64>, comm: &SimpleCommunicator) {
    let op = fmm.report().operator();
    let (times, passes) = (level_times(fmm, OperatorKind::M2l), op.plane_wave_times());
    let ok = passes.len() == fmm.nlevels()
        && (0..fmm.nlevels()).all(|level| {
            let pass = passes[level];
            let waves =
                op.plane_wave_precision(level).is_some() && !fmm.plan().level(level).v().is_empty();
            if waves {
                pass.waves > Duration::ZERO
                    && pass.parents > Duration::ZERO
                    && pass.waves + pass.parents <= times[level]
                    // The parts (CH6.2f): thread-seconds, within the busy time.
                    && pass.busy > Duration::ZERO
                    && pass.conversions > Duration::ZERO
                    && pass.shifts + pass.children + pass.conversions <= pass.busy
            } else {
                pass == PlaneWaveTimes::default()
            }
        });
    assert!(
        everywhere(ok, comm),
        "{name}: both passes and the parts timed on every level with waves, within its M2L \
         time (rank {}: \
         {passes:?} of {times:?})",
        comm.rank()
    );
}

/// The Dense M2L (Helmholtz CH3.2a), the Classes M2L (Helmholtz CH3.2b) or the Batched M2L
/// (Helmholtz CH3.2c; module documentation): within the scenario's bound of the direct sum
/// and within `DENSE_TOLERANCE` of Rotation's output; 2 threads, pair by pair and the
/// one-rank FMM bit for bit; where more than one level has V lists, a budget that leaves
/// the coarser levels to RCR within the tolerance too (at opt-level 0 Dense's and
/// Batched's only run of such a tree, for time; Classes builds 16 offsets a level and runs
/// both). Batched also against `dense`, Dense's output of this check on the same levels: bit
/// for bit with real multipoles, within the tolerance with complex ones. Returns the output.
pub fn check_tables(
    scenario: &Scenario,
    m2l: HelmholtzM2l,
    dense: Option<&Output<f64>>,
    comm: &SimpleCommunicator,
) -> Output<f64> {
    let start = Instant::now();
    let rank = comm.rank();
    let name = format!("{}: {m2l:?}", scenario.name);
    let tolerance = DENSE_TOLERANCE;
    // The budget of the finest level's tables alone (Yukawa's: one real matrix per offset or
    // class, CH2.1a and CH2.1d1).
    let local_planes = if scenario.k.0 == 0.0 { 1 } else { 2 };
    let finest_budget = |p: usize| match m2l {
        HelmholtzM2l::Classes => {
            ClassM2l::<f64>::level_bytes_for(p, local_planes) + CubeTransforms::<f64>::bytes_for(p)
        }
        _ => DenseM2l::<f64>::level_bytes_for(p, local_planes),
    };
    let inputs = Inputs::new(scenario, 1, comm);
    let kind = scenario.charges;
    let (fmm, rotation) = run(&builder(scenario), &inputs, kind, comm);
    let degrees = fmm.degrees().to_vec();
    drop(fmm);
    // At opt-level 0 (`tetraleaf_unoptimized`) a tree with more than one level of V lists
    // gets the finest level's dense tables alone (RCR on the coarser levels): the dense
    // builds dominate there.
    let finest = degrees.len() - 1;
    let finest_only = cfg!(tetraleaf_unoptimized)
        && finest > 2
        && matches!(m2l, HelmholtzM2l::Dense | HelmholtzM2l::Batched);
    let mut tables = builder(scenario).m2l(m2l);
    if finest_only {
        tables = tables.dense_budget(finest_budget(degrees[finest]));
    }
    let (fmm, output) = run(&tables, &inputs, kind, comm);
    let op = fmm.report().operator();
    assert_eq!(op.m2l_choice(), m2l);
    for level in 2..fmm.nlevels() {
        let want = match finest_only && level < finest {
            true => HelmholtzM2l::Rotation,
            false => m2l,
        };
        assert_eq!(op.m2l_on(level), want, "level {level}");
    }
    let bytes = op.dense_bytes() + op.class_bytes() + op.batched_bytes();
    drop(fmm);
    let (phi, grad) = difference(&output, &rotation, comm);
    let (error_phi, error_grad) = errors(scenario, &inputs, &output, 0, comm);
    if rank == 0 {
        println!(
            "{name} ({:.1} MB) against Rotation: relative L2 φ {phi:.2e}, ∇φ {grad:.2e}; \
             against the direct sum φ {error_phi:.2e}, ∇φ {error_grad:.2e}",
            bytes as f64 / 1e6
        );
    }
    assert!(
        phi <= tolerance && grad <= tolerance,
        "{name} against Rotation: φ {phi:e}, ∇φ {grad:e}"
    );
    assert!(
        error_phi < scenario.bound && error_grad < scenario.bound,
        "{name}: φ {error_phi:.2e}, ∇φ {error_grad:.2e} against the direct sum"
    );
    let (_, threaded) = run(&tables.clone().threads(2), &inputs, kind, comm);
    assert_same(&format!("{name}, 2 threads"), &threaded, &output, comm);
    let (_, pairs) = run(
        &tables.clone().tune(|t| t.pair_calls(true)),
        &inputs,
        kind,
        comm,
    );
    assert_same(&format!("{name}, pair by pair"), &pairs, &output, comm);
    check_one_rank(&name, &tables, &inputs, kind, &output, comm);
    if let Some(dense) = dense {
        // Dense on the same levels: one multipole plane (real k, real charges; Yukawa, one
        // real plane per charge column, CH2.1d1) gives Dense's chain exactly, two give its sums
        // to rounding.
        let one_plane = scenario.k.0 == 0.0 || (scenario.k.1 == 0.0 && kind == ChargeKind::Real);
        let (phi, grad) = difference(&output, dense, comm);
        if rank == 0 {
            println!("{name} against Dense: relative L2 φ {phi:.2e}, ∇φ {grad:.2e}");
        }
        if one_plane {
            assert_same(&format!("{name} against Dense"), &output, dense, comm);
        } else {
            assert!(
                phi <= tolerance && grad <= tolerance,
                "{name} against Dense: φ {phi:e}, ∇φ {grad:e}"
            );
        }
        // Two vectors: the block's m > 1 columns, the level call against the pair body bit
        // for bit.
        let two = Inputs::new(scenario, 2, comm);
        let vectors = tables.clone().vectors(2);
        let (_, level_calls) = run(&vectors, &two, kind, comm);
        let (_, pairs) = run(
            &vectors.clone().tune(|t| t.pair_calls(true)),
            &two,
            kind,
            comm,
        );
        assert_same(
            &format!("{name}, two vectors, pair by pair"),
            &pairs,
            &level_calls,
            comm,
        );
        // The fused mode: Rotation's and Dense's output to rounding; the one-rank FMM bit for
        // bit (threads and pair by pair as the separate mode's runs above show: the level call
        // and the pair body share their calls, and the mode only changes a step).
        let fused = tables.clone().tune(|t| t.m2l_mul_add(MulAdd::Fused));
        let name = format!("{name}, fused");
        let (_, output) = run(&fused, &inputs, kind, comm);
        let (phi, grad) = difference(&output, &rotation, comm);
        let (dense_phi, dense_grad) = difference(&output, dense, comm);
        if rank == 0 {
            println!(
                "{name} against Rotation: relative L2 φ {phi:.2e}, ∇φ {grad:.2e}; against \
                 Dense φ {dense_phi:.2e}, ∇φ {dense_grad:.2e}"
            );
        }
        assert!(
            phi.max(grad).max(dense_phi).max(dense_grad) <= tolerance,
            "{name}: φ {phi:e}, ∇φ {grad:e} against Rotation, φ {dense_phi:e}, ∇φ \
             {dense_grad:e} against Dense"
        );
        check_one_rank(&name, &fused, &inputs, kind, &output, comm);
    }

    // Also the finest level's tables alone, RCR on the coarser levels (with more than one
    // level of V lists), unless that was the run above.
    if finest > 2 && !finest_only {
        let budget = finest_budget(degrees[finest]);
        let (fmm, mixed) = run(&tables.clone().dense_budget(budget), &inputs, kind, comm);
        assert_eq!(fmm.report().operator().m2l_on(finest), m2l);
        assert_eq!(fmm.report().operator().m2l_on(2), HelmholtzM2l::Rotation);
        drop(fmm);
        let (phi, grad) = difference(&mixed, &rotation, comm);
        assert!(
            phi <= tolerance && grad <= tolerance,
            "{name} on the finest level against Rotation: φ {phi:e}, ∇φ {grad:e}"
        );
    }
    if rank == 0 {
        println!("{name} checks passed in {:.1?}", start.elapsed());
    }
    output
}

/// The rule per level, `Auto`, on the scenario's tree with one degree more on every level
/// but the finest and the finest level's degree named as the crossover: the finest level
/// runs fused Batched, the coarser levels Rotation (a split by degree wherever the tree has
/// more than one level with M2L), against Rotation of the same degrees and the direct sum,
/// threads, pair by pair and the one-rank FMM; the rule's own crossover (agreed over the
/// ranks) and a named mode.
pub fn check_auto(scenario: &Scenario, comm: &SimpleCommunicator) {
    let start = Instant::now();
    let rank = comm.rank();
    let name = format!("{}: Auto", scenario.name);
    let tolerance = DENSE_TOLERANCE;
    let inputs = Inputs::new(scenario, 1, comm);
    let kind = scenario.charges;
    let (fmm, _) = run(&builder(scenario), &inputs, kind, comm);
    let mut degrees = fmm.degrees().to_vec();
    drop(fmm);
    let finest = degrees.len() - 1;
    let crossover = degrees[finest];
    for p in &mut degrees[2..finest] {
        *p += 1;
    }
    let split = Scenario {
        degrees: Degrees::PerLevel(degrees.clone()),
        ..scenario.clone()
    };
    let (_, rotation) = run(&builder(&split), &inputs, kind, comm);
    // CH3.2d's rule: the exponential M2L (D8's default) off; with it in check_auto_plane_wave.
    let auto = builder(&split).m2l(HelmholtzM2l::Auto).tune(|t| {
        t.auto_plane_wave(false)
            .batched_term(false)
            .m2l_max_degree(crossover)
    });
    let (fmm, output) = run(&auto, &inputs, kind, comm);
    let op = fmm.report().operator();
    assert_eq!(op.m2l_choice(), HelmholtzM2l::Auto);
    assert_eq!(fmm.report().m2l_max_degree(), Some(crossover));
    assert_eq!(op.m2l_mul_add(), auto_m2l_mul_add(Isa::detect()));
    assert_eq!(fmm.degrees(), degrees);
    assert_eq!(
        op.m2l_on(finest),
        HelmholtzM2l::Batched,
        "{name}, the finest level"
    );
    for level in 2..finest {
        assert_eq!(
            op.m2l_on(level),
            HelmholtzM2l::Rotation,
            "{name}, level {level}"
        );
    }
    check_m2l_times(&name, &fmm, comm);
    drop(fmm);
    let (phi, grad) = difference(&output, &rotation, comm);
    let (error_phi, error_grad) = errors(scenario, &inputs, &output, 0, comm);
    if rank == 0 {
        println!(
            "{name} (crossover {crossover}, degrees {degrees:?}) against Rotation: relative L2 \
             φ {phi:.2e}, ∇φ {grad:.2e}; against the direct sum φ {error_phi:.2e}, ∇φ \
             {error_grad:.2e}"
        );
    }
    assert!(
        phi <= tolerance && grad <= tolerance,
        "{name} against Rotation: φ {phi:e}, ∇φ {grad:e}"
    );
    assert!(
        error_phi < scenario.bound && error_grad < scenario.bound,
        "{name}: φ {error_phi:.2e}, ∇φ {error_grad:.2e} against the direct sum"
    );
    let (_, threaded) = run(&auto.clone().threads(2), &inputs, kind, comm);
    assert_same(&format!("{name}, 2 threads"), &threaded, &output, comm);
    let (_, pairs) = run(
        &auto.clone().tune(|t| t.pair_calls(true)),
        &inputs,
        kind,
        comm,
    );
    assert_same(&format!("{name}, pair by pair"), &pairs, &output, comm);
    check_one_rank(&name, &auto, &inputs, kind, &output, comm);

    // The library's default M2L is Auto, at the rule's own crossover (no tables: a budget of
    // zero), the same on every rank; a named mode kept.
    let planes = match (scenario.k.1 == 0.0, kind) {
        (true, ChargeKind::Real) => 1,
        _ => 2,
    };
    // Yukawa's crossover is its own class's whatever the charges (Helmholtz CH2.1d3a).
    let yukawa = scenario.k.0 == 0.0;
    let rule = default_builder(scenario)
        .dense_budget(0)
        .tune(|t| t.m2l_mul_add(MulAdd::Separate));
    let fmm = rule
        .build::<f64, _>(&inputs.sources, &inputs.targets, comm)
        .unwrap_or_else(|error| panic!("rank {rank}: the build: {error}"));
    let own = if yukawa {
        auto_yukawa_batched_max_degree(Isa::detect())
    } else {
        auto_batched_max_degree(Isa::detect(), planes)
    };
    let agreed = fmm.report().m2l_max_degree().expect("Auto has a crossover");
    let mut smallest = 0u64;
    comm.all_reduce_into(&(own as u64), &mut smallest, SystemOperation::min());
    assert_eq!(agreed as u64, smallest, "{name}: the agreed crossover");
    assert_eq!(
        fmm.report().operator().m2l_choice(),
        HelmholtzM2l::Auto,
        "the default"
    );
    assert_eq!(fmm.report().operator().m2l_mul_add(), MulAdd::Separate);
    assert_eq!(fmm.report().operator().batched_bytes(), 0);
    if rank == 0 {
        println!(
            "{name}: the rule's crossover {agreed} ({}); checks passed in {:.1?}",
            if yukawa {
                "Yukawa".to_string()
            } else {
                format!("{planes} planes")
            },
            start.elapsed()
        );
    }
}

/// Auto's term of the levels' V lists (Helmholtz CH4.0), on the scenario's degrees with one
/// added on levels 2 to the finest but one (as `check_auto`), the crossover above every
/// degree and the exponential M2L off: the shapes the same on every rank and the one-rank
/// FMM's; each level Batched exactly where its estimate of the columns per read reaches m*
/// of its degree, m* the agreed table (every rank's largest); within `DENSE_TOLERANCE` of
/// Rotation, 2 threads (in optimised builds; at opt-level 0 the width checks' runs at 2
/// threads) and the one-rank FMM bit for bit. The library's default (the term and
/// the exponential M2L on) against the direct sum and the one-rank FMM. Batched on every level
/// at named block widths, each the default width's bits (blocks of 1, 7 and 64 at 1 and 2
/// threads; at opt-level 0 1 at 1 thread and 7 at 2). The dense budget per rank: the node
/// budget over the ranks per node. Returns whether a level ran Rotation by the term alone.
pub fn check_batched_term(scenario: &Scenario, comm: &SimpleCommunicator) -> bool {
    let start = Instant::now();
    let rank = comm.rank();
    let name = format!("{}: Batched's term", scenario.name);
    let inputs = Inputs::new(scenario, 1, comm);
    let kind = scenario.charges;
    let (fmm, _) = run(&builder(scenario), &inputs, kind, comm);
    let mut degrees = fmm.degrees().to_vec();
    drop(fmm);
    let finest = degrees.len() - 1;
    for p in &mut degrees[2..finest] {
        *p += 1;
    }
    let scenario = &Scenario {
        degrees: Degrees::PerLevel(degrees.clone()),
        ..scenario.clone()
    };
    let (_, rotation) = run(&builder(scenario), &inputs, kind, comm);
    let auto = builder(scenario)
        .m2l(HelmholtzM2l::Auto)
        .tune(|t| t.auto_plane_wave(false).m2l_max_degree(usize::MAX));
    let (fmm, output) = run(&auto, &inputs, kind, comm);
    let shapes = fmm
        .report()
        .level_shapes()
        .expect("the term is on by default")
        .to_vec();
    assert_eq!(shapes.len(), degrees.len());
    let planes = fmm.densities().multipole_planes();
    // Yukawa's m* is its own class's whatever the charges (Helmholtz CH2.1d3a).
    let yukawa = scenario.k.0 == 0.0;
    // The column kernel runs on the P2P kernel's ISA, the scalar one for the reference.
    let isa = match fmm.report().operator().p2p_kernel() {
        P2pChoice::Isa(isa) => isa,
        _ => Isa::Scalar,
    };
    // m*: the largest of every rank's table, which one machine class makes its own.
    let local: Vec<f64> = (0..=20)
        .map(|p| {
            if yukawa {
                auto_yukawa_batched_min_columns(isa, p)
            } else {
                auto_batched_min_columns(isa, planes, p)
            }
        })
        .collect();
    let mut agreed = vec![0.0f64; local.len()];
    comm.all_reduce_into(&local[..], &mut agreed[..], SystemOperation::max());
    for (p, &m) in agreed.iter().enumerate() {
        assert_eq!(
            fmm.report().operator().m2l_min_columns(p),
            m,
            "{name}: m* at p = {p}"
        );
    }
    let mut on = Vec::new();
    for (level, (shape, &p)) in shapes.iter().zip(&degrees).enumerate().skip(2) {
        // Helmholtz CH4.0m: a level of one block (at most 64 boxes) runs Rotation.
        let want =
            if shape.targets > M2L_BLOCK_TARGETS as u64 && shape.batched_columns() >= agreed[p] {
                HelmholtzM2l::Batched
            } else {
                HelmholtzM2l::Rotation
            };
        assert_eq!(
            fmm.report().operator().m2l_on(level),
            want,
            "{name}, level {level}"
        );
        on.push(want);
    }
    // The shapes: every rank's the same, and the one-rank tree's.
    let flat: Vec<u64> = shapes.iter().flat_map(|s| [s.pairs, s.targets]).collect();
    let mut low = vec![0u64; flat.len()];
    let mut high = vec![0u64; flat.len()];
    comm.all_reduce_into(&flat[..], &mut low[..], SystemOperation::min());
    comm.all_reduce_into(&flat[..], &mut high[..], SystemOperation::max());
    assert_eq!(low, high, "{name}: the shapes differ between ranks");
    if comm.size() > 1 {
        let (sources, _) = union_points(&inputs.sources, comm);
        let (targets, _) = union_points(&inputs.targets, comm);
        let one = SimpleCommunicator::self_comm();
        let single = auto
            .clone()
            .build::<f64, _>(&sources, &targets, &one)
            .unwrap_or_else(|error| panic!("rank {rank}: the one-rank build: {error}"));
        assert_eq!(
            single.report().level_shapes(),
            Some(&shapes[..]),
            "{name}: not the one-rank tree's shapes"
        );
    }
    check_m2l_times(&name, &fmm, comm);
    drop(fmm);
    let (phi, grad) = difference(&output, &rotation, comm);
    if rank == 0 {
        let columns: Vec<String> = shapes[2..]
            .iter()
            .map(|s| format!("{:.1}", s.batched_columns()))
            .collect();
        println!(
            "{name} (degrees {degrees:?}; columns per read {columns:?}; levels {on:?}) against \
             Rotation: relative L2 φ {phi:.2e}, ∇φ {grad:.2e}"
        );
    }
    assert!(
        phi <= DENSE_TOLERANCE && grad <= DENSE_TOLERANCE,
        "{name} against Rotation: φ {phi:e}, ∇φ {grad:e}"
    );
    // At 2 threads (at opt-level 0 the width checks below run Batched at 2 threads).
    if !cfg!(tetraleaf_unoptimized) {
        let (_, threaded) = run(&auto.clone().threads(2), &inputs, kind, comm);
        assert_same(&format!("{name}, 2 threads"), &threaded, &output, comm);
    }
    check_one_rank(&name, &auto, &inputs, kind, &output, comm);

    // The library's default, the term and the exponential M2L on, at the rule's crossover.
    let default = default_builder(scenario);
    let (fmm, output) = run(&default, &inputs, kind, comm);
    assert!(
        fmm.report().level_shapes().is_some(),
        "{name}: the term by default"
    );
    drop(fmm);
    let (error_phi, error_grad) = errors(scenario, &inputs, &output, 0, comm);
    assert!(
        error_phi < scenario.bound && error_grad < scenario.bound,
        "{name}, the default: φ {error_phi:.2e}, ∇φ {error_grad:.2e} against the direct sum"
    );
    check_one_rank(
        &format!("{name}, the default"),
        &default,
        &inputs,
        kind,
        &output,
        comm,
    );

    // The split: Batched on every level (no term) at the default width and at named ones.
    let every = auto.clone().tune(|t| t.batched_term(false));
    let (fmm, wide) = run(&every, &inputs, kind, comm);
    assert!((2..=finest).all(|l| fmm.report().operator().m2l_on(l) == HelmholtzM2l::Batched));
    assert_eq!(fmm.report().level_shapes(), None);
    drop(fmm);
    let widths: &[(usize, usize)] = if cfg!(tetraleaf_unoptimized) {
        &[(1, 1), (7, 2)]
    } else {
        &[(1, 1), (1, 2), (7, 1), (7, 2), (64, 1), (64, 2)]
    };
    for &(width, threads) in widths {
        let (fmm, narrow) = run(
            &every
                .clone()
                .tune(|t| t.m2l_block_targets(width))
                .threads(threads),
            &inputs,
            kind,
            comm,
        );
        assert_eq!(fmm.report().operator().m2l_block_targets(), Some(width));
        drop(fmm);
        assert_same(
            &format!("{name}, blocks of {width} at {threads} threads"),
            &narrow,
            &wide,
            comm,
        );
    }
    // The row slices (Helmholtz CH4.0f): forced counts, serially and threaded, and `Auto` at 8
    // threads, where every level of this tree has fewer full blocks than threads.
    let slices: &[(BatchedRows, usize)] = if cfg!(tetraleaf_unoptimized) {
        &[(BatchedRows::Slices(3), 2)]
    } else {
        &[
            (BatchedRows::Slices(1), 3),
            (BatchedRows::Slices(2), 1),
            (BatchedRows::Slices(3), 2),
            (BatchedRows::Slices(3), 3),
            (BatchedRows::Slices(7), 2),
            (BatchedRows::Auto, 8),
            (BatchedRows::Off, 8),
        ]
    };
    for &(rows, threads) in slices {
        let (fmm, sliced) = run(
            &every
                .clone()
                .tune(|t| t.batched_rows(rows))
                .threads(threads),
            &inputs,
            kind,
            comm,
        );
        assert_eq!(fmm.report().operator().batched_rows(), rows);
        drop(fmm);
        assert_same(
            &format!("{name}, rows {rows} at {threads} threads"),
            &sliced,
            &wide,
            comm,
        );
    }

    // The node budget: the default per rank (read from a build without tables), and a node
    // budget of the finest level's tables per rank, which batches the finest level alone. The
    // tables per rank (`NodeTables::PerRank`), whose budget is divided by the ranks per node (under
    // the default's per node it is not; `default_builder` names no node tables since group H).
    let per_rank = |t: HelmholtzTuning| t.node_tables(NodeTables::PerRank);
    let fmm = builder(scenario)
        .tune(per_rank)
        .dense_budget(0)
        .build::<f64, _>(&inputs.sources, &inputs.targets, comm)
        .unwrap_or_else(|error| panic!("rank {rank}: the build: {error}"));
    let ranks = fmm.report().ranks_per_node();
    assert_eq!(fmm.report().dense_budget(), 0);
    drop(fmm);
    let fmm = builder(scenario)
        .tune(per_rank)
        .build::<f64, _>(&inputs.sources, &inputs.targets, comm)
        .unwrap_or_else(|error| panic!("rank {rank}: the build: {error}"));
    assert_eq!(
        fmm.report().dense_budget(),
        DEFAULT_DENSE_BUDGET.min(DEFAULT_DENSE_NODE_BUDGET / ranks),
        "{name}: the default budget per rank"
    );
    drop(fmm);
    let finest_bytes = BatchedM2l::<f64>::level_bytes(degrees[finest]);
    let fmm = auto
        .clone()
        .tune(|t| {
            per_rank(t)
                .batched_term(false)
                .dense_node_budget(finest_bytes * ranks)
        })
        .build::<f64, _>(&inputs.sources, &inputs.targets, comm)
        .unwrap_or_else(|error| panic!("rank {rank}: the build: {error}"));
    assert_eq!(
        fmm.report().dense_budget(),
        finest_bytes,
        "{name}: the node's share"
    );
    assert_eq!(
        fmm.report().operator().m2l_on(finest),
        HelmholtzM2l::Batched
    );
    assert!((2..finest).all(|l| fmm.report().operator().m2l_on(l) == HelmholtzM2l::Rotation));
    drop(fmm);
    if rank == 0 {
        println!(
            "{name}: {ranks} rank(s) per node; checks passed in {:.1?}",
            start.elapsed()
        );
    }
    on.contains(&HelmholtzM2l::Rotation)
}

/// The exponential M2L (module documentation): the rule's precisions, the direct sum and
/// Rotation's error, the pair path, threads, the one-rank FMM, two vectors and named
/// precisions.
/// With `bounds`, also the bounded waves buffer (`check_plane_wave_buffer`); returns
/// whether its floor took more chunks than the default budget on some rank. On the plan
/// without the empty-box rule (Helmholtz CH4.0d1), so that the clusters' finest level keeps
/// more V sources than the floor holds; `check_empty_boxes` runs PlaneWave with the rule.
pub fn check_plane_wave(scenario: &Scenario, bounds: bool, comm: &SimpleCommunicator) -> bool {
    let start = Instant::now();
    let rank = comm.rank();
    let name = format!("{}: PlaneWave", scenario.name);
    let inputs = Inputs::new(scenario, 1, comm);
    let kind = scenario.charges;
    let full = builder(scenario).tune(|t| t.empty_boxes(false));
    let (fmm, rotation) = run(&full, &inputs, kind, comm);
    let degrees = fmm.degrees().to_vec();
    drop(fmm);
    // The domain is the unit cube, r₀ = ½.
    let k_root = C::new(scenario.k.0, scenario.k.1) * 0.5;
    let tolerance = match scenario.degrees {
        Degrees::Tolerance(epsilon) => Some(epsilon),
        Degrees::PerLevel(_) => None,
    };
    let rule = select(k_root, &degrees, tolerance);
    let tables = full.clone().m2l(HelmholtzM2l::PlaneWave);
    let (fmm, output) = run(&tables, &inputs, kind, comm);
    let op = fmm.report().operator();
    assert_eq!(op.m2l_choice(), HelmholtzM2l::PlaneWave);
    for (level, &precision) in rule.iter().enumerate().skip(2) {
        assert_eq!(op.plane_wave_precision(level), precision, "level {level}");
        let want = match precision {
            Some(_) => HelmholtzM2l::PlaneWave,
            None => HelmholtzM2l::Rotation,
        };
        assert_eq!(op.m2l_on(level), want, "{name}, level {level}");
    }
    assert!(
        rule.iter().any(Option::is_some),
        "{name}: a level with waves"
    );
    let bytes = op.plane_wave_bytes();
    let (whole_buffer, whole_counts) = (op.plane_wave_buffer_bytes(), op.plane_wave_counts());
    let ranks_per_node = fmm.report().ranks_per_node();
    assert!((1..=comm.size() as usize).contains(&ranks_per_node));
    assert_eq!(
        op.plane_wave_buffer(),
        Some(DEFAULT_PLANE_WAVE_NODE_BUDGET / ranks_per_node),
        "{name}: the node budget over the ranks per node"
    );
    let mut calls = 0usize;
    comm.all_reduce_into(
        &whole_counts.level_calls,
        &mut calls,
        SystemOperation::sum(),
    );
    assert!(calls > 0, "{name}: level calls with waves");
    assert!(
        everywhere(whole_counts.chunks <= whole_counts.level_calls, comm),
        "{name}: one chunk per level call within the default budget"
    );
    check_m2l_times(&name, &fmm, comm);
    check_plane_wave_times(&name, &fmm, comm);
    assert_eq!(op.plane_wave_split(), PlaneWaveSplit::Auto);
    drop(fmm);
    let (phi, grad) = difference(&output, &rotation, comm);
    let (error_phi, error_grad) = errors(scenario, &inputs, &output, 0, comm);
    let (rotation_phi, rotation_grad) = errors(scenario, &inputs, &rotation, 0, comm);
    if rank == 0 {
        let ratio = |a: f64, b: f64| if b > 0.0 { a / b } else { 0.0 };
        println!(
            "{name} (precisions {rule:?}, {:.1} MB) against the direct sum: φ {error_phi:.2e}, \
             ∇φ {error_grad:.2e}, {:.3}× and {:.3}× Rotation's; against Rotation φ {phi:.2e}, \
             ∇φ {grad:.2e}",
            bytes as f64 / 1e6,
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
    let (fmm, threaded) = run(&tables.clone().threads(2), &inputs, kind, comm);
    let threaded_counts = fmm.report().operator().plane_wave_counts();
    drop(fmm);
    assert_same(&format!("{name}, 2 threads"), &threaded, &output, comm);
    check_one_rank(&name, &tables, &inputs, kind, &output, comm);
    check_plane_wave_split(
        &name,
        &tables,
        (&inputs, kind, &output),
        (whole_counts, threaded_counts),
        comm,
    );

    // The bounded buffer, on the scenarios the caller names (at opt-level 0 the one whose
    // levels chunk).
    let floor_chunked = bounds
        && check_plane_wave_buffer(
            &name,
            &tables,
            (&inputs, kind, &output),
            (bytes, whole_buffer, whole_counts),
            ranks_per_node,
            comm,
        );

    // Keep the two-column comparison. With bounds, also check a pair
    // followed by a single column, both with and without room to pair.
    let two = Inputs::new(scenario, 2, comm);
    let (_, both) = run(&tables.clone().vectors(2), &two, kind, comm);
    let odd = bounds.then(|| {
        let three = Inputs::new(scenario, 3, comm);
        let wide = tables.clone().vectors(3);
        let (_, paired) = run(
            &wide.clone().tune(|t| t.plane_wave_budget(usize::MAX)),
            &three,
            kind,
            comm,
        );
        let (_, narrow) = run(&wide.tune(|t| t.plane_wave_budget(0)), &three, kind, comm);
        assert_same(&name, &paired, &narrow, comm);
        (three, paired)
    });
    let all = odd.as_ref().map_or(&two, |(inputs, _)| inputs);
    for v in 0..all.charges.len() {
        let one = Inputs {
            sources: all.sources.clone(),
            targets: all.targets.clone(),
            charges: vec![all.charges[v].clone()],
        };
        let (_, single) = run(&tables, &one, kind, comm);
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
        let expected = column(&single, 0);
        if v < 2 {
            assert!(
                everywhere(column(&both, v) == expected, comm),
                "{name}: vector {v} of two"
            );
        }
        if let Some((_, three)) = &odd {
            assert!(
                everywhere(column(three, v) == expected, comm),
                "{name}: vector {v} of three"
            );
        }
    }

    // Named precisions: none on every level is Rotation's level call bit for bit; iprec 1
    // on the finest level and none above, the finest level alone.
    let none = tables
        .clone()
        .tune(|t| t.plane_wave_precision(PlaneWavePrecision::PerLevel(vec![None; degrees.len()])));
    let (fmm, all_rotation) = run(&none, &inputs, kind, comm);
    assert!(
        (2..degrees.len()).all(|l| fmm.report().operator().m2l_on(l) == HelmholtzM2l::Rotation)
    );
    assert_eq!(fmm.report().operator().plane_wave_bytes(), 0);
    drop(fmm);
    assert_same(
        &format!("{name}, no level named"),
        &all_rotation,
        &rotation,
        comm,
    );
    let finest = degrees.len() - 1;
    let mut named = vec![None; degrees.len()];
    named[finest] = Some(Precision::Iprec1);
    let one_level = tables
        .clone()
        .tune(|t| t.plane_wave_precision(PlaneWavePrecision::PerLevel(named)));
    let (fmm, finest_only) = run(&one_level, &inputs, kind, comm);
    let op = fmm.report().operator();
    assert_eq!(op.plane_wave_precision(finest), Some(Precision::Iprec1));
    assert_eq!(op.m2l_on(finest), HelmholtzM2l::PlaneWave);
    assert!((2..finest).all(|l| op.m2l_on(l) == HelmholtzM2l::Rotation));
    drop(fmm);
    let (error_phi, error_grad) = errors(scenario, &inputs, &finest_only, 0, comm);
    assert!(
        error_phi < scenario.bound && error_grad < scenario.bound,
        "{name}, iprec 1 on the finest level: φ {error_phi:.2e}, ∇φ {error_grad:.2e}"
    );

    // The pair path: CH6.1c's translation of each pair along the merge's direction, one
    // conversion per pair. At opt-level 0 (`tetraleaf_unoptimized`), on a tree with waves on
    // several levels, on the finest level's waves alone (its sparse parents; every level took
    // 25 s on the M6).
    let several = rule.iter().filter(|p| p.is_some()).count() > 1;
    let (merged, merged_output) = match cfg!(tetraleaf_unoptimized) && several {
        true => (&one_level, &finest_only),
        false => (&tables, &output),
    };
    let (_, pairs) = run(
        &merged.clone().tune(|t| t.pair_calls(true)),
        &inputs,
        kind,
        comm,
    );
    let (phi, grad) = difference(merged_output, &pairs, comm);
    if rank == 0 {
        println!("{name}: merge and shift against the pair path φ {phi:.2e}, ∇φ {grad:.2e}");
    }
    assert!(
        phi <= PLANE_PAIR_TOLERANCE && grad <= PLANE_PAIR_TOLERANCE,
        "{name} against the pair path: φ {phi:e}, ∇φ {grad:e}"
    );
    if rank == 0 {
        println!("{name} checks passed in {:.1?}", start.elapsed());
    }
    let mut chunked = false;
    comm.all_reduce_into(&floor_chunked, &mut chunked, SystemOperation::logical_or());
    chunked
}

/// The named `PlaneWaveRaise` forms (CH6.1h) on a scenario of [`check_resolving_degree`],
/// against its default output (`rule`, `PlaneWaveRaise::Rule`): each form's stores and M2L
/// at the raised degrees, its translations at the degrees given (`Level`: raised); the form
/// the rule resolves to the default's output bit for bit; each other form within
/// `PLANE_WAVE_RATIO` of Rotation's errors (`M2l` at 10⁻⁸, outside the rule's band, printed
/// only: it erred 1.53× on one of the report's cases), 2 threads and on P ranks the one-rank
/// FMM bit for bit; `Leaves` `Level`'s output bit for bit where no level below level 2 is
/// raised (the translations between raised levels and level 1 or 0 carry nothing that
/// reaches the output), else not; `M2l` never `Level`'s (the raised levels' leaves at the
/// degrees given).
pub fn check_m2l_raise(
    scenario: &Scenario,
    tables: &HelmholtzFmmBuilder,
    (inputs, given, raised, rule): (&Inputs, &[usize], &[usize], &Output<f64>),
    rotation: (f64, f64),
    comm: &SimpleCommunicator,
) {
    let Degrees::Tolerance(epsilon) = scenario.degrees else {
        panic!("{}: the rule reads a tolerance", scenario.name);
    };
    let resolved = PlaneWaveRaise::Rule.resolved(Some(epsilon));
    let mut outputs = Vec::new();
    for raise in [
        PlaneWaveRaise::Level,
        PlaneWaveRaise::Leaves,
        PlaneWaveRaise::M2l,
    ] {
        let name = format!("{}: PlaneWave raised by {raise:?}", scenario.name);
        let kind = scenario.charges;
        let named = tables.clone().tune(|t| t.plane_wave_raise(raise));
        let (fmm, output) = run(&named, inputs, kind, comm);
        let op = fmm.report().operator();
        assert_eq!(op.plane_wave_raise(), raise, "{name}");
        assert_eq!(fmm.degrees(), raised, "{name}: the degrees");
        let translations: Vec<usize> = (0..given.len()).map(|l| op.translation_degree(l)).collect();
        let want = if raise == PlaneWaveRaise::Level {
            raised
        } else {
            given
        };
        assert_eq!(translations, want, "{name}: the translation degrees");
        drop(fmm);
        if raise == resolved {
            assert_same(&format!("{name}, the rule's"), &output, rule, comm);
        } else {
            let within = check_raise_errors(&name, scenario, inputs, &output, rotation, comm);
            if !(raise == PlaneWaveRaise::M2l && epsilon < 1e-7) {
                within.unwrap_or_else(|message| panic!("{message}"));
            }
            let (_, threaded) = run(&named.clone().threads(2), inputs, kind, comm);
            assert_same(&format!("{name}, 2 threads"), &threaded, &output, comm);
            check_one_rank(&name, &named, inputs, kind, &output, comm);
        }
        outputs.push(output);
    }
    let [level, leaves, m2l] = &outputs[..] else {
        unreachable!("three forms")
    };
    let name = scenario.name;
    if (3..given.len()).any(|l| given[l] < raised[l]) {
        let same = everywhere(bits(leaves) == bits(level), comm);
        assert!(!same, "{name}: Leaves' output not Level's");
    } else {
        assert_same(
            &format!("{name}, Leaves' output Level's"),
            leaves,
            level,
            comm,
        );
    }
    let same = everywhere(bits(m2l) == bits(level), comm);
    assert!(!same, "{name}: M2l's output not Level's");
}

/// A form's errors against the direct sum over Rotation's, printed on rank 0; `Err` with the
/// message if either is above `PLANE_WAVE_RATIO` (the same on every rank: the errors are
/// reduced over the ranks).
pub fn check_raise_errors(
    name: &str,
    scenario: &Scenario,
    inputs: &Inputs,
    output: &Output<f64>,
    (rotation_phi, rotation_grad): (f64, f64),
    comm: &SimpleCommunicator,
) -> Result<(), String> {
    let (error_phi, error_grad) = errors(scenario, inputs, output, 0, comm);
    let ratio = |a: f64, b: f64| if b > 0.0 { a / b } else { 0.0 };
    if comm.rank() == 0 {
        println!(
            "{name} against the direct sum: φ {error_phi:.2e}, ∇φ {error_grad:.2e}, {:.3}× and \
             {:.3}× Rotation's",
            ratio(error_phi, rotation_phi),
            ratio(error_grad, rotation_grad),
        );
    }
    if error_phi <= PLANE_WAVE_RATIO * rotation_phi
        && error_grad <= PLANE_WAVE_RATIO * rotation_grad
    {
        Ok(())
    } else {
        Err(format!(
            "{name}: φ {error_phi:.2e}, ∇φ {error_grad:.2e} against Rotation's \
             {rotation_phi:.2e}, {rotation_grad:.2e}"
        ))
    }
}

/// Merge and shift split by child and by parents (CH6.2f): each named the default's output
/// bit for bit, by parents at 2 threads (at 1 it is the default's path), by child at 1 and 2
/// threads and on several ranks against the one-rank FMM, each chunk split as named; the
/// default (`counts` at 1 and at 2 threads) never by child at one thread and by child on some
/// rank at 2 (level 2 has at most 64 boxes, within 64 per thread).
pub fn check_plane_wave_split(
    name: &str,
    tables: &HelmholtzFmmBuilder,
    (inputs, kind, output): (&Inputs, ChargeKind, &Output<f64>),
    (one, two): (PlaneWaveCounts, PlaneWaveCounts),
    comm: &SimpleCommunicator,
) {
    let mut by_child = 0usize;
    comm.all_reduce_into(&two.by_child, &mut by_child, SystemOperation::sum());
    assert!(
        everywhere(one.by_child == 0, comm) && by_child > 0,
        "{name}: the default split by child at 2 threads only ({one:?}, {two:?})"
    );
    for (split, threads) in [
        (PlaneWaveSplit::Parents, 2),
        (PlaneWaveSplit::Children, 1),
        (PlaneWaveSplit::Children, 2),
    ] {
        let named = tables
            .clone()
            .tune(|t| t.plane_wave_split(split))
            .threads(threads);
        let (fmm, got) = run(&named, inputs, kind, comm);
        let op = fmm.report().operator();
        let counts = op.plane_wave_counts();
        let want = match split {
            PlaneWaveSplit::Children => counts.chunks,
            _ => 0,
        };
        assert!(
            everywhere(
                op.plane_wave_split() == split && counts.by_child == want,
                comm
            ),
            "{name}: {split:?} at {threads} threads split {counts:?}"
        );
        drop(fmm);
        assert_same(
            &format!("{name}, {split:?}, {threads} threads"),
            &got,
            output,
            comm,
        );
    }
    let children = tables
        .clone()
        .tune(|t| t.plane_wave_split(PlaneWaveSplit::Children));
    check_one_rank(
        &format!("{name}, {:?}", PlaneWaveSplit::Children),
        &children,
        inputs,
        kind,
        output,
        comm,
    );
}

/// The waves buffer bounded (CH6.2a): at the floor (a budget of 0: `MIN_BUFFER_BOXES` boxes
/// of a level), at twice the floor's buffer and (in optimised builds) unbounded, the output
/// of the default budget, `output` (a whole level here), bit for bit; the floor at 2 threads
/// and, on several ranks, against the one-rank FMM (which chunks the union's levels). The
/// greedy cut takes the fewest chunks of each capacity, so a larger bound never takes more.
/// `whole` is the default build's `plane_wave_bytes`, buffer bytes and counts. Returns
/// whether the floor took more chunks than the default on this rank.
pub fn check_plane_wave_buffer(
    name: &str,
    tables: &HelmholtzFmmBuilder,
    (inputs, kind, output): (&Inputs, ChargeKind, &Output<f64>),
    (bytes, whole_buffer, whole_counts): (usize, usize, PlaneWaveCounts),
    ranks_per_node: usize,
    comm: &SimpleCommunicator,
) -> bool {
    let rank = comm.rank();
    let floor = tables.clone().tune(|t| t.plane_wave_budget(0));
    let (fmm, bounded) = run(&floor, inputs, kind, comm);
    let op = fmm.report().operator();
    let floor_counts = op.plane_wave_counts();
    let floor_buffer = op.plane_wave_buffer_bytes();
    // The build never held more than the bound's buffer, not even before the bound was set
    // (Helmholtz CH4.0c: the whole level's, 218 GB on W3 at kD = 500).
    let ok = op.plane_wave_buffer() == Some(0)
        && op.plane_wave_buffer_peak_bytes() == floor_buffer
        && floor_buffer <= whole_buffer
        && op.plane_wave_bytes() <= bytes
        && floor_counts.level_calls == whole_counts.level_calls
        && floor_counts.chunks >= whole_counts.chunks
        && floor_counts.waves >= whole_counts.waves
        // A level call with more sources than the floor holds runs in several chunks.
        && (whole_counts.waves <= 3 * MIN_BUFFER_BOXES * whole_counts.level_calls
            || floor_counts.chunks > whole_counts.chunks);
    assert!(
        everywhere(ok, comm),
        "{name}: the floor's buffer and counts ({floor_counts:?} against {whole_counts:?}; \
         the buffer {floor_buffer} bytes, its peak {})",
        op.plane_wave_buffer_peak_bytes()
    );
    let floor_chunked = floor_counts.chunks > whole_counts.chunks;
    drop(fmm);
    assert_same(&format!("{name}, the floor bound"), &bounded, output, comm);
    let twice = (2 * floor_buffer).saturating_mul(ranks_per_node);
    let (fmm, bounded) = run(
        &tables.clone().tune(|t| t.plane_wave_budget(twice)),
        inputs,
        kind,
        comm,
    );
    let middle_counts = fmm.report().operator().plane_wave_counts();
    drop(fmm);
    assert!(
        everywhere(
            (whole_counts.chunks..=floor_counts.chunks).contains(&middle_counts.chunks),
            comm
        ),
        "{name}: twice the floor's chunks {middle_counts:?}"
    );
    if rank == 0 {
        println!(
            "{name}: the whole level's buffer {:.2} MB, {} chunks, {} waves; at the floor \
             {} chunks, {} waves; at twice the floor {} chunks, {} waves (rank 0)",
            whole_buffer as f64 / 1e6,
            whole_counts.chunks,
            whole_counts.waves,
            floor_counts.chunks,
            floor_counts.waves,
            middle_counts.chunks,
            middle_counts.waves,
        );
    }
    assert_same(&format!("{name}, twice the floor"), &bounded, output, comm);
    // Unbounded in optimised builds only (not at opt-level 0, `tetraleaf_unoptimized`; the
    // default budget holds a whole level here).
    if !cfg!(tetraleaf_unoptimized) {
        let (fmm, bounded) = run(
            &tables.clone().tune(|t| t.plane_wave_budget(usize::MAX)),
            inputs,
            kind,
            comm,
        );
        let ok = fmm.report().operator().plane_wave_buffer().is_none()
            && fmm.report().operator().plane_wave_counts() == whole_counts;
        assert!(everywhere(ok, comm), "{name}: unbounded");
        drop(fmm);
        assert_same(&format!("{name}, unbounded"), &bounded, output, comm);
    }
    // The floor at 2 threads, split by child and by parents (CH6.2f).
    for (split, label) in [
        (PlaneWaveSplit::Children, "by child"),
        (PlaneWaveSplit::Parents, "by parents"),
    ] {
        let (_, bounded) = run(
            &floor.clone().tune(|t| t.plane_wave_split(split)).threads(2),
            inputs,
            kind,
            comm,
        );
        assert_same(
            &format!("{name}, the floor, 2 threads, {label}"),
            &bounded,
            output,
            comm,
        );
    }
    check_one_rank(
        &format!("{name}, the floor"),
        &floor,
        inputs,
        kind,
        output,
        comm,
    );
    floor_chunked
}

/// The Rotation M2L by pairs (Helmholtz CH4.0i): every split, thread count and buffer the
/// output of target by target at one thread, bit for bit, with the level calls by pairs
/// counted; two vectors; the library's M2L; on P ranks the one-rank FMM at the floor.
pub fn check_rcr_split(scenario: &Scenario, comm: &SimpleCommunicator) {
    let name = scenario.name;
    let kind = scenario.charges;
    // The sum over the ranks of the level calls by pairs, per level.
    let calls = |fmm: &HelmholtzFmm<'_, f64>| -> Vec<usize> {
        let mut local = fmm.report().operator().rcr_counts().level_calls.clone();
        local.resize(fmm.nlevels(), 0);
        let mut summed = vec![0usize; local.len()];
        comm.all_reduce_into(&local[..], &mut summed[..], SystemOperation::sum());
        summed
    };
    for (m, base) in [(1, builder(scenario)), (2, builder(scenario).vectors(2))] {
        let inputs = Inputs::new(scenario, m, comm);
        let boxes = base.clone().tune(|t| t.rcr_split(RcrSplit::Boxes));
        let (fmm, want) = run(&boxes, &inputs, kind, comm);
        assert!(
            calls(&fmm).iter().all(|&c| c == 0),
            "{name}: by boxes, a level call by pairs"
        );
        drop(fmm);
        // The pool with the default buffer (a whole level a chunk) and at the floor (one
        // pair per thread, so rows span chunks), serially, and Auto.
        let runs = [
            (RcrSplit::Pairs, 1, None),
            (RcrSplit::Pairs, 2, None),
            (RcrSplit::Pairs, 3, Some(0)),
            (RcrSplit::Auto, 20, None),
        ];
        for (split, threads, budget) in runs {
            let mut named = base.clone().tune(|t| t.rcr_split(split)).threads(threads);
            if let Some(bytes) = budget {
                named = named.tune(|t| t.rcr_budget(bytes));
            }
            let what =
                format!("{name}, m = {m}: {split:?} at {threads} threads, budget {budget:?}");
            let (fmm, got) = run(&named, &inputs, kind, comm);
            let by_level = calls(&fmm);
            let counts = fmm.report().operator().rcr_counts().clone();
            let calls_here: usize = counts.level_calls.iter().sum();
            assert!(
                everywhere(fmm.report().operator().rcr_split() == split, comm),
                "{what}: the split as built"
            );
            match split {
                // Every Rotation level with pairs: level 2 on some rank at least.
                RcrSplit::Pairs => assert!(by_level[2] > 0, "{what}: level 2 not by pairs"),
                // Auto's rule reads the degree: by pairs only on levels of degree at least
                // RCR_PAIR_FEW_DEGREE (none here, p ≤ 15), whatever the threads.
                _ => {
                    let degrees = fmm.degrees();
                    assert!(
                        (0..by_level.len())
                            .all(|l| by_level[l] == 0 || degrees[l] >= RCR_PAIR_FEW_DEGREE),
                        "{what}: by pairs below the rule's degree ({by_level:?}, {degrees:?})"
                    );
                }
            }
            // At the floor (one pair per thread) a level call takes a chunk per `threads`
            // pairs, so more chunks than calls wherever a call has more pairs.
            if budget == Some(0) && split == RcrSplit::Pairs {
                assert!(
                    everywhere(calls_here == 0 || counts.chunks > calls_here, comm),
                    "{what}: the floor did not chunk ({counts:?})"
                );
            }
            drop(fmm);
            assert_same(&what, &got, &want, comm);
        }
        let floor = base
            .clone()
            .tune(|t| t.rcr_split(RcrSplit::Pairs).rcr_budget(0));
        check_one_rank(
            &format!("{name}, m = {m}: by pairs at the floor"),
            &floor,
            &inputs,
            kind,
            &want,
            comm,
        );
    }
    // The library's M2L (Auto: waves or Batched on some levels, Rotation on the others).
    let inputs = Inputs::new(scenario, 1, comm);
    let auto = default_builder(scenario);
    let (_, want) = run(
        &auto.clone().tune(|t| t.rcr_split(RcrSplit::Boxes)),
        &inputs,
        kind,
        comm,
    );
    let (fmm, got) = run(
        &auto
            .tune(|t| t.rcr_split(RcrSplit::Pairs).rcr_budget(0))
            .threads(3),
        &inputs,
        kind,
        comm,
    );
    let rotation = (2..fmm.nlevels())
        .filter(|&l| fmm.report().operator().m2l_on(l) == HelmholtzM2l::Rotation)
        .count();
    let by_level = calls(&fmm);
    let pairs_calls: usize = by_level.iter().sum();
    assert!(
        rotation == 0 || pairs_calls > 0,
        "{name}: Auto's M2L with Rotation levels, none by pairs"
    );
    let ok = (2..fmm.nlevels()).all(|l| {
        fmm.report().operator().m2l_on(l) == HelmholtzM2l::Rotation
            || fmm
                .report()
                .operator()
                .rcr_counts()
                .level_calls
                .get(l)
                .copied()
                .unwrap_or(0)
                == 0
    });
    assert!(
        everywhere(ok, comm),
        "{name}: by pairs on a level without Rotation"
    );
    if comm.rank() == 0 {
        println!(
            "{name}: by pairs bit for bit by boxes; under Auto {rotation} Rotation levels, \
             level calls by pairs per level {by_level:?}"
        );
    }
    drop(fmm);
    assert_same(&format!("{name}: Auto's M2L by pairs"), &got, &want, comm);
}
