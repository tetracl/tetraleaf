//! The matrix M2L families' tables one copy per node (Helmholtz CH8.0b; `docs/design/node-tables.md`):
//! its own executable, small enough to run at 40 ranks per node on Kathleen, whose one test
//! initialises MPI at `Threading::Funneled`, over the scenarios of `helmholtz_common/`.
//!
//! Each case builds the same FMM twice, with `NodeTables::PerRank` and with `NodeTables::PerNode`, at
//! the same levels (the node budget `usize::MAX`, so that the per-rank budget alone chooses them), and
//! checks every output bit for bit (potentials and gradients, through f64 bits; two vectors), the same
//! M2L on every level, that at least a given number of levels run the case's family (two on the cube
//! for Dense, Classes and Batched, so that a window holds levels at offsets; so the check is not
//! vacuous), the bytes
//! on each rank (the node's copy on its leader alone; the class transforms on every rank), and the
//! one-rank FMM (`check_one_rank`) for the per-node f64 runs. The cases: Dense, Classes and Batched on
//! the cube at kD = 1 (complex charges, gradients; two levels of tables, so a window holds levels at
//! offsets), Dense at f32 there, Dense at two threads, the library's Auto (`default_builder`) on that
//! cube (a Batched level) and on the sphere at kD = 30 (the waves; on NEON no matrix level, so no window,
//! on AVX-512 also a Batched level), and
//! Yukawa's one-plane tables (Dense and Batched on the κD = 1 cube, rank 0 empty).
//!
//! The budget (`check_budget`): with a node budget that holds the finest level's tables once, the
//! per-node run keeps that level at every number of ranks per node (the levels of the undivided
//! budget), while the per-rank run, which divides the node budget by the ranks per node, sends it to
//! Rotation from two ranks per node on.
//!
//! Ranks that set `node_tables` differently all fail the build with `HelmholtzFmmError::NodeTables`
//! (`check_disagreement`).
//!
//! Every comparison is agreed by an all-reduce, so a failure fails every rank. Run by hand:
//! `.github/scripts/run-mpi-tests.sh build helmholtz_node`, then `run helmholtz_node 2 4 6`; on
//! Kathleen at 2 nodes × 40 (`tools/kathleen/submit.sh --qos=test --nodes=2
//! --export=ALL,MPI_TESTS_ONLY=helmholtz_node -- mpi.sbatch 80`).

use std::time::Instant;

use mpi::Threading;
use mpi::datatype::Equivalence;
use mpi::topology::SimpleCommunicator;
use mpi::traits::Communicator;
use tetraleaf_exec::helmholtz::{
    ChargeKind, Charges, HelmholtzFmmBuilder, HelmholtzFmmError, HelmholtzM2l, NodeTables, Output,
};
use tetraleaf_exec::operator::SimdScalar;
use tetraleaf_math::RealScalar;
use tetraleaf_node::Node;
use tetraleaf_tables::helmholtz::classes::CubeTransforms;
use tetraleaf_tables::helmholtz::dense::DenseM2l;

#[allow(
    dead_code,
    reason = "shared by the Helmholtz FMM executables, each using a part"
)]
mod helmholtz_common;
use helmholtz_common::*;

/// What a run gives the checks.
struct Run {
    /// Every output value's bits (f64 bits of each value), potentials then gradients.
    bits: Vec<u64>,
    /// The output at f64, for `check_one_rank` (f64 runs only).
    output: Option<Output<f64>>,
    /// The M2L on every level.
    m2l: Vec<HelmholtzM2l>,
    /// The degrees of every level.
    degrees: Vec<usize>,
    /// The tables' bytes (dense, class, batched) and those this rank allocated.
    bytes: usize,
    bytes_on_rank: usize,
    /// The class transforms' bytes on this rank.
    transforms: usize,
    /// The ranks per node and the setting, as the FMM reports them.
    ranks_per_node: usize,
    node_tables: NodeTables,
}

/// Builds and evaluates at T, the charges rounded to T.
fn run_at<T: SimdScalar + Equivalence + Default>(
    builder: &HelmholtzFmmBuilder,
    inputs: &Inputs,
    kind: ChargeKind,
    comm: &SimpleCommunicator,
) -> Run {
    let rounded: Vec<(Vec<T>, Vec<T>)> = inputs
        .charges
        .iter()
        .map(|(re, im)| {
            (
                re.iter().map(|&x| T::from_f64(x)).collect(),
                im.iter().map(|&x| T::from_f64(x)).collect(),
            )
        })
        .collect();
    let charges: Vec<Charges<'_, T>> = rounded
        .iter()
        .map(|(re, im)| match kind {
            ChargeKind::Real => Charges::Real(re),
            ChargeKind::Complex => Charges::Complex { re, im },
        })
        .collect();
    let mut fmm = builder
        .build::<T, _>(&inputs.sources, &inputs.targets, comm)
        .unwrap_or_else(|error| panic!("rank {}: the build: {error}", comm.rank()));
    let output = fmm
        .evaluate(&charges)
        .unwrap_or_else(|error| panic!("rank {}: the evaluation: {error}", comm.rank()));
    let mut bits: Vec<u64> = output
        .potential
        .iter()
        .map(|x| RealScalar::to_f64(*x).to_bits())
        .collect();
    if let Some(gradient) = &output.gradient {
        bits.extend(
            gradient
                .as_flattened()
                .iter()
                .map(|x| RealScalar::to_f64(*x).to_bits()),
        );
    }
    let op = fmm.operator();
    // The class transforms, which every rank builds: those of the largest degree with Classes.
    let transforms = (0..fmm.nlevels())
        .filter(|&l| op.m2l_on(l) == HelmholtzM2l::Classes)
        .map(|l| fmm.degrees()[l])
        .max()
        .map_or(0, CubeTransforms::<T>::bytes_for);
    let run = Run {
        bits,
        output: None,
        m2l: (0..fmm.nlevels()).map(|l| op.m2l_on(l)).collect(),
        degrees: fmm.degrees().to_vec(),
        bytes: op.dense_bytes() + op.class_bytes() + op.batched_bytes(),
        bytes_on_rank: op.matrix_bytes_on_rank(),
        transforms,
        ranks_per_node: fmm.ranks_per_node(),
        node_tables: fmm.node_tables(),
    };
    // The FMM, and with it the node's windows, dropped here on every rank alike.
    drop(fmm);
    if let Some(f64_output) = (&output as &dyn std::any::Any).downcast_ref::<Output<f64>>() {
        return Run {
            output: Some(f64_output.clone()),
            ..run
        };
    }
    run
}

/// The checks of one case: `builder` per rank and per node at the same levels.
fn check_case<T: SimdScalar + Equivalence + Default>(
    name: &str,
    scenario: &Scenario,
    builder: HelmholtzFmmBuilder,
    family: &[HelmholtzM2l],
    min_levels: usize,
    node: &Node,
    comm: &SimpleCommunicator,
) {
    let start = Instant::now();
    let inputs = Inputs::new(scenario, 2, comm);
    let kind = scenario.charges;
    let same_levels = builder.vectors(2).dense_node_budget(usize::MAX);
    let private = run_at::<T>(&same_levels, &inputs, kind, comm);
    let shared_builder = same_levels.node_tables(NodeTables::PerNode);
    let shared = run_at::<T>(&shared_builder, &inputs, kind, comm);
    // At least `min_levels` levels run the family: with two, a window holds levels at offsets.
    let ran = private.m2l.iter().filter(|m| family.contains(m)).count() >= min_levels;
    let bits = shared.bits == private.bits;
    let levels = shared.m2l == private.m2l && shared.degrees == private.degrees;
    let reported = shared.node_tables == NodeTables::PerNode
        && private.node_tables == NodeTables::PerRank
        && shared.bytes == private.bytes
        && private.bytes_on_rank == private.bytes;
    let own = if node.is_leader() {
        shared.bytes
    } else {
        shared.transforms
    };
    let on_rank = shared.bytes_on_rank == own;
    if !(ran && bits && levels && reported && on_rank) {
        eprintln!(
            "rank {}: {name}: family ran {ran}, bits {bits}, levels {levels} ({:?} / {:?}), \
             reported {reported}, bytes on rank {} for {own} (of {})",
            comm.rank(),
            shared.m2l,
            private.m2l,
            shared.bytes_on_rank,
            shared.bytes
        );
    }
    assert!(
        everywhere(ran && bits && levels && reported && on_rank, comm),
        "{name}: the tables per node differ from the tables per rank"
    );
    if let Some(output) = &shared.output {
        check_one_rank(name, &shared_builder, &inputs, kind, output, comm);
    }
    if comm.rank() == 0 {
        println!(
            "{name}: per node bit for bit per rank, {:?}, {:.1} MB of tables, {} ranks per node \
             ({:.1} s)",
            shared.m2l,
            shared.bytes as f64 / 1e6,
            shared.ranks_per_node,
            start.elapsed().as_secs_f64()
        );
    }
}

/// The node budget counted once per node (module documentation): a node budget of the finest level's
/// Dense tables keeps that level per node at every number of ranks per node.
fn check_budget(scenario: &Scenario, comm: &SimpleCommunicator) {
    let inputs = Inputs::new(scenario, 1, comm);
    let kind = scenario.charges;
    let dense = builder(scenario).m2l(HelmholtzM2l::Dense);
    let probe = run_at::<f64>(
        &dense.clone().dense_budget(0).dense_node_budget(usize::MAX),
        &inputs,
        kind,
        comm,
    );
    let finest = probe.degrees.len() - 1;
    let budget = DenseM2l::<f64>::level_bytes(probe.degrees[finest]);
    let tight = dense.dense_budget(budget).dense_node_budget(budget);
    let per_rank = run_at::<f64>(&tight, &inputs, kind, comm);
    let per_node = run_at::<f64>(
        &tight.clone().node_tables(NodeTables::PerNode),
        &inputs,
        kind,
        comm,
    );
    let undivided = run_at::<f64>(
        &tight.clone().dense_node_budget(usize::MAX),
        &inputs,
        kind,
        comm,
    );
    let several = per_rank.ranks_per_node > 1;
    let kept = per_node.m2l[finest] == HelmholtzM2l::Dense && per_node.m2l == undivided.m2l;
    let cut = per_rank.m2l[finest]
        == if several {
            HelmholtzM2l::Rotation
        } else {
            HelmholtzM2l::Dense
        };
    let bits = per_node.bits == undivided.bits;
    if !(kept && cut && bits) {
        eprintln!(
            "rank {}: the budget per node: per node {:?}, undivided {:?}, per rank {:?} at {} ranks \
             per node; bits {bits}",
            comm.rank(),
            per_node.m2l,
            undivided.m2l,
            per_rank.m2l,
            per_rank.ranks_per_node
        );
    }
    assert!(
        everywhere(kept && cut && bits, comm),
        "the dense budget per node: the finest level not kept per node, or not cut per rank"
    );
    if comm.rank() == 0 {
        println!(
            "the budget per node ({} B): per node {:?}, per rank {:?} at {} ranks per node",
            budget, per_node.m2l, per_rank.m2l, per_rank.ranks_per_node
        );
    }
}

/// Ranks that set `node_tables` differently fail the build on every rank with
/// `HelmholtzFmmError::NodeTables`, before any collective of the tables (one rank: nothing differs).
fn check_disagreement(scenario: &Scenario, comm: &SimpleCommunicator) {
    let inputs = Inputs::new(scenario, 1, comm);
    let tables = if comm.rank() == 0 {
        NodeTables::PerNode
    } else {
        NodeTables::PerRank
    };
    let result = builder(scenario).node_tables(tables).build::<f64, _>(
        &inputs.sources,
        &inputs.targets,
        comm,
    );
    let ok = match (&result, comm.size()) {
        (Ok(_), 1) => true,
        (Err(HelmholtzFmmError::NodeTables), size) => size > 1,
        _ => false,
    };
    if !ok {
        eprintln!(
            "rank {}: node_tables {tables:?} on {} ranks gave {:?}",
            comm.rank(),
            comm.size(),
            result.as_ref().err()
        );
    }
    drop(result);
    assert!(
        everywhere(ok, comm),
        "ranks that differ in node_tables did not all fail with NodeTables"
    );
}

#[test]
fn helmholtz_node() {
    let (universe, provided) = mpi::initialize_with_threading(Threading::Funneled)
        .expect("MPI initialises once per test executable");
    assert!(
        provided >= Threading::Funneled,
        "MPI provides {provided:?}, below Funneled"
    );
    let comm = universe.world();
    let node = Node::split(&comm);
    let start = Instant::now();
    let sphere = sphere_scenario();
    let cube = scenarios()
        .into_iter()
        .find(|s| s.name.starts_with("cube, kD = 1,"))
        .expect("the kD = 1 cube");
    let yukawa = yukawa_scenarios()
        .into_iter()
        .next()
        .expect("the Yukawa κD = 1 cube");
    use HelmholtzM2l::{Batched, Classes, Dense};
    for m2l in [Dense, Classes, Batched] {
        let name = format!("cube kD = 1, {m2l:?}");
        check_case::<f64>(
            &name,
            &cube,
            builder(&cube).m2l(m2l),
            &[m2l],
            2,
            &node,
            &comm,
        );
    }
    check_case::<f32>(
        "cube kD = 1, Dense, f32",
        &cube,
        builder(&cube).m2l(Dense),
        &[Dense],
        2,
        &node,
        &comm,
    );
    check_case::<f64>(
        "cube kD = 1, Dense, 2 threads",
        &cube,
        builder(&cube).m2l(Dense).threads(2),
        &[Dense],
        2,
        &node,
        &comm,
    );
    check_case::<f64>(
        "cube kD = 1, the library's Auto",
        &cube,
        default_builder(&cube),
        &[Batched],
        1,
        &node,
        &comm,
    );
    // The waves (and on AVX-512 a Batched level, by its crossover; on NEON none, so no window).
    check_case::<f64>(
        "sphere kD = 30, the library's Auto (the waves)",
        &sphere,
        default_builder(&sphere),
        &[HelmholtzM2l::PlaneWave],
        1,
        &node,
        &comm,
    );
    for m2l in [Dense, Batched] {
        let name = format!("Yukawa cube, {m2l:?}");
        check_case::<f64>(
            &name,
            &yukawa,
            builder(&yukawa).m2l(m2l),
            &[m2l],
            1,
            &node,
            &comm,
        );
    }
    check_budget(&cube, &comm);
    check_disagreement(&cube, &comm);
    if comm.rank() == 0 {
        println!(
            "helmholtz_node: {} ranks, {:.1} s",
            comm.size(),
            start.elapsed().as_secs_f64()
        );
    }
    drop(node);
}
