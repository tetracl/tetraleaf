//! The matrix M2L families' tables (Helmholtz CH8.0b), the diagonal form's (CH8.0c1) and the RCR
//! tables (CH8.0c3) one copy per node (`docs/design/node-tables.md`):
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
//! cube at 8 points per leaf (a Batched level, level 3) and on the sphere at kD = 30 (the waves; on NEON no
//! matrix level, so no window, on AVX-512 a Batched level where Auto's term gives one), and
//! Yukawa's one-plane tables (Dense and Batched on the κD = 1 cube, rank 0 empty).
//!
//! The diagonal form's tables (Helmholtz CH8.0c1), with the signature budget off too (so the same
//! levels): on the cube at kD = 40 + 2i, ε = 10⁻⁴ (rank 0 empty), Rotation with
//! `HelmholtzDiagonal::Rule` by the direct build (two levels with the form, so the windows hold
//! levels at offsets), by the library's interpolated build in f32 and at two threads, and the
//! library's defaults (one level by the time rule; the leaf size and the rule's costs named, which
//! read the machine class): the same classes per level, every output bit for bit, the diagonal
//! tables' bytes, on a non-leader under a tenth of them (the offsets' maps and the conversions'
//! layouts).
//!
//! The budget (`check_budget`): with a node budget that holds the finest level's tables once, the
//! per-node run keeps that level at every number of ranks per node (the levels of the undivided
//! budget), while the per-rank run, which divides the node budget by the ranks per node, sends it to
//! Rotation from two ranks per node on.
//!
//! The conversions' budget (`check_diagonal_wiring`, Helmholtz CH8.0c1): the builder passes the operator
//! the signature budget undivided for the conversions under `PerNode` alone, and the rank's share in
//! both.
//!
//! The source signatures per node (Helmholtz CH8.0c2a): each diagonal case also runs per node with
//! `signatures_per_rank`, every output bit for bit, and the shares formed over each node sum to its
//! unions (`check_signatures`); a signature budget that holds every level once per node keeps them per
//! node at every number of ranks per node, where per rank drops one from two ranks per node on
//! (`check_signature_budget`).
//!
//! The diagonal tables filled by the node's ranks in parallel (Helmholtz CH8.0c2b, the default under
//! `PerNode`): each diagonal case also runs with `diagonal_tables_by_leader` (CH8.0c1's fill), every
//! output bit for bit, every class built once over the node's ranks, by more than one rank where the
//! node has several (`check_fill`); and with a table store per rank, built twice, the second build
//! takes each rank's share from its store, bit for bit (`check_fill_store`).
//!
//! The RCR tables per node (Helmholtz CH8.0c3, every per-node run): the same bytes, on the leader the
//! node's copy and on the other ranks none, every part built once over the node's ranks and by more
//! than one rank where the node has several (`check_rcr`); a case of Rotation alone on the kD = 1
//! cube with its M2L blocks stored on two levels or more; and with a table store per rank, the second
//! build takes each rank's share of the RCR parts from its store (`check_fill_store`); an operator
//! built per node, then rebuilt by a setter, holds private tables on every rank, bit for bit
//! (`check_private_rebuild`).
//!
//! Ranks that set `node_tables` differently all fail the build with `HelmholtzFmmError::NodeTables`,
//! and under `PerNode` so do ranks that differ in `signatures_per_rank`, the signature budget or
//! `diagonal_tables_by_leader` (`check_disagreement`). The default, `NodeTables::Auto` (Helmholtz
//! CH8.0d), is the setting it resolves to bit for bit: `PerNode` where a node holds more than one
//! rank, else `PerRank` (`check_default`).
//!
//! The assigned `Global` locals (Helmholtz CH8.6b, `check_assigned`): on a cube and blob at kD =
//! 40 + 2i under the library's defaults per node (the form's signatures per node), `Assigned` bit for
//! bit `Shared`.
//!
//! At opt-level 0 (`cfg(tetraleaf_unoptimized)`, set by tetraleaf-exec's build script; Helmholtz CHA.16), the
//! local debug run, the cases whose runs take seconds unoptimised are left to the opt-level-1 runs (CI's
//! `run-tests-mpi`, Kathleen's MPI list), each named in the output: the diagonal form by the direct build (with
//! `check_fill_store`), the diagonal form in f32, the diagonal form at two threads, `check_assigned` and
//! `check_signature_budget`. The library's
//! defaults on the diagonal scenario (the form, its signatures per node and the parallel fill) and every other
//! check run at every opt level. The optimisation level decides at build time, so an opt-level-1 run (whose
//! debug assertions stay on) runs every case.
//!
//! Every comparison is agreed by an all-reduce, so a failure fails every rank. Run by hand:
//! `.github/scripts/run-mpi-tests.sh build helmholtz_node`, then `run helmholtz_node 2 4 6`; on
//! Kathleen at 2 nodes × 40 (`tools/kathleen/submit.sh --qos=test --nodes=2
//! --export=ALL,MPI_TESTS_ONLY=helmholtz_node -- mpi.sbatch 80`).

use std::time::Instant;

use mpi::Threading;
use mpi::collective::SystemOperation;
use mpi::datatype::Equivalence;
use mpi::topology::SimpleCommunicator;
use mpi::traits::{Communicator, CommunicatorCollectives};
use tetraleaf_exec::geometry::Domain;
use tetraleaf_exec::helmholtz::rules::DIAGONAL_COSTS_NEON;
use tetraleaf_exec::helmholtz::{
    ChargeKind, Charges, Degrees, Densities, GlobalAssignment, GlobalLocalsReport,
    HelmholtzDiagonal, HelmholtzFmmBuilder, HelmholtzFmmError, HelmholtzM2l, HelmholtzOperator,
    NodeTables, Output, TableStores, Wavenumber,
};
use tetraleaf_exec::operator::SimdScalar;
use tetraleaf_math::RealScalar;
use tetraleaf_node::Node;
use tetraleaf_octree::PhysicalBox;
use tetraleaf_ref::helmholtz::diagonal::azimuth_count;
use tetraleaf_tables::helmholtz::DEFAULT_BLOCK_BUDGET;
use tetraleaf_tables::helmholtz::classes::CubeTransforms;
use tetraleaf_tables::helmholtz::dense::DenseM2l;
use tetraleaf_tables::helmholtz::diagonal::{
    BLOCK_BOXES, Conversions, Signatures, TransferBuild, scratch_shape_without_tables,
};

#[allow(
    dead_code,
    reason = "shared by the Helmholtz FMM executables, each using a part"
)]
mod helmholtz_common;
use helmholtz_common::*;

/// Whether this build is unoptimised (opt-level 0, `cfg(tetraleaf_unoptimized)`; Helmholtz CHA.16): the same on
/// every rank, so every rank leaves the same cases out.
const UNOPTIMIZED: bool = cfg!(tetraleaf_unoptimized);

/// Whether `name` runs in this build: at opt-level 0 it is left to the opt-level-1 runs, named in the output and
/// in `skipped` (module documentation).
fn runs_here(name: &str, skipped: &mut Vec<String>, comm: &SimpleCommunicator) -> bool {
    if UNOPTIMIZED {
        if comm.rank() == 0 {
            println!("{name}: left to the opt-level-1 runs (this build is opt-level 0)");
        }
        skipped.push(name.to_string());
    }
    !UNOPTIMIZED
}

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
    /// The diagonal form's classes per level, its tables' bytes and those this rank allocated
    /// (Helmholtz CH8.0c1).
    diagonal: Vec<Option<Vec<usize>>>,
    diagonal_bytes: usize,
    diagonal_on_rank: usize,
    /// The ranks per node and the setting, as the FMM reports them.
    ranks_per_node: usize,
    node_tables: NodeTables,
    /// The diagonal form's source signatures (Helmholtz CH8.0c2a): those this rank formed in the
    /// evaluation, whether they are the node's, the node's unions summed over the levels, and the
    /// node's buffer's bytes and those this rank allocated.
    signatures: u64,
    node_signatures: bool,
    unions: u64,
    node_bytes: usize,
    node_bytes_on_rank: usize,
    /// The diagonal form's table parts this rank built and took from its store, over the levels
    /// (Helmholtz CH8.0c2b: per node each rank's share, or the leader's all).
    diagonal_built: u64,
    diagonal_reused: u64,
    /// The RCR tables (Helmholtz CH8.0c3): their bytes, those this rank allocated, the parts this
    /// rank built and took from its store (per node each rank's share), and the levels that store
    /// their M2L y-blocks.
    rcr_bytes: usize,
    rcr_on_rank: usize,
    rcr_built: u64,
    rcr_reused: u64,
    rcr_block_levels: usize,
    /// Wave constructions and reported `TableBuild` bytes per level (zeros on non-leaders under `PerNode`).
    waves: Vec<(usize, usize)>,
    wave_on_rank: usize,
    wave_store: Option<usize>,
    wave_reused: usize,
    /// The shared ancestors' locals as built (Helmholtz CH8.6b).
    global: GlobalLocalsReport,
}

/// The diagonal form's scenario (Helmholtz CH8.0c1; `helmholtz_m2l`'s first diagonal scenario): the cube
/// at kD = 40 + 2i, ε = 10⁻⁴, whose high-frequency levels take the form, rank 0 empty.
fn diagonal_scenario() -> Scenario {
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
    }
}

/// The shared `builder` (Rotation on `default_builder`) with the tables per rank named: each case here
/// builds it per rank and per node (`default_builder` names no node tables since group H).
fn builder(scenario: &Scenario) -> HelmholtzFmmBuilder {
    helmholtz_common::builder(scenario).tune(|t| t.node_tables(NodeTables::PerRank))
}

/// The library's defaults for `scenario` (its wavenumber, tolerance, charges, gradients and domain),
/// with what reads the machine class named, so that the levels are the same on every machine: 32
/// points per leaf (AVX-512's default leaves left this cube two levels at 80 ranks on Kathleen, job
/// 690030, and no level with the form) and the form's time rule by NEON's costs.
fn library_builder(scenario: &Scenario) -> HelmholtzFmmBuilder {
    let k = Wavenumber::new(scenario.k.0, scenario.k.1).unwrap();
    HelmholtzFmmBuilder::new(k, scenario.degrees.clone())
        .charges(scenario.charges)
        .gradients(scenario.gradients)
        .domain(PhysicalBox::new([0.0, 0.0, 0.0, 1.0, 1.0, 1.0]))
        .max_points_per_leaf(32)
        .tune(|t| t.diagonal_costs(Some(DIAGONAL_COSTS_NEON)))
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
    let op = fmm.report().operator();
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
        diagonal: (0..fmm.nlevels()).map(|l| op.diagonal_classes(l)).collect(),
        diagonal_bytes: op.diagonal_table_bytes(),
        diagonal_on_rank: op.diagonal_bytes_on_rank(),
        ranks_per_node: fmm.report().ranks_per_node(),
        node_tables: fmm.report().node_tables(),
        signatures: op.diagonal_counts().signatures.iter().sum::<usize>() as u64,
        node_signatures: op.node_signatures(),
        unions: (0..fmm.nlevels())
            .filter_map(|l| op.diagonal_node_union(l))
            .sum::<usize>() as u64,
        node_bytes: op.diagonal_node_signature_bytes(),
        node_bytes_on_rank: op.diagonal_node_signature_bytes_on_rank(),
        diagonal_built: op
            .diagonal_table_build()
            .levels
            .iter()
            .map(|l| l.built as u64)
            .sum(),
        diagonal_reused: op
            .diagonal_table_build()
            .levels
            .iter()
            .map(|l| l.reused as u64)
            .sum(),
        wave_on_rank: op.plane_wave_table_bytes_on_rank(),
        wave_store: op.plane_wave_table_build().store_bytes,
        wave_reused: op.plane_wave_table_build().reused(),
        waves: op
            .plane_wave_table_build()
            .levels
            .iter()
            .map(|l| (l.built, l.bytes))
            .collect(),
        rcr_bytes: op.tables().bytes(),
        rcr_on_rank: op.tables().bytes_on_rank(),
        rcr_built: op.table_build().built() as u64,
        rcr_reused: op.table_build().reused() as u64,
        rcr_block_levels: (0..fmm.nlevels())
            .filter(|&l| op.tables().m2l_blocks_stored(l))
            .count(),
        global: fmm.report().global_locals(),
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

/// The assigned `Global` locals (Helmholtz CH8.6b) under the diagonal form's source signatures per
/// node: `builder` (per node, 8 points per leaf, so that the blocks leave shared ancestors of level ≥
/// 2) with `GlobalAssignment::Assigned` gives `Shared`'s output bit for bit, at the same M2L, classes
/// and degrees per level, with some level on the form and its signatures per node; from 4 ranks some
/// box is left to another rank (printed at every rank count). On every rank or none.
fn check_assigned(scenario: &Scenario, builder: HelmholtzFmmBuilder, comm: &SimpleCommunicator) {
    let inputs = Inputs::new(scenario, 1, comm);
    let kind = scenario.charges;
    let builder = builder.max_points_per_leaf(8);
    let shared = run_at::<f64>(
        &builder
            .clone()
            .tune(|t| t.global_assignment(GlobalAssignment::Shared)),
        &inputs,
        kind,
        comm,
    );
    let assigned = run_at::<f64>(
        &builder.tune(|t| t.global_assignment(GlobalAssignment::Assigned)),
        &inputs,
        kind,
        comm,
    );
    let mut left = 0u64;
    comm.all_reduce_into(
        &(assigned.global.left as u64),
        &mut left,
        SystemOperation::sum(),
    );
    let ok = shared.bits == assigned.bits
        && shared.m2l == assigned.m2l
        && shared.diagonal == assigned.diagonal
        && shared.degrees == assigned.degrees
        && shared.diagonal.iter().any(Option::is_some)
        && assigned.node_signatures
        && shared.global == GlobalLocalsReport::default()
        && (comm.size() < 4 || left > 0);
    if !ok {
        eprintln!(
            "rank {}: the assigned locals per node: bits {}, M2L {:?} / {:?}, classes {:?} / {:?}, \
             signatures per node {} at {} ranks per node, {:?}, {left} left over the ranks",
            comm.rank(),
            shared.bits == assigned.bits,
            shared.m2l,
            assigned.m2l,
            shared.diagonal,
            assigned.diagonal,
            assigned.node_signatures,
            assigned.ranks_per_node,
            assigned.global
        );
    }
    assert!(
        everywhere(ok, comm),
        "the assigned locals under the signatures per node"
    );
    if comm.rank() == 0 {
        println!(
            "the assigned locals per node on {} ranks: bit for bit, {left} boxes left to another rank",
            comm.size()
        );
    }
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
    let same_levels = builder
        .vectors(2)
        .tune(|t| t.dense_node_budget(usize::MAX).diagonal_budget(usize::MAX));
    let private = run_at::<T>(
        &same_levels
            .clone()
            .tune(|t| t.node_tables(NodeTables::PerRank)),
        &inputs,
        kind,
        comm,
    );
    let shared_builder = same_levels.tune(|t| t.node_tables(NodeTables::PerNode));
    let shared = run_at::<T>(&shared_builder, &inputs, kind, comm);
    // At least `min_levels` levels run the family (or, with no family named, take the diagonal
    // form): with two, a window holds levels at offsets.
    let ran = if family.is_empty() {
        private.diagonal.iter().flatten().count() >= min_levels
    } else {
        private.m2l.iter().filter(|m| family.contains(m)).count() >= min_levels
            && (!family.contains(&HelmholtzM2l::Rotation) || private.rcr_block_levels >= min_levels)
    };
    let bits = shared.bits == private.bits;
    let levels = shared.m2l == private.m2l
        && shared.degrees == private.degrees
        && shared.diagonal == private.diagonal;
    // The diagonal tables: the same bytes; per node the node's copy on its leader, on the other ranks
    // less than a tenth of it (the offsets' maps and the conversions' layouts); per rank all of them.
    let diagonal = shared.diagonal_bytes == private.diagonal_bytes
        && private.diagonal_on_rank == private.diagonal_bytes
        && if node.is_leader() {
            shared.diagonal_on_rank == shared.diagonal_bytes
        } else {
            10 * shared.diagonal_on_rank <= shared.diagonal_bytes
        };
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
    // The RCR tables once per node (Helmholtz CH8.0c3).
    let (rcr, (rcr_parts, rcr_most)) = check_rcr(&shared, &private, node);
    // The source signatures once per node (Helmholtz CH8.0c2a): the diagonal cases only.
    let signatures = family.is_empty().then(|| {
        let per_rank = run_at::<T>(
            &shared_builder.clone().tune(|t| t.signatures_per_rank(true)),
            &inputs,
            kind,
            comm,
        );
        check_signatures(&shared, &private, &per_rank, node)
    });
    // The diagonal tables filled by the node's ranks against the leader's fill (Helmholtz CH8.0c2b):
    // the diagonal cases only.
    let fill = family.is_empty().then(|| {
        let leader = run_at::<T>(
            &shared_builder
                .clone()
                .tune(|t| t.diagonal_tables_by_leader(true)),
            &inputs,
            kind,
            comm,
        );
        check_fill(&shared, &leader, &private, node)
    });
    // Every rank reads the same levels. Only the leader constructs the node's copy.
    let waves = shared.wave_on_rank == private.wave_on_rank * usize::from(node.is_leader())
        && (private.wave_on_rank > 0) == private.waves.iter().any(|&(_, bytes)| bytes > 0)
        && private.waves.len() == shared.waves.len()
        && private
            .waves
            .iter()
            .zip(&shared.waves)
            .all(|(&(built, bytes), &actual)| {
                let leader = usize::from(node.is_leader());
                built == usize::from(bytes > 0) && actual == (built * leader, bytes * leader)
            })
        && (!family.contains(&HelmholtzM2l::PlaneWave)
            || private.waves.iter().filter(|&&(n, _)| n == 1).count() >= min_levels);
    assert!(
        everywhere(waves, comm),
        "{name}: private {:?}, shared {:?}",
        private.waves,
        shared.waves
    );
    let ok = ran
        && bits
        && levels
        && reported
        && on_rank
        && diagonal
        && rcr
        && signatures.as_ref().is_none_or(|(ok, _)| *ok)
        && fill.as_ref().is_none_or(|(ok, _)| *ok);
    if !ok {
        eprintln!(
            "rank {}: {name}: family ran {ran}, bits {bits}, levels {levels} ({:?} / {:?}; \
             diagonal {:?} / {:?}), reported {reported}, bytes on rank {} for {own} (of {}), \
             diagonal bytes {diagonal} ({} on rank of {}; per rank {} of {})",
            comm.rank(),
            shared.m2l,
            private.m2l,
            shared.diagonal,
            private.diagonal,
            shared.bytes_on_rank,
            shared.bytes,
            shared.diagonal_on_rank,
            shared.diagonal_bytes,
            private.diagonal_on_rank,
            private.diagonal_bytes
        );
    }
    assert!(
        everywhere(ok, comm),
        "{name}: the tables per node differ from the tables per rank"
    );
    if let Some(output) = &shared.output {
        check_one_rank(name, &shared_builder, &inputs, kind, output, comm);
    }
    if comm.rank() == 0 {
        println!(
            "{name}: the RCR tables per node bit for bit per rank: {:.1} MB, rank 0's node built \
             {rcr_parts} parts, at most {rcr_most} on one rank; M2L blocks stored on {} levels",
            shared.rcr_bytes as f64 / 1e6,
            shared.rcr_block_levels
        );
    }
    if let Some((_, (built, most))) = fill
        && comm.rank() == 0
    {
        println!(
            "{name}: the diagonal tables filled by the node's ranks bit for bit the leader's: rank 0's \
             node built {built} parts, at most {most} on one rank"
        );
    }
    if let Some((_, (formed, every))) = signatures
        && comm.rank() == 0
    {
        println!(
            "{name}: signatures per node bit for bit per rank: rank 0's node formed {formed} \
             signatures, its ranks {every} per rank"
        );
    }
    if comm.rank() == 0 {
        let diagonal: Vec<(usize, usize)> = shared
            .diagonal
            .iter()
            .enumerate()
            .filter_map(|(l, c)| c.as_ref().map(|c| (l, c.len())))
            .collect();
        println!(
            "{name}: per node bit for bit per rank, {:?}, {:.1} MB of tables; diagonal (level, \
             classes) {diagonal:?}, {:.1} MB; {} ranks per node ({:.1} s)",
            shared.m2l,
            shared.bytes as f64 / 1e6,
            shared.diagonal_bytes as f64 / 1e6,
            shared.ranks_per_node,
            start.elapsed().as_secs_f64()
        );
    }
}

/// The RCR tables once per node (Helmholtz CH8.0c3) on any case: the same bytes per node and per
/// rank, on the leader the node's copy and on the other ranks none, per rank all of them; over the
/// node's ranks the parts built or taken from a store are the per-rank build's parts (each once),
/// and with two or more ranks per node and two or more parts no rank built them all. A case may
/// build no RCR part (the translations above the first far level are left out, Helmholtz CH8.3:
/// Yukawa's cube of three levels under Dense), then both builds hold no byte. Whether all hold
/// (agreed by the caller), and the node's (parts, the most on one rank) for the record.
fn check_rcr(shared: &Run, private: &Run, node: &Node) -> (bool, (u64, u64)) {
    let reduce = |value: u64, op: SystemOperation| {
        let mut total = 0u64;
        node.communicator().all_reduce_into(&value, &mut total, op);
        total
    };
    let mine = shared.rcr_built + shared.rcr_reused;
    let parts = reduce(mine, SystemOperation::sum());
    let most = reduce(mine, SystemOperation::max());
    let per_rank = private.rcr_built + private.rcr_reused;
    let ok = shared.rcr_bytes == private.rcr_bytes
        && (private.rcr_bytes > 0) == (per_rank > 0)
        && private.rcr_on_rank == private.rcr_bytes
        && shared.rcr_on_rank
            == if node.is_leader() {
                shared.rcr_bytes
            } else {
                0
            }
        && shared.rcr_block_levels == private.rcr_block_levels
        && parts == per_rank
        && (node.size() == 1 || per_rank < 2 || most < parts);
    if !ok {
        eprintln!(
            "node rank {}: the RCR tables per node: bytes {} / {} (on rank {} / {}), parts {mine} \
             (node {parts}, at most {most}) against {per_rank} per rank, block levels {} / {}",
            node.rank(),
            shared.rcr_bytes,
            private.rcr_bytes,
            shared.rcr_on_rank,
            private.rcr_on_rank,
            shared.rcr_block_levels,
            private.rcr_block_levels
        );
    }
    (ok, (parts, most))
}

/// The source signatures once per node (Helmholtz CH8.0c2a) on a diagonal case: the per-node run
/// (`shared`) formed them per node; `signatures_per_rank` under `PerNode` (`per_rank`) is bit for bit
/// the per-rank tables' run (`private`) and formed them per rank; every rank's share is at most what it
/// formed per rank, and over the node's ranks the shares are the node's union of each level's sources,
/// each vector once, at most the ranks' per-rank sum; the node's buffer is the ranks' segments. Whether
/// all hold (agreed by the caller), and the node's (formed, formed per rank) for the record.
fn check_signatures(
    shared: &Run,
    private: &Run,
    per_rank: &Run,
    node: &Node,
) -> (bool, (u64, u64)) {
    let sum = |value: u64| {
        let mut total = 0u64;
        node.communicator()
            .all_reduce_into(&value, &mut total, SystemOperation::sum());
        total
    };
    let formed = sum(shared.signatures);
    let every = sum(private.signatures);
    let segments = sum(shared.node_bytes_on_rank as u64);
    let ok = shared.node_signatures
        && !per_rank.node_signatures
        && !private.node_signatures
        && per_rank.bits == private.bits
        && per_rank.m2l == private.m2l
        && per_rank.diagonal == private.diagonal
        && per_rank.signatures == private.signatures
        && shared.signatures <= private.signatures
        && formed == 2 * shared.unions
        && formed <= every
        && segments == shared.node_bytes as u64
        && shared.node_bytes > 0;
    if !ok {
        eprintln!(
            "node rank {}: the signatures per node: formed {} (node {formed}, unions {} × 2), per rank {} \
             (node {every}), signatures_per_rank {} bits {}, buffer {} B, segments {segments} B",
            node.rank(),
            shared.signatures,
            shared.unions,
            private.signatures,
            per_rank.signatures,
            per_rank.bits == private.bits,
            shared.node_bytes
        );
    }
    (ok, (formed, every))
}

/// The diagonal tables filled by the node's ranks (Helmholtz CH8.0c2b) on a diagonal case: the
/// per-node run (`shared`, the parallel fill) and the leader's fill (`leader`) are bit for bit the
/// per-rank tables' run (`private`) at the same classes and bytes; over the node's ranks the parallel
/// fill built every class of every level once and each distinct conversion once (between one and one
/// per level), and with two or more ranks per node no rank built them all; the leader's fill built
/// them on the leader alone, every class once and the conversions once per level. Whether all hold
/// (agreed by the caller), and the node's (parts built, the most on one rank) for the record.
fn check_fill(shared: &Run, leader: &Run, private: &Run, node: &Node) -> (bool, (u64, u64)) {
    let reduce = |value: u64, op: SystemOperation| {
        let mut total = 0u64;
        node.communicator().all_reduce_into(&value, &mut total, op);
        total
    };
    let classes = private
        .diagonal
        .iter()
        .flatten()
        .map(Vec::len)
        .sum::<usize>() as u64;
    let levels = private.diagonal.iter().flatten().count() as u64;
    let built = reduce(shared.diagonal_built, SystemOperation::sum());
    let most = reduce(shared.diagonal_built, SystemOperation::max());
    let by_leader = reduce(leader.diagonal_built, SystemOperation::sum());
    let ok = leader.bits == private.bits
        && shared.bits == private.bits
        && leader.diagonal == private.diagonal
        && leader.diagonal_bytes == shared.diagonal_bytes
        && leader.diagonal_on_rank == shared.diagonal_on_rank
        && shared.diagonal_reused == 0
        && built > classes
        && built <= classes + levels
        && (node.size() == 1 || most < built)
        && by_leader == classes + levels
        && leader.diagonal_built == if node.is_leader() { by_leader } else { 0 };
    if !ok {
        eprintln!(
            "node rank {}: the parallel fill: leader's bits {}, bits {}, built {} (node {built}, at most \
             {most}; {classes} classes on {levels} levels), the leader's fill built {} (node \
             {by_leader}), bytes {} / {} on rank {} / {}",
            node.rank(),
            leader.bits == private.bits,
            shared.bits == private.bits,
            shared.diagonal_built,
            leader.diagonal_built,
            shared.diagonal_bytes,
            leader.diagonal_bytes,
            shared.diagonal_on_rank,
            leader.diagonal_on_rank
        );
    }
    (ok, (built, most))
}

/// The parallel fill with a table store per rank (Helmholtz CH8.0c2b): the same FMM built twice with
/// one store per rank, the second build takes every part its rank built in the first from its store
/// and builds none, and both are bit for bit the storeless per-node run.
fn check_fill_store(scenario: &Scenario, builder: HelmholtzFmmBuilder, comm: &SimpleCommunicator) {
    let inputs = Inputs::new(scenario, 1, comm);
    let kind = scenario.charges;
    let builder = builder.tune(|t| {
        t.diagonal_budget(usize::MAX)
            .node_tables(NodeTables::PerNode)
    });
    let storeless = run_at::<f64>(&builder, &inputs, kind, comm);
    let stored = builder.table_store(TableStores::new(1 << 30));
    let first = run_at::<f64>(&stored, &inputs, kind, comm);
    let second = run_at::<f64>(&stored, &inputs, kind, comm);
    let ok = first.bits == storeless.bits
        && second.bits == storeless.bits
        && first.diagonal == storeless.diagonal
        && first.diagonal.iter().flatten().count() > 0
        && first.diagonal_built == storeless.diagonal_built
        && second.diagonal_built == 0
        && second.diagonal_reused == first.diagonal_built
        // The RCR tables' share (Helmholtz CH8.0c3): every part of the second build from the store.
        && first.rcr_built + first.rcr_reused == storeless.rcr_built + storeless.rcr_reused
        && second.rcr_built == 0
        && second.rcr_reused == first.rcr_built + first.rcr_reused;
    if !ok {
        eprintln!(
            "rank {}: the parallel fill with a store: bits {} / {}, built {} then {} (reused {}), \
             storeless {}; RCR built {} + {} then {} + {}, storeless {} + {}",
            comm.rank(),
            first.bits == storeless.bits,
            second.bits == storeless.bits,
            first.diagonal_built,
            second.diagonal_built,
            second.diagonal_reused,
            storeless.diagonal_built,
            first.rcr_built,
            first.rcr_reused,
            second.rcr_built,
            second.rcr_reused,
            storeless.rcr_built,
            storeless.rcr_reused
        );
    }
    // Some rank computed RCR parts in the first build (with fewer parts than ranks, as at 2 × 40,
    // a rank's share may be empty).
    let mut computed = 0u64;
    comm.all_reduce_into(&first.rcr_built, &mut computed, SystemOperation::sum());
    let ok = ok && computed > 0;
    assert!(
        everywhere(ok, comm),
        "the diagonal tables' parallel fill with a store differs from the storeless one"
    );
    if comm.rank() == 0 {
        println!(
            "the parallel fill with a store: rank 0 built {} parts, then took them from its store",
            first.diagonal_built
        );
    }
}

/// A private rebuild after the per-node build (Helmholtz CH8.0c3; `HelmholtzOperator`'s
/// `build_tables_on_node`): an operator whose RCR tables a window holds, then a setter that builds the
/// tables again (the test hook `with_m2l_tables_everywhere`), holds private tables on every rank (none
/// held, every byte its own), and every M2L of a level is the private operator's bit for bit, before and
/// after; before it, the leader alone allocated the node's copy. Agreed over the ranks.
fn check_private_rebuild(node: &Node, comm: &SimpleCommunicator) {
    let k = Wavenumber::new(4.0, 0.5).unwrap();
    let domain = Domain::new(&PhysicalBox::new([0.0, 0.0, 0.0, 1.0, 1.0, 1.0])).unwrap();
    let degrees = [0, 0, 8, 6, 5];
    let densities = Densities::new(k.kind(), ChargeKind::Complex, 1);
    let unbuilt = || {
        HelmholtzOperator::<f64>::unbuilt(
            k,
            densities,
            &domain,
            &degrees,
            false,
            64,
            DEFAULT_BLOCK_BUDGET,
        )
        .expect("the operator")
    };
    // Every M2L of level 2 and 3 on one multipole, as bits.
    let m2l = |op: &HelmholtzOperator<f64>| -> Vec<u64> {
        let tables = op.tables();
        let mut scratch = tables.scratch();
        let mut out = Vec::new();
        for l in [2, 3] {
            let len = 2 * (degrees[l] + 1) * (degrees[l] + 1);
            let multipole: Vec<f64> = (0..len).map(|i| 1.0 / (1.0 + i as f64)).collect();
            for d in (0..316).step_by(7) {
                let mut local = vec![0.0; len];
                tables.m2l(l, d, &multipole, 2, &mut local, 1, &mut scratch);
                out.extend(local.iter().map(|x| x.to_bits()));
            }
        }
        out
    };
    let private = unbuilt().build_tables();
    let shared = unbuilt().build_tables_on_node(node);
    let before = shared.tables().is_held()
        && shared.tables().bytes() == private.tables().bytes()
        && shared.tables().bytes_on_rank()
            == if node.is_leader() {
                shared.tables().bytes()
            } else {
                0
            }
        && m2l(&shared) == m2l(&private);
    // The setter: every rank of the node builds its tables again, privately, and the window drops.
    let rebuilt = shared.with_m2l_tables_everywhere(true);
    let reference = private.with_m2l_tables_everywhere(true);
    let after = !rebuilt.tables().is_held()
        && rebuilt.tables().bytes_on_rank() == rebuilt.tables().bytes()
        && rebuilt.tables().bytes() == reference.tables().bytes()
        && m2l(&rebuilt) == m2l(&reference);
    if !(before && after) {
        eprintln!(
            "rank {}: the private rebuild: per node {before}, rebuilt privately {after}",
            comm.rank()
        );
    }
    assert!(
        everywhere(before && after, comm),
        "a private rebuild after the RCR tables per node differs"
    );
    if comm.rank() == 0 {
        println!(
            "the private rebuild after the per-node build: private tables on every rank, bit for bit"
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
        &dense
            .clone()
            .dense_budget(0)
            .tune(|t| t.dense_node_budget(usize::MAX)),
        &inputs,
        kind,
        comm,
    );
    let finest = probe.degrees.len() - 1;
    let budget = DenseM2l::<f64>::level_bytes(probe.degrees[finest]);
    let tight = dense
        .dense_budget(budget)
        .tune(|t| t.dense_node_budget(budget));
    let per_rank = run_at::<f64>(&tight, &inputs, kind, comm);
    let per_node = run_at::<f64>(
        &tight.clone().tune(|t| t.node_tables(NodeTables::PerNode)),
        &inputs,
        kind,
        comm,
    );
    let undivided = run_at::<f64>(
        &tight.clone().tune(|t| t.dense_node_budget(usize::MAX)),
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

/// The signature budget per node (Helmholtz CH8.0c2a): a budget B, from a probe's node unions U_l, that
/// holds every diagonal level once per node (the conversions and the union's signatures, and at the rank's
/// share B / r the threads' scratch and the floor of accumulators; B the largest over the levels of both
/// needs) keeps every level of the probe per node at every number of ranks per node, bit for bit the probe;
/// with `signatures_per_rank` some level falls back from two ranks per node on (at the level that sets B
/// a rank's scratch needs the conversions and its own sources S_l ≥ U_l / r, more than B / r).
fn check_signature_budget(scenario: &Scenario, comm: &SimpleCommunicator) {
    let inputs = Inputs::new(scenario, 1, comm);
    let kind = scenario.charges;
    let ruled = builder(scenario)
        .diagonal(HelmholtzDiagonal::Rule)
        .tune(|t| t.node_tables(NodeTables::PerNode));
    // The probe: a budget too large to bind, under which the node's unions are counted.
    let fmm = ruled
        .clone()
        .tune(|t| t.diagonal_budget(1 << 50))
        .build::<f64, _>(&inputs.sources, &inputs.targets, comm)
        .unwrap_or_else(|error| panic!("rank {}: the build: {error}", comm.rank()));
    let op = fmm.report().operator();
    let unions = op
        .diagonal_node_sources()
        .expect("the node's unions are counted under a budget")
        .to_vec();
    let levels: Vec<(usize, usize)> = (0..fmm.nlevels())
        .filter(|&l| op.diagonal_classes(l).is_some())
        .map(|l| (l, fmm.degrees()[l]))
        .collect();
    let ranks = fmm.report().ranks_per_node();
    drop(fmm);
    let budget = levels
        .iter()
        .map(|&(l, p)| {
            let samples = (2 * p + 1) * azimuth_count(p);
            let node =
                Conversions::<f64>::bytes_for(p) + Signatures::<f64>::bytes_for(samples, unions[l]);
            let shape = scratch_shape_without_tables::<f64>(p, 0, BLOCK_BOXES, 1, usize::MAX)
                .expect("no bound");
            let rank = shape.threads + Signatures::<f64>::bytes_for(samples, BLOCK_BOXES);
            node.max(ranks * rank)
        })
        .max()
        .unwrap_or(0);
    let probe = run_at::<f64>(
        &ruled.clone().tune(|t| t.diagonal_budget(1 << 50)),
        &inputs,
        kind,
        comm,
    );
    let per_node = run_at::<f64>(
        &ruled.clone().tune(|t| t.diagonal_budget(budget)),
        &inputs,
        kind,
        comm,
    );
    let per_rank = run_at::<f64>(
        &ruled
            .clone()
            .tune(|t| t.diagonal_budget(budget).signatures_per_rank(true)),
        &inputs,
        kind,
        comm,
    );
    let count = |run: &Run| run.diagonal.iter().flatten().count();
    let kept = !levels.is_empty()
        && per_node.diagonal == probe.diagonal
        && per_node.bits == probe.bits
        && per_node.node_signatures;
    let cut = ranks == 1 || count(&per_rank) < count(&per_node);
    if !(kept && cut) {
        eprintln!(
            "rank {}: the signature budget per node ({budget} B, unions {unions:?}): per node {:?}, \
             probe {:?}, per rank {:?} at {ranks} ranks per node; bits {}",
            comm.rank(),
            per_node.diagonal,
            probe.diagonal,
            per_rank.diagonal,
            per_node.bits == probe.bits
        );
    }
    assert!(
        everywhere(kept && cut, comm),
        "the signature budget per node: a level not kept per node, or none cut per rank"
    );
    if comm.rank() == 0 {
        println!(
            "the signature budget per node ({budget} B): per node {} levels, per rank {} at {ranks} \
             ranks per node",
            count(&per_node),
            count(&per_rank)
        );
    }
}

/// The builder's wiring of the conversions' budget (Helmholtz CH8.0c1): under `PerNode` the operator
/// counts a diagonal level's conversions once per node against the signature budget undivided
/// (`diagonal_tables_budget`), under `PerRank` and with no budget not at all; the rank's share is the
/// budget over the ranks per node in both. (`tests/helmholtz/diagonal.rs`' `the_conversions_once_per_node`
/// checks the rule itself.)
fn check_diagonal_wiring(scenario: &Scenario, comm: &SimpleCommunicator) {
    let inputs = Inputs::new(scenario, 1, comm);
    let budget = 3 << 30;
    let base = builder(scenario)
        .diagonal(HelmholtzDiagonal::Rule)
        .tune(|t| t.diagonal_budget(budget));
    let wiring = |b: HelmholtzFmmBuilder| {
        let fmm = b
            .build::<f64, _>(&inputs.sources, &inputs.targets, comm)
            .unwrap_or_else(|error| panic!("rank {}: the build: {error}", comm.rank()));
        let op = fmm.report().operator();
        let got = (
            op.diagonal_budget(),
            op.diagonal_tables_budget(),
            fmm.report().ranks_per_node(),
            op.diagonal_node_sources().map(<[usize]>::to_vec),
        );
        drop(fmm);
        got
    };
    // Per rank named (`default_builder` names no node tables since group H).
    let (rank_share, rank_tables, per, rank_union) =
        wiring(base.clone().tune(|t| t.node_tables(NodeTables::PerRank)));
    let (node_share, node_tables, _, node_union) =
        wiring(base.clone().tune(|t| t.node_tables(NodeTables::PerNode)));
    let (_, _, _, per_rank_union) = wiring(
        base.clone()
            .tune(|t| t.node_tables(NodeTables::PerNode).signatures_per_rank(true)),
    );
    let (_, open_tables, _, open_union) = wiring(base.tune(|t| {
        t.diagonal_budget(usize::MAX)
            .node_tables(NodeTables::PerNode)
    }));
    // The node's union of each level's sources (Helmholtz CH8.0c2a): counted under `PerNode` with a
    // budget and the signatures per node alone; a level of the cube's has V sources from level 2 on.
    let union_ok = rank_union.is_none()
        && per_rank_union.is_none()
        && open_union.is_none()
        && node_union
            .as_ref()
            .is_some_and(|u| u.len() > 2 && u[..2].iter().all(|&n| n == 0) && u[2] > 0);
    let ok = rank_share == Some(budget / per)
        && node_share == rank_share
        && rank_tables.is_none()
        && node_tables == Some(budget)
        && open_tables.is_none()
        && union_ok;
    if !ok {
        eprintln!(
            "rank {}: the conversions' budget: per rank ({rank_share:?}, {rank_tables:?}), per node \
             ({node_share:?}, {node_tables:?}), per node without a budget {open_tables:?}, {per} ranks \
             per node; the node's sources {node_union:?} (per rank {rank_union:?}, signatures per rank \
             {per_rank_union:?}, no budget {open_union:?})",
            comm.rank()
        );
    }
    assert!(
        everywhere(ok, comm),
        "the builder's wiring of the conversions' budget per node"
    );
}

/// The default, `NodeTables::Auto` (Helmholtz CH8.0d): the builder's default resolves to `PerNode`
/// where a node holds more than one rank (the FMM's agreed ranks per node above 1) and to `PerRank`
/// otherwise, reports the resolved setting, and gives that setting's output, levels and bytes on
/// this rank bit for bit.
fn check_default(scenario: &Scenario, node: &Node, comm: &SimpleCommunicator) {
    let inputs = Inputs::new(scenario, 1, comm);
    let kind = scenario.charges;
    // The library's builder, `node_tables` not named.
    let base = library_builder(scenario).m2l(HelmholtzM2l::Dense);
    let default = run_at::<f64>(&base, &inputs, kind, comm);
    let expected = if default.ranks_per_node > 1 {
        NodeTables::PerNode
    } else {
        NodeTables::PerRank
    };
    let named = run_at::<f64>(
        &base.clone().tune(|t| t.node_tables(expected)),
        &inputs,
        kind,
        comm,
    );
    // The agreed ranks per node against this test's own split: at least this node's ranks, at most
    // every rank (so on one machine with several ranks the default is checked per node).
    let ok = default.ranks_per_node >= node.size()
        && default.ranks_per_node <= comm.size() as usize
        && default.node_tables == expected
        && named.node_tables == expected
        && default.bits == named.bits
        && default.m2l == named.m2l
        && default.m2l.contains(&HelmholtzM2l::Dense)
        && default.degrees == named.degrees
        && default.bytes_on_rank == named.bytes_on_rank
        && default.rcr_on_rank == named.rcr_on_rank;
    if !ok {
        eprintln!(
            "rank {}: the default on {} ranks per node reported {:?} (expected {expected:?}), \
             bits {}, M2L {:?} / {:?}, bytes on rank {} / {}, RCR on rank {} / {}; this node {} ranks",
            comm.rank(),
            default.ranks_per_node,
            default.node_tables,
            default.bits == named.bits,
            default.m2l,
            named.m2l,
            default.bytes_on_rank,
            named.bytes_on_rank,
            default.rcr_on_rank,
            named.rcr_on_rank,
            node.size()
        );
    }
    assert!(
        everywhere(ok, comm),
        "the default NodeTables::Auto is not the setting it resolves to"
    );
    if comm.rank() == 0 {
        println!(
            "the default: {expected:?} at {} ranks per node, bit for bit",
            default.ranks_per_node
        );
    }
}

/// Ranks that set `node_tables` differently (`PerNode`, `PerRank` or the default `Auto` on rank 0
/// against another on the rest) fail the build on every rank with `HelmholtzFmmError::NodeTables`,
/// before any collective of the tables (one rank: nothing differs).
fn check_disagreement(scenario: &Scenario, comm: &SimpleCommunicator) {
    let inputs = Inputs::new(scenario, 1, comm);
    use NodeTables::{Auto, PerNode, PerRank};
    for (first, rest) in [(PerNode, PerRank), (Auto, PerRank), (Auto, PerNode)] {
        let tables = if comm.rank() == 0 { first } else { rest };
        let result = builder(scenario)
            .tune(|t| t.node_tables(tables))
            .build::<f64, _>(&inputs.sources, &inputs.targets, comm);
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
            "ranks that differ in node_tables ({first:?} on rank 0, {rest:?} elsewhere) did not all \
             fail with NodeTables"
        );
    }
    // Under `PerNode`, the settings that decide the signatures per node (Helmholtz CH8.0c2a): rank 0
    // alone keeps them per rank, then rank 0 alone has another signature budget.
    let differ = comm.rank() == 0;
    for (what, b) in [
        (
            "signatures_per_rank",
            builder(scenario).tune(|t| t.signatures_per_rank(differ)),
        ),
        (
            "diagonal_budget",
            builder(scenario).tune(|t| t.diagonal_budget(if differ { 1 << 30 } else { 2 << 30 })),
        ),
        (
            "diagonal_tables_by_leader",
            builder(scenario).tune(|t| t.diagonal_tables_by_leader(differ)),
        ),
    ] {
        let result = b
            .tune(|t| t.node_tables(NodeTables::PerNode))
            .build::<f64, _>(&inputs.sources, &inputs.targets, comm);
        let ok = match (&result, comm.size()) {
            (Ok(_), 1) => true,
            (Err(HelmholtzFmmError::NodeTables), size) => size > 1,
            _ => false,
        };
        if !ok {
            eprintln!(
                "rank {}: {what} differing under PerNode on {} ranks gave {:?}",
                comm.rank(),
                comm.size(),
                result.as_ref().err()
            );
        }
        drop(result);
        assert!(
            everywhere(ok, comm),
            "ranks that differ in {what} under PerNode did not all fail with NodeTables"
        );
    }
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
    let mut skipped = Vec::new();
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
    // The RCR tables alone on every level from 2, their M2L blocks stored (Helmholtz CH8.0c3), at 8
    // points per leaf: since Helmholtz CH4.7a a level without V pairs takes no M2L tables or blocks,
    // and at 32 points per leaf the cube has V pairs on level 2 alone.
    check_case::<f64>(
        "cube kD = 1, Rotation (the RCR tables, M2L blocks stored)",
        &cube,
        builder(&cube).max_points_per_leaf(8),
        &[HelmholtzM2l::Rotation],
        2,
        &node,
        &comm,
    );
    // At 8 points per leaf, so that Auto's Batched level is level 3 (512 boxes): since Helmholtz
    // CH4.0m a level of one block (level 2's 64 boxes) runs Rotation under Auto's term.
    check_case::<f64>(
        "cube kD = 1, the library's Auto",
        &cube,
        default_builder(&cube).max_points_per_leaf(8),
        &[Batched],
        1,
        &node,
        &comm,
    );
    // The waves (and on AVX-512 a Batched level where Auto's term gives one; on NEON none, so no
    // window).
    check_case::<f64>(
        "sphere kD = 30, the library's Auto (the waves)",
        &sphere,
        default_builder(&sphere),
        &[HelmholtzM2l::PlaneWave],
        1,
        &node,
        &comm,
    );
    let waves = builder(&yukawa)
        .m2l(HelmholtzM2l::PlaneWave)
        .max_points_per_leaf(8)
        .tune(|t| t.wave_halving(true));
    check_case::<f32>(
        "Yukawa, halved waves with an empty rank",
        &yukawa,
        waves.clone(),
        &[HelmholtzM2l::PlaneWave],
        2,
        &node,
        &comm,
    );
    let inputs = Inputs::new(&yukawa, 1, &comm);
    let run = |b| run_at::<f32>(&b, &inputs, yukawa.charges, &comm);
    let shared = waves.clone().tune(|t| t.node_tables(NodeTables::PerNode));
    let stored = shared.clone().table_store(TableStores::unbounded());
    let first = run(stored.clone());
    let second = run(stored);
    let builds: usize = first.waves.iter().map(|l| l.0).sum();
    let ok = first.wave_store.is_some()
        && second.wave_store.is_some()
        && (builds > 0) == node.is_leader()
        && second.wave_reused == builds
        && second.waves.iter().all(|l| l.0 == 0)
        && first.bits == second.bits;
    assert!(
        everywhere(ok, &comm),
        "per-rank store report and leader reuse"
    );

    // With different local Yukawa layouts the whole node keeps private waves.
    let mixed = |b: HelmholtzFmmBuilder| run(b.tune(|t| t.wave_halving(node.is_leader())));
    let private = mixed(waves);
    let fallback = mixed(shared);
    let ok = private.bits == fallback.bits
        && private.waves == fallback.waves
        && private.wave_on_rank == fallback.wave_on_rank;
    assert!(everywhere(ok, &comm), "incompatible wave layouts");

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
    // The diagonal form's tables (Helmholtz CH8.0c1): Rotation with the rule by the direct build,
    // then by the library's interpolated build in f32 (D3: ε ≥ 10⁻⁴) and at two threads, and the
    // library's defaults (its time rule).
    let high = diagonal_scenario();
    let ruled = builder(&high).diagonal(HelmholtzDiagonal::Rule);
    let name = "cube kD = 40 + 2i, the diagonal form, direct";
    if runs_here(name, &mut skipped, &comm) {
        let direct = ruled
            .clone()
            .tune(|t| t.diagonal_build(TransferBuild::Direct));
        check_case::<f64>(name, &high, direct.clone(), &[], 2, &node, &comm);
        check_fill_store(&high, direct, &comm);
    }
    let name = "cube kD = 40 + 2i, the diagonal form, f32";
    if runs_here(name, &mut skipped, &comm) {
        check_case::<f32>(name, &high, ruled.clone(), &[], 1, &node, &comm);
    }
    let name = "cube kD = 40 + 2i, the diagonal form, 2 threads";
    if runs_here(name, &mut skipped, &comm) {
        check_case::<f64>(name, &high, ruled.threads(2), &[], 2, &node, &comm);
    }
    check_case::<f64>(
        "cube kD = 40 + 2i, the library's defaults",
        &high,
        library_builder(&high),
        &[],
        1,
        &node,
        &comm,
    );
    // The assigned `Global` locals under the signatures per node (Helmholtz CH8.6b): the diagonal
    // scenario's k and ε on the cube and blob, whose deep blocks leave shared ancestors of level ≥ 2.
    let blob = Scenario {
        name: "cube and blob, kD = 40 + 2i, ε = 1e-4, complex charges, gradients",
        layout: Layout::CubeAndBlob,
        n: (3000, None),
        empty_rank0: false,
        ..diagonal_scenario()
    };
    if runs_here("the assigned locals per node", &mut skipped, &comm) {
        check_assigned(
            &blob,
            library_builder(&blob).tune(|t| t.node_tables(NodeTables::PerNode)),
            &comm,
        );
    }
    check_private_rebuild(&node, &comm);
    check_diagonal_wiring(&cube, &comm);
    if runs_here("the signature budget per node", &mut skipped, &comm) {
        check_signature_budget(&high, &comm);
    }
    check_budget(&cube, &comm);
    check_default(&cube, &node, &comm);
    check_disagreement(&cube, &comm);
    if comm.rank() == 0 {
        println!(
            "helmholtz_node: {} ranks, {:.1} s; {} cases left to the opt-level-1 runs{}",
            comm.size(),
            start.elapsed().as_secs_f64(),
            skipped.len(),
            if UNOPTIMIZED { " (opt-level 0)" } else { "" }
        );
    }
    drop(node);
}
