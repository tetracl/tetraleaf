//! The C5.1 host gate (Phase 5 T6; docs/phase5/README.md, "Exit gate"): the Laplace FMM on
//! several ranks equals its one-rank result, at the workload points of the phase, from a
//! seeded random share of the points per rank.
//!
//! The problems (docs/phase5/README.md, "Workloads"), as the ignored one-rank gates draw
//! them:
//! - **cube**: the C3.2 problem of `tests/accuracy.rs`: N = 10⁵ points uniform in
//!   [−1, 1)³, seed `0xc32`, the uniform level-4 tree (`max_level` 4, one point per leaf);
//! - **plummer**: the C3.3 problem of `tests/adaptive.rs`: N = 10⁵ points of the Plummer
//!   sphere of scale 0.1, seed `0xc33`, `max_level` 16 and 64 points per leaf.
//!
//! Sources equal targets, gradients on, eight charge vectors uniform in [−1, 1) (vector k
//! from the seed + 1 + k, as `tetraleaf_validate::fmm_accuracy::Problem`; the odd vectors
//! evaluated with the exchanges overlapped, `Fmm::set_overlap`, Phase 5 T9), 1,000 sampled
//! targets; f64 at p = 3, 8 and 18, f32 at p = 3 and 8 (the f32 charges rounded, with an
//! oracle on the rounded charges); one thread per rank. Point i is passed on rank
//! `hash(i) % P` (a seeded random share). Every workload point runs seven times (Phase 6
//! T2, T5, T12, T13): with the default strategy (`Auto`), with `M2lStrategy::Batched`, with
//! `Batched` in the fused mode (`MulAdd::Fused`), and with the default strategy and with
//! `Batched` on an FMM of the eight vectors (`FmmBuilder::vectors(8)`, Phase 6 T5, C6.3),
//! evaluated at once by `Fmm::evaluate_many`, blocking and again with the exchanges
//! overlapped (the two bit for bit), and with the default strategy and the near rule of the
//! cost model (`NearRuleChoice::CostModel`, Phase 6 T12, C6.9; the uniform cube has no W
//! or X pairs, the Plummer sphere many), and with the plane-wave M2L
//! (`M2lStrategy::PlaneWave`, Phase 6 T13, C6.5); the batched runs load their tables from a cache in
//! `CARGO_TARGET_TMPDIR`. The one-rank runs of every variant evaluate one vector at a
//! time, so the eight-vector variants check that each vector is bit for bit its
//! single-vector evaluation. On every rank count, for every run:
//! - **Equal to one rank** (requirement 2, decision 7; docs/design/distributed-fmm.md
//!   §5.3, §5.4): every output value of every evaluation, φ and ∇φ, is bit for bit that
//!   of the one-rank `Fmm` of the same settings and the same resolved strategy (Phase 5N
//!   T4: the guarantee is per resolved strategy, so the one-rank runs name the strategy
//!   the multi-rank run reports) over the union of every rank's points in rank order,
//!   built on rank 0 on `SimpleCommunicator::self_comm()`; and within 100 u_T
//!   (1.1e-14 in f64, 6.0e-6 in f32) relative L2 over every target, φ and ∇φ, of the
//!   one-rank `Fmm` over the points in their own order (the "one-rank run"), whose
//!   relative max difference is printed too. On one rank both are the run itself, but for
//!   the runs of eight vectors, whose one-rank runs evaluate one vector at a time.
//! - **Errors against the direct sum** (docs/phase5/README.md, "Accuracy measures"): the
//!   root mean square over the eight charge vectors of the relative L2 error at the
//!   sampled targets, of φ and of ∇φ, against `direct_sum` in f64 divided by 4π, within
//!   0.1% (f64) and 1% (f32) of the one-rank run's.
//! - **The C3.2 and C3.3 gates** on the multi-rank output: in f64, the cube's φ error
//!   within twice the single-translation prediction (1.77e-3, 1.08e-5 and, re-derived in
//!   Phase 3 T9, 6.74e-9 at p = 3, 8, 18), and the Plummer sphere's within twice the
//!   cube's at the same p and strategy; f32 is reported.
//! - **C6.9** (Phase 6 T12): the φ error of the near rule's run within 1.1 times the
//!   default run's, on both problems, the ratio printed.
//! - **C6.5** (Phase 6 T13): the φ error of the plane-wave M2L's run
//!   (`M2lStrategy::PlaneWave`) within 1.1 times the default run's (an exact M2L), on both
//!   problems in both precisions, the ratio printed.
//!
//! Every rank builds and evaluates the multi-rank `Fmm` and receives its output (all-gathers
//! in rank order). The two one-rank runs of a run (its references, each N points and eight
//! single-vector evaluations, most of the test's time) are spread over the ranks (Helmholtz
//! CHA.23): the runs queue until their references reach one per rank or the queue holds a
//! run per rank (and before each eight-vector variant, whose kept references must exist by
//! then), then each rank
//! computes the references assigned to it and checks the runs against them, and one
//! all-reduce brings the results to rank 0, which prints and checks every run. An
//! eight-vector variant takes the references of its one-vector variant (the same one-rank
//! settings), kept on the ranks that computed them; on one rank a one-vector run is its own
//! reference, so there the eight-vector runs are checked against the one-vector runs of
//! the same settings rather than a separate one-rank build. The oracle's charge vectors are
//! spread over the ranks too, vector k on rank k mod P. Rank 0's
//! verdict is all-reduced before the test asserts, so the test fails on every rank or on
//! none. It prints the ranks and threads, every rank's leaves, owned points,
//! near pairs (U pairs and each leaf with itself) and V pairs, and per run the build and
//! the evaluation time (the slowest rank; the evaluation the median of the eight) with the
//! share of the moves (`BuildTimings::redistribute`, `StageTimings::forward_charges` and
//! `backward_output`), the slowest rank's time on the references and their checks per
//! queue, and the test's wall time, reported and never asserted. A barrier precedes every
//! timed build, so that no rank's time includes the references or checks.
//!
//! Its own executable, because it initialises MPI; ignored, because it needs release
//! mode. By hand at 1, 2, 4 and 8 ranks, under an external timeout of 2,700 s, its bound
//! (Helmholtz CHA.23: 1,540, 1,739, 1,272 and 1,062 s at 1, 2, 4 and 8 ranks on one
//! Kathleen node; 2 ranks the slowest) (macOS loopback flags of the root `CLAUDE.md`):
//!
//! ```text
//! cargo test -p tetraleaf-exec --release --test multi_rank --no-run
//! RUST_MIN_STACK=8388608 timeout 2700 mpirun --mca btl_tcp_if_include lo0 \
//!     --mca oob_tcp_if_include lo0 -n 4 target/release/deps/multi_rank-<hash> \
//!     --ignored --nocapture
//! ```

use std::time::{Duration, Instant};

use mpi::Threading;
use mpi::collective::SystemOperation;
use mpi::topology::SimpleCommunicator;
use mpi::traits::*;
use tetraleaf_exec::fmm::{Fmm, FmmBuilder, NearRuleChoice, Output, OutputMany};
use tetraleaf_exec::operator::{MulAdd, SimdScalar};
use tetraleaf_exec::tables::M2lStrategy;
use tetraleaf_math::RealScalar;
use tetraleaf_ref::p2p::direct_sum;
use tetraleaf_tables::cache::Stored;
use tetraleaf_test_support::SplitMix64;

#[allow(
    dead_code,
    reason = "shared by the MPI test executables, each using a part"
)]
mod ranks_common;
use ranks_common::{share_rank, union};

/// The number of points of each problem.
const N: usize = 100_000;

/// The number of sampled targets.
const SAMPLED: usize = 1000;

/// The number of charge vectors.
const CHARGE_VECTORS: u64 = 8;

/// The f64 degrees with the single-translation prediction of the relative L2 error of φ
/// (design §7; p = 18 re-derived in Phase 3 T9).
const F64_PS: [(usize, f64); 3] = [(3, 1.77e-3), (8, 1.08e-5), (18, 6.74e-9)];

/// The f32 degrees, at most 8 (design §4).
const F32_PS: [usize; 2] = [3, 8];

/// The seed of the random share.
const SHARE_SEED: u64 = 0x05ee_dc51;

/// The table cache of the batched runs.
const TABLE_CACHE: &str = concat!(env!("CARGO_TARGET_TMPDIR"), "/multi_rank_tables");

/// A run's strategy by name: the default (`None`), or a named strategy and the
/// multiply–add mode of the batched M2L; the charge vectors of each evaluation of the
/// multi-rank run (1, or all eight at once, Phase 6 T5); and the near rule (Phase 6 T12).
type Variant = (
    &'static str,
    Option<(M2lStrategy, MulAdd)>,
    usize,
    NearRuleChoice,
);

/// The strategies every workload point runs with: the default, the batched M2L in both
/// multiply–add modes (Phase 6 T2), the default and the batched M2L on an FMM of the
/// eight vectors (Phase 6 T5), the default with the near rule of the cost model
/// (Phase 6 T12, C6.9), and the plane-wave M2L (Phase 6 T13, C6.5).
const VARIANTS: [Variant; 7] = [
    ("auto", None, 1, NearRuleChoice::Off),
    (
        "batched",
        Some((M2lStrategy::Batched, MulAdd::Separate)),
        1,
        NearRuleChoice::Off,
    ),
    (
        "fused",
        Some((M2lStrategy::Batched, MulAdd::Fused)),
        1,
        NearRuleChoice::Off,
    ),
    (
        "auto, 8 vectors",
        None,
        CHARGE_VECTORS as usize,
        NearRuleChoice::Off,
    ),
    (
        "batched, 8 vectors",
        Some((M2lStrategy::Batched, MulAdd::Separate)),
        CHARGE_VECTORS as usize,
        NearRuleChoice::Off,
    ),
    ("auto, near rule", None, 1, NearRuleChoice::CostModel),
    (
        "planewave",
        Some((M2lStrategy::PlaneWave, MulAdd::Separate)),
        1,
        NearRuleChoice::Off,
    ),
];

/// How far the multi-rank errors against the direct sum may lie from the one-rank run's,
/// relative: 0.1% in f64, 1% in f32 (docs/phase5/README.md, "Accuracy measures").
fn error_ratio<T>() -> f64 {
    if size_of::<T>() == 4 { 0.01 } else { 0.001 }
}

/// 100 u_T: the tolerance between input distributions (design §5.4).
fn distribution_tolerance<T>() -> f64 {
    100.0
        * if size_of::<T>() == 4 {
            2f64.powi(-24)
        } else {
            2f64.powi(-53)
        }
}

/// The draws of these tests beyond the shared [`SplitMix64`]'s.
trait Below {
    /// Uniform in 0..n (n ≤ 2³², with a negligible bias).
    fn below(&mut self, n: usize) -> usize;
}

impl Below for SplitMix64 {
    fn below(&mut self, n: usize) -> usize {
        (((self.next_u64() >> 32) * n as u64) >> 32) as usize
    }
}

/// A point at distance `r` from the origin in a uniform direction (`points::sphere`).
fn at_radius(rng: &mut SplitMix64, r: f64) -> [f64; 3] {
    let v = loop {
        let v: [f64; 3] = core::array::from_fn(|_| rng.range(-1.0, 1.0));
        let norm_sq = v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
        if (1e-6..=1.0).contains(&norm_sq) {
            break v;
        }
    };
    let norm = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    v.map(|vk| r * (vk / norm))
}

/// One problem: its points, sample, charge vectors and tree settings.
struct Workload {
    name: &'static str,
    points: Vec<[f64; 3]>,
    sample: Vec<usize>,
    charges: Vec<Vec<f64>>,
    max_level: usize,
    max_points_per_leaf: usize,
}

impl Workload {
    /// The problem `name` (module documentation): the points from the seed, then the
    /// sample from the same generator (a partial Fisher–Yates shuffle), and charge vector
    /// k from the seed + 1 + k.
    fn new(name: &'static str) -> Self {
        let (seed, max_level, max_points_per_leaf) = match name {
            "cube" => (0xc32, 4, 1),
            "plummer" => (0xc33, 16, 64),
            _ => unreachable!("{name}"),
        };
        let mut rng = SplitMix64::new(seed);
        let points: Vec<[f64; 3]> = match name {
            "cube" => (0..N)
                .map(|_| core::array::from_fn(|_| rng.range(-1.0, 1.0)))
                .collect(),
            _ => {
                let mass = 1000.0 / 101.0f64.powf(1.5);
                (0..N)
                    .map(|_| {
                        let u = mass * rng.uniform();
                        let r = if u > 0.0 {
                            0.1 / (u.powf(-2.0 / 3.0) - 1.0).sqrt()
                        } else {
                            0.0
                        };
                        at_radius(&mut rng, r)
                    })
                    .collect()
            }
        };
        let mut order: Vec<usize> = (0..N).collect();
        for i in 0..SAMPLED {
            let j = i + rng.below(N - i);
            order.swap(i, j);
        }
        order.truncate(SAMPLED);
        let charges = (0..CHARGE_VECTORS)
            .map(|k| {
                let mut rng = SplitMix64::new(seed + 1 + k);
                (0..N).map(|_| rng.range(-1.0, 1.0)).collect()
            })
            .collect();
        Self {
            name,
            points,
            sample: order,
            charges,
            max_level,
            max_points_per_leaf,
        }
    }

    /// The settings at degree `p` with the strategy and mode of `variant` (the default
    /// without), gradients on, one thread.
    fn builder<T>(&self, p: usize, variant: Option<(M2lStrategy, MulAdd)>) -> FmmBuilder<T> {
        let builder = FmmBuilder::<T>::new(p)
            .max_level(self.max_level)
            .max_points_per_leaf(self.max_points_per_leaf)
            .gradients(true);
        match variant {
            Some((strategy, mul_add)) => builder
                .strategy(strategy)
                .m2l_mul_add(mul_add)
                .table_cache(TABLE_CACHE),
            None => builder,
        }
    }
}

/// The exact φ and ∇φ at the sampled targets per charge vector: `direct_sum` in f64,
/// divided by 4π.
type Oracle = Vec<(Vec<f64>, Vec<[f64; 3]>)>;

/// The oracle of `workload` for the charge vectors `charges`.
fn oracle(workload: &Workload, charges: &[Vec<f64>]) -> Oracle {
    let targets: Vec<[f64; 3]> = workload
        .sample
        .iter()
        .map(|&i| workload.points[i])
        .collect();
    let scale = 4.0 * std::f64::consts::PI;
    charges
        .iter()
        .map(|q| {
            let mut phi = vec![0.0; targets.len()];
            let mut grad = vec![[0.0; 3]; targets.len()];
            direct_sum(&workload.points, q, &targets, &mut phi, Some(&mut grad));
            (
                phi.iter().map(|v| v / scale).collect(),
                grad.iter().map(|g| g.map(|gk| gk / scale)).collect(),
            )
        })
        .collect()
}

/// An output as f64: φ, and ∇φ flattened.
fn as_f64_vector<T: RealScalar>(output: &OutputMany<T>, v: usize) -> (Vec<f64>, Vec<f64>) {
    let phi = output
        .potential_of(v)
        .iter()
        .map(|&x| RealScalar::to_f64(x))
        .collect();
    let grad = output
        .gradient_of(v)
        .expect("built with gradients")
        .as_flattened()
        .iter()
        .map(|&x| RealScalar::to_f64(x))
        .collect();
    (phi, grad)
}

/// φ and ∇φ of `output` as f64, ∇φ flattened.
fn as_f64<T: RealScalar>(output: &Output<T>) -> (Vec<f64>, Vec<f64>) {
    let f = |v: &[T]| v.iter().map(|&x| RealScalar::to_f64(x)).collect::<Vec<_>>();
    (
        f(&output.potential),
        f(output.gradient.as_ref().expect("gradients").as_flattened()),
    )
}

/// The relative L2 and max differences of `a` from `b`.
fn differences(a: &[f64], b: &[f64]) -> (f64, f64) {
    let (mut d2, mut b2, mut dmax, mut bmax) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
    for (&x, &y) in a.iter().zip(b) {
        d2 += (x - y).powi(2);
        b2 += y * y;
        dmax = dmax.max((x - y).abs());
        bmax = bmax.max(y.abs());
    }
    ((d2 / b2).sqrt(), dmax / bmax)
}

/// The root mean square over the charge vectors of the relative L2 errors of φ and ∇φ of
/// `outputs` (f64, at the positions `at` of the sampled targets) against `oracle`.
fn errors(outputs: &[(Vec<f64>, Vec<f64>)], at: &[usize], oracle: &Oracle) -> (f64, f64) {
    let mut squares = (0.0f64, 0.0f64);
    for ((phi, grad), (exact_phi, exact_grad)) in outputs.iter().zip(oracle) {
        let (mut e, mut r, mut eg, mut rg) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
        for (s, &i) in at.iter().enumerate() {
            e += (phi[i] - exact_phi[s]).powi(2);
            r += exact_phi[s].powi(2);
            for c in 0..3 {
                eg += (grad[3 * i + c] - exact_grad[s][c]).powi(2);
                rg += exact_grad[s][c].powi(2);
            }
        }
        squares.0 += e / r;
        squares.1 += eg / rg;
    }
    let k = outputs.len() as f64;
    ((squares.0 / k).sqrt(), (squares.1 / k).sqrt())
}

/// Evaluates every charge vector on the one-rank `Fmm` of `builder` over `points` on
/// `SimpleCommunicator::self_comm()`; the outputs as f64.
fn one_rank<T: Stored + SimdScalar + Equivalence + Default>(
    builder: &FmmBuilder<T>,
    points: &[[f64; 3]],
    charges: &[Vec<T>],
) -> Outputs {
    let one = SimpleCommunicator::self_comm();
    let mut fmm = builder
        .build(points, points, &one)
        .expect("the one-rank FMM builds");
    charges
        .iter()
        .map(|q| as_f64(&fmm.evaluate(q).expect("the one-rank FMM evaluates")))
        .collect()
}

/// The median of `times`.
fn median(mut times: Vec<Duration>) -> Duration {
    times.sort();
    times[times.len() / 2]
}

/// The largest `local` over all ranks.
fn slowest(local: Duration, comm: &SimpleCommunicator) -> Duration {
    let mut max = 0.0f64;
    comm.all_reduce_into(&local.as_secs_f64(), &mut max, SystemOperation::max());
    Duration::from_secs_f64(max)
}

/// The φ errors of a run, by (workload, precision, p, variant), for the C3.3 gate.
type Errors = Vec<(&'static str, &'static str, usize, &'static str, f64)>;

/// The outputs of a run per charge vector as f64: φ, and ∇φ flattened.
type Outputs = Vec<(Vec<f64>, Vec<f64>)>;

/// The union of every rank's points in rank order, the same on every rank: the point
/// indices in that order, each point's position in it, and the points.
struct Union {
    /// The point indices in rank order.
    order: Vec<usize>,
    /// Each point's position in `order`.
    position: Vec<usize>,
    /// The points in rank order.
    points: Vec<[f64; 3]>,
}

impl Union {
    /// The union of the random share of `workload` over `size` ranks.
    fn new(workload: &Workload, size: usize) -> Self {
        let order: Vec<usize> = (0..size)
            .flat_map(|r| (0..N).filter(move |&i| share_rank(SHARE_SEED, i, size) == r))
            .collect();
        let mut position = vec![0; N];
        for (u, &i) in order.iter().enumerate() {
            position[i] = u;
        }
        let points = order.iter().map(|&i| workload.points[i]).collect();
        Self {
            order,
            position,
            points,
        }
    }
}

/// What a run's one-rank references depend on: the precision, the degree, the variant's
/// strategy and mode, its near rule, and the strategy the multi-rank run resolved. The
/// one-rank builder is [`Workload::builder`] of these with that strategy named and
/// `vectors` unset, so two runs of one key have the same references.
#[derive(Clone, Copy, PartialEq)]
struct Key {
    /// "f64" or "f32".
    precision: &'static str,
    /// The degree.
    p: usize,
    /// The variant's strategy and multiply–add mode (the default without).
    settings: Option<(M2lStrategy, MulAdd)>,
    /// The variant's near rule.
    near: NearRuleChoice,
    /// The strategy the multi-rank run resolved.
    strategy: M2lStrategy,
}

/// References kept for a later run of the same key (an eight-vector variant takes those of
/// its one-vector variant): on every rank the key and the two ranks that hold them, the
/// outputs on those ranks alone.
struct Kept {
    /// The key of the runs the references serve.
    key: Key,
    /// The ranks holding the union's reference and the point order's.
    ranks: [usize; 2],
    /// The union's reference, on its rank.
    union: Option<Outputs>,
    /// The point order's reference, on its rank (on one rank the union's serves).
    points: Option<Outputs>,
}

/// Where a run's two references come from.
enum Source<'a> {
    /// Computed on the run's reference ranks: the one-rank FMM over the union in rank order
    /// (`true`) or over the points in their own order (`false`).
    Compute(Box<dyn Fn(bool) -> Outputs + 'a>),
    /// The run itself: on one rank, one vector at a time, the run is its own one-rank FMM
    /// and the union is the point order.
    Own,
    /// Kept from an earlier run of the same key ([`Kept`]).
    Kept,
}

/// A run whose multi-rank part is done, waiting in the queue for its references.
struct Pending<'a> {
    /// The run's name in the failures.
    what: String,
    /// Its workload, precision, degree and variant.
    row: (&'static str, &'static str, usize, &'static str),
    /// The strategy the multi-rank run resolved.
    strategy: M2lStrategy,
    /// The single-translation prediction of the C3.2 gate (f64).
    prediction: Option<f64>,
    /// Every rank's output in rank order, on every rank.
    gathered: Outputs,
    /// The slowest rank's build, redistribution, evaluation and moves.
    times: [Duration; 4],
    /// What the run's references depend on.
    key: Key,
    /// Whether the references are kept for a later run of the key.
    keep: bool,
    /// The ranks of the union's reference and of the point order's.
    ranks: [usize; 2],
    /// Where the references come from.
    source: Source<'a>,
    /// The exact values at the sampled targets, for the run's charges.
    oracle: &'a Oracle,
    /// The tolerance between input distributions (100 u_T of the precision).
    tolerance: f64,
    /// The relative tolerance of the errors against the one-rank run's.
    allowed: f64,
}

impl Pending<'_> {
    /// The references this run computes.
    fn computes(&self) -> usize {
        if matches!(self.source, Source::Compute(_)) {
            2
        } else {
            0
        }
    }
}

/// The multi-rank part of one run at degree `p` in `T` (module documentation): the build
/// and its evaluations on every rank, the output gathered to every rank. Appends rank 0's
/// failures of the overlapped evaluations; prints every rank's tree if `first`. The run's
/// references are assigned to ranks `next` and `next + 1` (modulo the ranks) unless the
/// run is its own reference or `cache` holds them.
#[allow(
    clippy::too_many_arguments,
    reason = "the run's inputs, its queue state and the communicator"
)]
fn run<'a, T: Stored + SimdScalar + Equivalence + Default>(
    workload: &'a Workload,
    union_order: &'a Union,
    (p, prediction, (variant, settings, vectors, near)): (usize, Option<f64>, Variant),
    (charges, oracle): (&[Vec<f64>], &'a Oracle),
    mine: &[usize],
    first: bool,
    failures: &mut Vec<String>,
    (cache, next): (&[Kept], &mut usize),
    comm: &SimpleCommunicator,
) -> Pending<'a> {
    let (rank, size) = (comm.rank(), comm.size() as usize);
    let precision = if size_of::<T>() == 4 { "f32" } else { "f64" };
    let what = format!("{}, {precision}, p = {p}, {variant}", workload.name);
    let all_charges: Vec<Vec<T>> = charges
        .iter()
        .map(|q| q.iter().map(|&v| T::from_f64(v)).collect())
        .collect();
    let local_points: Vec<[f64; 3]> = mine.iter().map(|&i| workload.points[i]).collect();
    let local_charges: Vec<Vec<T>> = all_charges
        .iter()
        .map(|q| mine.iter().map(|&i| q[i]).collect())
        .collect();
    let builder = workload.builder::<T>(p, settings).near_rule(near);

    // The multi-rank run, on every rank.
    comm.barrier();
    let mut fmm: Fmm<'_, T> = builder
        .clone()
        .vectors(vectors)
        .build(&local_points, &local_points, comm)
        .expect("the FMM builds");
    let build = fmm.build_timings();
    // The one-rank runs take the strategy the multi-rank run resolved: the guarantee is
    // per resolved strategy (Phase 5N T4). They evaluate one vector at a time.
    let builder_strategy = fmm.strategy();
    let builder = builder.strategy(builder_strategy);
    let mut outputs = Vec::new();
    let (mut totals, mut moves) = (Vec::new(), Vec::new());
    if vectors == 1 {
        for (k, q) in local_charges.iter().enumerate() {
            // Every second charge vector with the exchanges overlapped (Phase 5 T9).
            fmm.set_overlap(k % 2 == 1);
            let output = fmm.evaluate(q).expect("the FMM evaluates");
            let t = output.timings;
            totals.push(t.total());
            moves.push(t.forward_charges + t.backward_output);
            outputs.push(as_f64(&output));
        }
    } else {
        // Every vector at once (Phase 6 T5), blocking and then overlapped: the same bits;
        // the times per evaluation of all the vectors.
        let refs: Vec<&[T]> = local_charges.iter().map(Vec::as_slice).collect();
        let mut first: Option<Outputs> = None;
        for overlap in [false, true] {
            fmm.set_overlap(overlap);
            let output = fmm
                .evaluate_many(&refs)
                .expect("the FMM evaluates the vectors");
            let t = output.timings;
            totals.push(t.total());
            moves.push(t.forward_charges + t.backward_output);
            let per_vector: Outputs = (0..vectors).map(|v| as_f64_vector(&output, v)).collect();
            match &first {
                None => first = Some(per_vector),
                Some(blocking) => {
                    let differing: usize = blocking
                        .iter()
                        .zip(&per_vector)
                        .map(|((a, b), (c, d))| {
                            a.iter()
                                .chain(b)
                                .zip(c.iter().chain(d))
                                .filter(|(x, y)| x.to_bits() != y.to_bits())
                                .count()
                        })
                        .sum();
                    let mut total = 0usize;
                    comm.all_reduce_into(&differing, &mut total, SystemOperation::sum());
                    if total > 0 && rank == 0 {
                        failures.push(format!(
                            "{what}: {total} values of the overlapped evaluation of the vectors \
                             differ from the blocking one"
                        ));
                    }
                }
            }
        }
        outputs = first.expect("the blocking evaluation");
    }
    // Every rank's leaves, owned points, near pairs and V pairs, once per workload.
    if first {
        let sizes = fmm.list_sizes();
        let mine = [
            fmm.nleaves() as u64,
            fmm.owned_points().0 as u64,
            (sizes.u + fmm.nleaves()) as u64,
            sizes.v as u64,
            local_points.len() as u64,
        ];
        let all = union(&mine, comm).0;
        if rank == 0 {
            let rows: Vec<String> = all
                .chunks(5)
                .enumerate()
                .map(|(r, c)| {
                    format!(
                        "rank {r}: {} leaves, {} points owned ({} passed), {} near pairs, {} V \
                         pairs",
                        c[0], c[1], c[4], c[2], c[3]
                    )
                })
                .collect();
            let owned: Vec<u64> = all.chunks(5).map(|c| c[1]).collect();
            let mean = owned.iter().sum::<u64>() as f64 / owned.len() as f64;
            eprintln!(
                "{}: {size} ranks × 1 thread, points max/mean {:.3}; {}",
                workload.name,
                *owned.iter().max().unwrap() as f64 / mean,
                rows.join("; ")
            );
        }
    }
    let times = [
        slowest(build.total(), comm),
        slowest(build.redistribute, comm),
        slowest(median(totals), comm),
        slowest(median(moves), comm),
    ];
    // Every rank's output in rank order (the order of the union), on every rank.
    let gathered: Outputs = outputs
        .iter()
        .map(|(phi, grad)| (union(phi, comm).0, union(grad, comm).0))
        .collect();
    drop(fmm);

    // The references: kept from the one-vector variant of the key, the run itself, or
    // computed on two ranks. The decision reads only what every rank holds alike.
    let key = Key {
        precision,
        p,
        settings,
        near,
        strategy: builder_strategy,
    };
    let keep = vectors == 1
        && VARIANTS
            .iter()
            .any(|v| v.2 > 1 && v.1 == settings && v.3 == near);
    let (source, ranks) = match cache.iter().find(|k| vectors > 1 && k.key == key) {
        Some(kept) => (Source::Kept, kept.ranks),
        None if size == 1 && vectors == 1 => (Source::Own, [0, 0]),
        None => {
            let ranks = [*next % size, (*next + 1) % size];
            *next += 2;
            let compute = move |in_rank_order: bool| {
                if in_rank_order {
                    let in_union: Vec<Vec<T>> = all_charges
                        .iter()
                        .map(|q| union_order.order.iter().map(|&i| q[i]).collect())
                        .collect();
                    one_rank(&builder, &union_order.points, &in_union)
                } else {
                    one_rank(&builder, &workload.points, &all_charges)
                }
            };
            (Source::Compute(Box::new(compute)), ranks)
        }
    };
    Pending {
        what,
        row: (workload.name, precision, p, variant),
        strategy: builder_strategy,
        prediction,
        gathered,
        times,
        key,
        keep,
        ranks,
        source,
        oracle,
        tolerance: distribution_tolerance::<T>(),
        allowed: error_ratio::<T>(),
    }
}

/// The results of a run's checks per slot of the all-reduce: the values differing from the
/// union's reference; the relative L2 differences of φ and ∇φ from the point order's, and
/// their relative max differences; the errors of φ and ∇φ of the point order's reference
/// and of the multi-rank run.
const SLOTS: usize = 9;

/// Whether the queue holds a reference for every rank, or a run for every rank.
fn due(queue: &[Pending<'_>], size: usize) -> bool {
    queue.iter().map(Pending::computes).sum::<usize>() >= size || queue.len() >= size
}

/// The checks of the queued runs (module documentation): each rank computes the references
/// assigned to it (no collective among them) and checks the runs against them; one
/// all-reduce brings the results to rank 0 (each slot written by one rank), which prints
/// and checks every run in queue order. Empties the queue, keeps the references of runs
/// whose key a later run reuses in `cache`, and drops the kept references a run used.
fn flush(
    queue: &mut Vec<Pending<'_>>,
    union_order: &Union,
    workload: &Workload,
    cache: &mut Vec<Kept>,
    (failures, errors_by_run): (&mut Vec<String>, &mut Errors),
    comm: &SimpleCommunicator,
) {
    if queue.is_empty() {
        return;
    }
    let (rank, size) = (comm.rank() as usize, comm.size() as usize);
    let mut slots = vec![0.0f64; SLOTS * queue.len()];
    let start = Instant::now();
    for (pending, slot) in queue.iter().zip(slots.chunks_mut(SLOTS)) {
        let [union_rank, points_rank] = pending.ranks;
        let mut kept = match pending.source {
            Source::Kept => cache
                .iter()
                .position(|k| k.key == pending.key)
                .map(|at| cache.remove(at)),
            _ => None,
        };
        let union_reference = (rank == union_rank).then(|| match &pending.source {
            Source::Compute(compute) => compute(true),
            Source::Own => pending.gathered.clone(),
            Source::Kept => kept
                .as_mut()
                .and_then(|k| k.union.take())
                .expect("the kept union reference"),
        });
        // On one rank the union is the point order: one reference serves both.
        let points_reference = (rank == points_rank).then(|| match &pending.source {
            _ if size == 1 => union_reference.clone().expect("one rank holds both"),
            Source::Compute(compute) => compute(false),
            Source::Own => pending.gathered.clone(),
            Source::Kept => kept
                .as_mut()
                .and_then(|k| k.points.take())
                .expect("the kept point-order reference"),
        });
        // Bit for bit the union in rank order.
        if let Some(reference) = &union_reference {
            let differing: usize = pending
                .gathered
                .iter()
                .zip(reference)
                .map(|((phi, grad), (rphi, rgrad))| {
                    phi.iter()
                        .chain(grad)
                        .zip(rphi.iter().chain(rgrad))
                        .filter(|(a, b)| a.to_bits() != b.to_bits())
                        .count()
                })
                .sum();
            slot[0] = differing as f64;
        }
        // Against the one-rank run in point order: the multi-rank output in point order.
        if let Some(reference) = &points_reference {
            let position = &union_order.position;
            let in_points: Outputs = pending
                .gathered
                .iter()
                .map(|(phi, grad)| {
                    let phi: Vec<f64> = (0..N).map(|i| phi[position[i]]).collect();
                    let grad: Vec<f64> = (0..N)
                        .flat_map(|i| grad[3 * position[i]..3 * position[i] + 3].to_vec())
                        .collect();
                    (phi, grad)
                })
                .collect();
            let (mut worst_l2, mut worst_max) = ([0.0f64; 2], [0.0f64; 2]);
            for ((phi, grad), (ophi, ograd)) in in_points.iter().zip(reference) {
                for (k, (a, b)) in [(phi, ophi), (grad, ograd)].into_iter().enumerate() {
                    let (l2, max) = differences(a, b);
                    worst_l2[k] = worst_l2[k].max(l2);
                    worst_max[k] = worst_max[k].max(max);
                }
            }
            let errors_one = errors(reference, &workload.sample, pending.oracle);
            let errors_multi = errors(&in_points, &workload.sample, pending.oracle);
            slot[1..].copy_from_slice(&[
                worst_l2[0],
                worst_l2[1],
                worst_max[0],
                worst_max[1],
                errors_one.0,
                errors_one.1,
                errors_multi.0,
                errors_multi.1,
            ]);
        }
        if pending.keep {
            cache.push(Kept {
                key: pending.key,
                ranks: pending.ranks,
                union: union_reference,
                // On one rank the union's reference serves both.
                points: points_reference.filter(|_| size > 1),
            });
        }
    }
    let references = slowest(start.elapsed(), comm);
    let mut results = vec![0.0f64; slots.len()];
    comm.all_reduce_into(&slots[..], &mut results[..], SystemOperation::sum());

    if rank == 0 {
        let computed: usize = queue.iter().map(Pending::computes).sum();
        eprintln!(
            "references: {computed} computed for {} runs on {size} ranks, slowest rank {:.1} s",
            queue.len(),
            references.as_secs_f64()
        );
    }
    for (pending, slot) in queue.drain(..).zip(results.chunks(SLOTS)) {
        if rank != 0 {
            continue;
        }
        let (name, precision, p, variant) = pending.row;
        let what = &pending.what;
        let differing = slot[0] as usize;
        let worst_l2 = [slot[1], slot[2]];
        let errors_one = (slot[5], slot[6]);
        let errors_multi = (slot[7], slot[8]);
        let ratios = (errors_multi.0 / errors_one.0, errors_multi.1 / errors_one.1);
        let ms = |d: Duration| d.as_secs_f64() * 1e3;
        let times = pending.times;
        eprintln!(
            "| {name} | {precision} | {p} | {variant} ({:?}) | {size} | {differing} of {} | \
             {:.1e} / {:.1e} | {:.1e} / {:.1e} | {:.3e} / {:.3e} | {:.3e} / {:.3e} | {:.4} / \
             {:.4} | {:.1} ({:.1}) | {:.2} ({:.3}) |",
            pending.strategy,
            pending.gathered.len() * 4 * N,
            worst_l2[0],
            worst_l2[1],
            slot[3],
            slot[4],
            errors_multi.0,
            errors_one.0,
            errors_multi.1,
            errors_one.1,
            ratios.0,
            ratios.1,
            ms(times[0]),
            ms(times[1]),
            ms(times[2]),
            ms(times[3]),
        );
        if differing > 0 {
            failures.push(format!(
                "{what}: {differing} values differ from the one-rank FMM over the union in rank \
                 order"
            ));
        }
        let tolerance = pending.tolerance;
        if worst_l2.iter().any(|&d| d > tolerance) {
            failures.push(format!(
                "{what}: {worst_l2:?} from the one-rank run in point order, tolerance \
                 {tolerance:e}"
            ));
        }
        let allowed = pending.allowed;
        if (ratios.0 - 1.0).abs() > allowed || (ratios.1 - 1.0).abs() > allowed {
            failures.push(format!(
                "{what}: errors {errors_multi:?} against the one-rank run's {errors_one:?}"
            ));
        }
        if let Some(prediction) = pending.prediction.filter(|_| name == "cube")
            && errors_multi.0 > 2.0 * prediction
        {
            failures.push(format!(
                "{what}: C3.2: {:e} exceeds twice the prediction {prediction:e}",
                errors_multi.0
            ));
        }
        errors_by_run.push((name, precision, p, variant, errors_multi.0));
    }
}

/// The oracle of `workload` for `charges` on every rank: vector k computed on rank
/// k mod P, then summed over the ranks (the others contribute zeros, so every value is
/// numerically the computing rank's).
fn shared_oracle(workload: &Workload, charges: &[Vec<f64>], comm: &SimpleCommunicator) -> Oracle {
    let (rank, size) = (comm.rank() as usize, comm.size() as usize);
    let width = 4 * SAMPLED;
    let mut local = vec![0.0f64; charges.len() * width];
    for (k, q) in charges.iter().enumerate() {
        if k % size == rank {
            let (phi, grad) = oracle(workload, std::slice::from_ref(q)).remove(0);
            let values = local[k * width..(k + 1) * width].iter_mut();
            for (v, x) in values.zip(phi.iter().chain(grad.as_flattened())) {
                *v = *x;
            }
        }
    }
    let mut all = vec![0.0f64; local.len()];
    comm.all_reduce_into(&local[..], &mut all[..], SystemOperation::sum());
    all.chunks(width)
        .map(|c| {
            let (phi, grad) = c.split_at(SAMPLED);
            (phi.to_vec(), grad.as_chunks::<3>().0.to_vec())
        })
        .collect()
}

#[test]
#[ignore = "release mode, by hand at 1, 2, 4 and 8 ranks: N = 10^5 at five workload points"]
fn equal_to_one_rank_at_the_workload_points() {
    let (universe, provided) = mpi::initialize_with_threading(Threading::Funneled)
        .expect("this test owns MPI initialization");
    assert!(provided >= Threading::Funneled, "MPI provides {provided:?}");
    let start = Instant::now();
    let comm = universe.world();
    let (rank, size) = (comm.rank(), comm.size() as usize);
    if rank == 0 {
        eprintln!(
            "C5.1 host gate: {size} ranks × 1 thread, a seeded random share per rank; BLAS: {}",
            [
                "OPENBLAS_NUM_THREADS",
                "OMP_NUM_THREADS",
                "VECLIB_MAXIMUM_THREADS"
            ]
            .map(|v| format!(
                "{v}={}",
                std::env::var(v).unwrap_or_else(|_| "unset".into())
            ))
            .join(", ")
        );
        eprintln!(
            "| workload | precision | p | variant (strategy) | ranks | values differing from \
             the union in rank order | φ / ∇φ relative L2 from the one-rank run in point order \
             | relative max | φ error, P ranks / one rank | ∇φ error | ratios | build ms \
             (redistribute) | evaluation ms (moves) |"
        );
        eprintln!(
            "| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |"
        );
    }
    let mut failures = Vec::new();
    let mut errors_by_run = Errors::new();
    for name in ["cube", "plummer"] {
        let workload = Workload::new(name);
        let union_order = Union::new(&workload, size);
        let mine: Vec<usize> = (0..N)
            .filter(|&i| share_rank(SHARE_SEED, i, size) == rank as usize)
            .collect();
        let charges32: Vec<Vec<f64>> = workload
            .charges
            .iter()
            .map(|q| q.iter().map(|&v| f64::from(v as f32)).collect())
            .collect();
        let oracle64 = shared_oracle(&workload, &workload.charges, &comm);
        let oracle32 = shared_oracle(&workload, &charges32, &comm);
        // The runs waiting for their references, the references kept for a later run, and
        // the next reference rank.
        let (mut queue, mut cache, mut next) = (Vec::new(), Vec::new(), 0usize);
        for (v, variant) in VARIANTS.into_iter().enumerate() {
            // An eight-vector variant reuses the kept references of its one-vector variant:
            // every earlier run flushed, so that each is in the cache.
            if variant.2 > 1 {
                let results = (&mut failures, &mut errors_by_run);
                flush(
                    &mut queue,
                    &union_order,
                    &workload,
                    &mut cache,
                    results,
                    &comm,
                );
            }
            for (k, (p, prediction)) in F64_PS.into_iter().enumerate() {
                queue.push(run::<f64>(
                    &workload,
                    &union_order,
                    (p, Some(prediction), variant),
                    (&workload.charges, &oracle64),
                    &mine,
                    v == 0 && k == 0,
                    &mut failures,
                    (&cache, &mut next),
                    &comm,
                ));
                if due(&queue, size) {
                    let results = (&mut failures, &mut errors_by_run);
                    flush(
                        &mut queue,
                        &union_order,
                        &workload,
                        &mut cache,
                        results,
                        &comm,
                    );
                }
            }
            for p in F32_PS {
                queue.push(run::<f32>(
                    &workload,
                    &union_order,
                    (p, None, variant),
                    (&charges32, &oracle32),
                    &mine,
                    false,
                    &mut failures,
                    (&cache, &mut next),
                    &comm,
                ));
                if due(&queue, size) {
                    let results = (&mut failures, &mut errors_by_run);
                    flush(
                        &mut queue,
                        &union_order,
                        &workload,
                        &mut cache,
                        results,
                        &comm,
                    );
                }
            }
        }
        let results = (&mut failures, &mut errors_by_run);
        flush(
            &mut queue,
            &union_order,
            &workload,
            &mut cache,
            results,
            &comm,
        );
        assert!(cache.is_empty(), "every kept reference is used");
    }
    // The C3.3 gate in f64: the Plummer sphere's φ error within twice the cube's.
    if rank == 0 {
        for &(_, precision, p, variant, error) in errors_by_run.iter().filter(|e| e.0 == "plummer")
        {
            let cube = errors_by_run
                .iter()
                .find(|e| e.0 == "cube" && e.1 == precision && e.2 == p && e.3 == variant)
                .expect("the cube runs every point")
                .4;
            let ratio = error / cube;
            eprintln!(
                "C3.3, {precision}, p = {p}, {variant}: plummer {error:.3e} against the cube's \
                 {cube:.3e}, ratio {ratio:.2}{}",
                if precision == "f64" {
                    if ratio <= 2.0 {
                        " (gate: passes)"
                    } else {
                        " (gate: fails)"
                    }
                } else {
                    " (f32: reported)"
                }
            );
            if precision == "f64" && ratio > 2.0 {
                failures.push(format!("C3.3, p = {p}, {variant}: ratio {ratio}"));
            }
        }
    }
    // C6.9 (Phase 6 T12): the near rule's errors against the rule-off run's ("auto"), within
    // 1.1 times (a converted pair is exact, but where the truncation errors of pairs cancel
    // the sum can grow by a few per cent; `tests/mpi_exec/`, `NEAR_ERROR_BOUND`).
    if rank == 0 {
        for &(name, precision, p, _, error) in
            errors_by_run.iter().filter(|e| e.3 == "auto, near rule")
        {
            let off = errors_by_run
                .iter()
                .find(|e| e.0 == name && e.1 == precision && e.2 == p && e.3 == "auto")
                .expect("every workload point runs the default")
                .4;
            let ratio = error / off;
            let allowed = 0.1;
            eprintln!(
                "C6.9, {name}, {precision}, p = {p}: φ error with the near rule {error:.4e} \
                 against {off:.4e} without, ratio {ratio:.5}"
            );
            if ratio > 1.0 + allowed {
                failures.push(format!(
                    "C6.9, {name}, {precision}, p = {p}: the near rule's error {error:e} \
                     exceeds the rule off's {off:e}"
                ));
            }
        }
    }
    // C6.5 (Phase 6 T13): the plane-wave M2L's errors against the default run's (an exact
    // M2L), within 1.1 times (its error budget; `tests/mpi_exec/`, `PLANE_ERROR_BOUND`).
    if rank == 0 {
        for &(name, precision, p, _, error) in errors_by_run.iter().filter(|e| e.3 == "planewave") {
            let exact = errors_by_run
                .iter()
                .find(|e| e.0 == name && e.1 == precision && e.2 == p && e.3 == "auto")
                .expect("every workload point runs the default")
                .4;
            let ratio = error / exact;
            eprintln!(
                "C6.5, {name}, {precision}, p = {p}: φ error under PlaneWave {error:.4e} \
                 against {exact:.4e} with the exact M2L, ratio {ratio:.5}"
            );
            if ratio > 1.1 {
                failures.push(format!(
                    "C6.5, {name}, {precision}, p = {p}: PlaneWave's error {error:e} exceeds \
                     1.1 times the exact M2L's {exact:e}"
                ));
            }
        }
    }
    let mut failed = 0u64;
    comm.all_reduce_into(
        &(failures.len() as u64),
        &mut failed,
        SystemOperation::max(),
    );
    assert!(
        failed == 0,
        "rank {rank}: {failed} failures (rank 0 lists them): {}",
        failures.join("; ")
    );
    if rank == 0 {
        eprintln!(
            "C5.1 host gate on {size} ranks: every check passes ({:.0} s)",
            start.elapsed().as_secs_f64()
        );
    }
}
