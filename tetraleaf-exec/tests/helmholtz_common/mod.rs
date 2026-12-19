//! What the Helmholtz FMM's four MPI test executables share (Helmholtz CHA.8a, split from
//! `tests/helmholtz_fmm.rs`): `helmholtz_fmm.rs` (the core), `helmholtz_m2l.rs` (the M2L
//! families), `helmholtz_near.rs` (the near rules) and `helmholtz_yukawa.rs` (Yukawa). Here the
//! tolerances, the scenarios more than one executable runs, their inputs, the builders, the
//! errors against the direct sum and the comparisons (bit for bit, the one-rank FMM); in
//! [`checks`] the checks of the core that Yukawa repeats, in [`m2l`] those of the M2L families
//! that Yukawa repeats.
//!
//! Every scenario generates its points and charges by index from a seed (the same on every
//! rank), and each rank passes every P-th of them (`share`). Every comparison is agreed by an
//! all-reduce, so a failure fails every rank. Each executable uses a part of this module, so it
//! declares it with `#[allow(dead_code)]`.

pub mod checks;
pub mod dipoles;
pub mod m2l;

// The MPI tests' share and gathers (Helmholtz CHA.4), shared with `multi_rank.rs` and
// `device_ranks.rs`; re-exported, so the executables' and the submodules' paths stay.
#[path = "../ranks_common/mod.rs"]
mod ranks_common;

pub use ranks_common::{share, union, union_points};

use std::f64::consts::PI;
use std::time::Duration;

use mpi::collective::SystemOperation;
use mpi::topology::SimpleCommunicator;
use mpi::traits::{Communicator, CommunicatorCollectives, Equivalence};
use tetraleaf_exec::fmm::OperatorKind;
use tetraleaf_exec::helmholtz::rules::D11_C_LEAF;
use tetraleaf_exec::helmholtz::{
    ChargeKind, Charges, DegreeRule, Degrees, DiagonalCosts, DiagonalTolerance, FormChoice,
    HelmholtzDiagonal, HelmholtzFmm, HelmholtzFmmBuilder, HelmholtzM2l, Output, PointsPerThread,
    Pruning, VNear, WaveFloor, Wavenumber, WorkPerThread, WxNear,
};
use tetraleaf_exec::operator::SimdScalar;
use tetraleaf_math::Complex;
use tetraleaf_octree::PhysicalBox;
use tetraleaf_ref::helmholtz::p2p;
use tetraleaf_test_support::SplitMix64;

pub type C = Complex<f64>;

/// The error against the direct sum may be this many times ε: the default rule meets ε/2
/// on the reference workloads' sampled targets (Helmholtz CH3.3), and these small trees
/// and one rank's targets are not those workloads.
pub const ERROR_FACTOR: f64 = 10.0;

/// The error bound of the scenarios with degree 8 on every level, where truncation
/// dominates: about 5 to 13 times the errors measured on the M6 (7.5e-5 and 2.2e-4).
pub const P8_BOUND: f64 = 1e-3;

/// Every ISA's output may differ from `Reference`'s by this much (relative L2 of φ and of
/// ∇φ over every rank's targets): the P2P kernel's contract (docs/design/simd-p2p.md §4.12)
/// is a few tens of u_T per term at these k r; measured at most 6.9e-16 on the M6
/// (NEON). As Laplace's tolerance for its kernels in f64 (`tests/mpi_exec/`).
pub const KERNEL_TOLERANCE: f64 = 1e-13;

/// The batched P2M's and L2P's FMM output may differ from the reference's by this much (relative
/// L2 of φ and of ∇φ over every rank's targets): the kernels' contracts per coefficient and per
/// target are a few u times the terms' sizes (`tetraleaf-tables`' `tests/helmholtz/leaf.rs` and
/// `l2p.rs`).
pub const LEAF_TOLERANCE: f64 = 1e-13;

/// The batched P2M's and L2P's errors against the direct sum within this factor of the
/// reference's, φ and ∇φ: the acceptance of Helmholtz CH4.9a2b and CH4.9b2
/// (docs/helmholtz/roadmap.md).
pub const LEAF_RATIO: f64 = 1.01;

/// The Dense or Classes M2L's output may differ from Rotation's by this much (relative L2
/// of φ and of ∇φ over every rank's targets): the same operator in another order of
/// operations (Classes also through the cube-group transforms), so rounding (at most
/// 7.9e-16 for Dense and 2.4e-16 for Classes on the M6), with a margin of about ten.
pub const DENSE_TOLERANCE: f64 = 1e-14;

/// The exponential M2L's level call (merge and shift) may differ from its pair path (one
/// shift per pair, CH6.1c's translation) by this much (relative L2 of φ and of ∇φ over
/// every rank's targets): the same waves, shifted in two factors and summed in another
/// order, so rounding (at most 2.0e-16 on the M6), with a margin for other libms.
pub const PLANE_PAIR_TOLERANCE: f64 = 1e-14;

/// The largest ratio of `PlaneWave`'s errors against the direct sum to Rotation's under
/// the precision rule (CH6.1's acceptance, "within about 1.1× Rotation's", Helmholtz
/// CH6.1e).
pub const PLANE_WAVE_RATIO: f64 = 1.1;

/// The diagonal M2L's errors against the direct sum within this factor of Rotation's (or of
/// the setting's without it), φ and ∇φ: the acceptance of Helmholtz CH4.2b
/// (docs/helmholtz/roadmap.md).
pub const DIAGONAL_RATIO: f64 = 1.1;

/// How the points lie in the unit cube (the domain [0, 1]³ is supplied).
#[derive(Clone, Copy, Debug)]
pub enum Layout {
    /// Uniform.
    Cube,
    /// Four Gaussian clusters of width 0.05, so the leaves lie on several levels.
    Clusters,
    /// The sphere of radius 0.4 about the cube's centre, so most leaves the leaf rule makes
    /// hold no point (Helmholtz CH4.0d1).
    Sphere,
    /// Half the points uniform in the cube, half uniform in the small cube [0.02, 0.1]³, in the
    /// first box of level 3 in Morton order: one rank's part of the tree then holds only deep
    /// leaves (Helmholtz CH2.3a).
    CubeAndBlob,
}

/// `n` points of `layout` strictly inside the unit cube, from `seed`.
pub fn points(layout: Layout, n: usize, seed: u64) -> Vec<[f64; 3]> {
    let mut rng = SplitMix64::new(seed);
    let centres = [
        [0.2, 0.3, 0.25],
        [0.7, 0.75, 0.3],
        [0.35, 0.7, 0.8],
        [0.8, 0.2, 0.7],
    ];
    (0..n)
        .map(|i| match layout {
            Layout::Cube => core::array::from_fn(|_| 0.001 + 0.998 * rng.uniform()),
            Layout::Clusters => {
                let c = centres[i % 4];
                core::array::from_fn(|a| {
                    // Box–Muller, clamped inside the cube.
                    let (u, v) = (rng.uniform().max(1e-12), rng.uniform());
                    let g = (-2.0 * u.ln()).sqrt() * (2.0 * PI * v).cos();
                    (c[a] + 0.05 * g).clamp(0.001, 0.999)
                })
            }
            Layout::CubeAndBlob if i % 2 == 1 => {
                core::array::from_fn(|_| 0.02 + 0.08 * rng.uniform())
            }
            Layout::CubeAndBlob => core::array::from_fn(|_| 0.001 + 0.998 * rng.uniform()),
            Layout::Sphere => {
                let z = 2.0 * rng.uniform() - 1.0;
                let phi = 2.0 * PI * rng.uniform();
                let r = (1.0 - z * z).sqrt();
                [
                    0.5 + 0.4 * r * phi.cos(),
                    0.5 + 0.4 * r * phi.sin(),
                    0.5 + 0.4 * z,
                ]
            }
        })
        .collect()
}

/// `n` values uniform in [−1, 1), from `seed`.
pub fn values(n: usize, seed: u64) -> Vec<f64> {
    let mut rng = SplitMix64::new(seed);
    (0..n).map(|_| 2.0 * rng.uniform() - 1.0).collect()
}

/// This rank's share of `items`, with `empty`: on several ranks, rank 0 has none and the
/// other ranks share every item; otherwise [`share`].
pub fn share_of<V: Copy>(items: &[V], empty: bool, comm: &SimpleCommunicator) -> Vec<V> {
    let (rank, size) = (comm.rank() as usize, comm.size() as usize);
    if !empty || size == 1 {
        share(items, comm)
    } else if rank == 0 {
        Vec::new()
    } else {
        items
            .iter()
            .skip(rank - 1)
            .step_by(size - 1)
            .copied()
            .collect()
    }
}

/// The sum of `x` over every rank.
pub fn global_sum(x: f64, comm: &SimpleCommunicator) -> f64 {
    let mut sum = 0.0;
    comm.all_reduce_into(&x, &mut sum, SystemOperation::sum());
    sum
}

/// Whether `ok` holds on every rank.
pub fn everywhere(ok: bool, comm: &SimpleCommunicator) -> bool {
    let mut all = false;
    comm.all_reduce_into(&ok, &mut all, SystemOperation::logical_and());
    all
}

/// Every value of an output as bits: per column φ, then the gradient triples.
pub fn bits(output: &Output<f64>) -> Vec<u64> {
    let mut bits: Vec<u64> = output.potential.iter().map(|x| x.to_bits()).collect();
    if let Some(gradient) = &output.gradient {
        bits.extend(gradient.as_flattened().iter().map(|x| x.to_bits()));
    }
    bits
}

/// Asserts on every rank that `got` equals `want` bit for bit on every rank.
pub fn assert_same(what: &str, got: &Output<f64>, want: &Output<f64>, comm: &SimpleCommunicator) {
    let same = bits(got) == bits(want);
    if !same {
        eprintln!("rank {}: {what}: the outputs differ", comm.rank());
    }
    assert!(
        everywhere(same, comm),
        "{what}: not bit for bit on every rank"
    );
}

/// A scenario.
#[derive(Clone, Debug)]
pub struct Scenario {
    pub name: &'static str,
    pub layout: Layout,
    /// Sources, and targets (the same set if `None`).
    pub n: (usize, Option<usize>),
    pub k: (f64, f64),
    pub degrees: Degrees,
    /// The error bound against the direct sum (`ERROR_FACTOR` ε, or `P8_BOUND`).
    pub bound: f64,
    pub charges: ChargeKind,
    pub gradients: bool,
    /// Whether the scenario runs at opt-level 0 (`tetraleaf_unoptimized`; each takes a few
    /// seconds there).
    pub debug: bool,
    /// Whether rank 0 passes no point on several ranks.
    pub empty_rank0: bool,
}

/// The inputs of a scenario on this rank.
pub struct Inputs {
    pub sources: Vec<[f64; 3]>,
    pub targets: Vec<[f64; 3]>,
    /// Per vector: Re q, Im q.
    pub charges: Vec<(Vec<f64>, Vec<f64>)>,
}

impl Inputs {
    /// The scenario's inputs, m vectors, this rank's share.
    pub fn new(scenario: &Scenario, m: usize, comm: &SimpleCommunicator) -> Self {
        let (ns, nt) = scenario.n;
        let all_sources = points(scenario.layout, ns, 11);
        let all_targets = nt.map(|nt| points(scenario.layout, nt, 12));
        let empty = scenario.empty_rank0;
        let sources = share_of(&all_sources, empty, comm);
        let targets = share_of(all_targets.as_ref().unwrap_or(&all_sources), empty, comm);
        let charges = (0..m as u64)
            .map(|v| {
                let re = share_of(&values(ns, 100 + 2 * v), empty, comm);
                let im = match scenario.charges {
                    ChargeKind::Real => vec![0.0; re.len()],
                    ChargeKind::Complex => share_of(&values(ns, 101 + 2 * v), empty, comm),
                };
                (re, im)
            })
            .collect();
        Self {
            sources,
            targets,
            charges,
        }
    }

    /// The charges as the FMM takes them, for the path `kind`.
    pub fn charges(&self, kind: ChargeKind) -> Vec<Charges<'_, f64>> {
        self.charges
            .iter()
            .map(|(re, im)| match kind {
                ChargeKind::Real => Charges::Real(re),
                ChargeKind::Complex => Charges::Complex { re, im },
            })
            .collect()
    }
}

/// The builder of a scenario, M2L by Rotation (named: the library's default is Auto).
pub fn builder(scenario: &Scenario) -> HelmholtzFmmBuilder {
    default_builder(scenario).m2l(HelmholtzM2l::Rotation)
}

/// The scenario's settings with the library's default M2L ([`HelmholtzM2l::Auto`] since
/// Helmholtz CH3.2d); `builder` names Rotation, the reference of every check. The tree and
/// the near pairs stay those before Helmholtz CH4.0d3's defaults (32 points per leaf, D11's
/// c_leaf, the V, W and X rules off), and the M2L that before Helmholtz CH4.3b2c's default
/// (the diagonal form off), pruning off as before Helmholtz CH2.3c's default, and the degree rule
/// before Helmholtz CH2.3d2's (`DegreeRule::CH4_8B`: Yukawa on the plateau; real k the default's
/// degrees, complex k those before Helmholtz CH5.1b's default, at Re(k) a), and on Yukawa Auto without waves, as before Helmholtz CH2.1d3b's
/// default (real and complex k keep D8's), and the form's classes at the FMM's ε
/// (`DiagonalTolerance::Fmm`, before Helmholtz CH5.4b2's default), and the pool of every thread asked for
/// (`PointsPerThread::Off`, before Helmholtz CH4.7a's cap by the points, which a small scenario's
/// pool would otherwise shrink below the threads a check counts on, by the machine class;
/// `check_thread_cap` checks the cap), and the pruning by the first clause alone and Yukawa's full waves
/// (before Helmholtz group D's spacing clause and halving: `check_pruning_spacing` and
/// `check_wave_halving` check them), and Auto's waves kept at their floor (`WaveFloor::Kept`, before
/// Helmholtz CH2.3j's default; `check_wave_floor` checks it), which the checks name where they vary them;
/// `check_defaults`, `check_yukawa`, `check_yukawa_auto_waves` and `check_complex_pruning_default`
/// check the library's.
pub fn default_builder(scenario: &Scenario) -> HelmholtzFmmBuilder {
    let k = Wavenumber::new(scenario.k.0, scenario.k.1).unwrap();
    HelmholtzFmmBuilder::new(k, scenario.degrees.clone())
        .charges(scenario.charges)
        .gradients(scenario.gradients)
        .domain(PhysicalBox::new([0.0, 0.0, 0.0, 1.0, 1.0, 1.0]))
        .max_points_per_leaf(32)
        .tune(|t| t.c_leaf(D11_C_LEAF).near_v(VNear::Off).near_wx(WxNear::Off))
        .diagonal(HelmholtzDiagonal::Off)
        .tune(|t| {
            t.diagonal_tolerance(DiagonalTolerance::Fmm)
                .pruning(Pruning::Off)
                .degree_rule(DegreeRule::CH4_8B)
                .auto_plane_wave(scenario.k.0 != 0.0)
                .points_per_thread(PointsPerThread::Off)
                .work_per_thread(WorkPerThread::Off)
                .form_choice(FormChoice::Rules)
                .pruning_spacing(false)
                .wave_halving(false)
                .wave_floor(WaveFloor::Kept)
        })
}

/// The library's defaults with only the tree named (review 2026-12-08, T10; Helmholtz group H):
/// `HelmholtzFmmBuilder::new` with the scenario's wavenumber and degrees, its charges and gradients
/// (the problem) and the unit cube as the domain; every setting the library's.
pub fn shipped_builder(scenario: &Scenario) -> HelmholtzFmmBuilder {
    let k = Wavenumber::new(scenario.k.0, scenario.k.1).unwrap();
    HelmholtzFmmBuilder::new(k, scenario.degrees.clone())
        .charges(scenario.charges)
        .gradients(scenario.gradients)
        .domain(PhysicalBox::new([0.0, 0.0, 0.0, 1.0, 1.0, 1.0]))
}

/// Builds and evaluates; panics on an error.
pub fn run<'o>(
    builder: &HelmholtzFmmBuilder,
    inputs: &Inputs,
    kind: ChargeKind,
    comm: &'o SimpleCommunicator,
) -> (HelmholtzFmm<'o, f64>, Output<f64>) {
    let mut fmm = builder
        .build(&inputs.sources, &inputs.targets, comm)
        .unwrap_or_else(|error| panic!("rank {}: the build: {error}", comm.rank()));
    let output = fmm
        .evaluate(&inputs.charges(kind))
        .unwrap_or_else(|error| panic!("rank {}: the evaluation: {error}", comm.rank()));
    (fmm, output)
}

/// [`run`] in the scalar `T` (Helmholtz CH7.7): the charges rounded once to `T`, the output
/// widened to f64 (exactly, so two widened outputs are the same bits where the `T` outputs are).
pub fn run_in<'o, T: SimdScalar + Equivalence + Default>(
    builder: &HelmholtzFmmBuilder,
    inputs: &Inputs,
    kind: ChargeKind,
    comm: &'o SimpleCommunicator,
) -> (HelmholtzFmm<'o, T>, Output<f64>) {
    let rounded: Vec<(Vec<T>, Vec<T>)> = inputs
        .charges
        .iter()
        .map(|(re, im)| {
            let round = |v: &[f64]| v.iter().map(|&x| T::from_f64(x)).collect::<Vec<T>>();
            (round(re), round(im))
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
    (fmm, output.map(|v: T| v.to_f64()))
}

/// The relative L2 errors of φ and ∇φ of vector v of `output` against the direct sum over
/// every rank's sources, at this rank's targets, summed over every rank.
pub fn errors(
    scenario: &Scenario,
    inputs: &Inputs,
    output: &Output<f64>,
    v: usize,
    comm: &SimpleCommunicator,
) -> (f64, f64) {
    let k = C::new(scenario.k.0, scenario.k.1);
    let (all_sources, _) = union_points(&inputs.sources, comm);
    let (re, im) = &inputs.charges[v];
    let (re, _) = union(re, comm);
    let (im, _) = union(im, comm);
    let charges: Vec<C> = re.iter().zip(&im).map(|(&r, &i)| C::new(r, i)).collect();
    let n = inputs.targets.len();
    let zero = C::new(0.0, 0.0);
    let mut phi = vec![zero; n];
    let mut grad = vec![[zero; 3]; n];
    p2p::direct_sum(
        k,
        &all_sources,
        &charges,
        &inputs.targets,
        &mut phi,
        Some(&mut grad),
    );
    let scale = 1.0 / (4.0 * PI);
    let potential = output.potential_of(v);
    let at = |planes: &[f64], i| planes[i];
    let mut sums = [0.0f64; 4];
    for i in 0..n {
        let got = C::new(potential.re[i], potential.im.map_or(0.0, |im| at(im, i)));
        let want = phi[i] * scale;
        sums[0] += (got - want).norm_sqr();
        sums[1] += want.norm_sqr();
        if let Some(g) = output.gradient_of(v) {
            for a in 0..3 {
                let got = C::new(g.re[i][a], g.im.map_or(0.0, |im| im[i][a]));
                let want = grad[i][a] * scale;
                sums[2] += (got - want).norm_sqr();
                sums[3] += want.norm_sqr();
            }
        }
    }
    let sums = sums.map(|s| global_sum(s, comm));
    let gradient = if scenario.gradients {
        (sums[2] / sums[3]).sqrt()
    } else {
        0.0
    };
    ((sums[0] / sums[1]).sqrt(), gradient)
}

/// On several ranks, the one-rank FMM of `builder` over the union of every rank's inputs
/// in rank order, built by every rank on `self_comm` (so that a failure there fails every
/// rank), whose output at each rank's targets must equal `output` bit for bit.
pub fn check_one_rank(
    what: &str,
    builder: &HelmholtzFmmBuilder,
    inputs: &Inputs,
    kind: ChargeKind,
    output: &Output<f64>,
    comm: &SimpleCommunicator,
) {
    check_one_rank_in::<f64>(what, builder, inputs, kind, output, comm);
}

/// [`check_one_rank`] of an FMM in `T` (Helmholtz CH7.7), `output` widened to f64 ([`run_in`]).
pub fn check_one_rank_in<T: SimdScalar + Equivalence + Default>(
    what: &str,
    builder: &HelmholtzFmmBuilder,
    inputs: &Inputs,
    kind: ChargeKind,
    output: &Output<f64>,
    comm: &SimpleCommunicator,
) {
    if comm.size() == 1 {
        return;
    }
    let (sources, _) = union_points(&inputs.sources, comm);
    let (targets, first) = union_points(&inputs.targets, comm);
    let charges: Vec<(Vec<f64>, Vec<f64>)> = inputs
        .charges
        .iter()
        .map(|(re, im)| (union(re, comm).0, union(im, comm).0))
        .collect();
    let union_inputs = Inputs {
        sources,
        targets,
        charges,
    };
    // Every rank builds the reference, so that a failure there fails every rank.
    let one = SimpleCommunicator::self_comm();
    let (fmm, all) = run_in::<T>(&builder.clone().threads(1), &union_inputs, kind, &one);
    let reference = bits(&all);
    let n = union_inputs.targets.len();
    let columns = fmm.densities().output_columns();
    let gradients = output.gradient.is_some();
    // This rank's targets of every column, φ then ∇φ.
    let local = inputs.targets.len();
    let (phi, grad) = reference.split_at(columns * n);
    let mut want = Vec::new();
    for column in 0..columns {
        want.extend_from_slice(&phi[column * n + first..column * n + first + local]);
    }
    if gradients {
        for column in 0..columns {
            let at = 3 * (column * n + first);
            want.extend_from_slice(&grad[at..at + 3 * local]);
        }
    }
    let same = bits(output) == want;
    if !same {
        eprintln!(
            "rank {}: {what}: differs from the one-rank FMM",
            comm.rank()
        );
    }
    assert!(
        everywhere(same, comm),
        "{what}: not the one-rank FMM over the union in rank order, bit for bit"
    );
}

/// The relative L2 differences of φ and of ∇φ of `a` from `b` over every rank's targets.
pub fn difference(a: &Output<f64>, b: &Output<f64>, comm: &SimpleCommunicator) -> (f64, f64) {
    let sums = |x: &[f64], y: &[f64]| -> [f64; 2] {
        let d = x.iter().zip(y).map(|(u, w)| (u - w) * (u - w)).sum();
        [d, y.iter().map(|w| w * w).sum()]
    };
    let relative = |[d, n]: [f64; 2]| {
        let [d, n] = [d, n].map(|s| global_sum(s, comm));
        if n == 0.0 { d.sqrt() } else { (d / n).sqrt() }
    };
    let phi = relative(sums(&a.potential, &b.potential));
    let grad = match (&a.gradient, &b.gradient) {
        (Some(x), Some(y)) => relative(sums(x.as_flattened(), y.as_flattened())),
        _ => 0.0,
    };
    (phi, grad)
}

/// Costs under which RCR beats the form and the form the waves (the diagonal pair dear, the
/// waves dearer).
pub const FREE_RCR: DiagonalCosts = DiagonalCosts {
    pair: [1e9, 1e9],
    rotation: [0.0, 0.0],
    ..FREE_DIAGONAL
};

/// Costs under which the diagonal form beats every other M2L wherever a class passes.
pub const FREE_DIAGONAL: DiagonalCosts = DiagonalCosts {
    s2f: [0.0, 0.0],
    f2r: [0.0, 0.0],
    pair: [0.0, 0.0],
    rotation: [1.0, 1.0],
    plane_wave: [1e12, 1e12],
};

/// The errors of the V pairs' near rule may be this many times the rule off's (Helmholtz
/// CH4.0d2; the near rule's bound of Phase 6 T12, `NEAR_ERROR_BOUND` of `tests/mpi_exec/`):
/// a converted pair is exact, but the truncation errors of pairs may cancel.
pub const NEAR_ERROR_BOUND: f64 = 1.1;

/// The scenario of [`check_empty_boxes`] whose leaves the leaf rule fills with empty boxes:
/// points on a sphere at kD = 30, leaves on level 3 or finer, about three quarters of
/// level 3 empty.
pub fn sphere_scenario() -> Scenario {
    Scenario {
        name: "sphere, kD = 30, ε = 1e-3, complex charges, gradients",
        layout: Layout::Sphere,
        n: (1000, None),
        k: (30.0, 0.0),
        degrees: Degrees::Tolerance(1e-3),
        bound: ERROR_FACTOR * 1e-3,
        charges: ChargeKind::Complex,
        gradients: true,
        debug: true,
        empty_rank0: false,
    }
}

/// Yukawa's scenarios (Helmholtz CH2.1b): the Laplace limit at κD = 0.01 with degree 8, κD = 1
/// with real charges and rank 0 empty, and κD = 30 on the clusters with complex charges and
/// separate targets.
pub fn yukawa_scenarios() -> Vec<Scenario> {
    vec![
        Scenario {
            name: "Yukawa, cube, κD = 1, ε = 1e-3, real charges, gradients, rank 0 empty",
            layout: Layout::Cube,
            n: (1000, None),
            k: (0.0, 1.0),
            degrees: Degrees::Tolerance(1e-3),
            bound: ERROR_FACTOR * 1e-3,
            charges: ChargeKind::Real,
            gradients: true,
            debug: true,
            empty_rank0: true,
        },
        Scenario {
            name: "Yukawa, clusters, κD = 30, ε = 1e-6, complex charges, separate targets",
            layout: Layout::Clusters,
            n: (1000, Some(700)),
            k: (0.0, 30.0),
            degrees: Degrees::Tolerance(1e-6),
            bound: ERROR_FACTOR * 1e-6,
            charges: ChargeKind::Complex,
            gradients: false,
            debug: true,
            empty_rank0: false,
        },
        Scenario {
            name: "Yukawa, cube, κD = 0.01, p = 8, real charges, gradients",
            layout: Layout::Cube,
            // Leaves on level 3, so that Dense's finest level has V pairs.
            n: (4000, None),
            k: (0.0, 0.01),
            degrees: Degrees::PerLevel(vec![8; 17]),
            bound: P8_BOUND,
            charges: ChargeKind::Real,
            gradients: true,
            debug: true,
            empty_rank0: false,
        },
    ]
}

/// The scenario of `helmholtz_fmm.rs`'s `check_work_cut`: half the points uniform, half in a small cube in the first
/// box of level 3 (`Layout::CubeAndBlob`), so that the rank whose blocks cover the blob holds the
/// deep leaves and the cut by points leaves the ranks' work uneven.
pub fn blob_scenario() -> Scenario {
    Scenario {
        name: "cube and blob, kD = 20, ε = 1e-3, complex charges, gradients",
        layout: Layout::CubeAndBlob,
        n: (3000, None),
        k: (20.0, 0.0),
        degrees: Degrees::Tolerance(1e-3),
        bound: ERROR_FACTOR * 1e-3,
        charges: ChargeKind::Complex,
        gradients: true,
        debug: true,
        empty_rank0: false,
    }
}

/// The scenarios, small trees (a few thousand points, at most 32 per leaf).
pub fn scenarios() -> Vec<Scenario> {
    vec![
        Scenario {
            name: "cube, kD = 20 + 2i, ε = 1e-3, complex charges, gradients, rank 0 empty",
            layout: Layout::Cube,
            n: (1000, None),
            k: (20.0, 2.0),
            degrees: Degrees::Tolerance(1e-3),
            bound: ERROR_FACTOR * 1e-3,
            charges: ChargeKind::Complex,
            gradients: true,
            debug: true,
            empty_rank0: true,
        },
        Scenario {
            name: "cube, kD = 1, ε = 1e-3, complex charges, gradients",
            layout: Layout::Cube,
            n: (1500, None),
            k: (1.0, 0.0),
            degrees: Degrees::Tolerance(1e-3),
            bound: ERROR_FACTOR * 1e-3,
            charges: ChargeKind::Complex,
            gradients: true,
            debug: true,
            empty_rank0: false,
        },
        Scenario {
            name: "clusters, kD = 20, p = 8, real charges, separate targets",
            layout: Layout::Clusters,
            n: (1000, Some(700)),
            k: (20.0, 0.0),
            degrees: Degrees::PerLevel(vec![8; 17]),
            bound: P8_BOUND,
            charges: ChargeKind::Real,
            gradients: false,
            debug: true,
            empty_rank0: false,
        },
        Scenario {
            name: "cube, kD = 20 + 2i, p = 8, complex charges, gradients",
            layout: Layout::Cube,
            n: (1500, None),
            k: (20.0, 2.0),
            degrees: Degrees::PerLevel(vec![8; 17]),
            bound: P8_BOUND,
            charges: ChargeKind::Complex,
            gradients: true,
            debug: true,
            empty_rank0: false,
        },
        Scenario {
            name: "cube, kD = 20, ε = 1e-6, complex charges, gradients",
            layout: Layout::Cube,
            n: (2000, None),
            k: (20.0, 0.0),
            degrees: Degrees::Tolerance(1e-6),
            bound: ERROR_FACTOR * 1e-6,
            charges: ChargeKind::Complex,
            gradients: true,
            debug: false,
            empty_rank0: false,
        },
        Scenario {
            name: "clusters, kD = 100, ε = 1e-6, complex charges",
            layout: Layout::Clusters,
            n: (3000, None),
            k: (100.0, 0.0),
            degrees: Degrees::Tolerance(1e-6),
            bound: ERROR_FACTOR * 1e-6,
            charges: ChargeKind::Complex,
            gradients: false,
            debug: false,
            empty_rank0: false,
        },
    ]
}

/// The scenarios of [`check_resolving_degree`], at ε = 10⁻⁷ and 10⁻⁸: the clusters at
/// kD = 1 (their deep levels at κ_l ≤ 0.08) and the cube at complex kD = 20 + 2i.
pub fn resolving_scenarios() -> Vec<Scenario> {
    let mut list = Vec::new();
    for epsilon in [1e-7, 1e-8] {
        list.push(Scenario {
            name: if epsilon == 1e-7 {
                "clusters, kD = 1, ε = 1e-7, complex charges"
            } else {
                "clusters, kD = 1, ε = 1e-8, complex charges"
            },
            layout: Layout::Clusters,
            n: (1000, None),
            k: (1.0, 0.0),
            degrees: Degrees::Tolerance(epsilon),
            bound: ERROR_FACTOR * epsilon,
            charges: ChargeKind::Complex,
            gradients: false,
            debug: true,
            empty_rank0: false,
        });
        list.push(Scenario {
            name: if epsilon == 1e-7 {
                "cube, kD = 20 + 2i, ε = 1e-7, real charges, gradients"
            } else {
                "cube, kD = 20 + 2i, ε = 1e-8, real charges, gradients"
            },
            layout: Layout::Cube,
            n: (800, None),
            k: (20.0, 2.0),
            degrees: Degrees::Tolerance(epsilon),
            bound: ERROR_FACTOR * epsilon,
            charges: ChargeKind::Real,
            gradients: true,
            debug: true,
            empty_rank0: false,
        });
    }
    list
}

/// The times of the level calls of `kind` in `fmm`'s last evaluation on this rank, one entry
/// per level of the tree (`HelmholtzFmm::kind_timings`, Helmholtz CHA.7c), or every entry of
/// `KindTime::levels` if a level beyond the tree has a time, so that a check of the length
/// fails.
pub fn level_times(fmm: &HelmholtzFmm<'_, f64>, kind: OperatorKind) -> Vec<Duration> {
    let levels = fmm.kind_timings().get(kind).levels;
    let n = fmm.nlevels().min(levels.len());
    let within = levels[n..].iter().all(Duration::is_zero);
    levels[..if within { n } else { levels.len() }].to_vec()
}
