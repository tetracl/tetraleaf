//! The Helmholtz FMM (Helmholtz CH3.1b; docs/design/helmholtz-fmm-proposal.md §6.1–§6.3;
//! CONVENTIONS §3.15): [`HelmholtzFmmBuilder`] and [`HelmholtzFmm`], for real and complex
//! k and Yukawa (Helmholtz CH2.1b) with real and complex charges and dipoles, on any number of
//! ranks, with the M2L of each level that [`HelmholtzM2l`] chooses (by default
//! [`HelmholtzM2l::Auto`]: the exponential M2L, Batched or RCR per level, and the diagonal form
//! on the high-frequency levels where [`HelmholtzDiagonal`] takes it).
//!
//! # Build
//!
//! [`HelmholtzFmmBuilder::build`] runs the point pipeline that [`Fmm`](crate::fmm::Fmm)
//! runs (the crate-private `pipeline` module; the `fmm` module documentation, "Build" and
//! "Several ranks"), with the Helmholtz operator in place of Laplace's:
//!
//! 1. the settings, finite points and the supplied domain, agreed on every rank (Yukawa,
//!    Re k = 0, runs every M2L setting; Helmholtz CH2.1d2);
//! 2. whether any rank has a point; then the thread pool, its threads capped by the most points
//!    one rank passes (Helmholtz CH4.7a; `HelmholtzTuning::points_per_thread`), which changes no
//!    bit; under a work cap (Helmholtz CH4.7b2d1; `HelmholtzTuning::work_per_thread`) a pool of the
//!    count the plan's modelled work gives replaces it after the operator's settings where the two
//!    counts differ by more than an eighth;
//! 3. the domain, the supplied one or the bounding box of every rank's points, with every
//!    point strictly inside it;
//! 4. the octree of every point, with the leaf rule (proposal §3.7):
//!    [`min_leaf_level`](super::rules::min_leaf_level) of k, the domain and c_leaf passed to
//!    `OctreeOptions::with_min_leaf_level`, so that no leaf holding a point is wider than
//!    c_leaf λ. Then, before any point moves, the steps Laplace's build runs (the crate-private
//!    `pipeline::cut_plan`, Helmholtz CHA.7e1): the octree's box index
//!    (`tetraleaf_plan::index::BoxIndex::of_octree`), the source and target points of every
//!    local leaf counted where they are (one all-to-all-v of counted keys), the degrees and the
//!    near rules' prices (step 7's first part), and the plan, built once on the index
//!    (`tetraleaf_plan::plan::Plan::with_rules_on`; Helmholtz CH4.0d1b), by default with the
//!    empty-box rule (Helmholtz CH4.0d1; `HelmholtzTuning::empty_boxes`): every box's
//!    subtree counts from those points per local leaf
//!    (`tetraleaf_plan::near::LeafCounts::exchange_with_boxes`), so that the plan leaves out the
//!    work of the boxes whose subtree holds no target or no source point
//!    (`tetraleaf_plan::empty`). Only exact zeros go: the output is the rule off's as values
//!    (−0 and +0 equal). A tree of at most two levels has no far field: it counts no box's
//!    subtree and prices no near rule (Helmholtz CH4.7b2d2). With `HelmholtzTuning::work_cut`
//!    on several ranks (Helmholtz
//!    CHA.7e2; off by default) the coarse blocks are then cut again by the modelled cost of their
//!    work (the cost model per level and kind of the operator's levels before its tables,
//!    [`HelmholtzOperator::planned_level_work`]), and where the cut moved blocks the plan is built
//!    again on it; only the owners change, never a bit of the output;
//! 5. and 6. every point to the rank that owns its leaf, routed on the plan's local leaves
//!    (every plan of the octree has the index's local leaves, so the routes hold for the plans
//!    built after), the leaf ranges, radii and the output order;
//! 7. the degree of every level ([`Degrees::resolve_levels`] under the rule's
//!    `for_outputs(gradients).for_leaves(tree)`, Helmholtz CH2.3h, CH2.3i, CH2.3k), the [`HelmholtzOperator`] with its
//!    tables, on the pool, and the evaluator, whose multipole exchange is routed by
//!    `HelmholtzTuning::multipole_routing` with the node of step 1's `split_shared`, as
//!    Laplace's (Helmholtz CHA.7b), and whose replicated top is capped at 1 GiB of all-gather
//!    buffers per node (`HelmholtzTuning::top_bytes`, Helmholtz CH8.1b, CH8.9), and
//!    whose multipole exchange holds one level's buffers at a time
//!    (`HelmholtzTuning::multipole_buffers`, Helmholtz CH8.8); the largest leaf is agreed on every rank, and so
//!    is the coarsest level holding an occupied leaf, from which `HelmholtzTuning::pruning`
//!    prunes the coarse levels of Yukawa and complex k (Helmholtz CH2.3a, CH5.1a,
//!    [`pruning`](super::pruning)).
//!    Under [`HelmholtzM2l::PlaneWave`]'s rule below ε = 10⁻⁶, and under the default
//!    [`HelmholtzM2l::Auto`] at 10⁻⁸ ≤ ε < 10⁻⁷, the operator raises the
//!    degree of each level with waves to the resolving degree (Helmholtz CH6.1g), and
//!    [`HelmholtzFmm::degrees`] reports the degrees it runs at. Under
//!    [`YukawaVPrice::Chosen`] (Helmholtz CH2.1d3c2) on Yukawa under Auto, before the tables,
//!    the operator's M2L per level on the plan's V lists prices the V rule
//!    ([`HelmholtzOperator::planned_m2l`]), and the plan is built again where a price changed.
//!    With [`GlobalAssignment::Assigned`] on several ranks (Helmholtz CH8.6b; `HelmholtzTuning::global_assignment`)
//!    the plan the evaluator runs is built once more with the assigned `Global` locals, each shared
//!    ancestor of level ≥ 2 formed by one sharer and copied to the others, after every choice made
//!    from the earlier plans (so those are [`GlobalAssignment::Shared`]'s and the output the same
//!    bit for bit);
//! 8. the leaf-scaled coordinates (CONVENTIONS §3.13).
//!
//! The steps are crate-private methods of the builder in the file `helmholtz/fmm/build.rs`
//! (Helmholtz CHA.7a2), which `build` runs in this order; each keeps its collectives in their
//! order on every rank.
//!
//! The degrees, the leaf level and the tables depend on k, the domain, ε and c_leaf only, and
//! the pruned levels on those, θ_D and the tree's coarsest occupied leaf level (proposal §2,
//! constraint 9), so every rank finds the same.
//!
//! # Evaluation
//!
//! [`HelmholtzFmm::evaluate`] takes the m charge vectors of the build
//! ([`Charges`], all real or all complex as [`HelmholtzFmmBuilder::charges`] says) at this
//! rank's sources, in the caller's order, and returns the [`Output`] at this rank's
//! targets, in the caller's order, in §3.15's split planes, 1/(4π) included. The leaf
//! chunks of [`Densities`] are §3.13 chunks of c m source and o_m output vectors (the
//! `densities` module, "The leaf chunks"), so the evaluation is `Fmm`'s with those as the
//! vectors: the c m columns (Re q⁰, Im q⁰, …) packed point-major and forwarded to their
//! owners, the charge load, the six blocking stages of the evaluator, the output pass with
//! Laplace's scales 4π r and 4π r², the backward move, and the columns unpacked into the
//! output's planes.
//!
//! # The device path
//!
//! [`HelmholtzFmmBuilder::backend`] (Helmholtz CH7.2a; feature `gpu`) runs the operators
//! through the device operator of `helmholtz::device` (feature `gpu`), f64 only, on CUDA: each
//! kind on the device where its kernel exists, every other kind by the host
//! operator on the same data (the fallback per level and kind). By default P2P, the leaf
//! operators P2M, L2P, M2P and P2L, M2M, L2L, and the M2L of RCR's, the matrix levels' (Batched
//! and Dense; Classes' stays on the host), the diagonal form's and the exponential M2L's levels
//! run on the device (each within its kernels' degree limit, the host operator above it),
//! within the bounds of the `helmholtz::device` module documentation
//! against the host path's output; the expansions stay resident on the device (CH7.8). With every kind on the host
//! ([`HelmholtzFmmBuilder::host_fallback`]) the output is the host path's bit for bit, on every
//! rank count. The evaluation then adds the
//! local source store's upload before the stages and the target output's download after them,
//! whose device error every rank agrees; the output pass is the host's.
//!
//! # Dipoles
//!
//! [`HelmholtzFmmBuilder::sources`] (Helmholtz CH9.0b1; Laplace's C6.4 interface, the `fmm`
//! module's "Dipoles") builds an FMM for point dipoles, or a charge and a dipole at every source
//! point ([`SourceType`]): a moment d ∈ ℂ³ at y gives the potential d · ∇_y G_k (CONVENTIONS §3.15,
//! "Dipole sources"; the double-layer kernel for d = μ n_y), and [`HelmholtzFmm::evaluate_sources`]
//! takes the strengths as a [`HelmholtzSources`] in the caller's source order, real or complex as
//! [`HelmholtzFmmBuilder::charges`] says for both. [`HelmholtzFmm::evaluate`] serves charges only
//! and is refused otherwise, as is a [`HelmholtzSources`] that does not fit the build, agreed on
//! every rank. The type is fixed at build because it sets the source chunks:
//! - **Moves.** The forward moves c (q + 3) values per source, packed point-major (the charge's
//!   columns, then the moment's), and each leaf's chunk takes its charges and then its moments in
//!   the leaf's units d̂ = d / r_s, one rounding in f64 and one to T, as Laplace's charge load
//!   (the `densities` module, "Dipoles"); the ghost exchange moves the chunks as they are.
//! - **Operators.** Only P2M, P2L and P2P change, each adding the dipole terms after the charge
//!   terms of a source leaf: P2M and P2L by the reference's dipole operators, P2P by
//!   `tetraleaf-simd`'s dipole kernels since Helmholtz CH9.0c2a (the reference's under
//!   `P2pChoice::Reference`; [`operator`](super::operator#dipoles)); the translations, M2L, M2P, L2P, the plan, the
//!   exchanges of expansions and the output pass are those of charges. The guarantees hold: the
//!   same bits at every thread count, and on P ranks the one-rank FMM's over the union.
//! - **Charges unchanged.** With [`SourceType::Charges`], the default, nothing changes:
//!   `evaluate_sources` of `HelmholtzSources::charges(c)` is `evaluate(&[c])` bit for bit.
//! - **One set.** Dipoles carry one set of strengths; with more than one vector `build` returns
//!   `SettingsError::SourcesWithVectors`.
//! - **Charges' rules.** The degree rule and pruning are those of charges (pruning's bound holds
//!   for dipoles: their kernel's ratio at w_l to w_leaf is at most the charges'), and the near
//!   rules price a dipole as a charge unless `HelmholtzTuning::dipole_prices` names another
//!   [`DipolePricing`]; dipoles meet ε on the W1 and W3 workloads (measured at
//!   Helmholtz CH9.0b2).
//!
//! # Tables per node
//!
//! Under `HelmholtzTuning::node_tables``(`[`NodeTables::PerNode`]`)` (Helmholtz CH8.0b;
//! `docs/design/node-tables.md`) the matrix M2L families' tables (Dense, Batched, Classes) are one
//! copy per node: step 7 splits the communicator by node, the node's first rank builds each family
//! and every rank of the node reads it from a window of MPI's shared memory
//! ([`HelmholtzOperator::build_tables_on_node`]). The values are the private build's, so the output
//! is bit for bit the one of [`NodeTables::PerRank`] with the same levels. The dense budget then
//! counts the node's one copy: a rank's budget is the smaller of
//! [`dense_budget`](HelmholtzFmmBuilder::dense_budget) and
//! `HelmholtzTuning::dense_node_budget`, not divided by the ranks per node,
//! so the levels no longer depend on them (the user, 2026-12-09, at CH8.0b's plan). The diagonal
//! form's tables (each level's transfer functions and conversions) are one copy per node too
//! (Helmholtz CH8.0c1), built by the node's ranks each a share (Helmholtz CH8.0c2b; the leader alone
//! under the doc-hidden measurement setting `diagonal_tables_by_leader`), and a level's conversions
//! are counted once per node in the form's scratch check, against the `HelmholtzTuning::diagonal_budget` undivided, the rest
//! of its scratch against the rank's share (the user, 2026-12-09, at CH8.0c1's plan: "Once per node
//! (Recommended)"). The diagonal form's source signatures are formed once per node too (Helmholtz
//! CH8.0c2a; `docs/design/node-tables.md` §7): each source with a diagonal pair on the node is
//! formed by one rank that holds it, assigned at build on the final plan, into a buffer every rank
//! of the node reads, and a level's conversions and the node's signatures count together against the
//! `diagonal_budget` undivided, the rank's own scratch against its share; every level call of a
//! level with the form is then collective over the node (two barriers). With a device backend the
//! signatures are each rank's instead (Helmholtz CH7.4b: no diagonal level call is a collective then).
//! The waves and RCR budgets
//! bound each rank's own buffers and stay divided. The RCR tables (M2M, L2L, the octant y-blocks,
//! the M2L coaxial tables and the stored M2L y-blocks) are one copy per node too (Helmholtz CH8.0c3),
//! built by the node's ranks each a share of their parts; the `block_budget` then bounds the node's
//! one copy of the stored M2L blocks (the same levels as per rank: it was never divided). The
//! exponential M2L's numerical tables are built by the leader and shared per node.
//! The block indices, scratch and wave buffers stay per rank.
//! Dropping the [`HelmholtzFmm`] is then collective over the node, on the thread that calls MPI,
//! and must come before the MPI universe's drop (`MPI_Finalize` with it alive aborts the process).
//!
//! The default is [`NodeTables::Auto`] (Helmholtz CH8.0d; the user, 2026-12-10, at its sign-off):
//! `PerNode` where a node holds more than one rank (the largest number of ranks on one node, agreed
//! in step 1, above 1), `PerRank` otherwise, the same on every rank. At 40 × 1 on Kathleen the node
//! then holds 0.35–0.52× the memory of private copies and evaluates W1 at kD = 100 and 500 in 0.58×
//! and 0.70× the time; at one rank per node `PerNode` held 1–2 % more than `PerRank`
//! (`tetraleaf-validate/results/helmholtz-ch8-0d.md`). So by default, on more than one rank per
//! node, the drop above is collective.
//!
//! # Determinism
//!
//! The level calls run target by target on the shared drivers, each target's
//! contributions in the order of its row, so the output is the same at every thread count
//! and, on P ranks, the one-rank FMM's over the union of the points in rank order, bit for
//! bit (proposal §2, constraint 2), as for `Fmm`.
//!
//! # P2P kernel
//!
//! [`HelmholtzFmmBuilder::p2p_kernel`] chooses the kernel of P2P ([`P2pChoice`], Helmholtz
//! CH3.4c): by default `tetraleaf_simd::P2pKernel::evaluate_helmholtz_many` (every charge vector
//! in one call, each the one-vector `evaluate_helmholtz`'s bits; Helmholtz CH9.2b) on the default
//! ISA of this machine, [`P2pChoice::Reference`] the trusted slower path
//! (`tetraleaf_ref::helmholtz::p2p::p2p`). The choice changes the output only in the last bits
//! (the kernel's accuracy contract, the [`operator`](super::operator) module documentation,
//! "P2P kernel"); on an operator built on its own, [`HelmholtzOperator::p2p_kernel`] gives the
//! kernel that runs. It also chooses P2M and L2P (Helmholtz CH4.9a2b and CH4.9b2): the batched kernels of
//! `tetraleaf_tables::helmholtz::leaf` under every ISA, the reference's per-point calls under
//! [`P2pChoice::Reference`] or with `HelmholtzTuning::reference_leaves` (the operator module
//! documentation, "Leaf kernels").
//!
//! Not in the Helmholtz FMM, which Laplace's `Fmm` has: the overlap of the exchanges with
//! the level calls (`FmmBuilder::overlap`), the on-disk table cache (`FmmBuilder::table_cache`;
//! the Helmholtz FMM's [`TableStores`] keep table parts in memory, shared by the builders that
//! clone them),
//! and the device path's autotuning (`FmmBuilder::tuning_cache`; the Helmholtz device path
//! takes Laplace's static rules).
//!
//! ```no_run
//! use mpi::traits::Communicator;
//! use tetraleaf_exec::helmholtz::{Charges, Degrees, HelmholtzFmmBuilder, Wavenumber};
//!
//! let universe = mpi::initialize().unwrap();
//! let world = universe.world();
//! let points: Vec<[f64; 3]> = (0..1000)
//!     .map(|i| {
//!         let t = i as f64 / 1000.0;
//!         [t, (7.0 * t).fract(), (13.0 * t).fract()]
//!     })
//!     .collect();
//! let k = Wavenumber::new(20.0, 0.0).unwrap();
//! let mut fmm = HelmholtzFmmBuilder::new(k, Degrees::Tolerance(1e-6))
//!     .gradients(true)
//!     .build::<f64, _>(&points, &points, &world)
//!     .unwrap();
//! let (re, im) = (vec![1.0; points.len()], vec![0.5; points.len()]);
//! let output = fmm.evaluate(&[Charges::Complex { re: &re, im: &im }]).unwrap();
//! let phi = output.potential_of(0);
//! println!("Re φ = {}, Im φ = {:?}", phi.re[0], phi.im.map(|im| im[0]));
//! ```

use std::marker::PhantomData;
use std::sync::Arc;
use std::time::{Duration, Instant};

use mpi::Threading;
use mpi::topology::SimpleCommunicator;
use mpi::traits::{CommunicatorCollectives, Equivalence};
use rayon::{ThreadPool, ThreadPoolBuilder};
use tetraleaf_octree::constants::DEEPEST_LEVEL;
use tetraleaf_octree::{Octree, PhysicalBox};
use tetraleaf_plan::evaluator::{Evaluator, ExchangeOptions};
pub use tetraleaf_plan::exchange::{MultipoleBuffers, TOP_MAX_BOXES, TopCap};
use tetraleaf_plan::operator::{FmmSizes, PerPair};
use tetraleaf_plan::plan::Plan;
use tetraleaf_tables::helmholtz::DEFAULT_BLOCK_BUDGET;
use tetraleaf_tables::helmholtz::diagonal::DEFAULT_SIGNATURE_NODE_BUDGET;
use tetraleaf_tables::helmholtz::store::{TableBuild, TableStore};
use thiserror::Error;

use super::machine::Machine;
use super::operator::FormsWeighed;
use super::rules::{DEFAULT_DENSE_BUDGET, DEFAULT_DIAGONAL_BUILD, DEFAULT_DIAGONAL_DAMPING};
use super::{
    BatchedRows, ChargeKind, Charges, DampingFactor, DegreeError, DegreeRule, Degrees, Densities,
    DensityError, DiagonalCosts, DiagonalTolerance, HelmholtzDiagonal, HelmholtzM2l,
    HelmholtzOperator, HelmholtzPhiStep, LevelShape, M2lOverride, NodeTables, OperatorError,
    Output, OverrideError, PlaneWavePrecision, PlaneWaveRaise, PlaneWaveSplit, Pruning,
    PruningError, RcrSplit, Regime, TableTimings, TransferBuild, Wavenumber, YukawaM2lCosts,
};
use super::{HelmholtzSources, SourceType, TreeShape, WaveFloor};
use crate::cost::{self, LevelCounts};
use crate::fmm::{
    self, Backend, ExchangeTraffic, FmmError, KindTiming, KindTimings, MultipoleRouting,
    OperatorKind, Placement, SettingsError, WORK_CUT_MIN_GAIN,
};
use crate::geometry::Domain;
use crate::kinds::{Timed, TimedCalls, operator_enum};
use crate::operator::{MulAdd, P2pChoice, SimdScalar};
use crate::pipeline::{
    self, OtherRank, PointCounts, Points, agree, gather_output, load_source_charges, pack_charges,
    unpack_output_many,
};
use crate::threading::REQUIRED_MPI_THREADING;

pub use crate::cost::helmholtz::{
    BUILD_LOAD_NEON, BUILD_LOAD_X86, DIPOLE_PRICES_AVX2, DIPOLE_PRICES_NEON, DIPOLE_PRICES_X86,
    DipolePrices, HELMHOLTZ_COST_CONSTANTS, HELMHOLTZ_COSTS_AVX2, HELMHOLTZ_COSTS_NEON,
    HELMHOLTZ_COSTS_X86, HelmholtzCosts, LevelCosts, LevelM2l, LevelWork, TABLE_BUILD_COSTS_NEON,
    TABLE_BUILD_COSTS_X86, TableBuildCosts, V_COSTS_NEON, V_COSTS_X86, V_P2P_POTENTIAL_SHARE,
    VCosts, WX_COSTS_NEON, WX_COSTS_X86, WxCosts, YUKAWA_COSTS_AVX2, YUKAWA_COSTS_NEON,
    YUKAWA_COSTS_X86, YUKAWA_DIPOLE_PRICES_AVX2, YUKAWA_DIPOLE_PRICES_NEON,
    YUKAWA_DIPOLE_PRICES_X86, YUKAWA_V_COSTS_NEON, YUKAWA_V_COSTS_X86, YUKAWA_WX_COSTS_NEON,
    YUKAWA_WX_COSTS_X86, build_load_factor, dipole_prices_for, helmholtz_costs,
    helmholtz_costs_for, raised_crossover, table_build_costs, v_after_plan_crossover, v_costs,
    v_costs_for, v_crossover, wx_costs, wx_costs_for, wx_crossovers, yukawa_raised_crossover,
};

mod build;
mod report;

use build::{HelmholtzPlan, Tree};
pub use report::HelmholtzReport;

/// The deepest level of a Morton key, 16 (CONVENTIONS §3.12).
const DEEPEST: usize = DEEPEST_LEVEL as usize;

/// The default maximum leaf width in wavelengths of `HelmholtzTuning::c_leaf`, 4: two levels
/// coarser than D11's [`D11_C_LEAF`](super::rules::D11_C_LEAF) where the leaf rule binds. A leaf of c_leaf
/// λ has
/// k a ≤ 5.4 c_leaf, so at every c_leaf ≥ 1 leaves lie on levels of k a ≥ 2.8, the diagonal form's
/// range, whatever their M2L (the form, RCR, the plane waves or none); the leaf operators do not
/// depend on the regime. 4 builds and evaluates faster than 2, within ε, mostly where 2 leaves an
/// under-resolved problem with leaves of a few points (measured at Helmholtz CH4.3e,
/// tetraleaf-validate/results/helmholtz-ch4-3e.md). The P2P's phase
/// reaches Re(k) r ≤ 22 c_leaf, 44 c_leaf with converted V pairs (176 at 4, within the sine and
/// cosine's tested 2¹⁰), and the leaves' x = Re(k) a ≤ 5.4 c_leaf (21.8).
pub const DEFAULT_C_LEAF: f64 = 4.0;

/// The smallest tolerance of an f32 FMM (Helmholtz CH7.7; decision D3's floor, proposal §6.5):
/// [`HelmholtzFmmBuilder::build`] refuses a smaller one in f32
/// ([`HelmholtzFmmError::F32Tolerance`]). Measured on W1 at 3·10⁴ points (real k at kD 10, 100 and
/// 500, complex k at 100 + i and 100 + 10i, Yukawa at κD 1 and 30, the constant density at the
/// high-frequency and complex corners): every case within ε at 10⁻³ and 10⁻⁴, φ and ∇φ at the
/// samples (f32's errors 0.99–1.05× f64's on real k and Yukawa at κD = 1, up to 12× under complex k,
/// where f32's own floor, about 6·10⁻⁷ in φ and 1.5·10⁻⁵ in ∇φ at the constant density, lies above
/// f64's error); at 10⁻⁵ the constant density under complex k misses (∇φ 1.4·10⁻⁵), at 10⁻⁶ Yukawa's
/// degrees leave f32's range
/// (tetraleaf-validate/results/helmholtz-ch7-7.md). Degrees named per level have no tolerance
/// and are checked by the range alone.
pub const F32_MIN_TOLERANCE: f64 = 1e-4;

/// The points per leaf of [`HelmholtzFmmBuilder`] when it names none: 256 on x86 (`isa`
/// AVX-512, AVX2 or scalar); on NEON 128 at a tolerance of at least 10⁻⁷ or named degrees, 256
/// below. Each is the fastest build plus one evaluation under the W and X rule and the V rule
/// of the cost model ([`WxNear::CostModel`], [`VNear::CostModel`]) on its machine class
/// (measured at Helmholtz CH4.0d3, tetraleaf-validate/results/helmholtz-ch4-0d3.md). It
/// reads the tolerance and the ISA only (constraint 9), not the multipole planes;
/// [`P2pChoice::Reference`] takes the scalar kernel's class, x86's. Laplace's rule is
/// [`crate::fmm::default_max_points_per_leaf`].
///
/// ```
/// use tetraleaf_exec::helmholtz::rules::default_max_points_per_leaf;
/// use tetraleaf_exec::operator::Isa;
///
/// assert_eq!(default_max_points_per_leaf(Some(1e-6), Isa::Avx512), 256);
/// assert_eq!(default_max_points_per_leaf(Some(1e-6), Isa::Neon), 128);
/// assert_eq!(default_max_points_per_leaf(Some(1e-8), Isa::Neon), 256);
/// assert_eq!(default_max_points_per_leaf(None, Isa::Neon), 128);
/// ```
pub fn default_max_points_per_leaf(tolerance: Option<f64>, machine: impl Into<Machine>) -> usize {
    let [coarse, fine] = super::machine::MachineClass::of(machine)
        .constants()
        .points_per_leaf;
    match tolerance {
        Some(epsilon) if epsilon < 1e-7 => fine,
        _ => coarse,
    }
}

/// The default bytes per node of the exponential M2L's waves buffer, 8 GiB
/// (`HelmholtzTuning::plane_wave_budget`; Helmholtz CH6.2a).
pub const DEFAULT_PLANE_WAVE_NODE_BUDGET: usize = 8 << 30;

/// The default bytes per node of the Rotation M2L's contributions by pairs, 1 GiB
/// (`HelmholtzTuning::rcr_budget`; Helmholtz CH4.0i): on one rank per node level 2 of
/// W1 at kD = 500 (about 3,000 pairs of 279 KB at p = 131) in one chunk.
pub const DEFAULT_RCR_NODE_BUDGET: usize = 1 << 30;

/// The default bytes per node of the dense, class and batched M2L tables, 8 GiB
/// (`HelmholtzTuning::dense_node_budget`; Helmholtz CH4.0, proposal §2, constraint 7):
/// each rank's budget is the smaller of [`HelmholtzFmmBuilder::dense_budget`] and this over
/// the ranks per node, or under [`NodeTables::PerNode`] (Helmholtz CH8.0b) and this, undivided.
pub const DEFAULT_DENSE_NODE_BUDGET: usize = 8 << 30;

/// The degrees of the m* table that `build` agrees over the ranks (Helmholtz CH4.0): 0 to
/// 64; a degree above it takes 64 columns, which no level reaches.
const MAX_TERM_DEGREE: usize = 64;

/// Why a Helmholtz FMM was not built or not evaluated.
#[derive(Debug, Error)]
pub enum HelmholtzFmmError {
    /// A step that the Helmholtz FMM shares with `Fmm` failed: the settings, the points,
    /// the domain, the plan, the redistribution, the evaluator or the thread pool.
    #[error(transparent)]
    Build(FmmError),
    /// c_leaf is not positive and finite.
    #[error("c_leaf must be positive and finite, got {0}")]
    LeafWidth(f64),
    /// The degrees could not be resolved.
    #[error("the degrees: {0}")]
    Degree(#[from] DegreeError),
    /// The operator refused its inputs.
    #[error("the operator: {0}")]
    Operator(#[from] OperatorError),
    /// The charges of an evaluation do not fit the build.
    #[error("the charges: {0}")]
    Charges(#[from] DensityError),
    /// A named V crossover ([`VNear::Crossover`]) is negative or not a number.
    #[error("the V crossover must be at least 0, got {0}")]
    VCrossover(f64),
    /// A named W or X crossover ([`WxNear::Crossovers`]) is negative or not a number.
    #[error("the W and X crossovers must be at least 0, got {0} and {1}")]
    WxCrossover(f64, f64),
    /// An M2L override is refused (`HelmholtzTuning::m2l_overrides`).
    #[error("the M2L overrides: {0}")]
    M2lOverride(#[from] OverrideError),
    /// The pruning threshold is refused (`HelmholtzTuning::pruning`).
    #[error("the pruning: {0}")]
    Pruning(#[from] PruningError),
    /// The input is invalid on another rank.
    #[error("the input is invalid on another rank")]
    OtherRank,
    /// The ranks differ in `HelmholtzTuning::node_tables` (Helmholtz CH8.0b), which every rank
    /// must set alike, or under `NodeTables::PerNode` in the settings that decide the signatures per
    /// node (Helmholtz CH8.0c2a: `signatures_per_rank`, `pair_calls`, the `diagonal_budget`) or the
    /// diagonal tables' fill (Helmholtz CH8.0c2b: `diagonal_tables_by_leader`): returned on every rank.
    #[error(
        "the tables per node differ over the ranks: set node_tables (and under PerNode \
         signatures_per_rank, pair_calls, diagonal_budget and diagonal_tables_by_leader) alike on \
         every rank"
    )]
    NodeTables,
    /// The ranks differ in whether [`HelmholtzFmmBuilder::backend`] is a device (Helmholtz
    /// CH7.2a), which adds collectives to the build and to every evaluation: returned on every
    /// rank, in step 2.
    #[error("the backend differs over the ranks: set backend alike on every rank")]
    BackendDiffers,
    /// `HelmholtzTuning::pair_calls` with a device backend (Helmholtz CH7.2a): the pair
    /// bodies are a measurement setting of the host path. Agreed in step 1.
    #[error("pair_calls is a setting of the host path, not of a device backend")]
    DevicePairCalls,
    /// The ranks differ in `HelmholtzTuning::global_assignment` (Helmholtz CH8.6b), which
    /// adds collectives to the build and to every evaluation: returned on every rank, in step 2.
    #[error(
        "the global assignment differs over the ranks: set global_assignment alike on every rank"
    )]
    GlobalAssignment,
    /// A tolerance below [`F32_MIN_TOLERANCE`] for an f32 FMM (Helmholtz CH7.7): f32 meets it on
    /// no measured regime alike. Agreed in step 1.
    #[error("an f32 FMM takes a tolerance of at least {F32_MIN_TOLERANCE:e}, got {0:e}")]
    F32Tolerance(f64),
}

/// Which V pairs between two leaves the plan makes near pairs (Helmholtz CH4.0d2;
/// `HelmholtzTuning::near_v`; `tetraleaf_plan::near::NearRule::with_v_pairs`): a V pair
/// (t, s) of two leaves converts where n_s n_t, the source points of s times the target
/// points of t, is below the crossover; its M2L is replaced by the exact P2P. On a level
/// whose M2L is the exponential one the decision is per parent P and source s instead
/// (merge and shift serves s to every child of P whose V list holds it, so a pair alone
/// would be counted twice): every such child converts if all of them are leaves and
/// n_s n_P is below the crossover times their number (n_P the target points under P;
/// Helmholtz CH4.0d2's plan, "Group per (parent, source)").
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub enum VNear {
    /// No V pair converts (the rule off).
    Off,
    /// The pairs with n_s n_t below this crossover on every level, for the measurements;
    /// `f64::INFINITY` converts every V pair between leaves.
    Crossover(f64),
    /// The crossover of each level from the cost model ([`v_crossover`]): the thread time a
    /// V pair's M2L takes on the level, under the cheapest M2L the setting may run there,
    /// over the P2P's per interaction, from the [`VCosts`] of the machine class and k's kind
    /// ([`v_costs_for`]; Yukawa has its own). The default, the builder's and the enum's.
    #[default]
    CostModel,
}

impl std::fmt::Display for VNear {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Off => write!(f, "off"),
            Self::Crossover(n) => write!(f, "{n}"),
            Self::CostModel => write!(f, "cost"),
        }
    }
}

/// Whether the V rule of [`VNear::CostModel`] is decided again after the plan (Helmholtz
/// CH4.3b2b, CH4.3b2d; `HelmholtzTuning::v_after_plan`), on the levels whose waves run at
/// a raised degree p_w: after the operator's choice each such level that keeps its waves (and
/// whose first plan still holds a V pair between two leaves, on some rank) gets the waves' level
/// cost over its pairs as its crossover ([`v_after_plan_crossover`]) where that is higher, and
/// the plan is built once more if any crossover rose: it converts the first plan's pairs and
/// those the higher crossover adds, per (parent, source), so its V lists are within the first
/// plan's and the operator's M2L per level and buffers hold. Opt-in: the trusted measure of
/// [`VRaisedPrice::PerBox`] (under [`VRaisedPrice::PerPair`]), a test setting.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum VAfterPlan {
    /// The plan of the crossovers priced before it (the default).
    #[default]
    Off,
    /// The levels that keep the waves at a raised degree (p_w above the degree given;
    /// Helmholtz CH4.3b2d): the waves' level cost over the level's pairs. The trusted measure
    /// of [`VRaisedPrice::PerBox`].
    RaisedLevels,
}

impl std::fmt::Display for VAfterPlan {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Off => write!(f, "off"),
            Self::RaisedLevels => write!(f, "raised"),
        }
    }
}

/// How [`VNear::CostModel`] prices a V pair before the plan on a level whose exponential M2L
/// runs at a raised degree p_w above the degree given (ε < 10⁻⁶, CH6.1g's resolving degree; on
/// Yukawa the level's tolerance below 10⁻⁶, Helmholtz CH2.1d2b; Helmholtz CH4.3b2d; `HelmholtzTuning::v_raised_price`). Every other level keeps
/// CH4.0d2's crossover.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum VRaisedPrice {
    /// The waves' per-pair constant at p_w, [`VCosts::plane_wave`] b (p_w + 1)² (CH4.0d2's).
    /// A test setting: with [`VAfterPlan::RaisedLevels`] the trusted measure of
    /// [`PerBox`](Self::PerBox).
    PerPair,
    /// The higher of that and the waves' cost per box with a V row at p_w
    /// ([`DiagonalCosts::plane_wave`]) over the V entries per leaf that the per-pair price
    /// leaves ([`raised_crossover`]), the leaves and entries counted from the octree's keys
    /// and the point counts before the plan: on a sparse
    /// raised level the waves cost per box, so a pair saves more than the constant says
    /// (CH4.3b2b's report §6). Where the level's boxes with a V row are leaves this is the
    /// crossover that [`VAfterPlan::RaisedLevels`] finds after a first plan, in one plan. The
    /// default (measured at Helmholtz CH4.3b2d, tetraleaf-validate/results/helmholtz-ch4-3b2d.md).
    #[default]
    PerBox,
}

/// How the near rules and the cost model price dipole sources (Helmholtz CH9.0c2b;
/// `HelmholtzTuning::dipole_prices`): every price of [`VCosts`], [`WxCosts`] and
/// [`HelmholtzCosts`] was measured with charges.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub enum DipolePricing {
    /// The machine class's measured [`DipolePrices`] for k's kind ([`dipole_prices_for`]).
    /// Opt-in: no class's evaluations were faster with them (Helmholtz CH9.0c2b's A/B,
    /// tetraleaf-validate/results/helmholtz-ch9-0c2b.md).
    Measured,
    /// Every source point priced as one charge, whatever the source type: the default, kept by
    /// Helmholtz CH9.0c2b's A/B.
    #[default]
    Charges,
    /// These ratios.
    Named(DipolePrices),
}

impl std::fmt::Display for DipolePricing {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Measured => write!(f, "measured"),
            Self::Charges => write!(f, "charges"),
            Self::Named(p) => write!(
                f,
                "named ({}, {}, {}, {})",
                p.p2p, p.p2p_potential, p.p2m, p.p2l
            ),
        }
    }
}

impl std::fmt::Display for VRaisedPrice {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::PerPair => write!(f, "pair"),
            Self::PerBox => write!(f, "box"),
        }
    }
}

/// How [`VNear::CostModel`] prices the V pairs on Yukawa under [`HelmholtzM2l::Auto`]
/// (Helmholtz CH2.1d3c2; `HelmholtzTuning::yukawa_v_price`). Auto on Yukawa chooses each
/// level's M2L after the plan, from its V lists: Batched or Rotation by the columns per table
/// read (CH2.1d3a), and on a wave candidate the waves or that M2L by `YukawaM2lCosts`
/// (CH2.1d3b). Real and complex k, the named M2L settings and the other [`VNear`] ignore it.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum YukawaVPrice {
    /// Before the plan, each level by the cheapest M2L Auto may run there: Batched's pair to its
    /// crossover degree, Rotation's above; a wave candidate as the Batched rule's M2L, grouped
    /// per (parent, source) (CH2.1d3b's and CH2.1d3c1's; the default).
    #[default]
    Before,
    /// By the M2L the operator runs: the first plan as [`Before`](Self::Before); its V lists
    /// give the operator's choice per level ([`HelmholtzOperator::planned_m2l`]); each level is
    /// then priced as the setting that runs its M2L prices it (the waves as under
    /// [`HelmholtzM2l::PlaneWave`], per pair at their degree p_w, per box on a raised level by
    /// [`VRaisedPrice`], grouped per (parent, source); Batched's and Rotation's pair at the
    /// degree given, per pair), and where a level's price or grouping changed the plan is built
    /// again before the operator, which keeps the first plan's choice (its level and diagonal
    /// shapes) and sizes its buffers from the second plan
    /// (its time in [`HelmholtzBuildTimings::replan`]).
    /// A measurement setting, the oracle of [`Predicted`](Self::Predicted) (Helmholtz CH2.1d3c3).
    Chosen,
    /// [`Chosen`](Self::Chosen)'s pricing in one plan (Helmholtz CH2.1d3c3): before the plan, every
    /// computed box's V rows at [`Before`](Self::Before)'s rule counted from the octree's keys and the
    /// point counts (the first plan's shapes, summed over the ranks), the operator's choice per level
    /// predicted on them ([`HelmholtzOperator::planned_m2l`] of an operator holding those shapes),
    /// and the plan built once, priced by that choice as `Chosen` prices its second plan. The
    /// operator keeps the predicted shapes, so it runs the choice priced; its buffers take the
    /// plan's counts. Where the counts are the first plan's, the plan and the output are `Chosen`'s
    /// bit for bit; the choice the plan's own shapes would give is compared with the prediction
    /// (`HelmholtzReport::yukawa_predicted_differs`).
    Predicted,
}

impl std::fmt::Display for YukawaVPrice {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Before => write!(f, "before"),
            Self::Chosen => write!(f, "chosen"),
            Self::Predicted => write!(f, "predicted"),
        }
    }
}

/// The V lists of a level's leaves as counted before the plan (Helmholtz CH4.3b2d,
/// [`VRaisedPrice::PerBox`]), summed over the ranks: the leaves (each counted by the rank
/// that holds it as a local leaf) with a V entry left, and those entries, by the per-key
/// rule of `tetraleaf_plan::interaction_manager` less what the empty-box rule leaves out and
/// the pairs between leaves that the V rule converts at the per-pair crossover: the leaves'
/// V rows of that rule's plan.
///
/// Doc-hidden with its one source, `HelmholtzReport::raised_v_shapes` (Helmholtz CHA.5h).
#[doc(hidden)]
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct LeafVShape {
    /// The leaves with a V entry.
    pub leaves: u64,
    /// Their V entries.
    pub pairs: u64,
}

/// Which W and X pairs between two leaves the plan makes near pairs (Helmholtz CH4.0d3;
/// `HelmholtzTuning::near_wx`; `tetraleaf_plan::near::NearRule`, Laplace's mechanism of
/// Phase 6 T12): a W pair (a leaf t and a finer leaf s of its W list) converts where s holds
/// fewer source points than the crossover of s's level, its M2P at t's points replaced by
/// the exact P2P; an X pair (a leaf t and a coarser leaf s of its X list) where t holds fewer
/// target points than the crossover of t's level, its P2L from s's points replaced by the
/// P2P. Interior W entries never convert. Each target point's work is then n_s P2P
/// interactions in place of one M2P (or each source point's n_t in place of one P2L).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub enum WxNear {
    /// No W or X pair converts (the rule off).
    Off,
    /// The W pairs whose finer leaf holds fewer than `w` source points and the X pairs whose
    /// finer leaf holds fewer than `x` target points, on every level, for the measurements;
    /// `f64::INFINITY` converts every one.
    Crossovers {
        /// The crossover of the W pairs, in source points.
        w: f64,
        /// The crossover of the X pairs, in target points.
        x: f64,
    },
    /// The crossovers of each level from the cost model ([`wx_crossovers`]): the thread time
    /// of an M2P (P2L) per point at the finer leaf's degree over the P2P's per interaction,
    /// from the [`WxCosts`] and [`VCosts`] of the machine class and k's kind ([`wx_costs_for`],
    /// [`v_costs_for`]; Yukawa has its own). The default, the builder's and the enum's.
    #[default]
    CostModel,
}

impl std::fmt::Display for WxNear {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Off => write!(f, "off"),
            Self::Crossovers { w, x } => write!(f, "w{w}x{x}"),
            Self::CostModel => write!(f, "cost"),
        }
    }
}

impl From<FmmError> for HelmholtzFmmError {
    /// [`FmmError::OtherRank`] as [`HelmholtzFmmError::OtherRank`], the rest as
    /// [`HelmholtzFmmError::Build`].
    fn from(error: FmmError) -> Self {
        match error {
            FmmError::OtherRank => Self::OtherRank,
            error => Self::Build(error),
        }
    }
}

/// One store of the RCR tables' and the diagonal form's parts per precision (Helmholtz CH2.2a,
/// CH2.2b2;
/// [`HelmholtzFmmBuilder::table_store`]), a handle that builders share by cloning it.
#[derive(Clone, Debug)]
pub struct TableStores {
    f32: Arc<TableStore<f32>>,
    f64: Arc<TableStore<f64>>,
}

impl PartialEq for TableStores {
    /// The same stores (one handle cloned from the other), not stores of equal content.
    fn eq(&self, other: &Self) -> bool {
        Arc::ptr_eq(&self.f32, &other.f32) && Arc::ptr_eq(&self.f64, &other.f64)
    }
}

impl TableStores {
    /// Two empty stores, each of at most `cap` bytes after a build
    /// (`tetraleaf_tables::helmholtz::store`, "Memory and eviction").
    pub fn new(cap: usize) -> Self {
        Self {
            f32: Arc::new(TableStore::new(cap)),
            f64: Arc::new(TableStore::new(cap)),
        }
    }

    /// Two empty stores without a cap.
    pub fn unbounded() -> Self {
        Self::new(usize::MAX)
    }

    /// The store of the precision T.
    pub fn of<T: SimdScalar>(&self) -> &Arc<TableStore<T>> {
        match crate::precision::of::<T>() {
            crate::precision::Width::F32 => crate::precision::cast_ref(&self.f32),
            crate::precision::Width::F64 => crate::precision::cast_ref(&self.f64),
        }
    }
}

/// The settings of a Helmholtz FMM ([module documentation](self)): the user's, those that
/// describe the problem (k, the degrees, the charges and sources, the vectors, the gradients, the
/// domain and the tree's leaves), the resources (the threads, the backend and its host fallback,
/// the table store, the dense budget, the φ step) and the M2L the user picks (`m2l`, `diagonal`,
/// the P2P kernel). The measurement, oracle and test settings, the H8 settings and the switches of
/// the signed-off rules are the hidden `HelmholtzTuning`'s, reached through `tune` (Helmholtz
/// CHA.5c); the library's defaults need none of them.
#[derive(Clone, Debug)]
pub struct HelmholtzFmmBuilder {
    k: Wavenumber,
    degrees: Degrees,
    charges: ChargeKind,
    vectors: usize,
    /// Charges, dipoles or both (Helmholtz CH9.0b1).
    sources: SourceType,
    gradients: bool,
    threads: usize,
    domain: Option<[f64; 6]>,
    max_points_per_leaf: Option<usize>,
    max_level: usize,
    m2l: HelmholtzM2l,
    dense_budget: usize,
    diagonal: HelmholtzDiagonal,
    phi_step: HelmholtzPhiStep,
    p2p: P2pChoice,
    table_stores: Option<TableStores>,
    /// Where the operators run (Helmholtz CH7.2a).
    backend: Backend,
    /// The kinds a device backend runs on the host fallback (Helmholtz CH7.2c).
    host_fallback: Vec<OperatorKind>,
    /// The measurement, oracle and rule settings (Helmholtz CHA.5c; `HelmholtzTuning`).
    tuning: HelmholtzTuning,
}

impl HelmholtzFmmBuilder {
    /// The settings for wavenumber `k` with the degrees `degrees`: complex charges, one
    /// vector, potentials only, one thread, the domain from the points,
    /// [`default_max_points_per_leaf`] points per leaf, leaves down to level 16, the
    /// default block budget of the M2L y-blocks, M2L by the rule per level
    /// [`HelmholtzM2l::Auto`] within [`DEFAULT_DENSE_BUDGET`] per rank and
    /// [`DEFAULT_DENSE_NODE_BUDGET`] per node, the exponential M2L's waves
    /// within [`DEFAULT_PLANE_WAVE_NODE_BUDGET`] per node, the Rotation M2L by pairs on levels
    /// of high degree ([`RcrSplit::Auto`]) within [`DEFAULT_RCR_NODE_BUDGET`] per node, the
    /// diagonal M2L by its time rule on the high-frequency levels
    /// ([`HelmholtzDiagonal::Auto`]; its scratch within
    /// [`DEFAULT_SIGNATURE_NODE_BUDGET`] per node, its transfer functions by
    /// [`DEFAULT_DIAGONAL_BUILD`], its costs those of the P2P kernel's machine class), the
    /// leaf width [`DEFAULT_C_LEAF`],
    /// the P2P kernel of [`P2pChoice::Auto`], the empty-box rule and the V, W and X pairs
    /// near pairs by the cost model (a V pair on a level of raised waves priced per box,
    /// [`VRaisedPrice::PerBox`]), the cut by points without the work-weighted cut
    /// (`HelmholtzTuning::work_cut`, Helmholtz CHA.7e2), and the shared ancestors' locals each
    /// formed by one sharer ([`GlobalAssignment::Assigned`], Helmholtz CH8.6b). Of these, the
    /// settings that are not the user's are the hidden `HelmholtzTuning`'s defaults (Helmholtz
    /// CHA.5c), changed only through `tune` and `tuning`.
    pub fn new(k: Wavenumber, degrees: Degrees) -> Self {
        Self {
            k,
            degrees,
            charges: ChargeKind::Complex,
            vectors: 1,
            sources: SourceType::Charges,
            gradients: false,
            threads: 1,
            domain: None,
            max_points_per_leaf: None,
            max_level: DEEPEST,
            m2l: HelmholtzM2l::Auto,
            dense_budget: DEFAULT_DENSE_BUDGET,
            diagonal: HelmholtzDiagonal::Auto,
            phi_step: HelmholtzPhiStep::Product,
            p2p: P2pChoice::Auto,
            table_stores: None,
            backend: Backend::Host,
            host_fallback: Vec::new(),
            tuning: HelmholtzTuning::default(),
        }
    }

    /// Sets the settings that are not the user's (Helmholtz CHA.5c; `HelmholtzTuning`): `f`
    /// takes the builder's tuning and returns it changed, as in `builder.tune(|t| t.c_leaf(3.0))`.
    /// For the measurements, the oracles and the tests; the library's defaults need none of it.
    #[doc(hidden)]
    pub fn tune(mut self, f: impl FnOnce(HelmholtzTuning) -> HelmholtzTuning) -> Self {
        self.tuning = f(self.tuning);
        self
    }

    /// Replaces the settings that are not the user's with `tuning` (Helmholtz CHA.5c; what earlier
    /// calls of [`tune`](Self::tune) set goes).
    #[doc(hidden)]
    pub fn tuning(mut self, tuning: HelmholtzTuning) -> Self {
        self.tuning = tuning;
        self
    }

    /// Real or complex charges (CONVENTIONS §3.15's real-charge flag; default complex), and
    /// with dipoles ([`sources`](Self::sources)) real or complex moments: the flag is the
    /// strengths', moments' and charges' alike (§3.15, "Storage").
    pub fn charges(mut self, charges: ChargeKind) -> Self {
        self.charges = charges;
        self
    }

    /// The sources of every evaluation (Helmholtz CH9.0b1; [module
    /// documentation](self#dipoles)): charges (the default), point dipoles, or a charge and a
    /// dipole at every source point, as Laplace's [`FmmBuilder::sources`](crate::fmm::FmmBuilder::sources).
    /// With dipoles [`HelmholtzFmm::evaluate_sources`] takes the strengths, one set: with more
    /// than one vector [`build`](Self::build) returns `SettingsError::SourcesWithVectors`.
    pub fn sources(mut self, sources: SourceType) -> Self {
        self.sources = sources;
        self
    }

    /// The number m ≥ 1 of charge vectors of every evaluation (default 1). Vector v of the
    /// output is the one-vector FMM's of vector v, bit for bit.
    pub fn vectors(mut self, vectors: usize) -> Self {
        self.vectors = vectors;
        self
    }

    /// Whether the output holds the gradients (default no).
    pub fn gradients(mut self, gradients: bool) -> Self {
        self.gradients = gradients;
        self
    }

    /// The threads of the level calls, the charge load and the output pass, at most (default 1).
    /// The output is the same at every thread count. With more than one, MPI must provide
    /// at least `Threading::Funneled`. The pool takes fewer where the points are few
    /// (Helmholtz CH4.7a; [`rules::capped_threads`](super::rules::capped_threads),
    /// `HelmholtzTuning::points_per_thread`) or, under a work cap, where the planned work is small
    /// (Helmholtz CH4.7b2d1; [`rules::work_capped_threads`](super::rules::work_capped_threads),
    /// `HelmholtzTuning::work_per_thread`); `HelmholtzFmm::report`'s `threads` gives the count built.
    pub fn threads(mut self, threads: usize) -> Self {
        self.threads = threads;
        self
    }

    /// The domain `[x_min, y_min, z_min, x_max, y_max, z_max]`, a cube that holds every
    /// point strictly inside, the same on every rank (default: the bounding box of every
    /// rank's points).
    pub fn domain(mut self, domain: PhysicalBox) -> Self {
        self.domain = Some(domain.coordinates());
        self
    }

    /// The octree's refinement target, points per leaf (default
    /// [`default_max_points_per_leaf`] of the tolerance and the P2P kernel's ISA, agreed over
    /// the ranks). The leaf rule
    /// refines further where k needs it. [`HelmholtzFmm::max_points_per_leaf`] reports the
    /// target used.
    pub fn max_points_per_leaf(mut self, max_points_per_leaf: usize) -> Self {
        self.max_points_per_leaf = Some(max_points_per_leaf);
        self
    }

    /// The deepest leaf level, at most 16 (default 16).
    pub fn max_level(mut self, max_level: usize) -> Self {
        self.max_level = max_level;
        self
    }

    /// The M2L of the levels (default [`HelmholtzM2l::Auto`], Helmholtz CH3.2d; the operator
    /// module documentation, "M2L"). Under
    /// [`HelmholtzM2l::Dense`], [`HelmholtzM2l::Classes`], [`HelmholtzM2l::Batched`] and
    /// [`HelmholtzM2l::Auto`] the output agrees with Rotation's to rounding, not bit for bit
    /// (Auto's is Rotation's bit for bit on the levels it leaves to Rotation, and its levels
    /// with waves, by default, approximate M2L as PlaneWave's do); Batched's is
    /// Dense's bit for bit with real multipoles (real k, real charges). Under
    /// [`HelmholtzM2l::PlaneWave`] (opt-in) the levels with waves approximate M2L within their
    /// quadrature's error (`HelmholtzTuning::plane_wave_precision`); f64 only
    /// (untested in f32, not refused).
    pub fn m2l(mut self, choice: HelmholtzM2l) -> Self {
        self.m2l = choice;
        self
    }

    /// The bytes of the dense M2L tables of each rank under [`HelmholtzM2l::Dense`] and
    /// [`HelmholtzM2l::Batched`] (the same tables in split planes), and of the class tables
    /// with their transforms under [`HelmholtzM2l::Classes`] (default
    /// [`DEFAULT_DENSE_BUDGET`]), at most the node budget's share
    /// (`HelmholtzTuning::dense_node_budget`), or under [`NodeTables::PerNode`] the
    /// node's one copy at most the node budget (Helmholtz CH8.0b): the levels that fit, from the
    /// finest level up, run the setting, the others RCR.
    pub fn dense_budget(mut self, bytes: usize) -> Self {
        self.dense_budget = bytes;
        self
    }

    /// The near rules' cost models this builder applies on `isa`'s class (Helmholtz CH9.0c2b): the
    /// named `HelmholtzTuning::v_costs` and `HelmholtzTuning::wx_costs` or the class's for k's kind
    /// ([`v_costs_for`], [`wx_costs_for`]), scaled for the sources by the dipoles' prices
    /// (`HelmholtzTuning::dipole_prices`). The build agrees what it derives from them over the
    /// ranks.
    pub fn priced_near_costs(&self, machine: impl Into<Machine>) -> (VCosts, WxCosts) {
        let isa = machine.into();
        let v = self
            .tuning
            .v_costs
            .unwrap_or_else(|| v_costs_for(self.k.kind(), isa));
        let wx = self
            .tuning
            .wx_costs
            .unwrap_or_else(|| wx_costs_for(self.k.kind(), isa));
        match self.resolved_dipole_prices(isa) {
            Some(prices) => (
                prices.v_costs(v, self.sources),
                prices.wx_costs(wx, self.sources),
            ),
            None => (v, wx),
        }
    }

    /// The cost model's constants this builder applies on `isa`'s class (Helmholtz CH9.0c2b): the
    /// named `HelmholtzTuning::cost_model` or the class's for k's kind ([`helmholtz_costs_for`], Yukawa's
    /// own since Helmholtz CHA.7d4), scaled for the
    /// sources by the dipoles' prices; the weights of the work-weighted cut and of the assigned
    /// `Global` locals.
    pub fn priced_cost_model(&self, machine: impl Into<Machine>) -> HelmholtzCosts {
        let isa = machine.into();
        let costs = self
            .tuning
            .cost_model
            .unwrap_or_else(|| helmholtz_costs_for(isa, self.k.kind()));
        match self.resolved_dipole_prices(isa) {
            Some(prices) => prices.helmholtz_costs(costs, self.sources, self.gradients),
            None => costs,
        }
    }

    /// The [`DipolePrices`] this builder applies on `isa`'s class, `None` where it prices every
    /// source point as a charge (charges alone, or [`DipolePricing::Charges`]).
    pub(super) fn resolved_dipole_prices(&self, isa: Machine) -> Option<DipolePrices> {
        if self.sources == SourceType::Charges {
            return None;
        }
        match self.tuning.dipole_pricing {
            DipolePricing::Charges => None,
            DipolePricing::Measured => Some(dipole_prices_for(self.k.kind(), isa)),
            DipolePricing::Named(prices) => Some(prices),
        }
    }

    /// The diagonal M2L of the high-frequency levels (default [`HelmholtzDiagonal::Auto`],
    /// measured at Helmholtz CH4.3b2c; Helmholtz CH4.2b1;
    /// `HelmholtzOperator::with_diagonal`): on the levels whose M2L is RCR's, each offset class
    /// with E(l, c) ≤ θ ε on the diagonal form, RCR on the others. [`HelmholtzDiagonal::Rule`]
    /// reads the tolerance of [`Degrees::Tolerance`] (no level with named degrees);
    /// [`HelmholtzDiagonal::Auto`] (Helmholtz CH4.3b1) too, and takes a level only where the time
    /// rule's model puts it below the M2L the level would run otherwise, RCR's or, under
    /// [`HelmholtzM2l::Auto`], the exponential M2L's at the level's resolving degree
    /// (`HelmholtzTuning::diagonal_costs`), so with named degrees the default takes no
    /// level either. The output is deterministic, and on P ranks the one-rank FMM's bit for bit
    /// where every level runs the same M2L: the form's scratch budget is per node over the ranks
    /// per node (`HelmholtzTuning::diagonal_budget`), so where it binds the levels that
    /// take the form depend on the ranks per node (under [`NodeTables::PerNode`] through the
    /// sources' signatures alone, the conversions counted once per node; Helmholtz CH8.0c1). Under
    /// the default the
    /// levels also depend on the machine class of the costs, as Batched's crossover and the near
    /// rules' do.
    ///
    /// # Panics
    ///
    /// If [`HelmholtzDiagonal::Tolerance`] names ε ≤ 0 or NaN.
    pub fn diagonal(mut self, choice: HelmholtzDiagonal) -> Self {
        if let HelmholtzDiagonal::Tolerance(epsilon) = choice {
            assert!(
                epsilon > 0.0,
                "the diagonal form's tolerance {epsilon} is not positive"
            );
        }
        self.diagonal = choice;
        self
    }

    /// Whether the diagonal form's source signatures are formed once per node: under
    /// [`NodeTables::PerNode`] (the resolved `node_tables`, Helmholtz CH8.0d) with level calls (not
    /// `HelmholtzTuning::pair_calls`) on the host backend, unless
    /// `HelmholtzTuning::signatures_per_rank`. With a device backend every rank forms its
    /// own (Helmholtz CH7.4b; the user at CH7.4a, 2026-12-15: "Per rank on device (Recommended)"):
    /// the device's diagonal level calls hold no collective over the node, and the host-fallback
    /// ones form theirs per rank too, the outputs the per-node signatures' bits.
    /// The backend whose machine class chooses the class-read constants (Helmholtz CH7.9;
    /// `helmholtz::machine`): the FMM's backend, but the host's where every kind runs on the host
    /// fallback (`host_fallback` naming all of `OperatorKind::ALL`), so that such a build makes the
    /// host FMM's choices and gives its output bit for bit on every host ISA (the group B fix: on
    /// x86 CUDA's class, NEON's table, chose other M2L forms than the host's).
    pub(super) fn machine_backend(&self) -> Backend {
        let every_kind_on_the_host = OperatorKind::ALL
            .iter()
            .all(|kind| self.host_fallback.contains(kind));
        if every_kind_on_the_host {
            Backend::Host
        } else {
            self.tuning.machine_class_backend.unwrap_or(self.backend)
        }
    }

    pub(super) fn signatures_per_node(&self, node_tables: NodeTables) -> bool {
        node_tables == NodeTables::PerNode
            && !self.tuning.pair_calls
            && !self.tuning.signatures_per_rank
            && self.backend == Backend::Host
    }

    /// The φ step of the diagonal form's conversions (default [`HelmholtzPhiStep::Product`];
    /// Helmholtz CH4.6a1, CH4.6b; `HelmholtzOperator::with_phi_step`): the product, or with the
    /// feature `rustfft` rustfft's FFT per box and ring, or with the feature `fftw` FFTW's per
    /// box, the product to rounding. At build every rank's fingerprint of each diagonal level's φ
    /// step (the back end's version, the architecture, N_φ and the precision; rustfft's CPU
    /// features; FFTW's plans' own fingerprints) is agreed (all-reduce min and max), and where
    /// they differ every rank runs that level's product, so the output on P ranks stays the
    /// one-rank FMM's bit for bit (constraints 2 and 9); `HelmholtzOperator::phi_step_on` reports
    /// what each level runs. The time rule's costs are the product's.
    ///
    /// > **Warning: FFTW is licensed under the GNU General Public License (version 2 or later).**
    /// > The optional `fftw` feature links FFTW and the GPL-licensed fftw-sys bindings through
    /// > RLST. tetraleaf itself is licensed MIT OR
    /// > Apache-2.0, but a program built with this feature links a GPL-licensed library, and
    /// > distributing such a program is subject to the terms of the GPL unless you hold a non-free
    /// > FFTW licence from MIT's Technology Licensing Office. Cargo enables a feature for the whole
    /// > build when any crate in the dependency graph requests it, so check your graph (for
    /// > example with `cargo tree -e features`). The feature is off by default; without it the
    /// > library uses its own transforms. This note is not legal advice; check the licences that
    /// > apply to your use.
    pub fn phi_step(mut self, step: HelmholtzPhiStep) -> Self {
        self.phi_step = step;
        self
    }

    /// The P2P kernel (default [`P2pChoice::Auto`]; the module documentation, "P2P
    /// kernel"). [`build`](Self::build) refuses [`P2pChoice::Isa`] with an ISA this machine
    /// cannot run, [`SettingsError::P2pIsaUnavailable`]; the check is local, and agreed by
    /// every rank, the others returning [`HelmholtzFmmError::OtherRank`].
    pub fn p2p_kernel(mut self, choice: P2pChoice) -> Self {
        self.p2p = choice;
        self
    }

    /// Builds the RCR tables, the diagonal form's and the M2L families' (Dense, Classes, Batched,
    /// the exponential M2L) in `stores`' store of the FMM's precision (Helmholtz CH2.2a, CH2.2b2,
    /// CH2.2b3a; default none: every part built for this FMM alone).
    /// Builders that share the stores share the parts of their levels (`tetraleaf_tables::helmholtz::store`): an FMM at the same k on
    /// the same domain, or at k doubled, takes from the store every level it shares with an
    /// earlier one. The output is the one without a store, bit for bit; what the store gave shows
    /// only as a shorter [`tables`](HelmholtzBuildTimings::tables) step of
    /// [`HelmholtzFmm::build_timings`]. The stores are in memory, in one process: each rank has
    /// its own.
    pub fn table_store(mut self, stores: TableStores) -> Self {
        self.table_stores = Some(stores);
        self
    }

    /// Where the operators run (Helmholtz CH7.2a; default [`Backend::Host`]): the host path,
    /// or the device path of `helmholtz::device` on CUDA ([`Backend::Cuda`]) and Metal
    /// ([`Backend::Metal`]), behind their features: f64 and f32 on CUDA, f32 on Metal (Helmholtz
    /// CH7.7; f64 only on CUDA before it), f32 within [`F32_MIN_TOLERANCE`] as on the host.
    /// [`build`](Self::build) refuses f64 on Metal (`SettingsError::PrecisionUnsupported`, as
    /// Laplace's), a backend not compiled in or without a device
    /// (`SettingsError::BackendNotCompiled`, `SettingsError::NoDevice`) and
    /// `HelmholtzTuning::pair_calls` with a device ([`HelmholtzFmmError::DevicePairCalls`]),
    /// agreed on every rank in step 1. P2P (Helmholtz CH7.2c), the leaf operators P2M, L2P,
    /// M2P and P2L (CH7.3d) and the translations M2M, L2L and M2L (CH7.1b; M2L on the levels
    /// whose M2L is Rotation's, the others' on the host per level) run on the device; with every
    /// kind on the host ([`host_fallback`](Self::host_fallback)) the output is the host path's
    /// bit for bit (the machine class then the host's too).
    pub fn backend(mut self, backend: Backend) -> Self {
        self.backend = backend;
        self
    }

    /// Runs these operator kinds on the host fallback even with a device backend (Helmholtz
    /// CH7.2c; Laplace's `FmmBuilder::host_fallback`): a test aid. Every kind has a device kernel
    /// (P2P CH7.2c; P2M, L2P, M2P, P2L CH7.3d; M2M, L2L, M2L CH7.1b); with all eight named every
    /// kind runs on the host, and the output is the host path's bit for bit: the class-read
    /// constants are then the host's machine class's, not the device's (Helmholtz CH7.9). Set it
    /// alike on every rank. Ignored by [`Backend::Host`].
    pub fn host_fallback(mut self, kinds: impl IntoIterator<Item = OperatorKind>) -> Self {
        self.host_fallback = kinds.into_iter().collect();
        self
    }

    /// The settings' own errors, checked on every rank before any collective.
    fn check_settings(&self) -> Result<(), HelmholtzFmmError> {
        let settings = if self.max_level > DEEPEST {
            Some(SettingsError::MaxLevelTooDeep {
                max_level: self.max_level,
            })
        } else if self.max_points_per_leaf == Some(0) {
            Some(SettingsError::ZeroPointsPerLeaf)
        } else if self.threads == 0 {
            Some(SettingsError::ZeroThreads)
        } else if self.vectors == 0 {
            Some(SettingsError::ZeroVectors)
        } else if self.vectors > 1 && self.sources != SourceType::Charges {
            Some(SettingsError::SourcesWithVectors {
                sources: self.sources,
                vectors: self.vectors,
            })
        } else if let Err(error) = self.p2p.resolve() {
            Some(SettingsError::P2pIsaUnavailable { isa: error.isa })
        } else {
            None
        };
        if let Some(error) = settings {
            return Err(FmmError::InvalidSettings(error).into());
        }
        if !(self.tuning.c_leaf > 0.0 && self.tuning.c_leaf.is_finite()) {
            return Err(HelmholtzFmmError::LeafWidth(self.tuning.c_leaf));
        }
        if let VNear::Crossover(n) = self.tuning.near_v
            && (n.is_nan() || n < 0.0)
        {
            return Err(HelmholtzFmmError::VCrossover(n));
        }
        if let WxNear::Crossovers { w, x } = self.tuning.near_wx
            && (w.is_nan() || w < 0.0 || x.is_nan() || x < 0.0)
        {
            return Err(HelmholtzFmmError::WxCrossover(w, x));
        }
        M2lOverride::check(&self.tuning.m2l_overrides)?;
        self.tuning.pruning.check()?;
        if let Degrees::Tolerance(_) = self.degrees {
            // The tolerance's own check; the levels come with the plan.
            self.degrees.resolve(&self.k, &unit_domain(), 0)?;
        }
        Ok(())
    }

    /// In f32, a tolerance of at least [`F32_MIN_TOLERANCE`] (Helmholtz CH7.7); f64 and degrees
    /// named per level pass.
    fn check_precision<T: 'static>(&self) -> Result<(), HelmholtzFmmError> {
        match self.degrees {
            Degrees::Tolerance(epsilon)
                if crate::precision::of::<T>() == crate::precision::Width::F32
                    && epsilon < F32_MIN_TOLERANCE =>
            {
                Err(HelmholtzFmmError::F32Tolerance(epsilon))
            }
            _ => Ok(()),
        }
    }

    /// With more than one thread asked for: checks that MPI provides `provided` ≥
    /// [`REQUIRED_MPI_THREADING`] (on the threads asked for, whatever the cap leaves; Helmholtz
    /// CH4.7a).
    fn check_threading(&self, provided: Threading) -> Result<(), FmmError> {
        if self.threads > 1 && provided < REQUIRED_MPI_THREADING {
            return Err(FmmError::MpiThreading {
                required: REQUIRED_MPI_THREADING,
                provided,
            });
        }
        Ok(())
    }

    /// The pool of `threads` threads, none for one.
    fn pool(threads: usize) -> Result<Option<Arc<ThreadPool>>, FmmError> {
        if threads == 1 {
            return Ok(None);
        }
        ThreadPoolBuilder::new()
            .num_threads(threads)
            .thread_name(|i| format!("tetraleaf-exec-helmholtz-{i}"))
            .build()
            .map(|pool| Some(Arc::new(pool)))
            .map_err(|error| FmmError::ThreadPool(error.to_string()))
    }

    /// Builds the FMM of `sources` and `targets`, in the caller's order ([module
    /// documentation](self#build)). The two sets may overlap or coincide; a rank may pass
    /// no points.
    ///
    /// # Collective operation
    ///
    /// Every rank of `comm` must call it, with the same settings. Under [`NodeTables::PerNode`],
    /// which the default [`NodeTables::Auto`] takes where a node holds more than one rank, the
    /// returned FMM's drop is collective over the node too: drop it on every rank at the same point,
    /// on the thread that calls MPI, before the MPI universe (module documentation, "Tables per
    /// node").
    ///
    /// # Errors
    ///
    /// The settings' errors ([`HelmholtzFmmError::LeafWidth`], [`HelmholtzFmmError::Degree`],
    /// [`HelmholtzFmmError::Build`] with a `SettingsError`), a point that is not finite or
    /// outside the supplied domain, no point on any rank, the errors of the shared
    /// steps, and a tree whose RCR tables would leave f64's range at its degrees
    /// ([`HelmholtzFmmError::Operator`] with [`OperatorError::Range`], refused before any table
    /// is built; [`HelmholtzOperator::check_range`], Helmholtz CH2.3b); the rank that found an
    /// input error returns it, the others [`HelmholtzFmmError::OtherRank`].
    pub fn build<'o, T, C>(
        &self,
        sources: &[[f64; 3]],
        targets: &[[f64; 3]],
        comm: &'o C,
    ) -> Result<HelmholtzFmm<'o, T, C>, HelmholtzFmmError>
    where
        T: SimdScalar + Equivalence + Default,
        C: CommunicatorCollectives,
    {
        // The steps are in `build.rs` (Helmholtz CHA.7a2), in this order; each keeps its
        // collectives in their order on every rank.
        let mut timings = HelmholtzBuildTimings::default();
        let mut clock = Instant::now();
        // Steps 1 and 2: the settings, the points' checks and the supplied domain agreed; the
        // node; whether there are points at all.
        let mut agreed = self.agree_settings::<T, C>(sources, targets, comm)?;
        timings.settings = lap(&mut clock);
        // The pool, its threads capped by the points step 2 agreed (Helmholtz CH4.7a).
        self.agreed_pool(&mut agreed, comm)?;
        timings.pool = lap(&mut clock);

        // Step 3: the domain, and every point strictly inside it.
        let (coordinates, domain) = pipeline::domain(sources, targets, agreed.supplied, comm)?;
        timings.domain = lap(&mut clock);

        // Step 4: the octree with the leaf rule.
        let (keys, tree) = self.tree(&coordinates, &domain, agreed.max_points_per_leaf, comm);
        timings.octree = lap(&mut clock);

        // Step 7 before the points move (Helmholtz CHA.7e1, the steps Laplace's build runs,
        // `pipeline::cut_plan`): the points per leaf counted where they are, the degrees and the
        // M2L's agreed settings, the near rules' prices, and the plan, once, on the octree's
        // index (Helmholtz CH4.0d1b, CH4.0d2).
        let densities =
            Densities::new(self.k.kind(), self.charges, self.vectors).with_sources(self.sources);
        let mut counts = PointCounts::new((&keys, sources.len()), agreed.pool.as_deref());
        let mut planner = HelmholtzPlan::<T> {
            builder: self,
            agreed: &agreed,
            densities: &densities,
            domain: &domain,
            rules: None,
            counts_time: Duration::ZERO,
            plan_time: Duration::ZERO,
            prediction: None,
            precision: PhantomData,
        };
        let Tree { leaf_level, octree } = tree;
        // The work-weighted cut on several ranks (Helmholtz CHA.7e2): the weights from the first
        // plan, the blocks cut again, and the plan again where they moved.
        let work_cut = self.tuning.work_cut && comm.size() > 1;
        let planned = pipeline::cut_plan(
            &mut planner,
            octree,
            &mut counts,
            work_cut.then_some(WORK_CUT_MIN_GAIN),
            comm,
        )?;
        let recut = planned.recut;
        // The second plan's counts and plan (a recut's) are in theirs, the rest of the cut in
        // `cut`.
        let second_plan =
            (planner.counts_time + planner.plan_time).saturating_sub(planned.plan_time);
        timings.cut = planned.cut_time.saturating_sub(second_plan);
        let (levels, near) = planner
            .rules
            .take()
            .expect("the plan step plans the levels");
        let (plan, tree) = (
            planned.plan,
            Tree {
                leaf_level,
                octree: planned.octree,
            },
        );
        let leaf_points = counts.get(&tree.octree, plan.index(), comm).clone();
        drop(counts);
        // The counts' field takes the whole step but the plans' own time and the cut's, as before.
        timings.plan = planner.plan_time;
        timings.counts = lap(&mut clock).saturating_sub(planner.plan_time + timings.cut);

        // Steps 5 and 6: the points to their owners, routed on the plan's local leaves.
        let output_values = densities.target_output_point_size(self.gradients);
        let (points, owned) = self.routes(
            &densities,
            (&tree, plan.index(), agreed.pool.as_deref()),
            keys,
            sources.len(),
            coordinates,
            &domain,
        )?;
        timings.routes = lap(&mut clock);
        let mut shapes = self.plan_shapes(&plan, &leaf_points, &densities, &domain, &agreed, comm);
        let pruned = shapes.pruned;
        // `YukawaVPrice::Predicted` (Helmholtz CH2.1d3c3): the operator keeps the predicted shapes, so
        // that it runs the choice the plan was priced by; the choice the plan's own shapes give is
        // compared with it (the levels that differ, for the report).
        let predicted = match planner.prediction.take() {
            Some(prediction) => {
                let own = self
                    .operator::<T>(densities, &domain, &levels, &agreed, shapes.clone())?
                    .planned_m2l();
                let differs = (0..own.len())
                    .filter(|&l| own[l] != prediction.planned_m2l[l])
                    .collect();
                shapes.shapes = prediction.shapes.clone();
                shapes.diagonal_shapes = prediction.diagonal_shapes.clone();
                Some((prediction, differs))
            }
            None => None,
        };
        timings.shapes = lap(&mut clock);

        // The operator's settings, `YukawaVPrice::Chosen`'s second plan, then the tables.
        let operator = self.operator::<T>(densities, &domain, &levels, &agreed, shapes)?;
        // The form choice on the build (Helmholtz CH4.7b2a), on the agreed shapes, before Yukawa's
        // chosen plan, the V rule after the plan and the tables: Auto on real and complex k only.
        // The machine class's choice on the agreed ISA (Helmholtz CH4.7b2b).
        let form_choice = match self.tuning.form_choice {
            FormChoice::Machine => default_form_choice(agreed.machine),
            choice => choice,
        };
        let weighed = match form_choice {
            FormChoice::Machine | FormChoice::Rules => None,
            FormChoice::Build { evaluations } => Some((evaluations, FormsWeighed::All)),
            FormChoice::BuildDecided { evaluations } => Some((evaluations, FormsWeighed::Decided)),
            FormChoice::Matrices { evaluations } => Some((evaluations, FormsWeighed::Matrices)),
        };
        let operator = match weighed {
            Some((evaluations, forms))
                if self.m2l == HelmholtzM2l::Auto
                    && self.k.kind() != super::WavenumberKind::Yukawa =>
            {
                operator.with_form_choice(
                    &self.priced_cost_model(agreed.machine),
                    &table_build_costs(agreed.machine),
                    build_load_factor(agreed.machine),
                    (evaluations, forms),
                    self.tuning.pair_calls,
                    self.gradients,
                )
            }
            _ => operator,
        };
        let operator_settings = lap(&mut clock);
        // Under a work cap (Helmholtz CH4.7b2d1): the pool by the plan's modelled work, the
        // operator on it.
        let (operator, pool_work) =
            self.work_pool(operator, (&plan, &leaf_points, &levels), &mut agreed, comm)?;
        timings.pool += lap(&mut clock);
        let pool = agreed.pool.as_deref();
        let (operator, plan, chosen) = self.yukawa_chosen(
            operator,
            plan,
            (&tree, &leaf_points, pruned, pool, agreed.node_sources()),
            (&levels, &near, predicted),
            comm,
        )?;
        timings.replan = lap(&mut clock);
        // The V rule after the plan, and its second plan, before the tables (Helmholtz CH4.7a), so
        // that a raised level it leaves with no V pair takes no M2L tables; on the levels' planned
        // degrees and M2L, which the tables then run.
        let after = self.replan_after(
            &operator,
            (plan, &chosen),
            (&tree, &agreed),
            &levels,
            &near,
            comm,
        )?;
        let operator = match &after.v_free {
            Some(free) if free.contains(&true) => operator.with_v_free_levels(free.clone()),
            _ => operator,
        };
        timings.replan += lap(&mut clock);
        let (operator, degrees) =
            self.tables(operator, levels.degrees.len(), agreed.node_tables, comm)?;
        timings.tables = operator.table_timings();
        timings.operator = operator_settings + lap(&mut clock);
        // The V rule after the plan priced the levels before the tables (Helmholtz CH4.7a): by the
        // degrees and M2L they now run.
        if cfg!(debug_assertions) {
            let (degrees, m2l) = &after.planned;
            for l in 0..m2l.len() {
                debug_assert_eq!(degrees[l], operator.degree(l), "level {l}'s planned degree");
                debug_assert_eq!(m2l[l], operator.m2l_on(l), "level {l}'s planned M2L");
            }
        }
        // The diagonal form's source signatures once per node, on the plan the level calls run
        // (Helmholtz CH8.0c2a), counted in the operator's time.
        let operator = match &agreed.signature_node {
            Some(node) => operator.with_node_signatures(node, &after.plan),
            None => operator,
        };
        timings.operator += lap(&mut clock);
        let calls = match agreed.device.take() {
            // The device operator (Helmholtz CH7.2a); its stores come after the evaluator.
            #[cfg(feature = "gpu")]
            Some(device) => Calls::Device(super::device::driver(
                operator,
                device,
                &self.host_fallback,
                self.tuning.diagonal_rcr_on_host,
                self.tuning.device_kind_sync,
            )),
            #[cfg(not(feature = "gpu"))]
            Some(never) => match never {},
            None if self.tuning.pair_calls => Calls::Pairs(PerPair(operator)),
            None => Calls::Levels(operator),
        };
        // Every level call timed by the host clock, per level and kind (Helmholtz CHA.7c).
        let calls = Timed::new(calls, KindTiming::Synchronous, false);
        // The multipole exchange routed by node (Helmholtz CHA.7b): the node of step 1's
        // `split_shared`, as Laplace's.
        // The replicated top's byte cap per rank (Helmholtz CH8.1b): the node's bytes over the
        // largest number of ranks on one node, the same on every rank.
        let options = ExchangeOptions {
            routing: self.tuning.multipole_routing,
            node: agreed.node_id,
            top_cap: self.tuning.top_bytes.cap(agreed.ranks_per_node),
            multipole_buffers: self.tuning.multipole_buffers,
            // The pruned levels' multipoles and locals stay zero (`HelmholtzOperator::skips`), so
            // no exchange moves them (Helmholtz CH2.3e).
            zero_levels: if self.tuning.exchange_zeros {
                0
            } else {
                pruned
            },
        };
        let mut evaluator = Evaluator::with_options(
            after.plan,
            comm,
            calls,
            &points.source_leaves.counts,
            &points.target_leaves.counts,
            options,
        )
        .map_err(FmmError::Evaluator)?;
        timings.evaluator = lap(&mut clock);

        // Step 8: the leaf-scaled coordinates.
        points.load_coordinates(&owned, &mut evaluator, &domain);
        drop(owned);
        // The device operator's stores and its copy of the target input (Helmholtz CH7.2a),
        // from a copy of the evaluator's store: the store and `operator_mut` cannot borrow the
        // evaluator at once. An allocation that fails on one rank fails the build everywhere.
        #[cfg(feature = "gpu")]
        if matches!(evaluator.operator().inner, Calls::Device(_)) {
            let source_counts = evaluator.source_exchange().leaf_counts().to_vec();
            let local = evaluator.source_exchange().ghost_leaves().start;
            let target_input = evaluator.target_input_store().clone();
            // The plan's views for the device P2P and leaf operators (Helmholtz CH7.2c, CH7.3d).
            let views = super::device::PlanArrays::of(evaluator.plan());
            // The evaluator's stores' shapes and its exchanges' lists, for the expansions on the
            // device (Helmholtz CH7.8).
            let shapes = [
                super::device::Shape::of(evaluator.multipoles()),
                super::device::Shape::of(evaluator.locals()),
            ];
            let exchanges = super::device::ExchangeIndices::new(
                evaluator.reduction_exchange(),
                evaluator.multipole_exchange(),
                evaluator.top_exchange(),
                evaluator.local_exchange(),
            );
            let Calls::Device(driver) = &mut evaluator.operator_mut().inner else {
                unreachable!("matched above")
            };
            let [multipole_shape, local_shape] = &shapes;
            let attached = driver.attach(
                &source_counts,
                local,
                &target_input,
                &views,
                [multipole_shape, local_shape],
                &exchanges,
            );
            agree(comm, attached)?;
        }
        timings.load = lap(&mut clock);

        let strengths = densities.strengths();
        Ok(HelmholtzFmm {
            octree: tree.octree,
            evaluator,
            domain,
            densities,
            gradients: self.gradients,
            degrees,
            min_leaf_level: tree.leaf_level,
            max_leaf_points: levels.max_leaf_points,
            tree: levels.tree,
            max_points_per_leaf: agreed.max_points_per_leaf,
            c_leaf: self.tuning.c_leaf,
            pool: agreed.pool,
            pool_work,
            packed: Vec::new(),
            charges: vec![T::zero(); strengths * points.sources.nreceived()],
            received_output: vec![T::zero(); output_values * points.targets.nreceived()],
            returned_output: vec![T::zero(); output_values * points.targets.nsent()],
            points,
            ranks_per_node: agreed.ranks_per_node,
            node_id: agreed.node_id,
            node_tables: agreed.node_tables,
            empty_boxes: self.tuning.empty_boxes,
            near_v: self.tuning.near_v,
            near_wx: self.tuning.near_wx,
            v_after_plan: self.tuning.v_after_plan,
            v_raised_price: self.tuning.v_raised_price,
            dipole_prices: self.resolved_dipole_prices(agreed.machine),
            raised_v_shapes: chosen.v_shapes.or(near.raised_v_shapes),
            v_crossovers: chosen.crossovers,
            wx_crossovers: near.wx.as_chunks::<2>().0.to_vec(),
            v_crossovers_after: after.after,
            replanned: after.replanned,
            yukawa_v_price: self.tuning.yukawa_v_price,
            yukawa_planned_m2l: chosen.planned_m2l,
            yukawa_replanned: chosen.replanned,
            yukawa_predicted_differs: chosen.predicted_differs,
            pruning: self.tuning.pruning,
            work_cut,
            recut,
            build_timings: timings,
        })
    }
}

/// The settings of a Helmholtz FMM that are not the user's (Helmholtz CHA.5c): the measurement,
/// oracle and test settings, the H8 settings and the switches of signed-off rules, each at the
/// library's default unless set. Reached through [`HelmholtzFmmBuilder::tune`] and
/// [`HelmholtzFmmBuilder::tuning`]; hidden from the documentation, as the builder shows the user's
/// settings alone. Its consumers outside this crate (Helmholtz CHA.5g; review 2026-12-16, P23):
/// tetraleaf-validate's harness (`helmholtz_accuracy`, `helmholtz_boxes`) and `spikes/census`;
/// `doc(hidden)` is a convention for them, not a boundary, and no feature guards it.
#[doc(hidden)]
#[derive(Clone, Debug)]
pub struct HelmholtzTuning {
    degree_rule: DegreeRule,
    block_budget: usize,
    dense_node_budget: usize,
    node_tables: NodeTables,
    multipole_routing: MultipoleRouting,
    top_bytes: TopBytes,
    /// The pool's cap by the points (Helmholtz CH4.7a).
    points_per_thread: PointsPerThread,
    /// The rule of each level's M2L form (Helmholtz CH4.7b2a).
    form_choice: FormChoice,
    /// The pool's cap by the planned work (Helmholtz CH4.7b2d1).
    work_per_thread: WorkPerThread,
    /// Where the multipole exchange keeps its buffers (Helmholtz CH8.8).
    multipole_buffers: MultipoleBuffers,
    /// Where the shared ancestors' locals are formed (Helmholtz CH8.6b).
    global_assignment: GlobalAssignment,
    work_cut: bool,
    cost_model: Option<HelmholtzCosts>,
    m2l_mul_add: Option<MulAdd>,
    m2l_max_degree: Option<usize>,
    batched_term: bool,
    m2l_block_targets: Option<usize>,
    batched_rows: BatchedRows,
    auto_plane_wave: bool,
    wave_floor: WaveFloor,
    m2l_plane_wave_min_degree: Option<usize>,
    plane_wave_precision: PlaneWavePrecision,
    plane_wave_budget: usize,
    plane_wave_split: PlaneWaveSplit,
    wave_halving: bool,
    plane_wave_raise: PlaneWaveRaise,
    rcr_split: RcrSplit,
    rcr_budget: usize,
    diagonal_build: TransferBuild,
    diagonal_damping: DampingFactor,
    diagonal_tolerance: DiagonalTolerance,
    diagonal_costs: Option<DiagonalCosts>,
    yukawa_m2l_costs: Option<YukawaM2lCosts>,
    v_costs: Option<VCosts>,
    wx_costs: Option<WxCosts>,
    diagonal_budget: usize,
    diagonal_chunk: Option<usize>,
    phi_salt: u64,
    c_leaf: f64,
    reference_leaves: bool,
    m2l_tables_everywhere: bool,
    translations_everywhere: bool,
    /// The pruned levels' zeros exchanged, as before Helmholtz CH2.3e.
    exchange_zeros: bool,
    /// The far field's build steps on a tree without one (Helmholtz CH4.7b2d2).
    far_steps_everywhere: bool,
    /// The time rule's waves priced per source a rank computes (Helmholtz CH4.3f).
    rank_wave_sources: bool,
    empty_boxes: bool,
    near_v: VNear,
    near_wx: WxNear,
    v_after_plan: VAfterPlan,
    v_raised_price: VRaisedPrice,
    yukawa_v_price: YukawaVPrice,
    dipole_pricing: DipolePricing,
    m2l_overrides: Vec<M2lOverride>,
    pruning: Pruning,
    pruning_spacing: bool,
    pair_calls: bool,
    /// With a device backend, a diagonal level's other pairs on the host after its download, for
    /// the tests (Helmholtz CH7.4b).
    diagonal_rcr_on_host: bool,
    /// With a device backend, a sync after every level call on the device, for the kind timings'
    /// breakdown (Helmholtz CH7.8).
    device_kind_sync: bool,
    /// For tests: the backend whose machine class chooses the class-read constants, in place of
    /// the FMM's own (the group B fix).
    machine_class_backend: Option<Backend>,
    /// Under `NodeTables::PerNode`, the diagonal form's source signatures per rank, for the
    /// measurement (Helmholtz CH8.0c2a).
    signatures_per_rank: bool,
    /// Under `NodeTables::PerNode`, the diagonal form's tables built by the node's leader alone, for
    /// the measurement (Helmholtz CH8.0c2b).
    diagonal_tables_by_leader: bool,
}

impl Default for HelmholtzTuning {
    /// The library's defaults (those [`HelmholtzFmmBuilder::new`] lists).
    fn default() -> Self {
        Self {
            degree_rule: DegreeRule::CALIBRATED,
            block_budget: DEFAULT_BLOCK_BUDGET,
            dense_node_budget: DEFAULT_DENSE_NODE_BUDGET,
            node_tables: NodeTables::Auto,
            multipole_routing: MultipoleRouting::default(),
            top_bytes: TopBytes::default(),
            points_per_thread: PointsPerThread::Machine,
            form_choice: FormChoice::Machine,
            work_per_thread: WorkPerThread::Machine,
            multipole_buffers: MultipoleBuffers::Shared,
            global_assignment: GlobalAssignment::Assigned,
            work_cut: false,
            cost_model: None,
            m2l_mul_add: None,
            m2l_max_degree: None,
            batched_term: true,
            m2l_block_targets: None,
            batched_rows: BatchedRows::Off,
            auto_plane_wave: true,
            wave_floor: WaveFloor::default(),
            m2l_plane_wave_min_degree: None,
            plane_wave_precision: PlaneWavePrecision::Rule,
            plane_wave_budget: DEFAULT_PLANE_WAVE_NODE_BUDGET,
            plane_wave_split: PlaneWaveSplit::Auto,
            wave_halving: true,
            plane_wave_raise: PlaneWaveRaise::Rule,
            rcr_split: RcrSplit::Auto,
            rcr_budget: DEFAULT_RCR_NODE_BUDGET,
            diagonal_build: DEFAULT_DIAGONAL_BUILD,
            diagonal_damping: DEFAULT_DIAGONAL_DAMPING,
            diagonal_tolerance: DiagonalTolerance::Level,
            diagonal_costs: None,
            yukawa_m2l_costs: None,
            v_costs: None,
            wx_costs: None,
            diagonal_budget: DEFAULT_SIGNATURE_NODE_BUDGET,
            diagonal_chunk: None,
            phi_salt: 0,
            c_leaf: DEFAULT_C_LEAF,
            reference_leaves: false,
            m2l_tables_everywhere: false,
            translations_everywhere: false,
            exchange_zeros: false,
            far_steps_everywhere: false,
            rank_wave_sources: false,
            empty_boxes: true,
            near_v: VNear::CostModel,
            near_wx: WxNear::CostModel,
            v_after_plan: VAfterPlan::Off,
            v_raised_price: VRaisedPrice::PerBox,
            yukawa_v_price: YukawaVPrice::Before,
            dipole_pricing: DipolePricing::Charges,
            m2l_overrides: Vec::new(),
            pruning: Pruning::default(),
            pruning_spacing: true,
            pair_calls: false,
            diagonal_rcr_on_host: false,
            device_kind_sync: false,
            machine_class_backend: None,
            signatures_per_rank: false,
            diagonal_tables_by_leader: false,
        }
    }
}

impl HelmholtzTuning {
    /// The degree rule under [`Degrees::Tolerance`] (default [`DegreeRule::CALIBRATED`], with
    /// Yukawa's term and complex k's (Helmholtz CH5.1b), whose ε_l the waves and, under the
    /// default [`DiagonalTolerance::Level`] (Helmholtz CH5.4b2), the diagonal form read too;
    /// Helmholtz CH4.3c2, for measuring one rule against another, such as
    /// [`DegreeRule::CH3_3`]). Named degrees ignore it. The build reads it through
    /// `for_outputs(gradients).for_leaves(tree)`, the tree's mean source points per occupied leaf and
    /// its occupied boxes' growth per level, all-reduced (Helmholtz CH2.3i, CH2.3k; `TreeShape`), so the
    /// degrees depend on k, the domain, ε, the outputs and those global counts alone (constraint 9).
    pub fn degree_rule(mut self, rule: DegreeRule) -> Self {
        self.degree_rule = rule;
        self
    }

    /// The bytes of the stored M2L y-blocks (`tetraleaf_tables::helmholtz::HelmholtzTables`;
    /// default [`DEFAULT_BLOCK_BUDGET`]); the output does not depend on it.
    pub fn block_budget(mut self, bytes: usize) -> Self {
        self.block_budget = bytes;
        self
    }

    /// The bytes of the tables of [`dense_budget`](HelmholtzFmmBuilder::dense_budget) on one node (default
    /// [`DEFAULT_DENSE_NODE_BUDGET`]; Helmholtz CH4.0, proposal §2, constraint 7): each rank
    /// takes at most this over the largest number of ranks on one node, agreed at
    /// [`build`](HelmholtzFmmBuilder::build), so the levels a rank's tables cover may depend on the ranks
    /// per node (as Laplace's node rule, Phase 5N T4); `HelmholtzReport::dense_budget`
    /// reports the budget per rank. `usize::MAX`: the per-rank budget alone. Under
    /// [`NodeTables::PerRank`] every rank holds its own copy of the tables, which its threads
    /// share (on a 40-core node 4 × 10 keeps 1 GiB per rank, where 40 × 1 leaves 205 MB a rank);
    /// under [`NodeTables::PerNode`], the default's on more than one rank per node (Helmholtz
    /// CH8.0d), one copy per node, within this budget undivided (Helmholtz CH8.0b).
    pub fn dense_node_budget(mut self, bytes: usize) -> Self {
        self.dense_node_budget = bytes;
        self
    }

    /// Where the matrix M2L families' tables live (default [`NodeTables::Auto`], Helmholtz
    /// CH8.0d: `PerNode` where a node holds more than one rank, else `PerRank`, resolved at
    /// [`build`](HelmholtzFmmBuilder::build); Helmholtz CH8.0b; module documentation, "Tables per node"): every rank's
    /// own copy, or under
    /// [`NodeTables::PerNode`] one copy per node that every rank of the node reads, with the dense
    /// budget counted once per node; the same for the diagonal form's tables, whose conversions are
    /// then counted once per node in its scratch check (Helmholtz CH8.0c1), and for the RCR tables
    /// (Helmholtz CH8.0c3). The output is bit for
    /// bit the per-rank tables' of the same levels. Under `PerNode` the [`HelmholtzFmm`]'s drop is
    /// collective over the node: drop it on every rank at the same point, on the thread that calls
    /// MPI, and before the MPI universe.
    pub fn node_tables(mut self, tables: NodeTables) -> Self {
        self.node_tables = tables;
        self
    }

    /// How the multipole exchange moves each multipole to the ranks that read it (Helmholtz
    /// CHA.7b; Laplace's [`FmmBuilder::multipole_routing`](crate::fmm::FmmBuilder::multipole_routing)):
    /// by default [`MultipoleRouting::Tree`] with [`TREE_FAN_OUT`](crate::fmm::TREE_FAN_OUT), a box
    /// with more ranks reading it sent along a tree of its readers so that no rank sends it to more
    /// than the fan-out ranks, the first hops split across the nodes of the one `split_shared` of
    /// [`build`](HelmholtzFmmBuilder::build); [`MultipoleRouting::Direct`], from the owner to every reader, is the
    /// oracle. The output is the same bit for bit; only the messages differ
    /// (`HelmholtzReport::exchange_traffic`). Every rank must pass the same routing; a fan-out below 2
    /// fails the build on every rank (the exchange's `FanOut` error).
    pub fn multipole_routing(mut self, routing: MultipoleRouting) -> Self {
        self.multipole_routing = routing;
        self
    }

    /// The byte cap of the replicated top (Helmholtz CH8.1b; proposal §6.6, amended at CH8.1a;
    /// `tetraleaf_plan::exchange::TopExchange`): by default [`TopBytes::PerNode`] with
    /// [`TOP_NODE_BYTES`], 1 GiB of all-gather buffers per node, each
    /// rank's buffer at most that
    /// over the largest number of ranks on one node (`HelmholtzReport::ranks_per_node`, the
    /// divisor of the tables' budgets), with the box cap [`TOP_MAX_BOXES`]; the most-read boxes
    /// first, the rest sent to their readers by the multipole exchange.
    /// [`TopBytes::Unbounded`] keeps the box cap alone, as Laplace's. Only
    /// the route of each multipole changes: the output is the same bit for bit, and on P ranks
    /// the one-rank FMM's (`HelmholtzReport::top_cap` gives the cap as built,
    /// `HelmholtzReport::level_memory` R's boxes). Every rank must pass the same cap.
    pub fn top_bytes(mut self, bytes: TopBytes) -> Self {
        self.top_bytes = bytes;
        self
    }

    /// The pool's cap by the points (Helmholtz CH4.7a; default [`PointsPerThread::Machine`]):
    /// each rank's pool takes [`capped_threads`] of the threads asked for, with the most points
    /// any rank passes, agreed in step 2, so a small problem starts and sizes scratch only for the
    /// threads its points can use. [`PointsPerThread::Off`] builds the threads asked for. The
    /// output is the same bit for bit at every setting.
    pub fn points_per_thread(mut self, cap: PointsPerThread) -> Self {
        self.points_per_thread = cap;
        self
    }

    /// The rule of each level's M2L form ([`FormChoice`], Helmholtz CH4.7b2a; default
    /// [`FormChoice::Machine`], the class's, measured at Helmholtz CH4.7b2b). Under [`FormChoice::Build`] and its
    /// variants only the levels it moves to RCR change, each to the override's RCR at its degree.
    pub fn form_choice(mut self, choice: FormChoice) -> Self {
        self.form_choice = choice;
        self
    }

    /// The pool's cap by the planned work (Helmholtz CH4.7b2d1; default [`WorkPerThread::Machine`],
    /// the machine class's seconds per thread where its calibration passed, else no work cap):
    /// each rank's pool takes [`work_capped_threads`] of the threads asked for, with the planned
    /// work W of the largest rank, agreed (the cost model per level and kind over the plan's counts
    /// and the M2L tables' modelled build, at one thread; `HelmholtzFmm::report`'s `pool_work`). The
    /// cap, W and the pools' counts are agreed over the ranks (the cap the largest seconds per thread,
    /// none where a rank's class has none). The points cap's pool
    /// ([`points_per_thread`](Self::points_per_thread)) is built after step 2 as without a work
    /// cap and serves the steps before the operator's settings; after them the work cap's count
    /// replaces it where the two differ by more than an eighth of the work cap's (a pool built after
    /// the plan starts its threads near the build's memory, so the large trees, where both caps give
    /// every thread, keep the early one).
    /// Without a work cap ([`WorkPerThread::Off`], or
    /// `Machine` on a class without its constant) the pool is the points cap's alone. The output
    /// is the same bit for bit at every setting.
    pub fn work_per_thread(mut self, cap: WorkPerThread) -> Self {
        self.work_per_thread = cap;
        self
    }

    /// Where the multipole exchange keeps its buffers (Helmholtz CH8.8;
    /// `tetraleaf_plan::exchange`, "The multipole exchange's buffers"): by default
    /// [`MultipoleBuffers::Shared`], one scratch and one receive buffer, each the largest
    /// level's, reused level after level, so that a rank holds one level's buffers instead of
    /// every level's; [`MultipoleBuffers::PerLevel`] holds every level's for the FMM's life, as
    /// Laplace's. The messages and the output are the same bit for bit
    /// (`HelmholtzReport::exchange_held` gives the values held). Every rank must pass the same
    /// setting; ranks that differ fail the build on every rank (the exchange's
    /// `SizesDisagree`).
    pub fn multipole_buffers(mut self, buffers: MultipoleBuffers) -> Self {
        self.multipole_buffers = buffers;
        self
    }

    /// Where the locals of the shared ancestors are formed on several ranks (Helmholtz CH8.6b):
    /// by default [`GlobalAssignment::Assigned`] (measured at CH8.6b), which gives each `Global` box
    /// of level ≥ 2 to one of its sharers by the cost model's weight of its rows
    /// ([`cost_model`](Self::cost_model)'s constants, or the machine class's, the largest over the
    /// ranks), balanced per level, and copies the finished local to the sharers that read it;
    /// [`GlobalAssignment::Shared`] forms them on every rank that shares them. The rule goes on the plan the evaluator runs only, after
    /// every choice the build makes from the plan (the M2L per level, the near rules' crossovers,
    /// the buffers), so those are [`Shared`](GlobalAssignment::Shared)'s. The output is the same bit
    /// for bit, and on P ranks the one-rank FMM's (`HelmholtzReport::global_locals` reports the
    /// boxes and copies). Ranks that differ fail every rank with
    /// [`HelmholtzFmmError::GlobalAssignment`]. On one rank nothing is assigned.
    pub fn global_assignment(mut self, assignment: GlobalAssignment) -> Self {
        self.global_assignment = assignment;
        self
    }

    /// Whether the build on several ranks cuts the octree's coarse blocks again by the modelled
    /// cost of their work (Helmholtz CHA.7e2; Laplace's [`FmmBuilder::work_cut`](crate::fmm::FmmBuilder::work_cut),
    /// docs/design/scale-out.md §6.3), default off: before any point moves, from the plan of the
    /// cut by points, each own block's work per level and kind (the counts of
    /// `HelmholtzReport::level_counts` by block) weighed by the cost model per level and kind
    /// ([`HelmholtzCosts::level_costs`] of the operator's levels before its tables,
    /// [`HelmholtzOperator::planned_level_work`], with [`cost_model`](Self::cost_model)'s
    /// constants), and the blocks cut again by those weights where the busiest rank's weight falls
    /// by at least [`WORK_CUT_MIN_GAIN`] (2 %); the plan is then
    /// built again on the new cut. Only the owners of the blocks change: the output is the cut by
    /// points' bit for bit, and on P ranks the one-rank FMM's (`HelmholtzReport::recut` says whether
    /// the blocks moved). On one rank nothing is cut.
    pub fn work_cut(mut self, on: bool) -> Self {
        self.work_cut = on;
        self
    }

    /// The constants of the [`work_cut`](Self::work_cut)'s weights (Helmholtz CHA.7e2): by default
    /// those of the P2P kernel's machine class ([`helmholtz_costs`]), the largest of each over the
    /// ranks. A fixed input, never timed in a build; only the partition depends on it, never a bit
    /// of the output. Name them where the partition must not depend on the machine.
    pub fn cost_model(mut self, costs: HelmholtzCosts) -> Self {
        self.cost_model = Some(costs);
        self
    }

    /// The batched M2L's multiply–add mode (default `auto_m2l_mul_add` of the P2P kernel's
    /// ISA under [`HelmholtzM2l::Auto`], fused on every vector ISA, and [`MulAdd::Separate`]
    /// under [`HelmholtzM2l::Batched`]; read
    /// under these two only): [`MulAdd::Fused`] gives Dense's output to rounding also with
    /// real multipoles (`HelmholtzOperator::with_m2l_mul_add`).
    pub fn m2l_mul_add(mut self, mul_add: MulAdd) -> Self {
        self.m2l_mul_add = Some(mul_add);
        self
    }

    /// The crossover degree of [`HelmholtzM2l::Auto`]: Batched on the levels of degree at
    /// most `max_degree` that fit the dense budget, Rotation above (default the rule's,
    /// `auto_batched_max_degree` of the P2P kernel's ISA and the multipole planes). Either
    /// way [`build`](HelmholtzFmmBuilder::build) agrees it over the ranks (the smallest), so every rank
    /// chooses the same levels; `HelmholtzReport::m2l_max_degree` reports it.
    pub fn m2l_max_degree(mut self, max_degree: usize) -> Self {
        self.m2l_max_degree = Some(max_degree);
        self
    }

    /// Whether [`HelmholtzM2l::Auto`] reads the levels' V lists over the whole tree
    /// (Helmholtz CH4.0; default on): Batched only on the levels whose tables its level call
    /// would read for enough columns (`LevelShape::batched_term`: `LevelShape::batched_columns`
    /// at least `auto_batched_min_columns` on a level of more than one block, Helmholtz CH4.0m;
    /// the operator module documentation, "M2L"). `false` gives
    /// CH3.2d's rule, for the measurements. The counts are summed over the ranks at
    /// [`build`](HelmholtzFmmBuilder::build) (one all-reduce), so every rank chooses alike;
    /// `HelmholtzReport::level_shapes` reports them.
    pub fn batched_term(mut self, on: bool) -> Self {
        self.batched_term = on;
        self
    }

    /// The width of Batched's blocks in its level call (default: by the level's boxes and
    /// the threads, `batched_block_targets`; Helmholtz CH4.0), for the measurements and the
    /// tests (0 is taken as 1). The output does not depend on it.
    pub fn m2l_block_targets(mut self, targets: usize) -> Self {
        self.m2l_block_targets = Some(targets.max(1));
        self
    }

    /// How Batched's level call splits a level of fewer blocks than threads (default
    /// [`BatchedRows::Off`], CH4.0's narrower blocks; `Auto`, full blocks cut by rows,
    /// `batched_row_slices`, measured neutral;
    /// `HelmholtzOperator::with_batched_rows`; Helmholtz CH4.0f). Every setting gives the same
    /// output bit for bit.
    pub fn batched_rows(mut self, rows: BatchedRows) -> Self {
        self.batched_rows = rows;
        self
    }

    /// Lets [`HelmholtzM2l::Auto`] take the exponential M2L (Helmholtz CH6.2h, decision D8;
    /// default on; `false` gives CH3.2d's rule): on the levels
    /// of degree at least
    /// [`m2l_plane_wave_min_degree`](Self::m2l_plane_wave_min_degree) to which the precision
    /// rule gives a quadrature (from the tolerance of [`Degrees::Tolerance`]: iprec 2 at
    /// ε ≥ 10⁻⁶, iprec 3 at the raised degree for 10⁻⁸ ≤ ε < 10⁻⁶; Helmholtz CH6.1g, CH6.1h),
    /// with Im κ_l below
    /// [`AUTO_PLANE_WAVE_MAX_IM_KAPPA`](super::AUTO_PLANE_WAVE_MAX_IM_KAPPA), in f64 only;
    /// Batched and Rotation on the others
    /// (`HelmholtzOperator::with_auto_plane_wave`). With [`Degrees::PerLevel`] the quadrature
    /// is each degree's, as under [`HelmholtzM2l::PlaneWave`] (iprec 2 to degree 15, none
    /// above). Those levels approximate M2L within their quadrature's error, as under
    /// [`HelmholtzM2l::PlaneWave`].
    pub fn auto_plane_wave(mut self, on: bool) -> Self {
        self.auto_plane_wave = on;
        self
    }

    /// What [`HelmholtzM2l::Auto`] runs on a Yukawa level whose ε_l lies far below ε near the
    /// exponential M2L's floor (`HelmholtzOperator::with_wave_floor`, [`WaveFloor`]; Helmholtz
    /// CH2.3j): by default [`WaveFloor::Below`] at `AUTO_WAVE_FLOOR_FACTOR` (1500), at ε < 2·10⁻⁸
    /// Batched or Rotation on a level whose ε_l lies below ε / 1500; [`WaveFloor::Kept`] the waves
    /// at their floor, as before. Real and complex k never change. A function of k, the level and
    /// ε, so every rank chooses alike.
    ///
    /// # Panics
    ///
    /// [`build`](HelmholtzFmmBuilder::build) panics if a factor is below 1 or not finite.
    pub fn wave_floor(mut self, floor: WaveFloor) -> Self {
        self.wave_floor = floor;
        self
    }

    /// The smallest degree at which [`HelmholtzM2l::Auto`] takes the exponential M2L under
    /// [`auto_plane_wave`](Self::auto_plane_wave) (default the rule's,
    /// `auto_plane_wave_min_degree` of the P2P kernel's ISA and the multipole planes). Either
    /// way [`build`](HelmholtzFmmBuilder::build) agrees it over the ranks (the smallest);
    /// `HelmholtzReport::m2l_plane_wave_min_degree` reports it.
    pub fn m2l_plane_wave_min_degree(mut self, min_degree: usize) -> Self {
        self.m2l_plane_wave_min_degree = Some(min_degree);
        self
    }

    /// The precision of each level's quadrature under [`HelmholtzM2l::PlaneWave`] (default
    /// [`PlaneWavePrecision::Rule`]; `HelmholtzOperator::with_plane_wave_precision`). The
    /// rule reads the tolerance of [`Degrees::Tolerance`], or with named degrees each
    /// level's degree (`HelmholtzOperator::with_plane_wave_tolerance`); it is a function of
    /// k, the domain, the degrees and the tolerance, so every rank chooses alike. Below
    /// ε = 10⁻⁶ the rule raises the degree of each level with a quadrature
    /// (`tetraleaf_tables::helmholtz::plane_wave::merge::plane_wave_degree`; Helmholtz CH6.1g);
    /// named precisions keep the degrees. A list named here must be the same on every rank.
    pub fn plane_wave_precision(mut self, precision: PlaneWavePrecision) -> Self {
        self.plane_wave_precision = precision;
        self
    }

    /// The bytes per node of the exponential M2L's waves buffer under
    /// [`HelmholtzM2l::PlaneWave`] (default [`DEFAULT_PLANE_WAVE_NODE_BUDGET`]; proposal §2,
    /// constraint 7): each rank's bound is the budget over the ranks per node, agreed in
    /// [`build`](HelmholtzFmmBuilder::build) (the largest node's), at least [`MIN_BUFFER_BOXES`](super::MIN_BUFFER_BOXES) boxes of
    /// a level (`HelmholtzOperator::with_plane_wave_buffer`); `usize::MAX` holds every box
    /// of a level. The level call then runs by chunks of parents, and the output is the same
    /// at every budget; `HelmholtzReport::ranks_per_node` and the operator's
    /// `plane_wave_buffer` report it.
    pub fn plane_wave_budget(mut self, bytes: usize) -> Self {
        self.plane_wave_budget = bytes;
        self
    }

    /// How the exponential M2L's merge and shift splits over the threads (default
    /// [`PlaneWaveSplit::Auto`]; `HelmholtzOperator::with_plane_wave_split`), for the
    /// measurements (Helmholtz CH6.2f). Every setting gives the same output bit for bit.
    pub fn plane_wave_split(mut self, split: PlaneWaveSplit) -> Self {
        self.plane_wave_split = split;
        self
    }

    /// Halves Yukawa's waves by their conjugate symmetry on the host (Helmholtz CH2.1d3d;
    /// `HelmholtzOperator::with_wave_halving`; default on since group D's D-4, off the full waves, its
    /// trusted path). A
    /// device backend keeps the full waves, which its kernels read. The output differs from the
    /// full waves' by rounding alone; real and complex k are unchanged.
    pub fn wave_halving(mut self, on: bool) -> Self {
        self.wave_halving = on;
        self
    }

    /// Which operators of a level the rule raises to the resolving degree run at it (default
    /// [`PlaneWaveRaise::Rule`]: the M2L alone at 10⁻⁷ ≤ ε < 10⁻⁶, also the leaves at
    /// 10⁻⁸ ≤ ε < 10⁻⁷, on Yukawa by each level's tolerance, Helmholtz CH2.1d2b;
    /// `HelmholtzOperator::with_plane_wave_raise`; Helmholtz CH6.1h). [`PlaneWaveRaise::Level`] raises every operator (CH6.1g's form),
    /// [`PlaneWaveRaise::Leaves`] all but the translations to and from the parent,
    /// [`PlaneWaveRaise::M2l`] the M2L alone. The same on every rank.
    pub fn plane_wave_raise(mut self, raise: PlaneWaveRaise) -> Self {
        self.plane_wave_raise = raise;
        self
    }

    /// How the Rotation (RCR) M2L's level calls split over the threads (default
    /// [`RcrSplit::Auto`]: by pairs on levels of high degree, and of middle degree with few
    /// targets per thread, [`rcr_by_pairs`](super::rcr_by_pairs);
    /// `HelmholtzOperator::with_rcr_split`; Helmholtz CH4.0i). Every setting gives the same
    /// output bit for bit.
    pub fn rcr_split(mut self, split: RcrSplit) -> Self {
        self.rcr_split = split;
        self
    }

    /// The bytes per node of the Rotation M2L's contributions by pairs (default
    /// [`DEFAULT_RCR_NODE_BUDGET`]; proposal §2, constraint 7; Helmholtz CH4.0i): each rank's
    /// bound is the budget over the ranks per node, agreed in [`build`](HelmholtzFmmBuilder::build), at
    /// least one pair per thread (`HelmholtzOperator::with_rcr_buffer`); `usize::MAX` holds
    /// every pair of a level. A level call by pairs then runs by chunks of pairs, and the
    /// output is the same at every budget.
    pub fn rcr_budget(mut self, bytes: usize) -> Self {
        self.rcr_budget = bytes;
        self
    }

    /// The build of the diagonal M2L's transfer functions (default [`DEFAULT_DIAGONAL_BUILD`],
    /// [`TransferBuild::Interpolated`]; Helmholtz CH4.2c2; `HelmholtzOperator::with_diagonal_build`):
    /// interpolated in ŝ · t̂ from a double-double table, several times faster to build, with the
    /// bound's C_T = 0.23, or [`TransferBuild::Direct`] per sample in
    /// double-double with C_T = 0.15, so a class may pass at a tighter tolerance. The rule reads
    /// the build's constants. `Direct` is the interpolated build's oracle, the tests' trusted
    /// path (Helmholtz CHA.5b).
    pub fn diagonal_build(mut self, build: TransferBuild) -> Self {
        self.diagonal_build = build;
        self
    }

    /// The damping factor of the diagonal form's bound in f64 (default [`DEFAULT_DIAGONAL_DAMPING`],
    /// S6's e^{Im(k)(|t| + 2a)}; Helmholtz CH5.1c2; `HelmholtzOperator::with_diagonal_damping`):
    /// `DampingFactor::RADII`, e^{Im(k) 2a} (CH5.1c1's fit in the input-relative measure), takes more
    /// classes on damped levels; refuted as a default at CH5.1c2 and kept as a test setting
    /// (`check_diagonal_range` and `check_diagonal_damping` run it; Helmholtz CHA.5b). A constant of
    /// the build, the same on every rank; f32 reads S6's, and real k is the same under every factor.
    pub fn diagonal_damping(mut self, damping: DampingFactor) -> Self {
        self.diagonal_damping = damping;
        self
    }

    /// The tolerance the diagonal form's classes are tested at on each level (Helmholtz CH5.4b1;
    /// `HelmholtzOperator::with_diagonal_tolerance`; default [`DiagonalTolerance::Level`],
    /// measured at Helmholtz CH5.4b2): `Level` tests them on complex k at the
    /// complex-k term's ε_l, the tolerance the degrees meet, so a damped level may take fewer
    /// classes; `Fmm` at the FMM's ε on every level. A function of k, the domain and ε, the same on every rank;
    /// real k is the same under both.
    pub fn diagonal_tolerance(mut self, tolerance: DiagonalTolerance) -> Self {
        self.diagonal_tolerance = tolerance;
        self
    }

    /// The costs of the diagonal form's time rule ([`HelmholtzDiagonal::Auto`]; Helmholtz
    /// CH4.3b1; default `None`: [`diagonal_costs`](super::diagonal_costs) of the P2P kernel's
    /// ISA), agreed over the ranks (the largest of each constant), for the measurements and
    /// the tests.
    pub fn diagonal_costs(mut self, costs: Option<DiagonalCosts>) -> Self {
        self.diagonal_costs = costs;
        self
    }

    /// The cost model of [`HelmholtzM2l::Auto`]'s waves on Yukawa (Helmholtz CH2.1d3b; default
    /// `None`: `yukawa_m2l_costs` of the P2P kernel's ISA), agreed over the ranks (the largest of
    /// each constant), for the measurements and the tests
    /// (`HelmholtzOperator::with_yukawa_m2l_costs`). Real and complex k ignore it.
    pub fn yukawa_m2l_costs(mut self, costs: Option<YukawaM2lCosts>) -> Self {
        self.yukawa_m2l_costs = costs;
        self
    }

    /// The cost model of the near rules' crossovers ([`VNear::CostModel`], the planned and the
    /// after-plan crossovers, and [`WxNear::CostModel`]'s P2P per interaction; Helmholtz
    /// CH4.3b2b; default `None`: [`v_costs_for`] k's kind and the P2P kernel's ISA, Yukawa with
    /// its own constants), for the tests, whose plans then do not depend on the
    /// machine class, and the measurements. The crossovers it gives are agreed over the ranks as
    /// the default's.
    pub fn v_costs(mut self, costs: Option<VCosts>) -> Self {
        self.v_costs = costs;
        self
    }

    /// The cost model of the W and X rule's crossovers ([`WxNear::CostModel`]: M2P and P2L per
    /// point; its P2P per interaction is [`v_costs`](Self::v_costs)'; Helmholtz CH2.1d3c1;
    /// default `None`: [`wx_costs_for`] k's kind and the P2P kernel's ISA), for the tests and the
    /// measurements (the complex path's constants named on Yukawa). The crossovers it gives are
    /// agreed over the ranks as the default's; `HelmholtzReport::wx_crossovers` reports them.
    pub fn wx_costs(mut self, costs: Option<WxCosts>) -> Self {
        self.wx_costs = costs;
        self
    }

    /// The bytes per node of a diagonal level call's scratch (default
    /// [`DEFAULT_SIGNATURE_NODE_BUDGET`]; proposal §2, constraint 7; Helmholtz CH4.2b1): each
    /// rank's share is the budget over the ranks per node, and a level takes the diagonal form
    /// only where its scratch at the largest count of its V sources over the ranks fits that
    /// share, else RCR, the same on every rank (`HelmholtzOperator::with_diagonal_budget`);
    /// `usize::MAX` for no bound. Under [`NodeTables::PerNode`] a level's conversions, one copy per
    /// node, are counted once against this budget undivided and the rest of its scratch against the
    /// rank's share (`HelmholtzOperator::with_diagonal_tables_budget`; Helmholtz CH8.0c1).
    pub fn diagonal_budget(mut self, bytes: usize) -> Self {
        self.diagonal_budget = bytes;
        self
    }

    /// The width of the diagonal level call's chunks of targets (`None`, the default: by the
    /// level's boxes and the threads; `HelmholtzOperator::with_diagonal_chunk`), for the
    /// tests: no bit depends on it.
    ///
    /// # Panics
    ///
    /// If the width is 0.
    #[doc(hidden)]
    pub fn diagonal_chunk(mut self, chunk: Option<usize>) -> Self {
        assert_ne!(chunk, Some(0), "a chunk holds at least one target");
        self.diagonal_chunk = chunk;
        self
    }

    /// The maximum leaf width in wavelengths (default [`DEFAULT_C_LEAF`]; D11's
    /// [`D11_C_LEAF`](super::rules::D11_C_LEAF) the rule's narrower width).
    pub fn c_leaf(mut self, c_leaf: f64) -> Self {
        self.c_leaf = c_leaf;
        self
    }

    /// P2M and L2P by the reference's per-point calls whatever the P2P kernel (default `false`:
    /// the batched kernels under every ISA; Helmholtz CH4.9a2b and CH4.9b2; the operator module
    /// documentation, "Leaf kernels"). A measurement and test setting, the trusted path of the
    /// batched kernels.
    pub fn reference_leaves(mut self, reference: bool) -> Self {
        self.reference_leaves = reference;
        self
    }

    /// RCR's M2L tables on every level from 2, read or not (default `false`: only on the levels
    /// with an RCR pair, Helmholtz CH2.2b1): the operator's
    /// `HelmholtzOperator::with_m2l_tables_everywhere`, a test hook. No output changes.
    #[doc(hidden)]
    pub fn m2l_tables_everywhere(mut self, everywhere: bool) -> Self {
        self.m2l_tables_everywhere = everywhere;
        self
    }

    /// Every level pair's translations built and run but on the pruned levels (default `false`:
    /// none above the first far level, the coarsest whose expansions a V, W or X pair reads,
    /// Helmholtz CH8.3): the operator's `HelmholtzOperator::with_translations_everywhere`, a test
    /// hook. No output changes.
    #[doc(hidden)]
    pub fn translations_everywhere(mut self, everywhere: bool) -> Self {
        self.translations_everywhere = everywhere;
        self
    }

    /// The pruned levels' multipoles and locals exchanged, zeros as they are (default `false`:
    /// since Helmholtz CH2.3e the pruned levels are the evaluator's zero levels,
    /// `tetraleaf_plan::evaluator::ExchangeOptions::zero_levels`, and no exchange moves them;
    /// `HelmholtzReport::exchange_values` counts what moves): the exchanges before CH2.3e, a
    /// measurement and the oracle of its bits. No output changes. Every rank must pass the same
    /// setting (the exchanges' `SizesDisagree` otherwise).
    #[doc(hidden)]
    pub fn exchange_zeros(mut self, zeros: bool) -> Self {
        self.exchange_zeros = zeros;
        self
    }

    /// The build steps that serve the far field run on a tree without one too (default `false`:
    /// on a tree of depth at most 1, one leaf or the root's children, the build counts no box's
    /// subtree and prices no near rule, as no level holds a V, W or X pair; Helmholtz CH4.7b2d2):
    /// the trusted path of the build without a far field, a test hook. No output changes.
    #[doc(hidden)]
    pub fn far_steps_everywhere(mut self, everywhere: bool) -> Self {
        self.far_steps_everywhere = everywhere;
        self
    }

    /// The diagonal form's time rule prices the exponential M2L's source pass per source box a rank
    /// computes, its ghosts included, summed over the ranks (`DiagonalShape::sources`; Helmholtz
    /// CH4.3f): at many ranks per node the ranks convert several times a level's boxes, which the
    /// default (`false`: per target box) does not see (measured in group C's report §3). Opt-in
    /// because the
    /// count depends on the partition: a level's choice may then differ between rank counts, and the
    /// output on P ranks is the one-rank FMM's bit for bit only where no level's choice moves
    /// (constraints 2 and 9 of the proposal hold under the default).
    pub fn rank_wave_sources(mut self, on: bool) -> Self {
        self.rank_wave_sources = on;
        self
    }

    /// Whether the plan leaves out the work of the boxes whose subtree holds no target or
    /// no source point (Helmholtz CH4.0d1, the empty-box rule of `tetraleaf_plan::empty`;
    /// default on). Only exact zeros go, so the output is the rule off's as values (−0 and
    /// +0 equal), and on P ranks the one-rank FMM's of the same setting bit for bit. The
    /// build counts every box's subtree from the points the routes deliver to each local
    /// leaf (an all-gather of the coarse blocks' counts and a ghost exchange of counts)
    /// before it builds the plan, once (Helmholtz CH4.0d1b); [`HelmholtzFmm::plan`]'s
    /// `empty_boxes` reports
    /// what it left out. Under [`HelmholtzM2l::Auto`] the levels' shapes
    /// (`HelmholtzReport::level_shapes`) count the rule's V pairs, so a level's M2L may
    /// differ from the rule off's.
    pub fn empty_boxes(mut self, on: bool) -> Self {
        self.empty_boxes = on;
        self
    }

    /// Which V pairs between two leaves become near pairs (Helmholtz CH4.0d2, [`VNear`];
    /// default [`VNear::CostModel`], measured at Helmholtz CH4.0d3). The plan applies `tetraleaf_plan`'s near rule with V pairs on
    /// the counts the empty-box rule reads (the routes' points per local leaf, every held
    /// ghost leaf's from its owner; counted even with the empty-box rule off): each pair is
    /// decided on its target's rank from counts by key, so every rank count makes the
    /// one-rank rows, and the output on P ranks is the one-rank FMM's of the same setting
    /// bit for bit. A converted pair is exact (its M2L's truncation error gone), so the
    /// output is not the rule off's; the source exchange then delivers the converted ghost
    /// leaves' points too, and a multipole no row reads is no longer sent.
    /// [`HelmholtzFmm::plan`]'s `near_pairs` reports the pairs offered and converted. W and
    /// X pairs are [`near_wx`](Self::near_wx)'s.
    pub fn near_v(mut self, choice: VNear) -> Self {
        self.near_v = choice;
        self
    }

    /// Which W and X pairs between two leaves become near pairs (Helmholtz CH4.0d3,
    /// [`WxNear`]; default [`WxNear::CostModel`]), by the same near rule and counts as
    /// [`near_v`](Self::near_v), in the same plan: each pair decided on its target's rank
    /// from counts by key and crossovers agreed over the ranks, so the output on P ranks is
    /// the one-rank FMM's of the same setting bit for bit. A converted pair is exact, so the
    /// output is not the rule off's. [`HelmholtzFmm::plan`]'s `near_pairs` reports the W and
    /// X pairs offered and converted.
    pub fn near_wx(mut self, choice: WxNear) -> Self {
        self.near_wx = choice;
        self
    }

    /// Whether [`VNear::CostModel`]'s crossovers are decided again after the plan, on the
    /// levels [`VAfterPlan`] names (Helmholtz CH4.3b2b, CH4.3b2d; default [`VAfterPlan::Off`]):
    /// the waves' level cost over the pairs on the raised levels that keep their waves, where it
    /// is higher, and a second plan if
    /// any rose (`HelmholtzReport::replanned`; its time is
    /// [`HelmholtzBuildTimings::replan`]). The raised crossovers come from the agreed costs
    /// and V lists, so every rank decides alike, and the output on P ranks is the one-rank
    /// FMM's of the same setting bit for bit. Nothing changes under another [`VNear`].
    pub fn v_after_plan(mut self, choice: VAfterPlan) -> Self {
        self.v_after_plan = choice;
        self
    }

    /// How [`VNear::CostModel`] prices a V pair before the plan on a level whose waves run at
    /// a raised degree (Helmholtz CH4.3b2d, [`VRaisedPrice`]; default
    /// [`VRaisedPrice::PerBox`]). `PerBox` counts the raised levels' leaves and V entries
    /// from the octree's keys before the plan (one pass over the local leaves of those
    /// levels and one all-reduce; in [`HelmholtzBuildTimings::counts`]), so every rank
    /// decides alike and the output on P ranks is the one-rank FMM's of the same setting bit
    /// for bit. One plan; nothing changes under another [`VNear`] or without a raised level.
    pub fn v_raised_price(mut self, price: VRaisedPrice) -> Self {
        self.v_raised_price = price;
        self
    }

    /// How [`VNear::CostModel`] prices the V pairs on Yukawa under [`HelmholtzM2l::Auto`]
    /// (Helmholtz CH2.1d3c2, [`YukawaVPrice`]; default [`YukawaVPrice::Before`]). `Chosen` asks
    /// the operator for its M2L per level on the first plan's V lists (summed over the ranks)
    /// and builds the plan again where that changes a level's price, so every rank decides
    /// alike and the output on P ranks is the one-rank FMM's of the same setting bit for bit.
    /// Nothing changes on real or complex k, under a named M2L or another [`VNear`].
    pub fn yukawa_v_price(mut self, price: YukawaVPrice) -> Self {
        self.yukawa_v_price = price;
        self
    }

    /// Runs the levels the overrides name at their degree or M2L in place of the setting's
    /// (Helmholtz CH4.4b; [`M2lOverride`]; default none), a measurement setting: the box
    /// errors split by level (a level raised and run by RCR, the others as the setting gives
    /// them) and by the diagonal form's classes (a level's classes, or some, run by RCR), and a
    /// level's M2L left out (Helmholtz CH2.3f1, [`OverrideM2l::Off`](super::OverrideM2l::Off)).
    /// An override's degree replaces the rule's before the plan, so the near rules and the
    /// waves' levels read it as they read the rule's; its M2L acts in the operator alone, so
    /// the plan is the setting's at that degree. A level beyond the tree is ignored. The output
    /// stays deterministic and on P ranks the one-rank FMM's of the same overrides bit for bit.
    pub fn m2l_overrides(mut self, overrides: Vec<M2lOverride>) -> Self {
        self.m2l_overrides = overrides;
        self
    }

    /// Prunes the coarse levels of Yukawa and complex k ([`pruning`](super::pruning); Helmholtz
    /// CH2.3a, complex k Helmholtz CH5.1a; default
    /// [`Pruning::default`], `Threshold(DEFAULT_PRUNING_THRESHOLD)`, Helmholtz CH2.3c): with [`Pruning::Threshold`] and a tolerance, the levels
    /// [`pruned_levels`](super::pruned_levels) gives from k, the domain, ε, θ_D and the
    /// coarsest level holding an occupied leaf (agreed over the ranks) do no far-field work
    /// and keep zero expansions
    /// ([`HelmholtzOperator::with_pruned_levels`]), and the diagonal form takes none of them.
    /// Nothing is pruned for real k or with named degrees. `HelmholtzReport::pruned_levels`
    /// reports the levels. A θ_D that is not finite and positive is refused by the build
    /// ([`HelmholtzFmmError::Pruning`]).
    pub fn pruning(mut self, pruning: Pruning) -> Self {
        self.pruning = pruning;
        self
    }

    /// The pruning's second clause, by the points' spacing (Helmholtz CH2.3g; default on since group D's
    /// D-3; off, the first clause alone, is the FMM before CH2.3g and the clause's trusted path): with
    /// [`Pruning::Threshold`]
    /// the levels [`pruned_levels_by_spacing`](super::rules::pruned_levels_by_spacing) gives, from the
    /// mean source points per occupied leaf (summed over the ranks), may include levels that hold
    /// leaves (module documentation of [`pruning`](super::pruning)).
    pub fn pruning_spacing(mut self, on: bool) -> Self {
        self.pruning_spacing = on;
        self
    }

    /// For tests: run the operator pair by pair (`tetraleaf_plan::operator::PerPair`) in place
    /// of its level calls. The output is the same bit for bit.
    #[doc(hidden)]
    pub fn pair_calls(mut self, on: bool) -> Self {
        self.pair_calls = on;
        self
    }

    /// With a device backend, runs a diagonal level's other pairs (those not diagonal) on the host
    /// after the level's download, as the device does where their degree is above the RCR kernels'
    /// (Helmholtz CH7.4b; default false): a test aid, so that the path runs on every backend. It
    /// changes the output to rounding only. Set it alike on every rank. Ignored by [`Backend::Host`].
    #[doc(hidden)]
    pub fn diagonal_rcr_on_host(mut self, on: bool) -> Self {
        self.diagonal_rcr_on_host = on;
        self
    }

    /// With a device backend, waits for the device after every level call (Helmholtz CH7.8;
    /// default false), so that [`HelmholtzFmm::kind_timings`] are a breakdown of the device's work
    /// by kind: a measurement setting, which adds a sync per level call and changes no output.
    /// Without it a level call on the device only queues its launches, and its time lands in the
    /// next call that waits. Ignored by [`Backend::Host`].
    #[doc(hidden)]
    pub fn device_kind_sync(mut self, on: bool) -> Self {
        self.device_kind_sync = on;
        self
    }

    /// For tests: reads the class-chosen constants (Helmholtz CH7.9; the near rules' costs, the
    /// points per leaf, Batched's crossover, the waves' smallest degree, the cost model) as a build
    /// on `backend` with this builder's host fallback would, in place of the FMM's own backend, so
    /// that a host FMM is the reference of a device FMM of the same settings (the group B fix: on an
    /// x86 host CUDA's class, NEON's table, differs from the host's). An oracle setting: off by
    /// default, and on the FMM's own backend it changes nothing.
    #[doc(hidden)]
    pub fn machine_class_backend(mut self, backend: Backend) -> Self {
        self.machine_class_backend = Some(backend);
        self
    }

    /// Under [`NodeTables::PerNode`], forms the diagonal form's source signatures on every rank
    /// that reads them, as under `PerRank`, rather than once per node (Helmholtz CH8.0c2a; default
    /// false), for the measurement of what the node's signatures cost and save: a measurement setting,
    /// never a rule, which changes no output bit (the levels may differ where a signature budget
    /// binds). Every rank sets it alike (`HelmholtzFmmError::NodeTables` otherwise).
    #[doc(hidden)]
    pub fn signatures_per_rank(mut self, per_rank: bool) -> Self {
        self.signatures_per_rank = per_rank;
        self
    }

    /// Under [`NodeTables::PerNode`], has the node's leader alone build the diagonal form's tables
    /// (its transfer functions and conversions), as Helmholtz CH8.0c1 did, rather than every rank of
    /// the node a share of them (Helmholtz CH8.0c2b; default false): a measurement setting of the
    /// build's time, never a rule, which changes no table bit, level or output. Every rank sets it
    /// alike (`HelmholtzFmmError::NodeTables` otherwise).
    #[doc(hidden)]
    pub fn diagonal_tables_by_leader(mut self, by_leader: bool) -> Self {
        self.diagonal_tables_by_leader = by_leader;
        self
    }

    /// A test hook (Helmholtz CH4.6a1; FFTW's levels too since CH4.6b): `salt` is xored into this rank's φ-step fingerprints
    /// before the agreement, so that a test can make one rank's differ. 0, the default, in every
    /// real build.
    #[doc(hidden)]
    pub fn phi_fingerprint_salt(mut self, salt: u64) -> Self {
        self.phi_salt = salt;
        self
    }

    /// How the near rules ([`VNear::CostModel`], [`WxNear::CostModel`]) and the cost model
    /// ([`cost_model`](Self::cost_model)'s constants, the work-weighted cut's and the assigned
    /// locals' weights) price dipole sources (Helmholtz CH9.0c2b, [`DipolePricing`]; default
    /// [`DipolePricing::Charges`], every source point as a charge): under `Measured` or `Named` the
    /// P2P per interaction, the P2M and the P2L per source point
    /// scaled by [`DipolePrices::factor`] of [`sources`](HelmholtzFmmBuilder::sources), named constants
    /// ([`v_costs`](Self::v_costs), [`wx_costs`](Self::wx_costs), `cost_model`) as the class's.
    /// With [`SourceType::Charges`] nothing changes. Only choices move (converted pairs, the cut),
    /// never a converted pair's exactness.
    pub fn dipole_prices(mut self, pricing: DipolePricing) -> Self {
        self.dipole_pricing = pricing;
        self
    }
}

/// The time since `clock`, which then restarts.
fn lap(clock: &mut Instant) -> Duration {
    let now = Instant::now();
    let elapsed = now - *clock;
    *clock = now;
    elapsed
}

/// The byte cap of the replicated top's all-gather buffers per node, by default, 1 GiB (Helmholtz
/// CH8.1b): with the multipole exchange holding one level's buffers (`MultipoleBuffers::Shared`),
/// 1 GiB gives the lower peak memory per node and no slower time (measured at Helmholtz CH8.9,
/// `tetraleaf-validate/results/helmholtz-ch8-9.md`).
pub const TOP_NODE_BYTES: usize = 1 << 30;

/// The points per thread of the pool's cap (`HelmholtzTuning::points_per_thread`; Helmholtz
/// CH4.7a): a small problem's pool gets the threads its points can use
/// ([`capped_threads`]), so that it neither starts nor sizes scratch for the rest. The thread
/// count changes no bit of the output.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum PointsPerThread {
    /// The machine class's constant ([`default_points_per_thread`]), the default.
    #[default]
    Machine,
    /// This many points per thread (at least one).
    Points(usize),
    /// No cap: the threads asked for.
    Off,
}

impl PointsPerThread {
    /// The points per thread under the P2P kernel's ISA `isa`, `None` without a cap.
    pub fn resolve(self, isa: impl Into<Machine>) -> Option<usize> {
        match self {
            Self::Machine => Some(default_points_per_thread(isa)),
            Self::Points(points) => Some(points.max(1)),
            Self::Off => None,
        }
    }
}

/// The rule that chooses each level's M2L form (`HelmholtzTuning::form_choice`; Helmholtz CH4.7b2a,
/// `docs/helmholtz/tasks/CH4.7b2a.md`): the rules of the setting alone, or the build weighed too,
/// where one solve or a few are the use; by default the machine class's (Helmholtz CH4.7b2b).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum FormChoice {
    /// The machine class's choice ([`default_form_choice`], Helmholtz CH4.7b2b; group C's campaign,
    /// `tetraleaf-validate/results/helmholtz-group-c.md` §8), resolved on the ranks' agreed ISA.
    #[default]
    Machine,
    /// The setting's rules alone (Batched's crossover, the waves, the time rule), the build not
    /// weighed: the scalar kernel's class's choice.
    Rules,
    /// Under [`HelmholtzM2l::Auto`] on real and complex k, a level with V pairs runs RCR at its degree
    /// where λ × RCR's M2L tables' build plus `evaluations` × its evaluation lies below the same for
    /// the form the rules give it (Batched's matrices, the waves, the diagonal form). The builds are
    /// `TableBuildCosts`' of the machine class, the evaluations the cost model's
    /// ([`HelmholtzCosts`]) on the level's agreed V pairs and boxes, λ the class's load factor
    /// (`rules::build_load_factor`). A level it moves runs as under an [`M2lOverride`] to RCR (its
    /// degree, tables and level call), on the plan the near rules built for the form the rules
    /// gave it: bit for bit the override's output with the near rules off, where the override's
    /// V crossovers (priced by RCR) do not move the plan.
    Build {
        /// The evaluations the build is weighed against (at least 1).
        evaluations: u64,
    },
    /// [`Build`](Self::Build)'s rule with a level moved only where the build decides (Helmholtz
    /// CH4.7b2b): where the evaluation alone, by the cost model, would keep the form the rules give
    /// it (RCR's evaluation the larger), so that a level the time rule and the cost model price
    /// apart is not moved on the cost model's evaluation.
    BuildDecided {
        /// The evaluations the build is weighed against (at least 1).
        evaluations: u64,
    },
    /// [`Build`](Self::Build)'s rule on the levels the rules give Batched alone (Helmholtz CH4.7b2b):
    /// Batched's matrices built for few evaluations against RCR, the waves' and the diagonal form's
    /// levels kept.
    Matrices {
        /// The evaluations the build is weighed against (at least 1).
        evaluations: u64,
    },
}

/// The form choice of [`FormChoice::Machine`] by machine class (Helmholtz CH4.7b2b): the rule the
/// class's campaign adopted (`helmholtz/machine.rs`'s tables, each with its reading). It reads the
/// ISA and the backend (constraint 9; Helmholtz CH7.9) and is never [`FormChoice::Machine`].
pub fn default_form_choice(machine: impl Into<Machine>) -> FormChoice {
    super::machine::MachineClass::of(machine)
        .constants()
        .form_choice
}

/// The points per thread of the pool's cap by machine class (Helmholtz CH4.7a;
/// [`PointsPerThread::Machine`]). It reads the ISA alone (constraint 9).
///
/// ```
/// use tetraleaf_exec::helmholtz::rules::default_points_per_thread;
/// use tetraleaf_exec::operator::Isa;
///
/// assert!(default_points_per_thread(Isa::Neon) > 0);
/// ```
pub fn default_points_per_thread(machine: impl Into<Machine>) -> usize {
    super::machine::MachineClass::of(machine)
        .constants()
        .points_per_thread
}

/// The threads of the pool (Helmholtz CH4.7a): `threads` capped at ⌈`points` / `per_thread`⌉, at
/// least one, with `points` the most points (sources plus targets) one rank passes to the build,
/// agreed over the ranks; `threads` itself with `per_thread` `None`.
///
/// ```
/// use tetraleaf_exec::helmholtz::rules::capped_threads;
///
/// assert_eq!(capped_threads(72, 2_552, Some(1024)), 3);
/// assert_eq!(capped_threads(72, 10_000_000, Some(1024)), 72);
/// assert_eq!(capped_threads(72, 0, Some(1024)), 1);
/// assert_eq!(capped_threads(72, 10, None), 72);
/// ```
pub fn capped_threads(threads: usize, points: usize, per_thread: Option<usize>) -> usize {
    match per_thread {
        Some(per_thread) => threads.min(points.div_ceil(per_thread.max(1))).max(1),
        None => threads,
    }
}

/// The modelled seconds per thread of the pool's cap by the planned work
/// (`HelmholtzTuning::work_per_thread`; Helmholtz CH4.7b2d1): a pool gets the threads its
/// planned work can use ([`work_capped_threads`]), however many points it holds. The thread count
/// changes no bit of the output.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub enum WorkPerThread {
    /// The machine class's constant ([`default_work_per_thread`]), the default: no work cap on a
    /// class without one.
    #[default]
    Machine,
    /// This many modelled seconds per thread (positive and finite).
    Seconds(f64),
    /// No work cap: the points cap alone ([`PointsPerThread`]).
    Off,
}

impl WorkPerThread {
    /// The modelled seconds per thread under the P2P kernel's ISA `isa`, `None` without a work
    /// cap.
    ///
    /// # Panics
    ///
    /// If `Seconds` is not positive and finite.
    pub fn resolve(self, isa: impl Into<Machine>) -> Option<f64> {
        match self {
            Self::Machine => default_work_per_thread(isa),
            Self::Seconds(seconds) => {
                assert!(
                    seconds > 0.0 && seconds.is_finite(),
                    "the work per thread must be positive and finite, got {seconds}"
                );
                Some(seconds)
            }
            Self::Off => None,
        }
    }
}

/// The modelled seconds per thread of the pool's cap by the planned work by machine class
/// (Helmholtz CH4.7b2d1; [`WorkPerThread::Machine`]), `None` on a class that keeps the points
/// cap. It reads the ISA alone (constraint 9).
///
/// ```
/// use tetraleaf_exec::helmholtz::rules::default_work_per_thread;
/// use tetraleaf_exec::operator::Isa;
///
/// assert!(default_work_per_thread(Isa::Neon).is_none_or(|w| w > 0.0));
/// ```
pub fn default_work_per_thread(machine: impl Into<Machine>) -> Option<f64> {
    super::machine::MachineClass::of(machine)
        .constants()
        .work_per_thread
}

/// The threads of the pool under the work cap (Helmholtz CH4.7b2d1): `threads` capped at
/// ⌈`work` / `per_thread`⌉, at least one, with `work` the planned work in modelled seconds at one
/// thread of the largest rank, agreed over the ranks (`HelmholtzTuning::work_per_thread`), and
/// `per_thread` the modelled seconds one thread takes.
///
/// ```
/// use tetraleaf_exec::helmholtz::rules::work_capped_threads;
///
/// assert_eq!(work_capped_threads(40, 0.0125, 0.004), 4);
/// assert_eq!(work_capped_threads(40, 10.0, 0.004), 40);
/// assert_eq!(work_capped_threads(40, 0.0, 0.004), 1);
/// assert_eq!(work_capped_threads(1, 0.0125, 0.004), 1);
/// assert_eq!(work_capped_threads(40, f64::NAN, 0.004), 40);
/// ```
pub fn work_capped_threads(threads: usize, work: f64, per_thread: f64) -> usize {
    let wanted = (work / per_thread).ceil();
    // A work that is not a number caps nothing.
    if wanted.is_nan() || wanted >= threads as f64 {
        threads
    } else {
        (wanted as usize).max(1)
    }
}

/// The byte cap of the replicated top (`HelmholtzTuning::top_bytes`; Helmholtz CH8.1b).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TopBytes {
    /// At most this many bytes of all-gather buffers per node: each rank's gathered buffer at
    /// most the bytes over the largest number of ranks on one node.
    PerNode(usize),
    /// No byte cap: the box cap [`TOP_MAX_BOXES`] alone, as Laplace's.
    Unbounded,
}

impl Default for TopBytes {
    /// [`TopBytes::PerNode`] with [`TOP_NODE_BYTES`].
    fn default() -> Self {
        Self::PerNode(TOP_NODE_BYTES)
    }
}

impl TopBytes {
    /// The cap per rank with `ranks_per_node` ranks on the fullest node (at least one).
    pub fn cap(self, ranks_per_node: usize) -> TopCap {
        TopCap {
            boxes: TOP_MAX_BOXES,
            bytes: match self {
                Self::PerNode(bytes) => Some(bytes / ranks_per_node.max(1)),
                Self::Unbounded => None,
            },
        }
    }
}

/// Where the locals of the shared ancestors are formed on several ranks (Helmholtz CH8.6b;
/// `HelmholtzTuning::global_assignment`; `tetraleaf_plan::global`). A `Global` box (a
/// shared ancestor, above the coarse blocks of several ranks) has its downward rows (L2L, the V
/// list's M2L, the X list's P2L) on every rank that shares it under [`Shared`](Self::Shared), on
/// one of them under [`Assigned`](Self::Assigned).
///
/// The default is [`Assigned`](Self::Assigned): at many ranks per node it evaluates faster, with
/// the same output bit for bit (measured at Helmholtz CH8.6b,
/// tetraleaf-validate/results/helmholtz-ch8-6.md).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum GlobalAssignment {
    /// Every sharer forms the local of every `Global` box above its blocks from identical inputs in
    /// identical order: the trusted path of [`Assigned`](Self::Assigned).
    Shared,
    /// Each `Global` box of level 2 or finer is formed by one sharer, chosen at the build by the
    /// cost model's weight of its rows, balanced per level (`tetraleaf_plan::global::GlobalLocals`),
    /// and the finished local is copied to the sharers whose L2L rows read it, level by level
    /// (`tetraleaf_plan::exchange::LocalExchange`). Copies only: every output is
    /// [`Shared`](Self::Shared)'s bit for bit. The default.
    #[default]
    Assigned,
}

impl std::fmt::Display for GlobalAssignment {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            Self::Shared => "shared",
            Self::Assigned => "assigned",
        })
    }
}

/// The shared ancestors' locals as built on one rank (Helmholtz CH8.6b): counts of the plan and of
/// its local exchange, no value of the FMM reads them. All zero under [`GlobalAssignment::Shared`]
/// and on one rank.
///
/// Doc-hidden with its one source, `HelmholtzReport::global_locals` (Helmholtz CHA.5h).
#[doc(hidden)]
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct GlobalLocalsReport {
    /// The `Global` boxes of level ≥ 2 this rank shares and computes (its assignee).
    pub assigned: usize,
    /// The `Global` boxes of level ≥ 2 this rank shares and another rank computes: their V, X
    /// and L2L rows are empty here. Boxes with no rows (weight 0, under the empty-box rule) are
    /// assigned too, so they count here and in [`assigned`](Self::assigned) though no work moves.
    pub left: usize,
    /// The locals this rank sends per evaluation (box copies, every receiver counted).
    pub sent: usize,
    /// The locals this rank receives per evaluation.
    pub received: usize,
}

/// The values the evaluator's exchanges of the expansions move on one rank per evaluation, by
/// exchange (Helmholtz CH7.8): from the exchanges' box lists and the stores' sizes per level, the
/// oracle of the Helmholtz device operator's transfers (`HelmholtzDeviceCounters`'
/// `evaluation_traffic`). All zero on one rank.
///
/// Doc-hidden with its one source, `HelmholtzReport::exchange_values`.
#[doc(hidden)]
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct ExchangeValues {
    /// The multipoles the upward reduction sends, over its levels.
    pub sent_reduction: usize,
    /// The children it receives.
    pub received_reduction: usize,
    /// This rank's boxes of the replicated top and the multipole exchange's sent boxes.
    pub sent_multipoles: usize,
    /// The other ranks' boxes of the replicated top that this rank holds.
    pub received_top: usize,
    /// The ghost multipoles the multipole exchange receives.
    pub received_multipoles: usize,
    /// The assigned `Global` locals the local exchange sends.
    pub sent_locals: usize,
    /// The ones it receives.
    pub received_locals: usize,
    /// The levels at which the upward reduction sends; at which the local exchange sends.
    pub send_levels: [usize; 2],
}

/// What a rank holds of one level's expansions and of the replicated top, in values of `T`
/// (Helmholtz CH8.1a): bytes are values × `size_of::<T>()`. The
/// measurement behind CH8.1b's byte cap for the replicated top (proposal §6.6; the top R of
/// `tetraleaf_plan::exchange::TopExchange`, docs/design/scale-out.md §4.3). Counts and sizes of
/// the plan and the exchanges as built; no value of the FMM reads them.
///
/// Doc-hidden with its one source, `HelmholtzReport::level_memory` (Helmholtz CHA.5h).
#[doc(hidden)]
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct LevelMemory {
    /// The boxes this rank holds on the level, each with a multipole: its own, the `Global`
    /// boxes it holds and the ghosts (the plan's index).
    pub held: usize,
    /// The held boxes this rank computes (`Plan::computes`): its own and the `Global` boxes it
    /// owns.
    pub computed: usize,
    /// The held boxes that are ghosts (`KeyType::is_ghost`): their multipoles come from other
    /// ranks; no level call writes or reads their locals (a ghost's rows are empty in every
    /// view), and the local store holds none (Helmholtz CH8.1d).
    pub ghosts: usize,
    /// The boxes of the level's local window, which the local store holds
    /// (`Plan::local_window`; Helmholtz CH8.1d): the boxes whose locals a view writes or reads.
    pub local_boxes: usize,
    /// The ghosts inside the local window: 0 wherever the rank's blocks are one contiguous
    /// range, as the octree cuts them (`Plan::local_window`).
    pub window_ghosts: usize,
    /// The values of one box's multipole on the level, every vector.
    pub multipole_size: usize,
    /// The values of one box's local on the level, every vector.
    pub local_size: usize,
    /// The values of the multipole store on the level, `held × multipole_size`.
    pub multipoles: usize,
    /// The values of the local store on the level, `local_boxes × local_size`.
    pub locals: usize,
    /// The boxes of the replicated top on the level, over every rank: the same on every rank.
    /// Each rank's all-gather buffer holds their multipoles, Σ over the levels of
    /// `top_boxes × multipole_size` values.
    pub top_boxes: usize,
    /// The values of this rank's boxes of the replicated top on the level, which its all-gather
    /// sends.
    pub top_sent: usize,
    /// The values the all-gather writes into this rank's multipole store on the level: the other
    /// ranks' boxes of the top that a row of this rank reads and neither it nor the reduction
    /// forms.
    pub top_written: usize,
    /// The values of one box's source signature on a level with the diagonal form
    /// ([`HelmholtzOperator::diagonal_signature_values`]: where the level's M2L calls reach the
    /// form), `None` elsewhere.
    pub signature_values: Option<usize>,
}

/// The wall time of [`HelmholtzFmmBuilder::build`] by step on this rank (Helmholtz CH4.0h;
/// [`HelmholtzFmm::build_timings`]), on the calling thread's clock: the collective steps
/// include the wait for the other ranks. No value of the FMM depends on it.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct HelmholtzBuildTimings {
    /// Steps 1 and 2: the settings, the points' checks, the node's split and the agreements (the
    /// pool is [`pool`](Self::pool)).
    pub settings: Duration,
    /// Step 3: the domain, and every point inside it.
    pub domain: Duration,
    /// Step 4: the octree with the leaf rule (its box index is in [`counts`](Self::counts)).
    pub octree: Duration,
    /// Steps 5 and 6: the points to their owners, after the plan.
    pub routes: Duration,
    /// Step 7 up to the plan: the octree's box index, the points per leaf counted before they
    /// move (an all-to-all-v, Helmholtz CHA.7e1), the largest leaf, the degrees and the M2L's
    /// agreed settings, the points per box (an exchange) and the near rules' crossovers.
    pub counts: Duration,
    /// The plan with its rules (`Plan::with_rules_on`; the near rules' decisions inside), and
    /// after a work-weighted cut that moved blocks the plan again (Helmholtz CHA.7e2).
    pub plan: Duration,
    /// The work-weighted cut (`HelmholtzTuning::work_cut`, Helmholtz CHA.7e2): what the
    /// operator reads from the first plan, its levels before the tables, the constants' agreement,
    /// the ghost leaves' counts and the weights, and `Octree::repartition`; zero without the cut.
    /// A recut's second plan is in [`counts`](Self::counts) and [`plan`](Self::plan).
    pub cut: Duration,
    /// Auto's level shapes and m* (two all-reduces), the budgets and the levels' boxes.
    pub shapes: Duration,
    /// The operator with its settings, its tables included ([`tables`](Self::tables)).
    pub operator: Duration,
    /// The operator's tables by part (within [`operator`](Self::operator)).
    pub tables: TableTimings,
    /// The V rule decided again: after the plan (Helmholtz CH4.3b2b), its crossovers (an
    /// all-reduce) and the second plan, where one is built; and under
    /// [`YukawaVPrice::Chosen`] (Helmholtz CH2.1d3c2) the operator's choice per level on the
    /// first plan (its wave counts, which the operator's build then finds cached), the
    /// crossovers and the second plan with its buffer counts, where one is built; and under
    /// [`GlobalAssignment::Assigned`] on several ranks (Helmholtz CH8.6b) the cost model's agreed
    /// constants (an all-reduce) and the plan with the rule (two builds and an all-gather). Before
    /// the tables, with the levels' planned degrees and M2L (the operator's
    /// choice without its tables) and, where the plan was built again, the count of its V pairs per
    /// level (an all-reduce); under the assigned locals also the V pairs per level the final plan
    /// will keep, from the first (an all-reduce, Helmholtz CH4.7b1a: no waves counted for a level
    /// left without them).
    pub replan: Duration,
    /// The evaluator: the stores and the exchanges.
    pub evaluator: Duration,
    /// Step 8: the leaf-scaled coordinates.
    pub load: Duration,
    /// The pool of the FMM's threads, after step 2 (Helmholtz CH4.7a: its threads capped by the
    /// points, [`HelmholtzTuning::points_per_thread`]) and the agreement of its build. Under a work cap (Helmholtz CH4.7b2d1,
    /// [`HelmholtzTuning::work_per_thread`]) also the work cap's step after the operator's
    /// settings: the planned work it reads and the pool built in place of the first where the
    /// counts differ.
    pub pool: Duration,
}

impl HelmholtzBuildTimings {
    /// The sum of the steps (the tables are part of the operator).
    pub fn total(&self) -> Duration {
        self.settings
            + self.domain
            + self.octree
            + self.routes
            + self.counts
            + self.plan
            + self.cut
            + self.shapes
            + self.operator
            + self.replan
            + self.evaluator
            + self.load
            + self.pool
    }
}

/// The device of a device backend, opened in step 1 (Helmholtz CH7.2a); without the `gpu`
/// feature no device can be opened and the type has no value.
#[cfg(feature = "gpu")]
type OpenedDevice = tetraleaf_kernels::Device;
#[cfg(not(feature = "gpu"))]
type OpenedDevice = std::convert::Infallible;

/// Opens the device of `backend` for an FMM of `T` at step 1 of the build (Helmholtz CH7.2a);
/// `None` for the host. Refuses a backend not compiled in, `pair_calls` with a device, f64 on a
/// device without f64 (Metal; Helmholtz CH7.7, before it f32 and Metal), and a device that does
/// not come up.
#[cfg_attr(
    not(feature = "gpu"),
    expect(
        clippy::extra_unused_type_parameters,
        reason = "the precision opens a device only with the gpu feature"
    )
)]
fn open_device<T: 'static>(
    backend: Backend,
    pair_calls: bool,
) -> Result<Option<OpenedDevice>, HelmholtzFmmError> {
    if !backend.is_device() {
        return Ok(None);
    }
    if !backend.is_compiled() {
        return Err(
            FmmError::InvalidSettings(SettingsError::BackendNotCompiled { backend }).into(),
        );
    }
    if pair_calls {
        return Err(HelmholtzFmmError::DevicePairCalls);
    }
    #[cfg(feature = "gpu")]
    {
        // f64 refused where the device has no f64 (Metal), as Laplace's (`PrecisionUnsupported`);
        // f32 within `F32_MIN_TOLERANCE` (Helmholtz CH7.7).
        let opened = match crate::precision::of::<T>() {
            crate::precision::Width::F64 => crate::device::open_device::<f64>(backend),
            crate::precision::Width::F32 => crate::device::open_device::<f32>(backend),
        };
        opened.map_err(|error| FmmError::InvalidSettings(error).into())
    }
    #[cfg(not(feature = "gpu"))]
    {
        unreachable!("a device backend is compiled in only with the gpu feature")
    }
}

/// The unit cube, for the tolerance's own check.
fn unit_domain() -> Domain {
    Domain::new(&PhysicalBox::new([0.0, 0.0, 0.0, 1.0, 1.0, 1.0])).expect("the unit cube")
}

/// The error of the ranks that did not fail ([`pipeline::agree`]).
impl OtherRank for HelmholtzFmmError {
    fn other_rank() -> Self {
        Self::OtherRank
    }
}

/// The operator of the evaluator: the level calls, (for tests) the same bodies pair by
/// pair, or (Helmholtz CH7.2a) the device operator.
enum Calls<T: SimdScalar + Equivalence + Default> {
    Levels(HelmholtzOperator<T>),
    Pairs(PerPair<HelmholtzOperator<T>>),
    #[cfg(feature = "gpu")]
    Device(Box<dyn super::device::HelmholtzDriver<T>>),
}

impl<T: SimdScalar + Equivalence + Default> Calls<T> {
    fn operator(&self) -> &HelmholtzOperator<T> {
        match self {
            Self::Levels(operator) | Self::Pairs(PerPair(operator)) => operator,
            #[cfg(feature = "gpu")]
            Self::Device(driver) => driver.host(),
        }
    }
}

impl<T: SimdScalar + Equivalence + Default> FmmSizes for Calls<T> {
    type Value = T;

    fn multipole_size(&self, level: usize) -> usize {
        self.operator().multipole_size(level)
    }

    fn local_size(&self, level: usize) -> usize {
        self.operator().local_size(level)
    }

    fn source_point_size(&self) -> usize {
        self.operator().source_point_size()
    }

    fn target_input_point_size(&self) -> usize {
        self.operator().target_input_point_size()
    }

    fn target_output_point_size(&self) -> usize {
        self.operator().target_output_point_size()
    }
}

// Every level call to the operator's level call, or to its pair bodies.
operator_enum!(Calls<T> where (SimdScalar + Equivalence + Default) {
    Levels(operator) => operator,
    Pairs(pairs) => pairs,
    #[cfg(feature = "gpu")]
    Device(driver) => &mut **driver,
});

/// The host clock around every level call; a call that does no work (a pruned level, an M2L
/// left out; [`HelmholtzOperator::skips`]) is not timed.
impl<T: SimdScalar + Equivalence + Default> TimedCalls for Calls<T> {
    fn placement(&self, kind: OperatorKind) -> Placement {
        let _ = kind;
        match self {
            Self::Levels(_) | Self::Pairs(_) => Placement::Host,
            #[cfg(feature = "gpu")]
            Self::Device(driver) => driver.placement(kind),
        }
    }

    fn untimed(&self, kind: OperatorKind, level: usize) -> bool {
        match self {
            Self::Levels(operator) => operator.skips(kind, level, false),
            Self::Pairs(PerPair(operator)) => operator.skips(kind, level, true),
            #[cfg(feature = "gpu")]
            Self::Device(driver) => driver.host().skips(kind, level, false),
        }
    }

    // A device level call only queues its launches; under `device_kind_sync` (Helmholtz CH7.8)
    // the timer waits for them.
    fn sync(&mut self) {
        #[cfg(feature = "gpu")]
        if let Self::Device(driver) = self {
            driver.sync();
        }
    }
}

/// A Helmholtz FMM built on the points of every rank ([module documentation](self)).
pub struct HelmholtzFmm<'o, T, C = SimpleCommunicator>
where
    T: SimdScalar + Equivalence + Default,
    C: CommunicatorCollectives,
{
    octree: Octree<'o, C>,
    evaluator: Evaluator<'o, C, Timed<Calls<T>>, Plan>,
    domain: Domain,
    densities: Densities,
    gradients: bool,
    degrees: Vec<usize>,
    min_leaf_level: usize,
    max_leaf_points: usize,
    /// The tree's counts that Yukawa's term read (Helmholtz CH2.3i, CH2.3k).
    tree: TreeShape,
    /// The octree's refinement target as built (Helmholtz CH4.0d3).
    max_points_per_leaf: usize,
    /// The maximum leaf width in wavelengths as built (Helmholtz CH4.0d3).
    c_leaf: f64,
    pool: Option<Arc<ThreadPool>>,
    /// The planned work the pool's work cap read, agreed (Helmholtz CH4.7b2d1), if one did.
    pool_work: Option<f64>,
    /// The caller's columns packed point-major (c m per source) for the forward move, when
    /// there is more than one column; allocated by the first evaluation that needs it.
    packed: Vec<T>,
    /// The strengths of the owned sources in leaf order, [`Densities::strengths`] per source.
    charges: Vec<T>,
    /// The output pass's values, o per owned target in leaf order.
    received_output: Vec<T>,
    /// The backward move's values, o per target in the caller's order.
    returned_output: Vec<T>,
    /// The routes, the leaf ranges, the radii and the output order.
    points: Points,
    /// The largest number of ranks on one node, agreed at build.
    ranks_per_node: usize,
    /// This rank's node as the multipole exchange took it (Helmholtz CHA.7b).
    node_id: usize,
    /// Where the matrix M2L families' tables live (Helmholtz CH8.0b).
    node_tables: NodeTables,
    /// Whether the plan has the empty-box rule.
    empty_boxes: bool,
    /// The V pairs' near rule as built (Helmholtz CH4.0d2).
    near_v: VNear,
    /// The W and X pairs' near rule as built (Helmholtz CH4.0d3).
    near_wx: WxNear,
    /// The V rule after the plan as built (Helmholtz CH4.3b2b).
    v_after_plan: VAfterPlan,
    /// The V rule's price on raised levels as built (Helmholtz CH4.3b2d).
    v_raised_price: VRaisedPrice,
    /// The dipoles' prices as applied (Helmholtz CH9.0c2b), `None` for charge prices.
    dipole_prices: Option<DipolePrices>,
    /// The raised levels' leaves and V entries counted before the plan, summed over the
    /// ranks, under [`VRaisedPrice::PerBox`] where a level is raised.
    raised_v_shapes: Option<Vec<LeafVShape>>,
    /// The V rule's crossover of each level before the plan, agreed.
    v_crossovers: Vec<f64>,
    /// The W and X rule's crossovers [W, X] of each level, agreed.
    wx_crossovers: Vec<[f64; 2]>,
    /// The crossovers after the plan, agreed, under [`VAfterPlan`] with the cost model.
    v_crossovers_after: Option<Vec<f64>>,
    /// Whether a crossover rose after the plan, so the plan was built again.
    replanned: bool,
    /// The V rule's price on Yukawa under Auto as built (Helmholtz CH2.1d3c2).
    yukawa_v_price: YukawaVPrice,
    /// The operator's M2L per level on the first plan, by which [`YukawaVPrice::Chosen`] priced
    /// the V rule, where it applied.
    yukawa_planned_m2l: Option<Vec<HelmholtzM2l>>,
    /// Whether [`YukawaVPrice::Chosen`] built the plan again.
    yukawa_replanned: bool,
    /// Under `YukawaVPrice::Predicted` the levels whose M2L the plan's own shapes would choose
    /// otherwise than the prediction (Helmholtz CH2.1d3c3).
    yukawa_predicted_differs: Option<Vec<usize>>,
    /// The pruning as built (Helmholtz CH2.3a).
    pruning: Pruning,
    /// Whether the build ran the work-weighted cut (Helmholtz CHA.7e2).
    work_cut: bool,
    /// Whether the work-weighted cut moved blocks.
    recut: bool,
    /// The build's wall time by step (Helmholtz CH4.0h).
    build_timings: HelmholtzBuildTimings,
}

impl<'o, T, C> HelmholtzFmm<'o, T, C>
where
    T: SimdScalar + Equivalence + Default,
    C: CommunicatorCollectives,
{
    /// Evaluates the potentials, and the gradients if built with them, of the m charge
    /// vectors `charges` at every target of this rank ([module
    /// documentation](self#evaluation)): `charges[v]` holds vector v at this rank's
    /// sources of [`HelmholtzFmmBuilder::build`], in their order. Allocates the output:
    /// [`evaluate_into`](Self::evaluate_into) a fresh [`Output`], with the same bits.
    ///
    /// # Collective operation
    ///
    /// Every rank must call it: one all-reduce, then the collectives of the evaluator's
    /// stages and of the two moves.
    ///
    /// # Errors
    ///
    /// [`HelmholtzFmmError::Charges`] on a rank whose charges do not fit the build
    /// ([`Densities::check_charges`]; on an FMM built for dipoles, [`DensityError::SourceType`]
    /// on every rank), [`HelmholtzFmmError::OtherRank`] on the others;
    /// nothing is evaluated.
    pub fn evaluate(&mut self, charges: &[Charges<'_, T>]) -> Result<Output<T>, HelmholtzFmmError> {
        let mut output = Output::new(&self.densities, 0, self.gradients);
        self.evaluate_into(charges, &mut output)?;
        Ok(output)
    }

    /// [`evaluate`](Self::evaluate) into `output`, whose buffers are reused: the same bits.
    /// An `output` of another path (vectors, or real and complex planes) is replaced by
    /// one of this path first; its buffers are resized as needed, every element written
    /// once. On an error `output` is left as it was.
    ///
    /// # Collective operation
    ///
    /// As [`evaluate`](Self::evaluate).
    ///
    /// # Errors
    ///
    /// As [`evaluate`](Self::evaluate).
    pub fn evaluate_into(
        &mut self,
        charges: &[Charges<'_, T>],
        output: &mut Output<T>,
    ) -> Result<(), HelmholtzFmmError> {
        let local = if self.densities.sources() == SourceType::Charges {
            self.densities
                .check_charges(charges, self.points.sources.nsent())
                .map_err(HelmholtzFmmError::from)
        } else {
            Err(DensityError::SourceType {
                expected: self.densities.sources(),
                actual: Some(SourceType::Charges),
            }
            .into())
        };
        agree(self.evaluator.comm(), local)?;
        self.evaluate_charges(charges, output)
    }

    /// Evaluates the potentials, and the gradients if built with them, of the sources `sources`
    /// at every target of this rank (Helmholtz CH9.0b1; [module documentation](self#dipoles)):
    /// one charge vector, the dipole moments or both, as [`HelmholtzFmmBuilder::sources`] fixed at
    /// build, of the build's [`ChargeKind`], each in the caller's source order on this rank. For
    /// an FMM built for charges, `HelmholtzSources::charges(c)` gives
    /// [`evaluate`](Self::evaluate)`(&[c])` bit for bit. Allocates the output:
    /// [`evaluate_sources_into`](Self::evaluate_sources_into) a fresh [`Output`], with the same
    /// bits.
    ///
    /// # Collective operation
    ///
    /// As [`evaluate`](Self::evaluate).
    ///
    /// # Errors
    ///
    /// [`HelmholtzFmmError::Charges`] on a rank whose `sources` do not fit the build
    /// ([`Densities::check_sources`]: another source type, kind or length),
    /// [`HelmholtzFmmError::OtherRank`] on the others; nothing is evaluated.
    pub fn evaluate_sources(
        &mut self,
        sources: &HelmholtzSources<'_, T>,
    ) -> Result<Output<T>, HelmholtzFmmError> {
        let mut output = Output::new(&self.densities, 0, self.gradients);
        self.evaluate_sources_into(sources, &mut output)?;
        Ok(output)
    }

    /// [`evaluate_sources`](Self::evaluate_sources) into `output`, whose buffers are reused as
    /// [`evaluate_into`](Self::evaluate_into) reuses them: the same bits.
    ///
    /// # Collective operation
    ///
    /// As [`evaluate`](Self::evaluate).
    ///
    /// # Errors
    ///
    /// As [`evaluate_sources`](Self::evaluate_sources).
    pub fn evaluate_sources_into(
        &mut self,
        sources: &HelmholtzSources<'_, T>,
        output: &mut Output<T>,
    ) -> Result<(), HelmholtzFmmError> {
        let local = self
            .densities
            .check_sources(sources, self.points.sources.nsent())
            .map_err(HelmholtzFmmError::from);
        agree(self.evaluator.comm(), local)?;
        if self.densities.sources() == SourceType::Charges {
            let charges = sources.charges.expect("checked: charges");
            return self.evaluate_charges(&[charges], output);
        }
        // The w strengths per source packed point-major, moved to the ranks that own their
        // sources, in leaf order, and laid into the chunks with the moments in their leaf's
        // units.
        let mut packed = std::mem::take(&mut self.packed);
        self.densities.pack_sources(sources, &mut packed);
        let w = self.densities.strengths();
        self.points
            .sources
            .forward_into(&packed, w, &mut self.charges);
        self.packed = packed;
        let mut chunks = self.evaluator.local_sources_mut();
        for (j, chunk) in chunks.chunks_mut().enumerate() {
            let points = self.points.source_leaves.range(j);
            let n = points.len();
            self.densities.write_leaf_sources(
                &mut chunk[3 * n..],
                &self.charges[w * points.start..w * points.end],
                self.points.radii[j],
            );
        }
        self.evaluate_loaded(output)
    }

    /// [`evaluate_into`](Self::evaluate_into) after its check: the charge columns moved, loaded
    /// and evaluated.
    fn evaluate_charges(
        &mut self,
        charges: &[Charges<'_, T>],
        output: &mut Output<T>,
    ) -> Result<(), HelmholtzFmmError> {
        let pool = self.pool.as_deref();

        // The c m columns, Re q then Im q per complex vector, packed point-major and moved
        // to the ranks that own their sources, in leaf order.
        let columns: Vec<&[T]> = charges
            .iter()
            .flat_map(|vector| match *vector {
                Charges::Real(q) => [Some(q), None],
                Charges::Complex { re, im } => [Some(re), Some(im)],
            })
            .flatten()
            .collect();
        let w = columns.len();
        if w > 1 {
            pack_charges(&columns, pool, &mut self.packed);
        }
        let input = if w > 1 { &self.packed[..] } else { columns[0] };
        self.points
            .sources
            .forward_into(input, w, &mut self.charges);
        load_source_charges(
            self.evaluator.local_sources_mut(),
            &self.points.source_leaves,
            &self.charges,
            (w, None),
            pool,
        );
        self.evaluate_loaded(output)
    }

    /// The evaluation once the source chunks hold the strengths: the evaluator's stages, the
    /// output pass, the backward move and the output's planes; with a device backend
    /// (Helmholtz CH7.2a) the local source store uploaded first and the target output
    /// downloaded after the stages, its error agreed by every rank.
    ///
    /// # Errors
    ///
    /// `HelmholtzFmmError::Build(FmmError::Device)` on the rank whose device failed,
    /// [`HelmholtzFmmError::OtherRank`] on the others.
    fn evaluate_loaded(&mut self, output: &mut Output<T>) -> Result<(), HelmholtzFmmError> {
        let pool = self.pool.as_deref();
        #[cfg(feature = "gpu")]
        if matches!(self.evaluator.operator().inner, Calls::Device(_)) {
            let store = self.evaluator.source_store();
            let local = self.evaluator.source_exchange().ghost_leaves().start;
            let values = store.range(0..local).as_slice().to_vec();
            if let Calls::Device(driver) = &mut self.evaluator.operator_mut().inner {
                driver.begin_evaluation(values);
            }
        }
        // The level calls' times of this evaluation alone (Helmholtz CHA.7c).
        self.evaluator.operator_mut().kinds.begin();
        self.evaluator.evaluate();

        // The output pass with the output columns as the vectors, the move back, and the
        // columns into the output's planes.
        // With a device backend, the target output downloaded into the device operator's
        // mirror (Helmholtz CH7.2a), its error agreed by one all-reduce (Laplace's decision 12
        // of Phase 4).
        #[cfg(feature = "gpu")]
        let read = match &mut self.evaluator.operator_mut().inner {
            Calls::Device(driver) => Some(
                driver
                    .read_output()
                    .map_err(|error| FmmError::Device(error.to_string())),
            ),
            _ => None,
        };
        #[cfg(feature = "gpu")]
        if let Some(read) = read {
            agree(self.evaluator.comm(), read)?;
        }
        let o = self.densities.output_columns();
        let store = self.evaluator.target_output_store();
        gather_output(
            Self::target_output_values(&self.evaluator),
            store.point_offsets(),
            &self.points.outputs,
            (self.gradients, o),
            pool,
            &mut self.received_output,
        );
        let per_target = self.densities.target_output_point_size(self.gradients);
        self.points.targets.backward_into(
            &self.received_output,
            per_target,
            &mut self.returned_output,
        );
        if output.vectors() != self.densities.vectors()
            || output.is_complex() != (o == 2 * self.densities.vectors())
        {
            *output = Output::new(&self.densities, 0, self.gradients);
        }
        let buffers = (&mut output.potential, &mut output.gradient);
        unpack_output_many(&self.returned_output, (self.gradients, o), pool, buffers);
        Ok(())
    }

    /// The output of the last evaluation by the output pass of
    /// [`Densities::write_leaf_output`] (Helmholtz CH3.0c) leaf by leaf, moved back column
    /// by column, for tests only: [`evaluate`](Self::evaluate) returns it bit for bit.
    ///
    /// # Collective operation
    ///
    /// Every rank must call it: the backward moves of every column.
    #[doc(hidden)]
    pub fn reference_output(&self) -> Output<T> {
        let ntargets = self.points.targets.nreceived();
        let mut received = Output::new(&self.densities, ntargets, self.gradients);
        // The target output of the last evaluation: the evaluator's store, or with a device
        // backend the device operator's mirror (Helmholtz CH7.2a), in the store's layout.
        let store = self.evaluator.target_output_store();
        let (values, size) = (
            Self::target_output_values(&self.evaluator),
            store.point_size(),
        );
        let offsets = store.point_offsets();
        for (j, &radius) in self.points.radii.iter().enumerate() {
            let targets: Vec<usize> = self.points.target_leaves.range(j).collect();
            self.densities.write_leaf_output(
                &values[size * offsets[j]..size * offsets[j + 1]],
                radius,
                self.gradients,
                &targets,
                &mut received,
            );
        }
        let mut output = Output::new(&self.densities, 0, self.gradients);
        for column in 0..self.densities.output_columns() {
            let at = column * ntargets..(column + 1) * ntargets;
            let moved = self
                .points
                .targets
                .backward(&received.potential[at.clone()], 1);
            output.potential.extend(moved);
            if let (Some(all), Some(gradient)) = (output.gradient.as_mut(), &received.gradient) {
                let flat = self.points.targets.backward(gradient[at].as_flattened(), 3);
                all.extend_from_slice(flat.as_chunks::<3>().0);
            }
        }
        output
    }

    /// The target output of the last evaluation, every leaf in the target output store's
    /// layout: the evaluator's store, or with a device backend the device operator's mirror of
    /// the device's (Helmholtz CH7.2a), which the evaluator's store does not hold.
    fn target_output_values<'e>(evaluator: &'e Evaluator<'o, C, Timed<Calls<T>>, Plan>) -> &'e [T] {
        match &evaluator.operator().inner {
            #[cfg(feature = "gpu")]
            Calls::Device(driver) => driver.output(),
            _ => evaluator.target_output_store().as_slice(),
        }
    }

    /// The report of this build (Helmholtz CHA.5g): how it chose, counted and measured, its
    /// operator, tables and their builds, levels and near rules ([`HelmholtzReport`]). Doc-hidden, for the
    /// harness (tetraleaf-validate), `spikes/census` and the tests.
    #[doc(hidden)]
    pub fn report(&self) -> HelmholtzReport<'_, 'o, T, C> {
        HelmholtzReport::new(self)
    }

    /// The octree.
    pub fn octree(&self) -> &Octree<'o, C> {
        &self.octree
    }

    /// The plan.
    pub fn plan(&self) -> &Plan {
        self.evaluator.plan()
    }

    /// A test hook (Helmholtz CH7.2a, as `Fmm::inject_device_error`): with a device backend,
    /// the next evaluation fails on this rank at the download of its output, which every rank
    /// then agrees: this rank returns `FmmError::Device` (in `HelmholtzFmmError::Build`), the others
    /// [`HelmholtzFmmError::OtherRank`].
    /// Nothing on the host.
    #[doc(hidden)]
    pub fn inject_device_error(&mut self) {
        #[cfg(feature = "gpu")]
        if let Calls::Device(driver) = &mut self.evaluator.operator_mut().inner {
            driver.inject_error();
        }
    }

    /// The domain.
    pub fn domain(&self) -> &Domain {
        &self.domain
    }

    /// The path: k's kind, the charges' kind and the vectors.
    pub fn densities(&self) -> &Densities {
        &self.densities
    }

    /// Whether the output holds gradients.
    pub fn gradients(&self) -> bool {
        self.gradients
    }

    /// The degree p_l at which every level runs: [`Degrees::resolve_levels`]' under the rule the
    /// build reads (`for_outputs(gradients).for_leaves(tree)`, Helmholtz CH2.3i, CH2.3k), or under
    /// [`HelmholtzM2l::PlaneWave`]'s rule below ε = 10⁻⁶ and under [`HelmholtzM2l::Auto`]
    /// at 10⁻⁸ ≤ ε < 10⁻⁷ the raised degree of a level with waves
    /// (`HelmholtzOperator::degree`; Helmholtz CH6.1g).
    pub fn degrees(&self) -> &[usize] {
        &self.degrees
    }

    /// The number of levels of the plan.
    pub fn nlevels(&self) -> usize {
        self.degrees.len()
    }

    /// The build's wall time on this rank by step (Helmholtz CH4.0h).
    pub fn build_timings(&self) -> HelmholtzBuildTimings {
        self.build_timings
    }

    /// The time of every level call of the last [`evaluate`](HelmholtzFmm::evaluate) on this rank, by
    /// operator kind and level (the level of the targets; of the parents for M2M, of the
    /// children for L2L), with the calls counted: Laplace's [`KindTimings`], from the crate's
    /// one timing wrapper around the evaluator's operator (Helmholtz CHA.7c). Always on: two reads of the
    /// host clock per call (`mode` [`KindTiming::Synchronous`], which on the host adds no
    /// sync), no value changed. A call with an empty view, or one the operator returns from at
    /// once (a pruned level, an M2L left out), is neither timed nor counted; every kind runs on
    /// the host. Zero before the first evaluation.
    pub fn kind_timings(&self) -> KindTimings {
        self.evaluator.operator().kinds.timings
    }

    /// The octree's refinement target, points per leaf, as built
    /// ([`HelmholtzFmmBuilder::max_points_per_leaf`]; Helmholtz CH4.0d3).
    pub fn max_points_per_leaf(&self) -> usize {
        self.max_points_per_leaf
    }

    /// With a device backend (Helmholtz CH7.2a), where `kind` runs; [`Placement::Host`] on the
    /// host. M2L's [`Placement::Device`] holds on the levels whose M2L is Rotation's and whose
    /// degree the device's kernels take; its other levels run on the host (Helmholtz CH7.1b), as
    /// a level of M2M or L2L above the kernels' degree.
    pub fn placement(&self, kind: OperatorKind) -> Placement {
        self.evaluator.operator().inner.placement(kind)
    }

    /// With a device backend (Helmholtz CH7.2a): the transfers, launches and syncs of the build
    /// and of the last evaluation; `None` on the host.
    #[cfg(feature = "gpu")]
    pub fn device_counters(&self) -> Option<crate::helmholtz::device::HelmholtzDeviceCounters> {
        match &self.evaluator.operator().inner {
            Calls::Device(driver) => Some(driver.counters()),
            _ => None,
        }
    }

    /// For tests: the multipoles and the locals of `level` after the last evaluation, box after
    /// box in the plan's index order (Helmholtz CH2.3a: zero on a pruned level; above the first far
    /// level, Helmholtz CH8.3, the multipoles only the leaves' P2M sums and the locals zero); the
    /// locals of the
    /// level's local window only, from box [`local_window`](HelmholtzReport::local_window)`(level).start`
    /// (Helmholtz CH8.1d).
    ///
    /// With a device backend the expansions live on the device (Helmholtz CH7.8): this downloads
    /// the level (two syncs), counted in no evaluation's transfers (the next one starts its counts
    /// afresh).
    #[doc(hidden)]
    pub fn expansions(&mut self, level: usize) -> (Vec<T>, Vec<T>) {
        #[cfg(feature = "gpu")]
        if let Calls::Device(driver) = &mut self.evaluator.operator_mut().inner {
            return driver.expansions(level);
        }
        (
            self.evaluator.multipoles().level(level).as_slice().to_vec(),
            self.evaluator.locals().level(level).as_slice().to_vec(),
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The diagonal form's source signatures once per node only on the host backend under
    /// `NodeTables::PerNode` with level calls (Helmholtz CH7.4b): a device backend forms them per
    /// rank, as `signatures_per_rank` and `pair_calls` do.
    /// The machine class's backend (the group B fix): the device's, but the host's where every kind
    /// runs on the host fallback; a partial fallback keeps the device's.
    #[test]
    fn the_machine_class_follows_where_the_kinds_run() {
        let k = Wavenumber::new(10.0, 0.0).unwrap();
        let builder = HelmholtzFmmBuilder::new(k, Degrees::Tolerance(1e-6));
        assert_eq!(builder.machine_backend(), Backend::Host);
        let cuda = builder.clone().backend(Backend::Cuda);
        assert_eq!(cuda.machine_backend(), Backend::Cuda);
        assert_eq!(
            cuda.clone()
                .host_fallback([OperatorKind::P2p, OperatorKind::M2l])
                .machine_backend(),
            Backend::Cuda
        );
        assert_eq!(
            cuda.clone()
                .host_fallback(OperatorKind::ALL)
                .machine_backend(),
            Backend::Host
        );
        assert_eq!(
            builder
                .clone()
                .host_fallback(OperatorKind::ALL)
                .machine_backend(),
            Backend::Host
        );
        // The test setting: a host FMM read as CUDA's, but where every kind is on the host.
        let as_cuda = builder.tune(|t| t.machine_class_backend(Backend::Cuda));
        assert_eq!(as_cuda.machine_backend(), Backend::Cuda);
        assert_eq!(
            as_cuda.host_fallback(OperatorKind::ALL).machine_backend(),
            Backend::Host
        );
    }

    #[test]
    fn signatures_per_node_only_on_the_host() {
        let k = Wavenumber::new(10.0, 0.0).unwrap();
        let builder = HelmholtzFmmBuilder::new(k, Degrees::Tolerance(1e-6));
        assert!(builder.signatures_per_node(NodeTables::PerNode));
        assert!(!builder.signatures_per_node(NodeTables::PerRank));
        for backend in [Backend::Cuda, Backend::Metal] {
            assert!(
                !builder
                    .clone()
                    .backend(backend)
                    .signatures_per_node(NodeTables::PerNode),
                "{backend}"
            );
        }
        assert!(
            !builder
                .clone()
                .tune(|t| t.signatures_per_rank(true))
                .signatures_per_node(NodeTables::PerNode)
        );
        assert!(
            !builder
                .clone()
                .tune(|t| t.pair_calls(true))
                .signatures_per_node(NodeTables::PerNode)
        );
    }
}
