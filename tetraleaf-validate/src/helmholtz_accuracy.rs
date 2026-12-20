//! The Helmholtz FMM against the sampled direct sum on the reference workloads
//! (Helmholtz CH3.1c; docs/design/helmholtz-fmm-proposal.md §9.1 and §10, CH3.1), on any
//! number of ranks.
//!
//! A [`Case`] names a workload of [`helmholtz_workloads`](crate::helmholtz_workloads), k,
//! the degrees and the charges; [`Problem`] draws the points, the sampled targets and the
//! charge vectors; [`Oracle`] is the direct sum in f64 at the sampled targets
//! (`tetraleaf_ref::helmholtz::p2p::direct_sum`, scaled by 1/(4π) as the FMM's output is); [`run`] builds the
//! [`HelmholtzFmm`] at each thread count, evaluates it and measures it:
//!
//! - **Points.** Sources equal targets. Rank r of P passes the contiguous block
//!   [`Problem::block`] of the workload's points; the FMM moves them to the ranks that own
//!   their leaves.
//! - **Charges.** §9.1: per vector, parts uniform in [−1, 1), drawn from the generator of
//!   `seed + 1 + v`, Re q at every point, then Im q (complex charges only). Or a smooth
//!   density ([`Case::density`], Helmholtz CH4.0b): the trace of a plane wave or a constant.
//! - **Dipoles** (Helmholtz CH9.0b2; CONVENTIONS §3.15, "Dipole sources"). [`Case::sources`]
//!   (`HelmholtzFmmBuilder::sources`; charges by default, the library's) and [`Case::moments`]:
//!   random moments, each component of Re d at every point and then of Im d (complex moments
//!   only) uniform in [−1, 1) from the generator of `seed + DIPOLE_SEED_OFFSET`, or the normal
//!   moments d_j = μ_j r̂_j of a double layer, μ_j charge vector 0's value at the point (so
//!   [`Case::density`] applies) and r̂_j the unit vector from [`DOMAIN`]'s centre (W1's sphere's
//!   normal). The kind of the moments is [`Case::charges`]'s, the charge vectors are drawn as
//!   for charges alone, and the oracle adds `direct_sum_dipoles` to the charges' sum. Dipoles
//!   take one vector (the library refuses more at the build).
//! - **The oracle's cache** (Helmholtz CH9.1a1). [`Oracle::cached`] keeps the oracle in a directory for
//!   reuse across launches (the sampled direct sums do not depend on our code), in a file named by
//!   [`oracle_key`]: the mix of [`Problem::fingerprint`] (every point, sample, charge and moment), k, the
//!   gradients flag and the conventions' version. A file is read only where its header holds the same
//!   key, N, samples, vectors, gradients and k; one that disagrees is refused ([`OracleCacheError`]) on
//!   every rank.
//! - **Errors.** §9.1's norms over the sampled targets: the relative ℓ2 error of the
//!   complex potential, ‖φ − φ_ref‖₂ / ‖φ_ref‖₂, and the same over the 3-vector gradient
//!   field, per vector and over all vectors together (the sums of squares added), reduced
//!   over the ranks.
//! - **Checksum.** A rank-invariant checksum of the whole output ([`checksum`]): the
//!   wrapping sum over every output value of a mix of its global point index, its output
//!   slot and its bits, summed over the ranks. Equal outputs give equal checksums on any
//!   number of ranks. One changed value always changes it (the mix is a bijection);
//!   several changed values leave it equal with probability about 2⁻⁶⁴.
//!   Determinism (proposal §2, constraint 2) is shown by equal checksums across thread
//!   counts and rank counts.
//! - **Times.** The build and the evaluation, wall time of the slowest rank.
//! - **P2P kernel.** [`Case::p2p`] (Helmholtz CH3.4c): `Auto` by default, `Reference` for
//!   the times before the vectorised kernel; [`Row::p2p`] the kernel that ran.
//!   [`Case::reference_leaves`] (Helmholtz CH4.9a2b, CH4.9b2) P2M and L2P by the reference
//!   whatever the kernel, [`Row::leaves_batched`] whether the batched P2M and L2P ran.
//! - **M2L.** [`Case::m2l`] and [`Case::dense_budget`] (Helmholtz CH3.2a, CH3.2b, CH3.2c):
//!   Rotation by default, or Dense, Classes or Batched on the levels whose tables fit the
//!   budget, Batched in [`Case::m2l_mul_add`]'s mode (separate by default);
//!   [`Row::m2l`], [`Row::dense_levels`] and [`Row::dense_bytes`] what ran. Auto
//!   (Helmholtz CH3.2d), the rule per level, at the rule's crossover or at
//!   [`Case::m2l_max_degree`] (fused by default); [`Row::m2l_max_degree`] the agreed one.
//!   The exponential M2L (Helmholtz CH6.1e), each level's quadrature by
//!   [`Case::plane_wave`] (the rule by default, or named per level); [`Row::plane_wave`] the
//!   precision each level ran. [`Row::plane_wave_reach`] the lateral reach of the
//!   quadratures' α counts, the corner's (Helmholtz CH6.2e's setting of a smaller reach went at
//!   CHA.5b; the column stays for the earlier reports' scripts), and
//!   [`Row::plane_wave_waves`] each level's waves per direction.
//!   [`Case::rcr_split`] (Helmholtz CH4.0i) how the Rotation M2L's level calls split over
//!   the threads (the library's `Auto` by default); [`Row::rcr_split`] the setting and
//!   [`Row::rcr_by_pairs`] per level whether a level call ran by pairs;
//!   [`Case::plane_wave_split`] (Helmholtz CH6.2f) how merge and shift splits over the
//!   threads (the library's `Auto` by default); [`Row::plane_wave_split`] the setting and
//!   [`Row::plane_wave_parts`] its thread-seconds by part per level. Auto with the
//!   exponential M2L (Helmholtz CH6.2h, D8): [`Case::auto_plane_wave`], at the rule's
//!   smallest degree or [`Case::m2l_plane_wave_min_degree`]; [`Row::m2l_plane_wave_min_degree`]
//!   the agreed one and [`Row::plane_wave`] the levels with waves.
//!   [`Case::plane_wave_raise`] (Helmholtz CH6.1h) which operators of a level the rule raises
//!   below 10⁻⁶ run at the raised degree (the library's `Rule` by default);
//!   [`Row::plane_wave_raise`] the setting and [`Row::translation_degrees`] each level's
//!   translation degree.
//!   [`Case::diagonal`] (Helmholtz CH4.2b2) the diagonal M2L on the RCR levels
//!   (`HelmholtzFmmBuilder::diagonal`, off by default here, the library's until Helmholtz
//!   CH4.3b2c, whose default is the time rule `Auto`);
//!   [`Row::diagonal_classes`] per level the classes it took, [`Row::diagonal_pairs`] the
//!   pairs on each form, [`Row::diagonal_seconds`] the level call's passes and parts,
//!   [`Row::diagonal_conversions`] the conversions computed, [`Row::diagonal_build`] the
//!   tables' build and [`Row::diagonal_multiply_adds`] a conversion's multiply-adds;
//!   [`Case::diagonal_build`] (Helmholtz CH4.2c2) the transfer functions' build
//!   (`HelmholtzTuning::diagonal_build`, direct or interpolated), [`Row::diagonal_build_kind`]
//!   as built; [`Case::phi_step`] (Helmholtz CH4.6a2) the φ step of the form's conversions
//!   (`HelmholtzFmmBuilder::phi_step`: the product, or rustfft or FFTW with this crate's feature
//!   `rustfft` or `fftw`, Helmholtz CH4.6b), [`Row::phi_step`] as built and [`Row::phi_steps`] per level as run.
//!   [`Case::empty_boxes`] (Helmholtz CH4.0d1) whether the plan leaves out the work of boxes
//!   whose subtree holds no target or no source point (on by default, the library's);
//!   [`Row::left_out`] what it left out and [`Row::remote_multipoles`] the multipoles the
//!   ranks read from other ranks; [`Row::v_pairs`] counts the pairs that ran.
//!   [`Case::near_v`] (Helmholtz CH4.0d2) which V pairs between leaves become near pairs
//!   (off by default, the library's); [`Row::v_near`] the pairs offered and converted,
//!   [`Row::source_points`] the points the source exchange moves, and per level
//!   [`Row::p2p_seconds`] and [`Row::near_interactions`], for the P2P's cost per
//!   interaction.
//!   [`Case::max_points_per_leaf`] and [`Case::c_leaf`] (Helmholtz CH4.0d3) the tree;
//!   [`Row::leaves_by_level`] its leaves, [`Row::kind_seconds`] the other kinds' level calls
//!   per level and [`Row::far_leaf_entries`] the X and W entries, for the leaf size's cost;
//!   [`Case::near_wx`] which W and X pairs between leaves become near pairs (off by default,
//!   the library's), [`Row::wx_near`] the pairs offered and converted and
//!   [`Row::far_interactions`] the P2L and M2P point interactions per level, for the rule's
//!   cost model.
//!   [`Case::v_after_plan`] (Helmholtz CH4.3b2b, CH4.3b2d) whether the V rule's crossovers are
//!   decided again after the plan on the raised levels; [`Row::v_crossovers`] the crossovers before and after it and
//!   [`Row::replanned`] whether the plan was built again (the build part "replan").
//!   [`Case::v_raised_price`] (Helmholtz CH4.3b2d) how the V rule prices a pair before the plan
//!   on a level whose waves are raised; [`Row::raised_v_shapes`] the leaves and V entries it
//!   counted there. [`Case::yukawa_v_price`] (Helmholtz CH2.1d3c2) how the V rule prices Yukawa's
//!   levels under Auto; [`Row::yukawa_replanned`] whether `Chosen` built a second plan and
//!   [`Row::yukawa_planned_m2l`] the M2L per level it priced.

use std::ops::Range;
use std::path::{Path, PathBuf};
use std::thread;
use std::time::{Duration, Instant};

use mpi::collective::SystemOperation;
use mpi::traits::{Communicator, CommunicatorCollectives, Equivalence};
use tetraleaf_exec::cost::M2lUnit;
use tetraleaf_exec::fmm::{Backend, MultipoleRouting, OperatorKind, Placement};
use tetraleaf_exec::geometry::{Domain, radius};
use tetraleaf_exec::helmholtz::rules::{
    DEFAULT_DENSE_BUDGET, DEFAULT_DIAGONAL_BUILD, diagonal_rule_classes, helmholtz_costs,
    table_build_costs,
};
use tetraleaf_exec::helmholtz::{
    BatchedRows, ChargeKind, Charges, DampingFactor, DegreeRule, Degrees, DiagonalCosts,
    DiagonalCounts, DiagonalTimes, DiagonalTolerance, DipolePricing, Dipoles, FormChoice,
    GlobalAssignment, GlobalLocalsReport, HelmholtzDiagonal, HelmholtzFmm, HelmholtzFmmBuilder,
    HelmholtzFmmError, HelmholtzM2l, HelmholtzPhiStep, HelmholtzSources, LevelCosts,
    LevelFormChoice, LevelMemory, LevelShape, M2lOverride, MultipoleBuffers, NodeTables, Output,
    PlaneWaveCounts, PlaneWavePrecision, PlaneWaveRaise, PlaneWaveSplit, PlaneWaveTimes,
    PointsPerThread, Pruning, RcrSplit, Regime, SourceType, TableStores, TopBytes, TopCap,
    TransferBuild, VAfterPlan, VCosts, VNear, VRaisedPrice, WaveFloor, Wavenumber, WorkPerThread,
    WxCosts, WxNear, YukawaVPrice, YukawaWaveChoice,
};
use tetraleaf_exec::operator::{Isa, M2L_BLOCK_TARGETS, MulAdd, P2pChoice, SimdScalar};
use tetraleaf_math::Complex;
use tetraleaf_octree::PhysicalBox;
use tetraleaf_ref::helmholtz::diagonal::azimuth_count;
use tetraleaf_ref::helmholtz::p2p::{direct_sum, direct_sum_dipoles};
use tetraleaf_tables::helmholtz::diagonal::{
    Conversions, Signatures, scratch_shape, scratch_shape_without_tables,
};
use tetraleaf_tables::helmholtz::plane_wave::Precision;
use tetraleaf_tables::helmholtz::plane_wave::merge::plane_wave_degree;
use tetraleaf_tables::helmholtz::plane_wave::quadrature::RHO_MAX;
use tetraleaf_tables::helmholtz::store::TableBuild;

use crate::SplitMix64;
use crate::helmholtz_workloads::{DOMAIN, SEED, Workload};
use crate::node_memory::{NodeMemory, NodeMemorySampler, shared_mappings_now};
use crate::points;

/// One accuracy run: a workload at one k with the degrees, charges and thread counts.
#[derive(Clone, Debug, PartialEq)]
pub struct Case {
    /// The workload (D = 1, so kD is k).
    pub workload: Workload,
    /// k as (Re k, Im k).
    pub k: (f64, f64),
    /// The degrees of the FMM's levels.
    pub degrees: Degrees,
    /// The degree rule under a tolerance (`HelmholtzTuning::degree_rule`, Helmholtz
    /// CH4.3c2; `None` the library's, `DegreeRule::CALIBRATED`).
    pub degree_rule: Option<DegreeRule>,
    /// Levels' degrees or M2L in place of the setting's (`HelmholtzTuning::m2l_overrides`,
    /// Helmholtz CH4.4b; a measurement setting, none in [`Case::new`] and [`Case::defaults`]).
    pub m2l_overrides: Vec<M2lOverride>,
    /// Real or complex charges.
    pub charges: ChargeKind,
    /// The charges' values (Helmholtz CH4.0b; [`Density::Random`], §9.1's, by default).
    pub density: Density,
    /// The number of charge vectors.
    pub vectors: usize,
    /// The sources (`HelmholtzFmmBuilder::sources`, Helmholtz CH9.0b2; [`SourceType::Charges`] in
    /// [`Case::new`] and [`Case::defaults`], the library's): charges, dipoles or both, with one
    /// vector where there are dipoles.
    pub sources: SourceType,
    /// The dipole moments where [`Case::sources`] has them (Helmholtz CH9.0b2; [`Moments::Random`]
    /// in both constructors).
    pub moments: Moments,
    /// Whether the FMM computes gradients (and the errors include ∇φ).
    pub gradients: bool,
    /// The number of sampled targets (at most N).
    pub samples: usize,
    /// The seed of the samples and charges.
    pub seed: u64,
    /// The FMM's P2P kernel.
    pub p2p: P2pChoice,
    /// P2M and L2P by the reference's per-point calls whatever the P2P kernel
    /// (`HelmholtzTuning::reference_leaves`, Helmholtz CH4.9a2b, CH4.9b2; `false` in
    /// [`Case::new`] and [`Case::defaults`], the library's default: the batched kernels under every
    /// ISA).
    pub reference_leaves: bool,
    /// The FMM's M2L.
    pub m2l: HelmholtzM2l,
    /// The bytes of the dense, class or batched M2L tables per rank under
    /// [`HelmholtzM2l::Dense`], [`HelmholtzM2l::Classes`] or [`HelmholtzM2l::Batched`].
    pub dense_budget: usize,
    /// The batched M2L's multiply–add mode (read under [`HelmholtzM2l::Batched`] and
    /// [`HelmholtzM2l::Auto`]; `None` the library's default for the setting).
    pub m2l_mul_add: Option<MulAdd>,
    /// The crossover degree of [`HelmholtzM2l::Auto`] (`None` the rule's).
    pub m2l_max_degree: Option<usize>,
    /// Whether [`HelmholtzM2l::Auto`] takes the exponential M2L
    /// (`HelmholtzTuning::auto_plane_wave`, Helmholtz CH6.2h; `true` in [`Case::new`], the
    /// library's default); named always, so that the earlier reports' `auto` runs
    /// repeat whatever the library's default.
    pub auto_plane_wave: bool,
    /// The smallest degree at which Auto takes the exponential M2L (`None` the rule's).
    pub m2l_plane_wave_min_degree: Option<usize>,
    /// Whether [`HelmholtzM2l::Auto`] reads the levels' V lists
    /// (`HelmholtzTuning::batched_term`, Helmholtz CH4.0; `true` in [`Case::new`], the
    /// library's default); named always, as `auto_plane_wave`.
    pub batched_term: bool,
    /// The width of Batched's blocks (`HelmholtzTuning::m2l_block_targets`, Helmholtz
    /// CH4.0; `None` the library's split). No bit depends on it.
    pub m2l_block_targets: Option<usize>,
    /// The precision of each level's quadrature under [`HelmholtzM2l::PlaneWave`]
    /// (Helmholtz CH6.1e).
    pub plane_wave: PlaneWavePrecision,
    /// The bytes per node of its waves buffer (`HelmholtzTuning::plane_wave_budget`,
    /// Helmholtz CH6.2a; `None` the library's default, `usize::MAX` a whole level).
    pub plane_wave_budget: Option<usize>,
    /// How merge and shift splits over the threads under [`HelmholtzM2l::PlaneWave`]
    /// (`HelmholtzTuning::plane_wave_split`, Helmholtz CH6.2f; `None` the library's,
    /// `Auto`). No bit depends on it.
    pub plane_wave_split: Option<PlaneWaveSplit>,
    /// Which operators of a level the rule raises below 10⁻⁶ run at the raised degree
    /// (`HelmholtzTuning::plane_wave_raise`, Helmholtz CH6.1h; `None` the library's,
    /// `Rule`).
    pub plane_wave_raise: Option<PlaneWaveRaise>,
    /// The evaluations of one build (at least 1; Helmholtz CH6.2b): the row's times and
    /// errors are the last one's.
    pub evaluations: usize,
    /// The FMM's domain `[x_min, y_min, z_min, x_max, y_max, z_max]`
    /// (`HelmholtzFmmBuilder::domain`, Helmholtz CH4.0b; `None` the library's, the points'
    /// bounding cube).
    pub domain: Option<[f64; 6]>,
    /// The points per leaf (`HelmholtzFmmBuilder::max_points_per_leaf`, Helmholtz CH4.0b;
    /// `None` the library's); above N, a tree of leaves on the leaf rule's level alone.
    pub max_points_per_leaf: Option<usize>,
    /// The maximum leaf width in wavelengths (`HelmholtzTuning::c_leaf`, Helmholtz
    /// CH4.0d3; `None` the library's, `DEFAULT_C_LEAF`).
    pub c_leaf: Option<f64>,
    /// Whether the plan leaves out the work of empty boxes
    /// (`HelmholtzTuning::empty_boxes`, Helmholtz CH4.0d1; `true` in [`Case::new`], the
    /// library's default); named always, as `auto_plane_wave`.
    pub empty_boxes: bool,
    /// Which V pairs between leaves become near pairs (`HelmholtzTuning::near_v`,
    /// Helmholtz CH4.0d2; [`VNear::Off`] in [`Case::new`]; the library's default is
    /// `VNear::CostModel`; named always, so a case's pairs do not move with the library's
    /// default).
    pub near_v: VNear,
    /// Which W and X pairs between leaves become near pairs (`HelmholtzTuning::near_wx`,
    /// Helmholtz CH4.0d3; [`WxNear::Off`] in [`Case::new`]; the library's default is
    /// `WxNear::CostModel`; named always, as `near_v`).
    pub near_wx: WxNear,
    /// The bytes of the M2L's stored rotation blocks per rank
    /// (`HelmholtzTuning::block_budget`, Helmholtz CH4.0e; `None` the library's,
    /// `DEFAULT_BLOCK_BUDGET`). A level whose blocks do not fit forms them per V pair; no bit
    /// depends on it.
    pub block_budget: Option<usize>,
    /// How the Rotation M2L's level calls split over the threads
    /// (`HelmholtzTuning::rcr_split`, Helmholtz CH4.0i; `None` the library's, `Auto`). No
    /// bit depends on it.
    pub rcr_split: Option<RcrSplit>,
    /// The diagonal M2L on the RCR levels (`HelmholtzFmmBuilder::diagonal`, Helmholtz
    /// CH4.2b2; [`HelmholtzDiagonal::Off`] in [`Case::new`]; the library's default is
    /// [`HelmholtzDiagonal::Auto`]; named always, as `near_v`, so that the earlier reports' runs
    /// repeat).
    pub diagonal: HelmholtzDiagonal,
    /// The diagonal M2L's transfer functions' build (`HelmholtzTuning::diagonal_build`,
    /// Helmholtz CH4.2c2; [`TransferBuild::Direct`] in [`Case::new`], named always, so that
    /// CH4.2b2's runs repeat; the library's default is interpolated).
    pub diagonal_build: TransferBuild,
    /// The damping factor of the diagonal form's bound in f64 (`HelmholtzTuning::diagonal_damping`,
    /// Helmholtz CH5.1c2; [`DampingFactor::S6`] in [`Case::new`], named so that the earlier reports'
    /// runs repeat whatever the library's default; `None` the library's, in [`Case::defaults`]).
    pub diagonal_damping: Option<DampingFactor>,
    /// The tolerance the diagonal form's classes are tested at per level
    /// (`HelmholtzTuning::diagonal_tolerance`, Helmholtz CH5.4b1; [`DiagonalTolerance::Fmm`] in
    /// [`Case::new`], named so that the earlier reports' runs repeat whatever the library's default;
    /// `None` the library's, in [`Case::defaults`]).
    pub diagonal_tolerance: Option<DiagonalTolerance>,
    /// The φ step of the diagonal form's conversions (`HelmholtzFmmBuilder::phi_step`, Helmholtz
    /// CH4.6a2; [`HelmholtzPhiStep::Product`] in [`Case::new`] and [`Case::defaults`], the
    /// library's default, named always; `RustFft` with the feature `rustfft`, `Fftw` with `fftw`).
    pub phi_step: HelmholtzPhiStep,
    /// The diagonal form's time rule's costs (`HelmholtzTuning::diagonal_costs`, Helmholtz
    /// CH4.3b1; `None` in [`Case::new`], the machine class's; [`FORM_COSTS`] and [`RCR_COSTS`]
    /// force one option, Helmholtz CH4.3b2a).
    pub diagonal_costs: Option<DiagonalCosts>,
    /// Whether the V rule's crossovers are decided again after the plan
    /// (`HelmholtzTuning::v_after_plan`, Helmholtz CH4.3b2b; [`VAfterPlan::Off`] in
    /// [`Case::new`], the library's default).
    pub v_after_plan: VAfterPlan,
    /// The near rules' costs (`HelmholtzTuning::v_costs`, Helmholtz CH4.3b2b; `None` in
    /// [`Case::new`], the machine class's), for tests whose plans must not depend on it.
    pub v_costs: Option<VCosts>,
    /// The W and X rule's costs (`HelmholtzTuning::wx_costs`, Helmholtz CH2.1d3c1; `None` in
    /// [`Case::new`] and [`Case::defaults`], the machine class's for k's kind), for the comparison of
    /// Yukawa's constants with the complex path's.
    pub wx_costs: Option<WxCosts>,
    /// How the V rule prices a pair before the plan on a level whose waves are raised
    /// (`HelmholtzTuning::v_raised_price`, Helmholtz CH4.3b2d; `None` in [`Case::new`], the
    /// library's).
    pub v_raised_price: Option<VRaisedPrice>,
    /// How the V rule prices Yukawa's levels under Auto (`HelmholtzTuning::yukawa_v_price`,
    /// Helmholtz CH2.1d3c2; `None` in [`Case::new`] and [`Case::defaults`], the library's).
    pub yukawa_v_price: Option<YukawaVPrice>,
    /// The stores of the tables' parts: the RCR tables', the diagonal form's, the exponential
    /// M2L's and the matrices' of Dense, Classes and Batched
    /// (`HelmholtzFmmBuilder::table_store`, Helmholtz CH2.2a; `None` in [`Case::new`] and
    /// [`Case::defaults`]: every part built for the case alone). Cases that share the stores
    /// share the parts of their levels; every family counts against the store's cap.
    pub table_store: Option<TableStores>,
    /// The pruning of the coarse levels of Yukawa and complex k
    /// (`HelmholtzTuning::pruning`, Helmholtz CH2.3c; `Some(Pruning::Off)` in [`Case::new`],
    /// named so that the earlier reports' runs repeat; `None` in [`Case::defaults`], the library's
    /// default).
    pub pruning: Option<Pruning>,
    /// The pruning's second clause by the points' spacing (`HelmholtzTuning::pruning_spacing`;
    /// Helmholtz CH2.3g): `Some(false)` in [`Case::new`] (the pruning before CH2.3g), `None` in
    /// [`Case::defaults`] (the library's).
    pub pruning_spacing: Option<bool>,
    /// Whether Yukawa's waves are halved by their conjugate symmetry (`HelmholtzTuning::wave_halving`;
    /// Helmholtz CH2.1d3d): `Some(false)` in [`Case::new`] (the full waves), `None` in
    /// [`Case::defaults`] (the library's).
    pub wave_halving: Option<bool>,
    /// The pruned levels' zeros exchanged as before Helmholtz CH2.3e (`HelmholtzTuning::exchange_zeros`,
    /// a measurement): `false` (the library's) in [`Case::new`] and [`Case::defaults`]; no output
    /// changes.
    pub exchange_zeros: bool,
    /// The dense, class and batched tables' bytes per node (`HelmholtzTuning::dense_node_budget`;
    /// `None` the library's
    /// [`DEFAULT_DENSE_NODE_BUDGET`](tetraleaf_exec::helmholtz::rules::DEFAULT_DENSE_NODE_BUDGET),
    /// in both constructors; Helmholtz CH8.0b).
    pub dense_node_budget: Option<usize>,
    /// Where the matrix M2L families' tables live (`HelmholtzTuning::node_tables`; Helmholtz
    /// CH8.0b): [`NodeTables::PerRank`] in [`Case::new`], the library's default
    /// [`NodeTables::Auto`] in [`Case::defaults`] (Helmholtz CH8.0d: per node where a node holds more
    /// than one rank).
    pub node_tables: NodeTables,
    /// Whether the build cuts the blocks again by their modelled work
    /// (`HelmholtzTuning::work_cut`; Helmholtz CHA.7e2): off in both constructors (the
    /// library's default).
    pub work_cut: bool,
    /// With a device backend, a sync after every device level call, so that the kind timings are
    /// a breakdown (`HelmholtzTuning::device_kind_sync`, a measurement setting; Helmholtz CH7.8): off
    /// in both constructors.
    pub device_kind_sync: bool,
    /// The backend whose machine class chooses the class-read constants
    /// (`HelmholtzTuning::machine_class_backend`, an oracle setting; the group B fix, #417): `None`
    /// (the FMM's own backend) in both constructors; a host case names `Some(Backend::Cuda)` to be the
    /// reference of a CUDA case of the same settings (Helmholtz CHA.19: CUDA's class differs from an
    /// x86 host's).
    pub machine_class_backend: Option<Backend>,
    /// Whether the time rule prices the waves per source a rank computes
    /// (`HelmholtzTuning::rank_wave_sources`; Helmholtz CH4.3f): off in both constructors (the
    /// library's default).
    pub rank_wave_sources: bool,
    /// The replicated top's byte cap (`HelmholtzTuning::top_bytes`; Helmholtz CH8.1b):
    /// [`TopBytes::Unbounded`] in [`Case::new`] (no cap), `None` (the library's,
    /// [`TOP_NODE_BYTES`](tetraleaf_exec::helmholtz::rules::TOP_NODE_BYTES) per node, 1 GiB) in
    /// [`Case::defaults`].
    pub top_bytes: Option<TopBytes>,
    /// The multipole exchange's routing (`HelmholtzTuning::multipole_routing`; Helmholtz
    /// CH8.2): `None`, the library's (the forwarding tree with its default fan-out), in both
    /// constructors.
    pub routing: Option<MultipoleRouting>,
    /// Where the multipole exchange keeps its buffers (`HelmholtzTuning::multipole_buffers`;
    /// Helmholtz CH8.8): [`MultipoleBuffers::PerLevel`] in [`Case::new`] (every level's),
    /// `None`, the library's ([`MultipoleBuffers::Shared`]), in [`Case::defaults`].
    pub multipole_buffers: Option<MultipoleBuffers>,
    /// Where the shared ancestors' locals are formed (`HelmholtzTuning::global_assignment`;
    /// Helmholtz CH8.6b): [`GlobalAssignment::Shared`] in [`Case::new`], `None`, the library's
    /// ([`GlobalAssignment::Assigned`]), in [`Case::defaults`].
    pub global_assignment: Option<GlobalAssignment>,
    /// How the near rules and the cost model price dipole sources
    /// (`HelmholtzTuning::dipole_prices`; Helmholtz CH9.0c2b): [`DipolePricing::Charges`] in
    /// [`Case::new`], `None`, the library's (also [`DipolePricing::Charges`]: CH9.0c2b's A/B kept it), in
    /// [`Case::defaults`]. `--dipole-prices measured` runs the class's measured ratios. Nothing
    /// changes with charges alone.
    pub dipole_prices: Option<DipolePricing>,
    /// The pool's cap by the points (`HelmholtzTuning::points_per_thread`; Helmholtz CH4.7a):
    /// [`PointsPerThread::Off`] in [`Case::new`] (the threads asked for),
    /// `None`, the library's ([`PointsPerThread::Machine`]), in [`Case::defaults`]. The output is the
    /// same bit for bit at every setting; [`Row::pool_threads`] gives the threads built.
    pub points_per_thread: Option<PointsPerThread>,
    /// The rule of each level's M2L form (`HelmholtzTuning::form_choice`; Helmholtz CH4.7b2a):
    /// [`FormChoice::Rules`] in `Case::new`, `None` (the library's, the machine class's) in
    /// `Case::defaults`; [`Row::form_choices`] gives the
    /// levels it weighed.
    pub form_choice: Option<FormChoice>,
    /// The pool's cap by the planned work (`HelmholtzTuning::work_per_thread`; Helmholtz CH4.7b2d1):
    /// [`WorkPerThread::Off`] in [`Case::new`] (the points cap alone),
    /// `None`, the library's ([`WorkPerThread::Machine`]), in [`Case::defaults`]. The output is the
    /// same bit for bit at every setting; [`Row::pool_work`] gives the planned work it read.
    pub work_per_thread: Option<WorkPerThread>,
    /// What Auto runs on a level whose ε_l lies below the waves' range (`HelmholtzTuning::wave_floor`;
    /// Helmholtz CH2.3j): [`WaveFloor::Kept`] in [`Case::new`] (the waves at their floor), `None`, the
    /// library's ([`WaveFloor::Below`] at `AUTO_WAVE_FLOOR_FACTOR`), in [`Case::defaults`].
    pub wave_floor: Option<WaveFloor>,
    /// The bytes per node of the diagonal form's scratch (`HelmholtzTuning::diagonal_budget`;
    /// `None` the library's `DEFAULT_SIGNATURE_NODE_BUDGET`, in both constructors; Helmholtz
    /// CH8.0c1).
    pub diagonal_budget: Option<usize>,
    /// Under [`NodeTables::PerNode`], the diagonal form's source signatures per rank rather than
    /// once per node (`HelmholtzTuning::signatures_per_rank`, a measurement setting; Helmholtz
    /// CH8.0c2a): false, the library's, in both constructors.
    pub signatures_per_rank: bool,
    /// Under [`NodeTables::PerNode`], the diagonal form's tables built by the node's leader alone
    /// rather than by every rank of the node a share (`HelmholtzTuning::diagonal_tables_by_leader`,
    /// a measurement setting; Helmholtz CH8.0c2b): false, the library's, in both constructors.
    pub diagonal_tables_by_leader: bool,
    /// The resident memory per node sampled at this interval over the build and evaluations
    /// ([`Row::node_memory`], [`crate::node_memory`]; Helmholtz CH8.0d): `None`, no sampler, in
    /// both constructors. A measurement of the harness, not a builder setting: the sampler slows
    /// the process it reads, so timed runs leave it off.
    pub node_memory: Option<Duration>,
    /// Where the FMM runs (`HelmholtzFmmBuilder::backend`; Helmholtz CH7.6): [`Backend::Host`], the
    /// library's default, in both constructors; [`Backend::Cuda`] and [`Backend::Metal`] the
    /// Helmholtz device path (Metal in f32 only, Helmholtz CH7.7), with this crate's feature of
    /// the backend. [`Row::device`] then holds
    /// its transfers, launches and placement.
    pub backend: Backend,
    /// How Batched's level call splits a level of few blocks by rows
    /// (`HelmholtzTuning::batched_rows`; Helmholtz CH4.0f): [`BatchedRows::Off`] in [`Case::new`]
    /// (CH4.0's blocks, as before), `None`, the library's (also `Off`), in [`Case::defaults`]. No
    /// bit depends on it.
    pub batched_rows: Option<BatchedRows>,
    /// The FMM's scalar (Helmholtz CH7.7): [`Precision::F64`](crate::calibration::Precision::F64)
    /// in both constructors; under [`Precision::F32`](crate::calibration::Precision::F32) the
    /// points stay f64 (the builder's), the charges and moments are rounded once to f32, and the
    /// output is widened to f64 for the oracle.
    pub precision: crate::calibration::Precision,
}

/// Time-rule costs under which the diagonal form beats every other M2L wherever a class passes
/// the bound (Helmholtz CH4.3b2a): the form free, RCR 1 per (p + 1)² + (p + 1)³, the waves 10¹²
/// per box. Under `HelmholtzDiagonal::Auto` each level the rule reaches with a class that passes
/// then runs the form at its degree (a level with waves at its resolving degree), for timing it.
pub const FORM_COSTS: DiagonalCosts = DiagonalCosts {
    s2f: [0.0, 0.0],
    f2r: [0.0, 0.0],
    pair: [0.0, 0.0],
    rotation: [1.0, 1.0],
    plane_wave: [1e12, 1e12],
};

/// Time-rule costs under which RCR beats the form and the form the waves (Helmholtz CH4.3b2a):
/// the diagonal pair dear, the waves dearer, RCR free. Under `HelmholtzDiagonal::Auto` each level
/// the rule reaches with a class that passes then runs RCR at its degree (the rule never puts RCR
/// against the waves alone).
pub const RCR_COSTS: DiagonalCosts = DiagonalCosts {
    pair: [1e9, 1e9],
    rotation: [0.0, 0.0],
    ..FORM_COSTS
};

impl Case {
    /// A case with complex charges, one vector, gradients and 1,000 samples (§9.1), seeded
    /// with the workloads' [`SEED`], the P2P kernel of [`P2pChoice::Auto`] and M2L by
    /// [`HelmholtzM2l::Rotation`] (the dense budget [`DEFAULT_DENSE_BUDGET`]; under
    /// [`HelmholtzM2l::PlaneWave`] the precisions of [`PlaneWavePrecision::Rule`]).
    pub fn new(workload: Workload, k: (f64, f64), degrees: Degrees) -> Self {
        Self {
            workload,
            k,
            degrees,
            charges: ChargeKind::Complex,
            density: Density::Random,
            vectors: 1,
            sources: SourceType::Charges,
            moments: Moments::Random,
            gradients: true,
            samples: 1000,
            seed: SEED,
            p2p: P2pChoice::Auto,
            reference_leaves: false,
            m2l: HelmholtzM2l::Rotation,
            dense_budget: DEFAULT_DENSE_BUDGET,
            m2l_mul_add: None,
            m2l_max_degree: None,
            auto_plane_wave: true,
            m2l_plane_wave_min_degree: None,
            batched_term: true,
            m2l_block_targets: None,
            plane_wave: PlaneWavePrecision::Rule,
            plane_wave_budget: None,
            plane_wave_split: None,
            plane_wave_raise: None,
            evaluations: 1,
            domain: None,
            max_points_per_leaf: None,
            c_leaf: None,
            degree_rule: None,
            m2l_overrides: Vec::new(),
            empty_boxes: true,
            near_v: VNear::Off,
            near_wx: WxNear::Off,
            block_budget: None,
            rcr_split: None,
            diagonal: HelmholtzDiagonal::Off,
            diagonal_build: TransferBuild::Direct,
            diagonal_damping: Some(DampingFactor::S6),
            diagonal_tolerance: Some(DiagonalTolerance::Fmm),
            phi_step: HelmholtzPhiStep::Product,
            diagonal_costs: None,
            v_after_plan: VAfterPlan::Off,
            v_costs: None,
            wx_costs: None,
            v_raised_price: None,
            yukawa_v_price: None,
            table_store: None,
            pruning: Some(Pruning::Off),
            pruning_spacing: Some(false),
            wave_halving: Some(false),
            exchange_zeros: false,
            dense_node_budget: None,
            node_tables: NodeTables::PerRank,
            work_cut: false,
            device_kind_sync: false,
            machine_class_backend: None,
            rank_wave_sources: false,
            top_bytes: Some(TopBytes::Unbounded),
            routing: None,
            multipole_buffers: Some(MultipoleBuffers::PerLevel),
            global_assignment: Some(GlobalAssignment::Shared),
            dipole_prices: Some(DipolePricing::Charges),
            points_per_thread: Some(PointsPerThread::Off),
            form_choice: Some(FormChoice::Rules),
            work_per_thread: Some(WorkPerThread::Off),
            wave_floor: Some(WaveFloor::Kept),
            diagonal_budget: None,
            signatures_per_rank: false,
            diagonal_tables_by_leader: false,
            node_memory: None,
            backend: Backend::Host,
            batched_rows: Some(BatchedRows::Off),
            precision: crate::calibration::Precision::F64,
        }
    }

    /// A case of [`Case::new`]'s charges, samples and seed under the library's defaults, every
    /// setting `HelmholtzFmmBuilder::new`'s (Helmholtz CH4.4a): M2L by [`HelmholtzM2l::Auto`],
    /// the diagonal form's time rule ([`HelmholtzDiagonal::Auto`]) with the library's
    /// [`DEFAULT_DIAGONAL_BUILD`] and damping factor, the V, W and X rules of the cost model, the tables
    /// by [`NodeTables::Auto`] (Helmholtz CH8.0d); every other setting
    /// is already the library's in [`Case::new`] (`None`, or the builder's own value).
    /// [`Case::new`] keeps its named settings so that the earlier reports' runs repeat.
    pub fn defaults(workload: Workload, k: (f64, f64), degrees: Degrees) -> Self {
        Self {
            m2l: HelmholtzM2l::Auto,
            diagonal: HelmholtzDiagonal::Auto,
            diagonal_build: DEFAULT_DIAGONAL_BUILD,
            diagonal_damping: None,
            diagonal_tolerance: None,
            near_v: VNear::CostModel,
            near_wx: WxNear::CostModel,
            pruning: None,
            pruning_spacing: None,
            wave_halving: None,
            exchange_zeros: false,
            node_tables: NodeTables::Auto,
            top_bytes: None,
            multipole_buffers: None,
            global_assignment: None,
            dipole_prices: None,
            points_per_thread: None,
            form_choice: None,
            work_per_thread: None,
            wave_floor: None,
            batched_rows: None,
            ..Self::new(workload, k, degrees)
        }
    }
}

/// The values of the charges (Helmholtz CH4.0b; review 2026-11-12, M5): §9.1's random
/// charges, or a smooth density, whose far field is coherent and dominates the norms.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Density {
    /// §9.1's: per vector Re q and Im q uniform in [−1, 1).
    Random,
    /// The trace of a plane wave, q_j = e^{i Re(k) d·x_j} with d = [`PLANE_WAVE_DIRECTION`],
    /// the same for every vector; complex charges only.
    PlaneWave,
    /// q_j = 1 for every point and vector.
    Constant,
}

impl Density {
    /// A short name: `random`, `planewave`, `constant`.
    pub fn name(&self) -> &'static str {
        match self {
            Density::Random => "random",
            Density::PlaneWave => "planewave",
            Density::Constant => "constant",
        }
    }

    /// The density of a [`name`](Self::name).
    pub fn from_name(name: &str) -> Option<Self> {
        [Density::Random, Density::PlaneWave, Density::Constant]
            .into_iter()
            .find(|d| d.name() == name)
    }
}

/// The direction d of [`Density::PlaneWave`], a unit vector off the axes and the diagonals.
pub const PLANE_WAVE_DIRECTION: [f64; 3] = [0.36, 0.48, 0.8];

/// The dipole moments of a [`Case`] with dipoles (Helmholtz CH9.0b2; module documentation).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Moments {
    /// Each component of Re d, and of Im d for complex moments, uniform in [−1, 1).
    Random,
    /// d_j = μ_j r̂_j: a double layer of density μ (charge vector 0's values, by
    /// [`Case::density`]) along the unit vector r̂_j from [`DOMAIN`]'s centre to point j.
    Normal,
}

impl Moments {
    /// A short name: `random`, `normal`.
    pub fn name(&self) -> &'static str {
        match self {
            Moments::Random => "random",
            Moments::Normal => "normal",
        }
    }

    /// The moments of a [`name`](Self::name).
    pub fn from_name(name: &str) -> Option<Self> {
        [Moments::Random, Moments::Normal]
            .into_iter()
            .find(|m| m.name() == name)
    }
}

/// The offset of the random moments' generator from the case's seed (Helmholtz CH9.0b2): far from
/// the charge vectors' `seed + 1 + v`.
pub const DIPOLE_SEED_OFFSET: u64 = 1 << 20;

/// The points, sampled targets and charge vectors of a [`Case`].
#[derive(Clone, Debug, PartialEq)]
pub struct Problem {
    /// The workload's points.
    pub points: Vec<[f64; 3]>,
    /// The positions in `points` of the sampled targets, distinct.
    pub sample: Vec<usize>,
    /// Per vector, Re q at every point.
    pub re: Vec<Vec<f64>>,
    /// Per vector, Im q at every point (empty vectors for real charges).
    pub im: Vec<Vec<f64>>,
    /// The sources (Helmholtz CH9.0b2; [`Case::sources`]).
    pub sources: SourceType,
    /// Re d at every point (empty without dipoles).
    pub dipole_re: Vec<[f64; 3]>,
    /// Im d at every point (empty without dipoles or for real moments).
    pub dipole_im: Vec<[f64; 3]>,
}

impl Problem {
    /// Draws the problem: the workload's points, the sample (a partial Fisher–Yates
    /// shuffle from the generator of `case.seed`, at most N targets) and charge vector v
    /// from the generator of `case.seed + 1 + v`, or by [`Case::density`]; with dipoles the
    /// moments by [`Case::moments`] (module documentation), the rest unchanged.
    ///
    /// # Panics
    ///
    /// For [`Density::PlaneWave`] with real charges, and for [`Moments::Normal`] with a point at
    /// [`DOMAIN`]'s centre (r̂ undefined; W1's sphere has none).
    pub fn new(case: &Case) -> Self {
        let points = case.workload.points(case.k.0);
        let n = points.len();
        let mut rng = SplitMix64::new(case.seed);
        let mut order: Vec<usize> = (0..n).collect();
        let samples = case.samples.min(n);
        for i in 0..samples {
            let j = i + ((((rng.next_u64() >> 32) * (n - i) as u64) >> 32) as usize);
            order.swap(i, j);
        }
        order.truncate(samples);
        let (mut re, mut im) = (Vec::new(), Vec::new());
        let complex = case.charges == ChargeKind::Complex;
        for v in 0..case.vectors as u64 {
            match case.density {
                Density::Random => {
                    let mut rng = SplitMix64::new(case.seed + 1 + v);
                    re.push(points::charges(&mut rng, n));
                    im.push(if complex {
                        points::charges(&mut rng, n)
                    } else {
                        Vec::new()
                    });
                }
                Density::PlaneWave => {
                    assert!(complex, "a plane wave's trace needs complex charges");
                    let phase = |x: &[f64; 3]| {
                        case.k.0 * (0..3).map(|a| PLANE_WAVE_DIRECTION[a] * x[a]).sum::<f64>()
                    };
                    re.push(points.iter().map(|x| phase(x).cos()).collect());
                    im.push(points.iter().map(|x| phase(x).sin()).collect());
                }
                Density::Constant => {
                    re.push(vec![1.0; n]);
                    im.push(if complex { vec![0.0; n] } else { Vec::new() });
                }
            }
        }
        let (mut dipole_re, mut dipole_im) = (Vec::new(), Vec::new());
        if case.sources.has_dipoles() {
            let triples =
                |values: Vec<f64>| -> Vec<[f64; 3]> { values.as_chunks::<3>().0.to_vec() };
            match case.moments {
                Moments::Random => {
                    let mut rng = SplitMix64::new(case.seed + DIPOLE_SEED_OFFSET);
                    dipole_re = triples(points::charges(&mut rng, 3 * n));
                    if complex {
                        dipole_im = triples(points::charges(&mut rng, 3 * n));
                    }
                }
                Moments::Normal => {
                    let centre: [f64; 3] =
                        std::array::from_fn(|a| 0.5 * (DOMAIN[a] + DOMAIN[a + 3]));
                    let unit = |x: &[f64; 3]| -> [f64; 3] {
                        let r: [f64; 3] = std::array::from_fn(|a| x[a] - centre[a]);
                        let length = (r[0] * r[0] + r[1] * r[1] + r[2] * r[2]).sqrt();
                        assert!(
                            length > 0.0,
                            "normal moments need no point at the domain's centre"
                        );
                        r.map(|c| c / length)
                    };
                    let along = |mu: &[f64]| -> Vec<[f64; 3]> {
                        points
                            .iter()
                            .zip(mu)
                            .map(|(x, &m)| unit(x).map(|c| m * c))
                            .collect()
                    };
                    dipole_re = along(&re[0]);
                    if complex {
                        dipole_im = along(&im[0]);
                    }
                }
            }
        }
        Self {
            points,
            sample: order,
            re,
            im,
            sources: case.sources,
            dipole_re,
            dipole_im,
        }
    }

    /// The number of points N.
    pub fn len(&self) -> usize {
        self.points.len()
    }

    /// Whether the problem has no points.
    pub fn is_empty(&self) -> bool {
        self.points.is_empty()
    }

    /// The positions of the points that rank `rank` of `size` passes: a contiguous block,
    /// the first N mod P ranks one point more.
    pub fn block(&self, rank: usize, size: usize) -> Range<usize> {
        let (n, size) = (self.len(), size.max(1));
        let (base, extra) = (n / size, n % size);
        let start = rank * base + rank.min(extra);
        start..start + base + usize::from(rank < extra)
    }

    /// The moments as complex numbers in f64 (Im d = 0 for real moments; empty without dipoles).
    pub fn complex_dipoles(&self) -> Vec<[Complex<f64>; 3]> {
        self.dipole_re
            .iter()
            .enumerate()
            .map(|(i, re)| {
                let im = self.dipole_im.get(i).copied().unwrap_or([0.0; 3]);
                std::array::from_fn(|a| Complex::new(re[a], im[a]))
            })
            .collect()
    }

    /// Charge vector v as complex numbers in f64 (Im q = 0 for real charges).
    pub fn complex_charges(&self, v: usize) -> Vec<Complex<f64>> {
        let im = &self.im[v];
        self.re[v]
            .iter()
            .enumerate()
            .map(|(i, &re)| Complex::new(re, im.get(i).copied().unwrap_or(0.0)))
            .collect()
    }

    /// A 64-bit fingerprint of everything the oracle reads (Helmholtz CH9.1a1): N, the sample, the
    /// source type, every point's coordinates and every charge's and moment's bits, each mixed with
    /// its place, so that two problems with one value apart differ. O(N × vectors).
    pub fn fingerprint(&self) -> u64 {
        let mut state = mix(SEED ^ 0x0F1C_5EED);
        let mut absorb = |tag: u64, value: u64| {
            state = mix(state ^ mix(tag).wrapping_add(value));
        };
        absorb(1, self.points.len() as u64);
        absorb(2, self.sample.len() as u64);
        absorb(
            3,
            u64::from(self.sources.has_charges()) | (u64::from(self.sources.has_dipoles()) << 1),
        );
        for (j, &s) in self.sample.iter().enumerate() {
            absorb(4 ^ ((j as u64) << 8), s as u64);
        }
        for (i, x) in self.points.iter().enumerate() {
            for (a, c) in x.iter().enumerate() {
                absorb(5 ^ ((i as u64) << 8) ^ ((a as u64) << 4), c.to_bits());
            }
        }
        for (v, (re, im)) in self.re.iter().zip(&self.im).enumerate() {
            absorb(
                6 ^ ((v as u64) << 4),
                (re.len() as u64) | ((im.len() as u64) << 32),
            );
            for (i, q) in re.iter().enumerate() {
                absorb(7 ^ ((i as u64) << 8) ^ ((v as u64) << 4), q.to_bits());
            }
            for (i, q) in im.iter().enumerate() {
                absorb(8 ^ ((i as u64) << 8) ^ ((v as u64) << 4), q.to_bits());
            }
        }
        for (tag, moments) in [(9u64, &self.dipole_re), (10, &self.dipole_im)] {
            absorb(tag, moments.len() as u64);
            for (i, d) in moments.iter().enumerate() {
                for (a, c) in d.iter().enumerate() {
                    absorb(tag ^ ((i as u64) << 8) ^ ((a as u64) << 4), c.to_bits());
                }
            }
        }
        state
    }
}

/// The first bytes of an oracle cache file ([`Oracle::cached`], Helmholtz CH9.1a1).
pub const ORACLE_CACHE_MAGIC: &[u8; 8] = b"NDHORC01";

/// Where [`Oracle::cached`] took the oracle from.
#[derive(Clone, Debug, PartialEq)]
pub enum OracleSource {
    /// Computed ([`Oracle::sharded`]) in `seconds` (wall, rank 0's); `written` is `Ok` with the
    /// file rank 0 wrote, or the reason it could not (the oracle is valid either way; the other
    /// ranks report `Ok`).
    Computed {
        /// Wall seconds of [`Oracle::sharded`].
        seconds: f64,
        /// The cache file written, or why not.
        written: Result<PathBuf, String>,
    },
    /// Read from this cache file, on every rank.
    Read(PathBuf),
}

/// An oracle cache file that exists but does not hold the oracle its name stands for (a collision
/// or a corrupt file): refused on every rank, never recomputed silently.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct OracleCacheError {
    /// The file.
    pub path: PathBuf,
    /// What disagreed (on this rank; `"another rank"` where only another rank found it).
    pub reason: String,
}

impl std::fmt::Display for OracleCacheError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "the oracle cache {} is refused: {}",
            self.path.display(),
            self.reason
        )
    }
}

impl std::error::Error for OracleCacheError {}

/// The key of the oracle of `problem` at `k` (with or without gradients): the mix of
/// [`Problem::fingerprint`], k's bits, the gradients flag and `tetraleaf_math::CONVENTION_VERSION` (so
/// that a changed convention reads no earlier file; Helmholtz CH9.1a1).
pub fn oracle_key(k: Complex<f64>, problem: &Problem, gradients: bool) -> u64 {
    let mut key = mix(problem.fingerprint() ^ 0x0AC1_E000);
    for (tag, value) in [
        (1u64, k.re.to_bits()),
        (2, k.im.to_bits()),
        (3, u64::from(gradients)),
        (4, u64::from(tetraleaf_math::CONVENTION_VERSION)),
    ] {
        key = mix(key ^ mix(tag).wrapping_add(value));
    }
    key
}

/// The cache file of the oracle of `problem` at `k` in `dir`: `oracle-<key as 16 hex digits>.bin`.
pub fn oracle_path(dir: &Path, k: Complex<f64>, problem: &Problem, gradients: bool) -> PathBuf {
    dir.join(format!(
        "oracle-{:016x}.bin",
        oracle_key(k, problem, gradients)
    ))
}

/// The exact potentials and gradients at the sampled targets, per vector, in f64, with
/// 1/(4π).
#[derive(Clone, Debug, PartialEq)]
pub struct Oracle {
    /// φ per vector and sampled target.
    pub potential: Vec<Vec<Complex<f64>>>,
    /// ∇φ per vector and sampled target (empty without gradients).
    pub gradient: Vec<Vec<[Complex<f64>; 3]>>,
}

impl Oracle {
    /// The oracle of `problem` at k, at the sampled targets with positions `targets` in
    /// `problem.sample`, on `threads` threads (each a contiguous share of the targets, so
    /// the values do not depend on the thread count). O(m N n_targets). With dipoles
    /// (Helmholtz CH9.0b2) `direct_sum_dipoles` of the moments, added to the charges' sum where
    /// the sources have charges too.
    pub fn of_samples(
        k: Complex<f64>,
        problem: &Problem,
        targets: &[usize],
        gradients: bool,
        threads: usize,
    ) -> Self {
        let points: Vec<[f64; 3]> = targets
            .iter()
            .map(|&s| problem.points[problem.sample[s]])
            .collect();
        let chunk = points.len().div_ceil(threads.max(1)).max(1);
        let (mut potential, mut gradient) = (Vec::new(), Vec::new());
        let dipoles = problem.complex_dipoles();
        let (with_charges, with_dipoles) =
            (problem.sources.has_charges(), problem.sources.has_dipoles());
        for v in 0..problem.re.len() {
            let charges = problem.complex_charges(v);
            let mut phi = vec![Complex::new(0.0, 0.0); points.len()];
            let mut grad =
                vec![[Complex::new(0.0, 0.0); 3]; if gradients { points.len() } else { 0 }];
            thread::scope(|scope| {
                let mut grad_chunks = grad.chunks_mut(chunk);
                for (x, phi) in points.chunks(chunk).zip(phi.chunks_mut(chunk)) {
                    let mut grad = grad_chunks.next();
                    let (sources, charges, dipoles) = (&problem.points, &charges, &dipoles);
                    scope.spawn(move || {
                        if with_charges {
                            direct_sum(k, sources, charges, x, phi, grad.as_deref_mut());
                        }
                        if with_dipoles {
                            direct_sum_dipoles(k, sources, dipoles, x, phi, grad);
                        }
                    });
                }
            });
            // The direct sum leaves out 1/(4π); the FMM's output includes it (§3.15).
            let scale = 1.0 / (4.0 * std::f64::consts::PI);
            potential.push(phi.into_iter().map(|v| v * scale).collect());
            gradient.push(grad.into_iter().map(|g| g.map(|v| v * scale)).collect());
        }
        Self {
            potential,
            gradient,
        }
    }

    /// [`of_samples`](Self::of_samples) of every sampled target, computed once over the
    /// ranks of `comm`: each rank every P-th sample from its rank, and all-reduces (sums,
    /// zeros elsewhere) give every rank the whole oracle, the values of one rank bit for
    /// bit.
    ///
    /// # Collective operation
    ///
    /// On `comm`, every rank with the same arguments.
    pub fn sharded<C: CommunicatorCollectives>(
        k: Complex<f64>,
        problem: &Problem,
        gradients: bool,
        threads: usize,
        comm: &C,
    ) -> Self {
        let (rank, size) = (comm.rank() as usize, comm.size() as usize);
        let n = problem.sample.len();
        let mine: Vec<usize> = (rank..n).step_by(size).collect();
        let part = Self::of_samples(k, problem, &mine, gradients, threads);
        let (mut potential, mut gradient) = (Vec::new(), Vec::new());
        for v in 0..part.potential.len() {
            let width = if gradients { 8 } else { 2 };
            let mut local = vec![0.0f64; width * n];
            for (j, &s) in mine.iter().enumerate() {
                let phi = part.potential[v][j];
                local[width * s] = phi.re;
                local[width * s + 1] = phi.im;
                if gradients {
                    for (a, g) in part.gradient[v][j].iter().enumerate() {
                        local[width * s + 2 + 2 * a] = g.re;
                        local[width * s + 3 + 2 * a] = g.im;
                    }
                }
            }
            let mut all = vec![0.0f64; width * n];
            comm.all_reduce_into(&local[..], &mut all[..], SystemOperation::sum());
            let values = all.chunks_exact(width);
            potential.push(values.clone().map(|c| Complex::new(c[0], c[1])).collect());
            gradient.push(if gradients {
                values
                    .map(|c| std::array::from_fn(|a| Complex::new(c[2 + 2 * a], c[3 + 2 * a])))
                    .collect()
            } else {
                Vec::new()
            });
        }
        Self {
            potential,
            gradient,
        }
    }

    /// [`sharded`](Self::sharded), kept in `dir` for reuse (Helmholtz CH9.1a1: the sampled direct
    /// sums do not depend on our code). The file [`oracle_path`] is read on every rank where it
    /// exists and its header holds the same key, N, samples, vectors, gradients and k; where no rank
    /// finds it, the oracle is computed and rank 0 writes it (a temporary file, then a rename, so a
    /// killed launch leaves none half written). The values are the computed ones bit for bit either
    /// way. A file whose header disagrees is an [`OracleCacheError`] on every rank. `dir` is created
    /// where missing.
    ///
    /// # Collective operation
    ///
    /// On `comm`, every rank with the same arguments: one all-reduce decides on every rank, then
    /// [`sharded`](Self::sharded)'s where the oracle is computed.
    pub fn cached<C: CommunicatorCollectives>(
        dir: &Path,
        k: Complex<f64>,
        problem: &Problem,
        gradients: bool,
        threads: usize,
        comm: &C,
    ) -> Result<(Self, OracleSource), OracleCacheError> {
        let key = oracle_key(k, problem, gradients);
        let path = oracle_path(dir, k, problem, gradients);
        // 0: read; 1: absent; 2: refused.
        let (status, read, reason) = match std::fs::read(&path) {
            Err(error) if error.kind() == std::io::ErrorKind::NotFound => (1u32, None, None),
            Err(error) => (2, None, Some(error.to_string())),
            Ok(bytes) => match Self::from_cache_bytes(&bytes, key, problem, k, gradients) {
                Ok(oracle) => (0, Some(oracle), None),
                Err(reason) => (2, None, Some(reason)),
            },
        };
        let mut worst = 0u32;
        comm.all_reduce_into(&status, &mut worst, SystemOperation::max());
        match (worst, read) {
            (0, Some(oracle)) => Ok((oracle, OracleSource::Read(path))),
            (2, _) => Err(OracleCacheError {
                path,
                reason: reason.unwrap_or_else(|| "another rank".to_owned()),
            }),
            _ => {
                let start = Instant::now();
                let oracle = Self::sharded(k, problem, gradients, threads, comm);
                let seconds = start.elapsed().as_secs_f64();
                let written = if comm.rank() == 0 {
                    oracle.write_cache(dir, &path, key, problem, k, gradients)
                } else {
                    Ok(path)
                };
                Ok((oracle, OracleSource::Computed { seconds, written }))
            }
        }
    }

    /// The cache file's bytes: [`ORACLE_CACHE_MAGIC`], then little-endian u64s key, N, samples,
    /// vectors, gradients (0 or 1), the bits of Re k and Im k, then per vector and sampled target φ
    /// (re, im) and, with gradients, ∇φ (re, im per axis) as f64 bits.
    fn cache_bytes(
        &self,
        key: u64,
        problem: &Problem,
        k: Complex<f64>,
        gradients: bool,
    ) -> Vec<u8> {
        let mut bytes = ORACLE_CACHE_MAGIC.to_vec();
        for value in Self::cache_header(key, problem, k, gradients) {
            bytes.extend_from_slice(&value.to_le_bytes());
        }
        for v in 0..self.potential.len() {
            for (s, phi) in self.potential[v].iter().enumerate() {
                bytes.extend_from_slice(&phi.re.to_le_bytes());
                bytes.extend_from_slice(&phi.im.to_le_bytes());
                if gradients {
                    for g in &self.gradient[v][s] {
                        bytes.extend_from_slice(&g.re.to_le_bytes());
                        bytes.extend_from_slice(&g.im.to_le_bytes());
                    }
                }
            }
        }
        bytes
    }

    /// The header's u64s after the magic.
    fn cache_header(key: u64, problem: &Problem, k: Complex<f64>, gradients: bool) -> [u64; 7] {
        [
            key,
            problem.len() as u64,
            problem.sample.len() as u64,
            problem.re.len() as u64,
            u64::from(gradients),
            k.re.to_bits(),
            k.im.to_bits(),
        ]
    }

    /// The oracle in a cache file's `bytes`, or what disagrees with the expected header.
    fn from_cache_bytes(
        bytes: &[u8],
        key: u64,
        problem: &Problem,
        k: Complex<f64>,
        gradients: bool,
    ) -> Result<Self, String> {
        let names = [
            "key",
            "N",
            "samples",
            "vectors",
            "gradients",
            "Re k",
            "Im k",
        ];
        let expected = Self::cache_header(key, problem, k, gradients);
        let header = 8 + 8 * expected.len();
        if bytes.len() < header || &bytes[..8] != ORACLE_CACHE_MAGIC {
            return Err("no oracle cache header".to_owned());
        }
        let word = |i: usize| u64::from_le_bytes(bytes[i..i + 8].try_into().expect("8 bytes"));
        for (j, (&want, name)) in expected.iter().zip(names).enumerate() {
            let found = word(8 + 8 * j);
            if found != want {
                return Err(format!("its {name} is {found:#x}, expected {want:#x}"));
            }
        }
        let (vectors, samples) = (problem.re.len(), problem.sample.len());
        let width = if gradients { 8 } else { 2 };
        if bytes.len() != header + 8 * width * samples * vectors {
            return Err(format!(
                "{} bytes, expected {}",
                bytes.len(),
                header + 8 * width * samples * vectors
            ));
        }
        let float = |i: usize| f64::from_bits(word(header + 8 * i));
        let (mut potential, mut gradient) = (Vec::new(), Vec::new());
        for v in 0..vectors {
            let at = |s: usize, c: usize| float((v * samples + s) * width + c);
            potential.push(
                (0..samples)
                    .map(|s| Complex::new(at(s, 0), at(s, 1)))
                    .collect(),
            );
            gradient.push(if gradients {
                (0..samples)
                    .map(|s| {
                        std::array::from_fn(|a| Complex::new(at(s, 2 + 2 * a), at(s, 3 + 2 * a)))
                    })
                    .collect()
            } else {
                Vec::new()
            });
        }
        Ok(Self {
            potential,
            gradient,
        })
    }

    /// Writes the cache file (rank 0): a temporary file beside it, then a rename.
    fn write_cache(
        &self,
        dir: &Path,
        path: &Path,
        key: u64,
        problem: &Problem,
        k: Complex<f64>,
        gradients: bool,
    ) -> Result<PathBuf, String> {
        let temporary = path.with_extension(format!("tmp{}", std::process::id()));
        std::fs::create_dir_all(dir)
            .and_then(|()| std::fs::write(&temporary, self.cache_bytes(key, problem, k, gradients)))
            .and_then(|()| std::fs::rename(&temporary, path))
            .map(|()| path.to_path_buf())
            .map_err(|error| {
                let _ = std::fs::remove_file(&temporary);
                format!("{}: {error}", path.display())
            })
    }
}

/// A 64-bit mix (SplitMix64's finaliser).
fn mix(mut z: u64) -> u64 {
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

/// This rank's part of the rank-invariant checksum of `output` (module documentation),
/// for targets whose global positions start at `first`: the wrapping sum over every value
/// of mix(bits + mix(slot + mix(i))), i the global position and slot the value's place in
/// the target's output (φ columns first, then ∇φ by column and axis). The ranks' parts
/// add up, wrapping, to the checksum of the whole output.
pub fn checksum(output: &Output<f64>, first: usize) -> u64 {
    let n = output.ntargets();
    let columns = output.potential.len() / n.max(1);
    let mut sum = 0u64;
    for i in 0..n {
        let point = mix(SEED ^ (first + i) as u64);
        for o in 0..columns {
            let value = output.potential[o * n + i];
            sum = sum.wrapping_add(mix(value.to_bits().wrapping_add(mix(point ^ o as u64))));
            if let Some(gradient) = &output.gradient {
                for (a, g) in gradient[o * n + i].iter().enumerate() {
                    let slot = (columns + 3 * o + a) as u64;
                    sum = sum.wrapping_add(mix(g.to_bits().wrapping_add(mix(point ^ slot))));
                }
            }
        }
    }
    sum
}

/// The wrapping sum of every rank's `part`.
///
/// # Collective operation
///
/// On `comm`.
pub fn reduce_checksum<C: CommunicatorCollectives>(part: u64, comm: &C) -> u64 {
    let mut parts = vec![0u64; comm.size() as usize];
    comm.all_gather_into(&part, &mut parts[..]);
    parts.into_iter().fold(0, u64::wrapping_add)
}

/// The relative ℓ2 errors of `output` at the sampled targets this rank holds, per vector,
/// [potential, gradient]: the sums of squares of error and reference, summed over the
/// ranks, and their ratios. The last entry is over all vectors together.
///
/// # Collective operation
///
/// On `comm`.
pub fn errors<C: CommunicatorCollectives>(
    output: &Output<f64>,
    problem: &Problem,
    block: &Range<usize>,
    oracle: &Oracle,
    comm: &C,
) -> Vec<[f64; 2]> {
    let vectors = output.vectors();
    // Per vector [φ error², φ reference², ∇φ error², ∇φ reference²].
    let mut sums = vec![0.0f64; 4 * vectors];
    for (s, &position) in problem.sample.iter().enumerate() {
        if !block.contains(&position) {
            continue;
        }
        let i = position - block.start;
        for v in 0..vectors {
            let phi = output.potential_of(v);
            let approx = Complex::new(phi.re[i], phi.im.map_or(0.0, |im| im[i]));
            let exact = oracle.potential[v][s];
            sums[4 * v] += (approx - exact).norm_sqr();
            sums[4 * v + 1] += exact.norm_sqr();
            if let Some(grad) = output.gradient_of(v) {
                for a in 0..3 {
                    let approx = Complex::new(grad.re[i][a], grad.im.map_or(0.0, |im| im[i][a]));
                    let exact = oracle.gradient[v][s][a];
                    sums[4 * v + 2] += (approx - exact).norm_sqr();
                    sums[4 * v + 3] += exact.norm_sqr();
                }
            }
        }
    }
    let mut all = vec![0.0f64; 4 * vectors];
    comm.all_reduce_into(&sums[..], &mut all[..], SystemOperation::sum());
    let ratio = |e: f64, r: f64| if r > 0.0 { (e / r).sqrt() } else { 0.0 };
    let mut rows: Vec<[f64; 2]> = all
        .as_chunks::<4>()
        .0
        .iter()
        .map(|c| [ratio(c[0], c[1]), ratio(c[2], c[3])])
        .collect();
    let total = |j: usize| all.iter().skip(j).step_by(4).sum::<f64>();
    rows.push([ratio(total(0), total(1)), ratio(total(2), total(3))]);
    rows
}

/// The crossovers of [`HelmholtzM2l::Auto`] that choose differently on a tree of `degrees`
/// (Helmholtz CH3.2d's sweep): `usize::MAX` (every level with tables), then each distinct
/// p_l of the levels with M2L (≥ 2) but the largest, descending, then one below the
/// smallest (Rotation on every level). Empty without a level of M2L.
pub fn sweep_crossovers(degrees: &[usize]) -> Vec<usize> {
    let mut distinct: Vec<usize> = degrees.iter().skip(2).copied().collect();
    distinct.sort_unstable();
    distinct.dedup();
    let Some(&smallest) = distinct.first() else {
        return Vec::new();
    };
    distinct.pop();
    std::iter::once(usize::MAX)
        .chain(distinct.into_iter().rev())
        .chain(smallest.checked_sub(1))
        .collect()
}

/// One level's share of the build of the RCR tables (Helmholtz CH2.2a; `tetraleaf_tables::
/// helmholtz::store::LevelBuild` with the level's wavenumber and degrees), or of an M2L family's
/// tables ([`FamilyTables`], Helmholtz CH2.2b3b): the parts its tables hold, built or
/// reused, are the same on every rank (each builds every level), the seconds and bytes the
/// largest rank's.
#[derive(Clone, Debug, PartialEq)]
pub struct TableLevel {
    /// k̂_l = k r_l, (Re, Im).
    pub k_hat: (f64, f64),
    /// The degree p_l of the level's translations.
    pub degree: usize,
    /// The degree q_l of its expansions and M2L.
    pub m2l_degree: usize,
    /// The parts built, the largest rank's.
    pub built: usize,
    /// The parts reused (from the store, or from another level of the build), the largest
    /// rank's.
    pub reused: usize,
    /// The built parts' thread-seconds, the largest rank's.
    pub seconds: f64,
    /// The level's bytes, the largest rank's.
    pub bytes: usize,
    /// The parts built, summed over the ranks (Helmholtz CH8.4): under the tables per node the
    /// node's builds, each rank its share; per rank, every rank's.
    pub built_total: usize,
    /// The parts reused, summed over the ranks (Helmholtz CH8.4).
    pub reused_total: usize,
    /// The built parts' thread-seconds, summed over the ranks (Helmholtz CH8.4).
    pub seconds_total: f64,
    /// The modelled seconds of the level's tables (Helmholtz CH4.7b1b;
    /// `HelmholtzOperator::modelled_table_builds` with the class's `TableBuildCosts`), the largest
    /// rank's; `None` for the RCR tables (not modelled with their translations).
    pub modelled: Option<f64>,
}

/// The build of the RCR tables per level (Helmholtz CH2.2a), reduced over the ranks
/// ([`TableLevel`]), and the store's bytes, the largest rank's (`None` without a store).
fn table_levels<T: SimdScalar + Equivalence + Default, C: CommunicatorCollectives>(
    fmm: &HelmholtzFmm<'_, T, C>,
    comm: &C,
) -> (Vec<TableLevel>, Option<usize>) {
    let (levels, _) = reduce_table_build(fmm, fmm.report().table_build(), None, comm);
    (levels, store_bytes(fmm.report().table_store_bytes(), comm))
}

/// `bytes` of this rank's store, the largest rank's (`None` without a store).
fn store_bytes<C: CommunicatorCollectives>(bytes: Option<usize>, comm: &C) -> Option<usize> {
    let local = bytes.map_or(-1.0, |b| b as f64);
    let mut largest = 0.0f64;
    comm.all_reduce_into(&local, &mut largest, SystemOperation::max());
    (largest >= 0.0).then_some(largest as usize)
}

/// `report`, a build per level of one of the FMM's table families, reduced over the ranks
/// ([`TableLevel`], with the level's k̂_l and degrees of the RCR tables), and the store's bytes
/// after it, the largest rank's (`None` without a store).
fn reduce_table_build<T: SimdScalar + Equivalence + Default, C: CommunicatorCollectives>(
    fmm: &HelmholtzFmm<'_, T, C>,
    report: &TableBuild,
    modelled: Option<&[f64]>,
    comm: &C,
) -> (Vec<TableLevel>, Option<usize>) {
    let modelled = modelled.map(|local| {
        let mut largest = vec![0.0f64; local.len()];
        comm.all_reduce_into(local, &mut largest[..], SystemOperation::max());
        largest
    });
    let tables = fmm.report().operator().tables();
    let local: Vec<f64> = report
        .levels
        .iter()
        .flat_map(|l| {
            [
                l.built as f64,
                l.reused as f64,
                l.seconds.as_secs_f64(),
                l.bytes as f64,
            ]
        })
        .chain([report.store_bytes.map_or(-1.0, |b| b as f64)])
        .collect();
    let mut largest = vec![0.0f64; local.len()];
    comm.all_reduce_into(&local[..], &mut largest[..], SystemOperation::max());
    let mut total = vec![0.0f64; local.len()];
    comm.all_reduce_into(&local[..], &mut total[..], SystemOperation::sum());
    let levels = largest[..4 * report.levels.len()]
        .chunks(4)
        .zip(total.chunks(4))
        .enumerate()
        .map(|(l, (v, t))| {
            let k = tables.k_hat(l);
            TableLevel {
                k_hat: (k.re, k.im),
                degree: tables.degree(l),
                m2l_degree: tables.m2l_degree(l),
                built: v[0] as usize,
                reused: v[1] as usize,
                seconds: v[2],
                bytes: v[3] as usize,
                built_total: t[0] as usize,
                reused_total: t[1] as usize,
                seconds_total: t[2],
                modelled: modelled.as_ref().and_then(|m| m.get(l).copied()),
            }
        })
        .collect();
    let store = *largest.last().expect("the store's entry");
    (levels, (store >= 0.0).then_some(store as usize))
}

/// A table family of the M2L besides the RCR tables (Helmholtz CH2.2b3b), in the order the
/// operator builds them (`HelmholtzOperator::select_tables`: the waves, the matrices, the
/// diagonal form, then the RCR tables).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TableFamily {
    /// The exponential M2L's tables (`HelmholtzReport::plane_wave_table_build`).
    PlaneWaves,
    /// The dense, class or batched M2L's matrices, Classes' transforms included
    /// (`HelmholtzReport::matrix_table_build`).
    Matrices,
    /// The diagonal form's transfer functions and conversions
    /// (`HelmholtzReport::diagonal_table_build`).
    Diagonal,
}

impl TableFamily {
    /// The families in the operator's build order.
    pub const ALL: [TableFamily; 3] = [
        TableFamily::PlaneWaves,
        TableFamily::Matrices,
        TableFamily::Diagonal,
    ];

    /// The family's name in the example's table "M2L tables by level".
    pub fn name(self) -> &'static str {
        match self {
            TableFamily::PlaneWaves => "waves",
            TableFamily::Matrices => "matrices",
            TableFamily::Diagonal => "diagonal",
        }
    }
}

/// One family's build of its tables per level (Helmholtz CH2.2b3b), reduced over the ranks as
/// [`Row::table_levels`] is: a [`TableLevel`] per level of the tree (no parts on the levels
/// without the family; k̂_l, p_l and q_l the level's, as the RCR tables have them, not a raised
/// level's degree), and the store's bytes after the family's build.
#[derive(Clone, Debug, PartialEq)]
pub struct FamilyTables {
    /// The family.
    pub family: TableFamily,
    /// Per level, as [`TableLevel`] says.
    pub levels: Vec<TableLevel>,
    /// The store's bytes after this family's build, the largest rank's, if the case had one.
    pub store_bytes: Option<usize>,
}

/// The builds of the M2L families' tables per level, reduced over the ranks
/// ([`FamilyTables`], in [`TableFamily::ALL`]'s order).
fn family_tables<T: SimdScalar + Equivalence + Default, C: CommunicatorCollectives>(
    fmm: &HelmholtzFmm<'_, T, C>,
    comm: &C,
) -> Vec<FamilyTables> {
    // The model of the run's machine class (Helmholtz CH4.7b1b), as the cost model's.
    let isa = match fmm.report().p2p_kernel() {
        P2pChoice::Isa(isa) => isa,
        _ => Isa::detect(),
    };
    let modelled = fmm
        .report()
        .operator()
        .modelled_table_builds(&table_build_costs(isa));
    TableFamily::ALL
        .into_iter()
        .map(|family| {
            let (report, modelled) = match family {
                TableFamily::PlaneWaves => {
                    (fmm.report().plane_wave_table_build(), &modelled.plane_waves)
                }
                TableFamily::Matrices => (fmm.report().matrix_table_build(), &modelled.matrices),
                TableFamily::Diagonal => (fmm.report().diagonal_table_build(), &modelled.diagonal),
            };
            let (levels, store_bytes) = reduce_table_build(fmm, report, Some(modelled), comm);
            FamilyTables {
                family,
                levels,
                store_bytes,
            }
        })
        .collect()
}

/// The outcome of one [`Case`] at one thread count.
#[derive(Clone, Debug, PartialEq)]
pub struct Row {
    /// The rayon threads per rank.
    pub threads: usize,
    /// The P2P kernel that ran (never `Auto`).
    pub p2p: P2pChoice,
    /// Whether P2M and L2P ran the batched kernels (`HelmholtzOperator::leaves_batched`; Helmholtz
    /// CH4.9a2b, CH4.9b2).
    pub leaves_batched: bool,
    /// The M2L setting.
    pub m2l: HelmholtzM2l,
    /// The batched M2L's multiply–add mode.
    pub m2l_mul_add: MulAdd,
    /// The agreed crossover degree under [`HelmholtzM2l::Auto`], else `None`.
    pub m2l_max_degree: Option<usize>,
    /// The agreed smallest degree of Auto's exponential M2L, `None` unless
    /// [`Case::auto_plane_wave`] (Helmholtz CH6.2h).
    pub m2l_plane_wave_min_degree: Option<usize>,
    /// Per level, whether its M2L ran the setting's tables, Dense, Classes, Batched or the
    /// exponential M2L (else RCR).
    pub dense_levels: Vec<bool>,
    /// The bytes of the dense, class or batched M2L tables per rank, plus under
    /// [`HelmholtzM2l::PlaneWave`] (or Auto with [`Case::auto_plane_wave`]) the exponential
    /// M2L's tables and buffers (`plane_wave_bytes`).
    pub dense_bytes: usize,
    /// Per level, the precision of its quadrature under [`HelmholtzM2l::PlaneWave`] (and
    /// under Auto with [`Case::auto_plane_wave`]), `None` where it ran another M2L.
    pub plane_wave: Vec<Option<Precision>>,
    /// The bytes of the exponential M2L's waves buffer per rank (part of `dense_bytes`;
    /// Helmholtz CH6.2a).
    pub plane_wave_buffer: usize,
    /// The exponential M2L's level calls, chunks and waves computed in the evaluation, this
    /// rank's (Helmholtz CH6.2a).
    pub plane_wave_counts: PlaneWaveCounts,
    /// The lateral reach of the quadratures' α counts as built (Helmholtz CH6.2e): the region's
    /// corner `RHO_MAX`, kept as a column for the earlier reports' scripts.
    pub plane_wave_reach: f64,
    /// How merge and shift split over the threads (Helmholtz CH6.2f).
    pub plane_wave_split: PlaneWaveSplit,
    /// Which operators of a raised level ran at the raised degree (Helmholtz CH6.1h).
    pub plane_wave_raise: PlaneWaveRaise,
    /// Per level, the degree of its translations to and from its parent level
    /// (`HelmholtzOperator::translation_degree`): `degrees`' but on the levels
    /// [`PlaneWaveRaise::Leaves`] and [`PlaneWaveRaise::M2l`] keep at the degree given
    /// (Helmholtz CH6.1h).
    pub translation_degrees: Vec<usize>,
    /// Per level, the tolerance by which its waves take their precision, resolving degree and
    /// raise form (`HelmholtzOperator::plane_wave_tolerance`; Helmholtz CH2.1d2b): on Yukawa the
    /// degree rule's term's ε_l, kept at min(ε, 10⁻⁸) or above, else ε; `None` with named
    /// degrees. Defined on every level, with waves or not.
    pub plane_wave_tolerances: Vec<Option<f64>>,
    /// Per level, its waves per direction Σₖ Nₖ under [`HelmholtzM2l::PlaneWave`], 0 where
    /// it ran RCR (and under every other setting; Helmholtz CH6.2e).
    pub plane_wave_waves: Vec<usize>,
    /// Per level, Auto's choice on Yukawa where the level was a candidate for the waves
    /// (`HelmholtzOperator::yukawa_wave_choice`, Helmholtz CH2.1d3b: the wave count, the waves'
    /// degree, the cost model's waves and other M2L in thread-ns, and whether it kept the waves),
    /// `None` elsewhere and under every other setting.
    pub yukawa_waves: Vec<Option<YukawaWaveChoice>>,
    /// The ranks.
    pub ranks: usize,
    /// The levels of the tree.
    pub levels: usize,
    /// The leaf rule's minimum leaf level.
    pub min_leaf_level: usize,
    /// The degree of every level.
    pub degrees: Vec<usize>,
    /// The circumradius √3 r_l of every level's boxes in the domain of the FMM (the
    /// points' bounding cube unless named), for x = Re(k) a_l (Helmholtz CH3.3).
    pub circumradii: Vec<f64>,
    /// The leaves of the tree, summed over the ranks.
    pub leaves: usize,
    /// The most points in a leaf.
    pub max_leaf_points: usize,
    /// The octree's refinement target as built (`HelmholtzFmm::max_points_per_leaf`;
    /// Helmholtz CH4.0d3).
    pub max_points_per_leaf: usize,
    /// The maximum leaf width in wavelengths as built (`HelmholtzReport::c_leaf`; Helmholtz
    /// CH4.0d3).
    pub c_leaf: f64,
    /// Per level, its leaves and the leaves holding a source or a target, summed over the
    /// ranks (`HelmholtzReport::leaves_by_level`; Helmholtz CH4.0d3).
    pub leaves_by_level: Vec<[usize; 2]>,
    /// Per level, the level calls' seconds of the kinds of
    /// P2M, M2M, L2L, L2P, P2L and M2P, in this order, in the last evaluation, each the slowest
    /// rank's (`HelmholtzFmm::kind_timings`; Helmholtz CH4.0d3).
    pub kind_seconds: Vec<[f64; 6]>,
    /// Per level, the plan's X entries (P2L, leaves of the next coarser level) and W entries
    /// (M2P, boxes of the next finer level), summed over the ranks (Helmholtz CH4.0d3).
    pub far_leaf_entries: Vec<[usize; 2]>,
    /// Per level, the point interactions of P2L and M2P, [Σ_X n_s, Σ_W n_t], summed over the
    /// ranks (`HelmholtzReport::far_interactions`; Helmholtz CH4.0d3).
    pub far_interactions: Vec<[u64; 2]>,
    /// The W and X pairs' near rule as built (Helmholtz CH4.0d3).
    pub near_wx: WxNear,
    /// The W pairs between leaves the rule offered and converted, and the X pairs, summed
    /// over the ranks (`NearPairs`' W and X fields; Helmholtz CH4.0d3).
    pub wx_near: [usize; 4],
    /// The build, seconds (slowest rank).
    pub build: f64,
    /// The build by part, seconds, each the slowest rank's, in the order of [`BUILD_PARTS`]
    /// (`HelmholtzFmm::build_timings`; Helmholtz CH4.0h). The operator includes its tables.
    pub build_parts: [f64; BUILD_PARTS.len()],
    /// The evaluation, seconds (slowest rank); the last of [`Case::evaluations`].
    pub evaluate: f64,
    /// The first evaluation, seconds (slowest rank); `evaluate` with one evaluation.
    pub first_evaluate: f64,
    /// Per level, the M2L level calls' seconds in the last evaluation, the slowest rank's
    /// (`HelmholtzFmm::kind_timings`; Helmholtz CH6.2b).
    pub m2l_seconds: Vec<f64>,
    /// Per level, whether the M2L's rotation blocks are stored
    /// (`HelmholtzTables::m2l_blocks_stored`, Helmholtz CH4.0e); else they are formed per V
    /// pair. The same on every rank (the tables follow the global degrees and the budget).
    pub m2l_blocks_stored: Vec<bool>,
    /// How the Rotation M2L's level calls split, as built (`HelmholtzOperator::rcr_split`;
    /// Helmholtz CH4.0i).
    pub rcr_split: RcrSplit,
    /// Per level, whether the M2L's level calls of the last evaluation ran by pairs on some
    /// rank (`HelmholtzOperator::rcr_counts`; Helmholtz CH4.0i).
    pub rcr_by_pairs: Vec<bool>,
    /// Per level, the exponential M2L's passes in the last evaluation, [waves, merge and
    /// shift] seconds, each the slowest rank's (`HelmholtzOperator::plane_wave_times`;
    /// Helmholtz CH6.2d); zero where no level call ran merge and shift.
    pub plane_wave_seconds: Vec<[f64; 2]>,
    /// Per level, merge and shift's thread-seconds in the last evaluation, [busy, shifts,
    /// children, conversions], each the slowest rank's (`PlaneWaveTimes`' parts; Helmholtz
    /// CH6.2f): busy over merge and shift's seconds is the threads it kept busy.
    pub plane_wave_parts: Vec<[f64; 4]>,
    /// Per level, the V-list pairs of the plan, each target counted on the rank that owns it
    /// and summed over the ranks: the same on every rank count (Helmholtz CH6.2b).
    pub v_pairs: Vec<usize>,
    /// Per level, its boxes, each counted on the rank that owns it and summed over the ranks
    /// (Helmholtz CH4.0): with `v_pairs` the level's `LevelShape`.
    pub v_targets: Vec<usize>,
    /// Per level, the estimate m̂ of Batched's columns per table read from the level's
    /// shape (`LevelShape::batched_columns`, Helmholtz CH4.0), which Auto's term reads.
    pub batched_columns: Vec<f64>,
    /// Per level, the (block, offset) visits of Batched's level call at blocks of 64 rows,
    /// counted on each rank over the targets it owns and summed over the ranks (Helmholtz
    /// CH4.0): on one rank the level call's own count, so `v_pairs` over it is the exact
    /// columns per table read that m̂ estimates.
    pub block_visits: Vec<usize>,
    /// Whether Auto read the levels' V lists (Helmholtz CH4.0).
    pub batched_term: bool,
    /// The width of Batched's blocks if named (Helmholtz CH4.0).
    pub m2l_block_targets: Option<usize>,
    /// Whether the plan had the empty-box rule (Helmholtz CH4.0d1).
    pub empty_boxes: bool,
    /// What the empty-box rule left out, summed over the ranks, in the order of
    /// `tetraleaf_plan::empty::EmptyBoxes`' fields: boxes without targets, their V, X and W
    /// entries and L2L rows, then the V, W and M2M entries naming a box without sources (all
    /// zero with the rule off). A box with rows on several ranks (a `Global` box) counts on
    /// each.
    pub left_out: [usize; 8],
    /// The multipoles each rank reads from other ranks (the boxes its V and W rows name that
    /// it does not compute, each once), summed over the ranks: what the reduction, the
    /// replicated top and the multipole exchange deliver (Helmholtz CH4.0d1).
    pub remote_multipoles: usize,
    /// [`remote_multipoles`](Self::remote_multipoles) by the level of the multipole read
    /// (Helmholtz CH2.3c): on a pruned level the zeros the exchanges still move.
    pub remote_multipoles_by_level: Vec<usize>,
    /// The values the exchanges send per evaluation (the reduction's, the replicated top's, the
    /// multipole exchange's and the assigned locals'; `HelmholtzReport::exchange_values`), summed
    /// over the ranks (Helmholtz CH2.3e: without the pruned levels' zeros unless
    /// [`Case::exchange_zeros`]).
    pub exchange_sent: usize,
    /// Per level, the diagonal form's scratch if every V pair of the level ran it (an upper
    /// bound: CH4.3's rule takes fewer pairs; Helmholtz CH4.1b), each rank's under its share
    /// of `DEFAULT_SIGNATURE_NODE_BUDGET` (over `HelmholtzReport::ranks_per_node`) at its degree
    /// and threads, the largest over the ranks.
    pub signature_scratch: Vec<SignatureScratch>,
    /// The V pairs' near rule as built (Helmholtz CH4.0d2).
    pub near_v: VNear,
    /// The V pairs between leaves the rule offered and those it converted, summed over the
    /// ranks (zero offered with the rule off; `NearPairs`' V fields).
    pub v_near: [usize; 2],
    /// The source points the source exchange moves per evaluation, [sent, received], summed
    /// over the ranks (`HelmholtzReport::source_points_exchanged`; Helmholtz CH4.0d2).
    pub source_points: [usize; 2],
    /// Per level, the P2P level calls' seconds in the last evaluation, the slowest rank's
    /// (`HelmholtzFmm::kind_timings`; Helmholtz CH4.0d2).
    pub p2p_seconds: Vec<f64>,
    /// Per level, the near interactions Σ_t n_t Σ_s n_s of its P2P, summed over the ranks
    /// (`HelmholtzReport::near_interactions`; Helmholtz CH4.0d2).
    pub near_interactions: Vec<u64>,
    /// The diagonal M2L's setting as built (Helmholtz CH4.2b2).
    pub diagonal: HelmholtzDiagonal,
    /// The diagonal M2L's transfer functions' build as built (Helmholtz CH4.2c2;
    /// `HelmholtzOperator::diagonal_build`).
    pub diagonal_build_kind: TransferBuild,
    /// The φ step's setting as built (`HelmholtzOperator::phi_step`; Helmholtz CH4.6a2).
    pub phi_step: HelmholtzPhiStep,
    /// Per level, the φ step that ran (`HelmholtzOperator::phi_step_on`; Helmholtz CH4.6a2):
    /// `None` without the diagonal form, the setting's, or the product where the ranks'
    /// FFT builds or plans differ (the build's agreement), the same on every rank.
    pub phi_steps: Vec<Option<HelmholtzPhiStep>>,
    /// Per level, the offset classes that took the diagonal form (0 where the level has none;
    /// `HelmholtzOperator::diagonal_classes`), the same on every rank.
    pub diagonal_classes: Vec<usize>,
    /// Per level, the V pairs of the last evaluation's diagonal level calls, [diagonal, RCR],
    /// summed over the ranks (`DiagonalCounts`).
    pub diagonal_pairs: Vec<[usize; 2]>,
    /// Per level, the conversions of the last evaluation's diagonal level calls, [S → F
    /// (signatures), F → R (accumulators converted back)], summed over the ranks.
    pub diagonal_conversions: Vec<[usize; 2]>,
    /// Per level, the last evaluation's diagonal level calls' times, [S → F pass, targets'
    /// pass, S → F, pairs, F → R, RCR pairs] seconds (the passes wall, the parts
    /// thread-seconds), each the slowest rank's (`HelmholtzOperator::diagonal_times`).
    pub diagonal_seconds: Vec<[f64; 6]>,
    /// Per level, the build of its transfer functions and of its conversions, seconds, the
    /// slowest rank's (`HelmholtzOperator::diagonal_build_time`; zero without the form).
    pub diagonal_build: Vec<[f64; 2]>,
    /// Per level, one conversion's real multiply-adds (`HelmholtzOperator::
    /// diagonal_multiply_adds`; 0 without the form).
    pub diagonal_multiply_adds: Vec<u64>,
    /// Per level, the diagonal form's time rule as the operator sees it (Helmholtz CH4.3b1):
    /// [k a = Re(k) √3 r_l, the bound's classes at the FMM's tolerance and the build (at the
    /// level's degree as run, the resolving degree on a level the waves raised, which the time
    /// rule keeps; 0 without a tolerance), and the model's seconds of
    /// the level call (thread-ns of `HelmholtzOperator::diagonal_costs` over the ranks ×
    /// threads) with those classes diagonal and by RCR alone, both at that degree, and by the
    /// exponential M2L at its resolving degree (the degree as run where raised, else
    /// `plane_wave_degree(p_l, ε)`)], each on the level's agreed shape
    /// (`HelmholtzOperator::diagonal_shapes`).
    pub diagonal_model: Vec<[f64; 5]>,
    /// The time rule's costs as built, agreed over the ranks (`HelmholtzOperator::diagonal_costs`;
    /// Helmholtz CH4.3b2a), whatever the setting.
    pub diagonal_costs: DiagonalCosts,
    /// Per level, whether the time rule took it from the exponential M2L
    /// (`HelmholtzOperator::taken_from_waves`; Helmholtz CH4.3b2a), the same on every rank.
    pub taken_from_waves: Vec<bool>,
    /// The V rule after the plan as built (`HelmholtzReport::v_after_plan`; Helmholtz CH4.3b2b).
    pub v_after_plan: VAfterPlan,
    /// Per level, the V rule's crossover [before the plan, after it] (`HelmholtzFmm::
    /// v_crossovers` and `v_crossovers_after_plan`, the second the first where nothing was
    /// decided after the plan), agreed over the ranks.
    pub v_crossovers: Vec<[f64; 2]>,
    /// Per level, the W and X rule's crossovers [N_W, N_X] (`HelmholtzReport::wx_crossovers`,
    /// Helmholtz CH2.1d3c1), agreed over the ranks.
    pub wx_crossovers: Vec<[f64; 2]>,
    /// Whether the near rules' constants were named ([`Case::v_costs`] or [`Case::wx_costs`];
    /// Helmholtz CH2.1d3c1), not the machine class's.
    pub near_costs_named: bool,
    /// Whether a crossover rose after the plan, so that the plan was built again
    /// (`HelmholtzReport::replanned`).
    pub replanned: bool,
    /// The V rule's price on raised levels as built (`HelmholtzReport::v_raised_price`; Helmholtz
    /// CH4.3b2d).
    pub v_raised_price: VRaisedPrice,
    /// The V rule's price on Yukawa under Auto as built (`HelmholtzReport::yukawa_v_price`; Helmholtz
    /// CH2.1d3c2).
    pub yukawa_v_price: YukawaVPrice,
    /// Whether `YukawaVPrice::Chosen` built a second plan (`HelmholtzReport::yukawa_replanned`).
    pub yukawa_replanned: bool,
    /// The M2L per level `YukawaVPrice::Chosen` priced the V rule by
    /// (`HelmholtzReport::yukawa_planned_m2l`); empty where it did not apply.
    pub yukawa_planned_m2l: Vec<HelmholtzM2l>,
    /// The pruning as built (`HelmholtzReport::pruning`; Helmholtz CH2.3c).
    pub pruning: Pruning,
    /// The number n of pruned levels, levels 0..n, the same on every rank
    /// (`HelmholtzReport::pruned_levels`; Helmholtz CH2.3c).
    pub pruned_levels: usize,
    /// Per level, the leaves with a V entry and their entries [leaves, pairs] as counted before
    /// the plan, summed over the ranks (`HelmholtzReport::raised_v_shapes`; on the raised levels
    /// under `VRaisedPrice::PerBox`); empty where nothing was counted.
    pub raised_v_shapes: Vec<[u64; 2]>,
    /// Per level the build of the RCR tables (`HelmholtzReport::table_build`; Helmholtz CH2.2a),
    /// [`TableLevel`].
    pub table_levels: Vec<TableLevel>,
    /// The store's bytes after the operator's build of its tables, the largest rank's, if the case
    /// had one (`HelmholtzReport::table_store_bytes`: after the one store build over every family and
    /// level, and its eviction to the cap; Helmholtz CH2.2c).
    pub table_store_bytes: Option<usize>,
    /// The builds of the M2L families' tables per level (Helmholtz CH2.2b3b: the waves', the
    /// matrices' and the diagonal form's, [`FamilyTables`] in [`TableFamily::ALL`]'s order).
    pub family_tables: Vec<FamilyTables>,
    /// The FMM's resident memory over its build and evaluations (Helmholtz CH4.4a), `None`
    /// where some rank cannot reset and read its peak ([`Memory`]).
    pub memory: Option<Memory>,
    /// The relative ℓ2 errors [φ, ∇φ] per vector, then over all vectors.
    pub errors: Vec<[f64; 2]>,
    /// The checksum of the whole output.
    pub checksum: u64,
    /// Each level's regime of proposal §3.6, D, L or H (`HelmholtzReport::regimes`; Helmholtz
    /// CH5.1a).
    pub regimes: Vec<Regime>,
    /// The diagonal form's bound's damping factor as built (Helmholtz CH5.1c2;
    /// `HelmholtzOperator::diagonal_damping`).
    pub diagonal_damping: DampingFactor,
    /// Where the matrix M2L families' tables lived (`HelmholtzReport::node_tables`; Helmholtz CH8.0b):
    /// the resolved setting, never [`NodeTables::Auto`] (Helmholtz CH8.0d).
    pub node_tables: NodeTables,
    /// Whether the build ran the work-weighted cut and whether it moved blocks
    /// (`HelmholtzReport::work_cut`, `HelmholtzReport::recut`; Helmholtz CHA.7e2).
    pub cut: (bool, bool),
    /// The dense, class and batched tables' bytes that a rank allocated, the largest rank's
    /// (`HelmholtzOperator::matrix_bytes_on_rank`; Helmholtz CH8.0b): under
    /// [`NodeTables::PerNode`] a node leader's copy.
    pub matrix_bytes_on_rank: usize,
    /// The diagonal form's tables' bytes (its transfer functions and conversions), the largest
    /// rank's (`HelmholtzOperator::diagonal_table_bytes`; Helmholtz CH8.0c1).
    pub diagonal_table_bytes: usize,
    /// The diagonal form's tables' bytes that a rank allocated, the largest rank's
    /// (`HelmholtzOperator::diagonal_bytes_on_rank`; Helmholtz CH8.0c1): under
    /// [`NodeTables::PerNode`] a node leader's copy.
    pub diagonal_bytes_on_rank: usize,
    /// The node's buffer of the diagonal form's source signatures, where they are formed once per
    /// node (Helmholtz CH8.0c2a; `HelmholtzOperator::diagonal_node_signature_bytes`): its bytes, the
    /// largest node's, and the bytes a rank allocated (its segment), the largest rank's; 0 without.
    pub node_signature_bytes: [usize; 2],
    /// Per level, the part of the last evaluation's S → F pass outside a rank's own S → F under the
    /// signatures per node (the write's barriers and waits, `DiagonalTimes::barriers`; Helmholtz
    /// CH8.0c2a), seconds, the slowest rank's; 0 elsewhere.
    pub diagonal_barriers: Vec<f64>,
    /// The resident memory per node over the build and evaluations, where [`Case::node_memory`]
    /// asked for it and every rank could sample (Linux; Helmholtz CH8.0d): the node's summed
    /// proportional set sizes, shared pages counted once, of the node whose sum grew the most.
    pub node_memory: Option<NodeMemory>,
    /// Every rank's work and level-call times per level and kind, in rank order (Helmholtz
    /// CHA.7d1; [`RankWork`]): the measurement of the cost model per level and kind
    /// ([`Row::work_fit`]; docs/design/scale-out.md §6.1).
    pub rank_work: Vec<RankWork>,
    /// The cost model's constants per level for this run (Helmholtz CHA.7d2;
    /// `HelmholtzReport::level_costs` with `helmholtz_costs` of the P2P kernel's ISA, or of the
    /// machine's under the reference P2P): with [`rank_work`](Self::rank_work)'s counts each rank's
    /// modelled compute ([`Row::work_model`]). The same on every rank.
    pub work_costs: Vec<LevelCosts>,
    /// Every rank's holdings per level, in rank order (Helmholtz CH8.1a; [`RankMemory`]): the
    /// replicated top, the stores and the exchanges' values received, for CH8.1b's byte cap.
    pub rank_memory: Vec<RankMemory>,
    /// The replicated top's cap per rank as built and its readers' threshold (Helmholtz CH8.1b;
    /// `HelmholtzReport::top_cap`, `HelmholtzReport::top_threshold`), the same on every rank.
    pub top: (TopCap, usize),
    /// The sources the FMM was built for and evaluated (Helmholtz CH9.0b2; [`Case::sources`]).
    pub sources: SourceType,
    /// The multipole exchange's routing as built (`HelmholtzReport::multipole_routing`; Helmholtz
    /// CH8.2, [`Case::routing`]), the same on every rank.
    pub routing: MultipoleRouting,
    /// Where the shared ancestors' locals were formed as built (`HelmholtzReport::global_assignment`;
    /// Helmholtz CH8.6b, [`Case::global_assignment`]), the same on every rank, and their counts
    /// (`HelmholtzReport::global_locals`) summed over the ranks: the boxes assigned, those left to
    /// another rank, the locals sent and received per evaluation.
    pub global: (GlobalAssignment, GlobalLocalsReport),
    /// Where the multipole exchange kept its buffers as built (`HelmholtzReport::multipole_buffers`;
    /// Helmholtz CH8.8, [`Case::multipole_buffers`]), the same on every rank.
    pub multipole_buffers: MultipoleBuffers,
    /// The backend the FMM ran on (Helmholtz CH7.6; [`Case::backend`]).
    pub backend: Backend,
    /// With a device backend (Helmholtz CH7.6; `HelmholtzFmm::device_counters`, `HelmholtzFmm::placement`): the
    /// transfers, launches and syncs of the build and of the last evaluation, summed over the
    /// ranks, and where each kind ran; `None` on the host.
    pub device: Option<DeviceSummary>,
    /// The threads of the pools as built (`HelmholtzReport::threads`; Helmholtz CH4.7a,
    /// [`Case::points_per_thread`]), the fewest and the most over the ranks.
    pub pool_threads: [usize; 2],
    /// The levels the form choice on the build weighed (Helmholtz CH4.7b2a; [`Case::form_choice`],
    /// `HelmholtzOperator::form_choices`), the same on every rank; empty under the rules alone.
    pub form_choices: Vec<LevelFormChoice>,
    /// The planned work the pool's work cap read, agreed (`HelmholtzReport::pool_work`; Helmholtz
    /// CH4.7b2d1, [`Case::work_per_thread`]), in modelled seconds at one thread; `None` without a work
    /// cap.
    pub pool_work: Option<f64>,
    /// Under `YukawaVPrice::Predicted` the levels whose M2L the plan's own shapes would choose
    /// otherwise than the prediction (`HelmholtzReport::yukawa_predicted_differs`; Helmholtz
    /// CH2.1d3c3); empty where the two agree or the prediction did not apply.
    pub yukawa_predicted_differs: Vec<usize>,
    /// The FMM's scalar ([`Case::precision`]; Helmholtz CH7.7).
    pub precision: crate::calibration::Precision,
    /// The occupied boxes' growth per level the degree rule read (`HelmholtzReport::tree_shape`,
    /// `TreeShape::growth`; Helmholtz CH2.3k), the same on every rank; `None` where no level is well filled.
    pub tree_growth: Option<f64>,
    /// Per level, the degree rule's ε_l before the waves' floor (`HelmholtzOperator::level_tolerances`,
    /// `LevelTolerances::level`; Helmholtz CH2.3j): the term's on Yukawa and complex k, else ε; `None`
    /// with named degrees.
    pub term_tolerances: Vec<Option<f64>>,
}

/// The Helmholtz device path's transfers, launches and placement of a [`Row`] (Helmholtz CH7.6;
/// `HelmholtzFmm::device_counters`, `HelmholtzDeviceCounters`, `HelmholtzFmm::placement`), every
/// count summed over the ranks.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct DeviceSummary {
    /// The build's counts: [`DeviceSummary::COUNTS`]' order (uploads, upload bytes, downloads,
    /// download bytes, launches, syncs, timing windows).
    pub build: [u64; 7],
    /// The last evaluation's counts, in the same order.
    pub evaluation: [u64; 7],
    /// The last evaluation's launches inside the diagonal levels' M2L calls, the diagonal levels'
    /// other pairs that ran on the host, the launches inside the matrix levels' M2L calls and
    /// inside the exponential M2L's level calls (`HelmholtzDeviceCounters`' last four fields).
    pub m2l: [u64; 4],
    /// Per kind in [`OperatorKind::ALL`] order, whether it runs on the device (M2L on the
    /// levels whose M2L the device takes; the M2L launches above say which families did), the
    /// same on every rank.
    pub placement: [Placement; 8],
    /// Per kind in [`OperatorKind::ALL`] order, the last evaluation's level calls with work that
    /// ran on the host operator, summed over the ranks (`HelmholtzDeviceCounters::host_calls`;
    /// Helmholtz CH7.8, review 2026-12-16, B44).
    pub host_calls: [u64; 8],
    /// The last evaluation's S → F nanoseconds inside the diagonal levels' M2L calls under
    /// `--device-kind-sync on` (`HelmholtzDeviceCounters::diagonal_s2f`; Helmholtz CH7.8, review
    /// 2026-12-16, A33), the slowest rank's; zero without it.
    pub diagonal_s2f_ns: u64,
}

impl DeviceSummary {
    /// The names of [`DeviceSummary::build`]'s and [`DeviceSummary::evaluation`]'s counts.
    pub const COUNTS: [&'static str; 7] = [
        "uploads",
        "upload bytes",
        "downloads",
        "download bytes",
        "launches",
        "syncs",
        "windows",
    ];

    /// The names of [`DeviceSummary::m2l`]'s counts.
    pub const M2L: [&'static str; 4] = [
        "diagonal launches",
        "diagonal host pairs",
        "matrix launches",
        "plane-wave launches",
    ];
}

/// One rank's holdings per level of a [`Row`] (Helmholtz CH8.1a): `HelmholtzReport::level_memory`
/// and the values its exchanges receive per level, in values of f64.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct RankMemory {
    /// The rank's node: the communicator rank of the node's first rank
    /// (`HelmholtzReport::multipole_node`, the build's `split_shared`).
    pub node: usize,
    /// Per level, what the rank holds ([`LevelMemory`]).
    pub levels: Vec<LevelMemory>,
    /// Per level, the values the multipole exchange and the reduction receive per evaluation
    /// (`HelmholtzReport::exchange_traffic`), in that order.
    pub received: Vec<[usize; 2]>,
    /// Per level, the multipole exchange's messages sent and received per evaluation
    /// (`HelmholtzReport::exchange_traffic`; Helmholtz CH8.1b).
    pub messages: Vec<[usize; 2]>,
    /// Per level, the values the multipole exchange sends per evaluation, a chunk sent to two
    /// ranks counted twice (`HelmholtzReport::exchange_traffic`; Helmholtz CH8.2).
    pub sent: Vec<usize>,
    /// The values the multipole exchange's buffers hold, measured from the buffers
    /// (`HelmholtzReport::exchange_held`; Helmholtz CH8.8): under the forwarding tree and
    /// [`MultipoleBuffers::PerLevel`] [`exchange_buffers`](Self::exchange_buffers), under
    /// [`MultipoleBuffers::Shared`] the largest level's scratch and receive buffer.
    pub held: usize,
}

impl RankMemory {
    /// The values of the rank's replicated top: its all-gather buffer (every rank's boxes of the
    /// top, Σ_l `top_boxes × multipole_size`) and the slots the gather writes.
    pub fn top(&self) -> usize {
        self.levels
            .iter()
            .map(|m| m.top_boxes * m.multipole_size + m.top_written)
            .sum()
    }

    /// The values of the rank's multipole and local stores over the levels.
    pub fn stores(&self) -> usize {
        self.levels.iter().map(|m| m.multipoles + m.locals).sum()
    }

    /// The values of the multipole exchange's buffers on this rank (Helmholtz CH8.2): under the
    /// forwarding tree each level holds its stage-0 send and forward buffers (together the values
    /// it sends) and its staging and receive buffers (each the values it receives), so Σ_l (sent +
    /// 2 × received). Under the direct exchange the same sum counts the values moved, not rlst's
    /// buffers.
    pub fn exchange_buffers(&self) -> usize {
        self.sent.iter().sum::<usize>() + 2 * self.received.iter().map(|r| r[0]).sum::<usize>()
    }

    /// The multipoles the rank receives on `level` per evaluation: the multipole exchange's, the
    /// reduction's and the replicated top's written slots; 0 past the levels.
    pub fn multipoles_received(&self, level: usize) -> usize {
        let top = self.levels.get(level).map_or(0, |m| m.top_written);
        self.received.get(level).map_or(0, |r| r[0] + r[1]) + top
    }

    /// The values the boxes of [`multipoles_received`](Self::multipoles_received) would take as
    /// source signatures on `level` (proposal §6.6), where the level runs the diagonal form.
    pub fn signatures_received(&self, level: usize) -> Option<usize> {
        let m = self.levels.get(level)?;
        let values = m.signature_values?;
        Some(self.multipoles_received(level) / m.multipole_size.max(1) * values)
    }
}

/// One rank's work and level-call times per level of a [`Row`] (Helmholtz CHA.7d1).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct RankWork {
    /// Per level, the counts by kind in [`OperatorKind::ALL`] order (M2L in V pairs), then the
    /// boxes with a V row (`HelmholtzReport::level_counts`; the units of `tetraleaf_exec::cost`).
    pub counts: Vec<[u64; 9]>,
    /// Per level, the last evaluation's level-call seconds by kind in [`OperatorKind::ALL`]
    /// order (`HelmholtzFmm::kind_timings`).
    pub seconds: Vec<[f64; 8]>,
    /// Per level, the part of the last evaluation's M2L seconds that the diagonal form's
    /// signatures per node spent in their write's barriers and waits (`DiagonalTimes::barriers`,
    /// Helmholtz CH8.0c2a); 0 elsewhere.
    pub barriers: Vec<f64>,
    /// Per level, the counts of [`counts`](Self::counts)' layout that belong to no own block: the
    /// rows of the `Global` boxes, above every block (`HelmholtzReport::level_counts` less the sum of
    /// `HelmholtzReport::block_level_counts` over the rank's blocks; Helmholtz CH8.2, CH8.1c's
    /// question). The work-weighted cut cannot move them.
    pub rest: Vec<[u64; 9]>,
}

impl RankWork {
    /// The rank's measured compute (docs/design/scale-out.md §6.1): its level-call seconds
    /// summed over the levels and kinds.
    pub fn compute(&self) -> f64 {
        self.seconds.iter().flatten().sum()
    }

    /// The rank's measured compute net of the diagonal form's barriers (Helmholtz CHA.7d2): its
    /// level-call seconds summed less the barriers' seconds within them, the measure of the cost
    /// model per level and kind ([`Row::work_model`]).
    pub fn compute_net(&self) -> f64 {
        self.compute() - self.barriers.iter().sum::<f64>()
    }

    /// The rank's modelled compute with `costs` per level (Helmholtz CHA.7d2): Σ_l Σ_k α_{l,k}
    /// c_{l,k} over its counts, M2L per V pair and per box with a V row
    /// ([`LevelCosts::cost`]'s sum), seconds.
    pub fn modelled(&self, costs: &[LevelCosts]) -> f64 {
        1e-9 * costs
            .iter()
            .zip(&self.counts)
            .map(|(c, counts)| {
                c.alpha
                    .iter()
                    .zip(counts)
                    .map(|(a, &n)| a * n as f64)
                    .sum::<f64>()
                    + c.m2l_boxes(counts[8])
            })
            .sum::<f64>()
    }

    /// The modelled seconds of the rows no block holds ([`rest`](Self::rest), the `Global` boxes'),
    /// with `costs` per level: Σ_l Σ_k α_{l,k} rest_{l,k} plus M2L's per-box term on their boxes
    /// with a V row, without the per-call term (Helmholtz CH8.2).
    pub fn modelled_rest(&self, costs: &[LevelCosts]) -> f64 {
        1e-9 * costs
            .iter()
            .zip(&self.rest)
            .map(|(c, rest)| {
                c.alpha
                    .iter()
                    .zip(rest)
                    .map(|(a, &n)| a * n as f64)
                    .sum::<f64>()
                    + c.m2l_box * rest[8] as f64
            })
            .sum::<f64>()
    }

    /// The modelled seconds of M2L's per-call term with `costs` per level: `m2l_call` on every level
    /// where the rank has a box with a V row (Helmholtz CH8.2; [`LevelCosts::m2l_boxes`]). Once per
    /// rank and level, it is no block's.
    pub fn per_call(&self, costs: &[LevelCosts]) -> f64 {
        1e-9 * costs
            .iter()
            .zip(&self.counts)
            .filter(|(_, counts)| counts[8] > 0)
            .map(|(c, _)| c.m2l_call)
            .sum::<f64>()
    }

    /// The count of `kind` on `level` in `unit` (M2L in V pairs or in boxes with a V row);
    /// 0 past the levels.
    pub fn count(&self, level: usize, kind: OperatorKind, unit: M2lUnit) -> u64 {
        let Some(counts) = self.counts.get(level) else {
            return 0;
        };
        match (kind, unit) {
            (OperatorKind::M2l, M2lUnit::Boxes) => counts[8],
            _ => counts[kind as usize],
        }
    }
}

/// The per-run fit of the cost model per level and kind to a [`Row`]'s [`Row::rank_work`]
/// (Helmholtz CHA.7d1; Laplace's `scaling::ModelFit` per level, docs/design/scale-out.md
/// §6.1): per (level, kind) the time summed over the ranks over the count summed over the
/// ranks, and every rank's compute modelled with these constants against the measured one.
#[derive(Clone, Debug, PartialEq)]
pub struct WorkFit {
    /// What M2L counts on every level.
    pub unit: M2lUnit,
    /// Per level, by kind in [`OperatorKind::ALL`] order, ns per counted unit; 0 for a kind
    /// without a count there.
    pub alpha: Vec<[f64; 8]>,
    /// Per rank, the measured compute ([`RankWork::compute`]), seconds.
    pub measured: Vec<f64>,
    /// Per rank, the modelled compute Σ α c, seconds.
    pub fitted: Vec<f64>,
}

impl WorkFit {
    /// The largest relative difference over the ranks with a measured compute between the
    /// modelled and the measured compute; 0 without one.
    pub fn error_max(&self) -> f64 {
        self.measured
            .iter()
            .zip(&self.fitted)
            .filter(|(m, _)| **m > 0.0)
            .map(|(m, f)| (f - m).abs() / m)
            .fold(0.0, f64::max)
    }

    /// The measured compute's max over mean over the ranks.
    pub fn measured_imbalance(&self) -> f64 {
        max_over_mean(&self.measured)
    }

    /// The modelled compute's max over mean over the ranks.
    pub fn fitted_imbalance(&self) -> f64 {
        max_over_mean(&self.fitted)
    }
}

/// The cost model per level and kind with fixed constants against a [`Row`]'s measured compute
/// (Helmholtz CHA.7d2, [`Row::work_model`]; docs/design/scale-out.md §6.1): per rank the compute
/// net of the diagonal form's barriers ([`RankWork::compute_net`]) and Σ_l Σ_k α_{l,k} c_{l,k} with
/// the row's [`work_costs`](Row::work_costs).
#[derive(Clone, Debug, PartialEq)]
pub struct WorkModel {
    /// Per rank, the measured compute net of the barriers, seconds.
    pub measured: Vec<f64>,
    /// Per rank, the modelled compute, seconds.
    pub modelled: Vec<f64>,
}

impl WorkModel {
    /// The largest relative difference over the ranks with a measured compute between the
    /// modelled and the measured compute; 0 without one.
    pub fn error_max(&self) -> f64 {
        self.measured
            .iter()
            .zip(&self.modelled)
            .filter(|(m, _)| **m > 0.0)
            .map(|(m, f)| (f - m).abs() / m)
            .fold(0.0, f64::max)
    }

    /// The modelled over the measured compute summed over the ranks (the model's scale).
    pub fn ratio(&self) -> f64 {
        self.modelled.iter().sum::<f64>() / self.measured.iter().sum::<f64>()
    }

    /// The measured compute's max over mean over the ranks.
    pub fn measured_imbalance(&self) -> f64 {
        max_over_mean(&self.measured)
    }

    /// The modelled compute's max over mean over the ranks.
    pub fn modelled_imbalance(&self) -> f64 {
        max_over_mean(&self.modelled)
    }
}

/// The largest of `values` over their mean; NaN when empty or the mean is 0.
fn max_over_mean(values: &[f64]) -> f64 {
    let mean = values.iter().sum::<f64>() / values.len() as f64;
    values.iter().copied().fold(f64::NEG_INFINITY, f64::max) / mean
}

impl Row {
    /// Per node (by [`RankMemory::node`]) `values` summed over its ranks, the largest node's
    /// (Helmholtz CH8.1a); 0 without ranks.
    pub fn largest_node(&self, values: impl Fn(&RankMemory) -> usize) -> usize {
        let mut nodes: Vec<(usize, usize)> = Vec::new();
        for rank in &self.rank_memory {
            match nodes.iter_mut().find(|(node, _)| *node == rank.node) {
                Some((_, sum)) => *sum += values(rank),
                None => nodes.push((rank.node, values(rank))),
            }
        }
        nodes.iter().map(|&(_, sum)| sum).max().unwrap_or(0)
    }

    /// `values` of the largest rank (Helmholtz CH8.1a); 0 without ranks.
    pub fn largest_rank(&self, values: impl Fn(&RankMemory) -> usize) -> usize {
        self.rank_memory.iter().map(values).max().unwrap_or(0)
    }

    /// The fit of the cost model per level and kind to this run's [`rank_work`](Self::rank_work)
    /// with M2L counted in `unit` on every level (Helmholtz CHA.7d1, [`WorkFit`]).
    pub fn work_fit(&self, unit: M2lUnit) -> WorkFit {
        let levels = self
            .rank_work
            .iter()
            .map(|r| r.counts.len())
            .max()
            .unwrap_or(0);
        let alpha: Vec<[f64; 8]> = (0..levels)
            .map(|l| {
                OperatorKind::ALL.map(|kind| {
                    let time: f64 = self
                        .rank_work
                        .iter()
                        .map(|r| r.seconds.get(l).map_or(0.0, |s| s[kind as usize]))
                        .sum();
                    let count: f64 = self
                        .rank_work
                        .iter()
                        .map(|r| r.count(l, kind, unit) as f64)
                        .sum();
                    if count > 0.0 { 1e9 * time / count } else { 0.0 }
                })
            })
            .collect();
        let fitted = self
            .rank_work
            .iter()
            .map(|r| {
                alpha
                    .iter()
                    .enumerate()
                    .flat_map(|(l, a)| {
                        OperatorKind::ALL.into_iter().map(move |kind| {
                            1e-9 * a[kind as usize] * r.count(l, kind, unit) as f64
                        })
                    })
                    .sum()
            })
            .collect();
        WorkFit {
            unit,
            alpha,
            measured: self.rank_work.iter().map(RankWork::compute).collect(),
            fitted,
        }
    }

    /// The cost model per level and kind with this run's [`work_costs`](Self::work_costs) against
    /// every rank's measured compute net of the barriers (Helmholtz CHA.7d2, [`WorkModel`]).
    pub fn work_model(&self) -> WorkModel {
        WorkModel {
            measured: self.rank_work.iter().map(RankWork::compute_net).collect(),
            modelled: self
                .rank_work
                .iter()
                .map(|r| r.modelled(&self.work_costs))
                .collect(),
        }
    }

    /// The width of the widest leaf holding a point, in the FMM's domain (Helmholtz
    /// CH4.0d3; from the level's circumradius √3 r_l, w = 2 r_l).
    pub fn widest_occupied_leaf(&self) -> f64 {
        self.leaves_by_level
            .iter()
            .position(|&[_, occupied]| occupied > 0)
            .map_or(0.0, |l| 2.0 * self.circumradii[l] / 3f64.sqrt())
    }

    /// A bound on the phase Re(k) r of the P2P's pairs (Helmholtz CH4.0d3; proposal §5.7,
    /// CH3.4b's contract range): a near pair's leaves are adjacent, or V leaves of one level
    /// made near (`near_v`, at most three boxes apart per axis), and no leaf holding a point
    /// is wider than [`widest_occupied_leaf`](Self::widest_occupied_leaf) w, so r ≤ 2√3 w,
    /// or 4√3 w with V pairs converted. A converted W or X pair (`near_wx`) joins a leaf to
    /// a finer one inside a neighbour of its width, so its points lie within 2√3 times the
    /// coarser leaf's width and it adds nothing to the bound.
    pub fn phase_bound(&self, re_k: f64) -> f64 {
        let span = if self.v_near[1] > 0 { 4.0 } else { 2.0 };
        re_k * span * 3f64.sqrt() * self.widest_occupied_leaf()
    }
}

/// The parts of [`Row::build_parts`]: the builder's steps (`HelmholtzBuildTimings`), then the
/// operator's tables by part (`TableTimings`, within "operator"); the work-weighted cut's
/// (Helmholtz CHA.7e2) and the pool's (Helmholtz CH4.7a) last, so that the earlier columns keep
/// their places.
pub const BUILD_PARTS: [&str; 18] = [
    "settings",
    "domain",
    "octree",
    "routes",
    "counts",
    "plan",
    "shapes",
    "operator",
    "RCR tables",
    "matrices",
    "plane-wave tables",
    "diagonal tables",
    "scratch",
    "replan",
    "evaluator",
    "load",
    "cut",
    "pool",
];

/// The parts of [`BUILD_PARTS`] that the examples' tables "Build" print before their evaluation
/// columns; the later parts (the cut, the pool) follow those columns, so that the earlier columns
/// keep their places.
pub const BUILD_PARTS_BEFORE_EVALUATE: usize = 16;

/// The slowest rank's `seconds`.
fn slowest<C: CommunicatorCollectives>(seconds: f64, comm: &C) -> f64 {
    let mut max = 0.0f64;
    comm.all_reduce_into(&seconds, &mut max, SystemOperation::max());
    max
}

/// Builds and evaluates the FMM of `case` on `problem` at `threads` threads per rank and
/// measures it against `oracle` (module documentation).
///
/// # Collective operation
///
/// On `comm`, every rank with the same arguments.
///
/// # Errors
///
/// The FMM's build and evaluation errors.
///
/// # Panics
///
/// If `case.k` is not a valid wavenumber.
pub fn run<C: CommunicatorCollectives>(
    case: &Case,
    problem: &Problem,
    oracle: &Oracle,
    threads: usize,
    comm: &C,
) -> Result<Row, HelmholtzFmmError> {
    run_output(case, problem, oracle, threads, comm).map(|run| run.row)
}

/// A [`Row`] with what it was measured on (Helmholtz CH3.6, the full-target crosscheck).
#[derive(Clone, Debug)]
pub struct Run {
    /// The row.
    pub row: Row,
    /// This rank's output, at the points of [`Problem::block`] in their order.
    pub output: Output<f64>,
    /// The FMM's domain.
    pub domain: Domain,
}

/// One level's diagonal-form scratch over the ranks ([`Row::signature_scratch`]; Helmholtz
/// CH4.1b): per rank the boxes with a V row it holds (those of the replicated top on every
/// rank that holds them, as each runs their M2L) and the distinct sources of their rows
/// (ghosts included), and `tetraleaf_tables::helmholtz::diagonal::scratch_shape` of them at the
/// level's degree in f64 under the rank's share of the node budget (the FMM's,
/// `HelmholtzOperator::diagonal_budget`); under `NodeTables::PerNode` without the conversions, which
/// count once per node against the node's budget (`scratch_shape_without_tables`; Helmholtz CH8.0c1);
/// the largest over the ranks.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct SignatureScratch {
    /// The most boxes with a V row held on one rank.
    pub targets: usize,
    /// The most distinct V sources on one rank.
    pub sources: usize,
    /// The rank's budget, the node budget over the ranks per node.
    pub budget: usize,
    /// The most bytes of a rank's shape, among the ranks whose shape fits.
    pub bytes: usize,
    /// The most bytes of a rank's source signatures, over every rank (also those over the
    /// budget).
    pub source_bytes: usize,
    /// The fewest targets per chunk among the ranks with targets whose shape fits.
    pub chunk: usize,
    /// The most chunks of one rank.
    pub chunks: usize,
    /// The ranks whose shape does not fit (the level would run RCR there).
    pub over_budget: usize,
}

/// [`Row::signature_scratch`] of a built FMM: one all-reduce (max) and one (sum).
fn signature_scratch<T: SimdScalar + Equivalence + Default, C: CommunicatorCollectives>(
    comm: &C,
    fmm: &HelmholtzFmm<'_, T, C>,
    threads: usize,
) -> Vec<SignatureScratch> {
    let plan = fmm.plan();
    let nlevels = fmm.nlevels();
    // The FMM's share (the library's default: `DEFAULT_SIGNATURE_NODE_BUDGET` over the ranks per
    // node), and under the tables per node the node's bytes for the conversions (Helmholtz CH8.0c1).
    let budget = fmm
        .report()
        .operator()
        .diagonal_budget()
        .unwrap_or(usize::MAX);
    let tables_budget = fmm.report().operator().diagonal_tables_budget();
    let mut most = vec![0u64; 6 * nlevels];
    let mut over = vec![0u64; nlevels];
    let mut sources = Vec::new();
    for l in 0..nlevels {
        let v = plan.level(l).v();
        sources.clear();
        let mut targets = 0;
        // Every row the rank holds, not only the targets it computes: a box of the
        // replicated top has its V row on every rank that holds it, and each runs it.
        for t in 0..v.nrows() {
            let row = v.row(t).0;
            if !row.is_empty() {
                targets += 1;
                sources.extend_from_slice(row);
            }
        }
        sources.sort_unstable();
        sources.dedup();
        let at = &mut most[6 * l..6 * l + 6];
        at[0] = targets as u64;
        at[1] = sources.len() as u64;
        if targets == 0 {
            continue;
        }
        let p = fmm.degrees()[l];
        let samples = (2 * p + 1) * azimuth_count(p);
        at[3] = Signatures::<f64>::bytes_for(samples, sources.len()) as u64;
        let shape = match tables_budget {
            None => scratch_shape::<f64>(p, sources.len(), targets, threads, budget),
            Some(node) => (Conversions::<f64>::bytes_for(p) <= node)
                .then(|| {
                    scratch_shape_without_tables::<f64>(p, sources.len(), targets, threads, budget)
                })
                .flatten(),
        };
        match shape {
            Some(shape) => {
                at[2] = shape.bytes() as u64;
                // The fewest per chunk as the most of its negation's complement.
                at[4] = u64::MAX - shape.chunk as u64;
                at[5] = shape.chunks(targets) as u64;
            }
            None => over[l] = 1,
        }
    }
    let mut largest = vec![0u64; 6 * nlevels];
    comm.all_reduce_into(&most[..], &mut largest[..], SystemOperation::max());
    let mut overs = vec![0u64; nlevels];
    comm.all_reduce_into(&over[..], &mut overs[..], SystemOperation::sum());
    largest
        .as_chunks::<6>()
        .0
        .iter()
        .zip(&overs)
        .map(|(m, &over)| SignatureScratch {
            targets: m[0] as usize,
            sources: m[1] as usize,
            budget,
            bytes: m[2] as usize,
            source_bytes: m[3] as usize,
            chunk: if m[4] == 0 {
                0
            } else {
                (u64::MAX - m[4]) as usize
            },
            chunks: m[5] as usize,
            over_budget: over as usize,
        })
        .collect()
}

/// The FMM's resident memory over its build and evaluations, in bytes (Helmholtz CH4.4a;
/// [`Row::memory`]). Per rank: the resident size right before the build, after the peak was
/// reset to it ([`reset_peak_resident`]), and the peak after the last evaluation
/// ([`peak_resident`]); the growth is the peak less the size before, so the harness's own
/// arrays (the points, the charges, the oracle, FMM3D's outputs) are left out, and the FMM's
/// output is in. The growth counts only pages the process did not hold at the reset: an FMM
/// built after other work in the same process (an earlier run, a larger FMM freed) can reuse
/// pages the allocator kept from it, so the growth is then a lower bound on the FMM's
/// footprint, and can be 0.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Memory {
    /// The largest growth of one rank.
    pub growth_max: u64,
    /// The growths summed over the ranks (on one node, the node's).
    pub growth_sum: u64,
    /// The resident sizes before the build, summed over the ranks.
    pub before_sum: u64,
    /// The peaks, summed over the ranks.
    pub peak_sum: u64,
}

impl Memory {
    /// The reduction of every rank's (before, peak): `None` unless every rank read both.
    ///
    /// # Collective operation
    ///
    /// On `comm`, every rank.
    pub fn reduce<C: CommunicatorCollectives>(
        before: Option<u64>,
        peak: Option<u64>,
        comm: &C,
    ) -> Option<Self> {
        let (ok, before, peak) = match (before, peak) {
            (Some(b), Some(p)) => (1u64, b, p.max(b)),
            _ => (0, 0, 0),
        };
        let mut all = 0u64;
        comm.all_reduce_into(&ok, &mut all, SystemOperation::min());
        let mut sums = [0u64; 3];
        comm.all_reduce_into(
            &[before, peak, peak - before][..],
            &mut sums[..],
            SystemOperation::sum(),
        );
        let mut growth_max = 0u64;
        comm.all_reduce_into(&(peak - before), &mut growth_max, SystemOperation::max());
        (all == 1).then_some(Self {
            growth_max,
            growth_sum: sums[2],
            before_sum: sums[0],
            peak_sum: sums[1],
        })
    }
}

/// A field of `/proc/self/status` in bytes (`VmRSS`, `VmHWM`), `None` elsewhere.
fn proc_status_bytes(field: &str) -> Option<u64> {
    let status = std::fs::read_to_string("/proc/self/status").ok()?;
    let kib: u64 = status
        .lines()
        .find_map(|l| l.strip_prefix(field)?.strip_prefix(':'))?
        .split_whitespace()
        .next()?
        .parse()
        .ok()?;
    Some(kib * 1024)
}

/// Resets this process's peak resident size to its current one (Linux ≥ 4.0: `5` written to
/// `/proc/self/clear_refs`) and returns the current resident size (`VmRSS`) in bytes; `None`
/// where either fails (macOS, a restricted `/proc`).
pub fn reset_peak_resident() -> Option<u64> {
    std::fs::write("/proc/self/clear_refs", "5").ok()?;
    proc_status_bytes("VmRSS")
}

/// This process's peak resident size (`VmHWM`) in bytes since the last
/// [`reset_peak_resident`]; `None` where it cannot be read.
pub fn peak_resident() -> Option<u64> {
    proc_status_bytes("VmHWM")
}

/// [`run`], also returning this rank's output and the FMM's domain.
///
/// # Collective operation
///
/// On `comm`, every rank with the same arguments.
///
/// # Errors
///
/// The FMM's build and evaluation errors.
///
/// # Panics
///
/// If `case.k` is not a valid wavenumber.
pub fn run_output<C: CommunicatorCollectives>(
    case: &Case,
    problem: &Problem,
    oracle: &Oracle,
    threads: usize,
    comm: &C,
) -> Result<Run, HelmholtzFmmError> {
    match case.precision {
        crate::calibration::Precision::F64 => {
            run_output_in::<f64, C>(case, problem, oracle, threads, comm)
        }
        crate::calibration::Precision::F32 => {
            run_output_in::<f32, C>(case, problem, oracle, threads, comm)
        }
    }
}

/// [`run_output`] in the scalar `T` of [`Case::precision`] (Helmholtz CH7.7).
fn run_output_in<T: SimdScalar + Equivalence + Default, C: CommunicatorCollectives>(
    case: &Case,
    problem: &Problem,
    oracle: &Oracle,
    threads: usize,
    comm: &C,
) -> Result<Run, HelmholtzFmmError> {
    let k = Wavenumber::new(case.k.0, case.k.1).expect("a valid wavenumber");
    let (rank, size) = (comm.rank() as usize, comm.size() as usize);
    let block = problem.block(rank, size);
    let points = &problem.points[block.clone()];
    // The resident size before the build, the peak reset to it (Helmholtz CH4.4a).
    let resident_before = reset_peak_resident();
    // The node's ranks and the sampler (Helmholtz CH8.0d), started before the build's barrier.
    let node_memory = case.node_memory.map(|interval| {
        let node = comm.split_shared(comm.rank());
        let sampler = NodeMemorySampler::start(interval, node.rank() == 0);
        (node, sampler)
    });
    comm.barrier();
    let start = Instant::now();
    let mut builder = HelmholtzFmmBuilder::new(k, case.degrees.clone())
        .backend(case.backend)
        .charges(case.charges)
        .sources(case.sources)
        .vectors(case.vectors)
        .gradients(case.gradients)
        .threads(threads)
        .p2p_kernel(case.p2p)
        .tune(|t| t.reference_leaves(case.reference_leaves))
        .m2l(case.m2l)
        .dense_budget(case.dense_budget)
        .tune(|t| {
            t.node_tables(case.node_tables)
                .work_cut(case.work_cut)
                .device_kind_sync(case.device_kind_sync)
                .rank_wave_sources(case.rank_wave_sources)
                .signatures_per_rank(case.signatures_per_rank)
                .diagonal_tables_by_leader(case.diagonal_tables_by_leader)
                .auto_plane_wave(case.auto_plane_wave)
                .batched_term(case.batched_term)
                .empty_boxes(case.empty_boxes)
                .near_v(case.near_v)
                .near_wx(case.near_wx)
                .plane_wave_precision(case.plane_wave.clone())
        });
    if let Some(backend) = case.machine_class_backend {
        builder = builder.tune(|t| t.machine_class_backend(backend));
    }
    if let Some(bytes) = case.dense_node_budget {
        builder = builder.tune(|t| t.dense_node_budget(bytes));
    }
    if let Some(bytes) = case.top_bytes {
        builder = builder.tune(|t| t.top_bytes(bytes));
    }
    if let Some(routing) = case.routing {
        builder = builder.tune(|t| t.multipole_routing(routing));
    }
    if let Some(buffers) = case.multipole_buffers {
        builder = builder.tune(|t| t.multipole_buffers(buffers));
    }
    if let Some(assignment) = case.global_assignment {
        builder = builder.tune(|t| t.global_assignment(assignment));
    }
    if let Some(pricing) = case.dipole_prices {
        builder = builder.tune(|t| t.dipole_prices(pricing));
    }
    if let Some(bytes) = case.diagonal_budget {
        builder = builder.tune(|t| t.diagonal_budget(bytes));
    }
    if let Some(width) = case.m2l_block_targets {
        builder = builder.tune(|t| t.m2l_block_targets(width));
    }
    if let Some(mul_add) = case.m2l_mul_add {
        builder = builder.tune(|t| t.m2l_mul_add(mul_add));
    }
    if let Some(max_degree) = case.m2l_max_degree {
        builder = builder.tune(|t| t.m2l_max_degree(max_degree));
    }
    if let Some(min_degree) = case.m2l_plane_wave_min_degree {
        builder = builder.tune(|t| t.m2l_plane_wave_min_degree(min_degree));
    }
    if let Some(budget) = case.plane_wave_budget {
        builder = builder.tune(|t| t.plane_wave_budget(budget));
    }
    if let Some(budget) = case.block_budget {
        builder = builder.tune(|t| t.block_budget(budget));
    }
    if let Some(split) = case.plane_wave_split {
        builder = builder.tune(|t| t.plane_wave_split(split));
    }
    if let Some(split) = case.rcr_split {
        builder = builder.tune(|t| t.rcr_split(split));
    }
    if let Some(damping) = case.diagonal_damping {
        builder = builder.tune(|t| t.diagonal_damping(damping));
    }
    if let Some(tolerance) = case.diagonal_tolerance {
        builder = builder.tune(|t| t.diagonal_tolerance(tolerance));
    }
    builder = builder
        .diagonal(case.diagonal)
        .tune(|t| t.diagonal_build(case.diagonal_build))
        .phi_step(case.phi_step)
        .tune(|t| {
            t.diagonal_costs(case.diagonal_costs)
                .v_after_plan(case.v_after_plan)
                .v_costs(case.v_costs)
                .wx_costs(case.wx_costs)
        });
    if let Some(stores) = &case.table_store {
        builder = builder.table_store(stores.clone());
    }
    if let Some(pruning) = case.pruning {
        builder = builder.tune(|t| t.pruning(pruning));
    }
    if let Some(on) = case.pruning_spacing {
        builder = builder.tune(|t| t.pruning_spacing(on));
    }
    if let Some(on) = case.wave_halving {
        builder = builder.tune(|t| t.wave_halving(on));
    }
    if case.exchange_zeros {
        builder = builder.tune(|t| t.exchange_zeros(true));
    }
    if let Some(price) = case.v_raised_price {
        builder = builder.tune(|t| t.v_raised_price(price));
    }
    if let Some(price) = case.yukawa_v_price {
        builder = builder.tune(|t| t.yukawa_v_price(price));
    }
    if let Some(raise) = case.plane_wave_raise {
        builder = builder.tune(|t| t.plane_wave_raise(raise));
    }
    if let Some(domain) = case.domain {
        builder = builder.domain(PhysicalBox::new(domain));
    }
    if let Some(points) = case.max_points_per_leaf {
        builder = builder.max_points_per_leaf(points);
    }
    if let Some(c_leaf) = case.c_leaf {
        builder = builder.tune(|t| t.c_leaf(c_leaf));
    }
    if let Some(rule) = case.degree_rule {
        builder = builder.tune(|t| t.degree_rule(rule));
    }
    if !case.m2l_overrides.is_empty() {
        builder = builder.tune(|t| t.m2l_overrides(case.m2l_overrides.clone()));
    }
    if let Some(choice) = case.form_choice {
        builder = builder.tune(|t| t.form_choice(choice));
    }
    if let Some(cap) = case.points_per_thread {
        builder = builder.tune(|t| t.points_per_thread(cap));
    }
    if let Some(cap) = case.work_per_thread {
        builder = builder.tune(|t| t.work_per_thread(cap));
    }
    if let Some(floor) = case.wave_floor {
        builder = builder.tune(|t| t.wave_floor(floor));
    }
    if let Some(rows) = case.batched_rows {
        builder = builder.tune(|t| t.batched_rows(rows));
    }
    let mut fmm: HelmholtzFmm<'_, T, C> = builder.build(points, points, comm)?;
    let build = slowest(start.elapsed().as_secs_f64(), comm);
    let timings = fmm.build_timings();
    let local = [
        timings.settings,
        timings.domain,
        timings.octree,
        timings.routes,
        timings.counts,
        timings.plan,
        timings.shapes,
        timings.operator,
        timings.tables.rcr,
        timings.tables.matrices,
        timings.tables.plane_waves,
        timings.tables.diagonal,
        timings.tables.scratch,
        timings.replan,
        timings.evaluator,
        timings.load,
        timings.cut,
        timings.pool,
    ]
    .map(|d| d.as_secs_f64());
    let mut build_parts = [0.0f64; BUILD_PARTS.len()];
    comm.all_reduce_into(&local[..], &mut build_parts[..], SystemOperation::max());
    // The rank's charges and moments in T, rounded once (the identity in f64; Helmholtz CH7.7).
    let round = |values: &[f64]| -> Vec<T> { values.iter().map(|&v| T::from_f64(v)).collect() };
    let round3 = |values: &[[f64; 3]]| -> Vec<[T; 3]> {
        values.iter().map(|d| d.map(T::from_f64)).collect()
    };
    let re: Vec<Vec<T>> = (0..case.vectors)
        .map(|v| round(&problem.re[v][block.clone()]))
        .collect();
    let im: Vec<Vec<T>> = match case.charges {
        ChargeKind::Real => Vec::new(),
        ChargeKind::Complex => (0..case.vectors)
            .map(|v| round(&problem.im[v][block.clone()]))
            .collect(),
    };
    let (dipole_re, dipole_im) = if case.sources.has_dipoles() {
        (
            round3(&problem.dipole_re[block.clone()]),
            match case.charges {
                ChargeKind::Real => Vec::new(),
                ChargeKind::Complex => round3(&problem.dipole_im[block.clone()]),
            },
        )
    } else {
        (Vec::new(), Vec::new())
    };
    let charges: Vec<Charges<'_, T>> = (0..case.vectors)
        .map(|v| match case.charges {
            ChargeKind::Real => Charges::Real(&re[v]),
            ChargeKind::Complex => Charges::Complex {
                re: &re[v],
                im: &im[v],
            },
        })
        .collect();
    // The rank's moments (Helmholtz CH9.0b2), with charge vector 0 where the sources have charges.
    let sources = case.sources.has_dipoles().then(|| HelmholtzSources {
        charges: case.sources.has_charges().then(|| charges[0]),
        dipoles: Some(match case.charges {
            ChargeKind::Real => Dipoles::Real(&dipole_re),
            ChargeKind::Complex => Dipoles::Complex {
                re: &dipole_re,
                im: &dipole_im,
            },
        }),
    });
    // The passes', RCR's and the diagonal form's counts and times before the last evaluation,
    // so that the row has the last one's (the level calls' are per evaluation, CHA.7c).
    let (mut output, mut evaluate, mut first_evaluate) = (None, 0.0, 0.0);
    let mut passes_before: Vec<PlaneWaveTimes> = Vec::new();
    let mut rcr_before: Vec<usize> = Vec::new();
    let mut diagonal_before: Vec<DiagonalTimes> = Vec::new();
    let mut diagonal_counts_before = Default::default();
    for evaluation in 0..case.evaluations.max(1) {
        passes_before = fmm.report().operator().plane_wave_times().to_vec();
        rcr_before = fmm.report().operator().rcr_counts().level_calls.clone();
        diagonal_before = fmm.report().operator().diagonal_times().to_vec();
        diagonal_counts_before = fmm.report().operator().diagonal_counts().clone();
        comm.barrier();
        let start = Instant::now();
        output = Some(match &sources {
            None => fmm.evaluate(&charges)?,
            Some(sources) => fmm.evaluate_sources(sources)?,
        });
        evaluate = slowest(start.elapsed().as_secs_f64(), comm);
        if evaluation == 0 {
            first_evaluate = evaluate;
        }
    }
    let output = output
        .expect("at least one evaluation")
        .map(|v: T| v.to_f64());
    let peak = peak_resident();
    let node_memory = node_memory.and_then(|(node, sampler)| {
        let samples = sampler.map(NodeMemorySampler::stop);
        let shared = if rank == 0 {
            shared_mappings_now()
        } else {
            None
        };
        NodeMemory::reduce(samples, peak.unwrap_or(0), shared, &node, comm)
    });
    let memory = Memory::reduce(resident_before, peak, comm);
    let (table_levels, table_store_bytes) = table_levels(&fmm, comm);
    let family_tables = family_tables(&fmm, comm);
    let errors = errors(&output, problem, &block, oracle, comm);
    let checksum = reduce_checksum(checksum(&output, block.start), comm);
    // A5 and A6, after timing. Group C runs a single node and one complex vector.
    // Interleave each point's two potentials and six gradient components so
    // concatenating contiguous blocks in rank order restores the input order.
    // The drift scenario repeats a setting in one process. Number its
    // outputs in call order on every rank, starting at one.
    let drift = || {
        use std::{collections::BTreeMap, ffi::OsString, sync::Mutex};
        static BUILDS: Mutex<BTreeMap<OsString, usize>> = Mutex::new(BTreeMap::new());
        let mut prefix = std::env::var_os("M1_DRIFT_EXPORT")?;
        if prefix.is_empty() || !matches!(case.degrees, Degrees::Tolerance(_)) {
            return None;
        }
        let mut builds = BUILDS.lock().unwrap();
        let build = builds.entry(prefix.clone()).or_default();
        *build += 1;
        prefix.push(format!(".{build}"));
        Some(prefix)
    };
    if let Some(prefix) = std::env::var_os("M1_WAVE_EXPORT").or_else(drift) {
        use std::io::Write;
        let export = || -> std::io::Result<()> {
            let Some(gradient) = output
                .gradient
                .as_ref()
                .filter(|_| output.is_complex() && output.vectors() == 1)
            else {
                return Err(std::io::Error::other(
                    "Export requires one complex output vector with gradients",
                ));
            };
            let create = |kind| {
                let mut path = prefix.clone();
                path.push(format!(".{kind}-{rank}"));
                std::fs::File::create_new(path)
            };
            let mut writer = std::io::BufWriter::new(create("bits")?);
            let n = output.ntargets();
            for i in 0..n {
                for j in [i, i + n] {
                    for value in std::iter::once(&output.potential[j]).chain(&gradient[j]) {
                        writer.write_all(&value.to_le_bytes())?;
                    }
                }
            }
            writer.flush()?;
            let mut counts = create("counts")?;
            for l in &fmm.report().plane_wave_table_build().levels {
                writeln!(counts, "{} {} {}", l.built, l.reused, l.bytes)?;
            }
            Ok(())
        };
        let local = export();
        if let Err(e) = &local {
            eprintln!("rank {rank}: Output export failed: {e}");
        }
        let mut success = false;
        comm.all_reduce_into(&local.is_ok(), &mut success, SystemOperation::logical_and());
        assert!(success, "Output export failed");
    }
    let mut leaves = 0usize;
    comm.all_reduce_into(&fmm.report().nleaves(), &mut leaves, SystemOperation::sum());
    let local: Vec<usize> = fmm
        .report()
        .leaves_by_level()
        .into_iter()
        .flatten()
        .collect();
    let mut summed = vec![0usize; local.len()];
    comm.all_reduce_into(&local[..], &mut summed[..], SystemOperation::sum());
    let leaves_by_level: Vec<[usize; 2]> = summed.chunks(2).map(|c| [c[0], c[1]]).collect();
    let nlevels = fmm.nlevels();
    // The level calls' times of the last evaluation per level and kind (Helmholtz CHA.7c).
    let kind_timings = fmm.kind_timings();
    let level_seconds = |kind: OperatorKind| -> Vec<f64> {
        kind_timings.get(kind).levels[..nlevels]
            .iter()
            .map(Duration::as_secs_f64)
            .collect()
    };
    let seconds = level_seconds(OperatorKind::M2l);
    let mut m2l_seconds = vec![0.0f64; nlevels];
    comm.all_reduce_into(&seconds[..], &mut m2l_seconds[..], SystemOperation::max());
    let m2l_blocks_stored: Vec<bool> = (0..nlevels)
        .map(|l| fmm.report().operator().tables().m2l_blocks_stored(l))
        .collect();
    // The level calls by pairs of the last evaluation, per level, summed over the ranks.
    let calls: Vec<u64> = (0..nlevels)
        .map(|l| {
            let after = fmm
                .report()
                .operator()
                .rcr_counts()
                .level_calls
                .get(l)
                .copied()
                .unwrap_or(0);
            let before = rcr_before.get(l).copied().unwrap_or(0);
            (after - before) as u64
        })
        .collect();
    let mut summed = vec![0u64; nlevels];
    comm.all_reduce_into(&calls[..], &mut summed[..], SystemOperation::sum());
    let rcr_by_pairs: Vec<bool> = summed.iter().map(|&c| c > 0).collect();
    let seconds = level_seconds(OperatorKind::P2p);
    let mut p2p_seconds = vec![0.0f64; nlevels];
    comm.all_reduce_into(&seconds[..], &mut p2p_seconds[..], SystemOperation::max());
    let kinds = [
        OperatorKind::P2m,
        OperatorKind::M2m,
        OperatorKind::L2l,
        OperatorKind::L2p,
        OperatorKind::P2l,
        OperatorKind::M2p,
    ]
    .map(level_seconds);
    let seconds: Vec<f64> = (0..nlevels)
        .flat_map(|level| kinds.iter().map(move |kind| kind[level]))
        .collect();
    let mut slowest_kinds = vec![0.0f64; 6 * nlevels];
    comm.all_reduce_into(&seconds[..], &mut slowest_kinds[..], SystemOperation::max());
    let kind_seconds: Vec<[f64; 6]> = slowest_kinds.as_chunks::<6>().0.to_vec();
    let local: Vec<usize> = (0..nlevels)
        .flat_map(|l| {
            let lists = fmm.plan().level(l);
            [lists.x().len(), lists.w().len()]
        })
        .collect();
    let mut summed = vec![0usize; local.len()];
    comm.all_reduce_into(&local[..], &mut summed[..], SystemOperation::sum());
    let far_leaf_entries: Vec<[usize; 2]> = summed.chunks(2).map(|c| [c[0], c[1]]).collect();
    let mut near_interactions = vec![0u64; nlevels];
    comm.all_reduce_into(
        &fmm.report().near_interactions()[..],
        &mut near_interactions[..],
        SystemOperation::sum(),
    );
    let local: Vec<u64> = fmm
        .report()
        .far_interactions()
        .into_iter()
        .flatten()
        .collect();
    let mut summed = vec![0u64; local.len()];
    comm.all_reduce_into(&local[..], &mut summed[..], SystemOperation::sum());
    let far_interactions: Vec<[u64; 2]> = summed.as_chunks::<2>().0.to_vec();
    let pairs = fmm.plan().near_pairs();
    let local = [
        pairs.w_leaf_pairs,
        pairs.w_converted,
        pairs.x_leaf_pairs,
        pairs.x_converted,
    ]
    .map(|n| n as u64);
    let mut wx_totals = [0u64; 4];
    comm.all_reduce_into(&local[..], &mut wx_totals[..], SystemOperation::sum());
    let (sent, received) = fmm.report().source_points_exchanged();
    let local = [pairs.v_leaf_pairs, pairs.v_converted, sent, received].map(|n| n as u64);
    let mut v_totals = [0u64; 4];
    comm.all_reduce_into(&local[..], &mut v_totals[..], SystemOperation::sum());
    let passes: Vec<f64> = fmm
        .report()
        .operator()
        .plane_wave_times()
        .iter()
        .zip(&passes_before)
        .flat_map(|(after, before)| {
            [
                (after.waves - before.waves).as_secs_f64(),
                (after.parents - before.parents).as_secs_f64(),
            ]
        })
        .collect();
    let mut slowest_passes = vec![0.0f64; 2 * nlevels];
    comm.all_reduce_into(&passes[..], &mut slowest_passes[..], SystemOperation::max());
    let plane_wave_seconds: Vec<[f64; 2]> = slowest_passes.as_chunks::<2>().0.to_vec();
    let parts: Vec<f64> = fmm
        .report()
        .operator()
        .plane_wave_times()
        .iter()
        .zip(&passes_before)
        .flat_map(|(after, before)| {
            [
                (after.busy - before.busy).as_secs_f64(),
                (after.shifts - before.shifts).as_secs_f64(),
                (after.children - before.children).as_secs_f64(),
                (after.conversions - before.conversions).as_secs_f64(),
            ]
        })
        .collect();
    let mut slowest_parts = vec![0.0f64; 4 * nlevels];
    comm.all_reduce_into(&parts[..], &mut slowest_parts[..], SystemOperation::max());
    let plane_wave_parts: Vec<[f64; 4]> = slowest_parts.as_chunks::<4>().0.to_vec();
    // Each target once, on the rank that owns it (a replicated top box has rows on every
    // rank).
    let plan = fmm.plan();
    let pairs: Vec<u64> = (0..nlevels)
        .map(|l| {
            let v = plan.level(l).v();
            (0..v.nrows())
                .filter(|&t| plan.computes(l, t))
                .map(|t| v.row(t).0.len() as u64)
                .sum()
        })
        .collect();
    let mut v_pairs = vec![0u64; nlevels];
    comm.all_reduce_into(&pairs[..], &mut v_pairs[..], SystemOperation::sum());
    // The boxes, and the (block, offset) visits of Batched's level call at blocks of 64 rows
    // (each offset's batch lists its targets ascending), per rank over its own targets.
    let mut local = vec![0u64; 2 * nlevels];
    for (l, counts) in local.as_chunks_mut::<2>().0.iter_mut().enumerate() {
        let v = plan.level(l).v();
        counts[0] = (0..v.nrows()).filter(|&t| plan.computes(l, t)).count() as u64;
        for d in 0..v.ngroups() {
            let mut last = None;
            for &t in v.batch(d).0 {
                let block = t as usize / M2L_BLOCK_TARGETS;
                if plan.computes(l, t as usize) && last != Some(block) {
                    counts[1] += 1;
                    last = Some(block);
                }
            }
        }
    }
    let mut summed = vec![0u64; 2 * nlevels];
    comm.all_reduce_into(&local[..], &mut summed[..], SystemOperation::sum());
    let v_targets: Vec<usize> = summed.iter().step_by(2).map(|&n| n as usize).collect();
    // What the empty-box rule left out, and the multipoles read from other ranks.
    let e = plan.empty_boxes();
    let mut remote: Vec<(usize, u32)> = (0..nlevels)
        .flat_map(|l| {
            let lists = plan.level(l);
            let v = lists.v().sources().iter().map(move |&j| (l, j));
            let w = lists.w().entries().iter().map(move |&j| (l + 1, j));
            v.chain(w)
        })
        .filter(|&(l, j)| !plan.computes(l, j as usize))
        .collect();
    remote.sort_unstable();
    remote.dedup();
    let local = [
        e.target_boxes,
        e.v_without_targets,
        e.x_without_targets,
        e.w_without_targets,
        e.l2l_without_targets,
        e.v_without_sources,
        e.w_without_sources,
        e.m2m_without_sources,
        remote.len(),
    ]
    .map(|n| n as u64);
    let mut totals = [0u64; 9];
    comm.all_reduce_into(&local[..], &mut totals[..], SystemOperation::sum());
    let mut by_level = vec![0u64; nlevels];
    for &(l, _) in &remote {
        if let Some(n) = by_level.get_mut(l) {
            *n += 1;
        }
    }
    let mut summed_by_level = vec![0u64; nlevels];
    comm.all_reduce_into(
        &by_level[..],
        &mut summed_by_level[..],
        SystemOperation::sum(),
    );
    let remote_multipoles_by_level: Vec<usize> =
        summed_by_level.iter().map(|&n| n as usize).collect();
    let sent = fmm.report().exchange_values();
    let sent = (sent.sent_reduction + sent.sent_multipoles + sent.sent_locals) as u64;
    let mut exchange_sent = 0u64;
    comm.all_reduce_into(&sent, &mut exchange_sent, SystemOperation::sum());
    let exchange_sent = exchange_sent as usize;
    let signature_scratch = signature_scratch(comm, &fmm, threads);
    let diagonal = diagonal_columns(comm, &fmm, &diagonal_before, &diagonal_counts_before);
    let diagonal_barriers = diagonal.barriers.clone();
    let rank_work = rank_work(comm, &fmm, &diagonal_before);
    let rank_memory = rank_memory(comm, &fmm);
    let device = device_summary(comm, &fmm, case.backend);
    let work_costs = fmm
        .report()
        .level_costs(&helmholtz_costs(match fmm.report().p2p_kernel() {
            P2pChoice::Isa(isa) => isa,
            _ => Isa::detect(),
        }));
    let block_visits: Vec<usize> = summed
        .iter()
        .skip(1)
        .step_by(2)
        .map(|&n| n as usize)
        .collect();
    let row = Row {
        threads,
        p2p: fmm.report().p2p_kernel(),
        leaves_batched: fmm.report().operator().leaves_batched(),
        m2l: fmm.report().operator().m2l_choice(),
        m2l_mul_add: fmm.report().operator().m2l_mul_add(),
        m2l_max_degree: fmm.report().m2l_max_degree(),
        m2l_plane_wave_min_degree: fmm.report().m2l_plane_wave_min_degree(),
        dense_levels: (0..fmm.nlevels())
            .map(|l| fmm.report().operator().m2l_on(l) != HelmholtzM2l::Rotation)
            .collect(),
        dense_bytes: fmm.report().operator().dense_bytes()
            + fmm.report().operator().class_bytes()
            + fmm.report().operator().batched_bytes()
            + fmm.report().operator().plane_wave_bytes(),
        plane_wave: (0..fmm.nlevels())
            .map(|l| fmm.report().operator().plane_wave_precision(l))
            .collect(),
        plane_wave_buffer: fmm.report().operator().plane_wave_buffer_bytes(),
        plane_wave_counts: fmm.report().operator().plane_wave_counts(),
        plane_wave_reach: RHO_MAX,
        plane_wave_split: fmm.report().operator().plane_wave_split(),
        plane_wave_raise: fmm.report().operator().plane_wave_raise(),
        translation_degrees: (0..fmm.nlevels())
            .map(|l| fmm.report().operator().translation_degree(l))
            .collect(),
        plane_wave_tolerances: (0..fmm.nlevels())
            .map(|l| fmm.report().operator().plane_wave_tolerance(l))
            .collect(),
        plane_wave_waves: (0..fmm.nlevels())
            .map(|l| fmm.report().operator().plane_wave_waves(l))
            .collect(),
        yukawa_waves: (0..fmm.nlevels())
            .map(|l| fmm.report().operator().yukawa_wave_choice(l))
            .collect(),
        ranks: size,
        levels: fmm.nlevels(),
        min_leaf_level: fmm.report().min_leaf_level(),
        degrees: fmm.degrees().to_vec(),
        circumradii: (0..fmm.nlevels())
            .map(|l| 3f64.sqrt() * radius(l, fmm.domain()))
            .collect(),
        leaves,
        max_leaf_points: fmm.report().max_leaf_points(),
        max_points_per_leaf: fmm.max_points_per_leaf(),
        c_leaf: fmm.report().c_leaf(),
        leaves_by_level,
        kind_seconds,
        far_leaf_entries,
        build,
        build_parts,
        evaluate,
        first_evaluate,
        m2l_seconds,
        m2l_blocks_stored,
        rcr_split: fmm.report().operator().rcr_split(),
        rcr_by_pairs,
        plane_wave_seconds,
        plane_wave_parts,
        batched_columns: v_pairs
            .iter()
            .zip(&v_targets)
            .map(|(&pairs, &targets)| {
                LevelShape {
                    pairs,
                    targets: targets as u64,
                }
                .batched_columns()
            })
            .collect(),
        v_pairs: v_pairs.into_iter().map(|n| n as usize).collect(),
        v_targets,
        block_visits,
        batched_term: fmm.report().level_shapes().is_some(),
        m2l_block_targets: fmm.report().operator().m2l_block_targets(),
        empty_boxes: fmm.report().empty_boxes(),
        left_out: core::array::from_fn(|i| totals[i] as usize),
        remote_multipoles: totals[8] as usize,
        remote_multipoles_by_level,
        exchange_sent,
        signature_scratch,
        near_v: fmm.report().near_v(),
        far_interactions,
        near_wx: fmm.report().near_wx(),
        wx_near: wx_totals.map(|n| n as usize),
        v_near: [v_totals[0] as usize, v_totals[1] as usize],
        source_points: [v_totals[2] as usize, v_totals[3] as usize],
        p2p_seconds,
        near_interactions,
        diagonal: fmm.report().operator().diagonal(),
        diagonal_build_kind: fmm.report().operator().diagonal_build(),
        phi_step: fmm.report().operator().phi_step(),
        phi_steps: (0..fmm.nlevels())
            .map(|l| fmm.report().operator().phi_step_on(l))
            .collect(),
        diagonal_classes: diagonal.classes,
        diagonal_pairs: diagonal.pairs,
        diagonal_conversions: diagonal.conversions,
        diagonal_seconds: diagonal.seconds,
        diagonal_build: diagonal.build,
        diagonal_multiply_adds: diagonal.multiply_adds,
        diagonal_model: diagonal_model(case, &fmm, size * threads),
        diagonal_costs: fmm.report().operator().diagonal_costs(),
        taken_from_waves: (0..fmm.nlevels())
            .map(|l| fmm.report().operator().taken_from_waves(l))
            .collect(),
        v_after_plan: fmm.report().v_after_plan(),
        v_crossovers: {
            let before = fmm.report().v_crossovers();
            let after = fmm.report().v_crossovers_after_plan().unwrap_or(before);
            before.iter().zip(after).map(|(&b, &a)| [b, a]).collect()
        },
        wx_crossovers: fmm.report().wx_crossovers().to_vec(),
        near_costs_named: case.v_costs.is_some() || case.wx_costs.is_some(),
        replanned: fmm.report().replanned(),
        v_raised_price: fmm.report().v_raised_price(),
        yukawa_v_price: fmm.report().yukawa_v_price(),
        yukawa_replanned: fmm.report().yukawa_replanned(),
        yukawa_planned_m2l: fmm
            .report()
            .yukawa_planned_m2l()
            .unwrap_or_default()
            .to_vec(),
        pruning: fmm.report().pruning(),
        pruned_levels: fmm.report().pruned_levels(),
        raised_v_shapes: fmm
            .report()
            .raised_v_shapes()
            .map(|shapes| shapes.iter().map(|s| [s.leaves, s.pairs]).collect())
            .unwrap_or_default(),
        table_levels,
        table_store_bytes,
        family_tables,
        memory,
        errors,
        checksum,
        regimes: fmm.report().regimes(),
        diagonal_damping: fmm.report().operator().diagonal_damping(),
        node_tables: fmm.report().node_tables(),
        cut: (fmm.report().work_cut(), fmm.report().recut()),
        matrix_bytes_on_rank: {
            let local = fmm.report().operator().matrix_bytes_on_rank() as u64;
            let mut largest = 0u64;
            comm.all_reduce_into(&local, &mut largest, SystemOperation::max());
            largest as usize
        },
        diagonal_table_bytes: {
            let local = fmm.report().operator().diagonal_table_bytes() as u64;
            let mut largest = 0u64;
            comm.all_reduce_into(&local, &mut largest, SystemOperation::max());
            largest as usize
        },
        diagonal_bytes_on_rank: {
            let local = fmm.report().operator().diagonal_bytes_on_rank() as u64;
            let mut largest = 0u64;
            comm.all_reduce_into(&local, &mut largest, SystemOperation::max());
            largest as usize
        },
        node_signature_bytes: {
            let op = fmm.report().operator();
            let local = [
                op.diagonal_node_signature_bytes() as u64,
                op.diagonal_node_signature_bytes_on_rank() as u64,
            ];
            let mut largest = [0u64; 2];
            comm.all_reduce_into(&local[..], &mut largest[..], SystemOperation::max());
            largest.map(|b| b as usize)
        },
        diagonal_barriers,
        node_memory,
        rank_work,
        work_costs,
        rank_memory,
        top: (fmm.report().top_cap(), fmm.report().top_threshold()),
        sources: case.sources,
        routing: fmm.report().multipole_routing(),
        multipole_buffers: fmm.report().multipole_buffers(),
        backend: case.backend,
        device,
        global: {
            let report = fmm.report().global_locals();
            let local =
                [report.assigned, report.left, report.sent, report.received].map(|n| n as u64);
            let mut all = [0u64; 4];
            comm.all_reduce_into(&local[..], &mut all[..], SystemOperation::sum());
            let [assigned, left, sent, received] = all.map(|n| n as usize);
            (
                fmm.report().global_assignment(),
                GlobalLocalsReport {
                    assigned,
                    left,
                    sent,
                    received,
                },
            )
        },
        pool_threads: {
            let local = fmm.report().threads() as u64;
            let (mut fewest, mut most) = (0u64, 0u64);
            comm.all_reduce_into(&local, &mut fewest, SystemOperation::min());
            comm.all_reduce_into(&local, &mut most, SystemOperation::max());
            [fewest as usize, most as usize]
        },
        form_choices: fmm.report().form_choices().to_vec(),
        pool_work: fmm.report().pool_work(),
        yukawa_predicted_differs: fmm
            .report()
            .yukawa_predicted_differs()
            .unwrap_or_default()
            .to_vec(),
        precision: case.precision,
        tree_growth: fmm.report().tree_shape().growth,
        term_tolerances: (0..fmm.nlevels())
            .map(|l| {
                fmm.report()
                    .operator()
                    .level_tolerances()
                    .map(|t| t.level(l))
            })
            .collect(),
    };
    Ok(Run {
        row,
        output,
        domain: *fmm.domain(),
    })
}

/// [`Row::device`] (Helmholtz CH7.6): with a device backend the counters of every rank summed (one
/// all-reduce, reached on every rank alike: the backend is the case's, the same on every rank), and
/// the placement per kind; `None` on the host.
fn device_summary<T: SimdScalar + Equivalence + Default, C: CommunicatorCollectives>(
    comm: &C,
    fmm: &HelmholtzFmm<'_, T, C>,
    backend: Backend,
) -> Option<DeviceSummary> {
    if backend == Backend::Host {
        return None;
    }
    #[cfg(feature = "gpu")]
    let local: [u64; 26] = {
        let c = fmm.device_counters().unwrap_or_default();
        let counts = |k: tetraleaf_kernels::Counters| {
            [
                k.uploads,
                k.upload_bytes,
                k.downloads,
                k.download_bytes,
                k.launches,
                k.syncs,
                k.windows,
            ]
        };
        let mut all = [0u64; 26];
        all[..7].copy_from_slice(&counts(c.build));
        all[7..14].copy_from_slice(&counts(c.evaluation));
        all[14..18].copy_from_slice(&[
            c.diagonal_launches,
            c.diagonal_host_pairs,
            c.matrix_launches,
            c.plane_wave_launches,
        ]);
        all[18..].copy_from_slice(&c.host_calls);
        all
    };
    // Without the feature no device backend builds (`SettingsError::BackendNotCompiled`), so this
    // is not reached; the collective stays the same on every rank.
    #[cfg(not(feature = "gpu"))]
    let local = [0u64; 26];
    let mut summed = [0u64; 26];
    comm.all_reduce_into(&local[..], &mut summed[..], SystemOperation::sum());
    // The S → F seconds, the slowest rank's (Helmholtz CH7.8).
    #[cfg(feature = "gpu")]
    let s2f = fmm
        .device_counters()
        .map_or(0, |c| c.diagonal_s2f.as_nanos() as u64);
    #[cfg(not(feature = "gpu"))]
    let s2f = 0u64;
    let mut slowest = 0u64;
    comm.all_reduce_into(&s2f, &mut slowest, SystemOperation::max());
    Some(DeviceSummary {
        build: core::array::from_fn(|i| summed[i]),
        evaluation: core::array::from_fn(|i| summed[7 + i]),
        m2l: core::array::from_fn(|i| summed[14 + i]),
        placement: OperatorKind::ALL.map(|kind| fmm.placement(kind)),
        host_calls: core::array::from_fn(|i| summed[18 + i]),
        diagonal_s2f_ns: slowest,
    })
}

/// [`Row::rank_work`] (Helmholtz CHA.7d1): every rank's counts per level and kind, the last
/// evaluation's level-call seconds and the diagonal form's barriers (over `before`, the
/// operator's times before it), all-gathered in rank order.
fn rank_work<T: SimdScalar + Equivalence + Default, C: CommunicatorCollectives>(
    comm: &C,
    fmm: &HelmholtzFmm<'_, T, C>,
    before: &[DiagonalTimes],
) -> Vec<RankWork> {
    let nlevels = fmm.nlevels();
    let counts = fmm.report().level_counts();
    debug_assert_eq!(counts.len(), nlevels, "the plan's levels are the FMM's");
    let blocks = fmm.report().block_level_counts();
    let local_counts: Vec<u64> = (0..nlevels)
        .flat_map(|l| {
            let c = counts.get(l).copied().unwrap_or_default();
            let mut row = [0u64; 18];
            row[..8].copy_from_slice(&c.kinds.to_array());
            row[8] = c.v_boxes;
            // The rest: the level's counts less every own block's. Each row goes to at most one block
            // (`block_level_counts` visits the same rows as `level_counts`), so no subtraction underflows.
            row.copy_within(0..9, 9);
            for block in &blocks {
                let b = block.get(l).copied().unwrap_or_default();
                for (rest, n) in row[9..17].iter_mut().zip(b.kinds.to_array()) {
                    *rest -= n;
                }
                row[17] -= b.v_boxes;
            }
            row
        })
        .collect();
    let timings = fmm.kind_timings();
    let zero = DiagonalTimes::default();
    let local_seconds: Vec<f64> = (0..nlevels)
        .flat_map(|l| {
            let mut row = [0.0f64; 9];
            for (kind, time) in timings.iter() {
                row[kind as usize] = time.levels.get(l).map_or(0.0, Duration::as_secs_f64);
            }
            let after = fmm
                .report()
                .operator()
                .diagonal_times()
                .get(l)
                .copied()
                .unwrap_or(zero);
            let before = before.get(l).copied().unwrap_or(zero);
            row[8] = (after.barriers - before.barriers).as_secs_f64();
            row
        })
        .collect();
    let size = comm.size() as usize;
    let mut all_counts = vec![0u64; size * local_counts.len()];
    comm.all_gather_into(&local_counts[..], &mut all_counts[..]);
    let mut all_seconds = vec![0.0f64; size * local_seconds.len()];
    comm.all_gather_into(&local_seconds[..], &mut all_seconds[..]);
    let per_rank = 9 * nlevels;
    (0..size)
        .map(|r| {
            let counts = &all_counts[2 * r * per_rank..2 * (r + 1) * per_rank];
            let seconds = &all_seconds[r * per_rank..(r + 1) * per_rank];
            let rows = counts.as_chunks::<18>().0;
            RankWork {
                counts: rows
                    .iter()
                    .map(|row| core::array::from_fn(|k| row[k]))
                    .collect(),
                rest: rows
                    .iter()
                    .map(|row| core::array::from_fn(|k| row[9 + k]))
                    .collect(),
                seconds: seconds
                    .as_chunks::<9>()
                    .0
                    .iter()
                    .map(|s| core::array::from_fn(|k| s[k]))
                    .collect(),
                barriers: seconds.as_chunks::<9>().0.iter().map(|s| s[8]).collect(),
            }
        })
        .collect()
}

/// [`Row::rank_memory`] (Helmholtz CH8.1a): every rank's node, `level_memory` and exchanges'
/// values received per level, and the values the multipole exchange's buffers hold (Helmholtz
/// CH8.8), all-gathered in rank order.
fn rank_memory<T: SimdScalar + Equivalence + Default, C: CommunicatorCollectives>(
    comm: &C,
    fmm: &HelmholtzFmm<'_, T, C>,
) -> Vec<RankMemory> {
    const FIELDS: usize = 18;
    let levels = fmm.report().level_memory();
    let traffic = fmm.report().exchange_traffic();
    let received = |all: &[tetraleaf_exec::fmm::Traffic], l: usize| {
        all.get(l).map_or(0, |t| t.values_received) as u64
    };
    let mut local = vec![fmm.report().multipole_node() as u64];
    for (l, m) in levels.iter().enumerate() {
        local.extend([
            m.held as u64,
            m.computed as u64,
            m.multipole_size as u64,
            m.local_size as u64,
            m.multipoles as u64,
            m.locals as u64,
            m.top_boxes as u64,
            m.top_sent as u64,
            m.top_written as u64,
            m.signature_values.map_or(u64::MAX, |v| v as u64),
            received(&traffic.multipoles, l),
            received(&traffic.reduction, l),
            m.ghosts as u64,
            traffic.multipoles.get(l).map_or(0, |t| t.messages_sent) as u64,
            traffic.multipoles.get(l).map_or(0, |t| t.messages_received) as u64,
            m.local_boxes as u64,
            m.window_ghosts as u64,
            traffic.multipoles.get(l).map_or(0, |t| t.values_sent) as u64,
        ]);
    }
    local.push(fmm.report().exchange_held() as u64);
    let size = comm.size() as usize;
    let mut all = vec![0u64; size * local.len()];
    comm.all_gather_into(&local[..], &mut all[..]);
    all.chunks(local.len())
        .map(|rank| {
            let fields = rank[1..rank.len() - 1].as_chunks::<FIELDS>().0;
            RankMemory {
                node: rank[0] as usize,
                levels: fields
                    .iter()
                    .map(|f| LevelMemory {
                        held: f[0] as usize,
                        computed: f[1] as usize,
                        multipole_size: f[2] as usize,
                        local_size: f[3] as usize,
                        multipoles: f[4] as usize,
                        locals: f[5] as usize,
                        top_boxes: f[6] as usize,
                        top_sent: f[7] as usize,
                        top_written: f[8] as usize,
                        signature_values: (f[9] != u64::MAX).then_some(f[9] as usize),
                        ghosts: f[12] as usize,
                        local_boxes: f[15] as usize,
                        window_ghosts: f[16] as usize,
                    })
                    .collect(),
                received: fields
                    .iter()
                    .map(|f| [f[10] as usize, f[11] as usize])
                    .collect(),
                messages: fields
                    .iter()
                    .map(|f| [f[13] as usize, f[14] as usize])
                    .collect(),
                sent: fields.iter().map(|f| f[17] as usize).collect(),
                held: rank[rank.len() - 1] as usize,
            }
        })
        .collect()
}

/// [`Row::diagonal_model`] (Helmholtz CH4.3b1): per level k a, the bound's classes and the
/// time rule's modelled seconds of the level by the form, by RCR and by the waves, the
/// thread-ns over `cores` (ranks × threads).
fn diagonal_model<T: SimdScalar + Equivalence + Default, C: CommunicatorCollectives>(
    case: &Case,
    fmm: &HelmholtzFmm<'_, T, C>,
    cores: usize,
) -> Vec<[f64; 5]> {
    let op = fmm.report().operator();
    let costs = op.diagonal_costs();
    let shapes = op.diagonal_shapes().unwrap_or(&[]);
    let epsilon = match case.degrees {
        Degrees::Tolerance(epsilon) => Some(epsilon),
        Degrees::PerLevel(_) => None,
    };
    let seconds = |ns: f64| ns / 1e9 / cores.max(1) as f64;
    (0..fmm.nlevels())
        .map(|l| {
            let r = radius(l, fmm.domain());
            let k_hat = Complex::new(case.k.0 * r, case.k.1 * r);
            let ka = k_hat.re * 3f64.sqrt();
            // The degree as run: on a level the waves raised the resolving degree, which the
            // time rule keeps whatever M2L runs (Helmholtz CH4.3b2a).
            let p = op.degree(l);
            let base = op.base_degree(l);
            let shape = shapes.get(l).copied().unwrap_or_default();
            let classes = match epsilon {
                Some(epsilon) if l >= 2 => diagonal_rule_classes::<f64>(
                    p,
                    k_hat,
                    epsilon,
                    op.diagonal_build(),
                    op.diagonal_damping(),
                ),
                _ => Vec::new(),
            };
            let p_w = match epsilon {
                Some(epsilon) if p == base => plane_wave_degree(base, epsilon),
                _ => p,
            };
            [
                ka,
                classes.len() as f64,
                seconds(costs.diagonal_level(p, &shape, &classes)),
                seconds(costs.rcr_level(p, &shape)),
                seconds(op.modelled_wave_costs(l, p_w).plane_wave_level(p_w, &shape)),
            ]
        })
        .collect()
}

/// The diagonal M2L's columns of a [`Row`] (Helmholtz CH4.2b2).
struct DiagonalColumns {
    classes: Vec<usize>,
    pairs: Vec<[usize; 2]>,
    conversions: Vec<[usize; 2]>,
    seconds: Vec<[f64; 6]>,
    build: Vec<[f64; 2]>,
    multiply_adds: Vec<u64>,
    barriers: Vec<f64>,
}

/// [`DiagonalColumns`] of the last evaluation of `fmm`, its times and counts before it given:
/// one all-reduce (sum) of the counts and one (max) of the times.
fn diagonal_columns<T: SimdScalar + Equivalence + Default, C: CommunicatorCollectives>(
    comm: &C,
    fmm: &HelmholtzFmm<'_, T, C>,
    before: &[DiagonalTimes],
    counts_before: &DiagonalCounts,
) -> DiagonalColumns {
    let (op, nlevels) = (fmm.report().operator(), fmm.nlevels());
    let counts = op.diagonal_counts();
    let last = |after: &[usize], before: &[usize], l: usize| {
        (after.get(l).copied().unwrap_or(0) - before.get(l).copied().unwrap_or(0)) as u64
    };
    let local: Vec<u64> = (0..nlevels)
        .flat_map(|l| {
            [
                last(&counts.diagonal_pairs, &counts_before.diagonal_pairs, l),
                last(&counts.rcr_pairs, &counts_before.rcr_pairs, l),
                last(&counts.signatures, &counts_before.signatures, l),
                last(&counts.back, &counts_before.back, l),
            ]
        })
        .collect();
    let mut summed = vec![0u64; local.len()];
    comm.all_reduce_into(&local[..], &mut summed[..], SystemOperation::sum());
    let zero = DiagonalTimes::default();
    let local: Vec<f64> = (0..nlevels)
        .flat_map(|l| {
            let after = op.diagonal_times().get(l).copied().unwrap_or_default();
            let before = before.get(l).copied().unwrap_or(zero);
            let built = op.diagonal_build_time(l).unwrap_or_default();
            [
                after.signatures - before.signatures,
                after.targets - before.targets,
                after.s2f - before.s2f,
                after.pairs - before.pairs,
                after.f2r - before.f2r,
                after.rcr - before.rcr,
                built.0,
                built.1,
                after.barriers - before.barriers,
            ]
            .map(|d| d.as_secs_f64())
        })
        .collect();
    let mut slowest = vec![0.0f64; local.len()];
    comm.all_reduce_into(&local[..], &mut slowest[..], SystemOperation::max());
    let counts = summed.as_chunks::<4>().0;
    let times = slowest.as_chunks::<9>().0;
    DiagonalColumns {
        classes: (0..nlevels)
            .map(|l| op.diagonal_classes(l).map_or(0, |c| c.len()))
            .collect(),
        pairs: counts
            .iter()
            .map(|c| [c[0] as usize, c[1] as usize])
            .collect(),
        conversions: counts
            .iter()
            .map(|c| [c[2] as usize, c[3] as usize])
            .collect(),
        seconds: times
            .iter()
            .map(|t| core::array::from_fn(|i| t[i]))
            .collect(),
        build: times.iter().map(|t| [t[6], t[7]]).collect(),
        multiply_adds: (0..nlevels)
            .map(|l| op.diagonal_multiply_adds(l).unwrap_or(0))
            .collect(),
        barriers: times.iter().map(|t| t[8]).collect(),
    }
}

/// k as a complex number.
pub fn complex_k(case: &Case) -> Complex<f64> {
    Complex::new(case.k.0, case.k.1)
}
