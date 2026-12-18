//! The Helmholtz device operator (Helmholtz CH7.2a; feature `gpu`): the device path of the
//! [Helmholtz FMM](super::fmm), on which the device kernels of H7 run (CH7.2c's P2P, CH7.3's
//! leaf operators, CH7.1's and CH7.4's translations). Proposal §6.5; the plan to
//! H9.G, decisions 7 and 11 (docs/helmholtz/roadmap.md). Laplace's device operator,
//! [`crate::device`], is its model; nothing of it changes.
//!
//! # Precision and backends
//!
//! f64 only, on the CPU runtime and CUDA (proposal §6.5, amended at the plan of 2026-12-12):
//! [`HelmholtzFmmBuilder::build`](super::fmm::HelmholtzFmmBuilder::build) refuses f32 with a
//! device backend and refuses Metal, which has no f64, before any table is built, agreed in
//! step 1 ([`HelmholtzFmmError::DevicePrecision`](super::fmm::HelmholtzFmmError::DevicePrecision)).
//! The f32 contracts are the roadmap's CH7.7.
//!
//! # Placement per kind
//!
//! Every operator kind runs on the host path unless its device kernel exists: the wrapped
//! [`HelmholtzOperator`] runs it, on the same data, in the same order, so a kind on the host
//! gives the host FMM's bits. P2P (Helmholtz CH7.2c), the leaf operators P2M, L2P, M2P and
//! P2L (CH7.3d) and the translations M2M, L2L and M2L (CH7.1b) run on the device
//! ([`HelmholtzFmm::placement`](super::fmm::HelmholtzFmm::placement)), M2L on the levels whose M2L
//! is Rotation's (CH7.1b), the diagonal form's (CH7.4b), Batched's or Dense's (CH7.1c) or the
//! exponential M2L's (CH7.5d2), and Classes' levels on the host;
//! [`HelmholtzFmmBuilder::host_fallback`](super::fmm::HelmholtzFmmBuilder::host_fallback) puts any
//! kind on the host, and with all eight there the output is the host FMM's bit for bit.
//!
//! # P2P on the device (Helmholtz CH7.2c)
//!
//! One launch of `tetraleaf_kernels::helmholtz_p2p` per level call whose near view has an entry
//! and whose leaves hold a target: the level's near view (the plan's, its rows the batch's
//! leaves), the leaves' levels and indices, the source store (local leaves and ghost tail) and
//! the target input on the device, k̂ of the level in f64 (`HelmholtzTables::k_hat`), on Yukawa
//! the real path at κ̂ = Im k̂ with the c m real columns, else the complex path with c columns
//! per vector and m vectors; charges, dipoles or both as the densities say (the kernels' source
//! chunk is the densities'). It adds into the device target output in the evaluator's order,
//! and moves nothing. The kernels' accuracy
//! contract is the host kernel's (`tetraleaf_kernels::helmholtz_p2p`, "Contract"), so the
//! output is the host FMM's to rounding, not bit for bit: within 10⁻¹² relative L2 and with the
//! host's errors against the direct sum to 0.1 % (`tests/helmholtz_device.rs`). The kernel is
//! deterministic, and a target's sum does not depend on the launch's rows, so P ranks give the
//! one-rank device FMM's bits.
//!
//! The layout: on CUDA `P2pLayout::default_for` (a cube of 32 units per target leaf, Phase 4S
//! T7); on the CPU runtime a cube of one unit (the Helmholtz kernels have no CPU layout, and a
//! multi-unit cube's `sync_cube` is a spin barrier there, which made ranks sharing cores 140×
//! slower in Phase 6 T7): the CPU runtime is for correctness. Checked when the stores are
//! attached, a refusal the build's `FmmError::Device`.
//!
//! # The leaf operators on the device (Helmholtz CH7.3d)
//!
//! One launch of `tetraleaf_kernels::helmholtz_leaf`'s kernel per level call with rows, entries
//! and (L2P, M2P) targets, as the host's level call: none on a pruned level
//! ([`HelmholtzOperator`]'s `skips`). Each takes the degree p of the level's leaf operators and
//! the stride q of its stores (p < q on a level raised under `PlaneWaveRaise::M2l`), the stored
//! form's s and β of `tetraleaf_ref::helmholtz::Level` in f64, and the densities' path, columns
//! and sources, as the host forms them:
//!
//! | Kind | Rows, entries (the plan's view) | k̂, units | p, q | Moves |
//! | --- | --- | --- | --- | --- |
//! | P2M on level l | every box of l, its local leaf (`p2m`) | k r_l, `Level::new(k̂, 1)` | l's | the level's multipoles up, then down |
//! | P2L on level l | the boxes of l's local window, their X lists (`x`, re-based) | `k_hat(l − 1)`, `Level::new(k̂, 1/2)` | l's | the window's locals up, then down |
//! | L2P on level l | the local leaves, their box (`l2p`) | k r_l, `Level::new(k̂, 1)` | l's | the window's locals up |
//! | M2P on level l | the local leaves, their W lists (`w`) | `k_hat(l)`, `Level::new(k̂, 1/2)` | l + 1's | level l + 1's multipoles up |
//!
//! The layout is `default_layout_for` at p and the densities' sources (on the CPU runtime a cube
//! of one unit and a tile of one, correctness only; on CUDA 32 units and a tile fitted to the
//! shared memory). A level whose leaf degree exceeds `HELMHOLTZ_LEAF_MAX_DEGREE` (510) runs that
//! call on the host operator (P2M and P2L on the host stores; L2P and M2P through the mirror,
//! below): the kernels' capacities stop there. The kernels' contracts are per term or per
//! target (C = 10; docs/helmholtz/tasks/CH7.3a.md to CH7.3c.md), so the output is the host
//! FMM's within its error, not bit for bit (docs/helmholtz/tasks/CH7.3d.md); every output value
//! has one owner and depends on its row's entries in their order alone, so P ranks give the
//! one-rank device FMM's bits.
//!
//! # The translations on the device (Helmholtz CH7.1b)
//!
//! One launch of `tetraleaf_kernels::helmholtz_rcr` per level call (M2M once per upward pass) with
//! entries, as the host's level call, from the RCR tables' own arrays
//! (`tetraleaf_tables::helmholtz::device`), uploaded at attach with the plan's grouped views:
//!
//! | Kind | Rows, entries (the plan's view) | Input region (first box) | Output region | Path |
//! | --- | --- | --- | --- | --- |
//! | M2M into level l, each pass | every box of l, its children and octants (`m2m_local`, `m2m_global`) | level l + 1's multipoles (0) | level l's multipoles | real steps for real k and Yukawa, else complex; the multipoles' planes |
//! | L2L into level l | the boxes of l's local window, their parent and octant (`l2l`, re-based) | level l − 1's window's locals (its start) | the window's locals | as M2M, the locals' planes |
//! | M2L on level l | the boxes of l's local window, their V lists (`v`, re-based) | level l's multipoles (0) | the window's locals | complex (one or two planes in), Yukawa real |
//!
//! Each takes the tables' degrees (p_in, p_out of the coaxial step; the stride degrees q of the
//! levels' expansions, p < q on a raised level) and the columns of the RCR tables (one plane per
//! real charge column on Yukawa). A call runs on the host operator, on the host stores and with no
//! transfer, where the host skips it (a pruned level; M2L's override `Off`), where the level's
//! degree exceeds what the kernels take on the device (`rcr_max_degree`: the working vectors in
//! shared memory, 31 on a 32 kB CPU runtime, 84 on the H100 for the complex path), and for M2L
//! wherever the level's M2L is not Rotation's: Classes on the host; the waves (CH7.5d2),
//! diagonal form, Batched and Dense on their own device calls (below), each on the host where its
//! kernels do not take the level. Such an M2L reaches the host operator on every rank. The kernel's contract is per value
//! (C (p + 1) u A, docs/helmholtz/tasks/CH7.1a.md), so the output is the host FMM's within its
//! error, and each value has one owner adding its row's entries in order: P ranks give the one-rank
//! device FMM's bits. The M2L's block sets of a level without stored blocks are formed on the host
//! at attach, as the application forms them.
//!
//! # The diagonal form on the device (Helmholtz CH7.4b)
//!
//! A level whose host M2L is the diagonal form's (`HelmholtzOperator::diagonal_device_level`: not
//! pruned, not left out, no waves, the form's tables) runs its M2L with
//! `tetraleaf_kernels::helmholtz_diagonal` (CH7.4a), the host level call restated: at attach the
//! level's conversions and transfer functions (the host's own tables, per node or per rank as
//! `NodeTables` built them) are uploaded, and from the plan's V view of the local window the slots
//! (the sources with a diagonal pair, ascending box index, as the host numbers them), the targets
//! with a diagonal pair with their (slot, offset) entries in row order, and the level's other pairs
//! as a grouped view. Per level call, as a translation's: the level's multipoles and the window's
//! locals up; S → F of every slot's m signatures, a batch of slots at a time; per chunk of targets
//! the accumulators zeroed, the pairs in row order and F → R added into the locals; then the other
//! pairs on `helmholtz_rcr` (CH7.1a) in row order, where the level's degree is within
//! `rcr_max_degree`; the locals down; and where it is not, the other pairs on the host stores after
//! the download, `HelmholtzTables::m2l` per pair in row order (serial). Each target's local is its
//! diagonal pairs in row order, its F → R, then its other pairs in row order, the host's order, so P
//! ranks give the one-rank device FMM's bits; batches and chunks (`DIAGONAL_DEVICE_BUDGET`, 256 MiB
//! per working buffer) change no bit. The kernels agree with the host's tables to rounding
//! (CH7.4a's contracts), so the output is the host FMM's within its error. The kernels take the
//! degree at run time: one compile per kernel, not per level or degree. The device's φ step is the
//! product's (D10), whatever `HelmholtzPhiStep` names for the host. A level whose slots' signatures
//! exceed the kernels' 32-bit index range runs on the host. The host operator's diagonal counts and
//! times (`diagonal_counts`, `diagonal_times`) stay zero for the levels the device takes;
//! `HelmholtzDeviceCounters::diagonal_launches` and `diagonal_host_pairs` count them. The host operator
//! still sizes its per-rank signature store at build (the levels' choice reads the source counts),
//! which a device-run level never fills: a known cost, the roadmap's CH7.8.
//!
//! With a device backend the source signatures are each rank's
//! (`HelmholtzFmmBuilder`'s `signatures_per_node` is false; the user at CH7.4a, 2026-12-15: "Per
//! rank on device (Recommended)"): no diagonal level call, on the device or on the host fallback,
//! is a collective over the node. The levels the form takes are the host operator's choice under
//! that setting, on every rank alike.
//!
//! # The matrix levels on the device (Helmholtz CH7.1c)
//!
//! A level whose host M2L is Batched's level call or Dense's pairs (`HelmholtzOperator`'s
//! `matrix_device_level`: not pruned, not left out, no waves, no diagonal form) runs its M2L on
//! Laplace's grouped GEMM (`tetraleaf_kernels::translate::grouped`), unchanged, over the split planes
//! as columns of n = (p + 1)² values: per box and vector each multipole plane is a source column and
//! each local plane a row, and per V offset d the real products of proposal §4 are entries of their
//! own, with the tables as groups (the private module `matrix`'s table): A_i, A_r and −A_i per
//! offset for two multipole planes, Batched's A_r and A_i for one, one real matrix for Yukawa. So
//! each local plane adds, per offset in row order, the host's products in the host's order (Batched's
//! L_r += A_r M_r − A_i M_i, L_i += A_i M_r + A_r M_i), each product a GEMM column (an `fma` chain
//! from zero, k ascending) added by the reduction: the host's locals to rounding, not bit for bit.
//! At attach, per such level with a V pair and n ≤ 441 (the GEMM's largest order; a larger level runs
//! on the host): the tables (Batched's split planes, Dense's [A_r; A_i] split; −A_i stored, so two
//! planes hold 1.5× Batched's bytes), the view and its plan under Laplace's static rule for f64
//! (`tune::static_layout`, `static_gather`, the hand-written GEMM, `default_scratch_bytes`), one chunk
//! scratch for all such levels (the largest plan's). Per level call, as a translation's: the level's
//! multipoles and the window's locals up, the GEMM's launches (three per chunk, two with the fused
//! gather; `HelmholtzDeviceCounters::matrix_launches`), the locals down. Each local value has one
//! owner adding its row in order and chunks change no bit, so P ranks give the one-rank device FMM's
//! bits. The GEMM compiles per order n: one variant per distinct degree of the matrix levels. Classes
//! (`HelmholtzM2l::Classes`) stays on the host.
//!
//! # The exponential M2L on the device (Helmholtz CH7.5d2)
//!
//! A level whose host M2L is the exponential M2L (`HelmholtzOperator::plane_wave_device_level`: not
//! pruned, not left out, the level's waves) runs merge and shift on `tetraleaf_kernels::
//! helmholtz_plane_wave` (CH7.5d1), the host level call restated: at attach the level's tables
//! (`PlaneWaveLevel`'s and `MergeLevel`'s arrays, the host's own) are uploaded, and the window's V
//! view is cut into chunks of whole parents (the private module `plane_wave`): the parents in the
//! window's order while their working blocks of 2W values, times the vectors, fit the host's waves
//! bound (`HelmholtzOperator::plane_wave_buffer`, the tuning's `plane_wave_budget` over the ranks per
//! node): six wave blocks per distinct source, and each parent's accumulators and incoming blocks
//! (an upper count), so a chunk's waves, accumulators and incoming blocks together stay within it;
//! one parent always. Each
//! chunk's lists are CH7.5d1's, per vector in turn in the host's order (`PlaneBuffer::chunk`,
//! `driver::plane`'s `sources_by_slot` and `parent_call`): the sources in their order of first reading, each parent's
//! slots from its children's rows, per direction the geometry's accumulators whose mask meets the
//! computed children over their slots ascending, per computed child its accumulators in mask
//! order; source box b is multipole column b m + v of the level (from box 0), target t local
//! column (t − window start) m + v. One plan per chunk, the working buffers of the widest. Per
//! level call, as a translation's: the level's multipoles and the window's locals up, four launches
//! per chunk (`HelmholtzDeviceCounters::plane_wave_launches`), the locals down. A level whose degree
//! is above the kernels' on the device (`helmholtz_plane_wave_max_degree`: 35 on a 32 kB cube, 47 on
//! the H100) runs on the host. Each target's local is its frames' waves in the host's order and
//! depends on its parent's sources alone, so chunks, budgets and P ranks change no bit; the kernels
//! agree with the host's steps to rounding (CH7.5d1's contracts), so the output is the host FMM's
//! within its error (docs/helmholtz/tasks/CH7.5d2.md). The host operator's waves counts and times
//! (`plane_wave_counts`, `plane_wave_times`) stay zero for the levels the device takes.
//!
//! # Residency
//!
//! | Data | On the device | Uploaded | Downloaded |
//! | --- | --- | --- | --- |
//! | source store | every leaf of the numbering, the `LeafStore` layout (CONVENTIONS §3.13, §3.15) | the local leaves every evaluation (coordinates and strengths); on several ranks the ghost tail at `HostData::ReceivedSources` | never |
//! | target input | the `LeafStore` layout | once at build | never |
//! | views | per level the near, P2M, P2L, M2P and L2P views (`IndexView`), every box's index (`BoxCoordinates`), the leaves' levels and indices (`LeafCoordinates`), the source and target point offsets (`PointOffsets`) | once at build | never |
//! | target output | the `LeafStore` layout | by host-fallback calls of L2P, M2P and P2P | once per evaluation, and by host-fallback calls |
//! | multipoles, locals | the evaluator's host stores; two device buffers for the regions of a call (each the largest of a level's multipoles and a window's locals) | by each leaf call on the device, its region; by each translation, its input and output regions | by P2M and P2L on the device, and by each translation, their output region |
//! | translations' tables | per level and kind on the device: the coaxial steps, the block sets, a selector per group | once at build | never |
//! | the diagonal form's | per diagonal level: the conversions, the transfer functions, the slots, targets and pairs, the slots' signatures, a batch's scratch and a chunk's accumulators | once at build (the buffers allocated) | never |
//! | the matrix levels' | per Batched or Dense level: the tables in the GEMM's groups, the view and its plan; one chunk scratch | once at build | never |
//! | the exponential M2L's | per level with waves: its tables, a plan per chunk of parents, the waves, accumulators and incoming blocks of the widest chunk | once at build | never |
//!
//! The multipoles and locals stay in the evaluator's host stores (CH7.3's decision, its plan
//! `docs/helmholtz/tasks/CH7.3a.md`, kept for the translations at CH7.1b's plan, the user,
//! 2026-12-15: "Keep per-call regions (Recommended)"): each leaf call and translation on the device
//! uploads the regions it reads and adds into and downloads what it added, so on several ranks
//! every exchange but the sources' runs on the host stores as it does without a device
//! (`host_data` lists each event and why it moves nothing); the source exchange's ghost tail is
//! uploaded when it arrives. Making the expansions resident on the device, and mirroring the
//! exchanges, is the roadmap's CH7.8. An M2L call the device does not take reaches the host
//! operator, with no early return here: a level with the diagonal form's source signatures per
//! node is a collective over the node there (Helmholtz CH8.0c2a).
//!
//! A host-fallback call of L2P, M2P or P2P downloads its leaves' region of the device target
//! output into a host mirror (one sync), runs the host operator on the mirror, and uploads the
//! region; a call whose leaves hold no target value moves nothing. After the evaluator's stages
//! the device operator downloads the whole target output into the mirror, and the FMM's output
//! pass reads it there: the host output pass, unchanged.
//!
//! An upload of a region copies it (`Device::write`), an allocation inside the level call that
//! the crate's rules otherwise forbid: the host-fallback calls and the expansions' regions are
//! the transitional path, which resident expansions (CH7.8) and the device kernels replace. With
//! [`Backend::Cpu`](crate::fmm::Backend::Cpu) the FMM keeps its rayon pool, unlike Laplace's
//! device path, since the M2L of the levels the device does not take runs on the host: the CPU
//! runtime and the pool then share the cores.
//!
//! **Per evaluation** (the default placement): one upload of the local source store (its
//! coordinates and strengths), the zeroing launch, one download of the target output, and per
//! level with work one upload, one launch and one download for each of P2M and P2L, one upload
//! and one launch for each of L2P and M2P, one P2P launch, and two uploads, one launch and one
//! download for each translation call on the device (M2M per pass, L2L, M2L; a diagonal level's
//! M2L the same, its launches several, `HelmholtzDeviceCounters::diagonal_launches`, and a matrix
//! level's, `matrix_launches`, and a level with waves', `plane_wave_launches`); on several ranks one
//! upload of the ghost tail. One sync per download. A kind on the host fallback instead moves, for L2P, M2P
//! and P2P, its leaves' region of the target output down and up, and for P2M and P2L nothing.
//!
//! # Device errors
//!
//! A device operation that fails keeps its error and every later device operation is skipped,
//! so every rank runs the stages to the end. The FMM agrees the error in one all-reduce after
//! the output's download: the rank that failed returns
//! `FmmError::Device` (as `HelmholtzFmmError::Build`), the others `HelmholtzFmmError::OtherRank`
//! (Laplace's decision 12 of Phase 4).
//! `HelmholtzFmm::inject_device_error` (doc-hidden) is the test hook.

use std::any::{Any, TypeId};
use std::ops::Range;

use mpi::traits::Equivalence;
use tetraleaf_kernels::helmholtz_diagonal::{
    DiagonalColumns, DiagonalConversionArrays, DiagonalConversions, DiagonalLayout, DiagonalOffset,
    DiagonalPairs, DiagonalScratch, DiagonalTransferArrays, DiagonalTransfers, SampleColumns,
    diagonal_f2r, diagonal_pairs, diagonal_s2f,
};
use tetraleaf_kernels::helmholtz_leaf::{
    HELMHOLTZ_LEAF_MAX_DEGREE, HelmholtzL2pInputs, HelmholtzLeafKind, HelmholtzLeafLevel,
    HelmholtzM2pInputs, HelmholtzP2lInputs, HelmholtzP2mInputs, default_layout_for, helmholtz_l2p,
    helmholtz_m2p, helmholtz_p2l, helmholtz_p2m,
};
use tetraleaf_kernels::helmholtz_p2p::{HelmholtzP2pInputs, HelmholtzP2pKind, helmholtz_p2p};
use tetraleaf_kernels::helmholtz_plane_wave::{
    HelmholtzPlaneWaveArrays, HelmholtzPlaneWaveLayout, HelmholtzPlaneWaveNode,
    HelmholtzPlaneWavePlan, HelmholtzPlaneWaveScratch, HelmholtzPlaneWaveTables,
    helmholtz_plane_wave_max_degree,
};
use tetraleaf_kernels::helmholtz_rcr::{
    HelmholtzRcrArrays, HelmholtzRcrInputs, HelmholtzRcrKind, HelmholtzRcrPlan, HelmholtzRcrTables,
    RcrLayout, RcrSelector, helmholtz_rcr, rcr_max_degree,
};
use tetraleaf_kernels::leaf::LeafLayout;
use tetraleaf_kernels::p2p::P2pLayout;
use tetraleaf_kernels::translate::{
    Accumulate, GemmPolicy, GroupedPlan, Operands, PlanSettings, Tables, TranslationScratch,
    default_scratch_bytes, grouped,
};
use tetraleaf_kernels::view::{
    BoxCoordinates, GroupedArrays, GroupedView, IndexView, LeafCoordinates, PointOffsets,
};
use tetraleaf_kernels::{
    BackendKind, Device, DeviceBuffer, IndexBuffer, KernelError, Precision, SourceKind, movement,
};
use tetraleaf_math::Complex;
use tetraleaf_math::orthonormal::rotation::{
    Scratch as BlockScratch, compact_blocks_len, y_blocks,
};
use tetraleaf_octree::morton;
use tetraleaf_plan::lists::{Csr, GroupedCsr};
use tetraleaf_plan::operator::{
    FmmOperator, FmmSizes, HostData, L2l, L2p, M2l, M2m, M2p, P2l, P2m, P2p, UpwardPass,
};
use tetraleaf_plan::plan::Plan;
use tetraleaf_plan::store::LeafStore;
use tetraleaf_ref::helmholtz::Level;
use tetraleaf_tables::geometry::{M2L_OFFSET_COUNT, OCTANT_COUNT};
use tetraleaf_tables::helmholtz::device::{RcrStep, ShiftGeometry};
use tetraleaf_tables::helmholtz::diagonal::CLASS_COUNT;
use tetraleaf_tables::helmholtz::{HelmholtzScratch, HelmholtzTables};

use self::matrix::Form;
use super::WavenumberKind;
use super::operator::{HelmholtzOperator, MatrixTables};
use crate::device::Counters;
use crate::fmm::{FmmError, OperatorKind, Placement};
use crate::operator::{SimdScalar, SourceType};
use crate::tune::{static_gather, static_layout};

mod matrix;
mod plane_wave;

/// The transfers, launches and syncs of the Helmholtz device operator: of its build and of
/// the last evaluation.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct HelmholtzDeviceCounters {
    /// Everything from opening the device to the end of the build.
    pub build: Counters,
    /// Everything from the local source store's upload (before the evaluator's `reset`) to
    /// the output's download of the last evaluation.
    pub evaluation: Counters,
    /// The launches of the last evaluation inside the diagonal levels' M2L calls on the device
    /// (Helmholtz CH7.4b): several per call (S → F per batch, the pairs and F → R per chunk of
    /// targets, the zeroing of the accumulators, the RCR pairs), within `evaluation`'s.
    pub diagonal_launches: u64,
    /// The other pairs (not diagonal) of the last evaluation's diagonal level calls that ran on the
    /// host after the download, the level's degree above the RCR kernels' (Helmholtz CH7.4b).
    pub diagonal_host_pairs: u64,
    /// The launches of the last evaluation inside the matrix levels' M2L calls on the device
    /// (Helmholtz CH7.1c): three per chunk of Laplace's grouped GEMM (two with the fused gather),
    /// within `evaluation`'s.
    pub matrix_launches: u64,
    /// The launches of the last evaluation inside the exponential M2L's level calls on the device
    /// (Helmholtz CH7.5d2): four per chunk of parents (the outgoing waves, merge, gather, the
    /// locals), within `evaluation`'s.
    pub plane_wave_launches: u64,
}

/// The Helmholtz device operator as the FMM drives it, for any `T` of the FMM; only f64 has
/// one ([`driver`]).
pub(crate) trait HelmholtzDriver<T: SimdScalar>: FmmOperator<Value = T> + Send {
    /// The wrapped host operator.
    fn host(&self) -> &HelmholtzOperator<T>;
    /// Where `kind` runs.
    fn placement(&self, kind: OperatorKind) -> Placement;
    /// Allocates the device's stores once the evaluator exists, and uploads its copy of the
    /// target input after step 8 and the plan's views (Helmholtz CH7.2c, CH7.3d), and allocates
    /// the buffer of the expansions' regions (CH7.3d): `source_counts` the
    /// points of every leaf of the source store's numbering, of which the first
    /// `local_sources` are local (the ghost tail after them); the source store's coordinates
    /// follow with every evaluation. No level call runs before it.
    ///
    /// # Errors
    ///
    /// [`FmmError::Device`] if an allocation or an upload fails, or the device cannot run the
    /// P2P layout.
    fn attach(
        &mut self,
        source_counts: &[usize],
        local_sources: usize,
        target_input: &LeafStore<T>,
        views: &PlanArrays,
    ) -> Result<(), FmmError>;
    /// Uploads the local leaves of the source store, `values` its values (the coordinates
    /// and the strengths of this evaluation), before the evaluator's stages.
    fn begin_evaluation(&mut self, values: Vec<T>);
    /// Downloads the target output of the evaluation into the host mirror, or returns the
    /// first error of the evaluation's device operations.
    fn read_output(&mut self) -> Result<(), KernelError>;
    /// The host mirror of the target output, every leaf in the `LeafStore` layout: after
    /// [`read_output`](Self::read_output), the evaluation's.
    fn output(&self) -> &[T];
    /// The transfers of the build and of the last evaluation.
    fn counters(&self) -> HelmholtzDeviceCounters;
    /// The test hook: the next evaluation fails on this rank at its download.
    fn inject_error(&mut self);
}

/// Why a level call finds the stores: the build attaches them before the evaluator runs.
const ATTACHED: &str = "the build attaches the stores before any call";

/// The kinds with a device kernel, on the device unless `host_fallback` names them: P2P
/// (Helmholtz CH7.2c), the leaf operators (CH7.3d) and the translations (CH7.1b; M2L on the
/// levels whose M2L is Rotation's).
const ON_DEVICE: [OperatorKind; 8] = [
    OperatorKind::P2m,
    OperatorKind::M2m,
    OperatorKind::M2l,
    OperatorKind::P2l,
    OperatorKind::L2l,
    OperatorKind::L2p,
    OperatorKind::M2p,
    OperatorKind::P2p,
];

/// Whether the device's leaf kernels take degree `p` (module documentation, "The leaf
/// operators on the device"): a call above runs the host operator.
fn within_leaf_degrees(p: usize) -> bool {
    p <= HELMHOLTZ_LEAF_MAX_DEGREE
}

/// The stored form's s and β of `Level::new(k̂, radius)` (`tetraleaf_ref::helmholtz::Level`), as
/// the host's leaf calls form them.
fn leaf_level(k: Complex<f64>, radius: f64) -> HelmholtzLeafLevel {
    let level = Level::new(k, radius);
    HelmholtzLeafLevel {
        scale: level.scale(),
        damping: level.damping(),
    }
}

/// The device and the first error of its operations.
struct Link {
    device: Device,
    error: Option<KernelError>,
}

impl Link {
    /// Runs `op` on the device unless an earlier operation failed, and keeps its failure.
    fn run<R>(&mut self, op: impl FnOnce(&mut Device) -> Result<R, KernelError>) -> Option<R> {
        if self.error.is_some() {
            return None;
        }
        op(&mut self.device)
            .map_err(|error| self.error = Some(error))
            .ok()
    }

    /// [`run`](Self::run) at build, where a failure ends the build.
    fn build<R>(
        &mut self,
        op: impl FnOnce(&mut Device) -> Result<R, KernelError>,
    ) -> Result<R, FmmError> {
        self.run(op).ok_or_else(|| {
            FmmError::Device(
                self.error
                    .take()
                    .map_or_else(String::new, |error| error.to_string()),
            )
        })
    }
}

/// The value range of `leaves` in a store of `point_offsets` and `point_size`.
fn values_of(point_offsets: &[usize], point_size: usize, leaves: Range<usize>) -> Range<usize> {
    point_size * point_offsets[leaves.start]..point_size * point_offsets[leaves.end]
}

/// A CSR's row offsets and entries, as the device uploads them.
type CsrArrays = (Vec<u32>, Vec<u32>);

/// The arrays of `csr`.
fn csr_arrays(csr: &Csr) -> CsrArrays {
    (csr.row_offsets().to_vec(), csr.entries().to_vec())
}

/// The rows `window` of `csr`, re-based so that row r is row `window.start + r`; every other
/// row is empty (the X lists outside the local window, `Plan::local_window`).
fn window_rows(csr: &Csr, window: &Range<usize>) -> CsrArrays {
    let offsets = csr.row_offsets();
    let (first, last) = (offsets[window.start], offsets[window.end]);
    assert!(
        first == 0 && last as usize == csr.len(),
        "the X lists outside the level's local window are empty"
    );
    (
        offsets[window.start..=window.end].to_vec(),
        csr.entries().to_vec(),
    )
}

/// A grouped view's arrays (`tetraleaf_plan::lists::GroupedCsr`: the children of an upward
/// pass, the parents of L2L, the V lists), as the device uploads them (Helmholtz CH7.1b).
pub(crate) struct GroupedHost {
    row_offsets: Vec<u32>,
    sources: Vec<u32>,
    groups: Vec<u32>,
    batch_offsets: Vec<u32>,
    batch_targets: Vec<u32>,
    batch_sources: Vec<u32>,
}

impl GroupedHost {
    /// The arrays of `csr`, its groups widened.
    fn of<G: Copy + Into<usize>>(csr: &GroupedCsr<G>) -> Self {
        let widen = |g: &G| u32::try_from((*g).into()).expect("a group fits in u32");
        Self {
            row_offsets: csr.row_offsets().to_vec(),
            sources: csr.sources().to_vec(),
            groups: csr.groups().iter().map(widen).collect(),
            batch_offsets: csr.batch_offsets().to_vec(),
            batch_targets: csr.batch_targets().to_vec(),
            batch_sources: csr.batch_sources().to_vec(),
        }
    }

    /// The rows `window` of `csr`, re-based so that row r is row `window.start + r` (the boxes of
    /// the level's local window, L2L's and M2L's outputs); every other row is empty
    /// (`Plan::local_window`: no ghost holds a local).
    fn window<G: Copy + Into<usize>>(csr: &GroupedCsr<G>, window: &Range<usize>) -> Self {
        let mut arrays = Self::of(csr);
        let offsets = &arrays.row_offsets;
        assert!(
            offsets[window.start] == 0 && offsets[window.end] as usize == csr.len(),
            "the rows outside the level's local window are empty"
        );
        arrays.row_offsets = offsets[window.start..=window.end].to_vec();
        let start = u32::try_from(window.start).expect("a box index fits in u32");
        for t in &mut arrays.batch_targets {
            *t -= start;
        }
        arrays
    }

    fn arrays(&self) -> GroupedArrays<'_, u32> {
        GroupedArrays {
            row_offsets: &self.row_offsets,
            sources: &self.sources,
            groups: &self.groups,
            batch_offsets: &self.batch_offsets,
            batch_targets: &self.batch_targets,
            batch_sources: &self.batch_sources,
        }
    }

    fn is_empty(&self) -> bool {
        self.sources.is_empty()
    }

    /// The view's entries whose group `keep` names (Helmholtz CH7.4b: a diagonal level's RCR
    /// pairs), each row's in its order, each kept group's batch whole and every other batch empty.
    fn keep_groups(&self, keep: impl Fn(usize) -> bool) -> Self {
        let mut row_offsets = Vec::with_capacity(self.row_offsets.len());
        let (mut sources, mut groups) = (Vec::new(), Vec::new());
        row_offsets.push(0);
        for row in self.row_offsets.windows(2) {
            for e in row[0] as usize..row[1] as usize {
                if keep(self.groups[e] as usize) {
                    sources.push(self.sources[e]);
                    groups.push(self.groups[e]);
                }
            }
            row_offsets.push(u32::try_from(sources.len()).expect("the entries fit in u32"));
        }
        let mut batch_offsets = Vec::with_capacity(self.batch_offsets.len());
        let (mut batch_targets, mut batch_sources) = (Vec::new(), Vec::new());
        batch_offsets.push(0);
        for (g, batch) in self.batch_offsets.windows(2).enumerate() {
            if keep(g) {
                let batch = batch[0] as usize..batch[1] as usize;
                batch_targets.extend_from_slice(&self.batch_targets[batch.clone()]);
                batch_sources.extend_from_slice(&self.batch_sources[batch]);
            }
            batch_offsets.push(u32::try_from(batch_targets.len()).expect("the entries fit in u32"));
        }
        Self {
            row_offsets,
            sources,
            groups,
            batch_offsets,
            batch_targets,
            batch_sources,
        }
    }
}

/// A translation of the RCR tables (Helmholtz CH7.1b).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Translation {
    /// M2M into the level from its children.
    M2m,
    /// L2L into the level from its parents.
    L2l,
    /// M2L on the level.
    M2l,
}

/// The device kernel's arrays of `translation` into (or on) `level` of `tables`
/// (`tetraleaf_tables::helmholtz::device`): its coaxial steps, its block sets (the M2L's formed
/// by `y_blocks` where the level holds none, as the application forms them) and a selector per
/// group (octant or offset index).
struct RcrHostArrays {
    p_in: usize,
    p_out: usize,
    re: Vec<f64>,
    im: Vec<f64>,
    blocks: Vec<f64>,
    block_len: usize,
    selectors: Vec<RcrSelector<f64>>,
}

impl RcrHostArrays {
    fn of(tables: &HelmholtzTables<f64>, translation: Translation, level: usize) -> Self {
        let (geometry, steps, sets): (Vec<ShiftGeometry<f64>>, Vec<RcrStep>, Vec<Vec<f64>>) =
            match translation {
                Translation::M2m => (
                    (0..OCTANT_COUNT)
                        .map(|o| tables.octant_geometry(o, false))
                        .collect(),
                    vec![RcrStep::M2m(level)],
                    (0..2)
                        .map(|key| tables.pair_blocks(level, key).to_vec())
                        .collect(),
                ),
                Translation::L2l => (
                    (0..OCTANT_COUNT)
                        .map(|o| tables.octant_geometry(o, true))
                        .collect(),
                    vec![RcrStep::L2l(level)],
                    (0..2)
                        .map(|key| tables.pair_blocks(level - 1, key).to_vec())
                        .collect(),
                ),
                Translation::M2l => {
                    let q = tables.m2l_degree(level);
                    let mut scratch = BlockScratch::new(q);
                    let sets = (0..tables.m2l_polar_angles())
                        .map(|angle| match tables.m2l_blocks(level, angle) {
                            Some(blocks) => blocks.to_vec(),
                            None => {
                                let (c, s) = tables.m2l_angle(angle);
                                let mut out = vec![0.0; compact_blocks_len(q)];
                                y_blocks(q, c, s, &mut out, &mut scratch);
                                out
                            }
                        })
                        .collect();
                    (
                        (0..M2L_OFFSET_COUNT)
                            .map(|d| tables.m2l_geometry(d))
                            .collect(),
                        (0..tables.m2l_distances())
                            .map(|distance| RcrStep::M2l(level, distance))
                            .collect(),
                        sets,
                    )
                }
            };
        let (mut re, mut im) = (Vec::new(), Vec::new());
        let (mut p_in, mut p_out) = (0, 0);
        for step in steps {
            let arrays = tables.coaxial(step);
            (p_in, p_out) = (arrays.p_in, arrays.p_out);
            re.extend_from_slice(arrays.re);
            im.extend_from_slice(arrays.im);
        }
        let block_len = sets.iter().map(Vec::len).max().unwrap_or(0);
        // The octant sets of a level pair share their degree; the M2L's are all at q_l.
        assert!(
            sets.iter().all(|set| set.len() == block_len),
            "the block sets of one level call share their length"
        );
        let selectors = geometry
            .iter()
            .map(|g| RcrSelector {
                step: g.step as u32,
                blocks: g.blocks as u32,
                cos_phi: g.cos_phi,
                sin_phi: g.sin_phi,
            })
            .collect();
        Self {
            p_in,
            p_out,
            re,
            im,
            blocks: sets.concat(),
            block_len,
            selectors,
        }
    }

    fn arrays(&self) -> HelmholtzRcrArrays<'_, f64> {
        HelmholtzRcrArrays {
            p_in: self.p_in,
            p_out: self.p_out,
            coaxial_re: &self.re,
            coaxial_im: &self.im,
            blocks: &self.blocks,
            block_len: self.block_len,
            selectors: &self.selectors,
        }
    }

    /// The kernel's path for `planes` input planes: real for real steps (real k's M2M and L2L,
    /// every step of Yukawa), complex else.
    fn kind(&self, planes: usize) -> HelmholtzRcrKind {
        if self.im.is_empty() {
            HelmholtzRcrKind::Real { planes }
        } else {
            HelmholtzRcrKind::Complex { in_planes: planes }
        }
    }
}

/// Whether the device's RCR kernels take a call of degree `p` on the path `kind` (module
/// documentation, "The translations on the device"): the working vectors in the device's shared
/// memory (`rcr_max_degree`); a level above runs the host operator.
fn within_rcr_degrees(
    info: &tetraleaf_kernels::DeviceInfo,
    p: usize,
    kind: HelmholtzRcrKind,
) -> bool {
    rcr_max_degree(info, kind).is_some_and(|max| p <= max)
}

/// The plan's views as the device takes them (Helmholtz CH7.2c, CH7.3d), copied out of the plan
/// before the build borrows the evaluator's operator.
pub(crate) struct PlanArrays {
    /// Per level the near view (P2P).
    near: Vec<CsrArrays>,
    /// Per level every box's local leaf (P2M), rows every box of the level.
    p2m: Vec<CsrArrays>,
    /// Per level the X lists of the boxes of the local window (P2L), row r box
    /// `windows[level].start + r`.
    x: Vec<CsrArrays>,
    /// Per level the W lists of the local leaves (M2P), as boxes of the next finer level.
    w: Vec<CsrArrays>,
    /// Per level the box of each local leaf (L2P).
    l2p: Vec<CsrArrays>,
    /// Every leaf of the numbering: its level and index on the level.
    leaves: Vec<(u32, [u32; 3])>,
    /// Every box of every level: its index on the level.
    boxes: Vec<Vec<[u32; 3]>>,
    /// Per level the local window (`Plan::local_window`), the boxes whose locals the
    /// evaluator holds.
    windows: Vec<Range<usize>>,
    /// Per level the children of the two upward passes (M2M into the level: local, then
    /// global), rows every box of the level (Helmholtz CH7.1b).
    m2m: Vec<[GroupedHost; 2]>,
    /// Per level the parents (L2L into the level), rows the boxes of its local window.
    l2l: Vec<GroupedHost>,
    /// Per level the V lists (M2L), rows the boxes of its local window.
    v: Vec<GroupedHost>,
}

impl PlanArrays {
    /// The arrays of `plan`.
    pub(crate) fn of(plan: &Plan) -> Self {
        let index = plan.index();
        let levels = plan.levels();
        let windows: Vec<Range<usize>> = (0..levels.len()).map(|l| plan.local_window(l)).collect();
        let decode = |key| {
            let (level, index) = morton::decode(key);
            (level as u32, index.map(|c| c as u32))
        };
        Self {
            near: levels
                .iter()
                .map(|lists| csr_arrays(lists.near()))
                .collect(),
            p2m: levels.iter().map(|lists| csr_arrays(lists.p2m())).collect(),
            x: levels
                .iter()
                .zip(&windows)
                .map(|(lists, window)| window_rows(lists.x(), window))
                .collect(),
            w: levels.iter().map(|lists| csr_arrays(lists.w())).collect(),
            l2p: levels.iter().map(|lists| csr_arrays(lists.l2p())).collect(),
            leaves: index
                .leaves()
                .keys()
                .iter()
                .map(|&key| decode(key))
                .collect(),
            boxes: (0..levels.len())
                .map(|l| index.keys(l).iter().map(|&key| decode(key).1).collect())
                .collect(),
            m2m: levels
                .iter()
                .map(|lists| {
                    [
                        GroupedHost::of(lists.m2m_local()),
                        GroupedHost::of(lists.m2m_global()),
                    ]
                })
                .collect(),
            l2l: levels
                .iter()
                .zip(&windows)
                .map(|(lists, window)| GroupedHost::window(lists.l2l(), window))
                .collect(),
            v: levels
                .iter()
                .zip(&windows)
                .map(|(lists, window)| GroupedHost::window(lists.v(), window))
                .collect(),
            windows,
        }
    }
}

/// CSR point offsets of `counts`, as `u32` (Laplace's `device::point_offsets`).
fn point_offsets(counts: &[usize]) -> Result<Vec<u32>, KernelError> {
    let mut offsets = Vec::with_capacity(counts.len() + 1);
    let mut total = 0usize;
    offsets.push(0);
    for &n in counts {
        total += n;
        offsets.push(u32::try_from(total).map_err(|_| KernelError::TooLarge {
            what: "leaf store",
            len: total,
        })?);
    }
    Ok(offsets)
}

/// The strengths of the device's source store for the densities' source type.
fn source_kind(sources: SourceType) -> SourceKind {
    match sources {
        SourceType::Charges => SourceKind::Charges,
        SourceType::Dipoles => SourceKind::Dipoles,
        SourceType::ChargesAndDipoles => SourceKind::ChargesAndDipoles,
    }
}

/// The P2P layout on `device` (module documentation, "P2P on the device"): a cube of one unit
/// on the CPU runtime, the default of `tetraleaf-kernels` elsewhere.
fn p2p_layout(device: &Device) -> P2pLayout {
    match device.info().backend {
        BackendKind::Cpu => P2pLayout::Cube { units: 1 },
        _ => P2pLayout::default_for(device.info()),
    }
}

/// The plan's views on the device (Helmholtz CH7.2c, CH7.3d).
struct Views {
    /// Per level the near view.
    near: Vec<IndexView>,
    /// Per level the P2M view, a row per box of the level.
    p2m: Vec<IndexView>,
    /// Per level the P2L view, a row per box of the local window.
    x: Vec<IndexView>,
    /// Per level the M2P view, a row per local leaf.
    w: Vec<IndexView>,
    /// Per level the L2P view, a row per local leaf.
    l2p: Vec<IndexView>,
    /// Every leaf of the numbering.
    leaves: LeafCoordinates,
    /// Every box of every level (the frames of P2L and M2P).
    boxes: BoxCoordinates,
    /// Per level the first box of the local window, row 0 of the P2L view.
    window_starts: Vec<usize>,
    /// The source store's point offsets, every leaf of the numbering.
    source_offsets: PointOffsets,
    /// The target stores' point offsets, the local leaves.
    target_offsets: PointOffsets,
    /// Per level k̂ = (Re, Im) in f64, the launches' scalars.
    k_hat: Vec<[f64; 2]>,
}

/// A grouped view on the device and its schedule (Helmholtz CH7.1b).
struct RcrView {
    view: GroupedView,
    plan: HelmholtzRcrPlan,
}

/// One level's translation on the device (Helmholtz CH7.1b): its tables, path, columns and
/// stride degrees, and its views (M2M's two passes; one for L2L and M2L).
struct RcrCall {
    tables: HelmholtzRcrTables<f64>,
    kind: HelmholtzRcrKind,
    vectors: usize,
    /// The stride degrees of the input and the output expansions.
    degrees: (usize, usize),
    /// The box of the input region's first box: 0 for the multipoles, the parent window's start
    /// for L2L.
    first_input: usize,
    layout: RcrLayout,
    views: Vec<RcrView>,
}

/// The translations on the device, per level (Helmholtz CH7.1b): `None` where the kind is on
/// the host, the level has no work, its degree is above the kernels' or (M2L) its M2L is not
/// Rotation's.
struct Translations {
    m2m: Vec<Option<RcrCall>>,
    l2l: Vec<Option<RcrCall>>,
    m2l: Vec<Option<RcrCall>>,
    /// The M2L of the diagonal levels (Helmholtz CH7.4b): `None` where M2L is on the host, the
    /// level's M2L is not the diagonal form's or it has no V pair.
    diagonal: Vec<Option<DiagonalCall>>,
    /// The M2L of the matrix levels (Helmholtz CH7.1c): `None` where M2L is on the host, the
    /// level's M2L is not Batched's or Dense's, its order is above the GEMM's or it has no V pair.
    matrix: Vec<Option<MatrixCall>>,
    /// The grouped GEMM's chunk scratch, shared by the matrix levels (the largest plan's).
    matrix_scratch: Option<TranslationScratch<f64>>,
    /// The M2L of the levels with waves (Helmholtz CH7.5d2): `None` where M2L is on the host, the
    /// level has no waves or no V pair, or its degree is above the kernels'.
    plane_wave: Vec<Option<PlaneWaveCall>>,
}

/// One level's exponential M2L on the device (Helmholtz CH7.5d2; module documentation, "The
/// exponential M2L on the device"): the level's tables, a plan per chunk of whole parents, the
/// working buffers of the widest chunk.
struct PlaneWaveCall {
    tables: HelmholtzPlaneWaveTables<f64>,
    plans: Vec<HelmholtzPlaneWavePlan>,
    scratch: HelmholtzPlaneWaveScratch<f64>,
    layout: HelmholtzPlaneWaveLayout,
}

/// One matrix level's M2L on the device (Helmholtz CH7.1c; module documentation, "The matrix
/// levels on the device"): Laplace's grouped GEMM over the level's planes as columns of n values.
struct MatrixCall {
    tables: Tables<f64>,
    view: GroupedView,
    plan: GroupedPlan,
    /// The order n = (p + 1)² of the tables and the planes' columns.
    n: usize,
}

/// The bytes of each of a diagonal level's working buffers on the device (Helmholtz CH7.4b): the
/// scratch of a batch of S → F or F → R columns, and the accumulators of a chunk of targets. A
/// batch or chunk holds at least one box's vectors.
const DIAGONAL_DEVICE_BUDGET: usize = 256 << 20;

/// One diagonal level's M2L on the device (Helmholtz CH7.4b; module documentation, "The diagonal
/// form on the device").
struct DiagonalCall {
    conversions: DiagonalConversions<f64>,
    transfers: DiagonalTransfers<f64>,
    /// The slots: the level's sources with a diagonal pair, ascending box index.
    slots: IndexBuffer,
    nslots: usize,
    /// The targets with a diagonal pair, as box indices of the level, ascending.
    targets: IndexBuffer,
    ntargets: usize,
    /// Per target with a diagonal pair its diagonal entries (slot, offset) in row order.
    pairs: DiagonalPairs,
    /// The level's other pairs on `helmholtz_rcr`, where its degree is within the kernels'.
    rcr: Option<RcrCall>,
    /// The level's other pairs on the host after the download, per window row (source, offset)
    /// in row order, where `rcr` is `None` and there are some.
    host_rcr: Option<GroupedHost>,
    /// The host's RCR scratch for `host_rcr`.
    host_scratch: Option<HelmholtzScratch<f64>>,
    /// Every slot's signatures, slot · m + v at a stride of the level's samples.
    signatures: DeviceBuffer<f64>,
    /// The accumulators of a chunk of targets.
    accumulators: DeviceBuffer<f64>,
    scratch: DiagonalScratch<f64>,
    layout: DiagonalLayout,
    /// The slots per S → F batch and the targets per chunk.
    batch: usize,
    chunk: usize,
    planes: usize,
    vectors: usize,
    p: usize,
    samples: usize,
    /// The first box of the level's local window (the locals' region).
    window_start: usize,
}

/// The device's stores and the host mirror of the target output, allocated by
/// [`HelmholtzDriver::attach`].
struct Stores {
    /// The source store, every leaf of the numbering.
    sources: DeviceBuffer<f64>,
    source_offsets: Vec<usize>,
    /// The local leaves of the source store (the ghost tail after them).
    local_sources: usize,
    /// The target input, which the device P2P reads.
    target_input: DeviceBuffer<f64>,
    target_output: DeviceBuffer<f64>,
    /// The host mirror of the target output: the host-fallback calls' and the output pass's.
    mirror: LeafStore<f64>,
    /// The region of the host stores' expansions a leaf call on the device reads or adds into
    /// (Helmholtz CH7.3d), or a translation adds into (CH7.1b): the largest of a level's
    /// multipoles and a local window's locals.
    expansions: DeviceBuffer<f64>,
    /// The region a translation reads (Helmholtz CH7.1b), of `expansions`' length.
    inputs: DeviceBuffer<f64>,
    views: Views,
    translations: Translations,
}

/// The Helmholtz device operator in f64 ([module documentation](self)).
struct HelmholtzDevice {
    host: HelmholtzOperator<f64>,
    link: Link,
    placement: [Placement; OperatorKind::ALL.len()],
    /// The layout of the device P2P.
    layout: P2pLayout,
    /// `None` until [`HelmholtzDriver::attach`].
    stores: Option<Stores>,
    /// The counters when the device was opened.
    opened: Counters,
    build: Counters,
    /// The counters at the evaluation's start.
    start: Counters,
    evaluation: Counters,
    /// The launches of the diagonal level calls since the evaluation's start (Helmholtz CH7.4b).
    diagonal_launches: u64,
    /// The other pairs of the diagonal level calls run on the host since the evaluation's start.
    diagonal_host_pairs: u64,
    /// The launches of the matrix level calls since the evaluation's start (Helmholtz CH7.1c).
    matrix_launches: u64,
    /// The launches of the exponential M2L's level calls since the evaluation's start (Helmholtz
    /// CH7.5d2).
    plane_wave_launches: u64,
    /// A diagonal level's other pairs on the host at every degree (the builder's test aid).
    diagonal_rcr_on_host: bool,
    inject: bool,
}

impl HelmholtzDevice {
    /// The device operator of `host` on `device`, P2P, P2M, L2P, M2P and P2L on the device
    /// unless `host_fallback` names them, its stores not yet allocated.
    fn new(
        host: HelmholtzOperator<f64>,
        device: Device,
        host_fallback: &[OperatorKind],
        diagonal_rcr_on_host: bool,
    ) -> Self {
        let mut placement = [Placement::Host; OperatorKind::ALL.len()];
        for kind in ON_DEVICE {
            if !host_fallback.contains(&kind) {
                placement[kind as usize] = Placement::Device;
            }
        }
        Self {
            host,
            opened: device.counters(),
            layout: p2p_layout(&device),
            link: Link {
                device,
                error: None,
            },
            placement,
            stores: None,
            build: Counters::default(),
            start: Counters::default(),
            evaluation: Counters::default(),
            diagonal_launches: 0,
            diagonal_host_pairs: 0,
            matrix_launches: 0,
            plane_wave_launches: 0,
            diagonal_rcr_on_host,
            inject: false,
        }
    }

    /// Runs a host-fallback call of a leaf-output kind on `leaves`: the region of the device
    /// target output into the mirror, `call` on the mirror's region, the region back.
    fn on_output(
        &mut self,
        leaves: Range<usize>,
        call: impl FnOnce(&mut HelmholtzOperator<f64>, &mut LeafStore<f64>),
    ) {
        let stores = self.stores.as_mut().expect(ATTACHED);
        let size = stores.mirror.point_size();
        let values = values_of(stores.mirror.point_offsets(), size, leaves.clone());
        if !values.is_empty() {
            let mut region = stores.mirror.range_mut(leaves.clone());
            let output = stores.target_output.slice(values.clone());
            self.link.run(|d| d.download(output, region.as_mut_slice()));
        }
        call(&mut self.host, &mut stores.mirror);
        if !values.is_empty() {
            let region = stores.mirror.range(leaves);
            let output = stores.target_output.slice_mut(values);
            self.link.run(|d| d.write(output, region.as_slice()));
        }
    }

    /// The device P2P of `level` on `leaves` (module documentation, "P2P on the device"): one
    /// launch, none where the level's near view has no entry or the leaves hold no target.
    fn p2p_on_device(&mut self, level: usize, leaves: Range<usize>) {
        let stores = self.stores.as_mut().expect(ATTACHED);
        let size = stores.mirror.point_size();
        let values = values_of(stores.mirror.point_offsets(), size, leaves.clone());
        let near = &stores.views.near[level];
        if values.is_empty() || near.is_empty() {
            return;
        }
        assert_eq!(
            near.nrows(),
            leaves.len(),
            "the level's near view, a row per leaf"
        );
        let densities = self.host.densities();
        let [re, im] = stores.views.k_hat[level];
        let kind = if self.host.wavenumber().kind() == WavenumberKind::Yukawa {
            HelmholtzP2pKind::Yukawa {
                kappa: im,
                columns: densities.columns(),
            }
        } else {
            HelmholtzP2pKind::Complex {
                k: [re, im],
                charges: densities.columns() / densities.vectors(),
                vectors: densities.vectors(),
            }
        };
        let inputs = HelmholtzP2pInputs {
            near,
            first_leaf: leaves.start,
            leaves: &stores.views.leaves,
            source_offsets: &stores.views.source_offsets,
            sources: stores.sources.as_slice(),
            target_offsets: &stores.views.target_offsets,
            target_input: stores.target_input.as_slice(),
            kind,
            source_kind: source_kind(densities.sources()),
        };
        let (layout, gradients) = (self.layout, self.host.gradients());
        let output = stores.target_output.as_slice_mut();
        self.link
            .run(|d| helmholtz_p2p(d, layout, gradients, &inputs, output));
    }
}

impl HelmholtzDevice {
    /// Whether a call of `kind` at leaf degree `p` runs on the device: placed there, and p within
    /// the kernels' degrees (module documentation, "The leaf operators on the device").
    fn leaf_on_device(&self, kind: OperatorKind, p: usize) -> bool {
        self.placement(kind) == Placement::Device && within_leaf_degrees(p)
    }

    /// The path of a leaf call at k̂ = `k` (the densities' columns and planes; on Yukawa the real
    /// path at κ̂ = Im k̂).
    fn leaf_kind(&self, k: Complex<f64>) -> HelmholtzLeafKind {
        let densities = self.host.densities();
        if self.host.wavenumber().kind() == WavenumberKind::Yukawa {
            HelmholtzLeafKind::Yukawa {
                kappa: k.im,
                columns: densities.columns(),
            }
        } else {
            HelmholtzLeafKind::Complex {
                k: [k.re, k.im],
                charges: densities.columns() / densities.vectors(),
                vectors: densities.vectors(),
                multipole_planes: densities.multipole_planes(),
            }
        }
    }

    /// k̂ = k r_l of `level`'s boxes, P2M's and L2P's (`Densities::leaf_level`'s product).
    fn box_k(&self, level: usize) -> Complex<f64> {
        let (k, r) = (self.host.wavenumber(), self.host.radius(level));
        Complex::new(k.re() * r, k.im() * r)
    }

    /// The layout of a leaf call at degree p: `default_layout_for` of the densities' sources.
    fn leaf_layout(&self, p: usize) -> LeafLayout {
        let sources = source_kind(self.host.densities().sources());
        default_layout_for(self.link.device.info(), p, sources)
    }

    /// The device P2M of `level` into `multipoles`, the level's host store (module documentation,
    /// "The leaf operators on the device"): the level's multipoles up, one launch, the level's
    /// multipoles down. False, and nothing done, where the degree asks for the host operator.
    fn p2m_on_device(&mut self, level: usize, multipoles: &mut [f64]) -> bool {
        let p = self.host.leaf_degree(level);
        if !self.leaf_on_device(OperatorKind::P2m, p) {
            return false;
        }
        let stores = self.stores.as_ref().expect(ATTACHED);
        if self.host.skips(OperatorKind::P2m, level, false) || stores.views.p2m[level].is_empty() {
            return true;
        }
        let k = self.box_k(level);
        let (kind, layout) = (self.leaf_kind(k), self.leaf_layout(p));
        let sources = source_kind(self.host.densities().sources());
        let q = self.host.degree(level);
        let Stores {
            sources: store,
            expansions,
            views,
            ..
        } = self.stores.as_mut().expect(ATTACHED);
        let n = multipoles.len();
        let inputs = HelmholtzP2mInputs {
            view: &views.p2m[level],
            source_offsets: &views.source_offsets,
            sources: store.as_slice(),
            source_kind: sources,
            kind,
            level: leaf_level(k, 1.0),
            degree: p,
            stride_degree: q,
        };
        self.link
            .run(|d| d.write(expansions.slice_mut(..n), multipoles));
        self.link
            .run(|d| helmholtz_p2m(d, layout, &inputs, expansions.slice_mut(..n)));
        self.link
            .run(|d| d.download(expansions.slice(..n), multipoles));
        true
    }

    /// The device P2L of `level` into `locals`, the level's local window from box `first_box`
    /// (module documentation, "The leaf operators on the device"): the window's locals up, one
    /// launch, the window's locals down. False, and nothing done, where the degree asks for the
    /// host operator.
    fn p2l_on_device(&mut self, level: usize, first_box: usize, locals: &mut [f64]) -> bool {
        let p = self.host.leaf_degree(level);
        if !self.leaf_on_device(OperatorKind::P2l, p) {
            return false;
        }
        let stores = self.stores.as_ref().expect(ATTACHED);
        let view = &stores.views.x[level];
        if self.host.skips(OperatorKind::P2l, level, false) || view.is_empty() {
            return true;
        }
        assert_eq!(
            locals.len(),
            view.nrows() * self.host.local_size(level),
            "the P2L view, a row per box of the local window"
        );
        // The X leaves lie one level up: k̂ of their level, their units (r̂(t|s) = 1/2).
        let k = self.host.tables().k_hat(level - 1);
        let (kind, layout) = (self.leaf_kind(k), self.leaf_layout(p));
        let sources = source_kind(self.host.densities().sources());
        let q = self.host.degree(level);
        let Stores {
            sources: store,
            expansions,
            views,
            ..
        } = self.stores.as_mut().expect(ATTACHED);
        let n = locals.len();
        let inputs = HelmholtzP2lInputs {
            view: &views.x[level],
            box_level: level,
            first_box,
            boxes: &views.boxes,
            leaves: &views.leaves,
            source_offsets: &views.source_offsets,
            sources: store.as_slice(),
            source_kind: sources,
            kind,
            level: leaf_level(k, 0.5),
            degree: p,
            stride_degree: q,
        };
        self.link
            .run(|d| d.write(expansions.slice_mut(..n), locals));
        self.link
            .run(|d| helmholtz_p2l(d, layout, &inputs, expansions.slice_mut(..n)));
        self.link.run(|d| d.download(expansions.slice(..n), locals));
        true
    }

    /// The device L2P of `level` on `leaves` from `locals`, the level's local window from box
    /// `first_box` (module documentation, "The leaf operators on the device"): the window's
    /// locals up, one launch into the device target output. False, and nothing done, where the
    /// degree asks for the host operator.
    fn l2p_on_device(
        &mut self,
        level: usize,
        leaves: Range<usize>,
        first_box: usize,
        locals: &[f64],
    ) -> bool {
        let p = self.host.leaf_degree(level);
        if !self.leaf_on_device(OperatorKind::L2p, p) {
            return false;
        }
        let stores = self.stores.as_ref().expect(ATTACHED);
        let size = stores.mirror.point_size();
        let values = values_of(stores.mirror.point_offsets(), size, leaves.clone());
        let view = &stores.views.l2p[level];
        if self.host.skips(OperatorKind::L2p, level, false) || values.is_empty() || view.is_empty()
        {
            return true;
        }
        assert_eq!(view.nrows(), leaves.len(), "the L2P view, a row per leaf");
        let k = self.box_k(level);
        let (kind, layout) = (self.leaf_kind(k), self.leaf_layout(p));
        let (q, gradients) = (self.host.degree(level), self.host.gradients());
        let Stores {
            target_input,
            target_output,
            expansions,
            views,
            ..
        } = self.stores.as_mut().expect(ATTACHED);
        let n = locals.len();
        let inputs = HelmholtzL2pInputs {
            view: &views.l2p[level],
            first_leaf: leaves.start,
            first_box,
            target_offsets: &views.target_offsets,
            target_input: target_input.as_slice(),
            kind,
            level: leaf_level(k, 1.0),
            degree: p,
            stride_degree: q,
        };
        self.link
            .run(|d| d.write(expansions.slice_mut(..n), locals));
        let output = target_output.as_slice_mut();
        self.link
            .run(|d| helmholtz_l2p(d, layout, gradients, &inputs, expansions.slice(..n), output));
        true
    }

    /// The device M2P of `level` on `leaves` from `multipoles`, level + 1's host store (module
    /// documentation, "The leaf operators on the device"): those multipoles up, one launch into
    /// the device target output. False, and nothing done, where the degree asks for the host
    /// operator.
    fn m2p_on_device(&mut self, level: usize, leaves: Range<usize>, multipoles: &[f64]) -> bool {
        if self.placement(OperatorKind::M2p) == Placement::Host {
            return false;
        }
        let stores = self.stores.as_ref().expect(ATTACHED);
        let size = stores.mirror.point_size();
        let values = values_of(stores.mirror.point_offsets(), size, leaves.clone());
        let view = &stores.views.w[level];
        if self.host.skips(OperatorKind::M2p, level, false) || values.is_empty() || view.is_empty()
        {
            return true;
        }
        // A non-empty W list names boxes of level + 1, which then exists.
        let p = self.host.leaf_degree(level + 1);
        if !within_leaf_degrees(p) {
            return false;
        }
        assert_eq!(view.nrows(), leaves.len(), "the M2P view, a row per leaf");
        // The target leaves' k̂ and units (r̂(s|t) = 1/2); the degree the W boxes' level's.
        let k = self.host.tables().k_hat(level);
        let (kind, layout) = (self.leaf_kind(k), self.leaf_layout(p));
        let (q, gradients) = (self.host.degree(level + 1), self.host.gradients());
        let Stores {
            target_input,
            target_output,
            expansions,
            views,
            ..
        } = self.stores.as_mut().expect(ATTACHED);
        let n = multipoles.len();
        let inputs = HelmholtzM2pInputs {
            view: &views.w[level],
            box_level: level + 1,
            first_leaf: leaves.start,
            boxes: &views.boxes,
            leaves: &views.leaves,
            target_offsets: &views.target_offsets,
            target_input: target_input.as_slice(),
            kind,
            level: leaf_level(k, 0.5),
            degree: p,
            stride_degree: q,
        };
        self.link
            .run(|d| d.write(expansions.slice_mut(..n), multipoles));
        let output = target_output.as_slice_mut();
        self.link
            .run(|d| helmholtz_m2p(d, layout, gradients, &inputs, expansions.slice(..n), output));
        true
    }
}

/// The counters between two readings.
fn counters_between(before: Counters, after: Counters) -> Counters {
    Counters {
        upload_bytes: after.upload_bytes - before.upload_bytes,
        uploads: after.uploads - before.uploads,
        download_bytes: after.download_bytes - before.download_bytes,
        downloads: after.downloads - before.downloads,
        launches: after.launches - before.launches,
        syncs: after.syncs - before.syncs,
        windows: after.windows - before.windows,
    }
}

impl FmmSizes for HelmholtzDevice {
    type Value = f64;

    fn multipole_size(&self, level: usize) -> usize {
        self.host.multipole_size(level)
    }

    fn local_size(&self, level: usize) -> usize {
        self.host.local_size(level)
    }

    fn source_point_size(&self) -> usize {
        self.host.source_point_size()
    }

    fn target_input_point_size(&self) -> usize {
        self.host.target_input_point_size()
    }

    fn target_output_point_size(&self) -> usize {
        self.host.target_output_point_size()
    }
}

impl FmmOperator for HelmholtzDevice {
    // The kinds that write the multipoles or locals: on the device, the host stores' region
    // through the device (P2M, P2L), else the host operator on the batch as given (the
    // expansions live in the evaluator's host stores; module documentation).
    fn p2m(&mut self, mut batch: P2m<'_, f64>) {
        debug_assert_eq!(batch.multipoles.first(), 0, "P2M's multipoles from box 0");
        if !self.p2m_on_device(batch.level, batch.multipoles.as_mut_slice()) {
            self.host.p2m(batch);
        }
    }

    fn m2m(&mut self, mut batch: M2m<'_, f64>) {
        debug_assert!(
            batch.multipoles.first() == 0 && batch.child_multipoles.first() == 0,
            "M2M's multipoles from box 0"
        );
        let pass = match batch.pass {
            UpwardPass::Local => 0,
            UpwardPass::Global => 1,
        };
        let child = batch.child_multipoles.as_slice();
        if !self.translate_on_device(
            Translation::M2m,
            batch.level,
            pass,
            child,
            batch.multipoles.as_mut_slice(),
        ) {
            self.host.m2m(batch);
        }
    }

    fn m2l(&mut self, mut batch: M2l<'_, f64>) {
        debug_assert_eq!(batch.multipoles.first(), 0, "M2L's multipoles from box 0");
        let multipoles = batch.multipoles.as_slice();
        // A level the device does not take reaches the host operator (with a device backend the
        // diagonal form's source signatures are per rank: no collective there, Helmholtz CH7.4b).
        if !self.translate_on_device(
            Translation::M2l,
            batch.level,
            0,
            multipoles,
            batch.locals.as_mut_slice(),
        ) && !self.diagonal_on_device(batch.level, multipoles, batch.locals.as_mut_slice())
            && !self.matrix_on_device(batch.level, multipoles, batch.locals.as_mut_slice())
            && !self.plane_wave_on_device(batch.level, multipoles, batch.locals.as_mut_slice())
        {
            self.host.m2l(batch);
        }
    }

    fn p2l(&mut self, mut batch: P2l<'_, f64>) {
        let first_box = batch.locals.first();
        debug_assert_eq!(
            first_box,
            self.stores.as_ref().expect(ATTACHED).views.window_starts[batch.level],
            "the P2L view re-based to the local window"
        );
        if !self.p2l_on_device(batch.level, first_box, batch.locals.as_mut_slice()) {
            self.host.p2l(batch);
        }
    }

    fn l2l(&mut self, mut batch: L2l<'_, f64>) {
        let parents = batch.parent_locals.as_slice();
        if !self.translate_on_device(
            Translation::L2l,
            batch.level,
            0,
            parents,
            batch.locals.as_mut_slice(),
        ) {
            self.host.l2l(batch);
        }
    }

    // The kinds that add into the target output, which lives on the device.
    fn l2p(&mut self, batch: L2p<'_, f64>) {
        let leaves = batch.leaves.clone();
        let (level, first_box) = (batch.level, batch.locals.first());
        if self.l2p_on_device(level, leaves.clone(), first_box, batch.locals.as_slice()) {
            return;
        }
        self.on_output(leaves.clone(), |host, mirror| {
            host.l2p(L2p {
                target_output: mirror.range_mut(leaves),
                ..batch
            });
        });
    }

    fn m2p(&mut self, batch: M2p<'_, f64>) {
        let leaves = batch.leaves.clone();
        debug_assert_eq!(batch.multipoles.first(), 0, "M2P's multipoles from box 0");
        if self.m2p_on_device(batch.level, leaves.clone(), batch.multipoles.as_slice()) {
            return;
        }
        self.on_output(leaves.clone(), |host, mirror| {
            host.m2p(M2p {
                target_output: mirror.range_mut(leaves),
                ..batch
            });
        });
    }

    fn p2p(&mut self, batch: P2p<'_, f64>) {
        let leaves = batch.leaves.clone();
        if self.placement(OperatorKind::P2p) == Placement::Device {
            // The plan's near view of the level, on the device since the build.
            self.p2p_on_device(batch.level, leaves);
            return;
        }
        self.on_output(leaves.clone(), |host, mirror| {
            host.p2p(P2p {
                target_output: mirror.range_mut(leaves),
                ..batch
            });
        });
    }

    fn host_data(&mut self, data: HostData<'_, f64>) {
        match data {
            HostData::Reset => {
                let stores = self.stores.as_mut().expect(ATTACHED);
                let output = stores.target_output.as_slice_mut();
                self.link.run(|d| movement::zero(d, output));
            }
            HostData::ReceivedSources { leaves, sources } => {
                let stores = self.stores.as_mut().expect(ATTACHED);
                let size = sources.point_size();
                let values = values_of(&stores.source_offsets, size, leaves.clone());
                if !values.is_empty() {
                    let ghosts = sources.range(leaves);
                    let slice = stores.sources.slice_mut(values);
                    self.link.run(|d| d.write(slice, ghosts.as_slice()));
                }
            }
            // The source exchange reads the host's source store, which the FMM keeps current.
            HostData::SendSources { .. } => {}
            // The expansions live in the evaluator's host stores (CH7.3's decision, kept for the
            // translations at CH7.1b): every exchange of multipoles or locals runs on them
            // unchanged, and each device call (leaf operator or translation) uploads the regions
            // it reads or adds into from them and downloads what it added (module documentation,
            // "Residency"). Resident expansions (CH7.8) decide each event anew: the assigned
            // `Global` locals (`SendGlobalLocals`, `ReceivedGlobalLocals`) are the default since
            // Helmholtz CH8.6b (review 2026-12-14, C18).
            HostData::SendReduction { .. }
            | HostData::ReceivedReduction { .. }
            | HostData::SendMultipoles { .. }
            | HostData::ReceivedTop { .. }
            | HostData::ReceivedMultipoles { .. }
            | HostData::SendGlobalLocals { .. }
            | HostData::ReceivedGlobalLocals { .. } => {}
        }
    }
}

impl HelmholtzDevice {
    /// Uploads the plan's views (Helmholtz CH7.2c, CH7.3d) and checks the P2P layout on the device for
    /// the densities' sources (the kernel's own check of the dipole tile's shared memory follows
    /// at each launch).
    fn upload_views(
        &mut self,
        views: &PlanArrays,
        source_counts: &[usize],
        target_counts: &[usize],
    ) -> Result<Views, FmmError> {
        let device_error = |error: KernelError| FmmError::Device(error.to_string());
        let layout = self.layout;
        let info = self.link.device.info().clone();
        let kind = source_kind(self.host.densities().sources());
        layout
            .check_sources(&info, Precision::F64, kind)
            .map_err(device_error)?;
        let nleaves = views.leaves.len();
        let nlevels = views.near.len();
        let nboxes = |level: usize| views.boxes.get(level).map_or(0, Vec::len);
        // Each view's entries bounded by what they address: leaves, or the boxes of a level.
        let mut upload = |lists: &[CsrArrays], bound: &dyn Fn(usize) -> usize| {
            let mut uploaded = Vec::with_capacity(lists.len());
            for (level, (offsets, entries)) in lists.iter().enumerate() {
                let columns = bound(level);
                uploaded.push(
                    self.link
                        .build(|d| IndexView::upload(d, offsets, entries, columns))?,
                );
            }
            Ok::<_, FmmError>(uploaded)
        };
        let near = upload(&views.near, &|_| nleaves)?;
        let p2m = upload(&views.p2m, &|_| nleaves)?;
        let x = upload(&views.x, &|_| nleaves)?;
        let w = upload(&views.w, &|level| nboxes(level + 1))?;
        let l2p = upload(&views.l2p, &nboxes)?;
        let sources = point_offsets(source_counts).map_err(device_error)?;
        let targets = point_offsets(target_counts).map_err(device_error)?;
        let tables = self.host.tables();
        let k_hat = (0..nlevels)
            .map(|level| {
                let k = tables.k_hat(level);
                [k.re, k.im]
            })
            .collect();
        Ok(Views {
            near,
            p2m,
            x,
            w,
            l2p,
            leaves: self
                .link
                .build(|d| LeafCoordinates::upload(d, &views.leaves))?,
            boxes: self
                .link
                .build(|d| BoxCoordinates::upload(d, &views.boxes))?,
            window_starts: views.windows.iter().map(|w| w.start).collect(),
            source_offsets: self.link.build(|d| PointOffsets::upload(d, &sources))?,
            target_offsets: self.link.build(|d| PointOffsets::upload(d, &targets))?,
            k_hat,
        })
    }
}

impl HelmholtzDevice {
    /// The translations' tables and views on the device (Helmholtz CH7.1b; module documentation,
    /// "The translations on the device"), per level and kind.
    fn upload_translations(&mut self, views: &PlanArrays) -> Result<Translations, FmmError> {
        let nlevels = views.boxes.len();
        let (mut m2m, mut l2l, mut m2l) = (Vec::new(), Vec::new(), Vec::new());
        let (mut diagonal, mut matrix, mut plane_wave) = (Vec::new(), Vec::new(), Vec::new());
        for level in 0..nlevels {
            // M2M into the level from level + 1: the child level's multipoles from box 0.
            let call = if level + 1 < nlevels {
                let [local, global] = &views.m2m[level];
                let bound = views.boxes[level + 1].len();
                self.rcr_call(Translation::M2m, level, &[local, global], bound, 0)?
            } else {
                None
            };
            m2m.push(call);
            // L2L into the level from the parent window's locals.
            let call = if level > 0 {
                let parents = &views.windows[level - 1];
                self.rcr_call(
                    Translation::L2l,
                    level,
                    &[&views.l2l[level]],
                    parents.end,
                    parents.start,
                )?
            } else {
                None
            };
            l2l.push(call);
            // M2L on a Rotation level from its multipoles from box 0.
            let call = if self.host.rotation_level(level) {
                let bound = views.boxes[level].len();
                self.rcr_call(Translation::M2l, level, &[&views.v[level]], bound, 0)?
            } else {
                None
            };
            m2l.push(call);
            // M2L on a diagonal level (Helmholtz CH7.4b).
            diagonal.push(self.diagonal_call(
                level,
                &views.v[level],
                &views.windows[level],
                views.boxes[level].len(),
            )?);
            // M2L on a Batched or Dense level (Helmholtz CH7.1c).
            matrix.push(self.matrix_call(level, &views.v[level], views.boxes[level].len())?);
            // M2L on a level with waves (Helmholtz CH7.5d2).
            plane_wave.push(self.plane_wave_call(
                level,
                &views.v[level],
                &views.boxes[level],
                &views.windows[level],
            )?);
        }
        // One chunk scratch for every matrix level, the largest plan's.
        let (gathered, products) = matrix.iter().flatten().fold((0, 0), |(g, p), call| {
            (
                g.max(call.plan.gathered_columns() * call.n),
                p.max(call.plan.columns() * call.n),
            )
        });
        let matrix_scratch = if matrix.iter().any(Option::is_some) {
            Some(
                self.link
                    .build(|d| TranslationScratch::split(d, gathered, products))?,
            )
        } else {
            None
        };
        Ok(Translations {
            m2m,
            l2l,
            m2l,
            diagonal,
            matrix,
            matrix_scratch,
            plane_wave,
        })
    }

    /// One matrix level's M2L on the device, or `None` where it runs on the host (module
    /// documentation, "The matrix levels on the device"): M2L on the host, a level whose M2L is
    /// not Batched's or Dense's (`HelmholtzOperator::matrix_device_level`), one of an order above
    /// the grouped GEMM's ([`matrix::within_order`]) or without a V pair. `v` is the level's V
    /// view re-based to its local window; the sources address `nboxes` boxes from box 0. The
    /// tables in the groups of the level's form, the view over its planes' columns and its plan
    /// under Laplace's static rule for f64 (`tune::static_layout`, `static_gather`, the
    /// hand-written GEMM, `default_scratch_bytes`).
    fn matrix_call(
        &mut self,
        level: usize,
        v: &GroupedHost,
        nboxes: usize,
    ) -> Result<Option<MatrixCall>, FmmError> {
        if self.placement(OperatorKind::M2l) != Placement::Device || v.is_empty() {
            return Ok(None);
        }
        let Some(tables) = self.host.matrix_device_level(level) else {
            return Ok(None);
        };
        let p = match tables {
            MatrixTables::Batched(batched) => batched.degree(level),
            MatrixTables::Dense(dense) => dense.degree(level),
        };
        if !matrix::within_order(p) {
            return Ok(None);
        }
        let n = (p + 1) * (p + 1);
        let (planes, vectors) = self.host.multipole_columns();
        let form = Form::of(planes, self.host.local_columns().0);
        assert_eq!(
            self.host.multipole_size(level),
            vectors * planes * n,
            "a matrix level's multipoles are of its tables' degree"
        );
        assert_eq!(
            self.host.local_size(level),
            vectors * form.local_planes() * n,
            "a matrix level's locals are of its tables' degree"
        );
        let values = matrix::tables(tables, level, n, form);
        let host_view = matrix::view(v, form, vectors);
        let arrays = host_view.arrays();
        let bound = nboxes * vectors * planes;
        let info = self.link.device.info().clone();
        let settings = PlanSettings {
            gather: static_gather(info.backend, Precision::F64, n),
            ..PlanSettings::new(
                n,
                static_layout(&info, Precision::F64, n),
                GemmPolicy::HandWritten,
                default_scratch_bytes(&info),
            )
        };
        let link = &mut self.link;
        let device_tables = link.build(|d| Tables::upload(d, &values, n, false))?;
        let view = link.build(|d| GroupedView::upload(d, &arrays, bound))?;
        // The hand-written GEMM probes nothing: an empty scratch for the plan's build.
        let mut probe = link.build(|d| TranslationScratch::new(d, 0))?;
        let plan = link.build(|d| {
            GroupedPlan::new(d, &arrays, bound, &settings, &device_tables, &mut probe)
        })?;
        Ok(Some(MatrixCall {
            tables: device_tables,
            view,
            plan,
            n,
        }))
    }

    /// The device's M2L on a matrix level (module documentation, "The matrix levels on the
    /// device") from `multipoles` (the level's, from box 0) into `locals` (the window's): both up,
    /// Laplace's grouped GEMM (three launches per chunk, two with the fused gather), the locals
    /// down. False, and nothing done, where the level's M2L runs on the host.
    fn matrix_on_device(&mut self, level: usize, multipoles: &[f64], locals: &mut [f64]) -> bool {
        let Stores {
            expansions,
            inputs,
            translations,
            ..
        } = self.stores.as_mut().expect(ATTACHED);
        let Translations {
            matrix,
            matrix_scratch,
            ..
        } = translations;
        let Some(call) = matrix[level].as_ref() else {
            return false;
        };
        if call.plan.is_empty() {
            return true;
        }
        let scratch = matrix_scratch
            .as_mut()
            .expect("a chunk scratch with a matrix level");
        let before = self.link.device.counters().launches;
        let (nin, nout) = (multipoles.len(), locals.len());
        self.link
            .run(|d| d.write(inputs.slice_mut(..nin), multipoles));
        self.link
            .run(|d| d.write(expansions.slice_mut(..nout), locals));
        self.link.run(|d| {
            grouped(
                d,
                &call.plan,
                &call.view,
                Accumulate::Rows,
                &call.tables,
                Operands::Separate {
                    input: inputs.slice(..nin),
                    output: expansions.slice_mut(..nout),
                },
                scratch,
            )
        });
        self.link
            .run(|d| d.download(expansions.slice(..nout), locals));
        self.matrix_launches += self.link.device.counters().launches - before;
        true
    }

    /// One level's translation on the device, or `None` where it runs on the host: its kind on
    /// the host, a level the host skips (pruned; the override `Off` is `rotation_level`'s), no
    /// entry in its views, or a degree above the kernels'. `bound` is the boxes the views' inputs
    /// address and `first_input` the input region's first box.
    fn rcr_call(
        &mut self,
        translation: Translation,
        level: usize,
        grouped: &[&GroupedHost],
        bound: usize,
        first_input: usize,
    ) -> Result<Option<RcrCall>, FmmError> {
        let kind = match translation {
            Translation::M2m => OperatorKind::M2m,
            Translation::L2l => OperatorKind::L2l,
            Translation::M2l => OperatorKind::M2l,
        };
        if self.placement(kind) != Placement::Device
            || self.host.skips(kind, level, false)
            || grouped.iter().all(|g| g.is_empty())
        {
            return Ok(None);
        }
        let tables = self.host.tables();
        let arrays = RcrHostArrays::of(tables, translation, level);
        let (planes, vectors) = match translation {
            Translation::L2l => self.host.local_columns(),
            Translation::M2m | Translation::M2l => self.host.multipole_columns(),
        };
        let path = arrays.kind(planes);
        let p = arrays.p_in.max(arrays.p_out);
        let info = self.link.device.info().clone();
        if !within_rcr_degrees(&info, p, path) {
            return Ok(None);
        }
        let degrees = match translation {
            Translation::M2m => (tables.m2l_degree(level + 1), tables.m2l_degree(level)),
            Translation::L2l => (tables.m2l_degree(level - 1), tables.m2l_degree(level)),
            Translation::M2l => (tables.m2l_degree(level), tables.m2l_degree(level)),
        };
        let device_tables = self
            .link
            .build(|d| HelmholtzRcrTables::upload(d, &arrays.arrays()))?;
        let mut device_views = Vec::with_capacity(grouped.len());
        for g in grouped {
            let host = g.arrays();
            device_views.push(RcrView {
                view: self.link.build(|d| GroupedView::upload(d, &host, bound))?,
                plan: self
                    .link
                    .build(|d| HelmholtzRcrPlan::new(d, &host, bound))?,
            });
        }
        Ok(Some(RcrCall {
            tables: device_tables,
            kind: path,
            vectors,
            degrees,
            first_input,
            layout: RcrLayout::default_for(&info, p),
            views: device_views,
        }))
    }

    /// The device's `translation` into (or on) `level` through view `view` (M2M's pass; 0 else)
    /// from `input`, the region of the host stores it reads, into `output`, the region it adds
    /// into (module documentation, "The translations on the device"): both up, one launch, the
    /// output down. False, and nothing done, where the level's translation runs on the host.
    fn translate_on_device(
        &mut self,
        translation: Translation,
        level: usize,
        view: usize,
        input: &[f64],
        output: &mut [f64],
    ) -> bool {
        let Stores {
            expansions,
            inputs,
            translations,
            ..
        } = self.stores.as_mut().expect(ATTACHED);
        let calls = match translation {
            Translation::M2m => &translations.m2m,
            Translation::L2l => &translations.l2l,
            Translation::M2l => &translations.m2l,
        };
        let Some(call) = calls[level].as_ref() else {
            return false;
        };
        let RcrView { view, plan } = &call.views[view];
        if plan.is_empty() {
            return true;
        }
        let (nin, nout) = (input.len(), output.len());
        self.link.run(|d| d.write(inputs.slice_mut(..nin), input));
        self.link
            .run(|d| d.write(expansions.slice_mut(..nout), output));
        let rcr = HelmholtzRcrInputs {
            plan,
            view,
            tables: &call.tables,
            kind: call.kind,
            vectors: call.vectors,
            input_degree: call.degrees.0,
            output_degree: call.degrees.1,
            first_input: call.first_input,
            input: inputs.slice(..nin),
        };
        let layout = call.layout;
        self.link
            .run(|d| helmholtz_rcr(d, layout, &rcr, expansions.slice_mut(..nout)));
        self.link
            .run(|d| d.download(expansions.slice(..nout), output));
        true
    }
}

impl HelmholtzDevice {
    /// One diagonal level's M2L on the device, or `None` where it runs on the host (module
    /// documentation, "The diagonal form on the device"): M2L on the host, a level whose M2L
    /// level call is not the diagonal form's, one without a V pair, or one whose slots' signatures
    /// exceed the kernels' 32-bit index range. `v` is the level's V view
    /// re-based to its local `window`; the sources address `nboxes` boxes from box 0.
    fn diagonal_call(
        &mut self,
        level: usize,
        v: &GroupedHost,
        window: &Range<usize>,
        nboxes: usize,
    ) -> Result<Option<DiagonalCall>, FmmError> {
        if self.placement(OperatorKind::M2l) != Placement::Device || v.is_empty() {
            return Ok(None);
        }
        let Some(form) = self.host.diagonal_device_level(level) else {
            return Ok(None);
        };
        let m2l = &form.m2l;
        let diagonal = |d: usize| m2l.has_offset(d);
        // The slots, ascending box index, as the host's level call numbers them.
        let mut slot_of = vec![u32::MAX; nboxes];
        for (&s, &d) in v.sources.iter().zip(&v.groups) {
            if diagonal(d as usize) {
                slot_of[s as usize] = 0;
            }
        }
        let mut slots = Vec::new();
        for (s, slot) in slot_of.iter_mut().enumerate() {
            if *slot == 0 {
                *slot = u32::try_from(slots.len()).expect("a slot fits in u32");
                slots.push(u32::try_from(s).expect("a box index fits in u32"));
            }
        }
        // The targets with a diagonal pair, their diagonal entries in row order.
        let (mut targets, mut row_offsets) = (Vec::new(), vec![0u32]);
        let (mut pair_slots, mut pair_offsets) = (Vec::new(), Vec::new());
        for (r, row) in v.row_offsets.windows(2).enumerate() {
            let before = pair_slots.len();
            for e in row[0] as usize..row[1] as usize {
                let d = v.groups[e];
                if diagonal(d as usize) {
                    pair_slots.push(slot_of[v.sources[e] as usize]);
                    pair_offsets.push(d);
                }
            }
            if pair_slots.len() > before {
                targets.push(u32::try_from(window.start + r).expect("a box index fits in u32"));
                row_offsets.push(u32::try_from(pair_slots.len()).expect("the entries fit in u32"));
            }
        }
        let rest = v.keep_groups(|d| !diagonal(d));
        let conversions = &*form.conversions;
        let (p, samples) = (conversions.degree(), conversions.samples());
        let densities = self.host.densities();
        let (planes, vectors) = (densities.multipole_planes(), densities.vectors());
        assert_eq!(
            self.host.multipole_size(level),
            vectors * planes * (p + 1) * (p + 1),
            "a diagonal level's multipoles are of its degree"
        );
        assert_eq!(
            self.host.local_size(level),
            vectors * 2 * (p + 1) * (p + 1),
            "a diagonal level's locals are of its degree"
        );
        // The slots' signatures beyond the kernels' 32-bit index range: the level on the host.
        if u32::try_from(2 * slots.len() * vectors * samples).is_err() {
            return Ok(None);
        }
        // The tables' arrays.
        let map: Vec<_> = conversions.azimuth_map().collect();
        let conversion_arrays = DiagonalConversionArrays {
            p,
            azimuths: conversions.azimuths(),
            bases: conversions.bases(),
            legendre: conversions.legendre_values(),
            legendre_at: conversions.legendre_offsets(),
            phi: conversions.phi_values(),
            phi_at: conversions.phi_offsets(),
            map: &map,
        };
        let mut values = Vec::new();
        let mut class_start = [None; CLASS_COUNT];
        for (c, start) in class_start.iter_mut().enumerate() {
            if let Some(w) = m2l.class_samples(c) {
                *start = Some(values.len() / 2);
                values.extend(w.iter().flat_map(|z| [z.re, z.im]));
            }
        }
        let offsets: Vec<DiagonalOffset> = (0..M2L_OFFSET_COUNT)
            .map(|d| {
                let map = m2l.offset_map(d);
                DiagonalOffset {
                    class_start: class_start[map.class],
                    flip_rings: map.flip_rings,
                    start: map.start,
                    reverse: map.reverse,
                }
            })
            .collect();
        let transfer_arrays = DiagonalTransferArrays {
            p,
            azimuths: conversions.azimuths(),
            values: &values,
            offsets: &offsets,
        };
        let link = &mut self.link;
        let device_conversions =
            link.build(|d| DiagonalConversions::upload(d, &conversion_arrays))?;
        let transfers = link.build(|d| DiagonalTransfers::upload(d, &transfer_arrays))?;
        let (nslots, ntargets) = (slots.len(), targets.len());
        let pairs = link.build(|d| {
            DiagonalPairs::upload(
                d,
                &row_offsets,
                &pair_slots,
                &pair_offsets,
                nslots,
                &transfers,
            )
        })?;
        // The batches and chunks under the budget, at least one box's vectors each.
        let per_column = DiagonalScratch::<f64>::bytes(p, conversions.azimuths(), 1) as usize;
        let per_target = 2 * vectors * samples * size_of::<f64>();
        let batch = (DIAGONAL_DEVICE_BUDGET / (per_column * vectors)).clamp(1, nslots.max(1));
        let chunk = (DIAGONAL_DEVICE_BUDGET / (per_column * vectors))
            .min(DIAGONAL_DEVICE_BUDGET / per_target)
            .clamp(1, ntargets.max(1));
        let scratch = link
            .build(|d| DiagonalScratch::new(d, &device_conversions, batch.max(chunk) * vectors))?;
        let signatures = link.build(|d| d.alloc::<f64>((2 * nslots * vectors * samples).max(1)))?;
        let accumulators =
            link.build(|d| d.alloc::<f64>((2 * chunk * vectors * samples).max(1)))?;
        let slots_buffer = link.build(|d| d.upload_indices(&slots))?;
        let targets_buffer = link.build(|d| d.upload_indices(&targets))?;
        let layout = DiagonalLayout::default_for(link.device.info());
        // The level's other pairs: on `helmholtz_rcr` within its degrees, else on the host.
        let rcr = if rest.is_empty() || self.diagonal_rcr_on_host {
            None
        } else {
            self.rcr_call(Translation::M2l, level, &[&rest], nboxes, 0)?
        };
        let (host_rcr, host_scratch) = if rcr.is_none() && !rest.is_empty() {
            (Some(rest), Some(self.host.tables().scratch()))
        } else {
            (None, None)
        };
        Ok(Some(DiagonalCall {
            conversions: device_conversions,
            transfers,
            slots: slots_buffer,
            nslots,
            targets: targets_buffer,
            ntargets,
            pairs,
            rcr,
            host_rcr,
            host_scratch,
            signatures,
            accumulators,
            scratch,
            layout,
            batch,
            chunk,
            planes,
            vectors,
            p,
            samples,
            window_start: window.start,
        }))
    }

    /// The device's M2L on a diagonal level (module documentation, "The diagonal form on the
    /// device") from `multipoles` (the level's, from box 0) into `locals` (the window's): both up,
    /// S → F of the slots in batches, per chunk of targets the pairs and F → R, the RCR pairs on
    /// `helmholtz_rcr`, the locals down, then the RCR pairs the device does not take, on the host.
    /// False, and nothing done, where the level's M2L runs on the host.
    fn diagonal_on_device(&mut self, level: usize, multipoles: &[f64], locals: &mut [f64]) -> bool {
        let Stores {
            expansions,
            inputs,
            translations,
            ..
        } = self.stores.as_mut().expect(ATTACHED);
        let Some(call) = translations.diagonal[level].as_mut() else {
            return false;
        };
        let before = self.link.device.counters().launches;
        let (nin, nout) = (multipoles.len(), locals.len());
        self.link
            .run(|d| d.write(inputs.slice_mut(..nin), multipoles));
        self.link
            .run(|d| d.write(expansions.slice_mut(..nout), locals));
        let (m, samples) = (call.vectors, call.samples);
        let stride = SampleColumns { stride: samples };
        let layout = call.layout;
        // S → F of the slots, a batch at a time.
        for b0 in (0..call.nslots).step_by(call.batch) {
            let b1 = (b0 + call.batch).min(call.nslots);
            let columns = DiagonalColumns {
                boxes: call.slots.slice(b0..b1),
                vectors: m,
                planes: call.planes,
                stride_degree: call.p,
                first_box: 0,
            };
            let out = call
                .signatures
                .slice_mut(2 * b0 * m * samples..2 * b1 * m * samples);
            let (conversions, scratch) = (&call.conversions, &mut call.scratch);
            self.link.run(|d| {
                diagonal_s2f(
                    d,
                    layout,
                    conversions,
                    &columns,
                    inputs.slice(..nin),
                    scratch,
                    out,
                    stride,
                )
            });
        }
        // The targets a chunk at a time: the accumulators zeroed, the pairs, F → R.
        for r0 in (0..call.ntargets).step_by(call.chunk) {
            let r1 = (r0 + call.chunk).min(call.ntargets);
            let len = 2 * (r1 - r0) * m * samples;
            self.link
                .run(|d| movement::zero(d, call.accumulators.slice_mut(..len)));
            let (transfers, pairs) = (&call.transfers, &call.pairs);
            let (signatures, accumulators) = (&call.signatures, &mut call.accumulators);
            self.link.run(|d| {
                diagonal_pairs(
                    d,
                    transfers,
                    pairs,
                    r0..r1,
                    m,
                    signatures.as_slice(),
                    stride,
                    accumulators.slice_mut(..len),
                    stride,
                )
            });
            let columns = DiagonalColumns {
                boxes: call.targets.slice(r0..r1),
                vectors: m,
                planes: 2,
                stride_degree: call.p,
                first_box: call.window_start,
            };
            let (conversions, scratch) = (&call.conversions, &mut call.scratch);
            let accumulators = &call.accumulators;
            self.link.run(|d| {
                diagonal_f2r(
                    d,
                    layout,
                    conversions,
                    accumulators.slice(..len),
                    stride,
                    scratch,
                    &columns,
                    expansions.slice_mut(..nout),
                )
            });
        }
        // The RCR pairs on the device, after F → R, each target's in row order.
        if let Some(rcr) = &call.rcr {
            let RcrView { view, plan } = &rcr.views[0];
            if !plan.is_empty() {
                let inputs = HelmholtzRcrInputs {
                    plan,
                    view,
                    tables: &rcr.tables,
                    kind: rcr.kind,
                    vectors: rcr.vectors,
                    input_degree: rcr.degrees.0,
                    output_degree: rcr.degrees.1,
                    first_input: rcr.first_input,
                    input: inputs.slice(..nin),
                };
                let rcr_layout = rcr.layout;
                self.link
                    .run(|d| helmholtz_rcr(d, rcr_layout, &inputs, expansions.slice_mut(..nout)));
            }
        }
        self.link
            .run(|d| d.download(expansions.slice(..nout), locals));
        self.diagonal_launches += self.link.device.counters().launches - before;
        // The RCR pairs the device does not take, on the host, each target's in row order.
        if let (Some(rest), Some(scratch)) = (&call.host_rcr, call.host_scratch.as_mut()) {
            let tables = self.host.tables();
            let multipole_size = self.host.multipole_size(level);
            let local_size = self.host.local_size(level);
            self.diagonal_host_pairs += rest.sources.len() as u64;
            for (r, row) in rest.row_offsets.windows(2).enumerate() {
                let local = &mut locals[r * local_size..(r + 1) * local_size];
                for e in row[0] as usize..row[1] as usize {
                    let s = rest.sources[e] as usize;
                    tables.m2l(
                        level,
                        rest.groups[e] as usize,
                        &multipoles[s * multipole_size..(s + 1) * multipole_size],
                        call.planes,
                        local,
                        m,
                        scratch,
                    );
                }
            }
        }
        true
    }
}

impl HelmholtzDevice {
    /// One level's exponential M2L on the device, or `None` where it runs on the host (module
    /// documentation, "The exponential M2L on the device"): M2L on the host, a level whose M2L is
    /// not the waves (`HelmholtzOperator::plane_wave_device_level`), one without a V pair, or one
    /// whose degree is above the kernels' on this device (`helmholtz_plane_wave_max_degree`). `v`
    /// is the level's V view of its local `window`, `boxes` the level's boxes. The level's tables
    /// uploaded once, its lists by chunks of whole parents whose waves, accumulators and incoming
    /// blocks (2W values each) fit the host's waves bound (`HelmholtzOperator::plane_wave_buffer`),
    /// one plan per chunk and the working buffers of the widest.
    fn plane_wave_call(
        &mut self,
        level: usize,
        v: &GroupedHost,
        boxes: &[[u32; 3]],
        window: &Range<usize>,
    ) -> Result<Option<PlaneWaveCall>, FmmError> {
        if self.placement(OperatorKind::M2l) != Placement::Device || v.is_empty() {
            return Ok(None);
        }
        let Some((merge, geometry)) = self.host.plane_wave_device_level(level) else {
            return Ok(None);
        };
        let t = merge.tables();
        let p = t.p();
        let info = self.link.device.info().clone();
        if helmholtz_plane_wave_max_degree(&info).is_none_or(|max| p > max) {
            return Ok(None);
        }
        let n = (p + 1) * (p + 1);
        let (planes, vectors) = self.host.multipole_columns();
        assert_eq!(
            self.host.multipole_size(level),
            vectors * planes * n,
            "a level with waves holds its multipoles at the waves' degree"
        );
        assert_eq!(
            self.host.local_size(level),
            vectors * t.local_planes() * n,
            "a level with waves holds its locals at the waves' degree"
        );
        // The bound in blocks of 2W values: the waves, accumulators and incoming blocks of a chunk.
        let block_bytes = t.wave_len() * size_of::<f64>();
        let capacity = self
            .host
            .plane_wave_buffer()
            .map_or(usize::MAX, |bytes| bytes / block_bytes);
        let lists = plane_wave::chunks(
            v,
            (boxes, level),
            window,
            (merge, geometry),
            vectors,
            capacity,
        );
        if lists.is_empty() {
            return Ok(None);
        }
        let nodes: Vec<HelmholtzPlaneWaveNode> = t
            .blocks()
            .iter()
            .map(|b| HelmholtzPlaneWaveNode {
                start: b.start,
                len: b.len,
                orders: b.orders,
                mode_start: b.mode_start,
                trig: b.trig,
                factor: b.factor,
            })
            .collect();
        let source_shifts: Vec<f64> = (0..merge.source_shift_count())
            .flat_map(|i| merge.source_shift_at(i).iter().copied())
            .collect();
        let child_shifts: Vec<f64> = tetraleaf_tables::plane_wave::Direction::ALL
            .into_iter()
            .flat_map(|d| {
                (0..tetraleaf_tables::plane_wave::CHILDREN)
                    .flat_map(move |o| merge.child_shift(d, o).iter().copied())
            })
            .collect();
        let (out_re, out_im) = t.outgoing_factors();
        let (in_re, in_im) = t.incoming_factors();
        let arrays = HelmholtzPlaneWaveArrays {
            p,
            yukawa: t.is_yukawa(),
            nodes: &nodes,
            cos: t.cos_table(),
            sin: t.sin_table(),
            outgoing: [out_re, out_im],
            incoming: [in_re, in_im],
            frames: [t.frame_blocks(1), t.frame_blocks(2)],
            source_shifts: &source_shifts,
            child_shifts: &child_shifts,
        };
        let (sources_bound, locals_bound) = (boxes.len() * vectors, window.len() * vectors);
        let link = &mut self.link;
        let tables = link.build(|d| HelmholtzPlaneWaveTables::upload(d, &arrays))?;
        let mut plans = Vec::with_capacity(lists.len());
        for chunk in &lists {
            plans.push(link.build(|d| {
                HelmholtzPlaneWavePlan::new(
                    d,
                    &chunk.view(),
                    &tables,
                    planes,
                    sources_bound,
                    locals_bound,
                )
            })?);
        }
        let block_len = tables.block_len();
        let scratch = link.build(|d| HelmholtzPlaneWaveScratch::covering(d, &plans, block_len))?;
        Ok(Some(PlaneWaveCall {
            tables,
            plans,
            scratch,
            layout: HelmholtzPlaneWaveLayout::default_for(&info),
        }))
    }

    /// The device's M2L on a level with waves (module documentation, "The exponential M2L on the
    /// device") from `multipoles` (the level's, from box 0) into `locals` (the window's): both up,
    /// the four launches per chunk of parents, the locals down. False, and nothing done, where the
    /// level's M2L runs on the host.
    fn plane_wave_on_device(
        &mut self,
        level: usize,
        multipoles: &[f64],
        locals: &mut [f64],
    ) -> bool {
        let Stores {
            expansions,
            inputs,
            translations,
            ..
        } = self.stores.as_mut().expect(ATTACHED);
        let Some(call) = translations.plane_wave[level].as_mut() else {
            return false;
        };
        let before = self.link.device.counters().launches;
        let (nin, nout) = (multipoles.len(), locals.len());
        self.link
            .run(|d| d.write(inputs.slice_mut(..nin), multipoles));
        self.link
            .run(|d| d.write(expansions.slice_mut(..nout), locals));
        for plan in &call.plans {
            self.link.run(|d| {
                tetraleaf_kernels::helmholtz_plane_wave::m2l(
                    d,
                    call.layout,
                    plan,
                    &call.tables,
                    inputs.slice(..nin),
                    expansions.slice_mut(..nout),
                    &mut call.scratch,
                )
            });
        }
        self.link
            .run(|d| d.download(expansions.slice(..nout), locals));
        self.plane_wave_launches += self.link.device.counters().launches - before;
        true
    }
}

impl HelmholtzDriver<f64> for HelmholtzDevice {
    fn host(&self) -> &HelmholtzOperator<f64> {
        &self.host
    }

    fn placement(&self, kind: OperatorKind) -> Placement {
        self.placement[kind as usize]
    }

    fn attach(
        &mut self,
        source_counts: &[usize],
        local_sources: usize,
        target_input: &LeafStore<f64>,
        views: &PlanArrays,
    ) -> Result<(), FmmError> {
        assert!(self.stores.is_none(), "the stores are attached once");
        assert_eq!(
            source_counts.len(),
            views.leaves.len(),
            "one source count per leaf of the numbering"
        );
        let source_size = self.host.source_point_size();
        let output_size = self.host.target_output_point_size();
        let source_store = LeafStore::<f64>::new(source_counts, source_size);
        let source_offsets = source_store.point_offsets().to_vec();
        drop(source_store);
        let ntargets = target_input.nleaves();
        let target_counts: Vec<usize> = (0..ntargets).map(|j| target_input.count(j)).collect();
        let mirror = LeafStore::<f64>::new(&target_counts, output_size);
        let nsources = source_size * source_offsets[source_counts.len()];
        let npoints = mirror.point_offsets()[ntargets];
        let input = target_input.range(0..ntargets);
        let sources = self.link.build(|d| d.alloc(nsources))?;
        let target_output = self.link.build(|d| d.alloc(output_size * npoints))?;
        let target_input = self.link.build(|d| d.upload(input.as_slice()))?;
        // The largest region a leaf call or a translation moves: a level's multipoles (P2M; M2P's
        // of the next level; M2M's and M2L's) or a local window's locals (P2L, L2P, L2L, M2L).
        let regions = (0..views.near.len()).map(|level| {
            let multipoles = views.boxes[level].len() * self.host.multipole_size(level);
            let locals = views.windows[level].len() * self.host.local_size(level);
            multipoles.max(locals)
        });
        let nexpansions = regions.max().unwrap_or(0);
        let expansions = self.link.build(|d| d.alloc(nexpansions))?;
        let inputs = self.link.build(|d| d.alloc(nexpansions))?;
        let translations = self.upload_translations(views)?;
        let views = self.upload_views(views, source_counts, &target_counts)?;
        self.stores = Some(Stores {
            sources,
            source_offsets,
            local_sources,
            target_input,
            target_output,
            mirror,
            expansions,
            inputs,
            views,
            translations,
        });
        self.build = counters_between(self.opened, self.link.device.counters());
        Ok(())
    }

    fn begin_evaluation(&mut self, values: Vec<f64>) {
        self.start = self.link.device.counters();
        self.diagonal_launches = 0;
        self.diagonal_host_pairs = 0;
        self.matrix_launches = 0;
        self.plane_wave_launches = 0;
        let size = self.host.source_point_size();
        let stores = self.stores.as_mut().expect(ATTACHED);
        let local = values_of(&stores.source_offsets, size, 0..stores.local_sources);
        assert_eq!(values.len(), local.len(), "the local source store's values");
        if !local.is_empty() {
            let slice = stores.sources.slice_mut(local);
            self.link.run(|d| d.write_owned(slice, values));
        }
    }

    fn read_output(&mut self) -> Result<(), KernelError> {
        if std::mem::take(&mut self.inject) && self.link.error.is_none() {
            self.link.error = Some(KernelError::NoDevice {
                backend: self.link.device.info().backend,
                reason: "injected at the output's download (test hook)".to_owned(),
            });
        }
        let stores = self.stores.as_mut().expect(ATTACHED);
        let n = stores.mirror.nleaves();
        let mut all = stores.mirror.range_mut(0..n);
        let output = stores.target_output.as_slice();
        self.link.run(|d| d.download(output, all.as_mut_slice()));
        self.evaluation = counters_between(self.start, self.link.device.counters());
        match self.link.error.take() {
            Some(error) => Err(error),
            None => Ok(()),
        }
    }

    fn output(&self) -> &[f64] {
        let mirror = &self.stores.as_ref().expect(ATTACHED).mirror;
        mirror.range(0..mirror.nleaves()).as_slice()
    }

    fn counters(&self) -> HelmholtzDeviceCounters {
        HelmholtzDeviceCounters {
            build: self.build,
            evaluation: self.evaluation,
            diagonal_launches: self.diagonal_launches,
            diagonal_host_pairs: self.diagonal_host_pairs,
            matrix_launches: self.matrix_launches,
            plane_wave_launches: self.plane_wave_launches,
        }
    }

    fn inject_error(&mut self) {
        self.inject = true;
    }
}

/// `value` as the type `U` that it is: f64 is the one type with a device operator, and the
/// build has checked that `T` is it.
fn same_type<T: 'static, U: 'static>(value: T) -> U {
    *(Box::new(value) as Box<dyn Any>)
        .downcast::<U>()
        .unwrap_or_else(|_| panic!("the two types are one"))
}

/// Whether `T` is f64, the one precision of the Helmholtz device path.
pub(crate) fn is_f64<T: 'static>() -> bool {
    TypeId::of::<T>() == TypeId::of::<f64>()
}

/// The device operator of `host` on `device` for an FMM of `T`, which the build has checked
/// to be f64, with the kinds of `host_fallback` on the host (and a diagonal level's other pairs
/// there with `diagonal_rcr_on_host`); its stores come with
/// [`HelmholtzDriver::attach`].
///
/// # Panics
///
/// If `T` is not f64.
pub(crate) fn driver<T>(
    host: HelmholtzOperator<T>,
    device: Device,
    host_fallback: &[OperatorKind],
    diagonal_rcr_on_host: bool,
) -> Box<dyn HelmholtzDriver<T>>
where
    T: SimdScalar + Equivalence + Default + 'static,
{
    assert!(is_f64::<T>(), "the Helmholtz device path is f64 only");
    let host: HelmholtzOperator<f64> = same_type(host);
    let boxed: Box<dyn HelmholtzDriver<f64>> = Box::new(HelmholtzDevice::new(
        host,
        device,
        host_fallback,
        diagonal_rcr_on_host,
    ));
    same_type(boxed)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `GroupedHost::keep_groups` (Helmholtz CH7.4b): each row's kept entries in order, the kept
    /// groups' batches whole (their targets as given, re-based or not) and every other batch empty.
    #[test]
    fn keep_groups_keeps_rows_in_order_and_whole_batches() {
        // Rows 0..3; groups 0..3; entries (row, source, group).
        let v = GroupedHost {
            row_offsets: vec![0, 3, 3, 5],
            sources: vec![7, 8, 9, 7, 9],
            groups: vec![0, 1, 2, 0, 2],
            batch_offsets: vec![0, 2, 3, 5],
            batch_targets: vec![0, 2, 0, 0, 2],
            batch_sources: vec![7, 7, 8, 9, 9],
        };
        let kept = v.keep_groups(|g| g != 1);
        assert_eq!(kept.row_offsets, [0, 2, 2, 4]);
        assert_eq!(kept.sources, [7, 9, 7, 9]);
        assert_eq!(kept.groups, [0, 2, 0, 2]);
        assert_eq!(kept.batch_offsets, [0, 2, 2, 4]);
        assert_eq!(kept.batch_targets, [0, 2, 0, 2]);
        assert_eq!(kept.batch_sources, [7, 7, 9, 9]);
        let none = v.keep_groups(|_| false);
        assert!(
            none.is_empty()
                && none.row_offsets == [0, 0, 0, 0]
                && none.batch_offsets == [0, 0, 0, 0]
        );
        let all = v.keep_groups(|_| true);
        assert_eq!(
            (all.row_offsets, all.sources, all.batch_targets),
            (
                v.row_offsets.clone(),
                v.sources.clone(),
                v.batch_targets.clone()
            )
        );
    }

    /// The translations' degrees: to `rcr_max_degree` of the device and the path, above it the
    /// host operator (module documentation, "The translations on the device").
    #[test]
    fn the_largest_rcr_degree_on_the_device() {
        let mut info = tetraleaf_kernels::DeviceInfo {
            backend: BackendKind::Cpu,
            name: "test".into(),
            compiler: "test".into(),
            cubecl_version: "test",
            f32: true,
            f64: true,
            plane_size: (1, 1),
            max_shared_memory: 32 * 1024,
            max_units_per_cube: 4,
            max_cube_count: (65_535, 65_535, 65_535),
            max_memory: None,
        };
        let complex = HelmholtzRcrKind::Complex { in_planes: 2 };
        let real = HelmholtzRcrKind::Real { planes: 1 };
        assert!(within_rcr_degrees(&info, 31, complex));
        assert!(!within_rcr_degrees(&info, 32, complex));
        assert!(within_rcr_degrees(&info, 31, real));
        info.max_shared_memory = 232_448;
        assert!(within_rcr_degrees(&info, 84, complex));
        assert!(!within_rcr_degrees(&info, 85, complex));
        assert!(within_rcr_degrees(&info, 119, real));
        info.max_shared_memory = 0;
        assert!(!within_rcr_degrees(&info, 0, real));
    }

    /// The leaf kernels' degrees: to `HELMHOLTZ_LEAF_MAX_DEGREE` on the device, above it the host
    /// operator (module documentation, "The leaf operators on the device").
    #[test]
    fn the_largest_leaf_degree_on_the_device() {
        assert!(within_leaf_degrees(0));
        assert!(within_leaf_degrees(HELMHOLTZ_LEAF_MAX_DEGREE));
        assert!(!within_leaf_degrees(HELMHOLTZ_LEAF_MAX_DEGREE + 1));
    }
}
