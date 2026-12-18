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
//! | Kind | Rows, entries (the plan's view) | k̂, units | p, q | Reads, adds into (on the device) |
//! | --- | --- | --- | --- | --- |
//! | P2M on level l | every box of l, its local leaf (`p2m`) | k r_l, `Level::new(k̂, 1)` | l's | adds into the level's multipoles |
//! | P2L on level l | the boxes of l's local window, their X lists (`x`, re-based) | `k_hat(l − 1)`, `Level::new(k̂, 1/2)` | l's | adds into the window's locals |
//! | L2P on level l | the local leaves, their box (`l2p`) | k r_l, `Level::new(k̂, 1)` | l's | reads the window's locals |
//! | M2P on level l | the local leaves, their W lists (`w`) | `k_hat(l)`, `Level::new(k̂, 1/2)` | l + 1's | reads level l + 1's multipoles |
//!
//! The layout is `default_layout_for` at p and the densities' sources (on the CPU runtime a cube
//! of one unit and a tile of one, correctness only; on CUDA 32 units and a tile fitted to the
//! shared memory). A level whose leaf degree exceeds `HELMHOLTZ_LEAF_MAX_DEGREE` (510) runs that
//! call on the host operator, through the expansions' mirror ("Residency"): the kernels'
//! capacities stop there. The kernels' contracts are per term or per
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
//! | Kind | Rows, entries (the plan's view) | Input (first box) | Output | Path |
//! | --- | --- | --- | --- | --- |
//! | M2M into level l, each pass | every box of l, its children and octants (`m2m_local`, `m2m_global`) | level l + 1's multipoles (0) | level l's multipoles | real steps for real k and Yukawa, else complex; the multipoles' planes |
//! | L2L into level l | the boxes of l's local window, their parent and octant (`l2l`, re-based) | level l − 1's window's locals (its start) | the window's locals | as M2M, the locals' planes |
//! | M2L on level l | the boxes of l's local window, their V lists (`v`, re-based) | level l's multipoles (0) | the window's locals | complex (one or two planes in), Yukawa real |
//!
//! Each takes the tables' degrees (p_in, p_out of the coaxial step; the stride degrees q of the
//! levels' expansions, p < q on a raised level) and the columns of the RCR tables (one plane per
//! real charge column on Yukawa). A call runs on the host operator (through the expansions' mirror
//! where it has work), where the host skips it (a pruned level; M2L's override `Off`), where the level's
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
//! as a grouped view. Per level call, on the device's stores: S → F of every slot's m signatures, a batch of slots at a time; per chunk of targets
//! the accumulators zeroed, the pairs in row order and F → R added into the locals; then the other
//! pairs on `helmholtz_rcr` (CH7.1a) in row order, where the level's degree is within
//! `rcr_max_degree`; and where it is not, the other pairs on the host after the device's, on the
//! expansions' mirror (the level's multipoles and the window's locals down, the locals up),
//! `HelmholtzTables::m2l` per pair in row order (serial). Each target's local is its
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
//! which the device operator sizes again at attach for the levels it does not take (Helmholtz CH7.8,
//! `HelmholtzOperator::size_host_signatures`).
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
//! scratch for all such levels (the largest plan's). Per level call, on the device's stores: the GEMM's
//! launches (three per chunk, two with the fused gather; `HelmholtzDeviceCounters::matrix_launches`). Each local value has one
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
//! level call, on the device's stores: four launches per chunk
//! (`HelmholtzDeviceCounters::plane_wave_launches`). A level whose degree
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
//! | multipoles, locals | a buffer per level, the evaluator's stores' layout (every box's multipoles, the local window's locals; Helmholtz CH7.8) | never (zeroed at `Reset`), but by host-fallback level calls their output, and on several ranks the received boxes, packed | never, but by host-fallback level calls their input and output, and on several ranks the sent boxes, packed |
//! | exchange buffers | on several ranks per exchange the columns of its sent or received boxes per level (u32) and their packed values | the columns once at build; the received values at each event | the sent values at each event |
//! | translations' tables | per level and kind on the device: the coaxial steps, the block sets, a selector per group | once at build | never |
//! | the diagonal form's | per diagonal level: the conversions, the transfer functions, the slots, targets and pairs, the slots' signatures, a batch's scratch and a chunk's accumulators | once at build (the buffers allocated) | never |
//! | the matrix levels' | per Batched or Dense level: the tables in the GEMM's groups, the view and its plan; one chunk scratch | once at build | never |
//! | the exponential M2L's | per level with waves: its tables, a plan per chunk of parents, the waves, accumulators and incoming blocks of the widest chunk | once at build | never |
//!
//! The multipoles and locals live on the device (Helmholtz CH7.8; before, CH7.3 to CH7.1c, each
//! device call uploaded the host stores' regions it read and added into and downloaded what it
//! added, the user at CH7.1b, 2026-12-15: "Keep per-call regions (Recommended)"; CH7.6 measured
//! their cost, review 2026-12-16, A30): every level call on the device reads and adds into the
//! device's buffers and moves nothing. A level call that runs on the host operator (a kind under
//! `host_fallback`; a leaf call above the kernels' degree; a translation the device does not take;
//! Classes; a diagonal level's other pairs above the RCR kernels') works on the expansions' mirror,
//! host buffers in the evaluator's layout allocated at attach only where such a call has work:
//! Laplace's "Host fallback" table (`crate::device`) gives what each kind downloads before and
//! uploads after, every download one sync; a call without work runs on the batch as given and
//! moves nothing. `HelmholtzDeviceCounters::host_calls` counts them per kind (review 2026-12-16,
//! B44). The evaluator's own host stores of the expansions hold only what the exchanges send
//! ("Several ranks"). An M2L call the device does not take reaches the host operator, with no
//! early return here.
//!
//! A host-fallback call of L2P, M2P or P2P downloads its leaves' region of the device target
//! output into a host mirror (one sync), runs the host operator on the mirror, and uploads the
//! region; a call whose leaves hold no target value moves nothing. After the evaluator's stages
//! the device operator downloads the whole target output into the mirror, and the FMM's output
//! pass reads it there: the host output pass, unchanged.
//!
//! An upload copies its values (`Device::write`), an allocation inside the level call that the
//! crate's rules otherwise forbid: the host-fallback calls are the one transitional path left.
//! With [`Backend::Cpu`](crate::fmm::Backend::Cpu) the FMM keeps its rayon pool, unlike Laplace's
//! device path, since the M2L of the levels the device does not take runs on the host: the CPU
//! runtime and the pool then share the cores.
//!
//! **Per evaluation** (the default placement, every level call on the device), on one rank:
//! Laplace's minimum, one upload of the local source store (its coordinates and strengths), the
//! zeroing launches (the target output's, and each level's multipoles and locals), one download of
//! the target output, one sync; per level with work one launch for each leaf kind and P2P, and one
//! per translation call (M2M per pass, L2L, M2L; a diagonal level's M2L several,
//! `HelmholtzDeviceCounters::diagonal_launches`, a matrix level's `matrix_launches`, a level with
//! waves' `plane_wave_launches`). On several ranks the exchanges' transfers besides ("Several
//! ranks"). A level call on the host instead moves its regions (above), counted by data kind in
//! `HelmholtzDeviceCounters::evaluation_traffic` (`FallbackMultipoles`, `FallbackLocals`,
//! `FallbackTargetOutput`). Before CH7.8 each leaf call and translation moved its regions, up to
//! 14.5 GB up and 7.7 GB down per evaluation on CH7.6's largest rows.
//!
//! # Several ranks (Helmholtz CH7.8)
//!
//! Each exchange of the expansions is mirrored on the device at its `HostData` event, as Laplace's
//! device operator mirrors its own (`crate::device`, "Several ranks"), with each level's column
//! size (its values per box) and the assigned `Global` locals' exchange besides (Helmholtz CH8.6b,
//! the default): the boxes an exchange sends are gathered on the device into a packed buffer
//! (`tetraleaf_kernels::movement::gather_columns`), downloaded (one sync) and written into their
//! slots of the host store the exchange reads; the boxes it received are uploaded from its receive
//! buffer and scattered into their slots (`scatter_columns`, which assigns, so a received −0.0
//! stays). The private module `exchange`:
//!
//! | Event | On the device | Transfers (`DataKind`) |
//! | --- | --- | --- |
//! | `SendReduction(l)` | a gather of level l's sent boxes, one download | `SentReduction` |
//! | `ReceivedReduction(l)` | one upload of the receive buffer, a scatter into level l | `ReceivedReduction` |
//! | `SendMultipoles` | per level a gather of this rank's boxes of the replicated top and the exchange's sent boxes, one download for all | `SentMultipoles` |
//! | `ReceivedTop` | one upload of the held boxes (packed on the host from the gathered buffer), a scatter per level | `TopMultipoles` |
//! | `ReceivedMultipoles(l)` | one upload of the receive buffer, a scatter into level l | `ReceivedMultipoles` |
//! | `SendGlobalLocals(l)` | a gather of the window's sent locals, one download | `SentLocals` |
//! | `ReceivedGlobalLocals(l)` | one upload of the receive buffer, a scatter into the window | `ReceivedLocals` |
//!
//! A level with nothing to move does nothing. Each exchange moves exactly its values
//! (`HelmholtzReport::exchange_values`, the oracle of `tests/helmholtz_device.rs`' transfer
//! check). Transfers are copies and the kernels' inputs and orders are those of the per-call
//! regions, so the output is that of the device path before CH7.8 bit for bit (A/B on the CPU
//! runtime and CUDA, docs/helmholtz/tasks/group-b.md), and P ranks give the one-rank device FMM's
//! bits.
//!
//! # Device errors
//!
//! A device operation that fails keeps its error and every later device operation is skipped,
//! so every rank runs the stages to the end. The FMM agrees the error in one all-reduce after
//! the output's download: the rank that failed returns
//! `FmmError::Device` (as `HelmholtzFmmError::Build`), the others `HelmholtzFmmError::OtherRank`
//! (Laplace's decision 12 of Phase 4).
//! `HelmholtzFmm::inject_device_error` (doc-hidden) is the test hook.

use std::ops::Range;

use mpi::traits::Equivalence;
use tetraleaf_kernels::p2p::P2pLayout;
use tetraleaf_kernels::translate::TranslationScratch;
use tetraleaf_kernels::{Device, DeviceBuffer, DeviceSlice, DeviceSliceMut, KernelError, movement};
use tetraleaf_plan::operator::{
    FmmOperator, FmmSizes, HostData, L2l, L2p, M2l, M2m, M2p, P2l, P2m, P2p, UpwardPass,
};
use tetraleaf_plan::store::{LeafStore, LevelBuffers};

use super::operator::HelmholtzOperator;
use super::operator::buffers::SlotMap;
use crate::device::{Counters, DataKind, TrafficByData};
use crate::device_shared::Link;
use crate::fmm::{FmmError, OperatorKind, Placement};
use crate::operator::SimdScalar;
use crate::precision::{self, Width, cast as same_type};

mod diagonal;
mod exchange;
mod leaf;
mod matrix;
mod plane_wave;
mod rcr;
mod views;

use self::diagonal::DiagonalCall;
pub(crate) use self::exchange::ExchangeIndices;
use self::exchange::Exchanges;
use self::leaf::p2p_layout;
use self::matrix::MatrixCall;
use self::plane_wave::PlaneWaveCall;
use self::rcr::{RcrCall, RcrView, Translation};
pub(crate) use self::views::PlanArrays;
use self::views::{GroupedHost, Views};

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
    /// The transfers of the build by kind of data (Helmholtz CH7.8).
    pub build_traffic: TrafficByData,
    /// The transfers of the last evaluation by kind of data (Helmholtz CH7.8): with every kind
    /// on the device and on one rank, the local source store's values up and the target output
    /// down; on several ranks the exchanges' packed values besides; host-fallback level calls
    /// their regions.
    pub evaluation_traffic: TrafficByData,
    /// The level calls with work of the last evaluation that ran on the host operator, per kind
    /// in [`OperatorKind::ALL`] order (Helmholtz CH7.8; review 2026-12-16, B44): the kinds under
    /// `host_fallback`, the levels above the kernels' degrees, the M2L families the device does
    /// not take (Classes).
    pub host_calls: [u64; OperatorKind::ALL.len()],
    /// The last evaluation's S → F time inside the diagonal levels' M2L calls, between two syncs,
    /// under `HelmholtzTuning::device_kind_sync` (Helmholtz CH7.8; review 2026-12-16, A33: D10's φ
    /// step's share of a diagonal level call on the device); zero without it.
    pub diagonal_s2f: std::time::Duration,
}

/// The Helmholtz device operator as the FMM drives it, for any `T` of the FMM; only f64 has
/// one ([`driver`]).
pub(crate) trait HelmholtzDriver<T: SimdScalar>: FmmOperator<Value = T> + Send {
    /// The wrapped host operator.
    fn host(&self) -> &HelmholtzOperator<T>;
    /// Where `kind` runs.
    fn placement(&self, kind: OperatorKind) -> Placement;
    /// Allocates the device's stores once the evaluator exists, and uploads its copy of the
    /// target input after step 8 and the plan's views (Helmholtz CH7.2c, CH7.3d): `source_counts`
    /// the points of every leaf of the source store's numbering, of which the first
    /// `local_sources` are local (the ghost tail after them); the source store's coordinates
    /// follow with every evaluation. The multipoles and locals in the shapes of the evaluator's
    /// stores `multipoles` and `locals`, and the exchanges' packed columns of `exchanges`
    /// (Helmholtz CH7.8). No level call runs before it.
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
        shapes: [&Shape; 2],
        exchanges: &ExchangeIndices,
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
    /// The multipoles and the locals of `level` on the device, downloaded (for tests,
    /// `HelmholtzFmm::expansions`; two syncs); empty after a device error.
    fn expansions(&mut self, level: usize) -> (Vec<T>, Vec<T>);
    /// Waits for the device after a level call, under the measurement setting `kind_sync`
    /// (Helmholtz CH7.8), so that the host clock's kind timings are a breakdown; else nothing.
    fn sync(&mut self);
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

/// The two kinds of expansion the device holds (Helmholtz CH7.8).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Expansion {
    Multipoles,
    Locals,
}

impl Expansion {
    /// The data kind of a host-fallback call's transfers of this expansion.
    fn fallback(self) -> DataKind {
        match self {
            Self::Multipoles => DataKind::FallbackMultipoles,
            Self::Locals => DataKind::FallbackLocals,
        }
    }
}

/// The shape of one of the evaluator's level stores (Helmholtz CH7.8): per level the boxes it holds
/// (every box for the multipoles, the local window for the locals, CH8.1d) and the values per box.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Shape {
    windows: Vec<Range<usize>>,
    sizes: Vec<usize>,
}

impl Shape {
    /// The shape of `store`.
    pub(crate) fn of<T: Copy + Default>(store: &LevelBuffers<T>) -> Self {
        let levels = 0..store.nlevels();
        Self {
            windows: levels.clone().map(|level| store.boxes(level)).collect(),
            sizes: levels.map(|level| store.size(level)).collect(),
        }
    }

    /// The values of `level`.
    fn values(&self, level: usize) -> usize {
        self.windows[level].len() * self.sizes[level]
    }

    /// Zeroed host buffers of this shape: the layout of the evaluator's store.
    fn buffers(&self) -> LevelBuffers<f64> {
        LevelBuffers::windowed(&self.windows, &self.sizes)
    }
}

/// One kind of expansion on the device (Helmholtz CH7.8): a buffer per level, the evaluator's
/// store's layout of the level (box i of the window at `(i − window start) · size`).
struct Levels {
    buffers: Vec<DeviceBuffer<f64>>,
    shape: Shape,
}

impl Levels {
    /// Allocates the levels of `shape` on the device, zeroed.
    fn alloc(link: &mut Link, shape: &Shape) -> Result<Self, FmmError> {
        let mut buffers = Vec::with_capacity(shape.sizes.len());
        for level in 0..shape.sizes.len() {
            let values = shape.values(level).max(1);
            buffers.push(link.build(DataKind::Output, |d| d.alloc::<f64>(values))?);
        }
        Ok(Self {
            buffers,
            shape: shape.clone(),
        })
    }

    /// The values of `level`.
    fn slice(&self, level: usize) -> DeviceSlice<'_, f64> {
        self.buffers[level].slice(..self.shape.values(level))
    }

    /// The values of `level`, mutably.
    fn slice_mut(&mut self, level: usize) -> DeviceSliceMut<'_, f64> {
        let values = self.shape.values(level);
        self.buffers[level].slice_mut(..values)
    }

    /// The values of level `input` and, mutably, of level `output` (M2M's, L2L's), two levels.
    fn pair(
        &mut self,
        input: usize,
        output: usize,
    ) -> (DeviceSlice<'_, f64>, DeviceSliceMut<'_, f64>) {
        assert_ne!(input, output, "two levels");
        let (nin, nout) = (self.shape.values(input), self.shape.values(output));
        let (low, high) = self.buffers.split_at_mut(input.max(output));
        let (a, b) = (&mut low[input.min(output)], &mut high[0]);
        if input < output {
            (a.slice(..nin), b.slice_mut(..nout))
        } else {
            (b.slice(..nin), a.slice_mut(..nout))
        }
    }

    /// Zeroes every level (one launch each).
    fn zero(&mut self, link: &mut Link) {
        for buffer in &mut self.buffers {
            link.run(DataKind::Output, |d| {
                movement::zero(d, buffer.as_slice_mut())
            });
        }
    }
}

/// The host copies of the expansions that host-fallback level calls work on (Helmholtz CH7.8),
/// in the evaluator's stores' layout: allocated at attach where some level call with work runs on
/// the host operator.
struct Mirror {
    multipoles: LevelBuffers<f64>,
    locals: LevelBuffers<f64>,
}

impl Mirror {
    fn of(&mut self, expansion: Expansion) -> &mut LevelBuffers<f64> {
        match expansion {
            Expansion::Multipoles => &mut self.multipoles,
            Expansion::Locals => &mut self.locals,
        }
    }
}

/// The value range of `leaves` in a store of `point_offsets` and `point_size`.
fn values_of(point_offsets: &[usize], point_size: usize, leaves: Range<usize>) -> Range<usize> {
    point_size * point_offsets[leaves.start]..point_size * point_offsets[leaves.end]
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
    /// The multipoles, every box of every level (Helmholtz CH7.8).
    multipoles: Levels,
    /// The locals, every level's local window (Helmholtz CH7.8).
    locals: Levels,
    /// The host copies of the expansions for host-fallback level calls, where one has work.
    expansions: Option<Mirror>,
    /// The exchanges' packed columns (Helmholtz CH7.8).
    exchanges: Exchanges,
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
    /// The diagonal level calls' S → F time since the evaluation's start, under `kind_sync`.
    diagonal_s2f: std::time::Duration,
    /// The transfers of the build by kind of data (Helmholtz CH7.8).
    build_traffic: TrafficByData,
    /// The transfers of the last evaluation by kind of data.
    evaluation_traffic: TrafficByData,
    /// The level calls with work run by the host operator since the evaluation's start, per kind
    /// (Helmholtz CH7.8; review 2026-12-16, B44).
    host_calls: [u64; OperatorKind::ALL.len()],
    /// A sync after every level call on the device (Helmholtz CH7.8, a measurement setting), so
    /// that the host clock's kind timings are a breakdown.
    kind_sync: bool,
    /// A diagonal level's other pairs on the host at every degree (the builder's test aid).
    diagonal_rcr_on_host: bool,
    /// The diagonal levels' sources to slots at attach (Helmholtz CHA.6e), grown once for the
    /// largest level and empty between level calls.
    diagonal_slots: SlotMap,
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
        kind_sync: bool,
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
                traffic: TrafficByData::default(),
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
            diagonal_s2f: std::time::Duration::ZERO,
            build_traffic: TrafficByData::default(),
            evaluation_traffic: TrafficByData::default(),
            host_calls: [0; OperatorKind::ALL.len()],
            kind_sync,
            diagonal_rcr_on_host,
            diagonal_slots: SlotMap::default(),
            inject: false,
        }
    }

    /// Runs a host-fallback call of a leaf-output kind on `leaves`: the region of the device
    /// target output into the mirror, `call` on the mirror's region (and the expansions'
    /// mirror, where one exists), the region back.
    fn on_output(
        &mut self,
        leaves: Range<usize>,
        call: impl FnOnce(&mut HelmholtzOperator<f64>, &mut LeafStore<f64>, Option<&mut Mirror>),
    ) {
        let stores = self.stores.as_mut().expect(ATTACHED);
        let size = stores.mirror.point_size();
        let values = values_of(stores.mirror.point_offsets(), size, leaves.clone());
        let data = DataKind::FallbackTargetOutput;
        if !values.is_empty() {
            let mut region = stores.mirror.range_mut(leaves.clone());
            let output = stores.target_output.slice(values.clone());
            self.link
                .run(data, |d| d.download(output, region.as_mut_slice()));
        }
        call(
            &mut self.host,
            &mut stores.mirror,
            stores.expansions.as_mut(),
        );
        if !values.is_empty() {
            let region = stores.mirror.range(leaves);
            let output = stores.target_output.slice_mut(values);
            self.link.run(data, |d| d.write(output, region.as_slice()));
        }
    }

    /// Starts a host-fallback level call of `kind` on `level` (Helmholtz CH7.8; Laplace's "Host
    /// fallback"): where the call has work (`work`, and the host does not skip it), counts it and
    /// downloads the regions `fetch` into the expansions' mirror, and returns true; the caller then
    /// runs the host operator on the mirror and [`finish_on_host`](Self::finish_on_host) uploads
    /// its output. False where the call has no work: the host operator runs on the batch as given
    /// and moves nothing.
    fn start_on_host(
        &mut self,
        kind: OperatorKind,
        level: usize,
        work: bool,
        fetch: &[(Expansion, usize)],
    ) -> bool {
        if !work || self.host.skips(kind, level, false) {
            return false;
        }
        self.host_calls[kind as usize] += 1;
        for &(expansion, l) in fetch {
            self.fetch(expansion, l);
        }
        true
    }

    /// Downloads `level` of `expansion` from the device into the expansions' mirror (one sync);
    /// nothing for a level without values.
    fn fetch(&mut self, expansion: Expansion, level: usize) {
        let stores = self.stores.as_mut().expect(ATTACHED);
        let mirror = stores
            .expansions
            .as_mut()
            .expect("the expansions' mirror where a level call with work runs on the host");
        let device = match expansion {
            Expansion::Multipoles => &stores.multipoles,
            Expansion::Locals => &stores.locals,
        };
        if device.shape.values(level) == 0 {
            return;
        }
        let mut host = mirror.of(expansion).level_mut(level);
        let values = device.slice(level);
        self.link.run(expansion.fallback(), |d| {
            d.download(values, host.as_mut_slice())
        });
    }

    /// Ends a host-fallback level call: uploads `level` of `expansion`, which the host operator
    /// added into, from the mirror.
    fn finish_on_host(&mut self, expansion: Expansion, level: usize) {
        let stores = self.stores.as_mut().expect(ATTACHED);
        let mirror = stores.expansions.as_mut().expect(ATTACHED);
        let device = match expansion {
            Expansion::Multipoles => &mut stores.multipoles,
            Expansion::Locals => &mut stores.locals,
        };
        if device.shape.values(level) == 0 {
            return;
        }
        let host = mirror.of(expansion).level(level);
        let values = device.slice_mut(level);
        self.link
            .run(expansion.fallback(), |d| d.write(values, host.as_slice()));
    }

    /// The host operator and the expansions' mirror, for a host-fallback level call that
    /// [`start_on_host`](Self::start_on_host) started.
    fn host_and_mirror(&mut self) -> (&mut HelmholtzOperator<f64>, &mut Mirror) {
        let stores = self.stores.as_mut().expect(ATTACHED);
        (&mut self.host, stores.expansions.as_mut().expect(ATTACHED))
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
    // Every level call reads and adds into the device's stores (Helmholtz CH7.8). A call the device
    // does not take runs the host operator: on the expansions' mirror, its inputs and output region
    // downloaded before and its output uploaded after, where it has work (Laplace's "Host
    // fallback"); else on the batch as given, which moves nothing.
    fn p2m(&mut self, batch: P2m<'_, f64>) {
        let level = batch.level;
        if self.p2m_on_device(level) {
            return;
        }
        let fetch = [(Expansion::Multipoles, level)];
        if !self.start_on_host(OperatorKind::P2m, level, !batch.leaves.is_empty(), &fetch) {
            self.host.p2m(batch);
            return;
        }
        let (host, mirror) = self.host_and_mirror();
        host.p2m(P2m {
            multipoles: mirror.multipoles.level_mut(level),
            ..batch
        });
        self.finish_on_host(Expansion::Multipoles, level);
    }

    fn m2m(&mut self, batch: M2m<'_, f64>) {
        let level = batch.level;
        let pass = match batch.pass {
            UpwardPass::Local => 0,
            UpwardPass::Global => 1,
        };
        if self.translate_on_device(Translation::M2m, level, pass) {
            return;
        }
        let fetch = [
            (Expansion::Multipoles, level),
            (Expansion::Multipoles, level + 1),
        ];
        if !self.start_on_host(OperatorKind::M2m, level, !batch.children.is_empty(), &fetch) {
            self.host.m2m(batch);
            return;
        }
        let (host, mirror) = self.host_and_mirror();
        let (multipoles, child_multipoles) = mirror.multipoles.parent_child_mut(level);
        host.m2m(M2m {
            multipoles,
            child_multipoles,
            ..batch
        });
        self.finish_on_host(Expansion::Multipoles, level);
    }

    fn m2l(&mut self, batch: M2l<'_, f64>) {
        let level = batch.level;
        // A level the device does not take reaches the host operator (with a device backend the
        // diagonal form's source signatures are per rank: no collective there, Helmholtz CH7.4b).
        if self.translate_on_device(Translation::M2l, level, 0)
            || self.diagonal_on_device(level)
            || self.matrix_on_device(level)
            || self.plane_wave_on_device(level)
        {
            return;
        }
        let fetch = [(Expansion::Multipoles, level), (Expansion::Locals, level)];
        if !self.start_on_host(OperatorKind::M2l, level, !batch.pairs.is_empty(), &fetch) {
            self.host.m2l(batch);
            return;
        }
        let (host, mirror) = self.host_and_mirror();
        host.m2l(M2l {
            multipoles: mirror.multipoles.level(level),
            locals: mirror.locals.level_mut(level),
            ..batch
        });
        self.finish_on_host(Expansion::Locals, level);
    }

    fn p2l(&mut self, batch: P2l<'_, f64>) {
        let level = batch.level;
        debug_assert_eq!(
            batch.locals.first(),
            self.stores.as_ref().expect(ATTACHED).views.window_starts[level],
            "the P2L view re-based to the local window"
        );
        if self.p2l_on_device(level) {
            return;
        }
        let fetch = [(Expansion::Locals, level)];
        if !self.start_on_host(OperatorKind::P2l, level, !batch.x.is_empty(), &fetch) {
            self.host.p2l(batch);
            return;
        }
        let (host, mirror) = self.host_and_mirror();
        host.p2l(P2l {
            locals: mirror.locals.level_mut(level),
            ..batch
        });
        self.finish_on_host(Expansion::Locals, level);
    }

    fn l2l(&mut self, batch: L2l<'_, f64>) {
        let level = batch.level;
        if self.translate_on_device(Translation::L2l, level, 0) {
            return;
        }
        let fetch = [(Expansion::Locals, level - 1), (Expansion::Locals, level)];
        if !self.start_on_host(OperatorKind::L2l, level, !batch.parents.is_empty(), &fetch) {
            self.host.l2l(batch);
            return;
        }
        let (host, mirror) = self.host_and_mirror();
        let (locals, parent_locals) = mirror.locals.child_parent_mut(level - 1);
        host.l2l(L2l {
            parent_locals,
            locals,
            ..batch
        });
        self.finish_on_host(Expansion::Locals, level);
    }

    // The kinds that add into the target output, which lives on the device.
    fn l2p(&mut self, batch: L2p<'_, f64>) {
        let (level, leaves) = (batch.level, batch.leaves.clone());
        if self.l2p_on_device(level, leaves.clone()) {
            return;
        }
        let fetch = [(Expansion::Locals, level)];
        let work = !leaves.is_empty() && !batch.boxes.is_empty();
        let mirrored = self.start_on_host(OperatorKind::L2p, level, work, &fetch);
        self.on_output(leaves.clone(), |host, output, expansions| {
            let target_output = output.range_mut(leaves);
            match expansions.filter(|_| mirrored) {
                Some(mirror) => host.l2p(L2p {
                    locals: mirror.locals.level(level),
                    target_output,
                    ..batch
                }),
                None => host.l2p(L2p {
                    target_output,
                    ..batch
                }),
            }
        });
    }

    fn m2p(&mut self, batch: M2p<'_, f64>) {
        let (level, leaves) = (batch.level, batch.leaves.clone());
        if self.m2p_on_device(level, leaves.clone()) {
            return;
        }
        let work = !leaves.is_empty() && !batch.w.is_empty();
        let fetch = [(Expansion::Multipoles, level + 1)];
        let mirrored = work && self.start_on_host(OperatorKind::M2p, level, work, &fetch);
        self.on_output(leaves.clone(), |host, output, expansions| {
            let target_output = output.range_mut(leaves);
            match expansions.filter(|_| mirrored) {
                Some(mirror) => host.m2p(M2p {
                    multipoles: mirror.multipoles.level(level + 1),
                    target_output,
                    ..batch
                }),
                None => host.m2p(M2p {
                    target_output,
                    ..batch
                }),
            }
        });
    }

    fn p2p(&mut self, batch: P2p<'_, f64>) {
        let leaves = batch.leaves.clone();
        if self.placement(OperatorKind::P2p) == Placement::Device {
            // The plan's near view of the level, on the device since the build.
            self.p2p_on_device(batch.level, leaves);
            return;
        }
        if !leaves.is_empty() && !batch.near.is_empty() {
            self.host_calls[OperatorKind::P2p as usize] += 1;
        }
        self.on_output(leaves.clone(), |host, output, _| {
            host.p2p(P2p {
                target_output: output.range_mut(leaves),
                ..batch
            });
        });
    }

    fn host_data(&mut self, data: HostData<'_, f64>) {
        match data {
            HostData::Reset => {
                let stores = self.stores.as_mut().expect(ATTACHED);
                let output = stores.target_output.as_slice_mut();
                self.link
                    .run(DataKind::Output, |d| movement::zero(d, output));
                stores.multipoles.zero(&mut self.link);
                stores.locals.zero(&mut self.link);
            }
            HostData::ReceivedSources { leaves, sources } => {
                let stores = self.stores.as_mut().expect(ATTACHED);
                let size = sources.point_size();
                let values = values_of(&stores.source_offsets, size, leaves.clone());
                if !values.is_empty() {
                    let ghosts = sources.range(leaves);
                    let slice = stores.sources.slice_mut(values);
                    self.link.run(DataKind::GhostSources, |d| {
                        d.write(slice, ghosts.as_slice())
                    });
                }
            }
            // The source exchange reads the host's source store, which the FMM keeps current.
            HostData::SendSources { .. } => {}
            // The expansions live on the device (Helmholtz CH7.8): each exchange's sent boxes are
            // gathered there and written into the host store it reads, its received boxes
            // scattered there from its receive buffer (module documentation, "Several ranks").
            HostData::SendReduction {
                level, multipoles, ..
            } => {
                let stores = self.stores.as_mut().expect(ATTACHED);
                stores.exchanges.reduction_send.send(
                    &mut self.link,
                    &stores.multipoles,
                    level,
                    multipoles,
                    DataKind::SentReduction,
                );
            }
            HostData::ReceivedReduction {
                level, exchange, ..
            } => {
                let stores = self.stores.as_mut().expect(ATTACHED);
                stores.exchanges.reduction_receive.receive(
                    &mut self.link,
                    &mut stores.multipoles,
                    level,
                    exchange.receive_buffer(level),
                    DataKind::ReceivedReduction,
                );
            }
            HostData::SendMultipoles { multipoles, .. } => {
                let stores = self.stores.as_mut().expect(ATTACHED);
                stores
                    .exchanges
                    .send_multipoles(&mut self.link, &stores.multipoles, multipoles);
            }
            HostData::ReceivedTop { top, .. } => {
                let stores = self.stores.as_mut().expect(ATTACHED);
                stores.exchanges.receive_top(
                    &mut self.link,
                    &mut stores.multipoles,
                    top.gathered(),
                );
            }
            HostData::ReceivedMultipoles {
                level, exchange, ..
            } => {
                let stores = self.stores.as_mut().expect(ATTACHED);
                stores.exchanges.received.receive(
                    &mut self.link,
                    &mut stores.multipoles,
                    level,
                    exchange.receive_buffer(level),
                    DataKind::ReceivedMultipoles,
                );
            }
            HostData::SendGlobalLocals { level, locals, .. } => {
                let stores = self.stores.as_mut().expect(ATTACHED);
                stores.exchanges.locals_send.send(
                    &mut self.link,
                    &stores.locals,
                    level,
                    locals,
                    DataKind::SentLocals,
                );
            }
            HostData::ReceivedGlobalLocals {
                level, exchange, ..
            } => {
                let stores = self.stores.as_mut().expect(ATTACHED);
                stores.exchanges.locals_receive.receive(
                    &mut self.link,
                    &mut stores.locals,
                    level,
                    exchange.receive_buffer(level),
                    DataKind::ReceivedLocals,
                );
            }
        }
    }
}

impl HelmholtzDevice {
    /// The translations' tables and views on the device (Helmholtz CH7.1b; module documentation,
    /// "The translations on the device"), per level and kind.
    fn upload_translations(&mut self, views: &PlanArrays) -> Result<Translations, FmmError> {
        let nlevels = views.boxes.len();
        // The diagonal levels' slot map, once for the largest level (a level's sources are boxes).
        let largest = views.boxes.iter().map(Vec::len).max().unwrap_or(0);
        self.diagonal_slots.reserve(largest, largest);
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
            Some(self.link.build(DataKind::Output, |d| {
                TranslationScratch::split(d, gathered, products)
            })?)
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
}

impl HelmholtzDevice {
    /// Whether some level call with work that reads or writes the expansions runs on the host
    /// operator (Helmholtz CH7.8), so that the expansions' mirror is needed: a kind under
    /// `host_fallback`, a leaf call above the kernels' degree, a translation or an M2L family the
    /// device does not take, a diagonal level's other pairs on the host. The conditions of the
    /// level calls' own choices (`p2m_on_device`, `translate_on_device`, …), at attach.
    fn host_level_calls(&self, views: &PlanArrays, translations: &Translations) -> bool {
        let nlevels = views.near.len();
        let leaf = |kind: OperatorKind, p: usize| self.leaf_on_device(kind, p);
        (0..nlevels).any(|level| {
            let work =
                |kind: OperatorKind, empty: bool| !empty && !self.host.skips(kind, level, false);
            let p = self.host.leaf_degree(level);
            let p2m = work(OperatorKind::P2m, views.p2m[level].1.is_empty())
                && !leaf(OperatorKind::P2m, p);
            let p2l =
                work(OperatorKind::P2l, views.x[level].1.is_empty()) && !leaf(OperatorKind::P2l, p);
            let l2p = work(OperatorKind::L2p, views.l2p[level].1.is_empty())
                && !leaf(OperatorKind::L2p, p);
            // A non-empty W list names boxes of level + 1, which then exists.
            let m2p = work(OperatorKind::M2p, views.w[level].1.is_empty())
                && !leaf(OperatorKind::M2p, self.host.leaf_degree(level + 1));
            let [local, global] = &views.m2m[level];
            let m2m = work(OperatorKind::M2m, local.is_empty() && global.is_empty())
                && translations.m2m[level].is_none();
            let l2l = work(OperatorKind::L2l, views.l2l[level].is_empty())
                && translations.l2l[level].is_none();
            let m2l = work(OperatorKind::M2l, views.v[level].is_empty())
                && translations.m2l[level].is_none()
                && translations.diagonal[level].is_none()
                && translations.matrix[level].is_none()
                && translations.plane_wave[level].is_none();
            let diagonal_host = translations.diagonal[level]
                .as_ref()
                .is_some_and(|call| call.host_rcr.is_some());
            p2m || p2l || l2p || m2p || m2m || l2l || m2l || diagonal_host
        })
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
        shapes: [&Shape; 2],
        exchanges: &ExchangeIndices,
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
        let sources = self.link.build(DataKind::Charges, |d| d.alloc(nsources))?;
        let target_output = self
            .link
            .build(DataKind::Output, |d| d.alloc(output_size * npoints))?;
        let target_input = self
            .link
            .build(DataKind::Points, |d| d.upload(input.as_slice()))?;
        // The expansions on the device, in the evaluator's stores' layout (Helmholtz CH7.8).
        let [multipole_shape, local_shape] = shapes;
        let nlevels = views.near.len();
        assert!(
            multipole_shape.sizes.len() == nlevels
                && local_shape.sizes.len() == nlevels
                && (0..nlevels).all(|l| multipole_shape.windows[l] == (0..views.boxes[l].len())
                    && local_shape.windows[l] == views.windows[l]),
            "the evaluator's stores: every box's multipoles, the local windows' locals"
        );
        let multipoles = Levels::alloc(&mut self.link, multipole_shape)?;
        let locals = Levels::alloc(&mut self.link, local_shape)?;
        let exchanges = Exchanges::new(&mut self.link, exchanges, multipole_shape, local_shape)?;
        let translations = self.upload_translations(views)?;
        // The host's store of source signatures only for the diagonal levels it still runs (the
        // roadmap's CH7.4b Also).
        if self.placement(OperatorKind::M2l) == Placement::Device {
            let device_levels: Vec<bool> =
                translations.diagonal.iter().map(Option::is_some).collect();
            self.host
                .size_host_signatures(|level| !device_levels.get(level).copied().unwrap_or(false));
        }
        // The expansions' mirror where some level call with work runs on the host operator.
        let expansions = self.host_level_calls(views, &translations).then(|| Mirror {
            multipoles: multipole_shape.buffers(),
            locals: local_shape.buffers(),
        });
        let views = self.upload_views(views, source_counts, &target_counts)?;
        self.stores = Some(Stores {
            sources,
            source_offsets,
            local_sources,
            target_input,
            target_output,
            mirror,
            multipoles,
            locals,
            expansions,
            exchanges,
            views,
            translations,
        });
        self.build = counters_between(self.opened, self.link.device.counters());
        self.build_traffic = std::mem::take(&mut self.link.traffic);
        Ok(())
    }

    fn begin_evaluation(&mut self, values: Vec<f64>) {
        self.start = self.link.device.counters();
        self.link.traffic = TrafficByData::default();
        self.host_calls = [0; OperatorKind::ALL.len()];
        self.diagonal_s2f = std::time::Duration::ZERO;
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
            self.link
                .run(DataKind::Charges, |d| d.write_owned(slice, values));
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
        self.link
            .run(DataKind::Output, |d| d.download(output, all.as_mut_slice()));
        self.evaluation = counters_between(self.start, self.link.device.counters());
        self.evaluation_traffic = self.link.traffic;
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
            build_traffic: self.build_traffic,
            evaluation_traffic: self.evaluation_traffic,
            host_calls: self.host_calls,
            diagonal_s2f: self.diagonal_s2f,
        }
    }

    fn inject_error(&mut self) {
        self.inject = true;
    }

    fn expansions(&mut self, level: usize) -> (Vec<f64>, Vec<f64>) {
        let stores = self.stores.as_ref().expect(ATTACHED);
        let mut out = [Vec::new(), Vec::new()];
        for (values, device) in out.iter_mut().zip([&stores.multipoles, &stores.locals]) {
            *values = vec![0.0; device.shape.values(level)];
            if !values.is_empty() {
                let slice = device.slice(level);
                self.link.run(DataKind::Output, |d| {
                    d.download(slice, values.as_mut_slice())
                });
            }
        }
        let [multipoles, locals] = out;
        (multipoles, locals)
    }

    fn sync(&mut self) {
        if self.kind_sync {
            self.link.run(DataKind::Output, |d| d.sync());
        }
    }
}

/// Whether `T` is f64, the one precision of the Helmholtz device path.
pub(crate) fn is_f64<T: 'static>() -> bool {
    precision::of::<T>() == Width::F64
}

/// The device operator of `host` on `device` for an FMM of `T`, which the build has checked
/// to be f64, with the kinds of `host_fallback` on the host (and a diagonal level's other pairs
/// there with `diagonal_rcr_on_host`), a sync after each level call under `kind_sync` (a
/// measurement setting, Helmholtz CH7.8); its stores come with [`HelmholtzDriver::attach`].
///
/// # Panics
///
/// If `T` is not f64.
pub(crate) fn driver<T>(
    host: HelmholtzOperator<T>,
    device: Device,
    host_fallback: &[OperatorKind],
    diagonal_rcr_on_host: bool,
    kind_sync: bool,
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
        kind_sync,
    ));
    same_type(boxed)
}
