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
//! gives the host FMM's bits. P2P (Helmholtz CH7.2c) and the leaf operators P2M, L2P, M2P and
//! P2L (CH7.3d) run on the device, M2M, M2L and L2L on the host
//! ([`HelmholtzFmm::placement`](super::fmm::HelmholtzFmm::placement));
//! [`HelmholtzFmmBuilder::host_fallback`](super::fmm::HelmholtzFmmBuilder::host_fallback) puts any
//! of the five on the host, and with all five there the output is the host FMM's bit for bit.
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
//! # Residency
//!
//! | Data | On the device | Uploaded | Downloaded |
//! | --- | --- | --- | --- |
//! | source store | every leaf of the numbering, the `LeafStore` layout (CONVENTIONS §3.13, §3.15) | the local leaves every evaluation (coordinates and strengths); on several ranks the ghost tail at `HostData::ReceivedSources` | never |
//! | target input | the `LeafStore` layout | once at build | never |
//! | views | per level the near, P2M, P2L, M2P and L2P views (`IndexView`), every box's index (`BoxCoordinates`), the leaves' levels and indices (`LeafCoordinates`), the source and target point offsets (`PointOffsets`) | once at build | never |
//! | target output | the `LeafStore` layout | by host-fallback calls of L2P, M2P and P2P | once per evaluation, and by host-fallback calls |
//! | multipoles, locals | the evaluator's host stores; one device buffer for the region of a call (the largest of a level's multipoles and a window's locals) | by each leaf call on the device, its region | by P2M and P2L on the device, their region |
//!
//! The multipoles and locals stay in the evaluator's host stores (CH7.3's decision, its plan
//! `docs/helmholtz/tasks/CH7.3a.md`): each leaf call on the device uploads the region it reads or
//! adds into and P2M and P2L download what they added, so M2M, M2L and L2L run on the host stores
//! and on several ranks every exchange but the sources' runs on them as it does without a
//! device (`host_data` lists each event and why it moves nothing); the source exchange's ghost
//! tail is uploaded when it arrives. Making the expansions resident on the device, and
//! mirroring the exchanges, is CH7.1's (the roadmap), when M2M and L2L move. Every M2L call
//! reaches the host operator, with no early return here: a level with the diagonal form's source
//! signatures per node is a collective over the node there (Helmholtz CH8.0c2a).
//!
//! A host-fallback call of L2P, M2P or P2P downloads its leaves' region of the device target
//! output into a host mirror (one sync), runs the host operator on the mirror, and uploads the
//! region; a call whose leaves hold no target value moves nothing. After the evaluator's stages
//! the device operator downloads the whole target output into the mirror, and the FMM's output
//! pass reads it there: the host output pass, unchanged.
//!
//! An upload of a region copies it (`Device::write`), an allocation inside the level call that
//! the crate's rules otherwise forbid: the host-fallback calls and the expansions' regions are
//! the transitional path, which resident expansions (CH7.1) and the device kernels replace. With
//! [`Backend::Cpu`](crate::fmm::Backend::Cpu) the FMM keeps its rayon pool, unlike Laplace's
//! device path, since M2M, M2L and L2L run on the host: the CPU runtime and the pool then share
//! the cores.
//!
//! **Per evaluation** (the default placement): one upload of the local source store (its
//! coordinates and strengths), the zeroing launch, one download of the target output, and per
//! level with work one upload, one launch and one download for each of P2M and P2L, one upload
//! and one launch for each of L2P and M2P, one P2P launch; on several ranks one upload of the
//! ghost tail. One sync per download. A kind on the host fallback instead moves, for L2P, M2P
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
use tetraleaf_kernels::helmholtz_leaf::{
    HELMHOLTZ_LEAF_MAX_DEGREE, HelmholtzL2pInputs, HelmholtzLeafKind, HelmholtzLeafLevel,
    HelmholtzM2pInputs, HelmholtzP2lInputs, HelmholtzP2mInputs, default_layout_for, helmholtz_l2p,
    helmholtz_m2p, helmholtz_p2l, helmholtz_p2m,
};
use tetraleaf_kernels::helmholtz_p2p::{HelmholtzP2pInputs, HelmholtzP2pKind, helmholtz_p2p};
use tetraleaf_kernels::leaf::LeafLayout;
use tetraleaf_kernels::p2p::P2pLayout;
use tetraleaf_kernels::view::{BoxCoordinates, IndexView, LeafCoordinates, PointOffsets};
use tetraleaf_kernels::{
    BackendKind, Device, DeviceBuffer, KernelError, Precision, SourceKind, movement,
};
use tetraleaf_math::Complex;
use tetraleaf_octree::morton;
use tetraleaf_plan::lists::Csr;
use tetraleaf_plan::operator::{
    FmmOperator, FmmSizes, HostData, L2l, L2p, M2l, M2m, M2p, P2l, P2m, P2p,
};
use tetraleaf_plan::plan::Plan;
use tetraleaf_plan::store::LeafStore;
use tetraleaf_ref::helmholtz::Level;

use super::WavenumberKind;
use super::operator::HelmholtzOperator;
use crate::device::Counters;
use crate::fmm::{FmmError, OperatorKind, Placement};
use crate::operator::{SimdScalar, SourceType};

/// The transfers, launches and syncs of the Helmholtz device operator: of its build and of
/// the last evaluation.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct HelmholtzDeviceCounters {
    /// Everything from opening the device to the end of the build.
    pub build: Counters,
    /// Everything from the local source store's upload (before the evaluator's `reset`) to
    /// the output's download of the last evaluation.
    pub evaluation: Counters,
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
/// (Helmholtz CH7.2c) and the leaf operators (CH7.3d).
const ON_DEVICE: [OperatorKind; 5] = [
    OperatorKind::P2m,
    OperatorKind::P2l,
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
    /// (Helmholtz CH7.3d): the largest of a level's multipoles and a local window's locals.
    expansions: DeviceBuffer<f64>,
    views: Views,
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
    inject: bool,
}

impl HelmholtzDevice {
    /// The device operator of `host` on `device`, P2P, P2M, L2P, M2P and P2L on the device
    /// unless `host_fallback` names them, its stores not yet allocated.
    fn new(host: HelmholtzOperator<f64>, device: Device, host_fallback: &[OperatorKind]) -> Self {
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

    fn m2m(&mut self, batch: M2m<'_, f64>) {
        self.host.m2m(batch);
    }

    fn m2l(&mut self, batch: M2l<'_, f64>) {
        // No early return: a level with source signatures per node is a collective there.
        self.host.m2l(batch);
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

    fn l2l(&mut self, batch: L2l<'_, f64>) {
        self.host.l2l(batch);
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
            // The expansions live in the evaluator's host stores (CH7.3's decision): every
            // exchange of multipoles or locals runs on them unchanged, and each device call
            // uploads the region it reads or adds into from them (module documentation,
            // "Residency"). A kind that keeps expansions on the device decides each event
            // anew: the assigned `Global` locals (`SendGlobalLocals`, `ReceivedGlobalLocals`)
            // are the default since Helmholtz CH8.6b (review 2026-12-14, C18).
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
        // The largest region a leaf call moves: a level's multipoles (P2M; M2P's of the next
        // level) or a local window's locals (P2L, L2P).
        let regions = (0..views.near.len()).map(|level| {
            let multipoles = views.boxes[level].len() * self.host.multipole_size(level);
            let locals = views.windows[level].len() * self.host.local_size(level);
            multipoles.max(locals)
        });
        let nexpansions = regions.max().unwrap_or(0);
        let expansions = self.link.build(|d| d.alloc(nexpansions))?;
        let views = self.upload_views(views, source_counts, &target_counts)?;
        self.stores = Some(Stores {
            sources,
            source_offsets,
            local_sources,
            target_input,
            target_output,
            mirror,
            expansions,
            views,
        });
        self.build = counters_between(self.opened, self.link.device.counters());
        Ok(())
    }

    fn begin_evaluation(&mut self, values: Vec<f64>) {
        self.start = self.link.device.counters();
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
/// to be f64, with the kinds of `host_fallback` on the host; its stores come with
/// [`HelmholtzDriver::attach`].
///
/// # Panics
///
/// If `T` is not f64.
pub(crate) fn driver<T>(
    host: HelmholtzOperator<T>,
    device: Device,
    host_fallback: &[OperatorKind],
) -> Box<dyn HelmholtzDriver<T>>
where
    T: SimdScalar + Equivalence + Default + 'static,
{
    assert!(is_f64::<T>(), "the Helmholtz device path is f64 only");
    let host: HelmholtzOperator<f64> = same_type(host);
    let boxed: Box<dyn HelmholtzDriver<f64>> =
        Box::new(HelmholtzDevice::new(host, device, host_fallback));
    same_type(boxed)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The leaf kernels' degrees: to `HELMHOLTZ_LEAF_MAX_DEGREE` on the device, above it the host
    /// operator (module documentation, "The leaf operators on the device").
    #[test]
    fn the_largest_leaf_degree_on_the_device() {
        assert!(within_leaf_degrees(0));
        assert!(within_leaf_degrees(HELMHOLTZ_LEAF_MAX_DEGREE));
        assert!(!within_leaf_degrees(HELMHOLTZ_LEAF_MAX_DEGREE + 1));
    }
}
