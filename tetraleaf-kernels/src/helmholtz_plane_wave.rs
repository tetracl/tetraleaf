//! The exponential (plane-wave) M2L of the Helmholtz family on the device (Helmholtz CH7.5d1;
//! CONVENTIONS §3.14, "Merge and shift", and §3.15, "Exponential M2L";
//! docs/design/helmholtz-fmm-proposal.md §5.3 and §6.5, "Exponential M2L"): the steps of
//! `tetraleaf_tables::helmholtz::plane_wave` on one level's tables as kernels, one launch per
//! step and level call, on CH7.5a's lists ([`PlaneWaveLists`]).
//!
//! # What a level call computes
//!
//! As CH7.5a's [`plane_wave`](crate::plane_wave) module (its "What a level call computes"),
//! with the Helmholtz level's conversions in place of Laplace's:
//!
//! | Step | Items | Each item computes | Host function it restates |
//! | --- | --- | --- | --- |
//! | [`outgoing`] | (source i, frame f) | the multipole of column `sources[i]` rotated into frame f, then per λ node its modes and its up and down waves, into wave blocks 6 i + 2 f and 6 i + 2 f + 1 | `rotate_multipole`, `outgoing_modes`, `waves_from_modes` |
//! | [`merge`] | accumulator a | Σ over its entries in order of wave × source shift, from zero | `shift_add` |
//! | [`gather`] | incoming block g | the sum of its accumulators in order, from zero, times its child shift | `merge::add`, `merge::shift` |
//! | [`local`] | target t | per frame with an incoming block: the frame's local from zero, of the up block's sums and then the down block's, node by node; rotated back and added to column t of the locals | `sums_from_waves`, `add_local_from_sums`, `add_local_from_frame` |
//!
//! A wave block holds 2W values, the W real parts and then the W imaginary parts, W = Σₖ Nₖ
//! (every wave value complex, none halved: the module documentation of
//! `tetraleaf_tables::helmholtz::plane_wave::pair`). The tables are one level's
//! ([`HelmholtzPlaneWaveArrays`], the accessors of `PlaneWaveLevel` and `MergeLevel`): the λ
//! nodes, cos mαⱼ and sin mαⱼ, the outgoing and incoming factors, the two frames' rotation
//! blocks and the source and child shifts.
//!
//! # Storage
//!
//! A multipole column holds `planes` planes (1 or 2; 1 on Yukawa) of (p + 1)² coefficients,
//! the real plane first; a local column holds the level's local planes (2, or 1 on Yukawa's
//! real path) of (p + 1)². Columns are the caller's: with m vectors per box, column b m + v is
//! vector v of box b, so vector v of a launch over every vector's columns is the one-vector
//! launch's bit for bit.
//!
//! # Arithmetic and order
//!
//! Every output value has one owner, and every chain runs in the order of the host function
//! it restates, with each term an explicit `fma` (CONVENTIONS §3.13, "Device kernels"): the
//! frame rotations' rows j ascending from zero; a mode's even and odd chains over n ascending
//! (the real part re · x_r then −im · x_i, the imaginary part re · x_i then im · x_r), combined
//! as their sum (up) and difference (down); a wave value's orders ascending, A cos then B sin;
//! a sum's values ascending; a local slot's nodes ascending, the up block's before the down
//! block's; the rotation back's rows i ascending from zero, then added. The host rounds every
//! product and sum apart, so the kernels agree with the host's steps to rounding (each value
//! within 4 L u A, docs/helmholtz/tasks/CH7.5d1.md) and with a host `mul_add` replica of their
//! order bit for bit (`tests/kernels/translate/helmholtz_plane_wave.rs`). Merge and gather are
//! CH7.5a's kernels' arithmetic, restated here on blocks of 2W.
//!
//! No atomics: an accumulator, an incoming block and a local column are written by one cube
//! only, and the local columns of one launch are distinct (checked at the plan's build).
//!
//! # Layout ([`HelmholtzPlaneWaveLayout`])
//!
//! One cube of U units per item, the units striding over its outputs; [`outgoing`] stages the
//! rotated multipole and one node's modes, [`local`] the frame's local and one node's sums, in
//! shared memory with `sync_cube` between their steps. The degree p is a run-time scalar; the
//! shared memory is sized by the capacity P, the smallest of [`CAPACITIES`] at or above p
//! (comptime): 2 (P + 1)² + 8 (P + 1) values, a degree whose capacity exceeds the device's
//! shared memory refused ([`helmholtz_plane_wave_max_degree`]). GPU layouts only (CH7.5f's
//! note): on the CPU runtime one unit per cube, for correctness (a multi-unit cube's
//! `sync_cube` spins there). f64 only (f32 refused; CH7.7).
//!
//! # Launch
//!
//! [`HelmholtzPlaneWaveTables::upload`] uploads one level's tables once;
//! [`HelmholtzPlaneWavePlan::new`] validates a level call's lists and uploads them;
//! [`HelmholtzPlaneWaveScratch::new`] (or [`covering`](HelmholtzPlaneWaveScratch::covering))
//! allocates the waves, the accumulators and the incoming blocks. A step launches nothing
//! without items and allocates nothing.

use std::fmt;

use cubecl::prelude::*;

use crate::buffer::{DeviceBuffer, DeviceFloat, DeviceSlice, DeviceSliceMut, IndexBuffer};
use crate::device::{BackendKind, Device, DeviceInfo, Precision};
use crate::error::KernelError;
use crate::p2p::cube_grid;
use crate::plane_wave::{CHILDREN, DIRECTIONS, NO_BLOCK, PlaneWaveLists, blocks_len};

/// The comptime capacities: the degrees P whose (P + 1)² coefficients the staged multipole and
/// local hold. A call at degree p compiles the smallest at or above p.
pub const CAPACITIES: [usize; 5] = [7, 15, 23, 35, 47];

/// The default units per cube on a GPU.
pub const GPU_UNITS: u32 = 128;

/// One λ node of a level: `tetraleaf_tables::helmholtz::plane_wave::NodeBlock`, field for field.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub struct HelmholtzPlaneWaveNode {
    /// Its first value among the W complex wave values of a direction.
    pub start: usize,
    /// Its values, Nₖ.
    pub len: usize,
    /// Its orders m = 0..`orders`, Fₖ' + 1.
    pub orders: usize,
    /// Its first order among all the nodes' orders.
    pub mode_start: usize,
    /// Its first value in the cos and sin tables: `orders` rows of `len`.
    pub trig: usize,
    /// Its first factor: for m = 0..`orders` the degrees n = m..=p.
    pub factor: usize,
}

/// The host arrays of one level's tables, in the storage of
/// `tetraleaf_tables::helmholtz::plane_wave::{PlaneWaveLevel, MergeLevel}` (their accessor of
/// the same name for each).
#[derive(Clone, Copy, Debug)]
pub struct HelmholtzPlaneWaveArrays<'a, T> {
    /// The degree p.
    pub p: usize,
    /// Whether the level is Yukawa's real path (one real multipole plane in, one real local
    /// plane out; `is_yukawa`).
    pub yukawa: bool,
    /// The λ nodes in order (`blocks`).
    pub nodes: &'a [HelmholtzPlaneWaveNode],
    /// cos mαⱼ per node, order and value (`cos_table`).
    pub cos: &'a [T],
    /// sin mαⱼ, as `cos` (`sin_table`).
    pub sin: &'a [T],
    /// The outgoing factors' real and imaginary parts (`outgoing_factors`).
    pub outgoing: [&'a [T]; 2],
    /// The incoming factors' real and imaginary parts (`incoming_factors`).
    pub incoming: [&'a [T]; 2],
    /// Oⁿ(Q) of frames 1 and 2, [`blocks_len`]`(p)` values each, row-major per degree
    /// (`frame_blocks`).
    pub frames: [&'a [T]; 2],
    /// The distinct source shifts, 2W values each, in index order (`source_shift_at`).
    pub source_shifts: &'a [T],
    /// The child shifts, 2W values each, that of direction d and child o at 8 d + o
    /// (`child_shift`).
    pub child_shifts: &'a [T],
}

/// One level's tables on the device, uploaded once: the arrays of
/// [`HelmholtzPlaneWaveArrays`], the λ nodes as six `u32` each.
#[derive(Debug)]
pub struct HelmholtzPlaneWaveTables<T: DeviceFloat> {
    p: usize,
    yukawa: bool,
    w: usize,
    nnodes: usize,
    source_shift_count: usize,
    nodes: IndexBuffer,
    cos: DeviceBuffer<T>,
    sin: DeviceBuffer<T>,
    outgoing_re: DeviceBuffer<T>,
    outgoing_im: DeviceBuffer<T>,
    incoming_re: DeviceBuffer<T>,
    incoming_im: DeviceBuffer<T>,
    frames: DeviceBuffer<T>,
    source_shifts: DeviceBuffer<T>,
    child_shifts: DeviceBuffer<T>,
}

/// The factors of a node with `orders` orders at degree p: Σ_{m < orders} (p + 1 − m).
const fn node_factors(p: usize, orders: usize) -> usize {
    orders * (2 * p + 3 - orders) / 2
}

impl<T: DeviceFloat> HelmholtzPlaneWaveTables<T> {
    /// Validates the arrays and uploads them (eleven uploads).
    ///
    /// # Errors
    ///
    /// As [`Device::upload`].
    ///
    /// # Panics
    ///
    /// If p exceeds the largest of [`CAPACITIES`], there is no node, the nodes are not
    /// contiguous or a node has no value or more than p + 1 orders, or an array does not have
    /// its length.
    pub fn upload(
        device: &mut Device,
        arrays: &HelmholtzPlaneWaveArrays<'_, T>,
    ) -> Result<Self, KernelError> {
        let p = arrays.p;
        let largest = CAPACITIES[CAPACITIES.len() - 1];
        assert!(
            p <= largest,
            "HelmholtzPlaneWaveTables: p = {p} exceeds {largest}"
        );
        assert!(
            !arrays.nodes.is_empty(),
            "HelmholtzPlaneWaveTables: no λ node"
        );
        let (mut w, mut orders, mut trig, mut factor) = (0, 0, 0, 0);
        let mut nodes = Vec::with_capacity(6 * arrays.nodes.len());
        for (k, node) in arrays.nodes.iter().enumerate() {
            assert!(
                node.start == w
                    && node.mode_start == orders
                    && node.trig == trig
                    && node.factor == factor,
                "HelmholtzPlaneWaveTables: node {k} is not contiguous with the nodes before it"
            );
            assert!(
                node.len > 0 && (1..=p + 1).contains(&node.orders),
                "HelmholtzPlaneWaveTables: node {k} has {} values and {} orders at p = {p}",
                node.len,
                node.orders
            );
            nodes.extend(
                [
                    node.start,
                    node.len,
                    node.orders,
                    node.mode_start,
                    node.trig,
                    node.factor,
                ]
                .map(|x| x as u32),
            );
            w += node.len;
            orders += node.orders;
            trig += node.orders * node.len;
            factor += node_factors(p, node.orders);
        }
        let check = |what: &str, len: usize, want: usize| {
            assert_eq!(
                len, want,
                "HelmholtzPlaneWaveTables: {what} has {len} values, not {want}"
            );
        };
        check("cos", arrays.cos.len(), trig);
        check("sin", arrays.sin.len(), trig);
        for (what, a) in [
            ("the outgoing factors' real parts", arrays.outgoing[0]),
            ("the outgoing factors' imaginary parts", arrays.outgoing[1]),
            ("the incoming factors' real parts", arrays.incoming[0]),
            ("the incoming factors' imaginary parts", arrays.incoming[1]),
        ] {
            check(what, a.len(), factor);
        }
        check("frame 1", arrays.frames[0].len(), blocks_len(p));
        check("frame 2", arrays.frames[1].len(), blocks_len(p));
        assert!(
            !arrays.source_shifts.is_empty() && arrays.source_shifts.len().is_multiple_of(2 * w),
            "HelmholtzPlaneWaveTables: the source shifts are not whole blocks of 2W = {}",
            2 * w
        );
        check(
            "the child shifts",
            arrays.child_shifts.len(),
            DIRECTIONS * CHILDREN * 2 * w,
        );
        let frames: Vec<T> = arrays.frames.concat();
        Ok(Self {
            p,
            yukawa: arrays.yukawa,
            w,
            nnodes: arrays.nodes.len(),
            source_shift_count: arrays.source_shifts.len() / (2 * w),
            nodes: device.upload_indices(&nodes)?,
            cos: device.upload(arrays.cos)?,
            sin: device.upload(arrays.sin)?,
            outgoing_re: device.upload(arrays.outgoing[0])?,
            outgoing_im: device.upload(arrays.outgoing[1])?,
            incoming_re: device.upload(arrays.incoming[0])?,
            incoming_im: device.upload(arrays.incoming[1])?,
            frames: device.upload(&frames)?,
            source_shifts: device.upload(arrays.source_shifts)?,
            child_shifts: device.upload(arrays.child_shifts)?,
        })
    }

    /// The degree p.
    pub fn p(&self) -> usize {
        self.p
    }

    /// Whether the level is Yukawa's real path.
    pub fn is_yukawa(&self) -> bool {
        self.yukawa
    }

    /// The planes of a local column: 1 on Yukawa's real path, else 2.
    pub fn local_planes(&self) -> usize {
        if self.yukawa { 1 } else { 2 }
    }

    /// The values of a wave block, 2W.
    pub fn block_len(&self) -> usize {
        2 * self.w
    }

    /// The distinct source shifts.
    pub fn source_shift_count(&self) -> usize {
        self.source_shift_count
    }

    /// The bytes [`upload`](Self::upload) allocates for `arrays`, before the upload.
    pub fn bytes_of(arrays: &HelmholtzPlaneWaveArrays<'_, T>) -> u64 {
        Device::buffer_bytes::<u32>(6 * arrays.nodes.len())
            + [
                arrays.cos.len(),
                arrays.sin.len(),
                arrays.outgoing[0].len(),
                arrays.outgoing[1].len(),
                arrays.incoming[0].len(),
                arrays.incoming[1].len(),
                arrays.frames[0].len() + arrays.frames[1].len(),
                arrays.source_shifts.len(),
                arrays.child_shifts.len(),
            ]
            .into_iter()
            .map(Device::buffer_bytes::<T>)
            .sum::<u64>()
    }

    /// The bytes on the device.
    pub fn bytes(&self) -> u64 {
        Device::buffer_bytes::<u32>(self.nodes.len())
            + [
                &self.cos,
                &self.sin,
                &self.outgoing_re,
                &self.outgoing_im,
                &self.incoming_re,
                &self.incoming_im,
                &self.frames,
                &self.source_shifts,
                &self.child_shifts,
            ]
            .into_iter()
            .map(|b| Device::buffer_bytes::<T>(b.len()))
            .sum::<u64>()
    }
}

/// The layout of a launch (module documentation, "Layout").
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum HelmholtzPlaneWaveLayout {
    /// One cube of `units` units per item, striding over its outputs.
    Cube {
        /// Units per cube, at least 1.
        units: u32,
    },
}

impl HelmholtzPlaneWaveLayout {
    /// The default layout of a device: one unit on the CPU runtime, [`GPU_UNITS`] (at most the
    /// device's units per cube) on a GPU.
    pub fn default_for(info: &DeviceInfo) -> Self {
        match info.backend {
            BackendKind::Cpu => Self::Cube { units: 1 },
            BackendKind::Metal | BackendKind::Cuda => Self::Cube {
                units: GPU_UNITS.min(info.max_units_per_cube.max(1)),
            },
        }
    }

    /// Checks that the device can run the layout at degree p in `precision`.
    ///
    /// # Errors
    ///
    /// [`KernelError::UnsupportedLayout`] for a cube of no unit or of more units than the
    /// device allows, a degree above every capacity, or staging larger than the device's
    /// shared memory.
    pub fn check(
        self,
        info: &DeviceInfo,
        p: usize,
        precision: Precision,
    ) -> Result<(), KernelError> {
        let Self::Cube { units } = self;
        let refuse = |reason: String| {
            Err(KernelError::UnsupportedLayout {
                layout: self.to_string(),
                reason,
            })
        };
        if units == 0 {
            return refuse("no unit".into());
        }
        if units > info.max_units_per_cube {
            return refuse(format!(
                "{units} units per cube, the device allows {}",
                info.max_units_per_cube
            ));
        }
        let Some(cap) = capacity(p) else {
            return refuse(format!(
                "degree {p} above the largest capacity {}",
                CAPACITIES[CAPACITIES.len() - 1]
            ));
        };
        let shared = shared_bytes(cap, precision);
        if shared > info.max_shared_memory {
            return refuse(format!(
                "{shared} bytes of shared memory at degree {p} (capacity {cap}), the device has {}",
                info.max_shared_memory
            ));
        }
        Ok(())
    }
}

impl fmt::Display for HelmholtzPlaneWaveLayout {
    /// `cube (128 units)`.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let Self::Cube { units } = self;
        write!(f, "cube ({units} units)")
    }
}

/// The capacity of degree p: the smallest of [`CAPACITIES`] at or above p.
fn capacity(p: usize) -> Option<usize> {
    CAPACITIES.iter().copied().find(|&cap| cap >= p)
}

/// The shared memory of a cube at capacity `cap`: the outgoing step's two planes of
/// (cap + 1)² values and 8 (cap + 1) modes (the local step's 4 (cap + 1) sums fit in it).
fn shared_bytes(cap: usize, precision: Precision) -> usize {
    let bytes = match precision {
        Precision::F32 => 4,
        Precision::F64 => 8,
    };
    (2 * (cap + 1) * (cap + 1) + 8 * (cap + 1)) * bytes
}

/// The largest degree a device runs in f64: the largest capacity whose staging fits its shared
/// memory, or `None` if none does.
pub fn helmholtz_plane_wave_max_degree(info: &DeviceInfo) -> Option<usize> {
    CAPACITIES
        .iter()
        .copied()
        .filter(|&cap| shared_bytes(cap, Precision::F64) <= info.max_shared_memory)
        .max()
}

/// The lists of one level call on the device, validated: built once ([`new`](Self::new)).
#[derive(Debug)]
pub struct HelmholtzPlaneWavePlan {
    sources: IndexBuffer,
    merge_offsets: IndexBuffer,
    merge_entries: IndexBuffer,
    gather_shifts: IndexBuffer,
    gather_offsets: IndexBuffer,
    gather_entries: IndexBuffer,
    locals: IndexBuffer,
    incoming: IndexBuffer,
    planes: usize,
    nsources: usize,
    naccumulators: usize,
    nincoming: usize,
    nlocals: usize,
    sources_bound: usize,
    locals_bound: usize,
    /// The p, path, source shifts and block length of the tables the plan was validated
    /// against.
    p: usize,
    yukawa: bool,
    source_shifts: usize,
    block_len: usize,
}

/// Panics unless `offsets` are CSR offsets from 0 over `entries` entries.
fn check_csr(what: &str, offsets: &[u32], entries: usize) {
    assert!(
        offsets.first() == Some(&0),
        "HelmholtzPlaneWavePlan: the {what} offsets do not start at 0"
    );
    assert!(
        offsets.windows(2).all(|w| w[0] <= w[1]),
        "HelmholtzPlaneWavePlan: the {what} offsets decrease"
    );
    assert_eq!(
        *offsets.last().unwrap() as usize,
        entries,
        "HelmholtzPlaneWavePlan: the {what} offsets end at {}, not at the {entries} entries",
        offsets.last().unwrap()
    );
}

impl HelmholtzPlaneWavePlan {
    /// Validates `lists` against `tables` (multipole columns of `planes` planes, `sources_bound`
    /// of them; `locals_bound` local columns) and uploads them (eight uploads).
    ///
    /// # Errors
    ///
    /// As [`Device::upload`].
    ///
    /// # Panics
    ///
    /// If `planes` is not 1 or 2 (1 on Yukawa), an offset list is not CSR from 0 over its
    /// entries, an index lies outside what it indexes (a source column, a wave block, a shift,
    /// an accumulator, an incoming block or a local column), the local columns repeat, the
    /// incoming blocks are not six per local item, or a buffer of the call would exceed the
    /// 32-bit index range.
    pub fn new<T: DeviceFloat>(
        device: &mut Device,
        lists: &PlaneWaveLists<'_>,
        tables: &HelmholtzPlaneWaveTables<T>,
        planes: usize,
        sources_bound: usize,
        locals_bound: usize,
    ) -> Result<Self, KernelError> {
        assert!(
            if tables.yukawa {
                planes == 1
            } else {
                matches!(planes, 1 | 2)
            },
            "HelmholtzPlaneWavePlan: {planes} multipole planes"
        );
        let nsources = lists.sources.len();
        assert!(
            lists.sources.iter().all(|&s| (s as usize) < sources_bound),
            "HelmholtzPlaneWavePlan: a source column lies outside the {sources_bound} multipoles"
        );
        let naccumulators = lists.merge_offsets.len().saturating_sub(1);
        assert!(
            lists.merge_entries.len().is_multiple_of(2),
            "HelmholtzPlaneWavePlan: two values per merge entry"
        );
        check_csr("merge", lists.merge_offsets, lists.merge_entries.len() / 2);
        for entry in lists.merge_entries.as_chunks::<2>().0 {
            assert!(
                (entry[0] as usize) < DIRECTIONS * nsources,
                "HelmholtzPlaneWavePlan: wave block {} of {nsources} sources",
                entry[0]
            );
            assert!(
                (entry[1] as usize) < tables.source_shift_count,
                "HelmholtzPlaneWavePlan: source shift {} of {}",
                entry[1],
                tables.source_shift_count
            );
        }
        let nincoming = lists.gather_shifts.len();
        assert_eq!(
            lists.gather_offsets.len(),
            nincoming + 1,
            "HelmholtzPlaneWavePlan: G + 1 gather offsets"
        );
        check_csr("gather", lists.gather_offsets, lists.gather_entries.len());
        assert!(
            lists
                .gather_shifts
                .iter()
                .all(|&c| (c as usize) < DIRECTIONS * CHILDREN),
            "HelmholtzPlaneWavePlan: a child shift beyond the 48"
        );
        assert!(
            lists
                .gather_entries
                .iter()
                .all(|&a| (a as usize) < naccumulators),
            "HelmholtzPlaneWavePlan: an accumulator beyond the {naccumulators}"
        );
        let nlocals = lists.locals.len();
        assert_eq!(
            lists.incoming.len(),
            DIRECTIONS * nlocals,
            "HelmholtzPlaneWavePlan: six incoming blocks per local item"
        );
        assert!(
            lists
                .incoming
                .iter()
                .all(|&g| g == NO_BLOCK || (g as usize) < nincoming),
            "HelmholtzPlaneWavePlan: an incoming block beyond the {nincoming}"
        );
        assert!(
            lists.locals.iter().all(|&t| (t as usize) < locals_bound),
            "HelmholtzPlaneWavePlan: a local column lies outside the {locals_bound} locals"
        );
        let n = (tables.p + 1) * (tables.p + 1);
        let w = tables.block_len();
        for (what, values) in [
            ("multipoles", sources_bound * planes * n),
            ("locals", locals_bound * tables.local_planes() * n),
            ("waves", DIRECTIONS * nsources * w),
            ("accumulators", naccumulators * w),
            ("incoming blocks", nincoming * w),
            ("source shifts", tables.source_shift_count * w),
        ] {
            assert!(
                u32::try_from(values).is_ok(),
                "HelmholtzPlaneWavePlan: {values} values of {what} exceed the 32-bit index range"
            );
        }
        let mut columns = lists.locals.to_vec();
        columns.sort_unstable();
        assert!(
            columns.windows(2).all(|w| w[0] < w[1]),
            "HelmholtzPlaneWavePlan: a local column repeats"
        );
        Ok(Self {
            sources: device.upload_indices(lists.sources)?,
            merge_offsets: device.upload_indices(lists.merge_offsets)?,
            merge_entries: device.upload_indices(lists.merge_entries)?,
            gather_shifts: device.upload_indices(lists.gather_shifts)?,
            gather_offsets: device.upload_indices(lists.gather_offsets)?,
            gather_entries: device.upload_indices(lists.gather_entries)?,
            locals: device.upload_indices(lists.locals)?,
            incoming: device.upload_indices(lists.incoming)?,
            planes,
            nsources,
            naccumulators,
            nincoming,
            nlocals,
            sources_bound,
            locals_bound,
            p: tables.p,
            yukawa: tables.yukawa,
            source_shifts: tables.source_shift_count,
            block_len: w,
        })
    }

    /// The sources, each six wave blocks.
    pub fn sources(&self) -> usize {
        self.nsources
    }

    /// The accumulators, A.
    pub fn accumulators(&self) -> usize {
        self.naccumulators
    }

    /// The incoming blocks, G.
    pub fn incoming(&self) -> usize {
        self.nincoming
    }

    /// The local items.
    pub fn locals(&self) -> usize {
        self.nlocals
    }

    /// The bytes on the device.
    pub fn bytes(&self) -> u64 {
        [
            &self.sources,
            &self.merge_offsets,
            &self.merge_entries,
            &self.gather_shifts,
            &self.gather_offsets,
            &self.gather_entries,
            &self.locals,
            &self.incoming,
        ]
        .iter()
        .map(|b| Device::buffer_bytes::<u32>(b.len()))
        .sum()
    }

    /// Panics unless the plan was validated against tables like `tables`.
    fn check_tables<T: DeviceFloat>(&self, tables: &HelmholtzPlaneWaveTables<T>) {
        assert!(
            self.p == tables.p
                && self.yukawa == tables.yukawa
                && self.source_shifts == tables.source_shift_count
                && self.block_len == tables.block_len(),
            "helmholtz_plane_wave: the plan was validated against other tables"
        );
    }
}

/// The working buffers of a level call: the waves (6 blocks per source), the accumulators and
/// the incoming blocks, 2W values per block.
#[derive(Debug)]
pub struct HelmholtzPlaneWaveScratch<T: DeviceFloat> {
    waves: DeviceBuffer<T>,
    accumulators: DeviceBuffer<T>,
    incoming: DeviceBuffer<T>,
}

impl<T: DeviceFloat> HelmholtzPlaneWaveScratch<T> {
    /// The buffers of `plan` with blocks of `tables` (three allocations).
    ///
    /// # Errors
    ///
    /// As [`Device::alloc`].
    pub fn new(
        device: &mut Device,
        plan: &HelmholtzPlaneWavePlan,
        tables: &HelmholtzPlaneWaveTables<T>,
    ) -> Result<Self, KernelError> {
        Self::alloc(
            device,
            [plan.nsources, plan.naccumulators, plan.nincoming],
            tables.block_len(),
        )
    }

    /// The buffers of the widest of `plans` with blocks of `block_len` values, which serve
    /// every one of them with tables of that block length (three allocations).
    ///
    /// # Errors
    ///
    /// As [`Device::alloc`].
    pub fn covering<'a>(
        device: &mut Device,
        plans: impl IntoIterator<Item = &'a HelmholtzPlaneWavePlan>,
        block_len: usize,
    ) -> Result<Self, KernelError> {
        let widest = plans.into_iter().fold([0; 3], |[s, a, g], plan| {
            [
                s.max(plan.nsources),
                a.max(plan.naccumulators),
                g.max(plan.nincoming),
            ]
        });
        Self::alloc(device, widest, block_len)
    }

    fn alloc(
        device: &mut Device,
        [sources, accumulators, incoming]: [usize; 3],
        w: usize,
    ) -> Result<Self, KernelError> {
        Ok(Self {
            waves: device.alloc(DIRECTIONS * sources * w)?,
            accumulators: device.alloc(accumulators * w)?,
            incoming: device.alloc(incoming * w)?,
        })
    }

    /// The bytes of the buffers of a plan of `[sources, accumulators, incoming blocks]` with
    /// blocks of `block_len` values, which [`new`](Self::new) and
    /// [`covering`](Self::covering) allocate.
    pub fn bytes_of([sources, accumulators, incoming]: [usize; 3], block_len: usize) -> u64 {
        Device::buffer_bytes::<T>(DIRECTIONS * sources * block_len)
            + Device::buffer_bytes::<T>(accumulators * block_len)
            + Device::buffer_bytes::<T>(incoming * block_len)
    }

    /// The waves, wave block b at b 2W.
    pub fn waves(&self) -> DeviceSlice<'_, T> {
        self.waves.as_slice()
    }

    /// The accumulators, accumulator a at a 2W.
    pub fn accumulators(&self) -> DeviceSlice<'_, T> {
        self.accumulators.as_slice()
    }

    /// The incoming blocks, block g at g 2W.
    pub fn incoming(&self) -> DeviceSlice<'_, T> {
        self.incoming.as_slice()
    }

    /// Panics unless the buffers hold at least `plan`'s with blocks of `w` values.
    fn check(&self, plan: &HelmholtzPlaneWavePlan) {
        let w = plan.block_len;
        assert!(
            self.waves.len() >= DIRECTIONS * plan.nsources * w
                && self.accumulators.len() >= plan.naccumulators * w
                && self.incoming.len() >= plan.nincoming * w,
            "helmholtz_plane_wave: the scratch is too small for the plan"
        );
    }
}

/// The checks every step makes: the owners, f64, the plan's tables, the scratch, the layout.
/// Returns the capacity and units.
fn check_step<T: DeviceFloat>(
    device: &Device,
    layout: HelmholtzPlaneWaveLayout,
    plan: &HelmholtzPlaneWavePlan,
    tables: &HelmholtzPlaneWaveTables<T>,
    scratch: &HelmholtzPlaneWaveScratch<T>,
    owners: &[u64],
) -> Result<(usize, u32), KernelError> {
    for &owner in owners {
        device.check_owner(owner)?;
    }
    if T::FLOAT != Precision::F64 {
        return Err(KernelError::UnsupportedPrecision {
            backend: device.backend(),
            precision: T::FLOAT,
        });
    }
    plan.check_tables(tables);
    scratch.check(plan);
    layout.check(device.info(), tables.p, T::FLOAT)?;
    let HelmholtzPlaneWaveLayout::Cube { units } = layout;
    Ok((capacity(tables.p).expect("checked by the layout"), units))
}

/// The outgoing step (module documentation): the waves of every source in every frame into
/// the scratch's wave blocks. One launch; nothing without sources.
///
/// # Errors
///
/// [`KernelError::WrongDevice`] if a buffer belongs to another device;
/// [`KernelError::UnsupportedPrecision`] for f32; [`KernelError::UnsupportedLayout`] if the
/// device cannot run `layout` at the tables' degree.
///
/// # Panics
///
/// If `multipoles` does not hold the plan's source bound of columns, the plan was validated
/// against other tables, or the scratch is too small for the plan.
pub fn outgoing<T: DeviceFloat>(
    device: &mut Device,
    layout: HelmholtzPlaneWaveLayout,
    plan: &HelmholtzPlaneWavePlan,
    tables: &HelmholtzPlaneWaveTables<T>,
    multipoles: DeviceSlice<'_, T>,
    scratch: &mut HelmholtzPlaneWaveScratch<T>,
) -> Result<(), KernelError> {
    let owners = [
        plan.sources.as_slice().device(),
        tables.nodes.as_slice().device(),
        tables.cos.as_slice().device(),
        tables.sin.as_slice().device(),
        tables.outgoing_re.as_slice().device(),
        tables.outgoing_im.as_slice().device(),
        tables.frames.as_slice().device(),
        multipoles.device(),
        scratch.waves.as_slice().device(),
    ];
    let (cap, units) = check_step(device, layout, plan, tables, scratch, &owners)?;
    let (p, n) = (tables.p, (tables.p + 1) * (tables.p + 1));
    assert_eq!(
        multipoles.len(),
        plan.sources_bound * plan.planes * n,
        "helmholtz_plane_wave::outgoing: the multipoles hold {} values, not {} columns of {}",
        multipoles.len(),
        plan.sources_bound,
        plan.planes * n
    );
    assert!(
        u32::try_from(multipoles.offset() + multipoles.len()).is_ok(),
        "helmholtz_plane_wave::outgoing: the multipoles exceed the 32-bit index range"
    );
    let items = 3 * plan.nsources;
    if items == 0 {
        return Ok(());
    }
    let (sh, sl) = plan.sources.as_slice().binding();
    let (nh, nl) = tables.nodes.as_slice().binding();
    let (ch, cl) = tables.cos.as_slice().binding();
    let (zh, zl) = tables.sin.as_slice().binding();
    let (rh, rl) = tables.outgoing_re.as_slice().binding();
    let (ih, il) = tables.outgoing_im.as_slice().binding();
    let (fh, fl) = tables.frames.as_slice().binding();
    let (xh, xl) = multipoles.binding();
    let (wh, wl) = scratch.waves.as_slice().binding();
    let (x, y) = cube_grid(device.info(), items);
    let client = device.client().clone();
    // SAFETY: every handle is a whole buffer with its element count. Cube c < items reads
    // source c / 3 < nsources, whose column is below sources_bound (checked at the plan's
    // build), so the multipole is read at its offset plus column · planes (p + 1)² + k <
    // multipoles.len() (asserted). The nodes hold six values per node, cos and sin each node's
    // rows, the factors each node's Σ_{m<orders} (p + 1 − m), the frames two blocks_len(p)
    // (checked at upload: the nodes are contiguous). The waves hold at least 6 nsources blocks
    // of 2W (checked against the plan), and cube c writes blocks 6 (c / 3) + 2 (c % 3) and the
    // next, its own. Shared memory holds 2 (cap + 1)² + 8 (cap + 1) values, p ≤ cap and a
    // node's orders ≤ p + 1 (checked), each written by its owner between barriers that every
    // unit of the cube reaches (the item is the cube's).
    unsafe {
        outgoing_kernel::launch_unchecked::<T>(
            &client,
            CubeCount::Static(x, y, 1),
            CubeDim::new_1d(units),
            BufferArg::from_raw_parts(sh, sl),
            BufferArg::from_raw_parts(nh, nl),
            BufferArg::from_raw_parts(ch, cl),
            BufferArg::from_raw_parts(zh, zl),
            BufferArg::from_raw_parts(rh, rl),
            BufferArg::from_raw_parts(ih, il),
            BufferArg::from_raw_parts(fh, fl),
            BufferArg::from_raw_parts(xh, xl),
            BufferArg::from_raw_parts(wh, wl),
            items as u32,
            multipoles.offset() as u32,
            p as u32,
            plan.planes as u32,
            tables.w as u32,
            tables.nnodes as u32,
            blocks_len(p) as u32,
            cap,
            units as usize,
        );
    }
    device.count_launch();
    Ok(())
}

/// The merge step (module documentation): every accumulator from the scratch's waves into its
/// accumulator block. One launch; nothing without accumulators.
///
/// # Errors
///
/// As [`outgoing`].
///
/// # Panics
///
/// If the plan was validated against other tables, or the scratch is too small for the plan.
pub fn merge<T: DeviceFloat>(
    device: &mut Device,
    layout: HelmholtzPlaneWaveLayout,
    plan: &HelmholtzPlaneWavePlan,
    tables: &HelmholtzPlaneWaveTables<T>,
    scratch: &mut HelmholtzPlaneWaveScratch<T>,
) -> Result<(), KernelError> {
    let owners = [
        plan.merge_offsets.as_slice().device(),
        plan.merge_entries.as_slice().device(),
        tables.source_shifts.as_slice().device(),
        scratch.waves.as_slice().device(),
        scratch.accumulators.as_slice().device(),
    ];
    let (_, units) = check_step(device, layout, plan, tables, scratch, &owners)?;
    let items = plan.naccumulators;
    if items == 0 {
        return Ok(());
    }
    let (oh, ol) = plan.merge_offsets.as_slice().binding();
    let (eh, el) = plan.merge_entries.as_slice().binding();
    let (th, tl) = tables.source_shifts.as_slice().binding();
    let (wh, wl) = scratch.waves.as_slice().binding();
    let (ah, al) = scratch.accumulators.as_slice().binding();
    let (x, y) = cube_grid(device.info(), items);
    let client = device.client().clone();
    // SAFETY: every handle is a whole buffer with its element count. Accumulator a < A reads
    // the offsets a and a + 1 (A + 1 offsets, validated CSR over the entries) and its entries'
    // pairs, each a wave block < 6 nsources and a source shift < the shift count (checked at
    // the plan's build against these tables, asserted by `check_tables`), read at block · 2W + j
    // < their buffers' lengths (the waves checked against the plan, the shifts whole blocks of
    // 2W at upload). It writes its own block a of the accumulators (at least A blocks, checked).
    unsafe {
        merge_kernel::launch_unchecked::<T>(
            &client,
            CubeCount::Static(x, y, 1),
            CubeDim::new_1d(units),
            BufferArg::from_raw_parts(oh, ol),
            BufferArg::from_raw_parts(eh, el),
            BufferArg::from_raw_parts(th, tl),
            BufferArg::from_raw_parts(wh, wl),
            BufferArg::from_raw_parts(ah, al),
            items as u32,
            tables.w as u32,
            units as usize,
        );
    }
    device.count_launch();
    Ok(())
}

/// The gather step (module documentation): every incoming block from the scratch's
/// accumulators. One launch; nothing without incoming blocks.
///
/// # Errors
///
/// As [`outgoing`].
///
/// # Panics
///
/// If the plan was validated against other tables, or the scratch is too small for the plan.
pub fn gather<T: DeviceFloat>(
    device: &mut Device,
    layout: HelmholtzPlaneWaveLayout,
    plan: &HelmholtzPlaneWavePlan,
    tables: &HelmholtzPlaneWaveTables<T>,
    scratch: &mut HelmholtzPlaneWaveScratch<T>,
) -> Result<(), KernelError> {
    let owners = [
        plan.gather_shifts.as_slice().device(),
        plan.gather_offsets.as_slice().device(),
        plan.gather_entries.as_slice().device(),
        tables.child_shifts.as_slice().device(),
        scratch.accumulators.as_slice().device(),
        scratch.incoming.as_slice().device(),
    ];
    let (_, units) = check_step(device, layout, plan, tables, scratch, &owners)?;
    let items = plan.nincoming;
    if items == 0 {
        return Ok(());
    }
    let (sh, sl) = plan.gather_shifts.as_slice().binding();
    let (oh, ol) = plan.gather_offsets.as_slice().binding();
    let (eh, el) = plan.gather_entries.as_slice().binding();
    let (th, tl) = tables.child_shifts.as_slice().binding();
    let (ah, al) = scratch.accumulators.as_slice().binding();
    let (gh, gl) = scratch.incoming.as_slice().binding();
    let (x, y) = cube_grid(device.info(), items);
    let client = device.client().clone();
    // SAFETY: every handle is a whole buffer with its element count. Incoming block g < G reads
    // its child shift < 48 (checked; the child shifts hold 48 blocks of 2W, checked at upload),
    // the offsets g and g + 1 (G + 1, validated CSR) and its accumulators, each < A (checked),
    // whose blocks lie in the accumulators (at least A blocks, checked against the plan). It
    // writes its own block g of the incoming blocks (at least G blocks, checked).
    unsafe {
        gather_kernel::launch_unchecked::<T>(
            &client,
            CubeCount::Static(x, y, 1),
            CubeDim::new_1d(units),
            BufferArg::from_raw_parts(sh, sl),
            BufferArg::from_raw_parts(oh, ol),
            BufferArg::from_raw_parts(eh, el),
            BufferArg::from_raw_parts(th, tl),
            BufferArg::from_raw_parts(ah, al),
            BufferArg::from_raw_parts(gh, gl),
            items as u32,
            tables.w as u32,
            units as usize,
        );
    }
    device.count_launch();
    Ok(())
}

/// The local step (module documentation): every local item's frames added to its column of
/// `locals`. One launch; nothing without local items.
///
/// # Errors
///
/// As [`outgoing`].
///
/// # Panics
///
/// If `locals` does not hold the plan's local bound of columns, the plan was validated against
/// other tables, or the scratch is too small for the plan.
pub fn local<T: DeviceFloat>(
    device: &mut Device,
    layout: HelmholtzPlaneWaveLayout,
    plan: &HelmholtzPlaneWavePlan,
    tables: &HelmholtzPlaneWaveTables<T>,
    scratch: &HelmholtzPlaneWaveScratch<T>,
    locals: DeviceSliceMut<'_, T>,
) -> Result<(), KernelError> {
    let owners = [
        plan.locals.as_slice().device(),
        plan.incoming.as_slice().device(),
        tables.nodes.as_slice().device(),
        tables.cos.as_slice().device(),
        tables.sin.as_slice().device(),
        tables.incoming_re.as_slice().device(),
        tables.incoming_im.as_slice().device(),
        tables.frames.as_slice().device(),
        scratch.incoming.as_slice().device(),
        locals.device(),
    ];
    let (cap, units) = check_step(device, layout, plan, tables, scratch, &owners)?;
    let (p, n) = (tables.p, (tables.p + 1) * (tables.p + 1));
    let column = tables.local_planes() * n;
    assert_eq!(
        locals.len(),
        plan.locals_bound * column,
        "helmholtz_plane_wave::local: the locals hold {} values, not {} columns of {column}",
        locals.len(),
        plan.locals_bound
    );
    assert!(
        u32::try_from(locals.offset() + locals.len()).is_ok(),
        "helmholtz_plane_wave::local: the locals exceed the 32-bit index range"
    );
    let items = plan.nlocals;
    if items == 0 {
        return Ok(());
    }
    let (th, tl) = plan.locals.as_slice().binding();
    let (gh, gl) = plan.incoming.as_slice().binding();
    let (nh, nl) = tables.nodes.as_slice().binding();
    let (ch, cl) = tables.cos.as_slice().binding();
    let (zh, zl) = tables.sin.as_slice().binding();
    let (rh, rl) = tables.incoming_re.as_slice().binding();
    let (ih, il) = tables.incoming_im.as_slice().binding();
    let (fh, fl) = tables.frames.as_slice().binding();
    let (wh, wl) = scratch.incoming.as_slice().binding();
    let (lh, ll) = locals.binding();
    let (x, y) = cube_grid(device.info(), items);
    let client = device.client().clone();
    // SAFETY: every handle is a whole buffer with its element count. Cube l < nlocals reads its
    // column < locals_bound (checked at the plan's build), so its local lies at the offset plus
    // column · planes (p + 1)² + k < locals.len() (asserted), and its six incoming blocks, each
    // NO_BLOCK (not read) or < G (checked), read at block · 2W + j within the incoming blocks
    // (at least G blocks, checked against the plan). The tables are read as in the outgoing
    // step. The columns of one launch are distinct (checked at the plan's build), so each local
    // has one owner, unit u owning slots u, u + U, … of its cube's column; shared memory holds
    // 2 (cap + 1)² + 4 (cap + 1) values written by their owners between barriers every unit
    // reaches (the item and its frames are the cube's).
    unsafe {
        local_kernel::launch_unchecked::<T>(
            &client,
            CubeCount::Static(x, y, 1),
            CubeDim::new_1d(units),
            BufferArg::from_raw_parts(th, tl),
            BufferArg::from_raw_parts(gh, gl),
            BufferArg::from_raw_parts(nh, nl),
            BufferArg::from_raw_parts(ch, cl),
            BufferArg::from_raw_parts(zh, zl),
            BufferArg::from_raw_parts(rh, rl),
            BufferArg::from_raw_parts(ih, il),
            BufferArg::from_raw_parts(fh, fl),
            BufferArg::from_raw_parts(wh, wl),
            BufferArg::from_raw_parts(lh, ll),
            items as u32,
            locals.offset() as u32,
            p as u32,
            tables.local_planes() as u32,
            tables.w as u32,
            tables.nnodes as u32,
            blocks_len(p) as u32,
            cap,
            units as usize,
        );
    }
    device.count_launch();
    Ok(())
}

/// One level call of the exponential M2L (module documentation): [`outgoing`], [`merge`],
/// [`gather`] and [`local`] in order, into `locals`. At most four launches; none for a step
/// without items. Allocates nothing.
///
/// # Errors
///
/// As [`outgoing`].
///
/// # Panics
///
/// As the four steps.
pub fn m2l<T: DeviceFloat>(
    device: &mut Device,
    layout: HelmholtzPlaneWaveLayout,
    plan: &HelmholtzPlaneWavePlan,
    tables: &HelmholtzPlaneWaveTables<T>,
    multipoles: DeviceSlice<'_, T>,
    locals: DeviceSliceMut<'_, T>,
    scratch: &mut HelmholtzPlaneWaveScratch<T>,
) -> Result<(), KernelError> {
    outgoing(device, layout, plan, tables, multipoles, scratch)?;
    merge(device, layout, plan, tables, scratch)?;
    gather(device, layout, plan, tables, scratch)?;
    local(device, layout, plan, tables, scratch, locals)
}

// --- The kernels ---------------------------------------------------------------------------

/// The degree n of slot k (n² ≤ k < (n + 1)²).
#[cube]
fn degree_of(k: usize) -> usize {
    let mut n = 0usize;
    while (n + 1) * (n + 1) <= k {
        n += 1;
    }
    n
}

/// The cube's item: its index in the launch's grid.
#[cube]
fn cube_item() -> usize {
    CUBE_POS_Y as usize * CUBE_COUNT_X as usize + CUBE_POS_X as usize
}

/// The outgoing step: per (source, frame) the rotated multipole staged, then per node its
/// modes staged and its waves written (module documentation).
#[cube(launch_unchecked)]
#[allow(
    clippy::too_many_arguments,
    reason = "a kernel's arguments are its buffers and scalars"
)]
fn outgoing_kernel<F: Float>(
    sources: &[u32],
    nodes: &[u32],
    cos: &[F],
    sin: &[F],
    factors_re: &[F],
    factors_im: &[F],
    frames: &[F],
    input: &[F],
    waves: &mut [F],
    items: u32,
    input_offset: u32,
    p: u32,
    planes: u32,
    w: u32,
    nnodes: u32,
    frame_len: u32,
    #[comptime] cap: usize,
    #[comptime] units: usize,
) {
    let mut rotated = Shared::<[F]>::new_slice(comptime!(2 * (cap + 1) * (cap + 1)));
    let mut modes = Shared::<[F]>::new_slice(comptime!(8 * (cap + 1)));
    let c = cube_item();
    // The item is the cube's, so every unit reaches every barrier or none does.
    if c < items as usize {
        let (i, frame) = (c / 3, c % 3);
        let p = p as usize;
        let planes = planes as usize;
        let w = w as usize;
        let nc = (p + 1) * (p + 1);
        let unit = UNIT_POS as usize;
        let x0 = input_offset as usize + sources[i] as usize * planes * nc;
        // `rotate_multipole`: per plane and degree slot r the row r of Oⁿ times the degree's
        // slots, j ascending, from zero (frame 0 copies).
        let mut k = unit;
        while k < planes * nc {
            let plane = k / nc;
            let s = k - plane * nc;
            let mut value = input[x0 + k];
            if frame > 0 {
                let n = degree_of(s);
                let r = s - n * n;
                let width = 2 * n + 1;
                // Σ_{n' < n} (2n' + 1)² = (4n³ − n)/3.
                let start = (frame - 1) * frame_len as usize + (4 * n * n * n - n) / 3;
                let x = x0 + plane * nc + n * n;
                let mut acc = F::new(0.0f32);
                for j in 0..width {
                    acc = fma(frames[start + r * width + j], input[x + j], acc);
                }
                value = acc;
            }
            rotated[k] = value;
            k += units;
        }
        sync_cube();
        let up = (6 * i + 2 * frame) * 2 * w;
        let down = up + 2 * w;
        for node in 0..nnodes as usize {
            let start = nodes[6 * node] as usize;
            let len = nodes[6 * node + 1] as usize;
            let orders = nodes[6 * node + 2] as usize;
            let trig = nodes[6 * node + 4] as usize;
            let factor = nodes[6 * node + 5] as usize;
            // `outgoing_modes`: per order m the even and odd chains of A and B over n ascending.
            let mut m = unit;
            while m < orders {
                let f0 = factor + m * (2 * p + 3 - m) / 2 - m;
                let mut ear = F::new(0.0f32);
                let mut eai = F::new(0.0f32);
                let mut oar = F::new(0.0f32);
                let mut oai = F::new(0.0f32);
                let mut ebr = F::new(0.0f32);
                let mut ebi = F::new(0.0f32);
                let mut obr = F::new(0.0f32);
                let mut obi = F::new(0.0f32);
                for n in m..p + 1 {
                    let fr = factors_re[f0 + n];
                    let fi = factors_im[f0 + n];
                    let a = n * n + n + m;
                    let ar = rotated[a];
                    let mut ai = F::new(0.0f32);
                    if planes == 2 {
                        ai = rotated[nc + a];
                    }
                    let b = n * n + n - m;
                    let br = rotated[b];
                    let mut bi = F::new(0.0f32);
                    if planes == 2 {
                        bi = rotated[nc + b];
                    }
                    if (n - m) % 2 == 1 {
                        oar = fma(-fi, ai, fma(fr, ar, oar));
                        oai = fma(fi, ar, fma(fr, ai, oai));
                        if m > 0 {
                            obr = fma(-fi, bi, fma(fr, br, obr));
                            obi = fma(fi, br, fma(fr, bi, obi));
                        }
                    } else {
                        ear = fma(-fi, ai, fma(fr, ar, ear));
                        eai = fma(fi, ar, fma(fr, ai, eai));
                        if m > 0 {
                            ebr = fma(-fi, bi, fma(fr, br, ebr));
                            ebi = fma(fi, br, fma(fr, bi, ebi));
                        }
                    }
                }
                let o = 8 * m;
                modes[o] = ear + oar;
                modes[o + 1] = eai + oai;
                modes[o + 2] = ebr + obr;
                modes[o + 3] = ebi + obi;
                modes[o + 4] = ear - oar;
                modes[o + 5] = eai - oai;
                modes[o + 6] = ebr - obr;
                modes[o + 7] = ebi - obi;
                m += units;
            }
            sync_cube();
            // `waves_from_modes`: per value the orders ascending, A cos then B sin.
            let mut j = unit;
            while j < len {
                let mut ur = F::new(0.0f32);
                let mut ui = F::new(0.0f32);
                let mut dr = F::new(0.0f32);
                let mut di = F::new(0.0f32);
                for mm in 0..orders {
                    let cv = cos[trig + mm * len + j];
                    let sv = sin[trig + mm * len + j];
                    let o = 8 * mm;
                    ur = fma(modes[o + 2], sv, fma(modes[o], cv, ur));
                    ui = fma(modes[o + 3], sv, fma(modes[o + 1], cv, ui));
                    dr = fma(modes[o + 6], sv, fma(modes[o + 4], cv, dr));
                    di = fma(modes[o + 7], sv, fma(modes[o + 5], cv, di));
                }
                let v = start + j;
                waves[up + v] = ur;
                waves[up + w + v] = ui;
                waves[down + v] = dr;
                waves[down + w + v] = di;
                j += units;
            }
            sync_cube();
        }
    }
}

/// The merge step: per accumulator, each value from zero over its entries in order,
/// re ← fma(x_r, t_r), fma(−x_i, t_i), im ← fma(x_r, t_i), fma(x_i, t_r) (`shift_add`).
#[cube(launch_unchecked)]
#[allow(
    clippy::too_many_arguments,
    clippy::needless_range_loop,
    reason = "a kernel's arguments are its buffers and scalars, and #[cube] code has no iterators"
)]
fn merge_kernel<F: Float>(
    offsets: &[u32],
    entries: &[u32],
    shifts: &[F],
    waves: &[F],
    accumulators: &mut [F],
    items: u32,
    w: u32,
    #[comptime] units: usize,
) {
    let a = cube_item();
    if a < items as usize {
        let w = w as usize;
        let (begin, end) = (offsets[a] as usize, offsets[a + 1] as usize);
        let out = a * 2 * w;
        let mut j = UNIT_POS as usize;
        while j < w {
            let mut re = F::new(0.0f32);
            let mut im = F::new(0.0f32);
            for e in begin..end {
                let x = entries[2 * e] as usize * 2 * w + j;
                let t = entries[2 * e + 1] as usize * 2 * w + j;
                let (xr, xi) = (waves[x], waves[x + w]);
                let (tr, ti) = (shifts[t], shifts[t + w]);
                re = fma(xr, tr, re);
                re = fma(-xi, ti, re);
                im = fma(xr, ti, im);
                im = fma(xi, tr, im);
            }
            accumulators[out + j] = re;
            accumulators[out + w + j] = im;
            j += units;
        }
    }
}

/// The gather step: per incoming block, each value the sum of its accumulators in order from
/// zero, then re = fma(−x_i, t_i, x_r t_r) and im = fma(x_r, t_i, x_i t_r) with its child
/// shift (`add`, `shift`).
#[cube(launch_unchecked)]
#[allow(
    clippy::too_many_arguments,
    clippy::needless_range_loop,
    reason = "a kernel's arguments are its buffers and scalars, and #[cube] code has no iterators"
)]
fn gather_kernel<F: Float>(
    child: &[u32],
    offsets: &[u32],
    entries: &[u32],
    shifts: &[F],
    accumulators: &[F],
    incoming: &mut [F],
    items: u32,
    w: u32,
    #[comptime] units: usize,
) {
    let g = cube_item();
    if g < items as usize {
        let w = w as usize;
        let (begin, end) = (offsets[g] as usize, offsets[g + 1] as usize);
        let t0 = child[g] as usize * 2 * w;
        let out = g * 2 * w;
        let mut j = UNIT_POS as usize;
        while j < w {
            let mut xr = F::new(0.0f32);
            let mut xi = F::new(0.0f32);
            for e in begin..end {
                let a = entries[e] as usize * 2 * w + j;
                xr += accumulators[a];
                xi += accumulators[a + w];
            }
            let (tr, ti) = (shifts[t0 + j], shifts[t0 + w + j]);
            incoming[out + j] = fma(-xi, ti, xr * tr);
            incoming[out + w + j] = fma(xr, ti, xi * tr);
            j += units;
        }
    }
}

/// The local step: per item and frame with an incoming block, the frame's local from zero of
/// the up block's sums and then the down block's, node by node, rotated back and added to the
/// item's column (module documentation).
#[cube(launch_unchecked)]
#[allow(
    clippy::too_many_arguments,
    reason = "a kernel's arguments are its buffers and scalars"
)]
fn local_kernel<F: Float>(
    columns: &[u32],
    blocks: &[u32],
    nodes: &[u32],
    cos: &[F],
    sin: &[F],
    factors_re: &[F],
    factors_im: &[F],
    frames: &[F],
    incoming: &[F],
    locals: &mut [F],
    items: u32,
    locals_offset: u32,
    p: u32,
    local_planes: u32,
    w: u32,
    nnodes: u32,
    frame_len: u32,
    #[comptime] cap: usize,
    #[comptime] units: usize,
) {
    let mut frame_local = Shared::<[F]>::new_slice(comptime!(2 * (cap + 1) * (cap + 1)));
    let mut sums = Shared::<[F]>::new_slice(comptime!(4 * (cap + 1)));
    let l = cube_item();
    // The item and its frames are the cube's, so every unit reaches every barrier or none does.
    if l < items as usize {
        let p = p as usize;
        let planes = local_planes as usize;
        let w = w as usize;
        let nc = (p + 1) * (p + 1);
        let unit = UNIT_POS as usize;
        let out = locals_offset as usize + columns[l] as usize * planes * nc;
        for frame in 0..3usize {
            let up = blocks[6 * l + 2 * frame];
            let down = blocks[6 * l + 2 * frame + 1];
            if up != NO_BLOCK || down != NO_BLOCK {
                let mut k = unit;
                while k < planes * nc {
                    frame_local[k] = F::new(0.0f32);
                    k += units;
                }
                sync_cube();
                for half in 0..2usize {
                    let mut block = up;
                    if half == 1 {
                        block = down;
                    }
                    if block != NO_BLOCK {
                        let src = block as usize * 2 * w;
                        for node in 0..nnodes as usize {
                            let start = nodes[6 * node] as usize;
                            let len = nodes[6 * node + 1] as usize;
                            let orders = nodes[6 * node + 2] as usize;
                            let trig = nodes[6 * node + 4] as usize;
                            let factor = nodes[6 * node + 5] as usize;
                            // `sums_from_waves`: per order the values ascending.
                            let mut m = unit;
                            while m < orders {
                                let mut g0 = F::new(0.0f32);
                                let mut g1 = F::new(0.0f32);
                                let mut g2 = F::new(0.0f32);
                                let mut g3 = F::new(0.0f32);
                                for j in 0..len {
                                    let cv = cos[trig + m * len + j];
                                    let sv = sin[trig + m * len + j];
                                    let vr = incoming[src + start + j];
                                    let vi = incoming[src + w + start + j];
                                    g0 = fma(vr, cv, g0);
                                    g1 = fma(vi, cv, g1);
                                    g2 = fma(vr, sv, g2);
                                    g3 = fma(vi, sv, g3);
                                }
                                sums[4 * m] = g0;
                                sums[4 * m + 1] = g1;
                                sums[4 * m + 2] = g2;
                                sums[4 * m + 3] = g3;
                                m += units;
                            }
                            sync_cube();
                            // `add_local_from_sums`: each slot (n, ±m) with m < orders, its
                            // node's term.
                            let mut s = unit;
                            while s < nc {
                                let n = degree_of(s);
                                let positive = s >= n * n + n;
                                // The slot's place in its degree, then |m|; no subtraction wraps.
                                let mut m = s - n * n;
                                if positive {
                                    m -= n;
                                } else {
                                    m = n - m;
                                }
                                if m < orders {
                                    let f = factor + m * (2 * p + 3 - m) / 2 + (n - m);
                                    let mut qr = factors_re[f];
                                    let mut qi = factors_im[f];
                                    if half == 1 && (n - m) % 2 == 1 {
                                        qr = -qr;
                                        qi = -qi;
                                    }
                                    let mut gc = sums[4 * m];
                                    let mut gs = sums[4 * m + 1];
                                    if !positive {
                                        gc = sums[4 * m + 2];
                                        gs = sums[4 * m + 3];
                                    }
                                    frame_local[s] = fma(-qi, gs, fma(qr, gc, frame_local[s]));
                                    if planes == 2 {
                                        frame_local[nc + s] =
                                            fma(qi, gc, fma(qr, gs, frame_local[nc + s]));
                                    }
                                }
                                s += units;
                            }
                            sync_cube();
                        }
                    }
                }
                // `add_local_from_frame`: per plane and slot (n, r) the column r of Oⁿ times the
                // degree's slots, i ascending, from zero, then added (frame 0 adds).
                let mut k = unit;
                while k < planes * nc {
                    let plane = k / nc;
                    let s = k - plane * nc;
                    let mut sum = frame_local[k];
                    if frame > 0 {
                        let n = degree_of(s);
                        let r = s - n * n;
                        let width = 2 * n + 1;
                        let start = (frame - 1) * frame_len as usize + (4 * n * n * n - n) / 3;
                        let x = plane * nc + n * n;
                        let mut acc = F::new(0.0f32);
                        for i in 0..width {
                            acc = fma(frames[start + i * width + r], frame_local[x + i], acc);
                        }
                        sum = acc;
                    }
                    locals[out + k] += sum;
                    k += units;
                }
                sync_cube();
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_largest_degree_by_shared_memory() {
        let mut info = DeviceInfo {
            backend: BackendKind::Cpu,
            name: "test".into(),
            compiler: "test".into(),
            cubecl_version: "test",
            f32: true,
            f64: true,
            plane_size: (1, 1),
            max_shared_memory: 32 * 1024,
            max_units_per_cube: 1024,
            max_cube_count: (65_535, 65_535, 65_535),
            max_memory: None,
        };
        assert_eq!(helmholtz_plane_wave_max_degree(&info), Some(35));
        info.max_shared_memory = 232_448;
        assert_eq!(helmholtz_plane_wave_max_degree(&info), Some(47));
        info.max_shared_memory = 512;
        assert_eq!(helmholtz_plane_wave_max_degree(&info), None);
    }

    #[test]
    fn the_layout_refuses_what_the_device_cannot_run() {
        let mut info = DeviceInfo {
            backend: BackendKind::Cuda,
            name: "test".into(),
            compiler: "test".into(),
            cubecl_version: "test",
            f32: true,
            f64: true,
            plane_size: (32, 32),
            max_shared_memory: 32 * 1024,
            max_units_per_cube: 1024,
            max_cube_count: (65_535, 65_535, 65_535),
            max_memory: None,
        };
        let layout = HelmholtzPlaneWaveLayout::default_for(&info);
        assert_eq!(layout, HelmholtzPlaneWaveLayout::Cube { units: GPU_UNITS });
        assert!(layout.check(&info, 35, Precision::F64).is_ok());
        let refused =
            |r: Result<(), KernelError>| matches!(r, Err(KernelError::UnsupportedLayout { .. }));
        // Degree 36 takes capacity 47: 39,936 bytes of staging on a 32 kB cube.
        assert!(refused(layout.check(&info, 36, Precision::F64)));
        assert!(
            refused(layout.check(&info, 48, Precision::F64)),
            "above every capacity"
        );
        assert!(refused(HelmholtzPlaneWaveLayout::Cube { units: 0 }.check(
            &info,
            3,
            Precision::F64
        )));
        assert!(refused(
            HelmholtzPlaneWaveLayout::Cube { units: 2048 }.check(&info, 3, Precision::F64)
        ));
        info.max_shared_memory = 512;
        assert!(
            refused(layout.check(&info, 0, Precision::F64)),
            "no capacity fits"
        );
        info.backend = BackendKind::Cpu;
        assert_eq!(
            HelmholtzPlaneWaveLayout::default_for(&info),
            HelmholtzPlaneWaveLayout::Cube { units: 1 }
        );
    }

    #[test]
    fn the_node_factors_are_the_hosts_count() {
        for p in 0..20 {
            for orders in 1..=p + 1 {
                let count: usize = (0..orders).map(|m| p + 1 - m).sum();
                assert_eq!(node_factors(p, orders), count);
            }
        }
    }
}
