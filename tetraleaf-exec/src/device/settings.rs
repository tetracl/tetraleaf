//! The device path's settings (Helmholtz CHA.8, moved from `device.rs` unchanged): [`Backend::probe`]
//! and the opening of a build's device, [`DeviceOptions`], [`RankPlacement`] and [`ExchangeLists`], and the
//! resolution of the builder's layouts on a device ([`DeviceP2pLayout`], [`DevicePlaneWaveLayout`] with its
//! budget, [`DeviceLeafLayout`]). Each public item is re-exported at its path in [`device`](super).

use super::*;

impl Backend {
    /// Opens the device of this backend and returns what it reports, or why it cannot be
    /// opened: the reason [`SettingsError::NoDevice`] cannot carry (§3.3, §12). The
    /// device is closed again; a build opens its own.
    ///
    /// # Errors
    ///
    /// The message of `tetraleaf_kernels::KernelError`: the backend is not compiled in, or
    /// no device came up. For [`Backend::Host`], that it opens no device.
    pub fn probe(self) -> Result<DeviceInfo, String> {
        match self.kind() {
            None => Err("the host backend opens no device".to_owned()),
            Some(kind) => Device::open(kind)
                .map(|device| device.info().clone())
                .map_err(|error| error.to_string()),
        }
    }

    /// The backend of `tetraleaf-kernels`, `None` for [`Backend::Host`].
    pub(crate) fn kind(self) -> Option<BackendKind> {
        match self {
            Self::Host => None,
            Self::Cpu => Some(BackendKind::Cpu),
            Self::Metal => Some(BackendKind::Metal),
            Self::Cuda => Some(BackendKind::Cuda),
        }
    }
}

/// Opens the device of `backend` for values of `T` at step 1 of `build`, with the CPU
/// runtime's units capped at `threads`; `None` for the host.
pub(crate) fn open_device<T: Stored>(
    backend: Backend,
    threads: usize,
) -> Result<Option<Device>, SettingsError> {
    let Some(kind) = backend.kind() else {
        return Ok(None);
    };
    let mut device = Device::open(kind).map_err(|error| match error {
        KernelError::NotCompiled { .. } => SettingsError::BackendNotCompiled { backend },
        _ => SettingsError::NoDevice { backend },
    })?;
    let precision = match T::PRECISION {
        tetraleaf_tables::cache::Precision::F32 => tetraleaf_kernels::Precision::F32,
        tetraleaf_tables::cache::Precision::F64 => tetraleaf_kernels::Precision::F64,
    };
    if !device.supports(precision) {
        return Err(SettingsError::PrecisionUnsupported { backend });
    }
    device.limit_units(u32::try_from(threads).unwrap_or(u32::MAX));
    Ok(Some(device))
}

/// The settings of a [`DeviceOperator`] beyond its host operator.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct DeviceOptions {
    /// Kinds to run on the host even where a device kernel exists.
    pub host_fallback: Vec<OperatorKind>,
    /// The table cache of the tables the device needs beyond the host's.
    pub table_cache: Option<PathBuf>,
    /// The layout of the device P2P (T6); [`DeviceP2pLayout::Auto`] by default.
    pub p2p_layout: DeviceP2pLayout,
    /// The layout of the device leaf operators (T7); [`DeviceLeafLayout::Auto`] by
    /// default.
    pub leaf_layout: DeviceLeafLayout,
    /// The GEMM of the device translations M2M, L2L and M2L (T8, T9); [`DeviceGemm::Auto`]
    /// by default.
    pub gemm: DeviceGemm,
    /// How the hand-written GEMM gets its input columns (Phase 6 T7);
    /// [`DeviceGather::Auto`] by default.
    pub gather: DeviceGather,
    /// How the reduction finds a chunk's entries (Phase 6 T7); [`DeviceReduction::ByChunk`]
    /// by default.
    pub reduction: DeviceReduction,
    /// The scratch budget of the device translations in bytes; `None` for the device's
    /// default, `tetraleaf_kernels::translate::default_scratch_bytes` (128 MB on Metal and the CPU
    /// runtime, 2 GB on CUDA; Phase 4S T7).
    pub scratch_budget: Option<u64>,
    /// How M2L runs on the device under `PlaneWave` (Helmholtz CH7.5b);
    /// [`DevicePlaneWave::Kernels`] by default (Helmholtz CH7.5c).
    pub plane_wave: DevicePlaneWave,
    /// The budget of one chunk of a plane-wave level call in bytes (Helmholtz CH7.5b);
    /// `None` for the device's default, [`default_plane_wave_budget`].
    pub plane_wave_budget: Option<u64>,
    /// The layout of the plane-wave launches (Helmholtz CH7.5c);
    /// [`DevicePlaneWaveLayout::Auto`] by default.
    pub plane_wave_layout: DevicePlaneWaveLayout,
    /// How to time the stages; [`StageTiming::Enqueue`] by default.
    /// [`StageTiming::DeviceTimestamps`] falls back to it on a device that does not time on
    /// itself.
    pub stage_timing: StageTiming,
    /// Where the output pass runs (Phase 4S T9); [`OutputPass::Auto`] by default, on the
    /// device where it does f64 arithmetic.
    pub output_pass: OutputPass,
    /// Where the rank sits among the ranks and on its node (Phase 5 T8), for the report;
    /// one rank by default.
    pub ranks: RankPlacement,
}

/// Where a device operator's rank sits (Phase 5 T8; docs/design/distributed-fmm.md §7.4),
/// for [`DeviceReport`]: every rank opens the default device of its backend, and the ranks
/// of a node share it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct RankPlacement {
    /// The rank in the `Fmm`'s communicator.
    pub rank: usize,
    /// The ranks of the communicator.
    pub ranks: usize,
    /// The rank on its node: its rank in the communicator `split_shared` makes once per
    /// build.
    pub local_rank: usize,
    /// The ranks on the node, which share its device.
    pub local_ranks: usize,
    /// The cores of the node as the system reports them
    /// (`std::thread::available_parallelism`), which the CPU runtime's ranks share.
    pub cores: usize,
    /// The `threads(n)` of the builder: on the CPU runtime the units per cube, capped at
    /// `cores / local_ranks` ([`DeviceReport::cpu_units`]).
    pub threads: usize,
    /// Whether the tuning decisions of this rank follow rank 0's (several ranks with a
    /// tuning cache, docs/design/distributed-fmm.md §7.6): rank 0's M2L strategy, and the
    /// static rule for the GEMMs and the P2P layout.
    pub follows_rank0: bool,
}

impl Default for RankPlacement {
    /// One rank alone on its node, with every core and one thread.
    fn default() -> Self {
        Self {
            rank: 0,
            ranks: 1,
            local_rank: 0,
            local_ranks: 1,
            cores: std::thread::available_parallelism().map_or(1, usize::from),
            threads: 1,
            follows_rank0: false,
        }
    }
}

impl RankPlacement {
    /// The units per cube of the CPU runtime's launches for this rank: `threads(n)`,
    /// capped so that the ranks of the node together stay within its cores (at least one;
    /// device-path.md §11).
    pub fn cpu_units(&self) -> usize {
        self.threads
            .min((self.cores / self.local_ranks.max(1)).max(1))
    }
}

/// The index lists of the evaluator's exchanges that a device operator needs (Phase 5 T8;
/// docs/design/distributed-fmm.md §7.1–§7.3), copied at build from
/// `tetraleaf_plan::exchange`: the packed buffers are sized from them and their columns
/// uploaded once. Every list is empty on one rank. Since Phase 5S T6 they include the
/// upward reduction's (docs/design/scale-out.md §4.5).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct ExchangeLists {
    /// Per level, the boxes the upward reduction of the level sends to the owners of their
    /// parents, in send order (`ReductionExchange::send_boxes`; Phase 5S T6); empty on the
    /// levels that are not reduction levels.
    pub reduction_send: Vec<Vec<u32>>,
    /// Per level, the children the upward reduction of the level writes, ascending, in the
    /// order of its receive buffer (`ReductionExchange::receive_boxes`; Phase 5S T6).
    pub reduction_receive: Vec<Vec<u32>>,
    /// This rank's boxes of the replicated top, which its all-gather sends
    /// (`TopExchange::sent_keys` and `slot`), as (level, box index).
    pub sent_top: Vec<(usize, u32)>,
    /// The other ranks' boxes of the replicated top that the all-gather writes on this
    /// rank (`TopExchange::received_keys` and `slot`), as (level, box index), in key
    /// order.
    pub received_top: Vec<(usize, u32)>,
    /// The values of each box of `received_top` in `TopExchange::gathered`.
    pub received_values: Vec<Range<usize>>,
    /// Per level, the boxes the multipole exchange sends, in send order; a box sent to
    /// two ranks appears twice (`MultipoleExchange::send_boxes`).
    pub send_boxes: Vec<Vec<u32>>,
    /// Per level, the ghost boxes the multipole exchange writes, ascending, in the order of
    /// its receive buffer (`MultipoleExchange::receive_boxes`).
    pub receive_boxes: Vec<Vec<u32>>,
}

impl ExchangeLists {
    /// The lists of an evaluator's upward reduction, multipole exchange and replicated top
    /// (`Evaluator::reduction_exchange`, `Evaluator::multipole_exchange`,
    /// `Evaluator::top_exchange`).
    pub fn new<T: Equivalence + Copy + Default>(
        reduction: &ReductionExchange<T>,
        multipoles: &MultipoleExchange<T>,
        top: &TopExchange<T>,
    ) -> Self {
        let nlevels = multipoles.nlevels();
        let per_level = |boxes: &dyn Fn(usize) -> Vec<u32>| -> Vec<Vec<u32>> {
            (0..nlevels)
                .map(|l| {
                    if reduction.levels().contains(&l) {
                        boxes(l)
                    } else {
                        Vec::new()
                    }
                })
                .collect()
        };
        // The value offsets of the keys in the gathered buffer.
        let nkeys = top.keys().len();
        let offsets: Vec<usize> = std::iter::once(0)
            .chain((0..nkeys).scan(0, |end, r| {
                *end += top.chunk(r).len();
                Some(*end)
            }))
            .collect();
        let slot = |r: usize| {
            top.slot(r)
                .expect("the top's sent and received keys are held")
        };
        Self {
            reduction_send: per_level(&|l| reduction.send_boxes(l).to_vec()),
            reduction_receive: per_level(&|l| reduction.receive_boxes(l).to_vec()),
            sent_top: top.sent_keys().map(slot).collect(),
            received_top: top.received_keys().iter().map(|&r| slot(r)).collect(),
            received_values: top
                .received_keys()
                .iter()
                .map(|&r| offsets[r]..offsets[r + 1])
                .collect(),
            send_boxes: (0..multipoles.nlevels())
                .map(|l| multipoles.send_boxes(l).to_vec())
                .collect(),
            receive_boxes: (0..multipoles.nlevels())
                .map(|l| multipoles.receive_boxes(l).to_vec())
                .collect(),
        }
    }

    /// The lists of one rank of `nlevels` levels: all empty.
    pub fn one_rank(nlevels: usize) -> Self {
        Self {
            reduction_send: vec![Vec::new(); nlevels],
            reduction_receive: vec![Vec::new(); nlevels],
            send_boxes: vec![Vec::new(); nlevels],
            receive_boxes: vec![Vec::new(); nlevels],
            ..Self::default()
        }
    }
}

impl DeviceP2pLayout {
    /// The kernel layout of this choice on the device `info`: for
    /// [`Auto`](DeviceP2pLayout::Auto) the default of `tetraleaf-kernels`
    /// (`P2pLayout::default_for`: the CPU layout on the CPU runtime, the cube layout of
    /// 64 units on the GPUs).
    pub fn resolve(self, info: &DeviceInfo) -> P2pLayout {
        match self {
            Self::Auto => P2pLayout::default_for(info),
            Self::Cube(units) => P2pLayout::Cube { units },
            Self::Plane(planes) => P2pLayout::Plane { planes },
            Self::Cpu => P2pLayout::Cpu {
                vector_bits: tetraleaf_kernels::p2p::CPU_VECTOR_BITS,
            },
        }
    }
}

/// The units per cube of the plane-wave layout on CUDA from [`CUDA_PLANE_WAVE_WIDE_FROM`]
/// (Helmholtz CH7.5c, measured on the H100 at f64 p = 8–20: 128 units fastest to p = 12,
/// 4.7 % ahead of 256 there; 256 15 % ahead of 128 at p = 14 and within 3.6 % of the fastest
/// above; p = 13 not measured; tetraleaf-validate/results/helmholtz-ch7-5c.md §5).
pub const CUDA_PLANE_WAVE_WIDE_UNITS: u32 = 256;

/// The degree from which CUDA's plane-wave layout takes [`CUDA_PLANE_WAVE_WIDE_UNITS`]
/// units per cube (Helmholtz CH7.5c).
pub const CUDA_PLANE_WAVE_WIDE_FROM: usize = 13;

/// The plane-wave chunk budget by default on Metal: 1 GB (Helmholtz CH7.5c, measured on the
/// M6 at f32 p = 8: the translation scratch budget of 128 MB made up to 88 chunks per level
/// call, and 1 GB was 14–17 % faster in M2L; tetraleaf-validate/results/helmholtz-ch7-5c.md §3).
pub const METAL_PLANE_WAVE_BUDGET: u64 = 1 << 30;

/// The budget of one chunk of a plane-wave level call by default on the device `info`:
/// [`METAL_PLANE_WAVE_BUDGET`] on Metal, at most an eighth of the memory the device reports
/// and never below `tetraleaf_kernels::translate::DEFAULT_SCRATCH_BYTES` (128 MB), as the
/// translation budget is bounded on CUDA; elsewhere the translation scratch budget,
/// `default_scratch_bytes` (128 MB on the CPU runtime, 2 GB on CUDA; CH7.5c measured 4 GB
/// 1–9 % faster than 2 GB on the H100 at p ≥ 12 and kept 2 GB).
pub fn default_plane_wave_budget(info: &DeviceInfo) -> u64 {
    match info.backend {
        BackendKind::Metal => METAL_PLANE_WAVE_BUDGET
            .min(info.max_memory.map_or(u64::MAX, |m| m / 8))
            .max(DEFAULT_SCRATCH_BYTES),
        BackendKind::Cpu | BackendKind::Cuda => default_scratch_bytes(info),
    }
}

impl DevicePlaneWaveLayout {
    /// The kernel layout of this choice on the device `info` at degree p: for
    /// [`Auto`](DevicePlaneWaveLayout::Auto) by backend and p (Helmholtz CH7.5c): on CUDA
    /// from [`CUDA_PLANE_WAVE_WIDE_FROM`] a cube of [`CUDA_PLANE_WAVE_WIDE_UNITS`] units (at
    /// most the device's units per cube), otherwise the default of `tetraleaf-kernels`
    /// ([`PlaneWaveLayout::default_for`]: the CPU layout on the CPU runtime, a cube of
    /// `GPU_UNITS` = 128 units on the GPUs).
    pub fn resolve(self, info: &DeviceInfo, p: usize) -> PlaneWaveLayout {
        match self {
            Self::Auto if info.backend == BackendKind::Cuda && p >= CUDA_PLANE_WAVE_WIDE_FROM => {
                PlaneWaveLayout::Cube {
                    units: CUDA_PLANE_WAVE_WIDE_UNITS.min(info.max_units_per_cube.max(1)),
                }
            }
            Self::Auto => PlaneWaveLayout::default_for(info),
            Self::Cube { units } => PlaneWaveLayout::Cube { units },
        }
    }
}

impl DeviceLeafLayout {
    /// The kernel layout of this choice on the device `info` at degree p in `T`: for
    /// [`Auto`](DeviceLeafLayout::Auto) the default of `tetraleaf-kernels`
    /// (`LeafLayout::default_for`: the CPU layout on the CPU runtime, the cube layout of
    /// 64 units with tiles of up to 32 points on the GPUs).
    pub fn resolve<T: DeviceFloat>(self, info: &DeviceInfo, p: usize) -> LeafLayout {
        match self {
            Self::Auto => LeafLayout::default_for(info, p, T::FLOAT),
            Self::Cube { units, tile } => LeafLayout::Cube { units, tile },
            Self::Cpu => LeafLayout::Cpu,
        }
    }
}
