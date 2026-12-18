//! The device path's reports (Helmholtz CHA.8, moved from `device.rs` unchanged): [`DeviceCounters`],
//! [`DeviceReport`] and the reports of its tables, level calls and stage timing. Each is re-exported at its
//! path in [`device`](super); the transfer accounting ([`DataKind`], [`Traffic`]) stays there.

use super::*;

/// The transfers, launches and syncs of a device operator: of its build and of the last
/// evaluation ([module documentation](super#transfer-accounting)).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct DeviceCounters {
    /// Everything from opening the device to the end of the build (allocations zero
    /// their buffers by a kernel, so the build launches too).
    pub build: Counters,
    /// Everything from the evaluator's `reset` (`HostData::Reset`) to
    /// [`read_output`](DeviceOperator::read_output) of the last evaluation, its stage
    /// syncs and (Phase 5 T8) its exchanges included.
    pub evaluation: Counters,
    /// The transfers of the build by kind of data.
    pub build_traffic: TrafficByData,
    /// The transfers of the last evaluation by kind of data.
    pub evaluation_traffic: TrafficByData,
    /// The uploads of [`DataKind::ReceivedMultipoles`] of the last evaluation by level
    /// (Phase 5 T8): one per level with a ghost box, none on one rank.
    pub received_levels: [Traffic; MAX_LEVELS],
    /// The upward reduction of the last evaluation by level (Phase 5S T6): the downloads
    /// of [`DataKind::SentReduction`] (one per level at which the rank sends) and the
    /// uploads of [`DataKind::ReceivedReduction`] (one per level at which it receives);
    /// none on one rank.
    pub reduction_levels: [Traffic; MAX_LEVELS],
}

/// A table family uploaded to the device, for [`DeviceReport`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct DeviceTable {
    /// The family: `M2M`, `L2L`, `M2L`, `M2L (expanded from the classes)` or
    /// `M2L (rotation)`, and the library copies.
    pub name: &'static str,
    /// The number of matrices; for the rotation tables, the offsets they translate
    /// across.
    pub matrices: usize,
    /// The bytes on the device.
    pub bytes: u64,
}

/// One device level call of M2M, L2L (T8) or M2L (T9), fixed at build, for
/// [`DeviceReport`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct TranslationReport {
    /// [`OperatorKind::M2m`], [`OperatorKind::L2l`] or [`OperatorKind::M2l`].
    pub kind: OperatorKind,
    /// The pass of an M2M call; `None` for L2L and M2L.
    pub pass: Option<UpwardPass>,
    /// The level of the call (of the parents for M2M, of the children for L2L, of the
    /// targets and sources for M2L).
    pub level: usize,
    /// The pairs of the view.
    pub pairs: usize,
    /// The GEMM that runs.
    pub gemm: Gemm,
    /// The layout of the gathered inputs and products: box-major (T12: coefficient-major
    /// is an option of `tetraleaf-kernels` that the tuner does not register, `tune`).
    pub orientation: Orientation,
    /// The chunk budget in bytes (T12: the default unless set or tuned).
    pub budget: u64,
    /// How the GEMM gets its input columns (Phase 6 T7): the choice's for the
    /// hand-written kernel, [`Gather::Separate`] for the library.
    pub gather: Gather,
    /// How the reduction finds a chunk's entries (Phase 6 T7).
    pub reduction: Reduction,
    /// The chunks: three launches each, two with the fused gather
    /// ([`launches`](Self::launches)).
    pub chunks: usize,
    /// The columns the GEMMs compute over the chunks: the pairs with the hand-written
    /// kernel, and with the library also its padding columns
    /// ([`GroupedPlan::gemm_columns`]).
    pub gemm_columns: usize,
    /// Why the library does not run where the rule would choose it
    /// ([`GroupedPlan::library_rejection`]).
    pub library_rejection: Option<String>,
}

impl TranslationReport {
    /// The launches of the level call: three per chunk (gather, GEMM, reduction or
    /// scatter-add), two with the fused gather (Phase 6 T7).
    pub fn launches(&self) -> usize {
        self.chunks
            * match self.gather {
                Gather::Separate => 3,
                Gather::Fused => 2,
            }
    }
}

/// One device level call of rotation M2L (T10), fixed at build, for [`DeviceReport`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RotationReport {
    /// The level of the targets and sources.
    pub level: usize,
    /// The pairs of the view.
    pub pairs: usize,
    /// The rows with a pair: the cubes of the cube layout.
    pub rows: usize,
}

/// One device level call of the plane-wave M2L (Helmholtz CH7.5b), fixed at build, for
/// [`DeviceReport`]: its chunks of whole parents, each four launches of
/// `tetraleaf_kernels::plane_wave::m2l` (fewer for a step without items), and the items over
/// its chunks, m per box with m vectors.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PlaneWaveReport {
    /// The level of the targets and sources.
    pub level: usize,
    /// The pairs of the view, m per pair of the plan.
    pub pairs: usize,
    /// The chunks of whole parents within the budget.
    pub chunks: usize,
    /// The launches of the level call.
    pub launches: usize,
    /// The sources over the chunks, each with six wave blocks (a source shared by two
    /// chunks counts twice).
    pub sources: usize,
    /// The accumulators over the chunks.
    pub accumulators: usize,
    /// The incoming blocks over the chunks.
    pub incoming: usize,
    /// The local items over the chunks.
    pub locals: usize,
}

/// How [`StageTimings`](crate::fmm::StageTimings) time the stages of a device
/// evaluation (docs/design/device-path.md §8.3), fixed at build.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum StageTiming {
    /// One timing window per stage with device work, timed by the device itself and read
    /// after the evaluation's one download: no sync of its own
    /// ([`FmmBuilder::device_timestamps`](crate::fmm::FmmBuilder::device_timestamps), on
    /// Metal and CUDA; opt-in).
    DeviceTimestamps,
    /// A sync after the charge upload and after every stage
    /// ([`FmmBuilder::synchronous_stages`](crate::fmm::FmmBuilder::synchronous_stages)):
    /// each stage timed whole on the host.
    Synchronous,
    /// The host clock only, which times the enqueueing of each stage: the default, and on
    /// the CPU runtime also with `device_timestamps(true)`, since its timing windows wait
    /// for it.
    #[default]
    Enqueue,
}

impl fmt::Display for StageTiming {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::DeviceTimestamps => "device timestamps, one window per stage, no sync",
            Self::Synchronous => "synchronous stages, a sync after each",
            Self::Enqueue => "host clock, enqueue time only",
        })
    }
}

/// What a device operator runs on and how, fixed at build, for reports.
#[derive(Debug)]
pub struct DeviceReport {
    /// The device.
    pub info: DeviceInfo,
    /// Where each operator kind runs, in [`OperatorKind::ALL`] order.
    pub placement: [Placement; 8],
    /// The kinds the builder asked to run on the host ([`FmmBuilder::host_fallback`]).
    ///
    /// [`FmmBuilder::host_fallback`]: crate::fmm::FmmBuilder::host_fallback
    pub requested_fallback: Vec<OperatorKind>,
    /// The resolved M2L strategy of the host operator; [`strategy_name`](Self::strategy_name)
    /// says how the device runs it.
    pub strategy: M2lStrategy,
    /// The table families on the device.
    pub tables: Vec<DeviceTable>,
    /// What the table cache did for the tables the device needs beyond the host's (the
    /// dense octant tables under `Rotation`); empty without a cache or without such
    /// tables.
    pub cache_outcomes: Vec<(TableKind, CacheOutcome)>,
    /// The cap on the units per cube of the CPU runtime's launches, `threads(n)`;
    /// `None` on the GPU backends.
    pub cpu_units: Option<u32>,
    /// The layout of the device P2P kernel (T6), fixed at build: by default the CPU
    /// layout on the CPU runtime and the cube layout on the GPUs
    /// ([`FmmBuilder::device_p2p_layout`](crate::fmm::FmmBuilder::device_p2p_layout)).
    pub p2p_layout: P2pLayout,
    /// The layout of the device leaf operators P2M, L2P, P2L and M2P (T7), fixed at
    /// build for the FMM's degree and precision: by default the CPU layout on the CPU
    /// runtime and the cube layout on the GPUs
    /// ([`FmmBuilder::device_leaf_layout`](crate::fmm::FmmBuilder::device_leaf_layout)).
    pub leaf_layout: LeafLayout,
    /// The layout of the hand-written GEMM of the device translations (T8, T9), fixed at
    /// build for the FMM's degree: by default the CPU layout on the CPU runtime and the
    /// cube layout on the GPUs ([`GemmLayout::default_for`]).
    pub gemm_layout: GemmLayout,
    /// The device level calls of M2M, L2L and (under `Dense` and `Classes`) M2L with a
    /// pair, in the order local M2M, global M2M, L2L, M2L and by level: the GEMM and
    /// chunks of each (T8, T9).
    pub translations: Vec<TranslationReport>,
    /// The layout of the device rotation M2L (T10), fixed at build for the FMM's degree:
    /// by default the CPU layout on the CPU runtime and the cube layout of (p + 1)² units,
    /// rounded up to the plane size, on the GPUs ([`RotationLayout::default_for`]).
    pub rotation_layout: RotationLayout,
    /// The device level calls of rotation M2L with a pair, under `Rotation`, by level:
    /// one launch each (T10).
    pub rotations: Vec<RotationReport>,
    /// How the device runs M2L under `PlaneWave` (Helmholtz CH7.5b): the builder's
    /// [`DevicePlaneWave`] where it applies (`PlaneWave` with M2L on the device),
    /// [`DevicePlaneWave::Dense`] otherwise.
    pub plane_wave: DevicePlaneWave,
    /// The layout of the device plane-wave M2L (Helmholtz CH7.5b): by default by backend
    /// and p ([`DevicePlaneWaveLayout::resolve`]: the CPU layout on the CPU runtime, a cube
    /// of 128 units on Metal and on CUDA to p = 12, of 256 on CUDA from p = 13), or the cube
    /// that
    /// [`FmmBuilder::device_plane_wave_layout`](crate::fmm::FmmBuilder::device_plane_wave_layout)
    /// names (Helmholtz CH7.5c). It runs only where [`plane_wave`](Self::plane_wave) is
    /// [`DevicePlaneWave::Kernels`].
    pub plane_wave_layout: PlaneWaveLayout,
    /// The device level calls of the plane-wave M2L with a pair, under `PlaneWave` with
    /// [`DevicePlaneWave::Kernels`], by level (Helmholtz CH7.5b).
    pub plane_waves: Vec<PlaneWaveReport>,
    /// The bytes of the plane-wave scratch, the widest chunk's (Helmholtz CH7.5b); 0
    /// without plane-wave level calls.
    pub plane_wave_scratch_bytes: u64,
    /// The bytes of the translation scratch: the gathered inputs and the products of
    /// the widest chunk (T8, T9).
    pub scratch_bytes: u64,
    /// The bytes of every buffer the operator allocates on the device, as summed for the
    /// check before allocating, less what tuning released after it (T12).
    pub memory_needed: u64,
    /// The bytes the device reported as available before the allocation, `None` if the
    /// backend reports no limit; the check was then skipped.
    pub memory_available: Option<u64>,
    /// How the stages of an evaluation are timed: by the host clock, unless
    /// `synchronous_stages` asks for a sync per stage or `device_timestamps` for timing
    /// windows (where the device times on itself).
    pub stage_timing: StageTiming,
    /// What the tuner did (T12, [`crate::tune`]): every decision of the build, with its
    /// source (the static rule, the cache, or tuned now) and the candidates' times; `None`
    /// only before the points are loaded.
    pub tuning: Option<TuningReport>,
    /// Where the output pass runs (Phase 4S T9, [`OutputPass`]): on the device
    /// (`tetraleaf_kernels::movement::gather_output`) where it does f64 arithmetic unless
    /// `FmmBuilder::output_pass` asks for the host, on the host otherwise.
    pub output_pass: Placement,
    /// The bytes the operator holds on the host as mirrors of host-fallback calls: the
    /// multipoles and the locals with any kind on the host, and the target output (o N_t
    /// values) with L2P, M2P or P2P on the host; 0 with every kind on the device. The
    /// evaluation's download lands in CubeCL's host memory, not here (Phase 4S T11).
    pub host_mirror_bytes: u64,
    /// Where the rank sits among the ranks and on its node, which shares the device
    /// (Phase 5 T8).
    pub ranks: RankPlacement,
    /// The bytes of the exchanges' packed buffers and their column lists (Phase 5 T8,
    /// docs/design/distributed-fmm.md §7.3): the sent multipoles, the received boxes of
    /// the replicated top, one level's received ghost multipoles, one reduction level's
    /// sent multipoles and received children (Phase 5S T6); 0 on one rank. Part of
    /// [`memory_needed`](Self::memory_needed).
    pub exchange_bytes: u64,
    /// The bytes of the ghost slots in the device stores: the multipoles and locals of the
    /// ghost boxes and the source chunks of the ghost leaves, which the plan's layouts hold
    /// (Phase 5 T8); 0 on one rank. Part of [`memory_needed`](Self::memory_needed).
    pub ghost_bytes: u64,
    /// The charge vectors of every evaluation (Phase 6 T5; `FmmBuilder::vectors`): the
    /// stores, the transfers and the grouped views carry m of each ([module
    /// documentation](super#several-charge-vectors-phase-6-t5)).
    pub vectors: usize,
}

impl DeviceReport {
    /// Where `kind` runs.
    pub fn placement(&self, kind: OperatorKind) -> Placement {
        self.placement[kind as usize]
    }

    /// How the device runs the strategy (device-path.md §6.6, §6.8): `Dense`, "Classes,
    /// run as dense on the device" (the 316 tables of `M2lClasses::expand` on the device,
    /// the class tables on the host for the fallback), `Rotation` (the rotation kernel,
    /// T10), "Batched, run as dense on the device" (the dense tables, whose device M2L
    /// is already a product per level; Phase 6 T2), or "PlaneWave, run as dense on the
    /// device" (dense tables the device path builds or loads; Phase 6 T13), or with
    /// [`DevicePlaneWave::Kernels`] "PlaneWave, merge and shift on the device" (Helmholtz
    /// CH7.5b); with M2L on the host fallback by request, the strategy and "M2L on the
    /// host fallback".
    pub fn strategy_name(&self) -> String {
        match (self.strategy, self.placement(OperatorKind::M2l)) {
            (M2lStrategy::Dense, Placement::Device) => "Dense".to_owned(),
            (M2lStrategy::Classes, Placement::Device) => {
                "Classes, run as dense on the device".to_owned()
            }
            (M2lStrategy::Rotation, Placement::Device) => "Rotation".to_owned(),
            (M2lStrategy::Batched, Placement::Device) => {
                "Batched, run as dense on the device".to_owned()
            }
            (M2lStrategy::PlaneWave, Placement::Device) => match self.plane_wave {
                DevicePlaneWave::Dense => "PlaneWave, run as dense on the device".to_owned(),
                DevicePlaneWave::Kernels => "PlaneWave, merge and shift on the device".to_owned(),
            },
            (strategy, _) => format!("{strategy:?}, M2L on the host fallback"),
        }
    }

    /// The device level calls of `kind`.
    pub fn translations_of(&self, kind: OperatorKind) -> impl Iterator<Item = &TranslationReport> {
        self.translations.iter().filter(move |t| t.kind == kind)
    }
}

impl fmt::Display for DeviceReport {
    /// A few lines: the device, the placement, the tables and the memory.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        writeln!(f, "device: {}", self.info)?;
        if self.vectors > 1 {
            writeln!(f, "charge vectors: {}", self.vectors)?;
        }
        let placement: Vec<String> = OperatorKind::ALL
            .iter()
            .map(|&kind| format!("{kind} {}", self.placement(kind)))
            .collect();
        writeln!(f, "placement: {}", placement.join(", "))?;
        let tables: Vec<String> = self
            .tables
            .iter()
            .map(|t| format!("{} ({} matrices, {} B)", t.name, t.matrices, t.bytes))
            .collect();
        writeln!(
            f,
            "strategy {}; tables on the device: {}",
            self.strategy_name(),
            if tables.is_empty() {
                "none".to_owned()
            } else {
                tables.join(", ")
            }
        )?;
        writeln!(f, "P2P layout: {}", self.p2p_layout)?;
        writeln!(f, "leaf-operator layout: {}", self.leaf_layout)?;
        for (name, kinds) in [
            ("M2M/L2L", &[OperatorKind::M2m, OperatorKind::L2l][..]),
            ("M2L", &[OperatorKind::M2l][..]),
        ] {
            let calls: Vec<&TranslationReport> = self
                .translations
                .iter()
                .filter(|t| kinds.contains(&t.kind))
                .collect();
            if calls.is_empty() {
                continue;
            }
            let library = calls.iter().filter(|t| t.gemm == Gemm::Library).count();
            let chunks: usize = calls.iter().map(|t| t.chunks).sum();
            writeln!(
                f,
                "{name}: {} level calls in {chunks} chunks, the library GEMM in {library}, \
                 the hand-written {} in the others",
                calls.len(),
                self.gemm_layout,
            )?;
            for t in calls.iter().filter(|t| {
                t.orientation != Orientation::BoxMajor
                    || t.budget != default_scratch_bytes(&self.info)
                    || matches!(t.gemm, Gemm::HandWritten(l) if l != self.gemm_layout)
            }) {
                writeln!(
                    f,
                    "  {} level {}: {}, {}, {} MB",
                    t.kind,
                    t.level,
                    t.gemm,
                    t.orientation,
                    t.budget >> 20
                )?;
            }
        }
        if !self.rotations.is_empty() {
            let pairs: usize = self.rotations.iter().map(|r| r.pairs).sum();
            writeln!(
                f,
                "M2L: rotation in {} level calls of {pairs} pairs, one launch each, layout {}",
                self.rotations.len(),
                self.rotation_layout
            )?;
        }
        if !self.plane_waves.is_empty() {
            let chunks: usize = self.plane_waves.iter().map(|r| r.chunks).sum();
            let pairs: usize = self.plane_waves.iter().map(|r| r.pairs).sum();
            writeln!(
                f,
                "M2L: plane waves in {} level calls of {pairs} pairs, {chunks} chunks, layout \
                 {}, scratch {} B",
                self.plane_waves.len(),
                self.plane_wave_layout,
                self.plane_wave_scratch_bytes
            )?;
        }
        if !self.translations.is_empty() {
            writeln!(f, "translation scratch: {} B", self.scratch_bytes)?;
        }
        let r = &self.ranks;
        writeln!(
            f,
            "rank {} of {}, local rank {} of {} on the node, each opening the node's device",
            r.rank, r.ranks, r.local_rank, r.local_ranks
        )?;
        if r.ranks > 1 {
            writeln!(
                f,
                "exchange buffers: {} B; ghost slots: {} B",
                self.exchange_bytes, self.ghost_bytes
            )?;
        }
        if let Some(units) = self.cpu_units {
            if (units as usize) < r.threads {
                writeln!(
                    f,
                    "CPU runtime: at most {units} units per cube (threads({}) capped at {} \
                     cores / {} ranks on the node)",
                    r.threads, r.cores, r.local_ranks
                )?;
            } else {
                writeln!(f, "CPU runtime: at most {units} units per cube")?;
            }
        }
        writeln!(f, "stage timing: {}", self.stage_timing)?;
        writeln!(f, "output pass: {}", self.output_pass)?;
        if let Some(tuning) = &self.tuning {
            writeln!(f, "{tuning}")?;
        }
        if r.follows_rank0 {
            writeln!(
                f,
                "tuning: rank 0 tunes; this rank takes its M2L strategy and the static rule"
            )?;
        }
        match self.memory_available {
            Some(available) => write!(
                f,
                "device memory: {} B needed, {available} B available",
                self.memory_needed
            ),
            None => write!(
                f,
                "device memory: {} B needed; the backend reports no limit, not checked",
                self.memory_needed
            ),
        }
    }
}
