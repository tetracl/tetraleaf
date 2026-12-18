//! The settings of [`FmmBuilder`] that are enums (Helmholtz CHA.8, moved from `fmm.rs` unchanged): the
//! backend and the device path's layouts and choices ([`Backend`], [`DeviceP2pLayout`], [`DeviceLeafLayout`],
//! [`DeviceGemm`], [`DeviceGather`], [`DeviceReduction`], [`DevicePlaneWave`], [`DevicePlaneWaveLayout`],
//! [`OutputPass`]), the operator kinds of the host fallback ([`OperatorKind`]), the near rule
//! ([`NearRuleChoice`]) and the timing by kind ([`KindTiming`]). Each is re-exported at its path in
//! [`fmm`](super).

use super::*;

/// Where the operators of an FMM run (Phase 4; docs/design/device-path.md §3.3). Text
/// form, for command lines: `host`, `cpu`, `metal`, `cuda`.
///
/// The enum exists without the `gpu` feature, so that a host-only build names a device
/// backend and refuses it with [`SettingsError::BackendNotCompiled`] rather than failing
/// to compile. The device path is the `device` module (feature `gpu`).
///
/// ```
/// use tetraleaf_exec::fmm::Backend;
///
/// assert_eq!(Backend::default(), Backend::Host);
/// assert_eq!("metal".parse(), Ok(Backend::Metal));
/// assert_eq!(Backend::Cpu.to_string(), "cpu");
/// assert!(Backend::Host.is_compiled());
/// ```
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum Backend {
    /// The host path: [`LaplaceOperator`] on the calling thread or the `Fmm`'s pool.
    #[default]
    Host,
    /// The CubeCL CPU runtime (feature `cpu`): f32 and f64, the correctness backend.
    Cpu,
    /// Metal, wgpu with the MSL compiler (feature `metal`): f32 only.
    Metal,
    /// CUDA (feature `cuda`): f32 and f64; type-checked in CI, run by hand on an H100
    /// (Phase 4S).
    Cuda,
}

impl Backend {
    /// Every backend, in report order.
    pub const ALL: [Self; 4] = [Self::Host, Self::Cpu, Self::Metal, Self::Cuda];

    /// The text form: `host`, `cpu`, `metal` or `cuda`.
    pub fn name(self) -> &'static str {
        match self {
            Self::Host => "host",
            Self::Cpu => "cpu",
            Self::Metal => "metal",
            Self::Cuda => "cuda",
        }
    }

    /// True for every backend but [`Host`](Self::Host).
    pub fn is_device(self) -> bool {
        self != Self::Host
    }

    /// True if this build can run the backend: always for [`Host`](Self::Host), and for
    /// a device backend if its cargo feature is enabled.
    pub fn is_compiled(self) -> bool {
        match self {
            Self::Host => true,
            Self::Cpu => cfg!(feature = "cpu"),
            Self::Metal => cfg!(feature = "metal"),
            Self::Cuda => cfg!(feature = "cuda"),
        }
    }
}

impl fmt::Display for Backend {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.name())
    }
}

/// The layout of the device P2P kernel ([`FmmBuilder::device_p2p_layout`]; Phase 4 T6,
/// docs/design/device-path.md §6.2): the parallel mapping of the near field onto a
/// device, with the same formulation, order and results within the P2P contract in each.
/// Every layout gives the same bits from evaluation to evaluation. Ignored by
/// [`Backend::Host`].
///
/// The enum exists without the `gpu` feature, as [`Backend`] does.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum DeviceP2pLayout {
    /// By backend: the CPU layout on the CPU runtime, the cube layout of 64 units on
    /// Metal and CUDA.
    #[default]
    Auto,
    /// One cube of this many units per target leaf, sources staged through shared
    /// memory in tiles of as many sources (on the CPU runtime correctness only, at most
    /// one unit per core).
    Cube(u32),
    /// One plane per target leaf and this many planes per cube, each plane staging its
    /// own tile: for small leaves. Needs a device with one plane size.
    Plane(u32),
    /// Targets in vector lanes of the host's width, one unit per core, each a contiguous
    /// range of target leaves: the layout of the CPU runtime, whose units per cube
    /// `threads(n)` caps.
    Cpu,
}

/// The layout of the device leaf operators P2M, L2P, P2L and M2P
/// ([`FmmBuilder::device_leaf_layout`]; Phase 4 T7, docs/design/device-path.md §6.3): the
/// parallel mapping of the boxes and target leaves of a level onto a device, with the same
/// arithmetic and order, and so results within the leaf-operator bounds, in each. Every
/// layout gives the same bits from evaluation to evaluation. Ignored by [`Backend::Host`].
///
/// The enum exists without the `gpu` feature, as [`Backend`] does.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum DeviceLeafLayout {
    /// By backend: the CPU layout on the CPU runtime; on Metal and CUDA the cube layout of
    /// 64 units with tiles of 32 points, fewer where the shared memory holds fewer at p.
    #[default]
    Auto,
    /// One cube of `units` units per box (P2M, P2L: coefficient owners, the harmonics of
    /// `tile` points at a time staged in shared memory) or per target leaf (L2P, M2P: one
    /// unit per target point). On the CPU runtime correctness only, at most one unit per
    /// core.
    Cube {
        /// Units per cube, at least 1.
        units: u32,
        /// Points per tile of P2M and P2L, from 1 to `units`.
        tile: u32,
    },
    /// One unit per core, each a contiguous range of boxes or target leaves, no shared
    /// memory: the layout of the CPU runtime, whose units per cube `threads(n)` caps.
    Cpu,
}

/// The GEMM of the device translations M2M, L2L and dense M2L ([`FmmBuilder::device_gemm`];
/// Phase 4 T8 and T9, docs/design/device-path.md §6.4, §6.5). Every choice adds each
/// target's products in row order and gives the same bits from evaluation to evaluation.
/// Ignored by [`Backend::Host`].
///
/// The enum exists without the `gpu` feature, as [`Backend`] does.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum DeviceGemm {
    /// The default: for M2M and L2L the rule of the design, the library matmul (CMMA,
    /// named explicitly) in f32 at p ≥ 8 on a GPU where it accepts the level's shape and
    /// keeps f32 inputs, the hand-written kernel otherwise; for M2L the hand-written
    /// kernel. Decided per level call at build and reported.
    ///
    /// M2L departs from the design's rule (decided after Phase 4 T9): its library GEMM
    /// needs one shape per launch, so it pads each run of offsets to the run's widest
    /// batch, and on the M3 Max only 44–66% of the padded columns were useful on the C3.2
    /// cube and the Plummer sphere; there the hand-written kernel was faster on every
    /// level the library took (for example 3.5 ms against 5.5 ms on the cube's level 4 at
    /// p = 8). [`Library`](Self::Library) keeps the library M2L selectable.
    #[default]
    Auto,
    /// The design's rule for every translation, M2L included: the library matmul in f32
    /// at p ≥ 8 on a GPU where it accepts the level's shape and keeps f32 inputs, the
    /// hand-written kernel otherwise.
    Library,
    /// The hand-written kernel everywhere, in the backend's layout.
    HandWritten,
    /// The shared-memory-tiled hand-written kernel everywhere (Phase 6 T7, C6.1), in the
    /// backend's shared layout (`tetraleaf_kernels::translate::GemmLayout::shared_for`): the
    /// same accumulation order, so the bits of [`HandWritten`](Self::HandWritten). Where
    /// no step of it fits the device's shared memory, the backend's hand-written layout.
    Shared,
}

/// How the device's hand-written GEMM of M2M, L2L and dense M2L gets its input columns
/// ([`FmmBuilder::device_gather`]; Phase 6 T7, C6.1): a gather launch into a scratch the
/// GEMM reads, or the GEMM reading the multipoles or locals itself through the batch's
/// source indices. Both read the same values in the same order, so they give the same bits;
/// the library GEMM always gathers. Ignored by [`Backend::Host`].
///
/// The enum exists without the `gpu` feature, as [`Backend`] does.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum DeviceGather {
    /// The static rule by backend, precision and p, or the tuner's choice under
    /// [`DeviceGemm::Auto`] with a tuning cache (`tune::static_gather`).
    #[default]
    Auto,
    /// A gather launch per chunk (Phase 4's structure, device-path.md §6.4).
    Separate,
    /// The gather fused into the GEMM's loads: one launch fewer per chunk.
    Fused,
}

/// How the device's reduction of M2M and dense M2L finds a chunk's entries
/// ([`FmmBuilder::device_reduction`]; Phase 6 T7, C6.1). Both add the same products in the
/// same order, so they give the same bits. Ignored by [`Backend::Host`].
///
/// The enum exists without the `gpu` feature, as [`Backend`] does.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum DeviceReduction {
    /// Over the rows each chunk touches, from their first entry in it (listed at build):
    /// every entry once per level call, whatever the chunks.
    #[default]
    ByChunk,
    /// Over every row and its every entry once per chunk (Phase 4's reduction, kept for
    /// measurement and as the trusted counterpart).
    Walk,
}

/// How a device runs M2L under [`M2lStrategy::PlaneWave`]
/// ([`FmmBuilder::device_plane_wave`]; Helmholtz CH7.5b, docs/helmholtz/tasks/CH7.5b.md):
/// as `Dense`, with the dense tables the device path builds or loads (Phase 6 T13), or by
/// merge and shift on the device (`tetraleaf_kernels::plane_wave`, CONVENTIONS §3.14), which
/// approximates M2L as the host's `PlaneWave` does. Merge and shift is the default since
/// Helmholtz CH7.5c (docs/helmholtz/tasks/CH7.5c.md, signed off 2026-11-06: M2L 0.15–0.38×
/// the dense M2L's time on the H100, 0.40–0.51× on Metal at f32 p = 8 with its 1 GB budget;
/// tetraleaf-validate/results/helmholtz-ch7-5c.md). Ignored by [`Backend::Host`], by every other
/// strategy and with M2L on the host fallback. It applies to a named `PlaneWave` and, since
/// Helmholtz CH7.5e, to the device's [`M2lStrategy::Auto`] where its static rule resolves to
/// `PlaneWave` (CUDA, f64 p = 6–20 and f32 p = 6–10; `tune::static_strategy`).
///
/// The enum exists without the `gpu` feature, as [`Backend`] does.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum DevicePlaneWave {
    /// "PlaneWave, run as dense on the device": the device's output under `PlaneWave` is
    /// its output under `Dense`, bit for bit (the default until Helmholtz CH7.5c; the named
    /// opt-out since).
    Dense,
    /// Merge and shift on the device (the default): per level call and chunk of whole
    /// parents the four launches of `tetraleaf_kernels::plane_wave::m2l` (the `device` module
    /// docs, "Plane-wave M2L on the device").
    #[default]
    Kernels,
}

/// The layout of the device's plane-wave launches under [`DevicePlaneWave::Kernels`]
/// ([`FmmBuilder::device_plane_wave_layout`]; Helmholtz CH7.5c,
/// docs/helmholtz/tasks/CH7.5c.md). Every layout runs each item's chain in the same order,
/// so every layout gives the same bits. Ignored by [`Backend::Host`] and wherever
/// [`DevicePlaneWave::Kernels`] does not apply.
///
/// The enum exists without the `gpu` feature, as [`Backend`] does.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum DevicePlaneWaveLayout {
    /// By backend and p (Helmholtz CH7.5c, measured; `DevicePlaneWaveLayout::resolve`,
    /// feature `gpu`): the CPU layout on the CPU runtime; on Metal one cube of
    /// `tetraleaf_kernels::plane_wave::GPU_UNITS` (128) units per item; on CUDA 128 units to
    /// p = 12 and 256 from p = 13.
    #[default]
    Auto,
    /// One cube of `units` units per item, striding over its outputs, with shared memory
    /// for the outgoing and local steps; refused at build where the device allows fewer
    /// units per cube or has less shared memory than the layout needs at p. On the CPU
    /// runtime correctness only.
    Cube {
        /// Units per cube, at least 1.
        units: u32,
    },
}

/// Where the output pass of an evaluation runs ([`FmmBuilder::output_pass`]; Phase 4S T9,
/// decision 12): the pass that turns the leaf-ordered, leaf-scaled target output into φ
/// and ∇φ in the caller's order, dividing by 4π r_t and 4π r_t² in f64 and rounding once
/// to `T` (CONVENTIONS §3.1, §3.13, "Output"). Both passes give the same bits; the
/// [module documentation](super#the-output-pass-phase-4s-t9) describes them.
///
/// The enum exists without the `gpu` feature, as [`Backend`] does.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum OutputPass {
    /// The default: on the device where the backend is a device with f64 arithmetic (the
    /// CPU runtime, CUDA), on the host otherwise (the host path, Metal).
    #[default]
    Auto,
    /// On the host, on every backend: the host pass, which a device backend runs on the
    /// downloaded leaf-ordered output.
    Host,
    /// On the device: [`FmmBuilder::build`] refuses it on the host backend and on a device
    /// without f64 arithmetic (Metal) with [`SettingsError::OutputPassUnsupported`].
    Device,
}

/// The error of parsing a [`Backend`] from text it does not name.
#[derive(Clone, Debug, Error, PartialEq, Eq)]
#[error("`{text}` is not a backend; expected `host`, `cpu`, `metal` or `cuda`")]
pub struct UnknownBackend {
    /// The text that was parsed.
    pub text: String,
}

/// Parses the [`Display`](fmt::Display) form, whether or not the backend is compiled in.
impl FromStr for Backend {
    type Err = UnknownBackend;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        Self::ALL
            .into_iter()
            .find(|backend| backend.name() == s)
            .ok_or_else(|| UnknownBackend { text: s.to_owned() })
    }
}

/// One operator kind, for the placement of the device path and for reports
/// (docs/design/device-path.md §7.1).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum OperatorKind {
    /// P2M.
    P2m,
    /// M2M, both passes.
    M2m,
    /// M2L.
    M2l,
    /// P2L.
    P2l,
    /// L2L.
    L2l,
    /// L2P.
    L2p,
    /// M2P.
    M2p,
    /// P2P.
    P2p,
}

impl OperatorKind {
    /// Every kind, in the order of the operator interface.
    pub const ALL: [Self; 8] = [
        Self::P2m,
        Self::M2m,
        Self::M2l,
        Self::P2l,
        Self::L2l,
        Self::L2p,
        Self::M2p,
        Self::P2p,
    ];

    /// The name: `P2M`, `M2M`, …
    pub fn name(self) -> &'static str {
        match self {
            Self::P2m => "P2M",
            Self::M2m => "M2M",
            Self::M2l => "M2L",
            Self::P2l => "P2L",
            Self::L2l => "L2L",
            Self::L2p => "L2P",
            Self::M2p => "M2P",
            Self::P2p => "P2P",
        }
    }
}

impl fmt::Display for OperatorKind {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.name())
    }
}

/// Which W and X pairs between two leaves run as near pairs, by P2P (Phase 6 T12, C6.9;
/// [The near rule](super#the-near-rule-c69), [`FmmBuilder::near_rule`]).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub enum NearRuleChoice {
    /// No near rule (the default until Phase 6 T11): M2P and P2L for every W and X pair,
    /// the plan of `Plan::new`.
    Off,
    /// The default since Phase 6 T11 (decision 7 of docs/phase6/README.md). The crossovers
    /// of the FMM's [`CostModel`] ([`Fmm::cost_model`]): a W pair converts
    /// where its source leaf holds fewer than N_W = α_M2P / α_P2P sources, an X pair where
    /// its target leaf holds fewer than N_X = α_P2L / α_P2P targets
    /// ([`CostModel::near_crossovers`]; docs/design/optimisation.md §8a.2).
    #[default]
    CostModel,
    /// Named crossovers, for tests and sweeps: a W pair converts where its source leaf
    /// holds fewer than `w` sources, an X pair where its target leaf holds fewer than `x`
    /// targets. `f64::INFINITY` converts every such pair, 0 none.
    Crossovers {
        /// N_W, in source points.
        w: f64,
        /// N_X, in target points.
        x: f64,
    },
}

impl NearRuleChoice {
    /// The crossovers [N_W, N_X] of the rule under `model`, or `None` when it is off.
    pub fn crossovers(self, model: &CostModel) -> Option<[f64; 2]> {
        match self {
            Self::Off => None,
            Self::CostModel => Some(model.near_crossovers()),
            Self::Crossovers { w, x } => Some([w, x]),
        }
    }
}

impl fmt::Display for NearRuleChoice {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Off => f.write_str("off"),
            Self::CostModel => f.write_str("cost model"),
            Self::Crossovers { w, x } => write!(f, "crossovers W {w}, X {x}"),
        }
    }
}

/// How [`Fmm::evaluate`] times its level calls by operator kind
/// ([`FmmBuilder::kind_timings`], [`StageTimings::kinds`]; Phase 4S T5), for reports only.
///
/// Every level call passes through one place, the operator of the evaluator, which in a
/// mode other than `Off` times each call whose view has an entry and adds its time to its
/// kind and level ([`KindTimings`]); a call with an empty view does nothing, and is neither
/// timed nor counted. An evaluation makes at most 148 such calls (eight kinds, levels 0 to
/// 16, M2M in two passes): 14 on the uniform level-4 tree of the C3.2 gate, 3–119 on the
/// trees of `tests/mpi_exec.rs`. In every mode the output is the same bit for bit: no
/// call or launch moves, and no kind changes where it runs.
///
/// The modes compose with [`FmmBuilder::synchronous_stages`] and
/// [`FmmBuilder::device_timestamps`]: each adds its own syncs or windows, and none implies
/// another.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum KindTiming {
    /// No timing: the default. The evaluation adds no timer, sync or window; each level
    /// call checks the mode and is delegated.
    #[default]
    Off,
    /// Every call timed by the host clock on the calling thread, one `Instant::now` pair
    /// per call, the only cost on the host path. There the call is synchronous already
    /// (with threads, the rayon pool joins before it returns), so its time is its whole
    /// run; on the C3.2 tree at p = 6 and one thread the kinds add up to 0.9999 of the
    /// stages that call them.
    ///
    /// On a device backend `Fmm` syncs the device after every call (on the device or the
    /// host fallback), and once after the charge upload so that the first call starts on
    /// an idle device: one sync per call plus one per evaluation, besides the evaluation's
    /// own (and those of `synchronous_stages`, if set). A call's time is then the wall
    /// time of its device work, its enqueueing and one sync; the sum over the kinds
    /// exceeds what an evaluation without the syncs spends by about the sync cost times
    /// the calls. Report-only, never the default; on the CPU runtime the only mode, and on
    /// Metal the one whose kinds are a breakdown.
    Synchronous,
    /// Every call of a kind on the device timed by the device itself: one timing window
    /// per call (`tetraleaf_kernels::Device::open_window`), with no sync, read after the
    /// evaluation's download. Device time only: no launch, enqueue or sync time. A kind on
    /// the host fallback is timed by the host clock, and so includes the wait of its first
    /// download for the device work queued before it.
    ///
    /// Only where the device times on itself (Metal with timestamp queries, CUDA by
    /// events): [`FmmBuilder::build`] refuses it on the host and on the CPU runtime with
    /// [`SettingsError::KindTimingUnsupported`]. Each window flushes the queued work on
    /// Metal, which adds enqueue time to the evaluation.
    ///
    /// **Not a breakdown on Metal.** There the windows of neighbouring calls overlap and
    /// misattribute the device's time between calls (Phase 4S T5, the M3 Max, f32, the
    /// uniform cube at N = 10⁵, p = 8): M2L 0.25 ms against 6.15 ms with `Synchronous`
    /// and L2P 4.67 ms against 0.37 ms (medians of ten); in every evaluation the call
    /// windows of some stage added up to more than that stage's own window, and their sum
    /// ranged from 0.71 to 1.59 of the evaluation's wall time. Use `Synchronous` there.
    ///
    /// **A breakdown on CUDA** (one stream, events in order; Phase 4S T5, locust's H100,
    /// the same cube in f32 and f64): the call windows of every stage added up to less
    /// than its own window in every evaluation (f32 downward 1.64 ms of calls in a 1.65 ms
    /// span), and per kind they lie at or below the `Synchronous` times, which carry a sync
    /// each (f32 M2L 1.48 ms against 1.56 ms, P2P 0.31 against 0.33 ms; medians of ten).
    Device,
}

impl fmt::Display for KindTiming {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Off => "off",
            Self::Synchronous => "synchronous, a sync after each call on a device",
            Self::Device => "device timestamps, one window per device call",
        })
    }
}
