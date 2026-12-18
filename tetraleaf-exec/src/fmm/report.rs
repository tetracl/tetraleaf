//! The reports of an [`Fmm`] (Helmholtz CHA.8, moved from `fmm.rs` unchanged): where the operator kinds
//! ran ([`Placement`]), the near rule's ([`NearRuleReport`]), the wall times of the build and the
//! evaluation ([`BuildTimings`], [`StageTimings`], [`KindTime`], [`KindTimings`], [`DeviceStage`],
//! [`DeviceStageTimings`]) and the sizes and traffic of the lists and exchanges ([`ListSizes`],
//! [`ExchangeSizes`], [`ExchangeTraffic`]). Each is re-exported at its path in [`fmm`](super).

use super::*;

/// Where an operator kind runs ([`Fmm::placement`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Placement {
    /// On the host: the host path, or the host fallback of a device backend.
    Host,
    /// On the device, by a kernel of `tetraleaf-kernels`.
    Device,
}

impl fmt::Display for Placement {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Host => "host",
            Self::Device => "device",
        })
    }
}

/// The near rule of an [`Fmm`] and what it converted on this rank ([`Fmm::near_rule`];
/// Phase 6 T12).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct NearRuleReport {
    /// The setting ([`FmmBuilder::near_rule`]).
    pub choice: NearRuleChoice,
    /// The crossovers [N_W, N_X] the plan was built with, in points; `None` when off.
    pub crossovers: Option<[f64; 2]>,
    /// The W and X pairs between leaves of this rank's plan, and those converted (all
    /// zero when off).
    pub pairs: NearPairs,
}

/// The wall time of each step of [`FmmBuilder::build`] on this rank, for reports only.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct BuildTimings {
    /// Steps 1–3: validation and the domain.
    pub domain: Duration,
    /// `Octree::new`, with the keys of the points.
    pub octree: Duration,
    /// `Plan::new`; with the near rule (Phase 6 T12, [`FmmBuilder::near_rule`]) also the
    /// points per leaf, the W rows' ghost leaves' source counts and the plan with the rule
    /// (collective).
    pub plan: Duration,
    /// The second cut (Phase 5S T7, [`FmmBuilder::work_cut`]): the points per leaf and
    /// the ghost leaves' source counts (collective), the work per block, the
    /// repartition of the octree (collective) and the second `Plan::new` (with the near
    /// rule, its counts and the plan with the rule again); zero without it.
    pub cut: Duration,
    /// Steps 5 and 6 (Phase 5 T6): the two redistributions of the points to the ranks
    /// that own their leaves (sources and targets: `Redistribution::new` and the forward
    /// of the coordinates, collective, with the wait for other ranks), the radii of the
    /// local leaves and the output order.
    pub redistribute: Duration,
    /// Building or loading the tables.
    pub tables: Duration,
    /// The operator and `Evaluator::new` (stores and exchanges: since Phase 5S T5 the
    /// upward reduction's per level and the replicated top's, with the all-reduce and
    /// all-gathers that choose R; no part of its own).
    pub evaluator: Duration,
    /// Step 8: the leaf-scaled coordinates.
    pub load: Duration,
    /// With a device backend: opening the device, the tuning (Phase 4 T12; with
    /// [`FmmBuilder::tuning_cache`]), the device operator (its tables and uploads) and the
    /// upload of the points; zero on the host.
    pub device: Duration,
}

impl BuildTimings {
    /// The sum of all steps.
    pub fn total(&self) -> Duration {
        self.domain
            + self.octree
            + self.plan
            + self.cut
            + self.redistribute
            + self.tables
            + self.evaluator
            + self.load
            + self.device
    }
}

/// The wall time of each stage of one [`Fmm::evaluate`] on this rank, for reports only.
///
/// The six evaluator stages are those of `tetraleaf_plan::evaluator`; the collective ones
/// include the time spent waiting for other ranks.
///
/// With a device backend each stage is timed on the host as it is called, which
/// measures the time to *enqueue* its launches, not their run time: the device's work
/// shows in [`output`](Self::output), which contains the evaluation's one waiting
/// download (docs/design/device-path.md §8.3). Two ways to time the device's work:
/// - [`device`](Self::device): with [`FmmBuilder::device_timestamps`], where the device
///   times on itself (Metal, CUDA), the span of each stage on the device, from one timing
///   window per stage, without a sync;
/// - [`FmmBuilder::synchronous_stages`] waits for the device after every stage, so that
///   each stage is timed whole on the host, at the cost of a sync per stage (the only
///   way on the CPU runtime).
///
/// Host-fallback calls wait for the device themselves (their downloads).
///
/// With [`FmmBuilder::kind_timings`] (Phase 4S T5), [`kinds`](Self::kinds) holds the time
/// of every level call by operator kind and level ([`KindTimings`]), and
/// [`remainder`](Self::remainder) what the stages spent outside the level calls.
///
/// With [`FmmBuilder::overlap`] (Phase 5 T9) the evaluator runs two overlapped stages in
/// place of stages 1–5, and the five fields are their parts, so that the two paths compare
/// and [`total`](Self::total) is still the wall time: [`upward_local`](Self::upward_local),
/// [`upward_global`](Self::upward_global) and [`downward`](Self::downward) the same work as
/// in the blocking path (level calls, the reduction, the all-gather of the replicated top
/// and their events), and
/// [`exchange_sources`](Self::exchange_sources) and
/// [`exchange_multipoles`](Self::exchange_multipoles) the rest of each overlapped stage:
/// packing, posting, the `test` calls, the waits, unpacking and the exchanges' events.
/// [`overlap`](Self::overlap) has the times of the exchanges themselves: from post to
/// completion, the exposed wait and the `test` calls, the wait per level and the
/// all-gather of the top ([`OverlapTimes`], docs/design/distributed-fmm.md §8.6).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct StageTimings {
    /// Moving the charges to the ranks that own their sources, into leaf order: the
    /// forward of the sources' `Redistribution` (every rank: point to point along its
    /// routes since Phase 5S T8, one all-to-all-v before, with the wait for other ranks;
    /// Phase 5 T6, docs/design/distributed-fmm.md §4.4).
    pub forward_charges: Duration,
    /// Writing the charges, in leaf order, into the host's source chunks (on a device only
    /// with P2M, P2L or P2P on the host fallback), on the `Fmm`'s pool when it has one
    /// (Phase 4S T9); with a device backend also zeroing the device stores and uploading
    /// and scattering the charges.
    pub load: Duration,
    /// Stage 1: the source exchange (collective). With overlap, the time of the first
    /// overlapped stage outside the level calls of stage 2.
    pub exchange_sources: Duration,
    /// Stage 2: P2M and the local M2M. With overlap, their level calls.
    pub upward_local: Duration,
    /// Stage 3: the upward reduction and the global M2M of the owned `Global` boxes, then
    /// the all-gather of the replicated top (collective; Phase 5S T5). With overlap, the
    /// same, inside the second overlapped stage. [`reduction`](Self::reduction) and
    /// [`replicated_top`](Self::replicated_top) are parts of it.
    pub upward_global: Duration,
    /// The part of [`upward_global`](Self::upward_global) spent in the upward reduction
    /// (Phase 5S T6; docs/design/scale-out.md §4.2): summed over the reduction levels,
    /// from the level's `SendReduction` event to the end of its `ReceivedReduction`, so
    /// the events (on a device the gather and download of the multipoles sent and the
    /// upload and scatter of the children received), the exchange of the level and the
    /// wait for other ranks; with overlap the posting of the level's sends and the wait
    /// for it. Zero on one rank, where no level is a reduction level. Not added to
    /// [`total`](Self::total).
    pub reduction: Duration,
    /// The part of [`upward_global`](Self::upward_global) spent on the replicated top
    /// (Phase 5S T6; docs/design/scale-out.md §4.3): its all-gather (collective, with the
    /// wait for other ranks; with overlap [`OverlapTimes::top_gather`]) and the
    /// `ReceivedTop` event (on a device the upload and scatter of the top). Not added to
    /// [`total`](Self::total).
    pub replicated_top: Duration,
    /// Stage 4: the multipole exchange (collective). With overlap, the time of the second
    /// overlapped stage outside stages 3 and 5.
    pub exchange_multipoles: Duration,
    /// Stage 5: L2L, M2L and P2L. With overlap, their level calls.
    pub downward: Duration,
    /// Stage 6: L2P, M2P and P2P.
    pub evaluate_leaves: Duration,
    /// The output pass: scaling the target output of the targets this rank owns, in leaf
    /// order, on the host or on the device ([`OutputPass`]; Phase 4S T9), and with a device
    /// backend downloading it ([`download`](Self::download)).
    pub output: Duration,
    /// Moving the output back to the ranks and the order the caller passed the targets in:
    /// the backward of the targets' `Redistribution` (every rank: point to point along
    /// its routes, with the wait for other ranks) and the copy into the [`Output`] (Phase 5 T6,
    /// docs/design/distributed-fmm.md §4.4).
    pub backward_output: Duration,
    /// With a device backend: the part of [`output`](Self::output) spent in
    /// `read_output`, the evaluation's one download and its sync, by the host clock
    /// (Phase 4S T9). It is the evaluation's one wait for the device, so in a default
    /// evaluation it also holds the device work still queued. Zero on the host.
    /// `output` less `download` is the host's part of the output pass.
    pub download: Duration,
    /// With a device backend that times on the device: the device time of each stage
    /// with device work ([`FmmBuilder::device_timestamps`]); `None` otherwise.
    pub device: Option<DeviceStageTimings>,
    /// The time of every level call by operator kind and level
    /// ([`FmmBuilder::kind_timings`], [`KindTiming`]); `None` with [`KindTiming::Off`],
    /// and with [`KindTiming::Device`] for an evaluation in which a window was not timed
    /// on the device.
    pub kinds: Option<KindTimings>,
    /// With [`FmmBuilder::overlap`], the times of the overlapped exchanges
    /// ([`OverlapTimes`]: per exchange from post to completion, the exposed wait and the
    /// `test` calls; the wait per level; the all-gather of the top); `None` in a blocking
    /// evaluation.
    pub overlap: Option<OverlapTimes>,
}

impl StageTimings {
    /// The sum of all stages.
    pub fn total(&self) -> Duration {
        self.forward_charges
            + self.load
            + self.exchange_sources
            + self.upward_local
            + self.upward_global
            + self.exchange_multipoles
            + self.downward
            + self.evaluate_leaves
            + self.output
            + self.backward_output
    }

    /// [`total`](Self::total) less [`KindTimings::total`], at least zero: the time outside
    /// the level calls (moving and loading the charges, the exchanges, the download, the
    /// scaling and the move of the output, and on a device the enqueueing between calls).
    /// `None` without [`kinds`](Self::kinds). With [`KindTiming::Device`] it subtracts device time from
    /// host time, so it is the host's time beyond the device work, not a stage.
    pub fn remainder(&self) -> Option<Duration> {
        self.kinds
            .map(|kinds| self.total().saturating_sub(kinds.total()))
    }
}

/// The most levels of a tree: levels 0 to 16, the deepest level of a Morton key.
pub const MAX_LEVELS: usize = DEEPEST + 1;

/// The level calls of one operator kind in one [`Fmm::evaluate`] ([`KindTimings`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct KindTime {
    /// Where the kind ran ([`Fmm::placement`]); with [`KindTiming::Device`], a kind on
    /// the device has device times, one on the host host times.
    pub placement: Placement,
    /// The level calls with an entry in their view; for M2M both passes.
    pub calls: usize,
    /// The time of each level's calls, by level (of the targets; of the parents for M2M,
    /// of the children for L2L); zero for a level without a call.
    pub levels: [Duration; MAX_LEVELS],
}

impl KindTime {
    /// The time over every level.
    pub fn total(&self) -> Duration {
        self.levels.iter().sum()
    }
}

/// The time of every level call of one [`Fmm::evaluate`] by operator kind and level
/// ([`FmmBuilder::kind_timings`], Phase 4S T5), for reports only. What a time measures is
/// the mode's ([`KindTiming`]); a kind without a call has zero calls and zero time.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct KindTimings {
    /// The mode that measured the times; never [`KindTiming::Off`].
    pub mode: KindTiming,
    /// By kind, in [`OperatorKind::ALL`] order.
    pub(crate) kinds: [KindTime; 8],
}

impl KindTimings {
    /// The calls of `kind`.
    pub fn get(&self, kind: OperatorKind) -> &KindTime {
        &self.kinds[kind as usize]
    }

    /// Every kind with its calls, in [`OperatorKind::ALL`] order.
    pub fn iter(&self) -> impl Iterator<Item = (OperatorKind, &KindTime)> {
        OperatorKind::ALL.into_iter().zip(&self.kinds)
    }

    /// The sum over every kind.
    pub fn total(&self) -> Duration {
        self.kinds.iter().map(KindTime::total).sum()
    }
}

/// A stage of [`Fmm::evaluate`] that runs device work, timed by one timing window
/// ([`DeviceStageTimings`]). The exchanges have no window: on one rank they move nothing,
/// on several the device's part of them is a few transfers and launches (Phase 5 T8),
/// and the download of the multipoles sent falls in [`UpwardGlobal`](Self::UpwardGlobal).
/// With
/// [`FmmBuilder::overlap`] the first overlapped stage falls in
/// [`UpwardLocal`](Self::UpwardLocal) and the second in [`Downward`](Self::Downward),
/// which then spans the global M2M too ([Overlap](super#overlap-c52)).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum DeviceStage {
    /// Zeroing the device stores (at the evaluator's `reset`), uploading and scattering
    /// the charges.
    Load,
    /// Stage 2: P2M and the local M2M.
    UpwardLocal,
    /// Stage 3: the global M2M.
    UpwardGlobal,
    /// Stage 5: L2L, M2L and P2L.
    Downward,
    /// Stage 6: L2P, M2P and P2P.
    EvaluateLeaves,
}

impl DeviceStage {
    /// Every stage, in evaluation order.
    pub const ALL: [Self; 5] = [
        Self::Load,
        Self::UpwardLocal,
        Self::UpwardGlobal,
        Self::Downward,
        Self::EvaluateLeaves,
    ];
}

/// The device time of each [`DeviceStage`] of one [`Fmm::evaluate`], from the device's
/// own timestamps, for reports only (docs/design/device-path.md §8.3): one timing window
/// per stage, opened before its first launch and closed after its last, with no sync;
/// the times are read after the evaluation's one download. A window spans the device
/// work of its stage from the start of its first pass to the end of its last; the device
/// may run passes of neighbouring stages concurrently (Metal does), so the spans can
/// overlap and their sum can exceed the evaluation's wall time. A stage without device
/// work times zero.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct DeviceStageTimings {
    /// [`DeviceStage::Load`].
    pub load: Duration,
    /// [`DeviceStage::UpwardLocal`].
    pub upward_local: Duration,
    /// [`DeviceStage::UpwardGlobal`].
    pub upward_global: Duration,
    /// [`DeviceStage::Downward`].
    pub downward: Duration,
    /// [`DeviceStage::EvaluateLeaves`].
    pub evaluate_leaves: Duration,
}

impl DeviceStageTimings {
    /// The time of `stage`.
    pub fn get(&self, stage: DeviceStage) -> Duration {
        match stage {
            DeviceStage::Load => self.load,
            DeviceStage::UpwardLocal => self.upward_local,
            DeviceStage::UpwardGlobal => self.upward_global,
            DeviceStage::Downward => self.downward,
            DeviceStage::EvaluateLeaves => self.evaluate_leaves,
        }
    }

    /// Sets the time of `stage`.
    pub fn set(&mut self, stage: DeviceStage, time: Duration) {
        *match stage {
            DeviceStage::Load => &mut self.load,
            DeviceStage::UpwardLocal => &mut self.upward_local,
            DeviceStage::UpwardGlobal => &mut self.upward_global,
            DeviceStage::Downward => &mut self.downward,
            DeviceStage::EvaluateLeaves => &mut self.evaluate_leaves,
        } = time;
    }

    /// The sum of all stages.
    pub fn total(&self) -> Duration {
        DeviceStage::ALL.iter().map(|&stage| self.get(stage)).sum()
    }
}

/// The number of entries of each interaction list over all levels, on this rank.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct ListSizes {
    /// U-list pairs: the near list without each leaf itself.
    pub u: usize,
    /// V-list pairs (M2L).
    pub v: usize,
    /// W-list pairs (M2P).
    pub w: usize,
    /// X-list pairs (P2L).
    pub x: usize,
}

/// What the evaluator's exchanges move on this rank per evaluation, in points and boxes
/// ([`Fmm::exchange_sizes`], Phase 5 T8; docs/design/distributed-fmm.md §7.2): the sizes
/// behind the device path's transfers on several ranks. Every count is zero on one rank.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct ExchangeSizes {
    /// The source points of the ghost leaves, which the source exchange receives (G_s).
    pub ghost_sources: usize,
    /// The source points of the local leaves it sends, a leaf sent to two ranks twice.
    pub sent_sources: usize,
    /// The local leaves it sends, each once: the leaves whose charges a device
    /// evaluation writes into the host store.
    pub sent_leaves: usize,
    /// Per level, the boxes the upward reduction of the level sends to the owners of their
    /// parents (S^red_l; Phase 5S T6, docs/design/scale-out.md §4.5): own blocks and owned
    /// `Global` boxes, each to one rank; zero on the levels that are not reduction levels.
    pub sent_reduction: Vec<usize>,
    /// Per level, the children of this rank's owned `Global` boxes that the upward
    /// reduction of the level receives (R^red_l; Phase 5S T6).
    pub received_reduction: Vec<usize>,
    /// This rank's boxes of the replicated top, which its all-gather sends (B_o; Phase 5S
    /// T5, before it the coarse blocks of the coarse gather); none on one rank.
    pub sent_top: usize,
    /// The other ranks' boxes of the replicated top that the all-gather writes on this
    /// rank (B_r): those it holds but neither computes nor receives through the upward
    /// reduction.
    pub received_top: usize,
    /// Per level, the boxes the multipole exchange sends (S_l), a box sent to two ranks
    /// twice.
    pub sent_boxes: Vec<usize>,
    /// Per level, the ghost boxes it receives (R_l).
    pub received_boxes: Vec<usize>,
}

/// What the evaluator's exchanges send and receive on this rank per evaluation, in
/// messages and values ([`Fmm::exchange_traffic`], Phase 5 T9): the input to an estimate
/// of the exchanges at a network's bandwidth and latency (docs/design/distributed-fmm.md
/// §8.2). A value is `size_of::<T>()` bytes. Every count is zero on one rank.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct ExchangeTraffic {
    /// The source exchange: one message per neighbour with values, four values per point.
    pub sources: Traffic,
    /// The upward reduction of each level (Phase 5S T5; docs/design/scale-out.md §4.2):
    /// one message per neighbour with values; zero on the levels that are not reduction
    /// levels (level 0 and those below the deepest coarse block).
    pub reduction: Vec<Traffic>,
    /// The multipole exchange of each level: one message per neighbour with values.
    pub multipoles: Vec<Traffic>,
    /// The ranks the multipole exchange receives from, over every level, each once,
    /// ascending.
    pub multipole_neighbours: Vec<usize>,
    /// Per level, the ranks the multipole exchange of the level sends a message to, at any
    /// stage, ascending (Phase 5S T5; under the forwarding tree a rank may get one message
    /// per stage, which [`multipoles`](Self::multipoles) counts).
    pub multipole_destinations: Vec<Vec<usize>>,
    /// The most ranks the multipole exchange sends one box's multipole to, on any level
    /// and at any stage (Phase 5S T5): below the replicated top, a top-tree box goes to
    /// fewer ranks than [`top_threshold`](Self::top_threshold), a box inside a block has no
    /// such bound; under the forwarding tree (Phase 5S T8s) at most its fan-out.
    pub multipole_fan_out: usize,
    /// The stages of the multipole exchange this rank takes part in, the most over the
    /// levels (Phase 5S T8s): 1 under the direct exchange, 1 + the last stage of its
    /// messages under the forwarding tree; 0 without any message.
    pub multipole_depth: usize,
    /// The chunks this rank forwards over every level: copies of multipoles it received
    /// and resends along the forwarding tree (Phase 5S T8s); 0 under the direct exchange.
    pub multipole_forwarded: usize,
    /// The readers a top-tree box needs to be in the replicated top
    /// (`tetraleaf_plan::exchange::TopExchange::threshold`; Phase 5S T5), the same on every
    /// rank.
    pub top_threshold: usize,
    /// The values of this rank's boxes of the replicated top, which its all-gather sends
    /// to every other rank (Phase 5S T5; docs/design/scale-out.md §4.3); none on one rank.
    pub top_sent: usize,
    /// The values of the other ranks' boxes of the replicated top, which the all-gather
    /// delivers to this rank, whether or not it holds them.
    pub top_received: usize,
}
