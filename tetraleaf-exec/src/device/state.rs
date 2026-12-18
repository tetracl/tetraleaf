//! The device operator's state on the device (Helmholtz CHA.8, moved from `device.rs` unchanged): its
//! stores, tables, translation plans and the exchanges' packed buffers.

use super::*;

/// The data stores of an evaluation on the device ([module documentation](super)).
#[derive(Debug)]
pub(super) struct DeviceStores<T: DeviceFloat> {
    pub(super) multipoles: DeviceBuffer<T>,
    pub(super) locals: DeviceBuffer<T>,
    pub(super) sources: DeviceBuffer<T>,
    pub(super) target_input: DeviceBuffer<T>,
    pub(super) target_output: DeviceBuffer<T>,
    /// The charges of an evaluation in leaf order, before the scatter.
    pub(super) charges: DeviceBuffer<T>,
}

/// The translation tables on the device, with their library copies where a level call may
/// take the library GEMM (`tetraleaf_kernels::translate::Tables`).
#[derive(Debug)]
pub(super) struct DeviceTables<T: DeviceFloat> {
    pub(super) m2m: Tables<T>,
    pub(super) l2l: Tables<T>,
    /// The dense M2L tables, under `Dense` and `Classes` (expanded from the classes).
    pub(super) m2l: Option<Tables<T>>,
    /// The M2L family of the rotation tables, under `Rotation` (T10).
    pub(super) rotation: Option<DeviceRotation<T>>,
    /// The plane-wave tables, under `PlaneWave` with [`DevicePlaneWave::Kernels`]
    /// (Helmholtz CH7.5b).
    pub(super) plane_wave: Option<DevicePlaneWaves<T>>,
}

/// One grouped level call on the device: its plan and the GEMM choice it was built with
/// (T12: the static rule, the cache, or the tuner).
#[derive(Debug)]
pub(super) struct LevelCall {
    pub(super) plan: GroupedPlan,
    pub(super) choice: GemmChoice,
}

/// The plans of the device M2M, L2L (T8) and dense M2L (T9) level calls, one per level and
/// view (empty where the kind runs on the host), their shared scratch, the plans of the
/// rotation M2L level calls (T10; empty unless M2L runs on the device under `Rotation`), and
/// the chunks of the plane-wave level calls with their shared scratch (Helmholtz CH7.5b;
/// empty unless M2L runs on the device under `PlaneWave` with [`DevicePlaneWave::Kernels`]).
#[derive(Debug)]
pub(super) struct Translations<T: DeviceFloat> {
    pub(super) m2m_local: Vec<LevelCall>,
    pub(super) m2m_global: Vec<LevelCall>,
    pub(super) l2l: Vec<LevelCall>,
    pub(super) m2l: Vec<LevelCall>,
    pub(super) scratch: TranslationScratch<T>,
    pub(super) rotation: Vec<RotationPlan>,
    pub(super) rotation_layout: RotationLayout,
    pub(super) plane_waves: Vec<Vec<PlaneWavePlan>>,
    pub(super) plane_wave_scratch: Option<PlaneWaveScratch<T>>,
    pub(super) plane_wave_layout: PlaneWaveLayout,
}

impl<T: DeviceFloat> Translations<T> {
    /// The level calls of `kind` (and `pass` for M2M).
    pub(super) fn calls(&self, kind: OperatorKind, pass: Option<UpwardPass>) -> &[LevelCall] {
        match (kind, pass) {
            (OperatorKind::M2m, Some(UpwardPass::Local)) => &self.m2m_local,
            (OperatorKind::M2m, Some(UpwardPass::Global)) => &self.m2m_global,
            (OperatorKind::L2l, None) => &self.l2l,
            (OperatorKind::M2l, None) => &self.m2l,
            _ => unreachable!("M2M with a pass, L2L or M2L"),
        }
    }

    /// The level calls of `kind` (and `pass` for M2M), mutably.
    pub(super) fn calls_mut(
        &mut self,
        kind: OperatorKind,
        pass: Option<UpwardPass>,
    ) -> &mut Vec<LevelCall> {
        match (kind, pass) {
            (OperatorKind::M2m, Some(UpwardPass::Local)) => &mut self.m2m_local,
            (OperatorKind::M2m, Some(UpwardPass::Global)) => &mut self.m2m_global,
            (OperatorKind::L2l, None) => &mut self.l2l,
            (OperatorKind::M2l, None) => &mut self.m2l,
            _ => unreachable!("M2M with a pass, L2L or M2L"),
        }
    }
}

/// A grouped level call: (kind, pass of M2M, level).
pub(super) type CallId = (OperatorKind, Option<UpwardPass>, usize);

/// The grouped level calls, in report order: (kind, pass).
pub(super) const GROUPED: [(OperatorKind, Option<UpwardPass>); 4] = [
    (OperatorKind::M2m, Some(UpwardPass::Local)),
    (OperatorKind::M2m, Some(UpwardPass::Global)),
    (OperatorKind::L2l, None),
    (OperatorKind::M2l, None),
];

/// A packed exchange buffer on the device and the multipole columns it is gathered from
/// or scattered to (Phase 5 T8).
#[derive(Debug)]
pub(super) struct Packed<T: DeviceFloat> {
    /// The global column of every packed column in the multipole buffer: the level's
    /// first column plus the box index.
    pub(super) columns: IndexBuffer,
    /// The packed values, n per column.
    pub(super) values: DeviceBuffer<T>,
}

/// The exchanges on the device (Phase 5 T8, docs/design/distributed-fmm.md §7.1, §7.3):
/// the packed buffers, allocated at build and sized from the exchanges' index lists, and
/// what the host side of each event needs. Every buffer is `None` where its list is
/// empty, as on one rank.
#[derive(Debug)]
pub(super) struct Exchanges<T: DeviceFloat> {
    /// The sent multipoles: this rank's boxes of the replicated top, then every level's
    /// sent boxes.
    pub(super) send: Option<Packed<T>>,
    /// (level, box index) of every column of `send`, in order.
    pub(super) sent: Vec<(usize, u32)>,
    /// The other ranks' boxes of the replicated top that this rank holds.
    pub(super) top: Option<Packed<T>>,
    /// Their values in the gathered buffer, box by box.
    pub(super) top_values: Vec<Range<usize>>,
    /// The host copy of the received boxes, packed, for their one upload.
    pub(super) top_staging: Vec<T>,
    /// Every level's received ghost boxes, the levels one after the other, and the values
    /// of the largest level, reused level after level (one stream orders an upload after
    /// the scatter that read the buffer before).
    pub(super) receive: Option<Packed<T>>,
    /// `nlevels + 1` offsets of the levels in `receive`'s columns.
    pub(super) receive_offsets: Vec<usize>,
    /// The values of the ghost leaves in the source store: its tail.
    pub(super) ghost_sources: Range<usize>,
    /// The test hook ([`DeviceOperator::inject_error`]): fail at the next
    /// [`HostData::SendMultipoles`].
    pub(super) inject: bool,
    /// The received multipoles of the current evaluation by level.
    pub(super) received_levels: [Traffic; MAX_LEVELS],
    /// The upward reduction's sent multipoles (Phase 5S T6): every reduction level's, the
    /// levels one after the other, and the values of the largest level, reused level after
    /// level (each level's download waits for its gather before the next gather).
    pub(super) reduction_send: Option<Packed<T>>,
    /// `nlevels + 1` offsets of the levels in `reduction_send`'s columns.
    pub(super) reduction_send_offsets: Vec<usize>,
    /// The upward reduction's received children, laid out as `reduction_send`, the values
    /// reused level after level as those of `receive`.
    pub(super) reduction_receive: Option<Packed<T>>,
    /// `nlevels + 1` offsets of the levels in `reduction_receive`'s columns.
    pub(super) reduction_receive_offsets: Vec<usize>,
    /// The upward reduction of the current evaluation by level.
    pub(super) reduction_levels: [Traffic; MAX_LEVELS],
}
