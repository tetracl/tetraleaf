//! The per-(level, kind) timer of every level call (Phase 4S T5; one wrapper for both FMMs
//! since Helmholtz CHA.7c).
//!
//! [`Timed`] wraps any operator of the evaluator and is the one place where a level call is
//! timed: Laplace's [`Fmm`](crate::fmm::Fmm) wraps its `Engine` (the host operator or the
//! device driver) with the mode of [`FmmBuilder::kind_timings`], the
//! Helmholtz FMM its level calls with the host clock always on
//! ([`HelmholtzFmm::kind_timings`](crate::helmholtz::HelmholtzFmm::kind_timings)). What
//! differs per operator, where a kind runs, how a call's timer starts and stops on a device
//! and which calls return at once, is the crate-private trait [`TimedCalls`]. The same place
//! times the upward reduction and the replicated top from the host-data events that bracket
//! them ([`EventClock`]; Phase 5S T6). Timing is clock reads only and changes no value.
//!
//! [`operator_enum!`] implements [`FmmOperator`] for an enum of operators by matching its
//! variants: Laplace's `Engine` and the Helmholtz FMM's `Calls`.
//!
//! [`FmmBuilder::kind_timings`]: crate::fmm::FmmBuilder::kind_timings

use std::time::{Duration, Instant};

use tetraleaf_plan::operator::{
    FmmOperator, FmmSizes, HostData, L2l, L2p, M2l, M2m, M2p, P2l, P2m, P2p,
};

#[cfg(feature = "gpu")]
use tetraleaf_kernels::{TimingWindow, WindowTime};

use crate::fmm::{KindTime, KindTiming, KindTimings, MAX_LEVELS, OperatorKind, Placement};

/// What [`Timed`] asks of the operator it wraps, each with the host path's answer as its
/// default.
pub(crate) trait TimedCalls: FmmOperator {
    /// Where `kind` runs.
    fn placement(&self, kind: OperatorKind) -> Placement {
        let _ = kind;
        Placement::Host
    }

    /// True if a level call of `kind` on `level` returns without work (a pruned level of
    /// the Helmholtz FMM): it is neither timed nor counted, as a call with an empty view.
    fn untimed(&self, kind: OperatorKind, level: usize) -> bool {
        let _ = (kind, level);
        false
    }

    /// Starts the timer of a level call of `kind` under `timings`' mode: the host clock,
    /// or on a device a timing window.
    fn start_call(&mut self, kind: OperatorKind, timings: &KindTimings) -> CallClock {
        let _ = (kind, timings);
        CallClock::Host(Instant::now())
    }

    /// Waits for the device after a call timed by the host clock under
    /// [`KindTiming::Synchronous`]; nothing on the host.
    fn sync(&mut self) {}

    /// Closes the timing window of a device call.
    #[cfg(feature = "gpu")]
    fn close_window(&mut self, window: TimingWindow) -> Option<WindowTime> {
        let _ = window;
        unreachable!("windows are opened on a device")
    }
}

/// The operator of an evaluator with the per-kind timer around its level calls: every
/// level call passes through the [`FmmOperator`] implementation below, the one place where
/// it is timed; with [`KindTiming::Off`] it only checks the mode and delegates.
pub(crate) struct Timed<O> {
    /// The operator that runs the level calls.
    pub(crate) inner: O,
    pub(crate) kinds: KindRecorder,
    pub(crate) clock: EventClock,
}

impl<O: TimedCalls> Timed<O> {
    /// The operator `inner`, timing its level calls by `mode`; `on_device` if its device
    /// times on itself.
    pub(crate) fn new(inner: O, mode: KindTiming, on_device: bool) -> Self {
        let placement = OperatorKind::ALL.map(|kind| inner.placement(kind));
        Self {
            inner,
            kinds: KindRecorder::new(mode, placement, on_device),
            clock: EventClock::default(),
        }
    }

    /// Starts the timer of a level call of `kind` ([`TimedCalls::start_call`]).
    fn start_call(&mut self, kind: OperatorKind) -> CallClock {
        self.inner.start_call(kind, &self.kinds.timings)
    }

    /// Stops the timer of the level call of `kind` on `level` and adds its time: with
    /// [`KindTiming::Synchronous`] after a sync of the device (nothing on the host); a
    /// window is closed and resolved after the evaluation's download.
    fn end_call(&mut self, kind: OperatorKind, level: usize, clock: CallClock) {
        match clock {
            CallClock::Host(start) => {
                if self.kinds.timings.mode == KindTiming::Synchronous {
                    self.inner.sync();
                }
                self.kinds.add(kind, level, start.elapsed());
            }
            #[cfg(feature = "gpu")]
            CallClock::Window(window) => {
                let time = window.and_then(|window| self.inner.close_window(window));
                self.kinds.add(kind, level, Duration::ZERO);
                if let Some(time) = time {
                    self.kinds.windows.push((kind, level, time));
                }
            }
        }
    }
}

/// The times of the evaluator's top-tree movements in one evaluation (Phase 5S T6;
/// [`StageTimings::reduction`](crate::fmm::StageTimings::reduction),
/// [`StageTimings::replicated_top`](crate::fmm::StageTimings::replicated_top)), read from
/// the host clock at the host-data events that bracket them: per reduction level from the
/// arrival of `SendReduction` to the return of `ReceivedReduction`, and from the return of
/// `SendMultipoles` to the arrival of `ReceivedTop` (the all-gather of the top in the
/// blocking path), with the `ReceivedTop` event. Reset at `Reset`.
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct EventClock {
    /// When the current reduction level's `SendReduction` arrived.
    reduction_start: Option<Instant>,
    /// When `SendMultipoles` returned.
    top_start: Option<Instant>,
    /// The reduction levels so far, events included.
    pub(crate) reduction: Duration,
    /// From the return of `SendMultipoles` to the arrival of `ReceivedTop`.
    pub(crate) top_gather: Duration,
    /// The `ReceivedTop` event (on a device, the upload and scatter of the top).
    pub(crate) top_event: Duration,
}

/// The host-data events an [`EventClock`] records.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum ClockedEvent {
    Reset,
    SendReduction,
    ReceivedReduction,
    SendMultipoles,
    ReceivedTop,
    Other,
}

impl ClockedEvent {
    fn of<T>(event: &HostData<'_, T>) -> Self {
        match event {
            HostData::Reset => Self::Reset,
            HostData::SendReduction { .. } => Self::SendReduction,
            HostData::ReceivedReduction { .. } => Self::ReceivedReduction,
            HostData::SendMultipoles { .. } => Self::SendMultipoles,
            HostData::ReceivedTop { .. } => Self::ReceivedTop,
            HostData::SendSources { .. }
            | HostData::ReceivedSources { .. }
            | HostData::ReceivedMultipoles { .. }
            | HostData::SendGlobalLocals { .. }
            | HostData::ReceivedGlobalLocals { .. } => Self::Other,
        }
    }
}

impl EventClock {
    /// Records `event`, which arrived at `arrived` and has just returned.
    fn record(&mut self, event: ClockedEvent, arrived: Instant) {
        match event {
            ClockedEvent::Reset => *self = Self::default(),
            ClockedEvent::SendReduction => self.reduction_start = Some(arrived),
            ClockedEvent::ReceivedReduction => {
                if let Some(start) = self.reduction_start.take() {
                    self.reduction += start.elapsed();
                }
            }
            ClockedEvent::SendMultipoles => self.top_start = Some(Instant::now()),
            ClockedEvent::ReceivedTop => {
                if let Some(start) = self.top_start.take() {
                    self.top_gather += arrived.saturating_duration_since(start);
                }
                self.top_event += arrived.elapsed();
            }
            ClockedEvent::Other => {}
        }
    }
}

/// The timer of one level call ([`TimedCalls::start_call`]).
pub(crate) enum CallClock {
    /// The host clock at the start of the call.
    Host(Instant),
    /// The timing window of a device call; `None` after a device failure, which
    /// `read_output` returns.
    #[cfg(feature = "gpu")]
    Window(Option<TimingWindow>),
}

/// The per-kind times of the current evaluation ([`KindTimings`]).
pub(crate) struct KindRecorder {
    pub(crate) timings: KindTimings,
    /// Whether the device times on itself, for [`KindTiming::Device`].
    pub(crate) on_device: bool,
    /// With [`KindTiming::Device`]: the windows of this evaluation's device calls, with
    /// their kind and level, resolved after its download.
    #[cfg(feature = "gpu")]
    windows: Vec<(OperatorKind, usize, WindowTime)>,
}

impl KindRecorder {
    /// The recorder of `mode`, with the placement of every kind in
    /// [`OperatorKind::ALL`] order.
    fn new(mode: KindTiming, placement: [Placement; 8], on_device: bool) -> Self {
        Self {
            on_device,
            timings: KindTimings {
                mode,
                kinds: placement.map(|placement| KindTime {
                    placement,
                    calls: 0,
                    levels: [Duration::ZERO; MAX_LEVELS],
                }),
            },
            #[cfg(feature = "gpu")]
            windows: Vec::new(),
        }
    }

    /// Clears the times of the last evaluation.
    pub(crate) fn begin(&mut self) {
        for kind in &mut self.timings.kinds {
            kind.calls = 0;
            kind.levels = [Duration::ZERO; MAX_LEVELS];
        }
        #[cfg(feature = "gpu")]
        self.windows.clear();
    }

    /// The times of the evaluation; `None` with [`KindTiming::Off`].
    pub(crate) fn timings(&self) -> Option<KindTimings> {
        (self.timings.mode != KindTiming::Off).then_some(self.timings)
    }

    /// Counts a call of `kind` on `level` and adds `time` to it.
    fn add(&mut self, kind: OperatorKind, level: usize, time: Duration) {
        let entry = &mut self.timings.kinds[kind as usize];
        entry.calls += 1;
        entry.levels[level] += time;
    }

    /// With a device, after the evaluation's download: adds the times of the windows to
    /// their calls. False if a window was not timed on the device (it waited for the
    /// stream), so that its times are not the device's.
    #[cfg(feature = "gpu")]
    pub(crate) fn resolve_windows(&mut self) -> bool {
        let mut on_device = true;
        for (kind, level, time) in self.windows.drain(..) {
            on_device &= time.on_device();
            self.timings.kinds[kind as usize].levels[level] += time.resolve().unwrap_or_default();
        }
        on_device
    }
}

/// Delegates to the wrapped operator.
impl<O: FmmSizes> FmmSizes for Timed<O> {
    type Value = O::Value;

    fn multipole_size(&self, level: usize) -> usize {
        self.inner.multipole_size(level)
    }

    fn local_size(&self, level: usize) -> usize {
        self.inner.local_size(level)
    }

    fn source_point_size(&self) -> usize {
        self.inner.source_point_size()
    }

    fn target_input_point_size(&self) -> usize {
        self.inner.target_input_point_size()
    }

    fn target_output_point_size(&self) -> usize {
        self.inner.target_output_point_size()
    }
}

/// A batch of the operator interface, for the per-kind timer: its kind, and whether its
/// view has a pair (a call with an empty view does nothing and is not timed).
trait LevelCall {
    /// The operator kind of the call.
    const KIND: OperatorKind;

    /// True if the call's view has an entry.
    fn has_pairs(&self) -> bool;
}

/// Implements [`LevelCall`] for each batch, with its kind and its view.
macro_rules! level_call {
    ($($batch:ident: $kind:ident, $view:ident);* $(;)?) => {
        $(
            impl<T> LevelCall for $batch<'_, T> {
                const KIND: OperatorKind = OperatorKind::$kind;

                fn has_pairs(&self) -> bool {
                    !self.$view.is_empty()
                }
            }
        )*
    };
}

level_call!(
    P2m: P2m, leaves;
    M2m: M2m, children;
    M2l: M2l, pairs;
    P2l: P2l, x;
    L2l: L2l, parents;
    L2p: L2p, boxes;
    M2p: M2p, w;
    P2p: P2p, near;
);

/// Calls the wrapped operator's method of every level call; with a [`KindTiming`] other
/// than `Off`, a call with a pair that is not [`untimed`](TimedCalls::untimed) runs between
/// [`Timed::start_call`] and [`Timed::end_call`].
macro_rules! delegate {
    ($($kind:ident: $batch:ident),* $(,)?) => {
        impl<O: TimedCalls> FmmOperator for Timed<O> {
            $(
                fn $kind(&mut self, batch: $batch<'_, O::Value>) {
                    let timed = (self.kinds.timings.mode != KindTiming::Off
                        && batch.has_pairs())
                    .then(|| {
                        let kind = <$batch<'_, O::Value> as LevelCall>::KIND;
                        (kind, batch.level)
                    })
                    .filter(|&(kind, level)| !self.inner.untimed(kind, level))
                    .map(|(kind, level)| (kind, level, self.start_call(kind)));
                    self.inner.$kind(batch);
                    if let Some((kind, level, clock)) = timed {
                        self.end_call(kind, level, clock);
                    }
                }
            )*

            /// The evaluator's data movements, to the wrapped operator (the device operator
            /// mirrors them, Phase 5 T8). The [`EventClock`] reads the host clock around
            /// them (Phase 5S T6).
            fn host_data(&mut self, event: HostData<'_, O::Value>) {
                let (clocked, arrived) = (ClockedEvent::of(&event), Instant::now());
                self.inner.host_data(event);
                self.clock.record(clocked, arrived);
            }
        }
    };
}

delegate!(p2m: P2m, m2m: M2m, m2l: M2l, p2l: P2l, l2l: L2l, l2p: L2p, m2p: M2p, p2p: P2p);

/// Implements [`FmmOperator`] for an enum of operators by matching its variants: each
/// variant binds its operator and names an expression for a `&mut` to it, and every level
/// call and host-data event goes to that operator's own implementation.
///
/// ```ignore
/// operator_enum!(Engine<T> where (SimdScalar + Stored + Equivalence + Default) {
///     Host(operator) => operator,
///     #[cfg(feature = "gpu")]
///     Device(driver) => &mut **driver,
/// });
/// ```
macro_rules! operator_enum {
    (
        $name:ident<$t:ident> where ($($bound:tt)+) {
            $($(#[$attr:meta])* $variant:ident($bind:ident) => $operator:expr),+ $(,)?
        }
    ) => {
        impl<$t: $($bound)+> tetraleaf_plan::operator::FmmOperator for $name<$t> {
            operator_enum!(@calls $t, [$($(#[$attr])* $variant($bind) => $operator),+],
                p2m: P2m, m2m: M2m, m2l: M2l, p2l: P2l, l2l: L2l, l2p: L2p, m2p: M2p, p2p: P2p,
                host_data: HostData);
        }
    };
    (@calls $t:ident, $variants:tt, $($method:ident: $batch:ident),+) => {
        $(operator_enum!(@call $t, $variants, $method, $batch);)+
    };
    (
        @call $t:ident,
        [$($(#[$attr:meta])* $variant:ident($bind:ident) => $operator:expr),+],
        $method:ident, $batch:ident
    ) => {
        fn $method(&mut self, batch: tetraleaf_plan::operator::$batch<'_, $t>) {
            match self {
                $(
                    $(#[$attr])*
                    Self::$variant($bind) => {
                        tetraleaf_plan::operator::FmmOperator::$method($operator, batch)
                    }
                )+
            }
        }
    };
}

pub(crate) use operator_enum;

#[cfg(test)]
mod tests {
    use super::*;

    /// The recorder counts each call and adds its time to its kind and level, clears them
    /// at `begin`, and reports nothing with [`KindTiming::Off`].
    #[test]
    fn the_recorder_counts_and_clears() {
        let placement = [Placement::Host; 8];
        let mut recorder = KindRecorder::new(KindTiming::Synchronous, placement, false);
        let ms = Duration::from_millis;
        recorder.add(OperatorKind::M2l, 3, ms(2));
        recorder.add(OperatorKind::M2l, 3, ms(1));
        recorder.add(OperatorKind::L2l, 4, ms(5));
        let timings = recorder.timings().expect("timed");
        let m2l = timings.get(OperatorKind::M2l);
        assert_eq!((m2l.calls, m2l.levels[3], m2l.total()), (2, ms(3), ms(3)));
        assert_eq!(timings.get(OperatorKind::L2l).levels[4], ms(5));
        assert_eq!(timings.get(OperatorKind::P2p).calls, 0);
        assert_eq!(timings.total(), ms(8));
        recorder.begin();
        let cleared = recorder.timings().expect("timed");
        assert!(
            cleared
                .iter()
                .all(|(_, kind)| kind.calls == 0 && kind.total().is_zero())
        );
        let off = KindRecorder::new(KindTiming::Off, placement, false);
        assert!(off.timings().is_none());
    }
}
