//! An evaluation on the device outside the level calls (Helmholtz CHA.8, moved from `device.rs`
//! unchanged): its start, the exchanges' mirrors on the device, the stage timing, the output's download
//! and the host fallback's transfers.

use super::*;

impl<T: DeviceScalar> DeviceOperator<T> {
    /// Starts an evaluation at the evaluator's `reset` ([`HostData::Reset`]): resets the
    /// evaluation counters, opens the timing window of [`DeviceStage::Load`] (with
    /// [`StageTiming::DeviceTimestamps`]) and zeroes the multipoles, the locals and the
    /// target output on the device (+0.0, the bits of `reset`): three launches, none for an
    /// empty store. [`begin_evaluation`](Self::begin_evaluation) follows.
    pub(super) fn reset_evaluation(&mut self) {
        self.link.device.reset_counters();
        self.link.traffic = TrafficByData::default();
        self.exchanges.received_levels = [Traffic::default(); MAX_LEVELS];
        self.exchanges.reduction_levels = [Traffic::default(); MAX_LEVELS];
        self.pending.clear();
        self.stage_timings = None;
        self.open_stage();
        let stores = &mut self.stores;
        // The zero kernels transfer nothing; they are counted with the output they clear.
        for buffer in [
            &mut stores.multipoles,
            &mut stores.locals,
            &mut stores.target_output,
        ] {
            self.link
                .run(DataKind::Output, |d| zero(d, buffer.as_slice_mut()));
        }
    }

    /// Loads the strengths of an evaluation, after the evaluator's `reset` (which zeroed
    /// the device stores, [`HostData::Reset`]): uploads `charges` (w per local source, in
    /// leaf order: the k-th source of the local leaves in leaf order has the k-th w
    /// values; w = m charges, or with dipoles its moment d̂ in units of its leaf, after its
    /// charge if it has one, Phase 6 T8d) and scatters them into their slots of the source
    /// store. One launch and one upload, which on Metal waits for the zero launches
    /// uncounted (ADR-0003); the upload takes `charges` without a copy
    /// (`Device::write_owned`, Phase 4S T11). With [`StageTiming::DeviceTimestamps`] it
    /// closes the timing window of [`DeviceStage::Load`], which the reset opened.
    ///
    /// A failure is kept and returned by [`read_output`](Self::read_output).
    ///
    /// # Panics
    ///
    /// If `charges` does not hold w values per local source.
    pub fn begin_evaluation(&mut self, charges: Vec<T>) {
        assert_eq!(
            charges.len(),
            self.stores.charges.len(),
            "the strengths of every local source"
        );
        let (stores, views) = (&mut self.stores, &self.views);
        self.link.run(DataKind::Charges, |d| {
            d.write_owned(stores.charges.as_slice_mut(), charges)
        });
        self.link.run(DataKind::Charges, |d| {
            scatter_values(
                d,
                stores.charges.as_slice(),
                views.charge_slots.as_slice(),
                stores.sources.as_slice_mut(),
            )
        });
        self.close_stage(DeviceStage::Load);
    }

    /// [`HostData::ReceivedSources`]: one upload of the ghost tail of the host's source
    /// store (coordinates and charges, the `LeafStore` layout) into the device's (Phase 5
    /// T8); nothing without ghost leaves.
    pub(super) fn receive_sources(&mut self, tail: &[T]) {
        let range = self.exchanges.ghost_sources.clone();
        assert_eq!(
            tail.len(),
            range.len(),
            "the ghost tail of the source store"
        );
        if range.is_empty() {
            return;
        }
        let sources = &mut self.stores.sources;
        self.link.run(DataKind::GhostSources, |d| {
            d.write(sources.slice_mut(range), tail)
        });
    }

    /// [`HostData::SendMultipoles`]: gathers the multipoles this rank sends (its boxes of
    /// the replicated top, then every level's sent boxes) into the packed buffer, downloads it (one
    /// download, one sync) and writes each column into its slot of the host store, where
    /// the exchanges read it (Phase 5 T8); nothing if the rank sends nothing. With the test
    /// hook ([`inject_error`](Self::inject_error)) the operator fails here instead.
    pub(super) fn send_multipoles(&mut self, multipoles: &mut LevelBuffers<T>) {
        if std::mem::take(&mut self.exchanges.inject) && self.link.error.is_none() {
            self.link.error = Some(KernelError::Device {
                reason: "injected at the mid-evaluation sync (test hook)".to_owned(),
            });
        }
        // One column of m n values per box (Phase 6 T5).
        let n = self.box_size();
        let (stores, exchanges) = (&self.stores, &mut self.exchanges);
        let Some(send) = &mut exchanges.send else {
            return;
        };
        self.link.run(DataKind::SentMultipoles, |d| {
            gather_columns(
                d,
                n,
                stores.multipoles.as_slice(),
                send.columns.as_slice(),
                send.values.as_slice_mut(),
            )
        });
        let values = self.link.run(DataKind::SentMultipoles, |d| {
            d.download_view(send.values.as_slice())
        });
        if let Some(values) = values {
            for (column, &(level, i)) in values.chunks_exact(n).zip(&exchanges.sent) {
                multipoles
                    .chunk_mut(level, i as usize)
                    .copy_from_slice(column);
            }
        }
    }

    /// [`HostData::ReceivedTop`]: one upload of the other ranks' boxes of the replicated
    /// top that this rank holds, packed on the host from the gathered buffer `gathered`,
    /// and one scatter into their slots of the multipoles (Phase 5S T5, as the coarse
    /// blocks of Phase 5 T8); nothing where the rank holds none.
    pub(super) fn receive_top(&mut self, gathered: &[T]) {
        // One column of m n values per box (Phase 6 T5).
        let n = self.box_size();
        let (stores, exchanges) = (&mut self.stores, &mut self.exchanges);
        let Some(top) = &mut exchanges.top else {
            return;
        };
        let staging = &mut exchanges.top_staging;
        for (column, values) in staging.chunks_exact_mut(n).zip(&exchanges.top_values) {
            column.copy_from_slice(&gathered[values.clone()]);
        }
        self.link.run(DataKind::TopMultipoles, |d| {
            d.write(top.values.as_slice_mut(), staging)
        });
        self.link.run(DataKind::TopMultipoles, |d| {
            scatter_columns(
                d,
                n,
                top.values.as_slice(),
                top.columns.as_slice(),
                stores.multipoles.as_slice_mut(),
            )
        });
    }

    /// [`HostData::SendReduction`] of `level`: gathers this rank's multipoles of the level
    /// that the upward reduction sends (`boxes`, in send order: own blocks and the owned
    /// `Global` boxes the global M2M of the level formed on the device) into the packed
    /// buffer, downloads them (one download, one sync: the values must reach the host
    /// before the exchange reads them) and writes each column into its slot of the host
    /// store (Phase 5S T6, docs/design/scale-out.md §4.5); nothing on a level at which the
    /// rank sends nothing.
    pub(super) fn send_reduction(
        &mut self,
        level: usize,
        boxes: &[u32],
        multipoles: &mut LevelBuffers<T>,
    ) {
        // One column of m n values per box (Phase 6 T5).
        let n = self.box_size();
        let (stores, exchanges) = (&self.stores, &mut self.exchanges);
        let columns =
            exchanges.reduction_send_offsets[level]..exchanges.reduction_send_offsets[level + 1];
        assert_eq!(
            boxes.len(),
            columns.len(),
            "the reduction's sent boxes of level {level}"
        );
        let Some(send) = exchanges
            .reduction_send
            .as_mut()
            .filter(|_| !columns.is_empty())
        else {
            return;
        };
        let before = self.link.device.counters();
        let packed = 0..columns.len() * n;
        self.link.run(DataKind::SentReduction, |d| {
            gather_columns(
                d,
                n,
                stores.multipoles.as_slice(),
                send.columns.slice(columns),
                send.values.slice_mut(packed.clone()),
            )
        });
        let values = self.link.run(DataKind::SentReduction, |d| {
            d.download_view(send.values.slice(packed))
        });
        if let Some(values) = values {
            for (column, &i) in values.chunks_exact(n).zip(boxes) {
                multipoles
                    .chunk_mut(level, i as usize)
                    .copy_from_slice(column);
            }
        }
        let moved = Traffic::between(before, self.link.device.counters());
        exchanges.reduction_levels[level] = exchanges.reduction_levels[level].plus(moved);
    }

    /// [`HostData::ReceivedReduction`] of `level`: one upload of the reduction's receive
    /// buffer `received` (the level's children from other ranks, packed) and one scatter
    /// into their slots of the multipoles, before the global M2M of the level above reads
    /// them (Phase 5S T6); nothing on a level at which the rank receives nothing.
    pub(super) fn receive_reduction(&mut self, level: usize, received: &[T]) {
        // One column of m n values per box (Phase 6 T5).
        let n = self.box_size();
        let (stores, exchanges) = (&mut self.stores, &mut self.exchanges);
        let columns = exchanges.reduction_receive_offsets[level]
            ..exchanges.reduction_receive_offsets[level + 1];
        assert_eq!(
            received.len(),
            columns.len() * n,
            "the reduction's receive buffer of level {level}"
        );
        let Some(receive) = exchanges
            .reduction_receive
            .as_mut()
            .filter(|_| !columns.is_empty())
        else {
            return;
        };
        let before = self.link.device.counters();
        let packed = 0..received.len();
        self.link.run(DataKind::ReceivedReduction, |d| {
            d.write(receive.values.slice_mut(packed.clone()), received)
        });
        self.link.run(DataKind::ReceivedReduction, |d| {
            scatter_columns(
                d,
                n,
                receive.values.slice(packed),
                receive.columns.slice(columns),
                stores.multipoles.as_slice_mut(),
            )
        });
        let moved = Traffic::between(before, self.link.device.counters());
        exchanges.reduction_levels[level] = exchanges.reduction_levels[level].plus(moved);
    }

    /// [`HostData::ReceivedMultipoles`] of `level`: one upload of the exchange's receive
    /// buffer `received` (the level's ghost boxes, packed) and one scatter into their slots
    /// of the multipoles (Phase 5 T8); nothing on a level without ghost boxes.
    pub(super) fn receive_multipoles(&mut self, level: usize, received: &[T]) {
        // One column of m n values per box (Phase 6 T5).
        let n = self.box_size();
        let (stores, exchanges) = (&mut self.stores, &mut self.exchanges);
        let columns = exchanges.receive_offsets[level]..exchanges.receive_offsets[level + 1];
        assert_eq!(
            received.len(),
            columns.len() * n,
            "the receive buffer of level {level}"
        );
        let Some(receive) = exchanges.receive.as_mut().filter(|_| !columns.is_empty()) else {
            return;
        };
        let before = self.link.device.counters();
        let packed = 0..received.len();
        self.link.run(DataKind::ReceivedMultipoles, |d| {
            d.write(receive.values.slice_mut(packed.clone()), received)
        });
        self.link.run(DataKind::ReceivedMultipoles, |d| {
            scatter_columns(
                d,
                n,
                receive.values.slice(packed),
                receive.columns.slice(columns),
                stores.multipoles.as_slice_mut(),
            )
        });
        exchanges.received_levels[level] = Traffic::between(before, self.link.device.counters());
    }

    /// A test hook (Phase 5 T8, decision 12): the next [`HostData::SendMultipoles`], the
    /// mid-evaluation sync of several ranks, fails with a device error, which the
    /// operator keeps like any other ([module documentation](super#errors-12)); on a rank
    /// that sends nothing the event fails all the same.
    #[doc(hidden)]
    pub fn inject_error(&mut self) {
        self.exchanges.inject = true;
    }
    /// Says whether the level calls of the next evaluation open timing windows of their own
    /// (`KindTiming::Device`). `Fmm` calls it before the evaluator's `reset`.
    pub(crate) fn time_calls(&mut self, on: bool) {
        self.call_windows = on;
    }

    /// Opens the timing window of a stage, with [`StageTiming::DeviceTimestamps`]
    /// (device-path.md §8.3): no sync on CUDA, two per window on Metal. `Fmm` calls it
    /// before each stage with device work. On Metal a window inside another ends the outer
    /// one's measurement, so no stage opens one while the calls do,
    /// and the evaluation has no stage times (ADR-0003).
    pub fn open_stage(&mut self) {
        let nested = self.call_windows && self.link.device.backend() == BackendKind::Metal;
        if self.stage_windows && !nested {
            self.window = self.link.run(DataKind::Output, Device::open_window);
        }
    }

    /// Closes the timing window of `stage`, opened by [`open_stage`](Self::open_stage);
    /// its time is read by [`read_output`](Self::read_output). A window the device did not
    /// time itself turns the windows off for every later evaluation.
    pub fn close_stage(&mut self, stage: DeviceStage) {
        let Some(window) = self.window.take() else {
            return;
        };
        if let Some(time) = self.link.run(DataKind::Output, |d| d.close_window(window)) {
            self.stage_windows &= time.on_device();
            self.pending.push((stage, time));
        }
    }

    /// The device times of the stages of the last evaluation, with
    /// [`StageTiming::DeviceTimestamps`] and if every window was timed on the device.
    pub fn stage_timings(&self) -> Option<DeviceStageTimings> {
        self.stage_timings
    }

    /// Waits for every queued launch and transfer: one sync. `Fmm` calls it after every
    /// stage with `synchronous_stages`. A failure is kept for
    /// [`read_output`](Self::read_output).
    pub fn sync(&mut self) {
        self.link.run(DataKind::Output, Device::sync);
    }

    /// Opens a timing window of one level call, for `FmmBuilder::kind_timings` with
    /// `KindTiming::Device` (Phase 4S T5): `Device::open_window` at the current position
    /// of the stream, with no sync on CUDA and two per window on Metal. On Metal it must not
    /// be opened inside a stage's window, whose measurement it would end (ADR-0003); `Fmm`
    /// opens no stage windows there while the calls open theirs. `None` after a failure,
    /// which is kept for [`read_output`](Self::read_output).
    pub fn open_call_window(&mut self) -> Option<TimingWindow> {
        self.link.run(DataKind::Output, Device::open_window)
    }

    /// Closes `window`, opened by [`open_call_window`](Self::open_call_window), after the
    /// level call's launches: its time, to resolve after the evaluation's download.
    /// `None` after a failure, which is kept for [`read_output`](Self::read_output).
    pub fn close_call_window(&mut self, window: TimingWindow) -> Option<WindowTime> {
        self.link.run(DataKind::Output, |d| d.close_window(window))
    }

    /// Ends an evaluation: downloads the target output (one download, one sync) and
    /// returns it: in the evaluator's layout, unscaled; or with the output pass on the
    /// device (Phase 4S T9) first launches `gather_output`, which makes φ and ∇φ in the
    /// caller's order, scaled, and downloads those instead (one launch more, the same
    /// download and sync, o N_t values either way). The values are read in place in
    /// CubeCL's host memory (`Device::download_view`, Phase 4S T11): the operator keeps
    /// no host copy of the output.
    ///
    /// # Errors
    ///
    /// The first failure of the evaluation, if any device operation failed (a launch
    /// error surfaces at this download, §12).
    pub fn read_output(&mut self) -> Result<DeviceOutput<'_, T>, KernelError> {
        let (gradients, m) = (self.host.gradients(), self.host.vectors());
        let stores = &self.stores;
        if let Some(pass) = &mut self.pass {
            self.link.run(DataKind::Output, |d| {
                gather_output(
                    d,
                    &pass.order,
                    stores.target_output.as_slice(),
                    (gradients, m),
                    pass.values.as_slice_mut(),
                )
            });
        }
        let source = match &self.pass {
            None => stores.target_output.as_slice(),
            Some(pass) => pass.values.as_slice(),
        };
        let values = self.link.run(DataKind::Output, |d| d.download_view(source));
        // The stage windows, read after the download: the stream is idle. A window
        // without device work measures nothing and times zero.
        if self.link.error.is_none() && !self.pending.is_empty() {
            let mut timings = DeviceStageTimings::default();
            let mut on_device = true;
            for (stage, time) in self.pending.drain(..) {
                on_device &= time.on_device();
                timings.set(stage, time.resolve().unwrap_or_default());
            }
            self.stage_timings = on_device.then_some(timings);
        }
        self.evaluation_counters = self.link.device.counters();
        match (&self.link.error, values) {
            (Some(error), _) => Err(error.clone()),
            (None, Some(values)) => Ok(match self.pass {
                None => DeviceOutput::LeafOrder {
                    values: OutputValues::new(values),
                    offsets: &self.output_offsets,
                },
                Some(_) => DeviceOutput::CallerOrder(OutputValues::new(values)),
            }),
            (None, None) => unreachable!("a download without a failure gives its values"),
        }
    }

    /// Downloads the target output of the last evaluation in the evaluator's layout,
    /// unscaled, for the test oracle of the output pass (`Fmm::reference_output`, Phase 4S
    /// T9): one download, counted toward the evaluation counters until the next
    /// evaluation's `reset`.
    ///
    /// # Errors
    ///
    /// As `Device::download`.
    pub fn download_target_output(&mut self) -> Result<LeafStore<T>, KernelError> {
        let counts: Vec<usize> = self
            .output_offsets
            .windows(2)
            .map(|w| w[1] - w[0])
            .collect();
        let mut store = LeafStore::new(&counts, self.output_point_size);
        self.link
            .device
            .download(self.stores.target_output.as_slice(), store.as_mut_slice())?;
        Ok(store)
    }

    /// Downloads the multipoles and the locals of every level, in the `LevelBuffers`
    /// layout (box t of level l at the level's offset plus t (p + 1)²), for tests and
    /// reports: two downloads, counted toward the evaluation counters until the next
    /// evaluation's `reset`.
    ///
    /// # Errors
    ///
    /// As `Device::download`.
    pub fn download_expansions(&mut self) -> Result<(Vec<T>, Vec<T>), KernelError> {
        let mut multipoles = vec![T::default(); self.stores.multipoles.len()];
        let mut locals = vec![T::default(); self.stores.locals.len()];
        let device = &mut self.link.device;
        device.download(self.stores.multipoles.as_slice(), &mut multipoles)?;
        device.download(self.stores.locals.as_slice(), &mut locals)?;
        Ok((multipoles, locals))
    }

    /// The host operator of the fallback kinds.
    pub fn host(&self) -> &LaplaceOperator<T> {
        &self.host
    }

    /// The host operator, mutably (for `set_serial`).
    pub fn host_mut(&mut self) -> &mut LaplaceOperator<T> {
        &mut self.host
    }

    /// The device.
    pub fn device(&self) -> &Device {
        &self.link.device
    }

    /// The views on the device.
    pub fn views(&self) -> &DeviceViews {
        &self.views
    }

    /// Downloads every view, for tests and reports. Its transfers count toward the
    /// evaluation counters until the next evaluation's `reset`.
    ///
    /// # Errors
    ///
    /// As `Device::download`.
    pub fn download_views(&mut self) -> Result<ViewsImage, KernelError> {
        self.views.download(&mut self.link.device)
    }

    /// What the operator runs on and how.
    pub fn report(&self) -> &DeviceReport {
        &self.report
    }

    /// The transfers, launches and syncs of the build and of the last evaluation.
    pub fn counters(&self) -> DeviceCounters {
        DeviceCounters {
            build: self.build_counters,
            evaluation: self.evaluation_counters,
            build_traffic: self.build_traffic,
            evaluation_traffic: self.link.traffic,
            received_levels: self.exchanges.received_levels,
            reduction_levels: self.exchanges.reduction_levels,
        }
    }

    /// Where `kind` runs.
    pub fn placement(&self, kind: OperatorKind) -> Placement {
        self.placement[kind as usize]
    }

    /// The value range of `levels` in the multipole and local buffers.
    pub(super) fn level_values(&self, levels: Range<usize>) -> Range<usize> {
        self.level_offsets[levels.start]..self.level_offsets[levels.end]
    }

    /// The value range of the local leaves `leaves` in the target output.
    pub(super) fn output_values(&self, leaves: &Range<usize>) -> Range<usize> {
        let (offsets, o) = (&self.output_offsets, self.output_point_size);
        offsets[leaves.start] * o..offsets[leaves.end] * o
    }

    /// Downloads `levels` of `store` into its mirror (nothing for an empty range).
    pub(super) fn fetch_levels(&mut self, store: Level, levels: Range<usize>) {
        let values = self.level_values(levels);
        if values.is_empty() {
            return;
        }
        let (stores, mirrors) = (&self.stores, self.mirrors.as_mut().expect(MIRRORS));
        let (buffer, mirror, data) = match store {
            Level::Multipoles => (
                &stores.multipoles,
                &mut mirrors.multipoles,
                DataKind::FallbackMultipoles,
            ),
            Level::Locals => (
                &stores.locals,
                &mut mirrors.locals,
                DataKind::FallbackLocals,
            ),
        };
        self_fetch(
            &mut self.link,
            data,
            buffer.slice(values.clone()),
            &mut mirror.as_mut_slice()[values],
        );
    }

    /// Uploads `level` of `store` from its mirror.
    pub(super) fn send_level(&mut self, store: Level, level: usize) {
        let values = self.level_values(level..level + 1);
        if values.is_empty() {
            return;
        }
        let (stores, mirrors) = (&mut self.stores, self.mirrors.as_ref().expect(MIRRORS));
        let (buffer, mirror, data) = match store {
            Level::Multipoles => (
                &mut stores.multipoles,
                &mirrors.multipoles,
                DataKind::FallbackMultipoles,
            ),
            Level::Locals => (
                &mut stores.locals,
                &mirrors.locals,
                DataKind::FallbackLocals,
            ),
        };
        self_send(
            &mut self.link,
            data,
            buffer.slice_mut(values.clone()),
            &mirror.as_slice()[values],
        );
    }

    /// Downloads the target output of `leaves` into its mirror.
    pub(super) fn fetch_output(&mut self, leaves: &Range<usize>) {
        let values = self.output_values(leaves);
        if !values.is_empty() {
            let mirror = output_mirror(&mut self.mirrors);
            self_fetch(
                &mut self.link,
                DataKind::FallbackTargetOutput,
                self.stores.target_output.slice(values.clone()),
                &mut mirror.as_mut_slice()[values],
            );
        }
    }

    /// Uploads the target output of `leaves` from its mirror.
    pub(super) fn send_output(&mut self, leaves: &Range<usize>) {
        let values = self.output_values(leaves);
        if !values.is_empty() {
            let mirror = output_mirror(&mut self.mirrors);
            self_send(
                &mut self.link,
                DataKind::FallbackTargetOutput,
                self.stores.target_output.slice_mut(values.clone()),
                &mirror.as_slice()[values],
            );
        }
    }

    /// True if a host-fallback call can go ahead: no earlier failure.
    pub(super) fn healthy(&self) -> bool {
        self.link.error.is_none()
    }
}

/// The panic message of a host-fallback call without mirrors.
pub(super) const MIRRORS: &str = "host-fallback kinds have host mirrors";

/// [`Link::run`] for a download.
fn self_fetch<E: DeviceElement>(
    link: &mut Link,
    data: DataKind,
    slice: DeviceSlice<'_, E>,
    out: &mut [E],
) {
    link.run(data, |d| d.download(slice, out));
}

/// [`Link::run`] for an upload.
fn self_send<E: DeviceElement>(
    link: &mut Link,
    data: DataKind,
    slice: DeviceSliceMut<'_, E>,
    values: &[E],
) {
    link.run(data, |d| d.write(slice, values));
}

/// A kernel error at build as an [`FmmError`].
pub(super) fn device_error(error: KernelError) -> FmmError {
    FmmError::Device(error.to_string())
}
