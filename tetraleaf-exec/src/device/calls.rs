//! The level calls of [`DeviceOperator`] (Helmholtz CHA.8, moved from `device.rs` unchanged): its
//! [`FmmSizes`] and [`FmmOperator`] and the translations on the device.

use super::*;

impl<T: DeviceScalar> FmmSizes for DeviceOperator<T> {
    type Value = T;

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

impl<T: DeviceScalar> DeviceOperator<T> {
    /// The plan and view of the M2M (of `pass`) or L2L level call of `level`.
    fn translation(
        &self,
        kind: OperatorKind,
        level: usize,
        pass: Option<UpwardPass>,
    ) -> (&GroupedPlan, &GroupedView) {
        let (translations, views) = (&self.translations, &self.views.levels[level]);
        match (kind, pass) {
            (OperatorKind::M2m, Some(UpwardPass::Local)) => {
                (&translations.m2m_local[level].plan, &views.m2m_local)
            }
            (OperatorKind::M2m, Some(UpwardPass::Global)) => {
                (&translations.m2m_global[level].plan, &views.m2m_global)
            }
            (OperatorKind::L2l, None) => (&translations.l2l[level].plan, &views.l2l),
            _ => unreachable!("M2M with a pass or L2L"),
        }
    }

    /// M2M (of `pass`, children on `level + 1` into parents on `level`) or L2L (parents on
    /// `level − 1` into children on `level`) on the device: the grouped translation of
    /// the level's view with the dense octant tables, three launches per chunk (T8).
    fn translate_on_device(&mut self, kind: OperatorKind, level: usize, pass: Option<UpwardPass>) {
        let (input, accumulate) = match kind {
            OperatorKind::M2m => (level + 1, Accumulate::Rows),
            _ => (level - 1, Accumulate::Scatter),
        };
        let input = self.level_values(input..input + 1);
        let output = self.level_values(level..level + 1);
        let Self {
            translations,
            views,
            tables,
            stores,
            link,
            ..
        } = self;
        let views = &views.levels[level];
        let (plan, view, table, buffer) = match (kind, pass) {
            (OperatorKind::M2m, Some(UpwardPass::Local)) => (
                &translations.m2m_local[level].plan,
                &views.m2m_local,
                &tables.m2m,
                &mut stores.multipoles,
            ),
            (OperatorKind::M2m, Some(UpwardPass::Global)) => (
                &translations.m2m_global[level].plan,
                &views.m2m_global,
                &tables.m2m,
                &mut stores.multipoles,
            ),
            (OperatorKind::L2l, None) => (
                &translations.l2l[level].plan,
                &views.l2l,
                &tables.l2l,
                &mut stores.locals,
            ),
            _ => unreachable!("M2M with a pass or L2L"),
        };
        let scratch = &mut translations.scratch;
        link.run(DataKind::Output, |d| {
            grouped(
                d,
                plan,
                view,
                accumulate,
                table,
                Operands::Shared {
                    buffer,
                    input,
                    output,
                },
                scratch,
            )
        });
    }

    /// M2L of `level` on the device, from the multipoles into the locals of the level: under
    /// `Rotation` the rotation kernel over the level's V view, one launch (T10,
    /// device-path.md §6.6); otherwise the grouped translation with the 316 dense offset
    /// tables, three launches per chunk (T9, device-path.md §6.4).
    fn m2l_on_device(&mut self, level: usize) {
        let values = self.level_values(level..level + 1);
        let Self {
            translations,
            views,
            tables,
            stores,
            link,
            ..
        } = self;
        if let Some(waves) = &tables.plane_wave {
            // Merge and shift (Helmholtz CH7.5b): four launches per chunk of parents.
            let layout = translations.plane_wave_layout;
            let Translations {
                plane_waves,
                plane_wave_scratch,
                ..
            } = translations;
            for chunk in &plane_waves[level] {
                let scratch = plane_wave_scratch
                    .as_mut()
                    .expect("a plane-wave level call has its scratch");
                link.run(DataKind::Output, |d| {
                    tetraleaf_kernels::plane_wave::m2l(
                        d,
                        layout,
                        chunk,
                        waves,
                        stores.multipoles.slice(values.clone()),
                        stores.locals.slice_mut(values.clone()),
                        scratch,
                    )
                });
            }
            return;
        }
        if let Some(rotation) = &tables.rotation {
            let (plan, view) = (&translations.rotation[level], &views.levels[level].v);
            let layout = translations.rotation_layout;
            link.run(DataKind::Output, |d| {
                tetraleaf_kernels::rotation::m2l(
                    d,
                    layout,
                    plan,
                    view,
                    rotation,
                    stores.multipoles.slice(values.clone()),
                    stores.locals.slice_mut(values),
                )
            });
            return;
        }
        let table = tables
            .m2l
            .as_ref()
            .expect("M2L on the device has its tables");
        let (plan, view) = (&translations.m2l[level].plan, &views.levels[level].v);
        let scratch = &mut translations.scratch;
        link.run(DataKind::Output, |d| {
            grouped(
                d,
                plan,
                view,
                Accumulate::Rows,
                table,
                Operands::Separate {
                    input: stores.multipoles.slice(values.clone()),
                    output: stores.locals.slice_mut(values),
                },
                scratch,
            )
        });
    }

    /// P2M (`irregular` false) or P2L of `level` on the device: one launch from the
    /// level's view, adding into the multipoles or locals of the level (T7).
    fn expand_on_device(&mut self, level: usize, irregular: bool) {
        let values = self.level_values(level..level + 1);
        let views = &self.views;
        let inputs = SourceInputs {
            view: if irregular {
                &views.levels[level].x
            } else {
                &views.levels[level].p2m
            },
            level,
            boxes: &views.boxes,
            leaves: &views.leaves,
            source_offsets: &views.source_offsets,
            sources: self.stores.sources.as_slice(),
            vectors: self.host.vectors(),
            source_kind: source_kind(self.host.sources()),
        };
        let (layout, p) = (self.leaf_layout, self.host.p());
        let out = if irregular {
            &mut self.stores.locals
        } else {
            &mut self.stores.multipoles
        };
        self.link.run(DataKind::Output, |d| {
            let out = out.slice_mut(values);
            if irregular {
                tetraleaf_kernels::leaf::p2l(d, layout, p, &inputs, out)
            } else {
                tetraleaf_kernels::leaf::p2m(d, layout, p, &inputs, out)
            }
        });
    }

    /// L2P (`irregular` false) or M2P of the leaves `leaves` of `level` on the device: one
    /// launch from the level's view, the locals of the level or the multipoles of the
    /// level below, adding into the target output (T7).
    fn evaluate_on_device(&mut self, level: usize, leaves: &Range<usize>, irregular: bool) {
        let entry_level = level + usize::from(irregular);
        let values = self.level_values(entry_level..entry_level + 1);
        let views = &self.views;
        let view = if irregular {
            &views.levels[level].w
        } else {
            &views.levels[level].l2p
        };
        debug_assert_eq!(view.nrows(), leaves.len());
        let inputs = TargetInputs {
            view,
            level,
            first_leaf: leaves.start,
            boxes: &views.boxes,
            leaves: &views.leaves,
            target_offsets: &views.target_offsets,
            target_input: self.stores.target_input.as_slice(),
            vectors: self.host.vectors(),
        };
        let (layout, p, gradients) = (self.leaf_layout, self.host.p(), self.host.gradients());
        let coefficients = if irregular {
            self.stores.multipoles.slice(values)
        } else {
            self.stores.locals.slice(values)
        };
        let output = &mut self.stores.target_output;
        self.link.run(DataKind::Output, |d| {
            let output = output.as_slice_mut();
            if irregular {
                tetraleaf_kernels::leaf::m2p(d, layout, p, gradients, &inputs, coefficients, output)
            } else {
                tetraleaf_kernels::leaf::l2p(d, layout, p, gradients, &inputs, coefficients, output)
            }
        });
    }
}

/// Every kind on the host fallback ([module documentation](super#host-fallback-7)):
/// download, the host operator's own method on the mirrors, upload; every kind with a
/// device kernel on the device unless it falls back ([module
/// documentation](super#p2p-on-the-device-t6), [the leaf
/// operators](super#the-leaf-operators-on-the-device-t7), [M2M and
/// L2L](super#m2m-and-l2l-on-the-device-t8), [dense M2L](super#dense-m2l-on-the-device-t9),
/// [rotation M2L](super#rotation-m2l-on-the-device-t10)).
impl<T: DeviceScalar> FmmOperator for DeviceOperator<T> {
    /// The evaluator's data movements (Phase 5 T8, docs/design/distributed-fmm.md §7.1):
    /// the device mirrors each one, as the [module documentation](super#several-ranks-phase-5-t8)
    /// lists; on one rank only `Reset` moves anything.
    fn host_data(&mut self, event: HostData<'_, T>) {
        match event {
            HostData::Reset => self.reset_evaluation(),
            // `Fmm` writes the charges of the sent leaves into the host chunks before the
            // stages; the coordinates are there from the build.
            HostData::SendSources { .. } => {}
            HostData::ReceivedSources { leaves, sources } => {
                self.receive_sources(sources.range(leaves).as_slice());
            }
            HostData::SendReduction {
                level,
                exchange,
                multipoles,
            } => self.send_reduction(level, exchange.send_boxes(level), multipoles),
            HostData::ReceivedReduction {
                level, exchange, ..
            } => self.receive_reduction(level, exchange.receive_buffer(level)),
            HostData::SendMultipoles { multipoles, .. } => self.send_multipoles(multipoles),
            HostData::ReceivedTop { top, .. } => self.receive_top(top.gathered()),
            HostData::ReceivedMultipoles {
                level, exchange, ..
            } => self.receive_multipoles(level, exchange.receive_buffer(level)),
            // `Fmm` builds its plan without `PlanRules::global_locals` (Helmholtz CH8.6a), so
            // its evaluator never copies a local.
            HostData::SendGlobalLocals { .. } | HostData::ReceivedGlobalLocals { .. } => {
                unreachable!("the device path takes no plan with the assigned `Global` locals")
            }
        }
    }

    fn p2m(&mut self, batch: P2m<'_, T>) {
        let level = batch.level;
        if batch.leaves.is_empty() || !self.healthy() {
            return;
        }
        if self.placement(OperatorKind::P2m) == Placement::Device {
            self.expand_on_device(level, false);
            return;
        }
        self.fetch_levels(Level::Multipoles, level..level + 1);
        if !self.healthy() {
            return;
        }
        let mirrors = self.mirrors.as_mut().expect(MIRRORS);
        self.host.p2m(P2m {
            multipoles: mirrors.multipoles.level_mut(level),
            ..batch
        });
        self.send_level(Level::Multipoles, level);
    }

    fn m2m(&mut self, batch: M2m<'_, T>) {
        let level = batch.level;
        if batch.children.is_empty() || !self.healthy() {
            return;
        }
        if self.placement(OperatorKind::M2m) == Placement::Device {
            // The device's view holds a column per charge vector (`views::Columns`): m pairs
            // per pair of the batch.
            debug_assert_eq!(
                batch.children.len() * self.host.vectors(),
                self.translation(OperatorKind::M2m, level, Some(batch.pass))
                    .0
                    .len()
            );
            self.translate_on_device(OperatorKind::M2m, level, Some(batch.pass));
            return;
        }
        self.fetch_levels(Level::Multipoles, level..level + 2);
        if !self.healthy() {
            return;
        }
        let mirrors = self.mirrors.as_mut().expect(MIRRORS);
        let (multipoles, child_multipoles) = mirrors.multipoles.parent_child_mut(level);
        self.host.m2m(M2m {
            multipoles,
            child_multipoles,
            ..batch
        });
        self.send_level(Level::Multipoles, level);
    }

    fn m2l(&mut self, batch: M2l<'_, T>) {
        let level = batch.level;
        if batch.pairs.is_empty() || !self.healthy() {
            return;
        }
        if self.placement(OperatorKind::M2l) == Placement::Device {
            debug_assert!(
                self.tables.plane_wave.is_some()
                    || batch.pairs.len() * self.host.vectors()
                        == match self.tables.rotation {
                            Some(_) => self.translations.rotation[level].len(),
                            None => self.translations.m2l[level].plan.len(),
                        }
            );
            self.m2l_on_device(level);
            return;
        }
        self.fetch_levels(Level::Multipoles, level..level + 1);
        self.fetch_levels(Level::Locals, level..level + 1);
        if !self.healthy() {
            return;
        }
        let mirrors = self.mirrors.as_mut().expect(MIRRORS);
        self.host.m2l(M2l {
            multipoles: mirrors.multipoles.level(level),
            locals: mirrors.locals.level_mut(level),
            ..batch
        });
        self.send_level(Level::Locals, level);
    }

    fn p2l(&mut self, batch: P2l<'_, T>) {
        let level = batch.level;
        if batch.x.is_empty() || !self.healthy() {
            return;
        }
        if self.placement(OperatorKind::P2l) == Placement::Device {
            self.expand_on_device(level, true);
            return;
        }
        self.fetch_levels(Level::Locals, level..level + 1);
        if !self.healthy() {
            return;
        }
        let mirrors = self.mirrors.as_mut().expect(MIRRORS);
        self.host.p2l(P2l {
            locals: mirrors.locals.level_mut(level),
            ..batch
        });
        self.send_level(Level::Locals, level);
    }

    fn l2l(&mut self, batch: L2l<'_, T>) {
        let level = batch.level;
        if batch.parents.is_empty() || !self.healthy() {
            return;
        }
        if self.placement(OperatorKind::L2l) == Placement::Device {
            debug_assert_eq!(
                batch.parents.len() * self.host.vectors(),
                self.translation(OperatorKind::L2l, level, None).0.len()
            );
            self.translate_on_device(OperatorKind::L2l, level, None);
            return;
        }
        self.fetch_levels(Level::Locals, level - 1..level + 1);
        if !self.healthy() {
            return;
        }
        let mirrors = self.mirrors.as_mut().expect(MIRRORS);
        let (locals, parent_locals) = mirrors.locals.child_parent_mut(level - 1);
        self.host.l2l(L2l {
            locals,
            parent_locals,
            ..batch
        });
        self.send_level(Level::Locals, level);
    }

    fn l2p(&mut self, batch: L2p<'_, T>) {
        let (level, leaves) = (batch.level, batch.leaves.clone());
        if batch.boxes.is_empty() || self.output_values(&leaves).is_empty() || !self.healthy() {
            return;
        }
        if self.placement(OperatorKind::L2p) == Placement::Device {
            self.evaluate_on_device(level, &leaves, false);
            return;
        }
        self.fetch_levels(Level::Locals, level..level + 1);
        self.fetch_output(&leaves);
        if !self.healthy() {
            return;
        }
        let mirrors = self.mirrors.as_mut().expect(MIRRORS);
        let target_output = mirrors.target_output.as_mut().expect(MIRRORS);
        self.host.l2p(L2p {
            locals: mirrors.locals.level(level),
            target_output: target_output.range_mut(leaves.clone()),
            ..batch
        });
        self.send_output(&leaves);
    }

    fn m2p(&mut self, batch: M2p<'_, T>) {
        let (level, leaves) = (batch.level, batch.leaves.clone());
        if batch.w.is_empty() || self.output_values(&leaves).is_empty() || !self.healthy() {
            return;
        }
        if self.placement(OperatorKind::M2p) == Placement::Device {
            // A non-empty W list names boxes of level + 1, which then exists.
            self.evaluate_on_device(level, &leaves, true);
            return;
        }
        // A non-empty W list names boxes of level + 1, which then exists.
        self.fetch_levels(Level::Multipoles, level + 1..level + 2);
        self.fetch_output(&leaves);
        if !self.healthy() {
            return;
        }
        let mirrors = self.mirrors.as_mut().expect(MIRRORS);
        let target_output = mirrors.target_output.as_mut().expect(MIRRORS);
        self.host.m2p(M2p {
            multipoles: mirrors.multipoles.level(level + 1),
            target_output: target_output.range_mut(leaves.clone()),
            ..batch
        });
        self.send_output(&leaves);
    }

    fn p2p(&mut self, batch: P2p<'_, T>) {
        let leaves = batch.leaves.clone();
        if batch.near.is_empty() || self.output_values(&leaves).is_empty() || !self.healthy() {
            return;
        }
        if self.placement(OperatorKind::P2p) == Placement::Device {
            // One launch: the level's near view on the device, rows `leaves` (T6).
            let views = &self.views;
            let near = &views.levels[batch.level].near;
            debug_assert_eq!(near.nrows(), leaves.len());
            let inputs = P2pInputs {
                near,
                first_leaf: leaves.start,
                leaves: &views.leaves,
                source_offsets: &views.source_offsets,
                sources: self.stores.sources.as_slice(),
                target_offsets: &views.target_offsets,
                target_input: self.stores.target_input.as_slice(),
                vectors: self.host.vectors(),
                source_kind: source_kind(self.host.sources()),
            };
            let (layout, gradients) = (self.p2p_layout, self.host.gradients());
            let output = &mut self.stores.target_output;
            self.link.run(DataKind::Output, |d| {
                tetraleaf_kernels::p2p::p2p(d, layout, gradients, &inputs, output.as_slice_mut())
            });
            return;
        }
        self.fetch_output(&leaves);
        if !self.healthy() {
            return;
        }
        self.host.p2p(P2p {
            target_output: output_mirror(&mut self.mirrors).range_mut(leaves.clone()),
            ..batch
        });
        self.send_output(&leaves);
    }
}

/// The target-output mirror of host-fallback calls, which exists with L2P, M2P or P2P on
/// the host, the only kinds that call for it.
pub(super) fn output_mirror<T>(mirrors: &mut Option<Mirrors<T>>) -> &mut LeafStore<T> {
    mirrors
        .as_mut()
        .and_then(|m| m.target_output.as_mut())
        .expect(MIRRORS)
}
