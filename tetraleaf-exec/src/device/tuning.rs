//! The device operator's autotuning (Helmholtz CHA.8, moved from `device.rs` unchanged): the GEMM and
//! P2P decisions of a build ([module documentation](super#autotune-t12-c47-cratetune)) and the device M2L
//! strategy's timing for `FmmBuilder::build`.

use super::*;

impl<T: DeviceScalar> DeviceOperator<T> {
    /// The GEMM decisions of the grouped level calls (T12, [`crate::tune`]): under
    /// `DeviceGemm::Auto`, one decision per (kind, pair bucket) with a level call, M2L
    /// first, then M2M and L2L, larger buckets first, each timed on its bucket's largest
    /// level call (with a tuning cache that lacks it) or taken from the cache or the
    /// static rule; then the plans of the level calls whose choice changed are rebuilt, and
    /// what no chosen plan needs (library copies, scratch) is released.
    pub(super) fn tune_translations(&mut self, columns: &ColumnViews) -> Result<(), FmmError> {
        let Some(mut tuner) = self.tuner.take() else {
            return Ok(());
        };
        if self.options.gemm != DeviceGemm::Auto {
            self.tuner = Some(tuner);
            return Ok(());
        }
        tuner.start_phase();
        let info = self.link.device.info().clone();
        let n = self.n();
        let budget = self.options.scratch_budget;
        let vectors = self.vectors();
        // The largest level call of each decision.
        let mut decisions: Vec<(Decision, CallId, usize)> = Vec::new();
        for &(kind, pass) in &GROUPED {
            for (level, call) in self.translations.calls(kind, pass).iter().enumerate() {
                // The plan's pairs key the decision whatever m (`new`).
                let pairs = call.plan.len() / self.vectors();
                if pairs == 0 {
                    continue;
                }
                let decision = Decision::Gemm {
                    kind,
                    bucket: bucket(pairs),
                };
                match decisions.iter_mut().find(|d| d.0 == decision) {
                    Some(entry) if entry.2 >= pairs => {}
                    Some(entry) => *entry = (decision, (kind, pass, level), pairs),
                    None => decisions.push((decision, (kind, pass, level), pairs)),
                }
            }
        }
        let rank = |kind: OperatorKind| match kind {
            OperatorKind::M2l => 0,
            OperatorKind::M2m => 1,
            _ => 2,
        };
        decisions.sort_by_key(|&(decision, (kind, _, _), _)| {
            let Decision::Gemm { bucket, .. } = decision else {
                unreachable!("GEMM decisions")
            };
            (rank(kind), std::cmp::Reverse(bucket))
        });
        for &(decision, call, pairs) in &decisions {
            // A gather the builder names holds for every candidate (the candidates that then
            // coincide are timed once).
            let mut candidates: Vec<Candidate> = Vec::new();
            for mut choice in gemm_candidates(&info, T::FLOAT, n, call.0, budget.is_none()) {
                if let Some(budget) = budget {
                    choice.budget = budget;
                }
                let candidate = Candidate::Gemm(named_gather(choice, self.options.gather));
                if !candidates.contains(&candidate) {
                    candidates.push(candidate);
                }
            }
            tuner.decide(
                decision,
                (Some(call.2), pairs),
                candidates,
                |candidate, deadline| {
                    let choice = candidate.gemm().expect("a GEMM candidate");
                    self.time_grouped(columns, call, &choice, deadline)
                },
            );
        }
        tuner.end_phase();
        // Every level call takes its decision's choice.
        for &(kind, pass) in &GROUPED {
            for level in 0..self.translations.calls(kind, pass).len() {
                let call = &self.translations.calls(kind, pass)[level];
                let pairs = call.plan.len() / self.vectors();
                if pairs == 0 {
                    continue;
                }
                let decision = Decision::Gemm {
                    kind,
                    bucket: bucket(pairs),
                };
                let Some(mut choice) = tuner.decided(decision).and_then(|c| c.gemm()) else {
                    continue;
                };
                // A budget the builder names holds for every level call, as in the plans
                // built before tuning (the scratch is sized for it), and so does a gather.
                if let Some(budget) = self.options.scratch_budget {
                    choice.budget = budget;
                }
                choice = named_gather(choice, self.options.gather);
                if choice == call.choice {
                    continue;
                }
                let Self {
                    link,
                    tables,
                    translations,
                    ..
                } = self;
                let rebuilt = plan_level_call(
                    link,
                    columns,
                    (kind, pass, level),
                    &vector_settings(&choice, &info, (n, vectors), budget, self.options.reduction),
                    tables,
                    &mut translations.scratch,
                )?;
                translations.calls_mut(kind, pass)[level] = LevelCall {
                    plan: rebuilt,
                    choice,
                };
            }
        }
        self.tuner = Some(tuner);
        self.release_unused()?;
        self.report.translations = translation_reports(&self.translations);
        Ok(())
    }

    /// The order n = (p + 1)² of the tables.
    fn n(&self) -> usize {
        let p = self.host.p();
        (p + 1) * (p + 1)
    }

    /// The charge vectors m (Phase 6 T5).
    fn vectors(&self) -> usize {
        self.host.vectors()
    }

    /// The values of a box's multipole or local: m n, one column of the exchanges'
    /// gathers and scatters.
    pub(super) fn box_size(&self) -> usize {
        self.vectors() * self.n()
    }

    /// Times the grouped level call (`kind`, `pass`, `level`) with a plan built for
    /// `choice` (T12), on the operator's own buffers (their values do not matter: every
    /// evaluation zeroes them first).
    fn time_grouped(
        &mut self,
        columns: &ColumnViews,
        (kind, pass, level): (OperatorKind, Option<UpwardPass>, usize),
        choice: &GemmChoice,
        deadline: Instant,
    ) -> Result<Duration, Rejection> {
        let info = self.link.device.info().clone();
        let n = self.n();
        let budget_named = self.options.scratch_budget;
        let vectors = self.vectors();
        if let GemmKind::HandWritten(layout) = choice.gemm {
            layout
                .check_for(&info, n, T::FLOAT)
                .map_err(|e| Rejection::Unregistered(e.to_string()))?;
        }
        let input = match kind {
            OperatorKind::M2m => level + 1,
            OperatorKind::L2l => level - 1,
            _ => level,
        };
        let (input, output) = (
            self.level_values(input..input + 1),
            self.level_values(level..level + 1),
        );
        let Self {
            link,
            views,
            tables,
            stores,
            translations,
            ..
        } = self;
        let family = match kind {
            OperatorKind::M2m => &tables.m2m,
            OperatorKind::L2l => &tables.l2l,
            _ => tables
                .m2l
                .as_ref()
                .expect("M2L on the device has its tables"),
        };
        if choice.is_library() && !family.has_library_copy() {
            return Err(Rejection::Unregistered(
                "the tables have no library copy".into(),
            ));
        }
        // The operator's scratch is sized at build for every candidate the tuner registers
        // itself; an offered candidate with wider chunks (a `TuningHook`) is not timed, and
        // is checked before its plan is built (which asserts that the scratch holds it).
        let batch_offsets = columns.batch_offsets((kind, pass, level));
        let settings = vector_settings(
            choice,
            &info,
            (n, vectors),
            budget_named,
            self.options.reduction,
        );
        let wanted = settings.size(
            info.backend,
            T::FLOAT,
            batch_offsets,
            columns.rows((kind, pass, level)),
        );
        if !ScratchColumns::of(&translations.scratch, n).covers(wanted) {
            return Err(Rejection::Skipped(format!(
                "its chunks need a scratch of {} and {} values, the operator's holds {} and {}",
                wanted.gathered * n,
                wanted.columns * n,
                translations.scratch.gathered_len(),
                translations.scratch.len()
            )));
        }
        let candidate = plan_level_call(
            link,
            columns,
            (kind, pass, level),
            &settings,
            tables,
            &mut translations.scratch,
        )
        .map_err(|e| Rejection::Failed(e.to_string()))?;
        if choice.is_library() && candidate.gemm() != Gemm::Library {
            return Err(Rejection::Unregistered(format!(
                "the library does not take the level's shapes: {}",
                candidate.library_rejection().unwrap_or("not a candidate")
            )));
        }
        // The smaller budget of the tuner's own candidates, when the builder names none.
        if budget_named.is_none()
            && choice.budget < default_scratch_bytes(&info)
            && candidate.nchunks() <= 1
        {
            return Err(Rejection::Unregistered(
                "one chunk under either budget: the default budget's plan".into(),
            ));
        }
        let level_views = &views.levels[level];
        let (view, accumulate) = match (kind, pass) {
            (OperatorKind::M2m, Some(UpwardPass::Local)) => {
                (&level_views.m2m_local, Accumulate::Rows)
            }
            (OperatorKind::M2m, _) => (&level_views.m2m_global, Accumulate::Rows),
            (OperatorKind::L2l, _) => (&level_views.l2l, Accumulate::Scatter),
            _ => (&level_views.v, Accumulate::Rows),
        };
        let scratch = &mut translations.scratch;
        time_launches(&mut link.device, deadline, |d| {
            let operands = match kind {
                OperatorKind::M2m => Operands::Shared {
                    buffer: &mut stores.multipoles,
                    input: input.clone(),
                    output: output.clone(),
                },
                OperatorKind::L2l => Operands::Shared {
                    buffer: &mut stores.locals,
                    input: input.clone(),
                    output: output.clone(),
                },
                _ => Operands::Separate {
                    input: stores.multipoles.slice(input.clone()),
                    output: stores.locals.slice_mut(output.clone()),
                },
            };
            grouped(d, &candidate, view, accumulate, family, operands, scratch)
        })
        .map_err(Rejection::from)
    }

    /// Releases what no chosen plan needs after tuning (T12): the library copy of a family
    /// whose level calls all run the hand-written kernel, and the scratch beyond the widest
    /// chunk of the chosen plans; the report's tables, scratch and memory follow.
    fn release_unused(&mut self) -> Result<(), FmmError> {
        let n = self.n();
        let uses_library = |translations: &Translations<T>, kinds: &[OperatorKind]| {
            GROUPED.iter().any(|&(kind, pass)| {
                kinds.contains(&kind)
                    && translations
                        .calls(kind, pass)
                        .iter()
                        .any(|c| c.plan.gemm() == Gemm::Library)
            })
        };
        let mut freed = 0u64;
        for (kinds, name) in [
            (&[OperatorKind::M2m][..], "M2M (library copy)"),
            (&[OperatorKind::L2l][..], "L2L (library copy)"),
            (&[OperatorKind::M2l][..], "M2L (library copy)"),
        ] {
            if uses_library(&self.translations, kinds) {
                continue;
            }
            let family = match kinds[0] {
                OperatorKind::M2m => Some(&mut self.tables.m2m),
                OperatorKind::L2l => Some(&mut self.tables.l2l),
                _ => self.tables.m2l.as_mut(),
            };
            if let Some(family) = family
                && family.has_library_copy()
            {
                freed += family.release_library_copy();
                self.report.tables.retain(|t| t.name != name);
            }
        }
        let mut needed = ScratchColumns::default();
        for call in GROUPED
            .iter()
            .flat_map(|&(kind, pass)| self.translations.calls(kind, pass))
        {
            needed.gathered = needed.gathered.max(call.plan.gathered_columns());
            needed.products = needed.products.max(call.plan.columns());
        }
        let held = ScratchColumns::of(&self.translations.scratch, n);
        if needed != held {
            let old = held.bytes::<T>(n);
            self.translations.scratch = self
                .link
                .build(DataKind::Points, |d| needed.alloc::<T>(d, n))?;
            let new = needed.bytes::<T>(n);
            freed += old - new;
            self.report.scratch_bytes = new;
        }
        self.report.memory_needed = self.report.memory_needed.saturating_sub(freed);
        Ok(())
    }

    /// The P2P decision (T12, [`crate::tune`]): under `DeviceP2pLayout::Auto` with P2P on
    /// the device, timed on the level with the most near-field pairs (with a tuning cache
    /// that lacks it), after the points are loaded; else from the cache or the static rule.
    pub(super) fn tune_p2p(&mut self) {
        let Some(mut tuner) = self.tuner.take() else {
            return;
        };
        let best = self
            .p2p_levels
            .iter()
            .enumerate()
            .filter(|(_, (_, pairs))| *pairs > 0)
            .max_by_key(|(_, (_, pairs))| *pairs)
            .map(|(level, (leaves, pairs))| (level, leaves.clone(), *pairs));
        if self.placement(OperatorKind::P2p) == Placement::Device
            && self.options.p2p_layout == DeviceP2pLayout::Auto
            && self.host.sources() == SourceType::Charges
            && let Some((level, leaves, pairs)) = best
        {
            tuner.start_phase();
            let info = self.link.device.info().clone();
            let candidates = p2p_candidates(&info)
                .into_iter()
                .map(Candidate::P2p)
                .collect();
            let decision = Decision::P2p {
                bucket: bucket(self.mean_points),
            };
            let choice = tuner.decide(
                decision,
                (Some(level), pairs),
                candidates,
                |candidate, deadline| {
                    let layout = candidate.p2p().expect("a P2P candidate");
                    self.time_p2p(level, &leaves, layout, deadline)
                },
            );
            tuner.end_phase();
            if let Some(layout) = choice.p2p() {
                self.p2p_layout = layout;
                self.report.p2p_layout = layout;
            }
        }
        self.tuner = Some(tuner);
    }

    /// Times the P2P level call of `level` (its local leaves `leaves`) in `layout` (T12),
    /// on the operator's loaded points; the target output it adds into is zeroed by every
    /// evaluation.
    fn time_p2p(
        &mut self,
        level: usize,
        leaves: &Range<usize>,
        layout: P2pLayout,
        deadline: Instant,
    ) -> Result<Duration, Rejection> {
        let kind = source_kind(self.host.sources());
        layout
            .check_sources(self.link.device.info(), T::FLOAT, kind)
            .map_err(|e| Rejection::Unregistered(e.to_string()))?;
        let gradients = self.host.gradients();
        let Self {
            link,
            views,
            stores,
            ..
        } = self;
        let inputs = P2pInputs {
            near: &views.levels[level].near,
            first_leaf: leaves.start,
            leaves: &views.leaves,
            source_offsets: &views.source_offsets,
            sources: stores.sources.as_slice(),
            target_offsets: &views.target_offsets,
            target_input: stores.target_input.as_slice(),
            vectors: self.host.vectors(),
            source_kind: source_kind(self.host.sources()),
        };
        let output = &mut stores.target_output;
        time_launches(&mut link.device, deadline, |d| {
            tetraleaf_kernels::p2p::p2p(d, layout, gradients, &inputs, output.as_slice_mut())
        })
        .map_err(Rejection::from)
    }
}

/// The precision of `T` in `tetraleaf-kernels`' terms.
pub(crate) fn precision_of<T: Stored>() -> tetraleaf_kernels::Precision {
    match T::PRECISION {
        tetraleaf_tables::cache::Precision::F32 => tetraleaf_kernels::Precision::F32,
        tetraleaf_tables::cache::Precision::F64 => tetraleaf_kernels::Precision::F64,
    }
}

/// The M2L strategy of a device FMM of degree p under `M2lStrategy::Auto` with M2L on the
/// device (T12, [`crate::tune`], "When tuning runs"), decided before the tables are built,
/// since it decides which tables the host and the device build: from the cache, by the
/// static rule, or by timing rotation against dense with each M2L GEMM candidate on the
/// plan's largest V level, standalone on `device` (the level's multipoles and locals, its
/// V view, and the candidate's tables through `table_cache` when given, uploaded for the
/// timing and freed after). At p ≥ 12 without `table_cache` the dense candidate would
/// take seconds to build, so the strategy keeps the static rule there and is not stored.
/// Where the static rule gives `PlaneWave` (CUDA, Helmholtz CH7.5e) the strategy is that, not
/// tuned and not stored, before any cache is read. Where dense wins, the GEMM it won with becomes the decision of the M2L level calls of
/// the largest level's bucket.
pub(crate) fn tune_strategy<T: Stored>(
    tuner: &mut Tuner,
    device: &mut Device,
    plan: &Plan,
    p: usize,
    table_cache: Option<&Path>,
    budget: Option<u64>,
) -> M2lStrategy {
    match T::PRECISION {
        tetraleaf_tables::cache::Precision::F32 => {
            strategy::<f32>(tuner, device, plan, p, table_cache, budget)
        }
        tetraleaf_tables::cache::Precision::F64 => {
            strategy::<f64>(tuner, device, plan, p, table_cache, budget)
        }
    }
}

/// [`tune_strategy`] in `T`.
fn strategy<T: DeviceScalar>(
    tuner: &mut Tuner,
    device: &mut Device,
    plan: &Plan,
    p: usize,
    table_cache: Option<&Path>,
    budget: Option<u64>,
) -> M2lStrategy {
    let precision = T::FLOAT;
    let info = device.info().clone();
    let n = (p + 1) * (p + 1);
    let fixed = static_strategy(info.backend, precision, p);
    // Where the static rule gives `PlaneWave` (CUDA, Helmholtz CH7.5e) the decision is not
    // tuned and no cached strategy overrides it: the candidates hold no plane-wave M2L.
    if fixed == M2lStrategy::PlaneWave {
        let note = tuner.enabled().then(|| {
            "the static rule's PlaneWave (merge and shift): not tuned, not stored".to_owned()
        });
        tuner.record_static(Decision::Strategy, Candidate::PlaneWave, note);
        return fixed;
    }
    // A budget the builder names holds for the dense candidates, as for the plans.
    let dense: Vec<Candidate> = gemm_candidates(&info, precision, n, OperatorKind::M2l, false)
        .into_iter()
        .map(|choice| {
            Candidate::Dense(GemmChoice {
                budget: budget.unwrap_or(choice.budget),
                ..choice
            })
        })
        .collect();
    let first = match fixed {
        M2lStrategy::Rotation => Candidate::Rotation,
        _ => dense[0],
    };
    let candidates: Vec<Candidate> = if fixed == M2lStrategy::Rotation {
        std::iter::once(Candidate::Rotation).chain(dense).collect()
    } else {
        dense.into_iter().chain([Candidate::Rotation]).collect()
    };
    if tuner.enabled()
        && tuner.cached(Decision::Strategy).is_none()
        && p >= 12
        && table_cache.is_none()
    {
        tuner.record_static(
            Decision::Strategy,
            first,
            "the dense candidate at p ≥ 12 needs a table cache: not tuned, not stored".to_owned(),
        );
        return fixed;
    }
    let (level, pairs) = (0..plan.nlevels())
        .map(|l| (l, plan.level(l).v().len()))
        .max_by_key(|&(l, k)| (k, std::cmp::Reverse(l)))
        .unwrap_or((0, 0));
    tuner.start_phase();
    let mut bench: Option<StrategyBench<'_, T>> = None;
    let choice = tuner.decide(
        Decision::Strategy,
        (Some(level), pairs),
        candidates,
        |candidate, deadline| {
            if bench.is_none() {
                bench = Some(StrategyBench::new(device, plan, level)?);
            }
            let bench = bench.as_mut().expect("created above");
            match candidate {
                Candidate::Dense(choice) => {
                    bench.time_dense(device, (p, table_cache), choice, deadline)
                }
                // Never timed: the static rule's alone (Helmholtz CH7.5e).
                Candidate::PlaneWave => Err(Rejection::Unregistered(
                    "PlaneWave is the static rule's, never a tuned candidate".to_owned(),
                )),
                _ => bench.time_rotation(device, (p, table_cache), deadline),
            }
        },
    );
    drop(bench);
    tuner.end_phase();
    if choice.strategy() == Some(M2lStrategy::Dense) {
        tuner.record_dense_gemm(bucket(pairs));
    }
    choice.strategy().unwrap_or(fixed)
}

/// The device data of the strategy decision (T12): the largest V level's multipoles and
/// locals (zero), its V view (host and device), and each candidate's tables, created when
/// first timed.
struct StrategyBench<'a, T: DeviceFloat> {
    boxes: usize,
    host_view: &'a VList,
    view: GroupedView,
    multipoles: DeviceBuffer<T>,
    locals: DeviceBuffer<T>,
    dense: Option<(Tables<T>, TranslationScratch<T>)>,
    rotation: Option<(DeviceRotation<T>, RotationPlan)>,
}

impl<'a, T: DeviceScalar> StrategyBench<'a, T> {
    fn new(device: &mut Device, plan: &'a Plan, level: usize) -> Result<Self, Rejection> {
        let boxes = plan.index().len(level);
        let host_view = plan.level(level).v();
        let view = GroupedView::upload(device, &grouped_arrays(host_view), boxes)?;
        Ok(Self {
            boxes,
            host_view,
            view,
            multipoles: device.alloc(0)?,
            locals: device.alloc(0)?,
            dense: None,
            rotation: None,
        })
    }

    /// Allocates the level's multipoles and locals for order n, once.
    fn buffers(&mut self, device: &mut Device, n: usize) -> Result<(), Rejection> {
        if self.multipoles.len() != self.boxes * n {
            self.multipoles = device.alloc(self.boxes * n)?;
            self.locals = device.alloc(self.boxes * n)?;
        }
        Ok(())
    }

    /// Times the level's dense M2L with `choice`.
    fn time_dense(
        &mut self,
        device: &mut Device,
        (p, table_cache): (usize, Option<&Path>),
        choice: &GemmChoice,
        deadline: Instant,
    ) -> Result<Duration, Rejection> {
        let n = (p + 1) * (p + 1);
        let info = device.info().clone();
        if let GemmKind::HandWritten(layout) = choice.gemm {
            layout
                .check_for(&info, n, T::FLOAT)
                .map_err(|e| Rejection::Unregistered(e.to_string()))?;
        }
        self.buffers(device, n)?;
        if self.dense.is_none() {
            let library = library_applies(info.backend, T::FLOAT, n);
            let batch_offsets = self.host_view.batch_offsets();
            // The scratch of the first candidate timed (with the budget of every candidate the
            // tuner registers, the static rule's) and of the library at that budget.
            let mut columns = ScratchColumns::default();
            for c in [
                *choice,
                GemmChoice {
                    budget: choice.budget,
                    ..GemmChoice::library(T::FLOAT)
                },
            ] {
                columns.cover(c.settings(&info, n).size(
                    info.backend,
                    T::FLOAT,
                    batch_offsets,
                    self.boxes,
                ));
            }
            let needed = Tables::<T>::bytes(n, 316, library) + columns.bytes::<T>(n);
            if let Some(limit) = device.available_memory()
                && needed > limit
            {
                return Err(Rejection::Skipped(format!(
                    "the dense tables and scratch need {needed} bytes, {limit} are available"
                )));
            }
            let tables: M2lTables<T> = match table_cache {
                Some(dir) => TableCache::new(dir).load_or_build(p).0,
                None => M2lTables::build(p),
            };
            let tables = Tables::upload(device, tables.matrices().as_slice(), n, library)?;
            let scratch = columns.alloc::<T>(device, n)?;
            self.dense = Some((tables, scratch));
        }
        let (tables, scratch) = self.dense.as_mut().expect("created above");
        if choice.is_library() && !tables.has_library_copy() {
            return Err(Rejection::Unregistered(
                "the tables have no library copy".into(),
            ));
        }
        // A candidate with chunks wider than the scratch so far (a larger budget, offered by
        // a `TuningHook`) gets a scratch of its own width: the scratch is this bench's, and
        // temporary.
        let held = ScratchColumns::of(scratch, n);
        let mut wanted = held;
        wanted.cover(choice.settings(&info, n).size(
            info.backend,
            T::FLOAT,
            self.host_view.batch_offsets(),
            self.boxes,
        ));
        if wanted != held {
            let extra = wanted.bytes::<T>(n).saturating_sub(held.bytes::<T>(n));
            if let Some(limit) = device.available_memory()
                && extra > limit
            {
                return Err(Rejection::Skipped(format!(
                    "its chunks need a scratch of {} and {} values, {limit} bytes are available",
                    wanted.gathered * n,
                    wanted.products * n
                )));
            }
            *scratch = TranslationScratch::<T>::new(device, 0)?;
            *scratch = wanted.alloc::<T>(device, n)?;
        }
        let plan = GroupedPlan::new(
            device,
            &grouped_arrays(self.host_view),
            self.boxes,
            &choice.settings(&info, n),
            tables,
            scratch,
        )?;
        if choice.is_library() && plan.gemm() != Gemm::Library {
            return Err(Rejection::Unregistered(format!(
                "the library does not take the level's shapes: {}",
                plan.library_rejection().unwrap_or("not a candidate")
            )));
        }
        let (view, multipoles, locals) = (&self.view, &self.multipoles, &mut self.locals);
        time_launches(device, deadline, |d| {
            grouped(
                d,
                &plan,
                view,
                Accumulate::Rows,
                tables,
                Operands::Separate {
                    input: multipoles.as_slice(),
                    output: locals.as_slice_mut(),
                },
                scratch,
            )
        })
        .map_err(Rejection::from)
    }

    /// Times the level's rotation M2L in the backend's default layout.
    fn time_rotation(
        &mut self,
        device: &mut Device,
        (p, table_cache): (usize, Option<&Path>),
        deadline: Instant,
    ) -> Result<Duration, Rejection> {
        let n = (p + 1) * (p + 1);
        let layout = RotationLayout::default_for(device.info(), p);
        layout
            .check(device.info(), p, T::FLOAT)
            .map_err(|e| Rejection::Unregistered(e.to_string()))?;
        self.buffers(device, n)?;
        if self.rotation.is_none() {
            let tables: HostRotationTables<T> = match table_cache {
                Some(dir) => TableCache::new(dir).load_or_build(p).0,
                None => HostRotationTables::build(p),
            };
            let arrays = RotationHostArrays::new(tables.tables(RotationOperator::M2l));
            let rotation = DeviceRotation::upload(device, &arrays.arrays())?;
            let plan = RotationPlan::new(device, &grouped_arrays(self.host_view), self.boxes)?;
            self.rotation = Some((rotation, plan));
        }
        let (rotation, plan) = self.rotation.as_ref().expect("created above");
        let (view, multipoles, locals) = (&self.view, &self.multipoles, &mut self.locals);
        time_launches(device, deadline, |d| {
            tetraleaf_kernels::rotation::m2l(
                d,
                layout,
                plan,
                view,
                rotation,
                multipoles.as_slice(),
                locals.as_slice_mut(),
            )
        })
        .map_err(Rejection::from)
    }
}
