//! The construction of [`DeviceOperator`] (Helmholtz CHA.8, moved from `device.rs`):
//! [`DeviceOperator::new`], the points' upload and the end of the build.

use super::*;

use tetraleaf_plan::index::LeafNumbering;

impl<T: DeviceScalar> DeviceOperator<T> {
    /// Creates the operator on `device` for `plan` with `source_counts` points per leaf of
    /// the numbering (the local leaves, then the ghost leaves with their owners' counts:
    /// the evaluator's `SourceExchange::leaf_counts`) and `target_counts` per local leaf:
    /// checks that everything fits in the memory the device reports, then allocates the
    /// stores (zeroed; ghost slots included) and the packed buffers of `exchanges` (Phase 5
    /// T8; none on one rank), uploads the plan views, the exchanges' columns, the geometry
    /// and the tables, and keeps `host` for the host-fallback kinds. The points follow
    /// with [`load_points`](Self::load_points). With the output pass on the device (Phase
    /// 4S T9: `options.output_pass` not [`OutputPass::Host`], on a device with f64
    /// arithmetic) it also uploads the output order of `caller` and allocates the
    /// caller-ordered output.
    ///
    /// `host` must be built as the host path builds its operator (its tables, gradients,
    /// `max_leaf_points`, P2P kernel and pool), so that host-fallback kinds give the
    /// host path's bits. `tuner` holds the build's tuning key, cache and budget (T12): the
    /// level calls' GEMMs and the P2P layout come from its decisions, cache or static rule,
    /// and the GEMM decisions it lacks are tuned at the end of this call ([module
    /// documentation](super#autotune-t12-c47-cratetune)).
    ///
    /// # Errors
    ///
    /// [`SettingsError::DeviceMemory`] (as [`FmmError::InvalidSettings`]) if the
    /// buffers do not fit, before anything is allocated; [`FmmError::Device`] if an
    /// allocation or upload fails.
    ///
    /// # Panics
    ///
    /// If the counts do not have one entry per leaf of the numbering (sources) and per
    /// local leaf (targets), `exchanges` names a box the plan does not hold, a view is
    /// malformed, or (with the output pass on the device) `caller` does not place every
    /// target in its leaf.
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        host: LaplaceOperator<T>,
        device: Device,
        plan: &Plan,
        (source_counts, target_counts): (&[usize], &[usize]),
        exchanges: &ExchangeLists,
        caller: CallerOrder<'_>,
        options: &DeviceOptions,
        tuner: Tuner,
    ) -> Result<Self, FmmError> {
        // The host phase sizes everything before anything touches the device; the device
        // phase allocates and uploads. The host phase's views borrow `host` (its tables) and
        // `tuner` until the uploads, so `new` keeps both and wraps the device phase's state.
        let mut held = HostTables::default();
        let phase = Self::host_phase(
            &host,
            &device,
            plan,
            (source_counts, target_counts),
            exchanges,
            options,
            &tuner,
            &mut held,
        )?;
        let DevicePhase {
            link,
            placement,
            p2p_layout,
            leaf_layout,
            stores,
            level_offsets,
            views,
            tables,
            translations,
            mirrors,
            output_offsets,
            o,
            pass,
            exchanges_on_device,
            report,
            stage_timing,
            p2p_levels,
            mean_points,
            columns,
        } = Self::device_phase(phase, device, caller)?;
        let mut operator = Self {
            host,
            link,
            placement,
            p2p_layout,
            leaf_layout,
            stores,
            level_offsets,
            views,
            tables,
            translations,
            mirrors,
            output_offsets,
            output_point_size: o,
            pass,
            exchanges: exchanges_on_device,
            report,
            build_counters: Counters::default(),
            build_traffic: TrafficByData::default(),
            evaluation_counters: Counters::default(),
            stage_windows: stage_timing == StageTiming::DeviceTimestamps,
            window: None,
            pending: Vec::with_capacity(DeviceStage::ALL.len()),
            stage_timings: None,
            options: options.clone(),
            tuner: Some(tuner),
            p2p_levels,
            mean_points,
        };
        operator.tune_translations(&columns)?;
        Ok(operator)
    }

    /// The host phase of [`new`](Self::new) (review 2026-12-06, C2): the plan's columns, the
    /// tables (the host's, or built or loaded into `held`), the placement, the GEMM choices,
    /// the plans' sizes, the exchanges' columns and the memory check, before anything is
    /// allocated on `device` (only its info, precisions and memory are read).
    #[allow(clippy::too_many_arguments)]
    fn host_phase<'a>(
        host: &'a LaplaceOperator<T>,
        device: &Device,
        plan: &'a Plan,
        (source_counts, target_counts): (&'a [usize], &'a [usize]),
        exchanges: &'a ExchangeLists,
        options: &'a DeviceOptions,
        tuner: &'a Tuner,
        held: &'a mut HostTables<T>,
    ) -> Result<HostPhase<'a, T>, FmmError> {
        let index = plan.index();
        let nlevels = plan.nlevels();
        let leaves = index.leaves();
        assert_eq!(
            source_counts.len(),
            leaves.len(),
            "one source count per leaf of the numbering"
        );
        assert_eq!(
            target_counts.len(),
            leaves.nlocal(),
            "one target count per leaf"
        );
        let p = host.p();
        let n = (p + 1) * (p + 1);
        // m charge vectors (Phase 6 T5): m columns of n per box, 3 + m values per source,
        // o = m or 4 m per target.
        let m = host.vectors();
        let o = host.target_output_point_size();
        // Values per source point: 3 + m with charges, 6 or 7 with dipoles (Phase 6 T8);
        // the strengths per source an evaluation uploads, m or 3 or 4 (T8d; module
        // documentation, "Dipoles").
        let sps = host.source_point_size();
        let kind = source_kind(host.sources());
        let strengths = sps - 3;
        let strategy = host.tables().strategy();
        let columns = ColumnViews::new(plan, m);

        // The dense octant tables: the host's, or under `Rotation` built or loaded here.
        let mut cache_outcomes = Vec::new();
        let octants: Option<(M2mTables<T>, L2lTables<T>)> = match host.tables().octant_families() {
            Some(_) => None,
            None => Some(match &options.table_cache {
                Some(dir) => {
                    let cache = TableCache::new(dir);
                    let (m2m, m2m_outcome) = cache.load_or_build::<M2mTables<T>>(p);
                    let (l2l, l2l_outcome) = cache.load_or_build::<L2lTables<T>>(p);
                    cache_outcomes.push((TableKind::M2m, m2m_outcome));
                    cache_outcomes.push((TableKind::L2l, l2l_outcome));
                    (m2m, l2l)
                }
                None => (M2mTables::build(p), L2lTables::build(p)),
            }),
        };
        held.octants = octants;
        let octants = &held.octants;
        let (m2m, l2l) = match (&octants, host.tables().octant_families()) {
            (Some((m2m, l2l)), _) => (m2m.matrices(), l2l.matrices()),
            (None, Some((m2m, l2l))) => (m2m.matrices(), l2l.matrices()),
            (None, None) => unreachable!("one of the two holds the octant tables"),
        };
        let expanded = host.tables().classes_m2l().map(|classes| classes.expand());
        // Under `PlaneWave` with `DevicePlaneWave::Dense` the device runs M2L as `Dense`
        // (Phase 6 T13): the dense tables, built or loaded here, where M2L runs on the
        // device; the default runs merge and shift (Helmholtz CH7.5b, CH7.5c).
        let plane_dense = (strategy == M2lStrategy::PlaneWave
            && options.plane_wave == DevicePlaneWave::Dense
            && !options.host_fallback.contains(&OperatorKind::M2l))
        .then(|| match &options.table_cache {
            Some(dir) => {
                let (m2l, outcome) = TableCache::new(dir).load_or_build::<M2lTables<T>>(p);
                cache_outcomes.push((TableKind::M2l, outcome));
                m2l
            }
            None => M2lTables::build(p),
        });
        held.expanded = expanded;
        held.plane_dense = plane_dense;
        let (expanded, plane_dense) = (&held.expanded, &held.plane_dense);
        let m2l: Option<&MatrixSet<T>> = host
            .tables()
            .dense_m2l()
            .or(expanded.as_ref())
            .or(plane_dense.as_ref())
            .map(|tables| tables.matrices());
        let rotation = host.tables().rotation_m2l().map(RotationHostArrays::new);

        // The kinds with a device kernel run on the device unless `host_fallback` names
        // them: P2P from T6, P2M, P2L, L2P and M2P from T7, M2M and L2L from T8, M2L under
        // `Dense` and `Classes` from T9 and under `Rotation` from T10.
        let mut placement = [Placement::Host; 8];
        for kind in DEVICE_KINDS {
            if !options.host_fallback.contains(&kind) {
                placement[kind as usize] = Placement::Device;
            }
        }
        let on_device = |kind: OperatorKind| placement[kind as usize] == Placement::Device;
        // M2L on the device runs the dense tables or the rotation kernel, by strategy.
        let dense_m2l = on_device(OperatorKind::M2l) && m2l.is_some();
        let rotation = rotation.filter(|_| on_device(OperatorKind::M2l));
        // Under `PlaneWave` with `DevicePlaneWave::Kernels`, merge and shift on the device
        // from the host's plane-wave tables (Helmholtz CH7.5b).
        let plane_wave = (strategy == M2lStrategy::PlaneWave
            && options.plane_wave == DevicePlaneWave::Kernels
            && on_device(OperatorKind::M2l))
        .then(|| {
            PlaneWaveHostArrays::new(
                host.tables()
                    .plane_waves()
                    .expect("PlaneWave has its plane-wave tables"),
            )
        });
        debug_assert!(
            !on_device(OperatorKind::M2l)
                || usize::from(dense_m2l)
                    + usize::from(rotation.is_some())
                    + usize::from(plane_wave.is_some())
                    == 1
        );

        // The GEMM of each grouped level call (T8, T9, T12): the builder's `device_gemm`
        // and scratch budget where it names them; under `DeviceGemm::Auto` the choice of the
        // call's decision, taken earlier in this build (the M2L GEMM tuned with the
        // strategy) or found in the tuning cache, else the static rule. A family whose level
        // calls may take the library GEMM gets the library copy of its tables; with
        // decisions to tune, every candidate is provided for (the library copies where the
        // library applies, the scratch of its padded layout), and what no chosen plan needs
        // is released after tuning.
        let info = device.info().clone();
        let backend = info.backend;
        let gemm_layout = GemmLayout::default_for(&info, n);
        let tunable_gemm = options.gemm == DeviceGemm::Auto;
        let choice_of = |kind: OperatorKind, pairs: usize| -> GemmChoice {
            let fixed = named_gather(
                static_gemm(
                    &info,
                    T::FLOAT,
                    n,
                    kind,
                    options.gemm,
                    options.scratch_budget,
                ),
                options.gather,
            );
            if !tunable_gemm {
                return fixed;
            }
            let decision = Decision::Gemm {
                kind,
                bucket: bucket(pairs),
            };
            let mut choice = tuner
                .decided(decision)
                .or_else(|| tuner.cached(decision))
                .and_then(|c| c.gemm())
                .map_or(fixed, |c| named_gather(c, options.gather));
            if let Some(budget) = options.scratch_budget {
                choice.budget = budget;
            }
            choice
        };
        let grouped_on_device =
            |kind: OperatorKind| on_device(kind) && (kind != OperatorKind::M2l || dense_m2l);
        // Every grouped level call with a pair: (kind, pass, level, pairs, batch offsets).
        // The pairs are the plan's, which key the GEMM decisions whatever m (so that a
        // tuning cache gives FMMs of any m the same choices), the batch offsets those of
        // the m columns per box, which size the chunks (Phase 6 T5).
        let columns_ref = &columns;
        let calls: Vec<(CallId, usize, &[u32])> = GROUPED
            .iter()
            .filter(|(kind, _)| grouped_on_device(*kind))
            .flat_map(|&(kind, pass)| {
                plan.levels().iter().enumerate().map(move |(level, lists)| {
                    let len = match (kind, pass) {
                        (OperatorKind::M2m, Some(UpwardPass::Local)) => lists.m2m_local().len(),
                        (OperatorKind::M2m, _) => lists.m2m_global().len(),
                        (OperatorKind::L2l, _) => lists.l2l().len(),
                        _ => lists.v().len(),
                    };
                    let call = (kind, pass, level);
                    (call, len, columns_ref.batch_offsets(call))
                })
            })
            .collect();
        // Whether a GEMM decision is left to tune: a level call large enough whose decision
        // the build has not taken and the cache does not hold.
        let tuning = tuner.enabled()
            && tunable_gemm
            && calls.iter().any(|&((kind, _, _), pairs, _)| {
                let decision = Decision::Gemm {
                    kind,
                    bucket: bucket(pairs),
                };
                pairs >= MIN_TUNED_PAIRS
                    && tuner.decided(decision).is_none()
                    && tuner.cached(decision).is_none()
            });
        let tuning_library = tuning && library_applies(backend, T::FLOAT, n);
        let library = |kind: OperatorKind| {
            grouped_on_device(kind)
                && (tuning_library
                    || calls
                        .iter()
                        .any(|c| c.0.0 == kind && c.1 > 0 && choice_of(kind, c.1).is_library()))
        };
        let mut tables_report = Vec::new();
        let mut table = |name: &'static str, set: &MatrixSet<T>, library: bool| {
            tables_report.push(DeviceTable {
                name,
                matrices: set.count(),
                bytes: Device::buffer_bytes::<T>(set.as_slice().len()),
            });
            if library {
                tables_report.push(DeviceTable {
                    name: match name {
                        "M2M" => "M2M (library copy)",
                        "L2L" => "L2L (library copy)",
                        _ => "M2L (library copy)",
                    },
                    matrices: set.count(),
                    bytes: Tables::<T>::bytes(n, set.count(), true)
                        - Tables::<T>::bytes(n, set.count(), false),
                });
            }
        };
        table("M2M", m2m, library(OperatorKind::M2m));
        table("L2L", l2l, library(OperatorKind::L2l));
        if let Some(m2l) = m2l.filter(|_| dense_m2l) {
            let name = if expanded.is_some() {
                "M2L (expanded from the classes)"
            } else {
                "M2L"
            };
            table(name, m2l, library(OperatorKind::M2l));
        }
        if let Some(rotation) = &rotation {
            tables_report.push(DeviceTable {
                name: "M2L (rotation)",
                matrices: rotation.shifts.len(),
                bytes: DeviceRotation::<T>::bytes(&rotation.arrays()),
            });
        }
        if let Some(arrays) = &plane_wave {
            tables_report.push(DeviceTable {
                name: "M2L (plane waves)",
                matrices: arrays.tables.source_shift_count(),
                bytes: DevicePlaneWaves::<T>::bytes_of(&arrays.arrays()),
            });
        }

        // The plans of the device M2M, L2L and M2L level calls: their index buffers and the
        // widest chunk, at most, before anything is allocated (T8, T9); with decisions to
        // tune, also the widest chunk of any candidate (T12).
        // The scratch's columns of X and of Y (Phase 6 T7: none of X for a plan with the fused
        // gather, whose chunks are twice as wide).
        let (mut plan_bytes, mut scratch_columns) = (0u64, ScratchColumns::default());
        let named = options.scratch_budget;
        for &(call, pairs, batch_offsets) in &calls {
            let rows = columns.rows(call);
            let size = vector_settings(
                &choice_of(call.0, pairs),
                &info,
                (n, m),
                named,
                options.reduction,
            )
            .size(backend, T::FLOAT, batch_offsets, rows);
            plan_bytes += size.bytes;
            scratch_columns.cover(size);
            if tuning {
                // Every candidate the tuner registers for the call (`tune_translations`).
                for choice in gemm_candidates(&info, T::FLOAT, n, call.0, named.is_none()) {
                    let choice = named_gather(
                        GemmChoice {
                            budget: named.unwrap_or(choice.budget),
                            ..choice
                        },
                        options.gather,
                    );
                    let settings =
                        vector_settings(&choice, &info, (n, m), named, options.reduction);
                    scratch_columns.cover(settings.size(backend, T::FLOAT, batch_offsets, rows));
                }
            }
        }
        let scratch_bytes = scratch_columns.bytes::<T>(n);
        // The rows of each rotation M2L level call (T10).
        if rotation.is_some() {
            plan_bytes += columns
                .levels
                .iter()
                .map(|lists| RotationPlan::bytes(&lists.v.row_offsets))
                .sum::<u64>();
        }
        // The chunks of each plane-wave level call and their one scratch, the widest
        // chunk's (Helmholtz CH7.5b).
        let plane_budget = options
            .plane_wave_budget
            .unwrap_or_else(|| default_plane_wave_budget(&info));
        let plane_chunks: Vec<Vec<PlaneWaveChunk>> = match &plane_wave {
            Some(arrays) => plan
                .levels()
                .iter()
                .enumerate()
                .map(|(level, lists)| {
                    let parents = plane_wave_parents(index, level, lists.v(), arrays.tables);
                    plane_wave_chunks::<T>(&parents, m, arrays.tables.wave_len(), plane_budget)
                })
                .collect(),
            None => Vec::new(),
        };
        plan_bytes += plane_chunks
            .iter()
            .flatten()
            .map(|chunk| chunk.lists().bytes())
            .sum::<u64>();
        let plane_scratch_bytes = match &plane_wave {
            Some(arrays) if plane_chunks.iter().any(|chunks| !chunks.is_empty()) => {
                let widest = plane_chunks.iter().flatten().fold([0; 3], |w, chunk| {
                    let c = chunk.counts();
                    [w[0].max(c[0]), w[1].max(c[1]), w[2].max(c[2])]
                });
                PlaneWaveScratch::<T>::bytes_of(widest, arrays.tables.wave_len())
            }
            _ => 0,
        };

        // Every buffer, summed before anything is allocated (§4.6); with the output pass on
        // the device (Phase 4S T9) also its order and its output; on several ranks (Phase 5
        // T8) the exchanges' packed buffers and columns, and the ghost slots of the stores.
        let nboxes: usize = (0..nlevels).map(|l| index.len(l)).sum();
        let nlocal = leaves.nlocal();
        // The local sources (the charges) and every source of the numbering (the store).
        let (nsources, nstored): (usize, usize) = (
            source_counts[..nlocal].iter().sum(),
            source_counts.iter().sum(),
        );
        let nstrengths = strengths * nsources;
        let ntargets: usize = target_counts.iter().sum();
        let nleaves = leaves.len();
        // The first box of each level in the multipole buffer (m n values per box on every
        // level): a box is one column of m n values of the exchanges' gathers and scatters.
        let first_columns: Vec<usize> = (0..nlevels)
            .scan(0, |total, l| {
                let first = *total;
                *total += index.len(l);
                Some(first)
            })
            .collect();
        let column = |(level, i): (usize, u32)| -> u32 {
            assert!(
                level < nlevels && (i as usize) < index.len(level),
                "the exchanges name box {i} of level {level}, which the plan does not hold"
            );
            u32::try_from(first_columns[level] + i as usize)
                .expect("the box index fits in u32, so its column does")
        };
        let sent: Vec<(usize, u32)> = exchanges
            .sent_top
            .iter()
            .copied()
            .chain(
                exchanges
                    .send_boxes
                    .iter()
                    .enumerate()
                    .flat_map(|(l, boxes)| boxes.iter().map(move |&i| (l, i))),
            )
            .collect();
        let send_columns: Vec<u32> = sent.iter().map(|&b| column(b)).collect();
        let top_columns: Vec<u32> = exchanges.received_top.iter().map(|&b| column(b)).collect();
        assert_eq!(
            exchanges
                .received_values
                .iter()
                .map(Range::len)
                .sum::<usize>(),
            top_columns.len() * m * n,
            "the received boxes' values of the top, m n per box"
        );
        // The columns of per-level lists, the levels one after the other, their `nlevels +
        // 1` offsets, and the largest level's width.
        let by_level = |lists: &[Vec<u32>]| -> (Vec<u32>, Vec<usize>, usize) {
            let mut offsets = vec![0usize];
            let mut columns = Vec::new();
            for (l, boxes) in lists.iter().enumerate() {
                columns.extend(boxes.iter().map(|&i| column((l, i))));
                offsets.push(columns.len());
            }
            offsets.resize(nlevels + 1, columns.len());
            let width = lists.iter().map(Vec::len).max().unwrap_or(0);
            (columns, offsets, width)
        };
        let (receive_columns, receive_offsets, receive_width) = by_level(&exchanges.receive_boxes);
        // The upward reduction's (Phase 5S T6).
        let (reduction_send_columns, reduction_send_offsets, reduction_send_width) =
            by_level(&exchanges.reduction_send);
        let (reduction_receive_columns, reduction_receive_offsets, reduction_receive_width) =
            by_level(&exchanges.reduction_receive);
        let packed_bytes = |columns: usize, width: usize| {
            if columns == 0 {
                0
            } else {
                Device::buffer_bytes::<u32>(columns) + Device::buffer_bytes::<T>(width * m * n)
            }
        };
        let exchange_bytes = packed_bytes(send_columns.len(), send_columns.len())
            + packed_bytes(top_columns.len(), top_columns.len())
            + packed_bytes(receive_columns.len(), receive_width)
            + packed_bytes(reduction_send_columns.len(), reduction_send_width)
            + packed_bytes(reduction_receive_columns.len(), reduction_receive_width);
        let ghost_boxes: usize = (0..nlevels)
            .map(|l| index.kinds(l).iter().filter(|k| k.is_ghost()).count())
            .sum();
        let ghost_bytes =
            (2 * ghost_boxes * m * n + sps * (nstored - nsources)) as u64 * size_of::<T>() as u64;
        let device_pass = options.output_pass != OutputPass::Host
            && device.supports(tetraleaf_kernels::Precision::F64);
        let pass_bytes = if device_pass {
            OutputOrder::bytes(ntargets, leaves.nlocal()) + Device::buffer_bytes::<T>(o * ntargets)
        } else {
            0
        };
        let needed = 2 * Device::buffer_bytes::<T>(nboxes * m * n)
            + Device::buffer_bytes::<T>(sps * nstored)
            + Device::buffer_bytes::<T>(3 * ntargets)
            + Device::buffer_bytes::<T>(o * ntargets)
            + Device::buffer_bytes::<T>(nstrengths)
            + view_bytes(plan, &columns)
            + Device::buffer_bytes::<u32>(nleaves + 1)
            + Device::buffer_bytes::<u32>(leaves.nlocal() + 1)
            + Device::buffer_bytes::<u32>(nstrengths)
            + Device::buffer_bytes::<u32>(3 * nboxes)
            + Device::buffer_bytes::<u32>(4 * nleaves)
            + tables_report.iter().map(|t| t.bytes).sum::<u64>()
            + plan_bytes
            + scratch_bytes
            + plane_scratch_bytes
            + pass_bytes
            + exchange_bytes;
        let available = device.available_memory();
        if let Some(limit) = available
            && needed > limit
        {
            return Err(SettingsError::DeviceMemory { needed, limit }.into());
        }

        // What the device phase's uploads and plans take from the closures above (`library`,
        // `choice_of`), evaluated here: both read only values fixed above (the tuner, the
        // settings, the device's info, the plan's calls), so the values are those the device
        // phase computed itself before.
        let library_m2m = library(OperatorKind::M2m);
        let library_l2l = library(OperatorKind::L2l);
        let library_m2l = library(OperatorKind::M2l);
        let choices: Vec<(CallId, GemmChoice)> = calls
            .iter()
            .map(|&(call, pairs, _)| (call, choice_of(call.0, pairs)))
            .collect();
        Ok(HostPhase {
            plan,
            source_counts,
            target_counts,
            exchanges,
            options,
            tuner,
            index,
            nlevels,
            leaves,
            p,
            n,
            m,
            o,
            sps,
            kind,
            strategy,
            columns,
            cache_outcomes,
            m2m,
            l2l,
            m2l,
            rotation,
            placement,
            dense_m2l,
            plane_wave,
            info,
            backend,
            gemm_layout,
            tables_report,
            scratch_columns,
            named,
            scratch_bytes,
            plane_chunks,
            plane_scratch_bytes,
            nboxes,
            nlocal,
            nsources,
            nstored,
            nstrengths,
            ntargets,
            nleaves,
            sent,
            send_columns,
            top_columns,
            receive_columns,
            receive_offsets,
            receive_width,
            reduction_send_columns,
            reduction_send_offsets,
            reduction_send_width,
            reduction_receive_columns,
            reduction_receive_offsets,
            reduction_receive_width,
            exchange_bytes,
            ghost_bytes,
            device_pass,
            needed,
            available,
            choices,
            library_m2m,
            library_l2l,
            library_m2l,
        })
    }

    /// The device phase of [`new`](Self::new): the stores, views, exchanges' buffers, tables,
    /// plans and scratch allocated and uploaded on `device` in the order of the host phase's
    /// sizes, the layouts checked, the host mirrors and the report.
    fn device_phase(
        phase: HostPhase<'_, T>,
        device: Device,
        caller: CallerOrder<'_>,
    ) -> Result<DevicePhase<T>, FmmError> {
        let HostPhase {
            plan,
            source_counts,
            target_counts,
            exchanges,
            options,
            tuner,
            index,
            nlevels,
            leaves,
            p,
            n,
            m,
            o,
            sps,
            kind,
            strategy,
            columns,
            cache_outcomes,
            m2m,
            l2l,
            m2l,
            rotation,
            placement,
            dense_m2l,
            plane_wave,
            info,
            backend,
            gemm_layout,
            tables_report,
            scratch_columns,
            named,
            scratch_bytes,
            plane_chunks,
            plane_scratch_bytes,
            nboxes,
            nlocal,
            nsources,
            nstored,
            nstrengths,
            ntargets,
            nleaves,
            sent,
            send_columns,
            top_columns,
            receive_columns,
            receive_offsets,
            receive_width,
            reduction_send_columns,
            reduction_send_offsets,
            reduction_send_width,
            reduction_receive_columns,
            reduction_receive_offsets,
            reduction_receive_width,
            exchange_bytes,
            ghost_bytes,
            device_pass,
            needed,
            available,
            choices,
            library_m2m,
            library_l2l,
            library_m2l,
        } = phase;
        let mut link = Link {
            device,
            traffic: TrafficByData::default(),
            error: None,
        };
        let level_offsets: Vec<usize> = std::iter::once(0)
            .chain((0..nlevels).scan(0, |total, l| {
                *total += index.len(l) * m * n;
                Some(*total)
            }))
            .collect();

        // An allocation zeroes its buffer by a kernel and transfers nothing, so the data
        // kind it is counted under stays without traffic.
        let mut alloc = |len: usize| link.build(DataKind::Points, |d| d.alloc::<T>(len));
        let stores = DeviceStores {
            multipoles: alloc(nboxes * m * n)?,
            locals: alloc(nboxes * m * n)?,
            sources: alloc(sps * nstored)?,
            target_input: alloc(3 * ntargets)?,
            target_output: alloc(o * ntargets)?,
            charges: alloc(nstrengths)?,
        };

        let mut levels = Vec::with_capacity(nlevels);
        for (level, (lists, grouped_lists)) in plan.levels().iter().zip(&columns.levels).enumerate()
        {
            let boxes = |l: Option<usize>| l.filter(|&l| l < nlevels).map_or(0, |l| index.len(l));
            let csr = |link: &mut Link, view: &Csr, columns: usize| {
                link.build(DataKind::Indices, |d| {
                    IndexView::upload(d, view.row_offsets(), view.entries(), columns)
                })
            };
            // The grouped views with m columns per box (Phase 6 T5).
            let grouped = |link: &mut Link, view: &Columns<u8>, bound: usize| {
                link.build(DataKind::Indices, |d| {
                    GroupedView::upload(d, &view.arrays(), bound)
                })
            };
            levels.push(LevelViews {
                p2m: csr(&mut link, lists.p2m(), nleaves)?,
                m2m_local: grouped(
                    &mut link,
                    &grouped_lists.m2m_local,
                    columns.bound(Some(level + 1)),
                )?,
                m2m_global: grouped(
                    &mut link,
                    &grouped_lists.m2m_global,
                    columns.bound(Some(level + 1)),
                )?,
                l2l: grouped(
                    &mut link,
                    &grouped_lists.l2l,
                    columns.bound(level.checked_sub(1)),
                )?,
                v: link.build(DataKind::Indices, |d| {
                    GroupedView::upload(d, &grouped_lists.v.arrays(), columns.bound(Some(level)))
                })?,
                x: csr(&mut link, lists.x(), nleaves)?,
                near: csr(&mut link, lists.near(), nleaves)?,
                w: csr(&mut link, lists.w(), boxes(Some(level + 1)))?,
                l2p: csr(&mut link, lists.l2p(), index.len(level))?,
            });
        }
        let source_offsets = point_offsets(source_counts).map_err(device_error)?;
        let target_offsets = point_offsets(target_counts).map_err(device_error)?;
        let slots = strength_slots(&source_counts[..nlocal], kind, m).map_err(device_error)?;
        let box_indices: Vec<Vec<[u32; 3]>> = (0..nlevels)
            .map(|l| index.keys(l).iter().map(|&key| key_index(key).1).collect())
            .collect();
        let leaf_indices: Vec<(u32, [u32; 3])> =
            leaves.keys().iter().map(|&key| key_index(key)).collect();
        let views = DeviceViews {
            levels,
            source_offsets: link.build(DataKind::Indices, |d| {
                PointOffsets::upload(d, &source_offsets)
            })?,
            target_offsets: link.build(DataKind::Indices, |d| {
                PointOffsets::upload(d, &target_offsets)
            })?,
            charge_slots: link.build(DataKind::Indices, |d| d.upload_indices(&slots))?,
            boxes: link.build(DataKind::Geometry, |d| {
                BoxCoordinates::upload(d, &box_indices)
            })?,
            leaves: link.build(DataKind::Geometry, |d| {
                LeafCoordinates::upload(d, &leaf_indices)
            })?,
        };
        let pass = if device_pass {
            Some(DevicePass {
                order: link.build(DataKind::Indices, |d| {
                    OutputOrder::upload(
                        d,
                        &target_offsets,
                        caller.points,
                        caller.leaves,
                        caller.scales,
                    )
                })?,
                values: link.build(DataKind::Points, |d| d.alloc::<T>(o * ntargets))?,
            })
        } else {
            None
        };
        // The exchanges' columns, uploaded once with the other index data, and their packed
        // buffers (Phase 5 T8; none on one rank).
        let mut packed = |columns: &[u32], width: usize| -> Result<Option<Packed<T>>, FmmError> {
            if columns.is_empty() {
                return Ok(None);
            }
            Ok(Some(Packed {
                columns: link.build(DataKind::Indices, |d| d.upload_indices(columns))?,
                values: link.build(DataKind::Points, |d| d.alloc::<T>(width * m * n))?,
            }))
        };
        let exchanges_on_device = Exchanges {
            send: packed(&send_columns, send_columns.len())?,
            sent,
            top: packed(&top_columns, top_columns.len())?,
            top_values: exchanges.received_values.clone(),
            top_staging: vec![T::default(); top_columns.len() * m * n],
            receive: packed(&receive_columns, receive_width)?,
            receive_offsets,
            ghost_sources: sps * nsources..sps * nstored,
            inject: false,
            received_levels: [Traffic::default(); MAX_LEVELS],
            reduction_send: packed(&reduction_send_columns, reduction_send_width)?,
            reduction_send_offsets,
            reduction_receive: packed(&reduction_receive_columns, reduction_receive_width)?,
            reduction_receive_offsets,
            reduction_levels: [Traffic::default(); MAX_LEVELS],
        };

        let upload = |link: &mut Link, set: &MatrixSet<T>, library: bool| {
            link.build(DataKind::Tables, |d| {
                Tables::upload(d, set.as_slice(), n, library)
            })
        };
        let tables = DeviceTables {
            m2m: upload(&mut link, m2m, library_m2m)?,
            l2l: upload(&mut link, l2l, library_l2l)?,
            m2l: match m2l.filter(|_| dense_m2l) {
                Some(m2l) => Some(upload(&mut link, m2l, library_m2l)?),
                None => None,
            },
            rotation: match &rotation {
                Some(rotation) => Some(link.build(DataKind::Tables, |d| {
                    DeviceRotation::upload(d, &rotation.arrays())
                })?),
                None => None,
            },
            plane_wave: match &plane_wave {
                Some(arrays) => Some(link.build(DataKind::Tables, |d| {
                    DevicePlaneWaves::upload(d, &arrays.arrays())
                })?),
                None => None,
            },
        };
        let plane_kernels = plane_wave.is_some();
        drop(plane_wave);

        // The scratch and the plans of the device translations (T8, T9, T12); a library
        // choice probes its shapes here, so the GEMM is fixed before the first evaluation.
        let mut scratch = link.build(DataKind::Points, |d| scratch_columns.alloc::<T>(d, n))?;
        gemm_layout
            .check(link.device.info())
            .map_err(device_error)?;
        let mut level_calls: [Vec<LevelCall>; 4] = Default::default();
        for &((kind, pass, level), choice) in &choices {
            let grouped_plan = plan_level_call(
                &mut link,
                &columns,
                (kind, pass, level),
                &vector_settings(&choice, &info, (n, m), named, options.reduction),
                &tables,
                &mut scratch,
            )?;
            let slot = GROUPED
                .iter()
                .position(|&g| g == (kind, pass))
                .expect("a grouped level call");
            level_calls[slot].push(LevelCall {
                plan: grouped_plan,
                choice,
            });
        }
        let [m2m_local, m2m_global, l2l_calls, m2l_calls] = level_calls;
        let mut translations = Translations {
            m2m_local,
            m2m_global,
            l2l: l2l_calls,
            m2l: m2l_calls,
            scratch,
            rotation: Vec::new(),
            rotation_layout: RotationLayout::default_for(link.device.info(), p),
            plane_waves: Vec::new(),
            plane_wave_scratch: None,
            plane_wave_layout: options.plane_wave_layout.resolve(link.device.info(), p),
        };

        // The rows of the rotation M2L level calls and the layout (T10).
        let rotation_layout = translations.rotation_layout;
        let mut rotation_plans = Vec::new();
        let mut rotation_report = Vec::new();
        if rotation.is_some() {
            rotation_layout
                .check(link.device.info(), p, T::FLOAT)
                .map_err(device_error)?;
            for (level, lists) in columns.levels.iter().enumerate() {
                let rotation_plan = link.build(DataKind::Indices, |d| {
                    RotationPlan::new(d, &lists.v.arrays(), columns.bound(Some(level)))
                })?;
                if !rotation_plan.is_empty() {
                    rotation_report.push(RotationReport {
                        level,
                        pairs: rotation_plan.len(),
                        rows: rotation_plan.active_rows(),
                    });
                }
                rotation_plans.push(rotation_plan);
            }
        }
        translations.rotation = rotation_plans;

        // The plans of the plane-wave level calls, one per chunk, their scratch and the
        // layout (Helmholtz CH7.5b).
        let plane_wave_layout = translations.plane_wave_layout;
        let mut plane_report = Vec::new();
        if let Some(waves) = &tables.plane_wave {
            plane_wave_layout
                .check(link.device.info(), p, waves.modes(), T::FLOAT)
                .map_err(device_error)?;
            for (level, chunks) in plane_chunks.iter().enumerate() {
                let bound = columns.bound(Some(level));
                let mut plans = Vec::with_capacity(chunks.len());
                for chunk in chunks {
                    plans.push(link.build(DataKind::Indices, |d| {
                        PlaneWavePlan::new(d, &chunk.lists(), waves, bound, bound)
                    })?);
                }
                if !plans.is_empty() {
                    let sum = |count: fn(&PlaneWavePlan) -> usize| plans.iter().map(count).sum();
                    plane_report.push(PlaneWaveReport {
                        level,
                        pairs: m * plan.level(level).v().len(),
                        chunks: plans.len(),
                        launches: plans
                            .iter()
                            .map(|c| {
                                [c.sources(), c.accumulators(), c.incoming(), c.locals()]
                                    .iter()
                                    .filter(|&&k| k > 0)
                                    .count()
                            })
                            .sum(),
                        sources: sum(PlaneWavePlan::sources),
                        accumulators: sum(PlaneWavePlan::accumulators),
                        incoming: sum(PlaneWavePlan::incoming),
                        locals: sum(PlaneWavePlan::locals),
                    });
                }
                translations.plane_waves.push(plans);
            }
            if !plane_report.is_empty() {
                translations.plane_wave_scratch = Some(link.build(DataKind::Points, |d| {
                    PlaneWaveScratch::covering(d, translations.plane_waves.iter().flatten(), waves)
                })?);
            }
        }

        // P2P: the near-field pairs of each level's leaves and the mean points per leaf,
        // for the P2P decision (T12); the layout of the builder, or under
        // `DeviceP2pLayout::Auto` the cached choice or the static rule.
        let p2p_levels: Vec<(Range<usize>, usize)> = plan
            .levels()
            .iter()
            .enumerate()
            .map(|(level, lists)| {
                let range = leaves.local(level);
                let near = lists.near();
                let pairs = (0..near.nrows())
                    .map(|r| {
                        let sources: usize =
                            near.row(r).iter().map(|&s| source_counts[s as usize]).sum();
                        target_counts[range.start + r] * sources
                    })
                    .sum();
                (range, pairs)
            })
            .collect();
        let mean_points = (nsources + ntargets).div_ceil(2 * leaves.nlocal().max(1));
        // With dipoles the static rule: the tuning cache's P2P decisions are the charge
        // kernel's (Phase 6 T8d; module documentation, "Dipoles").
        let p2p_layout = match options.p2p_layout {
            DeviceP2pLayout::Auto if kind.has_dipoles() => static_p2p(link.device.info()),
            DeviceP2pLayout::Auto => tuner
                .cached(Decision::P2p {
                    bucket: bucket(mean_points),
                })
                .and_then(|c| c.p2p())
                .unwrap_or_else(|| static_p2p(link.device.info())),
            layout => layout.resolve(link.device.info()),
        };
        p2p_layout
            .check_sources(link.device.info(), T::FLOAT, kind)
            .map_err(device_error)?;
        let leaf_layout = options.leaf_layout.resolve::<T>(link.device.info(), p);
        if LEAF_KINDS
            .iter()
            .any(|&kind| placement[kind as usize] == Placement::Device)
        {
            leaf_layout
                .check(link.device.info(), p, T::FLOAT)
                .map_err(device_error)?;
        }
        let lens: Vec<usize> = (0..nlevels).map(|l| index.len(l)).collect();
        let sizes = vec![m * n; nlevels];
        let writes_output = [OperatorKind::L2p, OperatorKind::M2p, OperatorKind::P2p]
            .iter()
            .any(|&kind| placement[kind as usize] == Placement::Host);
        let mirrors = placement.contains(&Placement::Host).then(|| Mirrors {
            multipoles: LevelBuffers::new(&lens, &sizes),
            locals: LevelBuffers::new(&lens, &sizes),
            target_output: writes_output.then(|| LeafStore::new(target_counts, o)),
        });
        let host_mirror_bytes = mirrors.as_ref().map_or(0, |m| {
            let values = m.multipoles.as_slice().len()
                + m.locals.as_slice().len()
                + m.target_output.as_ref().map_or(0, |t| t.as_slice().len());
            (values * size_of::<T>()) as u64
        });
        let output_offsets: Vec<usize> = std::iter::once(0)
            .chain(target_counts.iter().scan(0, |end, &count| {
                *end += count;
                Some(*end)
            }))
            .collect();
        debug_assert!(
            mirrors
                .as_ref()
                .is_none_or(|m| m.multipoles.offsets() == &level_offsets[..nlevels])
        );
        let stage_timing = match options.stage_timing {
            StageTiming::DeviceTimestamps if !link.device.times_on_device() => StageTiming::Enqueue,
            timing => timing,
        };
        let report = DeviceReport {
            info: link.device.info().clone(),
            placement,
            requested_fallback: options.host_fallback.clone(),
            strategy,
            tables: tables_report,
            cache_outcomes,
            cpu_units: (backend == BackendKind::Cpu).then(|| link.device.units_cap()),
            p2p_layout,
            leaf_layout,
            gemm_layout,
            translations: translation_reports(&translations),
            rotation_layout,
            rotations: rotation_report,
            plane_wave: if plane_kernels {
                DevicePlaneWave::Kernels
            } else {
                DevicePlaneWave::Dense
            },
            plane_wave_layout,
            plane_waves: plane_report,
            plane_wave_scratch_bytes: plane_scratch_bytes,
            scratch_bytes,
            memory_needed: needed,
            memory_available: available,
            stage_timing,
            tuning: None,
            output_pass: if device_pass {
                Placement::Device
            } else {
                Placement::Host
            },
            host_mirror_bytes,
            ranks: options.ranks,
            exchange_bytes,
            ghost_bytes,
            vectors: m,
        };
        Ok(DevicePhase {
            link,
            placement,
            p2p_layout,
            leaf_layout,
            stores,
            level_offsets,
            views,
            tables,
            translations,
            mirrors,
            output_offsets,
            o,
            pass,
            exchanges_on_device,
            report,
            stage_timing,
            p2p_levels,
            mean_points,
            columns,
        })
    }

    /// Uploads the leaf-scaled source store (coordinates, with any charges) and target
    /// input, as `build` writes them in its step 8 (CONVENTIONS §3.13): two uploads, once
    /// per build. The charges of each evaluation overwrite their slots. Then takes the P2P
    /// decision (timed on the loaded points with a tuning cache that lacks it, T12), ends
    /// the tuning (storing what was tuned) and records the build's counters.
    ///
    /// # Errors
    ///
    /// [`FmmError::Device`] if an upload fails.
    ///
    /// # Panics
    ///
    /// If the stores do not have the layout of the operator's counts.
    pub fn load_points(
        &mut self,
        sources: &LeafStore<T>,
        target_input: &LeafStore<T>,
    ) -> Result<(), FmmError> {
        let stores = &mut self.stores;
        self.link.build(DataKind::Points, |d| {
            d.write(stores.sources.as_slice_mut(), sources.as_slice())
        })?;
        self.link.build(DataKind::Points, |d| {
            d.write(stores.target_input.as_slice_mut(), target_input.as_slice())
        })?;
        self.tune_p2p();
        if let Some(tuner) = self.tuner.take() {
            self.report.tuning = Some(tuner.finish());
        }
        self.finish_build();
        Ok(())
    }

    /// Records the counters of the build: from here on the counters belong to
    /// evaluations.
    fn finish_build(&mut self) {
        self.build_counters = self.link.device.counters();
        self.build_traffic = self.link.traffic;
    }
}

/// The tables [`DeviceOperator::new`]'s host phase builds or loads where the host operator holds
/// none (the dense octant tables under `Rotation`, the classes' tables expanded, the dense M2L
/// tables under `PlaneWave` with `DevicePlaneWave::Dense`): owned by `new` for both phases, as
/// they were its locals.
#[derive(Default)]
struct HostTables<T: DeviceScalar> {
    octants: Option<(M2mTables<T>, L2lTables<T>)>,
    expanded: Option<M2lTables<T>>,
    plane_dense: Option<M2lTables<T>>,
}

/// What [`DeviceOperator::new`]'s host phase hands its device phase: the values it computed,
/// under the names they had in `new`.
struct HostPhase<'a, T: DeviceScalar> {
    plan: &'a Plan,
    source_counts: &'a [usize],
    target_counts: &'a [usize],
    exchanges: &'a ExchangeLists,
    options: &'a DeviceOptions,
    tuner: &'a Tuner,
    index: &'a BoxIndex,
    nlevels: usize,
    leaves: &'a LeafNumbering,
    p: usize,
    n: usize,
    m: usize,
    o: usize,
    sps: usize,
    kind: SourceKind,
    strategy: M2lStrategy,
    columns: ColumnViews,
    cache_outcomes: Vec<(TableKind, CacheOutcome)>,
    m2m: &'a MatrixSet<T>,
    l2l: &'a MatrixSet<T>,
    m2l: Option<&'a MatrixSet<T>>,
    rotation: Option<RotationHostArrays<T>>,
    placement: [Placement; 8],
    dense_m2l: bool,
    plane_wave: Option<PlaneWaveHostArrays<'a, T>>,
    info: DeviceInfo,
    backend: BackendKind,
    gemm_layout: GemmLayout,
    tables_report: Vec<DeviceTable>,
    scratch_columns: ScratchColumns,
    named: Option<u64>,
    scratch_bytes: u64,
    plane_chunks: Vec<Vec<PlaneWaveChunk>>,
    plane_scratch_bytes: u64,
    nboxes: usize,
    nlocal: usize,
    nsources: usize,
    nstored: usize,
    nstrengths: usize,
    ntargets: usize,
    nleaves: usize,
    sent: Vec<(usize, u32)>,
    send_columns: Vec<u32>,
    top_columns: Vec<u32>,
    receive_columns: Vec<u32>,
    receive_offsets: Vec<usize>,
    receive_width: usize,
    reduction_send_columns: Vec<u32>,
    reduction_send_offsets: Vec<usize>,
    reduction_send_width: usize,
    reduction_receive_columns: Vec<u32>,
    reduction_receive_offsets: Vec<usize>,
    reduction_receive_width: usize,
    exchange_bytes: u64,
    ghost_bytes: u64,
    device_pass: bool,
    needed: u64,
    available: Option<u64>,
    choices: Vec<(CallId, GemmChoice)>,
    library_m2m: bool,
    library_l2l: bool,
    library_m2l: bool,
}

/// What [`DeviceOperator::new`]'s device phase hands back to `new`, which wraps it with the host
/// operator, the settings and the tuner.
struct DevicePhase<T: DeviceScalar> {
    link: Link,
    placement: [Placement; 8],
    p2p_layout: P2pLayout,
    leaf_layout: LeafLayout,
    stores: DeviceStores<T>,
    level_offsets: Vec<usize>,
    views: DeviceViews,
    tables: DeviceTables<T>,
    translations: Translations<T>,
    mirrors: Option<Mirrors<T>>,
    output_offsets: Vec<usize>,
    o: usize,
    pass: Option<DevicePass<T>>,
    exchanges_on_device: Exchanges<T>,
    report: DeviceReport,
    stage_timing: StageTiming,
    p2p_levels: Vec<(Range<usize>, usize)>,
    mean_points: usize,
    columns: ColumnViews,
}
