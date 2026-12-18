//! The level call and the GEMM dispatch (Helmholtz CHA.8, moved from `translate.rs` unchanged):
//! [`grouped`] and [`grouped_stage`] over the [`Operands`], [`per_group`], the GEMM launches ([`gemm`],
//! [`gemm_gathered`], [`library`]), the reduction, and the library GEMM with its input-precision guard.

use super::kernels::{
    gemm_cpu_kernel, gemm_cube_kernel, gemm_shared_kernel, k_step, reduce_chunk_kernel,
    reduce_kernel,
};
use super::*;
// Named by an intra-doc link only.
#[cfg(doc)]
use super::plan::Chunk;

/// The input and output of a level call: in different buffers (M2L: multipoles to
/// locals), or at disjoint ranges of one buffer (M2M and L2L: one level of the multipoles
/// or locals to another).
#[derive(Debug)]
pub enum Operands<'a, T: DeviceFloat> {
    /// The input and output in different buffers.
    Separate {
        /// The input columns, those the sources address.
        input: DeviceSlice<'a, T>,
        /// The output columns, one per row.
        output: DeviceSliceMut<'a, T>,
    },
    /// The input and output at two disjoint ranges of one buffer.
    Shared {
        /// The buffer.
        buffer: &'a mut DeviceBuffer<T>,
        /// The range of the input columns.
        input: Range<usize>,
        /// The range of the output columns.
        output: Range<usize>,
    },
}

impl<T: DeviceFloat> Operands<'_, T> {
    /// The lengths of the input and output.
    fn lens(&self) -> (usize, usize) {
        match self {
            Self::Separate { input, output } => (input.len(), output.len()),
            Self::Shared { input, output, .. } => (input.len(), output.len()),
        }
    }

    /// The input, read-only.
    fn input(&self) -> DeviceSlice<'_, T> {
        match self {
            Self::Separate { input, .. } => *input,
            Self::Shared { buffer, input, .. } => buffer.slice(input.clone()),
        }
    }

    /// The output, writable.
    fn output(&mut self) -> DeviceSliceMut<'_, T> {
        match self {
            Self::Separate { output, .. } => output.reborrow(),
            Self::Shared { buffer, output, .. } => buffer.slice_mut(output.clone()),
        }
    }
}

/// One level call of a grouped translation (module documentation): adds, for every
/// target t of `view`, A_g input[:, s] of each entry (s, g) of its row into output[:, t],
/// in row order, through the chunks of `plan`, the tables `tables` (matrix g for group g)
/// and `scratch`. Three launches per chunk; nothing for a view without pairs. Allocates
/// nothing.
///
/// # Errors
///
/// [`KernelError::WrongDevice`] if a buffer belongs to another device;
/// [`KernelError::UnsupportedLayout`] if the device cannot run the plan's hand-written
/// layout; [`KernelError::Device`] if the library launch fails (it passed its probe at
/// build).
///
/// # Panics
///
/// If `plan` was not built for `view` (rows, groups, pairs or source bound differ) or for
/// `T`, the tables are not of order n or hold fewer than one matrix per group (or, for a
/// library plan, have no library copy), the input or output does not hold n values per
/// column of the view, `scratch` is shorter than the plan needs, the two ranges of
/// [`Operands::Shared`] overlap, or (debug builds) an [`Accumulate::Scatter`] chunk repeats
/// a target.
pub fn grouped<T: DeviceFloat>(
    device: &mut Device,
    plan: &GroupedPlan,
    view: &GroupedView,
    accumulate: Accumulate,
    tables: &Tables<T>,
    operands: Operands<'_, T>,
    scratch: &mut TranslationScratch<T>,
) -> Result<(), KernelError> {
    level_call(
        device,
        (plan, view, accumulate),
        tables,
        operands,
        scratch,
        &Stage::ALL,
    )
}

/// One launch of each chunk of a level call (module documentation, "Structure").
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Stage {
    /// 1. The gather of the chunk's inputs into X.
    Gather,
    /// 2. The grouped GEMM into Y.
    Gemm,
    /// 3. The reduction or scatter-add of Y into the output.
    Accumulate,
}

impl Stage {
    /// The three stages in the order of a level call.
    pub const ALL: [Self; 3] = [Self::Gather, Self::Gemm, Self::Accumulate];
}

/// For profiling: the launch of `stage` for every chunk of a level call of [`grouped`]
/// (same arguments, same checks), one launch per chunk; the other stages do not run, so
/// the output means nothing unless the three run in a level call's order. Allocates
/// nothing.
///
/// # Errors
///
/// As [`grouped`].
///
/// # Panics
///
/// As [`grouped`].
#[allow(clippy::too_many_arguments)]
pub fn grouped_stage<T: DeviceFloat>(
    device: &mut Device,
    plan: &GroupedPlan,
    view: &GroupedView,
    accumulate: Accumulate,
    tables: &Tables<T>,
    operands: Operands<'_, T>,
    scratch: &mut TranslationScratch<T>,
    stage: Stage,
) -> Result<(), KernelError> {
    level_call(
        device,
        (plan, view, accumulate),
        tables,
        operands,
        scratch,
        &[stage],
    )
}

/// [`grouped`] with only the launches of `stages`.
fn level_call<T: DeviceFloat>(
    device: &mut Device,
    (plan, view, accumulate): (&GroupedPlan, &GroupedView, Accumulate),
    tables: &Tables<T>,
    mut operands: Operands<'_, T>,
    scratch: &mut TranslationScratch<T>,
    stages: &[Stage],
) -> Result<(), KernelError> {
    let n = plan.n;
    assert_eq!(
        T::FLOAT,
        plan.precision,
        "grouped: a plan of another precision"
    );
    assert!(
        view.nrows() == plan.nrows
            && view.ngroups() == plan.ngroups
            && view.len() == plan.len
            && view.sources_bound() == plan.sources_bound,
        "grouped: the plan was built for another view"
    );
    let (input_len, output_len) = operands.lens();
    assert_eq!(
        input_len,
        plan.sources_bound * n,
        "grouped: the input holds {input_len} values, not {} columns of {n}",
        plan.sources_bound
    );
    assert_eq!(
        output_len,
        plan.nrows * n,
        "grouped: the output holds {output_len} values, not {} columns of {n}",
        plan.nrows
    );
    if let Operands::Shared { input, output, .. } = &operands {
        assert!(
            input.end <= output.start || output.end <= input.start,
            "grouped: the input {input:?} and output {output:?} overlap"
        );
    }
    assert!(
        tables.n == n && tables.count >= plan.ngroups,
        "grouped: {} tables of order {} for {} groups of order {n}",
        tables.count,
        tables.n,
        plan.ngroups
    );
    assert!(
        plan.gemm != Gemm::Library || tables.has_library_copy(),
        "grouped: a library plan needs the library copy of the tables"
    );
    assert!(
        scratch.len() >= plan.columns * n && scratch.gathered_len() >= plan.gathered_columns() * n,
        "grouped: a scratch of {} and {} values for {} and {} columns of {n}",
        scratch.len(),
        scratch.gathered_len(),
        plan.columns,
        plan.gathered_columns()
    );
    check_owners(
        device,
        &[
            tables.compact().device(),
            operands.input().device(),
            scratch.x.as_slice().device(),
        ],
    )?;
    if let Gemm::HandWritten(layout) = plan.gemm {
        layout.check_for(device.info(), n, T::FLOAT)?;
    }
    if plan.is_empty() {
        return Ok(());
    }
    let coefficient_major = plan.orientation == Orientation::CoefficientMajor;
    let fused = plan.gather == Gather::Fused;
    for (index, chunk) in plan.chunks.iter().enumerate() {
        let values = chunk.width * n;
        // 1. Gather (none with the fused gather: the GEMM reads the input).
        if stages.contains(&Stage::Gather) && !fused {
            let sources = match &plan.padded_sources {
                Some(padded) => padded.slice(chunk.sources.clone()),
                None => view.batch_sources().slice(chunk.entries.clone()),
            };
            if coefficient_major {
                gather_coefficients(
                    device,
                    n,
                    operands.input(),
                    sources,
                    chunk.block(),
                    scratch.x.slice_mut(..values),
                )?;
            } else {
                gather_columns(
                    device,
                    n,
                    operands.input(),
                    sources,
                    scratch.x.slice_mut(..values),
                )?;
            }
        }
        // 2. The grouped GEMM.
        match plan.gemm {
            _ if !stages.contains(&Stage::Gemm) => {}
            Gemm::HandWritten(layout) => gemm_segment(
                device,
                (layout, plan.orientation),
                n,
                tables.compact(),
                &plan.tiles,
                index,
                if fused {
                    GemmInput::Fused {
                        input: operands.input(),
                        sources: view.batch_sources().slice(chunk.entries.clone()),
                    }
                } else {
                    GemmInput::Gathered(scratch.x.slice(..values))
                },
                scratch.y.slice_mut(..values),
            )?,
            Gemm::Library => library_gemm(
                device,
                (chunk.groups, chunk.padded, n),
                plan.orientation,
                tables.library_run(chunk.first_group, chunk.groups),
                scratch.x.slice(..values),
                scratch.y.slice_mut(..values),
            )
            .map_err(|reason| KernelError::Device { reason })?,
        }
        // 3. Accumulate.
        if !stages.contains(&Stage::Accumulate) {
            continue;
        }
        match (accumulate, chunk.padded, plan.orientation) {
            (Accumulate::Scatter, 0, Orientation::BoxMajor) => scatter_add_columns(
                device,
                n,
                scratch.y.slice(..values),
                view.batch_targets().slice(chunk.entries.clone()),
                operands.output(),
            )?,
            _ => reduce_rows(
                device,
                (n, plan.orientation),
                (plan, index),
                view,
                scratch.y.slice(..values),
                operands.output(),
            )?,
        }
    }
    Ok(())
}

/// Structure (A) of device-path.md §6.4 (module documentation), the test reference of
/// [`grouped`]: for each group g in group order with a column, one gather of its batch's
/// inputs, one GEMM with table g (the plan's) and one scatter-add of the products into
/// the batch's targets, which are distinct within a batch. Each target therefore meets its
/// entries in row order and adds each product once, as in [`grouped`]. Three launches per
/// group with a column. Allocates nothing.
///
/// # Errors
///
/// [`KernelError::WrongDevice`] if a buffer belongs to another device;
/// [`KernelError::Device`] if a library launch fails (it passed its probe at build).
///
/// # Panics
///
/// As [`grouped`] (a batch that repeats a target panics in debug builds).
pub fn per_group<T: DeviceFloat>(
    device: &mut Device,
    plan: &PerGroupPlan,
    view: &GroupedView,
    tables: &Tables<T>,
    mut operands: Operands<'_, T>,
    scratch: &mut TranslationScratch<T>,
) -> Result<(), KernelError> {
    let n = plan.n;
    assert_eq!(
        T::FLOAT,
        plan.precision,
        "per_group: a plan of another precision"
    );
    assert!(
        view.nrows() == plan.nrows
            && view.ngroups() + 1 == plan.batch_offsets.len()
            && view.len() == plan.len
            && view.sources_bound() == plan.sources_bound,
        "per_group: the plan was built for another view"
    );
    let (input_len, output_len) = operands.lens();
    assert!(
        input_len == plan.sources_bound * n && output_len == plan.nrows * n,
        "per_group: the input or output does not hold n = {n} values per column"
    );
    assert!(
        tables.n == n && tables.count + 1 >= plan.batch_offsets.len(),
        "per_group: the tables do not fit the plan"
    );
    assert!(
        scratch.len().min(scratch.gathered_len()) >= plan.widest * n,
        "per_group: a scratch of {} values for {} columns of {n}",
        scratch.len().min(scratch.gathered_len()),
        plan.widest
    );
    check_owners(
        device,
        &[
            tables.compact().device(),
            operands.input().device(),
            scratch.x.as_slice().device(),
        ],
    )?;
    for (g, w) in plan.batch_offsets.windows(2).enumerate() {
        let batch = w[0] as usize..w[1] as usize;
        let values = batch.len() * n;
        if values == 0 {
            continue;
        }
        gather_columns(
            device,
            n,
            operands.input(),
            view.batch_sources().slice(batch.clone()),
            scratch.x.slice_mut(..values),
        )?;
        match plan.gemm {
            Gemm::HandWritten(layout) => gemm_segment(
                device,
                (layout, Orientation::BoxMajor),
                n,
                tables.compact(),
                &plan.tiles,
                g,
                GemmInput::Gathered(scratch.x.slice(..values)),
                scratch.y.slice_mut(..values),
            )?,
            Gemm::Library => library_gemm(
                device,
                (1, batch.len(), n),
                Orientation::BoxMajor,
                tables.library_run(g, 1),
                scratch.x.slice(..values),
                scratch.y.slice_mut(..values),
            )
            .map_err(|reason| KernelError::Device { reason })?,
        }
        scatter_add_columns(
            device,
            n,
            scratch.y.slice(..values),
            view.batch_targets().slice(batch),
            operands.output(),
        )?;
    }
    Ok(())
}

/// One GEMM over every tile of `schedule`: y[:, c] = A_g x[:, c] for every column c of
/// group g's tiles, tables `tables` (matrix g at g n², column-major), in `layout`
/// (module documentation, "The hand-written GEMM"). Columns of no tile are not written.
/// One launch; nothing for an empty schedule. Allocates nothing.
///
/// # Errors
///
/// [`KernelError::WrongDevice`] if a buffer belongs to another device;
/// [`KernelError::UnsupportedLayout`] if the device cannot run `layout` at order n in `T`
/// ([`GemmLayout::check_for`]).
///
/// # Panics
///
/// If n is not an order 1 to 441, the schedule was built for another tile width, the
/// tables hold fewer matrices than the schedule's groups, or x or y holds fewer than n
/// values per column of the schedule.
pub fn gemm<T: DeviceFloat>(
    device: &mut Device,
    layout: GemmLayout,
    n: usize,
    tables: DeviceSlice<'_, T>,
    schedule: &TileSchedule,
    x: DeviceSlice<'_, T>,
    y: DeviceSliceMut<'_, T>,
) -> Result<(), KernelError> {
    check_order("gemm", n);
    assert_eq!(
        schedule.segments.len(),
        1,
        "gemm: the schedule of one GEMM has one segment"
    );
    layout.check_for(device.info(), n, T::FLOAT)?;
    gemm_segment(
        device,
        (layout, Orientation::BoxMajor),
        n,
        tables,
        schedule,
        0,
        GemmInput::Gathered(x),
        y,
    )
}

/// [`gemm`] with the fused gather (module documentation, "The fused gather"): y[:, c] =
/// A_g input[:, sources\[c\]] for every column c of group g's tiles, the input read through
/// the source indices instead of from a gathered x, so bit for bit [`gemm`] of the gathered
/// columns ([`gather_columns`] of `sources`). Box-major.
/// One launch; nothing for an empty schedule. Allocates nothing.
///
/// # Errors
///
/// As [`gemm`].
///
/// # Panics
///
/// As [`gemm`]; also if `sources` holds fewer indices than the schedule's columns, or an
/// index addresses a column past the input.
#[allow(clippy::too_many_arguments)]
pub fn gemm_gathered<T: DeviceFloat>(
    device: &mut Device,
    layout: GemmLayout,
    n: usize,
    tables: DeviceSlice<'_, T>,
    schedule: &TileSchedule,
    input: DeviceSlice<'_, T>,
    sources: IndexSlice<'_>,
    y: DeviceSliceMut<'_, T>,
) -> Result<(), KernelError> {
    check_order("gemm_gathered", n);
    assert_eq!(
        schedule.segments.len(),
        1,
        "gemm_gathered: the schedule of one GEMM has one segment"
    );
    layout.check_for(device.info(), n, T::FLOAT)?;
    gemm_segment(
        device,
        (layout, Orientation::BoxMajor),
        n,
        tables,
        schedule,
        0,
        GemmInput::Fused { input, sources },
        y,
    )
}

/// One library GEMM (module documentation, "The library GEMM") of `groups` batches of `k`
/// columns each: `y[g] = A_g x[g]` for g < `groups`, x and y the row-major `[G, k, n]`
/// arrays (column j of batch g at (g k + j) n) and the tables matrix g at g n², every
/// buffer from its start. One launch, through `cubek-matmul` with
/// `Strategy::MultiLevel(SimpleCyclicCmma)`, with the input-precision guard; for tests and
/// reports (a [`GroupedPlan`] decides at build whether a level call uses it).
///
/// # Errors
///
/// [`KernelError::WrongDevice`] if a buffer belongs to another device;
/// [`KernelError::UnsupportedLayout`] if the library rejects the shape or the resolved
/// element types fail the guard, with the reason.
///
/// # Panics
///
/// If n is not an order 1 to 441, `groups` or `k` is 0, a slice does not start at the
/// beginning of its buffer, or a buffer holds fewer values than the shape.
pub fn library<T: DeviceFloat>(
    device: &mut Device,
    (groups, k, n): (usize, usize, usize),
    tables: DeviceSlice<'_, T>,
    x: DeviceSlice<'_, T>,
    y: DeviceSliceMut<'_, T>,
) -> Result<(), KernelError> {
    check_order("library", n);
    check_owners(device, &[tables.device(), x.device(), y.device()])?;
    assert!(groups > 0 && k > 0, "library: an empty shape");
    assert!(
        tables.offset() == 0 && x.offset() == 0 && y.offset() == 0,
        "library: the operands must start their buffers"
    );
    assert!(
        tables.len() >= groups * n * n && x.len() >= groups * k * n && y.len() >= groups * k * n,
        "library: the buffers are shorter than the shape [{groups}, {k}, {n}]"
    );
    library_gemm(
        device,
        (groups, k, n),
        Orientation::BoxMajor,
        (tables, n * n),
        x,
        y,
    )
    .map_err(|reason| KernelError::UnsupportedLayout {
        layout: Gemm::Library.to_string(),
        reason,
    })
}

/// What a GEMM launch reads its columns from: the gathered X, or (the fused gather) the
/// input through the batch's source indices, column c of the segment at
/// `input[:, sources[c]]`.
#[derive(Clone, Copy, Debug)]
enum GemmInput<'a, T: DeviceFloat> {
    Gathered(DeviceSlice<'a, T>),
    Fused {
        input: DeviceSlice<'a, T>,
        sources: IndexSlice<'a>,
    },
}

/// The tiles of segment `segment` of `schedule` (module documentation): one launch.
#[allow(clippy::too_many_arguments)]
fn gemm_segment<T: DeviceFloat>(
    device: &mut Device,
    (layout, orientation): (GemmLayout, Orientation),
    n: usize,
    tables: DeviceSlice<'_, T>,
    schedule: &TileSchedule,
    segment: usize,
    input: GemmInput<'_, T>,
    y: DeviceSliceMut<'_, T>,
) -> Result<(), KernelError> {
    let (x, sources) = match input {
        GemmInput::Gathered(x) => (x, None),
        GemmInput::Fused { input, sources } => (input, Some(sources)),
    };
    check_owners(
        device,
        &[
            tables.device(),
            schedule.tiles.as_slice().device(),
            x.device(),
            y.device(),
        ],
    )?;
    if let Some(sources) = sources {
        check_owners(device, &[sources.device()])?;
    }
    assert_eq!(
        schedule.width,
        layout.tile(),
        "gemm: a schedule of tiles of {} columns for a layout of {}",
        schedule.width,
        layout.tile()
    );
    let columns = schedule.columns[segment];
    assert!(
        tables.len() >= schedule.groups * n * n,
        "gemm: {} table values for {} groups of order {n}",
        tables.len(),
        schedule.groups
    );
    assert!(
        y.len() >= columns * n,
        "gemm: y holds {} values, the schedule addresses {columns} columns of {n}",
        y.len()
    );
    match sources {
        None => assert!(
            x.len() >= columns * n,
            "gemm: x holds {} values, the schedule addresses {columns} columns of {n}",
            x.len()
        ),
        Some(sources) => {
            assert!(
                orientation == Orientation::BoxMajor,
                "gemm: the fused gather is box-major"
            );
            assert!(
                sources.len() >= columns,
                "gemm: {} source indices for {columns} columns",
                sources.len()
            );
            assert!(
                sources.bound() <= (x.len() / n) as u64,
                "gemm: the sources address column {} of an input of {} columns of {n}",
                sources.bound().saturating_sub(1),
                x.len() / n
            );
        }
    }
    assert!(
        orientation == Orientation::BoxMajor || !matches!(layout, GemmLayout::Shared { .. }),
        "gemm: the shared-memory layout is box-major"
    );
    let tiles = schedule.segments[segment].clone();
    if tiles.is_empty() {
        return Ok(());
    }
    let info = device.info().clone();
    let cap = device.units_cap();
    let fused = sources.is_some();
    // Without the fused gather the kernel reads no index: the tiles stand in for the
    // sources.
    let (sh, sl) = sources.map_or_else(
        || schedule.tiles.as_slice().binding(),
        |sources| sources.binding(),
    );
    let ((ah, al), (th, tl), (xh, xl), (yh, yl)) = (
        tables.binding(),
        schedule.tiles.as_slice().binding(),
        x.binding(),
        y.binding(),
    );
    let scalars = (
        tables.offset() as u32,
        tiles.start as u32,
        tiles.len() as u32,
        x.offset() as u32,
        y.offset() as u32,
        sources.map_or(0, |s| s.offset() as u32),
    );
    // Coefficient-major: one block of the segment's columns (module documentation,
    // "Orientation"); box-major ignores the stride.
    let coefficient_major = orientation == Orientation::CoefficientMajor;
    let stride = columns as u32;
    let client = device.client().clone();
    match layout {
        GemmLayout::Cube {
            rows,
            columns,
            per_unit,
        } => {
            let (cubes_x, cubes_y) = cube_grid(&info, tiles.len());
            let tm = n.div_ceil(rows as usize);
            // SAFETY: every handle is a whole buffer with its element count, as
            // `from_raw_parts` requires. The kernel reads tiles 3 (t0 + t) + 0..3 for
            // t < ntiles, within the schedule (segment ranges were built with it). Each
            // tile's group g < schedule.groups and its columns first..first + count lie
            // within the segment's `columns` (built so), so the tables are read at
            // offset + g n² + k n + i < offset + tables.len() (asserted above, i, k < n),
            // y at its offset plus c n + k (box-major) or k columns + c (coefficient-major)
            // with c < columns and k < n, below columns · n (asserted within y.len()), and
            // x so too without the fused gather; with it, the sources at their offset plus
            // c < columns ≤ sources.len() and x at its offset plus s n + k with s below the
            // sources' bound, so below x.len() (asserted). Rows at or past n and columns
            // past the tile's count are masked; cubes past ntiles (a 2-D grid) do nothing.
            // Distinct units write distinct (row, column) values of y.
            unsafe {
                gemm_cube_kernel::launch_unchecked::<T>(
                    &client,
                    CubeCount::Static(cubes_x, cubes_y, 1),
                    CubeDim::new_2d(rows, columns),
                    BufferArg::from_raw_parts(ah, al),
                    scalars.0,
                    BufferArg::from_raw_parts(th, tl),
                    scalars.1,
                    scalars.2,
                    BufferArg::from_raw_parts(xh, xl),
                    scalars.3,
                    BufferArg::from_raw_parts(sh, sl),
                    scalars.5,
                    BufferArg::from_raw_parts(yh, yl),
                    scalars.4,
                    stride,
                    n,
                    rows as usize,
                    tm,
                    per_unit as usize,
                    k_step(tm),
                    coefficient_major,
                    fused,
                );
            }
        }
        GemmLayout::Cpu { block, per_unit } => {
            let units = (cap as usize)
                .min(info.max_units_per_cube.max(1) as usize)
                .min(tiles.len())
                .max(1) as u32;
            // SAFETY: as for the cube layout: the tiles, tables, sources, x and y are read
            // and written within the bounds asserted above, in either orientation. Each
            // unit covers its own contiguous range of tiles, and tiles cover distinct
            // columns, so no two units write one value.
            unsafe {
                gemm_cpu_kernel::launch_unchecked::<T>(
                    &client,
                    CubeCount::Static(1, 1, 1),
                    CubeDim::new_1d(units),
                    BufferArg::from_raw_parts(ah, al),
                    scalars.0,
                    BufferArg::from_raw_parts(th, tl),
                    scalars.1,
                    scalars.2,
                    BufferArg::from_raw_parts(xh, xl),
                    scalars.3,
                    BufferArg::from_raw_parts(sh, sl),
                    scalars.5,
                    BufferArg::from_raw_parts(yh, yl),
                    scalars.4,
                    stride,
                    n,
                    block as usize,
                    per_unit as usize,
                    k_step(block as usize),
                    coefficient_major,
                    fused,
                );
            }
        }
        GemmLayout::Shared {
            rows,
            columns,
            per_unit,
            depth,
        } => {
            let (cubes_x, cubes_y) = cube_grid(&info, tiles.len());
            // SAFETY: as for the cube layout (box-major, asserted above): the tables are
            // read at offset + g n² + k n + i with i, k < n, x at its offset plus c n + k or
            // (fused) s n + k with the sources read at their offset plus c < columns, y
            // written at its offset plus c n + i with c < columns, all within the asserted
            // lengths. The shared memory is depth · (rows tm + columns per_unit) values,
            // checked against the device by `check_for` at the plan and at `gemm`; every
            // index into it is below its comptime size. The tile test is uniform per cube,
            // so every unit of a cube reaches each `sync_cube`. Distinct units write
            // distinct (row, column) values of y.
            unsafe {
                gemm_shared_kernel::launch_unchecked::<T>(
                    &client,
                    CubeCount::Static(cubes_x, cubes_y, 1),
                    CubeDim::new_2d(rows, columns),
                    BufferArg::from_raw_parts(ah, al),
                    scalars.0,
                    BufferArg::from_raw_parts(th, tl),
                    scalars.1,
                    scalars.2,
                    BufferArg::from_raw_parts(xh, xl),
                    scalars.3,
                    BufferArg::from_raw_parts(sh, sl),
                    scalars.5,
                    BufferArg::from_raw_parts(yh, yl),
                    scalars.4,
                    n,
                    rows as usize,
                    columns as usize,
                    n.div_ceil(rows as usize),
                    per_unit as usize,
                    depth as usize,
                    fused,
                );
            }
        }
    }
    device.count_launch();
    Ok(())
}

/// The reduction of one chunk (module documentation, "The reduction by chunk"): for every
/// row t with an entry in the chunk and every coefficient i, `acc = output[t n + i]`, then
/// for each entry e of row t in row order whose batch position k lies in the chunk,
/// `acc = acc + y[col(e) n + i]`, and the value stored. col(e) is k − start for a compact
/// chunk, and (g − g₀) k_c + k − max(start, b_g) for a padded one (group g of the entry, g₀
/// the chunk's first group, k_c its columns per group, b_g the group's first batch
/// position). Coefficient-major ("Orientation"), y is read at (b n + i) w + c for column
/// col(e) = b w + c with blocks of w columns ([`Chunk::block`]). [`Reduction::ByChunk`]
/// visits the rows the plan listed for the chunk, each from its first entry in the chunk;
/// [`Reduction::Walk`] every row and entry, storing only where an entry was added. One
/// launch; none for a chunk that touches no row.
fn reduce_rows<T: DeviceFloat>(
    device: &mut Device,
    (n, orientation): (usize, Orientation),
    (plan, index): (&GroupedPlan, usize),
    view: &GroupedView,
    y: DeviceSlice<'_, T>,
    output: DeviceSliceMut<'_, T>,
) -> Result<(), KernelError> {
    check_owners(
        device,
        &[view.row_offsets().device(), y.device(), output.device()],
    )?;
    let chunk = &plan.chunks[index];
    let pairs = plan.chunk_rows.as_ref().map(|pairs| {
        check_owners(device, &[pairs.as_slice().device()]).map(|()| {
            let segment = plan.row_segments[index].clone();
            (pairs, segment)
        })
    });
    let pairs = pairs.transpose()?;
    let work = match &pairs {
        Some((_, segment)) => segment.len() * n,
        None => view.nrows() * n,
    };
    if work == 0 {
        return Ok(());
    }
    let grid = device.elementwise_grid(work);
    let (ro, rl) = view.row_offsets().binding();
    let (mh, ml) = view.row_to_batch().binding();
    let (gh, gl) = view.groups().binding();
    let (bh, bl) = view.batch_offsets().binding();
    let (yh, yl) = y.binding();
    let (oh, ol) = output.binding();
    let scalars = (
        chunk.entries.start as u32,
        chunk.entries.end as u32,
        chunk.padded as u32,
        chunk.first_group as u32,
        chunk.block() as u32,
    );
    let cm = orientation == Orientation::CoefficientMajor;
    match pairs {
        Some((pairs, segment)) => {
            let (ph, pl) = pairs.as_slice().binding();
            // SAFETY: every handle is a whole buffer with its element count. The kernel
            // reads the plan's pairs 2 (s + j) and 2 (s + j) + 1 for j < segment.len(),
            // within the chunk's segment of the pairs uploaded with the plan, built for
            // this view (asserted by `grouped`): each a row t < nrows and an entry e of row
            // t whose batch position lies in the chunk. It reads row offset t + 1, the
            // row-to-batch map and the groups at entries e.. below the row's end (parallel
            // arrays of the view's pairs), and for a padded chunk the batch offset of the
            // entry's group (< ngroups, validated at upload). It adds the entries from e
            // while their batch positions lie in the chunk (they ascend along the row), so
            // the y columns are those `Walk` reads (below), within y.len() = width n. The
            // output is read and written at its offset plus t n + i < output.len() =
            // nrows n (asserted by `grouped`); a chunk lists each row once, so each unit
            // owns its items.
            unsafe {
                reduce_chunk_kernel::launch_unchecked::<T>(
                    device.client(),
                    CubeCount::Static(grid.cubes, 1, 1),
                    CubeDim::new_1d(grid.units),
                    BufferArg::from_raw_parts(ph, pl),
                    segment.start as u32,
                    BufferArg::from_raw_parts(ro, rl),
                    BufferArg::from_raw_parts(mh, ml),
                    BufferArg::from_raw_parts(gh, gl),
                    BufferArg::from_raw_parts(bh, bl),
                    BufferArg::from_raw_parts(yh, yl),
                    y.offset() as u32,
                    BufferArg::from_raw_parts(oh, ol),
                    output.offset() as u32,
                    scalars.0,
                    scalars.1,
                    scalars.2,
                    scalars.3,
                    scalars.4,
                    work as u32,
                    grid.chunk,
                    grid.threads(),
                    n,
                    cm,
                );
            }
        }
        None => {
            // SAFETY: every handle is a whole buffer with its element count. The kernel
            // reads row offsets t and t + 1 for t < nrows (the view's validated CSR of
            // nrows + 1 offsets), the row-to-batch map and the groups at the row's entries
            // (parallel arrays of the view's pairs), and for a padded chunk the batch
            // offset of the entry's group (groups < ngroups, validated at upload). An
            // entry is added only if its batch position lies in the chunk, whose columns
            // (compact: position − start; padded: (g − g0) k_c + position − max(start,
            // batch offset), with g in the chunk's groups and at most k_c entries of g in
            // the chunk, so below the chunk's width) lie within y (y.len() = width n):
            // box-major at column n + i, coefficient-major at (b n + i) w + c with column =
            // b w + c, b < width / w (w divides the width: the chunk, or its groups' padded
            // batches), both below width n. The output is read and written at its offset
            // plus t n + i < output.len() = nrows n (asserted by `grouped`); each unit
            // owns its items.
            unsafe {
                reduce_kernel::launch_unchecked::<T>(
                    device.client(),
                    CubeCount::Static(grid.cubes, 1, 1),
                    CubeDim::new_1d(grid.units),
                    BufferArg::from_raw_parts(ro, rl),
                    BufferArg::from_raw_parts(mh, ml),
                    BufferArg::from_raw_parts(gh, gl),
                    BufferArg::from_raw_parts(bh, bl),
                    BufferArg::from_raw_parts(yh, yl),
                    y.offset() as u32,
                    BufferArg::from_raw_parts(oh, ol),
                    output.offset() as u32,
                    scalars.0,
                    scalars.1,
                    scalars.2,
                    scalars.3,
                    scalars.4,
                    work as u32,
                    grid.chunk,
                    grid.threads(),
                    n,
                    cm,
                );
            }
        }
    }
    device.count_launch();
    Ok(())
}
/// The library GEMM of `shape` = (groups G, columns per group k, order n) with the
/// tables `(tables, stride)`, matrix g at g · stride of the slice (module documentation,
/// "The library GEMM"), with the input-precision guard. Box-major, Y[g] = X[g] Bᵀ[g] for
/// the row-major [G, k, n] arrays x and y, the tables read as [G, n, n] row-major (B = Aᵀ);
/// coefficient-major ("Orientation"), Y[g] = A[g] X[g] for the row-major [G, n, k] arrays
/// x and y, the tables read as [G, n, n] column-major (A itself). Each operand is bound
/// from its slice's first value: the callers pass slices at offset 0 or, for the tables'
/// library copy, at an aligned offset. One launch; the error is the library's, or the
/// guard's finding.
pub(super) fn library_gemm<T: DeviceFloat>(
    device: &mut Device,
    (groups, k, n): (usize, usize, usize),
    orientation: Orientation,
    (tables, stride): (DeviceSlice<'_, T>, usize),
    x: DeviceSlice<'_, T>,
    y: DeviceSliceMut<'_, T>,
) -> Result<(), String> {
    debug_assert!(stride >= n * n && tables.len() >= (groups - 1) * stride + n * n);
    debug_assert!(x.len() >= groups * k * n && y.len() >= groups * k * n);
    let elem = T::elem_type_native();
    let strategy: Strategy = multi_level::Strategy::SimpleCyclicCmma(Default::default()).into();
    let binding = |handle, strides: [usize; 3], shape: [usize; 2]| {
        // SAFETY: each handle is restricted to its slice's bytes. Box-major, x and y are
        // [G, k, n] with strides [k n, n, 1] and the tables [G, n, n] with [stride, n, 1];
        // coefficient-major, x and y are [G, n, k] with [n k, k, 1] and the tables
        // [G, n, n] with [stride, 1, n]. Either way x and y are addressed below G k n ≤
        // their lengths and the tables below (G − 1) stride + n² ≤ its length (asserted
        // by the callers), so the library reads and writes within them.
        unsafe {
            TensorBinding::from_raw_parts(
                handle,
                Strides::from(strides),
                Shape::from([groups, shape[0], shape[1]]),
            )
        }
    };
    let (lhs, rhs, out) = match orientation {
        Orientation::BoxMajor => (
            binding(x.byte_range_handle(), [k * n, n, 1], [k, n]),
            binding(tables.byte_range_handle(), [stride, n, 1], [n, n]),
            binding(y.byte_range_handle(), [k * n, n, 1], [k, n]),
        ),
        Orientation::CoefficientMajor => (
            binding(tables.byte_range_handle(), [stride, 1, n], [n, n]),
            binding(x.byte_range_handle(), [n * k, k, 1], [n, k]),
            binding(y.byte_range_handle(), [n * k, k, 1], [n, k]),
        ),
    };
    let mut dtypes = MatmulElems::from_single_dtype(elem);
    let result = launch_ref(
        &strategy,
        device.client(),
        InputBinding::Normal(lhs, elem),
        InputBinding::Normal(rhs, elem),
        out,
        &mut dtypes,
    );
    device.count_launch();
    result.map_err(|e| format!("{e:?}"))?;
    keeps_precision(&dtypes, elem)?;
    registers_cmma(&device.client().properties().features.matmul.cmma, elem)
}

/// The input-precision guard (module documentation), second part: the device's registered
/// CMMA forms `cmma` include one whose A and B operands are `elem`. CubeCL 0.11.0 on CUDA
/// registers none for f32 (only TF32, F16 and BF16 forms), yet runs an f32
/// `SimpleCyclicCmma` with the TF32 form and reports F32 for every resolved type (Phase 5S
/// T1s; docs/design/cubecl-upstream.md, entry 4), so the resolved types alone do not
/// establish the precision.
pub(super) fn registers_cmma(cmma: &BTreeSet<MmaConfig>, elem: ElemType) -> Result<(), String> {
    if cmma.iter().any(|c| c.a_type == elem && c.b_type == elem) {
        Ok(())
    } else {
        Err(format!(
            "input-precision guard: the device registers no CMMA form with {elem:?} operands"
        ))
    }
}

/// The input-precision guard (module documentation): every stage and register type of
/// the inputs and the accumulator is `elem`.
pub(super) fn keeps_precision(elems: &MatmulElems, elem: ElemType) -> Result<(), String> {
    let inner = [
        ("lhs stage", elems.lhs_stage),
        ("rhs stage", elems.rhs_stage),
        ("accumulator stage", elems.acc_stage),
        ("lhs register", elems.lhs_register),
        ("rhs register", elems.rhs_register),
        ("accumulator register", elems.acc_register),
    ];
    match inner.iter().find(|(_, t)| *t != elem) {
        None => Ok(()),
        Some((what, t)) => Err(format!(
            "input-precision guard: the {what} type is {t:?}, not {elem:?}"
        )),
    }
}

pub(super) fn check_owners(device: &Device, owners: &[u64]) -> Result<(), KernelError> {
    owners.iter().try_for_each(|&o| device.check_owner(o))
}
