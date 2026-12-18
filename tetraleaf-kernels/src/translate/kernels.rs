//! The `#[cube]` kernels of the grouped translations (Helmholtz CHA.8, moved from `translate.rs`
//! unchanged): the product blocks and steps, the hand-written GEMMs (cube, CPU and shared-memory
//! layouts) and the reductions.

use super::*;

/// One block of the product (module documentation, "Summation order"): rows `row + r ·
/// row_stride` for r < tm and the `cols ≤ tn` columns `col..col + cols` of y = A x, A at
/// `a0` (column-major, order n), y with coefficient k of column c at `y0 + c n + k`, x
/// with coefficient k of column c at `x0 + c n + k`, or with `fused` (the fused gather) at
/// `x0 + s n + k` for the source s = `sources[s0 + c]`; with `cm` (coefficient-major,
/// "Orientation"; never fused) x and y at `x0 + k stride + c` and `y0 + k stride + c`.
/// Each value one accumulator from zero, `acc = fma(A_ik, x_kc, acc)` for k ascending,
/// stored once, in every case. Rows at or past n are masked.
#[cube]
#[allow(
    clippy::too_many_arguments,
    reason = "a kernel's arguments are its buffers and scalars"
)]
fn product_block<F: Float>(
    tables: &[F],
    a0: usize,
    x: &[F],
    x0: usize,
    sources: &[u32],
    s0: usize,
    y: &mut [F],
    y0: usize,
    row: usize,
    row_stride: usize,
    col: usize,
    cols: usize,
    stride: usize,
    #[comptime] n: usize,
    #[comptime] tm: usize,
    #[comptime] tn: usize,
    #[comptime] ks: usize,
    #[comptime] cm: bool,
    #[comptime] fused: bool,
) {
    let mut acc = Array::<F>::new(comptime!(tm * tn));
    #[unroll]
    for q in 0..comptime!(tm * tn) {
        acc[q] = F::new(0.0f32);
    }
    // The input column of each of the block's columns, read once: the column itself, or
    // through the batch's source index with the fused gather.
    let mut inputs = Array::<u32>::new(tn);
    #[unroll]
    for c in 0..tn {
        let mut column = (col + c) as u32;
        if comptime!(fused) {
            column = 0u32;
            if c < cols {
                column = sources[s0 + col + c];
            }
        }
        inputs[c] = column;
    }
    // The k loop in steps of ks, the rest unrolled after: each step loads its x and A
    // values first, then adds their products in k order (the order does not change).
    let full = comptime!(n / ks);
    for s in 0..full {
        product_steps::<F>(
            tables,
            a0,
            x,
            x0,
            &inputs,
            &mut acc,
            s * ks,
            row,
            row_stride,
            col,
            cols,
            stride,
            n,
            tm,
            tn,
            ks,
            cm,
        );
    }
    if comptime!(!n.is_multiple_of(ks)) {
        product_steps::<F>(
            tables,
            a0,
            x,
            x0,
            &inputs,
            &mut acc,
            full * ks,
            row,
            row_stride,
            col,
            cols,
            stride,
            n,
            tm,
            tn,
            comptime!(n % ks),
            cm,
        );
    }
    #[unroll]
    for r in 0..tm {
        let i = row + r * row_stride;
        if i < n {
            #[unroll]
            for c in 0..tn {
                if c < cols {
                    if comptime!(cm) {
                        y[y0 + i * stride + col + c] = acc[r * tn + c];
                    } else {
                        y[y0 + (col + c) * n + i] = acc[r * tn + c];
                    }
                }
            }
        }
    }
}

/// The k steps per iteration of [`product_block`]'s loop for a unit of at most
/// [`STEP_ROWS`] rows: their loads are issued before their products, so that the unit does
/// not wait on one load per k (the kernel is latency bound when a level has few tiles).
/// With more rows a unit holds enough independent products, and the extra registers cost
/// more than they save (measured on the M3 Max: +10% at p = 3 and 8, −22% at p = 16).
const K_STEP: usize = 4;

/// The most rows per unit that take [`K_STEP`] steps per iteration; above, one.
const STEP_ROWS: usize = 4;

/// The k steps per iteration of a unit of `tm` rows.
pub(super) fn k_step(tm: usize) -> usize {
    if tm <= STEP_ROWS { K_STEP } else { 1 }
}

/// `steps` consecutive k of [`product_block`] from `k0`: loads the x and A values of every
/// step, then `acc = fma(A_ik, x_kc, acc)` for k = k0, k0 + 1, … in turn. Box-major, x is
/// read at the block's input columns `inputs`.
#[cube]
#[allow(
    clippy::too_many_arguments,
    reason = "a kernel's arguments are its buffers and scalars"
)]
fn product_steps<F: Float>(
    tables: &[F],
    a0: usize,
    x: &[F],
    x0: usize,
    inputs: &Array<u32>,
    acc: &mut Array<F>,
    k0: usize,
    row: usize,
    row_stride: usize,
    col: usize,
    cols: usize,
    stride: usize,
    #[comptime] n: usize,
    #[comptime] tm: usize,
    #[comptime] tn: usize,
    #[comptime] steps: usize,
    #[comptime] cm: bool,
) {
    let mut xv = Array::<F>::new(comptime!(steps * tn));
    let mut av = Array::<F>::new(comptime!(steps * tm));
    #[unroll]
    for u in 0..steps {
        let k = k0 + u;
        #[unroll]
        for c in 0..tn {
            let mut v = F::new(0.0f32);
            if c < cols {
                if comptime!(cm) {
                    v = x[x0 + k * stride + col + c];
                } else {
                    v = x[x0 + inputs[c] as usize * n + k];
                }
            }
            xv[u * tn + c] = v;
        }
        #[unroll]
        for r in 0..tm {
            let i = row + r * row_stride;
            let mut a = F::new(0.0f32);
            if i < n {
                a = tables[a0 + k * n + i];
            }
            av[u * tm + r] = a;
        }
    }
    #[unroll]
    for u in 0..steps {
        #[unroll]
        for r in 0..tm {
            #[unroll]
            for c in 0..tn {
                acc[r * tn + c] = fma(av[u * tm + r], xv[u * tn + c], acc[r * tn + c]);
            }
        }
    }
}

/// The GEMM, cube layout: one cube per tile; unit (u, v) the rows u, u + `rows`, … (tm of
/// them) of the tile's columns v tn onwards.
#[cube(launch_unchecked)]
#[allow(
    clippy::too_many_arguments,
    reason = "a kernel's arguments are its buffers and scalars"
)]
pub(super) fn gemm_cube_kernel<F: Float>(
    tables: &[F],
    table_offset: u32,
    tiles: &[u32],
    tile_offset: u32,
    ntiles: u32,
    x: &[F],
    x_offset: u32,
    sources: &[u32],
    source_offset: u32,
    y: &mut [F],
    y_offset: u32,
    stride: u32,
    #[comptime] n: usize,
    #[comptime] rows: usize,
    #[comptime] tm: usize,
    #[comptime] tn: usize,
    #[comptime] ks: usize,
    #[comptime] cm: bool,
    #[comptime] fused: bool,
) {
    let tile = CUBE_POS_Y as usize * CUBE_COUNT_X as usize + CUBE_POS_X as usize;
    if tile < ntiles as usize {
        let at = 3 * (tile_offset as usize + tile);
        let g = tiles[at] as usize;
        let first = tiles[at + 1] as usize;
        let count = tiles[at + 2] as usize;
        let c0 = UNIT_POS_Y as usize * tn;
        if c0 < count {
            let mut cols = count - c0;
            if cols > tn {
                cols = tn;
            }
            product_block::<F>(
                tables,
                table_offset as usize + g * comptime!(n * n),
                x,
                x_offset as usize,
                sources,
                source_offset as usize,
                y,
                y_offset as usize,
                UNIT_POS_X as usize,
                rows,
                first + c0,
                cols,
                stride as usize,
                n,
                tm,
                tn,
                ks,
                cm,
                fused,
            );
        }
    }
}

/// The GEMM, CPU layout: one cube, each unit a contiguous range of tiles, each tile in
/// blocks of `block` rows.
#[cube(launch_unchecked)]
#[allow(
    clippy::too_many_arguments,
    reason = "a kernel's arguments are its buffers and scalars"
)]
pub(super) fn gemm_cpu_kernel<F: Float>(
    tables: &[F],
    table_offset: u32,
    tiles: &[u32],
    tile_offset: u32,
    ntiles: u32,
    x: &[F],
    x_offset: u32,
    sources: &[u32],
    source_offset: u32,
    y: &mut [F],
    y_offset: u32,
    stride: u32,
    #[comptime] n: usize,
    #[comptime] block: usize,
    #[comptime] tn: usize,
    #[comptime] ks: usize,
    #[comptime] cm: bool,
    #[comptime] fused: bool,
) {
    let (first_tile, count_tiles) = unit_rows(ntiles as usize);
    for tile in first_tile..first_tile + count_tiles {
        let at = 3 * (tile_offset as usize + tile);
        let g = tiles[at] as usize;
        let first = tiles[at + 1] as usize;
        let count = tiles[at + 2] as usize;
        let mut row = 0usize;
        while row < n {
            product_block::<F>(
                tables,
                table_offset as usize + g * comptime!(n * n),
                x,
                x_offset as usize,
                sources,
                source_offset as usize,
                y,
                y_offset as usize,
                row,
                1usize,
                first,
                count,
                stride as usize,
                n,
                block,
                tn,
                ks,
                cm,
                fused,
            );
            row += block;
        }
    }
}

/// The GEMM, shared-memory layout (module documentation, "The shared-memory GEMM"): one
/// cube per tile of `columns · tn` columns, `rows × columns` units, unit (u, v) the rows
/// u + r `rows` (r < tm) of the tile's columns v + c `columns` (c < tn). Per step of
/// `depth` k the cube stages A's rows (padded to `rows · tm`) of those k in `a_s` and the
/// tile's x values of those k in `x_s`, then each unit adds the step's products into its
/// accumulators in k order; the last step takes the n mod `depth` k left. Box-major; x as
/// in [`product_block`], fused or not. Every unit of a cube reaches every `sync_cube`: the
/// tile test is uniform over the cube.
#[cube(launch_unchecked)]
#[allow(
    clippy::too_many_arguments,
    reason = "a kernel's arguments are its buffers and scalars"
)]
pub(super) fn gemm_shared_kernel<F: Float>(
    tables: &[F],
    table_offset: u32,
    tiles: &[u32],
    tile_offset: u32,
    ntiles: u32,
    x: &[F],
    x_offset: u32,
    sources: &[u32],
    source_offset: u32,
    y: &mut [F],
    y_offset: u32,
    #[comptime] n: usize,
    #[comptime] rows: usize,
    #[comptime] columns: usize,
    #[comptime] tm: usize,
    #[comptime] tn: usize,
    #[comptime] depth: usize,
    #[comptime] fused: bool,
) {
    let tile = CUBE_POS_Y as usize * CUBE_COUNT_X as usize + CUBE_POS_X as usize;
    if tile < ntiles as usize {
        let at = 3 * (tile_offset as usize + tile);
        let g = tiles[at] as usize;
        let first = tiles[at + 1] as usize;
        let count = tiles[at + 2] as usize;
        let mut a_s = Shared::<[F]>::new_slice(comptime!(depth * rows * tm));
        let mut x_s = Shared::<[F]>::new_slice(comptime!(depth * columns * tn));
        let mut acc = Array::<F>::new(comptime!(tm * tn));
        #[unroll]
        for q in 0..comptime!(tm * tn) {
            acc[q] = F::new(0.0f32);
        }
        let a0 = table_offset as usize + g * comptime!(n * n);
        let full = comptime!(n / depth);
        for s in 0..full {
            shared_step::<F>(
                tables,
                a0,
                x,
                x_offset as usize,
                sources,
                source_offset as usize + first,
                &mut a_s,
                &mut x_s,
                &mut acc,
                s * depth,
                count,
                n,
                rows,
                columns,
                tm,
                tn,
                depth,
                fused,
            );
        }
        if comptime!(!n.is_multiple_of(depth)) {
            shared_step::<F>(
                tables,
                a0,
                x,
                x_offset as usize,
                sources,
                source_offset as usize + first,
                &mut a_s,
                &mut x_s,
                &mut acc,
                full * depth,
                count,
                n,
                rows,
                columns,
                tm,
                tn,
                comptime!(n % depth),
                fused,
            );
        }
        let (u, v) = (UNIT_POS_X as usize, UNIT_POS_Y as usize);
        #[unroll]
        for r in 0..tm {
            let i = u + r * rows;
            if i < n {
                #[unroll]
                for c in 0..tn {
                    let column = v + c * columns;
                    if column < count {
                        y[y_offset as usize + (first + column) * n + i] = acc[r * tn + c];
                    }
                }
            }
        }
    }
}

/// The most loads per unit of one staged step of [`gemm_shared_kernel`] that are unrolled:
/// above, a loop (a cube of few units, as on the CPU runtime, would otherwise compile
/// hundreds of loads per step).
const UNROLLED_LOADS: usize = 32;

/// One step of `steps` k from `k0` of [`gemm_shared_kernel`]: the cube loads A's rows and
/// the tile's x values of those k into shared memory (A in row order, so adjacent units
/// read adjacent values of a table column; x in k order within each column), syncs, adds
/// the products in k order and syncs again. `s0` is the source index of the tile's first
/// column (fused) or its column (not fused). A's padded rows and x's columns past `count`
/// are staged as zero; their products are never stored.
#[cube]
#[allow(
    clippy::too_many_arguments,
    reason = "a kernel's arguments are its buffers and scalars"
)]
fn shared_step<F: Float>(
    tables: &[F],
    a0: usize,
    x: &[F],
    x0: usize,
    sources: &[u32],
    s0: usize,
    a_s: &mut Shared<[F]>,
    x_s: &mut Shared<[F]>,
    acc: &mut Array<F>,
    k0: usize,
    count: usize,
    #[comptime] n: usize,
    #[comptime] rows: usize,
    #[comptime] columns: usize,
    #[comptime] tm: usize,
    #[comptime] tn: usize,
    #[comptime] steps: usize,
    #[comptime] fused: bool,
) {
    let units = comptime!(rows * columns);
    let padded = comptime!(rows * tm);
    let width = comptime!(columns * tn);
    let unit = UNIT_POS as usize;
    // A: steps × padded values, a_s[k padded + i] = A[i, k0 + k]; the loads unrolled where
    // a unit has few.
    let a_loads = comptime!((steps * padded).div_ceil(units));
    #[unroll(a_loads <= UNROLLED_LOADS)]
    for l in 0..a_loads {
        let idx = unit + l * units;
        if idx < comptime!(steps * padded) {
            let k = idx / padded;
            let i = idx % padded;
            let mut a = F::new(0.0f32);
            if i < n {
                a = tables[a0 + (k0 + k) * n + i];
            }
            a_s[idx] = a;
        }
    }
    // x: steps × width values, x_s[k width + c] = x[k0 + k, c].
    let x_loads = comptime!((steps * width).div_ceil(units));
    #[unroll(x_loads <= UNROLLED_LOADS)]
    for l in 0..x_loads {
        let idx = unit + l * units;
        if idx < comptime!(steps * width) {
            let c = idx / steps;
            let k = idx % steps;
            let mut value = F::new(0.0f32);
            if c < count {
                let mut column = s0 + c;
                if comptime!(fused) {
                    column = sources[s0 + c] as usize;
                }
                value = x[x0 + column * n + k0 + k];
            }
            x_s[k * width + c] = value;
        }
    }
    sync_cube();
    let (u, v) = (UNIT_POS_X as usize, UNIT_POS_Y as usize);
    let mut av = Array::<F>::new(tm);
    let mut xv = Array::<F>::new(tn);
    #[unroll]
    for k in 0..steps {
        #[unroll]
        for r in 0..tm {
            av[r] = a_s[k * padded + u + r * rows];
        }
        #[unroll]
        for c in 0..tn {
            xv[c] = x_s[k * width + v + c * columns];
        }
        #[unroll]
        for r in 0..tm {
            #[unroll]
            for c in 0..tn {
                acc[r * tn + c] = fma(av[r], xv[c], acc[r * tn + c]);
            }
        }
    }
    sync_cube();
}

/// The reduction walking every row (`reduce_rows`, [`Reduction::Walk`]): items e < work =
/// nrows n, in blocks of `chunk` per unit and stride.
#[cube(launch_unchecked)]
#[allow(
    clippy::too_many_arguments,
    reason = "a kernel's arguments are its buffers and scalars"
)]
pub(super) fn reduce_kernel<F: Float>(
    row_offsets: &[u32],
    row_to_batch: &[u32],
    groups: &[u32],
    batch_offsets: &[u32],
    y: &[F],
    y_offset: u32,
    output: &mut [F],
    output_offset: u32,
    k_first: u32,
    k_end: u32,
    padded: u32,
    first_group: u32,
    block: u32,
    work: u32,
    chunk: u32,
    threads: u32,
    #[comptime] n: usize,
    #[comptime] cm: bool,
) {
    let (k_first, k_end, padded) = (k_first as usize, k_end as usize, padded as usize);
    let block = block as usize;
    let (work, chunk) = (work as usize, chunk as usize);
    let stride = threads as usize * chunk;
    let mut start = ABSOLUTE_POS * chunk;
    while start < work {
        let mut end = start + chunk;
        if end > work {
            end = work;
        }
        for item in start..end {
            let t = item / n;
            let i = item % n;
            let out = output_offset as usize + item;
            let mut acc = output[out];
            let mut added = false;
            for e in row_offsets[t] as usize..row_offsets[t + 1] as usize {
                let k = row_to_batch[e] as usize;
                if k >= k_first && k < k_end {
                    acc += y[y_offset as usize
                        + chunk_value(
                            groups,
                            batch_offsets,
                            e,
                            k,
                            k_first,
                            padded,
                            first_group as usize,
                            block,
                            i,
                            n,
                            cm,
                        )];
                    added = true;
                }
            }
            if added {
                output[out] = acc;
            }
        }
        start += stride;
    }
}

/// The reduction by chunk (`reduce_rows`, [`Reduction::ByChunk`]): items e < work = pairs
/// n over the chunk's (row, first entry) pairs from `pair_offset`, in blocks of `chunk` per
/// unit and stride. Item (j, i) adds into row t of pair j, from its first entry in the
/// chunk on, the entries whose batch positions lie in the chunk (they follow one another
/// in the row; module documentation, "The reduction by chunk").
#[cube(launch_unchecked)]
#[allow(
    clippy::too_many_arguments,
    reason = "a kernel's arguments are its buffers and scalars"
)]
pub(super) fn reduce_chunk_kernel<F: Float>(
    pairs: &[u32],
    pair_offset: u32,
    row_offsets: &[u32],
    row_to_batch: &[u32],
    groups: &[u32],
    batch_offsets: &[u32],
    y: &[F],
    y_offset: u32,
    output: &mut [F],
    output_offset: u32,
    k_first: u32,
    k_end: u32,
    padded: u32,
    first_group: u32,
    block: u32,
    work: u32,
    chunk: u32,
    threads: u32,
    #[comptime] n: usize,
    #[comptime] cm: bool,
) {
    let (k_first, k_end, padded) = (k_first as usize, k_end as usize, padded as usize);
    let block = block as usize;
    let (work, chunk) = (work as usize, chunk as usize);
    let stride = threads as usize * chunk;
    let mut start = ABSOLUTE_POS * chunk;
    while start < work {
        let mut end = start + chunk;
        if end > work {
            end = work;
        }
        for item in start..end {
            let j = item / n;
            let i = item % n;
            let at = 2 * (pair_offset as usize + j);
            let t = pairs[at] as usize;
            let row_end = row_offsets[t + 1] as usize;
            let out = output_offset as usize + t * n + i;
            let mut acc = output[out];
            let mut e = pairs[at + 1] as usize;
            let mut k = row_to_batch[e] as usize;
            // The pair's first entry lies in the chunk; the row's next ones in turn.
            while k < k_end {
                acc += y[y_offset as usize
                    + chunk_value(
                        groups,
                        batch_offsets,
                        e,
                        k,
                        k_first,
                        padded,
                        first_group as usize,
                        block,
                        i,
                        n,
                        cm,
                    )];
                e += 1;
                k = k_end;
                if e < row_end {
                    k = row_to_batch[e] as usize;
                }
            }
            output[out] = acc;
        }
        start += stride;
    }
}

/// Where coefficient i of the product of entry e at batch position k lies in a chunk's Y
/// (`reduce_rows`): column col(e) = k − `k_first` (compact) or (g − g₀) k_c + k −
/// max(`k_first`, b_g) (padded, k_c = `padded`), at col(e) n + i box-major, or at
/// (b n + i) w + c with col(e) = b w + c, w = `block`, coefficient-major.
#[cube]
#[allow(
    clippy::too_many_arguments,
    reason = "a kernel's arguments are its buffers and scalars"
)]
fn chunk_value(
    groups: &[u32],
    batch_offsets: &[u32],
    e: usize,
    k: usize,
    k_first: usize,
    padded: usize,
    first_group: usize,
    block: usize,
    i: usize,
    #[comptime] n: usize,
    #[comptime] cm: bool,
) -> usize {
    let mut column = k - k_first;
    if padded > 0 {
        let g = groups[e] as usize;
        let mut first = batch_offsets[g] as usize;
        if first < k_first {
            first = k_first;
        }
        column = (g - first_group) * padded + k - first;
    }
    let mut at = column * n + i;
    if comptime!(cm) {
        let b = column / block;
        at = (b * n + i) * block + column - b * block;
    }
    at
}
