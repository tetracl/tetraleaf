//! The grouped translations with dense tables (Phase 4 T8, C4.4: M2M and L2L; T9, C4.5:
//! dense M2L): one level's M2M, L2L or M2L as gathers, a grouped GEMM and a reduction or
//! scatter-add (docs/design/device-path.md §6.4, §6.5); since Phase 6 T7 (C6.1) with the
//! gather fused into the GEMM's loads, a reduction by chunk and a shared-memory GEMM.
//!
//! # What a level call computes
//!
//! A grouped view ([`GroupedView`]) holds the pairs (target t, source s, group g) of one
//! level, in rows by target (groups ascending) and in batches by group. Group g has the
//! table A_g, an n × n matrix with n = (p + 1)², stored column-major as `MatrixSet` stores
//! it (CONVENTIONS §3.12, "Matrix layout": matrix g at g n²). [`grouped`] adds, for every
//! target, A_g x_s of each entry of its row into its output column, in row order:
//!
//! | Use | Rows (targets) | Sources | Groups | [`Accumulate`] |
//! | --- | --- | --- | --- | --- |
//! | M2M (either pass) | parents on l | children on l + 1 | octants | [`Rows`](Accumulate::Rows) |
//! | L2L | children on l | the parent on l − 1 | octants | [`Scatter`](Accumulate::Scatter): one entry per row |
//! | M2L (T9) | boxes on l | V-list sources on l | the 316 offsets, in index order | [`Rows`](Accumulate::Rows) |
//!
//! The tables of a view ([`Tables`]) are uploaded once: the 8 octant matrices of M2M or
//! L2L, or the 316 offset matrices of `M2lTables` (or of `M2lClasses::expand`), n² values
//! each. A target meets each group at most once (a parent has one child per octant, a box
//! one V-list source per offset), and a row's groups ascend, which for M2L is the offset
//! order of every V row (requirement 4).
//!
//! # Structure (device-path.md §6.4, structure (B))
//!
//! The batch entries of a view are cut into **chunks**, contiguous ranges of entries in
//! batch order whose gathered inputs X and products Y fit in the scratch budget
//! ([`default_scratch_bytes`]: 128 MB by default, 2 GB on CUDA). Per chunk, three launches:
//!
//! 1. **gather**: X[:, c] = input[:, s] for the chunk's entries in batch order
//!    ([`movement::gather_columns`](crate::movement::gather_columns));
//! 2. **grouped GEMM**: Y[:, c] = A_g X[:, c] for every column, into the temporary
//!    (β = 0), in one launch over a tile schedule built at build: each tile a group and a
//!    range of its columns ([`TileSchedule`]), so no cube idles and each uses its group's
//!    table;
//! 3. **accumulate**: [`Accumulate::Rows`] runs a reduction that owns each target value:
//!    it loads it, adds Y[:, pos(e)] for each entry e of the target's row that lies in
//!    the chunk, in row order, and stores it once, with pos(e) from the view's
//!    row-to-batch map; [`Accumulate::Scatter`] adds each column into its target
//!    ([`movement::scatter_add_columns`](crate::movement::scatter_add_columns)), for views whose targets are distinct over the
//!    level (L2L: a child has one parent).
//!
//! With the fused gather ([`Gather::Fused`], below) step 1 launches nothing and the GEMM
//! reads the input itself: two launches per chunk.
//!
//! No atomics anywhere: the GEMM writes distinct columns of Y, and only the reduction,
//! which owns each target, or the scatter-add, whose targets are distinct, writes the
//! output. Chunks run in ascending batch order and a row's entries ascend in group, so
//! every target meets its entries in row order whichever chunks they fall in; with the
//! hand-written GEMM the result does not depend on the budget (bit for bit). Batches
//! without a column have no tile and no padded column, and a view without pairs launches
//! nothing.
//!
//! **Structure (A)**, one gather, GEMM and scatter-add per group in group order
//! ([`per_group`], [`PerGroupPlan`]), adds the same products in the same order into each
//! target: it is the test reference of (B), bit for bit with the same GEMM, at three
//! launches per group with a column (up to 948 per M2L level, against three per chunk).
//!
//! # The hand-written GEMM ([`GemmLayout`])
//!
//! Y = A X with A n × n and X n × k, column-major as the level buffers and the tables are;
//! read row-major, that is the plain row-major product X_rm Aᵀ_rm (design §6.4). n is a
//! comptime parameter, every k works (0, 1 and k not a multiple of the tile included).
//! **Summation order**: each output Y_ij is one accumulator, starting from zero, updated
//! as `acc = fma(A_ik, X_kj, acc)` for k = 0, 1, …, n − 1 in turn, and stored once. The
//! explicit `fma` pins the rounding on every backend (spikes/device-arith/REPORT.md,
//! "Recommendation", rule 4), so the product equals a host loop
//! `acc = x_k.mul_add(a_ik, acc)` in the same order, bit for bit (rule 6, measured by T3
//! on Metal and the CPU runtime). It differs from `MatrixSet::apply`, which adds each
//! unfused product into the output directly, by rounding only (≤ n u_T relative to the
//! terms; device-path.md §9.2). Accumulating in the GEMM from a gathered copy of the
//! output (β = 1) is rejected by the design (§6.4).
//!
//! Two layouts of one inner block, chosen per backend (design §6.5; spikes/cubecl-gemm,
//! `tiled-reg-cols` and `tiled-reg-rows` with rows and columns exchanged):
//!
//! | Layout | Default on | Mapping |
//! | --- | --- | --- |
//! | [`Cube`](GemmLayout::Cube) | Metal, CUDA | one cube per tile, `rows` × `columns` units; unit (u, v) owns the rows u, u + `rows`, … of `per_unit` consecutive columns: adjacent units read adjacent entries of a table column and write adjacent values of Y (coalesced), and share the X values they read |
//! | [`Cpu`](GemmLayout::Cpu) | the CPU runtime | one cube, one unit per core (at most [`Device::units_cap`]), each a contiguous range of tiles of `per_unit` columns, rows in blocks of `block`; no shared memory, no barrier |
//! | [`Shared`](GemmLayout::Shared) | none (Phase 6 T7, a tuner candidate) | one cube per tile, `rows` × `columns` units, each step of `depth` k staged in shared memory (below, "The shared-memory GEMM"); unit (u, v) owns the rows u, u + `rows`, … of the columns v, v + `columns`, … of the tile |
//!
//! # The fused gather (Phase 6 T7, C6.1)
//!
//! [`PlanSettings::gather`] [`Gather::Fused`] drops the gather: the hand-written GEMM reads
//! column c of a chunk straight from the input, at the source the batch names for it
//! (`batch_sources[start + c]`), instead of from X (`gemm_gathered` for one GEMM). Each unit
//! looks up the sources of its columns once per block; the values, the accumulators and
//! the k order are those of the separate gather, so the products are the same bits on every
//! layout and chunking (tested against the separate gather and the host rows). X is then
//! not read, so the chunk budget holds Y alone and a chunk has twice the columns
//! (`PlanSize::gathered` and [`GroupedPlan::gathered_columns`] are 0, and
//! [`TranslationScratch::split`] allocates no X for such plans). The library reads strided
//! tensors and cannot follow an index list, so a library plan keeps the separate gather
//! ([`GroupedPlan::gather`]); the coefficient-major layout is gathered by blocks and is
//! refused with it ([`PlanSettings::check`]).
//!
//! # The reduction by chunk (Phase 6 T7, C6.1)
//!
//! Phase 4's reduction ([`Reduction::Walk`]) walks every entry of every row in every chunk
//! and adds those whose batch positions lie in it, so its cost is the entries times the
//! chunks (device-path.md §18.2: 27 chunks under 128 MB at f32 p = 8 on the H100; with m
//! charge vectors, m times the entries and m times the chunks, Phase 6 T5). Along a row the
//! batch positions ascend (the groups ascend strictly and a group's batch precedes the
//! next one's), so a row's entries in a chunk follow one another. [`Reduction::ByChunk`],
//! the default, lists at build, per chunk, each row with an entry in it and that row's
//! first entry there (two `u32` per (row, chunk), [`GroupedPlan::chunk_row_pairs`] pairs in
//! all, at most the entries and at most the rows times the chunks); its launch has one item
//! per (listed row, coefficient), which loads the target value, adds the row's entries from
//! the listed one while they lie in the chunk, and stores it. Every entry is visited once
//! per level call whatever the chunks, the additions are Phase 4's in Phase 4's order, and
//! the bits are the same (tested against the walking reduction and the host rows on every
//! layout, both orientations and chunks of 1 column to the whole view).
//!
//! # The shared-memory GEMM (Phase 6 T7, C6.1)
//!
//! [`GemmLayout::Shared`] stages each step of `depth` k in shared memory: the cube of `rows
//! × columns` units loads the tile's `depth` × (`columns · per_unit`) input values (k
//! fastest, so adjacent units read adjacent values of a column; through the source indices
//! with the fused gather) and the table's `depth` columns, padded to `rows · tm` rows (tm =
//! ⌈n / `rows`⌉; adjacent units read adjacent rows), syncs, and each unit adds the step's
//! products into its tm × `per_unit` accumulators, k ascending; the last step takes the
//! n mod `depth` k left. Each output is still one accumulator from zero updated with `fma`
//! for k = 0, 1, …, n − 1 and stored once, so the bits are those of every other layout
//! (tested). The cube's shared memory, `depth` (`rows · tm` + `columns · per_unit`) values,
//! must fit the device ([`GemmLayout::check_for`]); [`GemmLayout::shared_for`] gives a
//! default per device and order. Box-major only.
//!
//! # The library GEMM
//!
//! Under [`GemmPolicy::Auto`], a view in f32 at p ≥ 8 (n ≥ 81) on a GPU backend tries
//! `cubek-matmul` with the strategy named explicitly,
//! `Strategy::MultiLevel(SimpleCyclicCmma)` (never the per-call `Strategy::Auto`,
//! requirement 6; design §6.5). The library needs one shape per launch, so each chunk is
//! a run of contiguous groups padded to the run's widest batch, k columns each: X and Y
//! are [G_c, k, n] row-major (strides [k n, n, 1]) and the tables [G_c, n, n] from the
//! chunk's first group, one batched launch per chunk (numpy-style batches, device-path.md
//! §6.4 and F22):
//! - **chunks**: runs of groups from a group with a column to the last one with a column
//!   whose padded width G_c k fits the budget's columns, in ascending group order; a group
//!   wider than that alone, in pieces of the budget's columns. The padding columns gather
//!   a valid source and their products are never read;
//! - **tables**: the library reads the second copy of [`Tables`], with matrix g at g s and
//!   s = n² rounded up to [`LIBRARY_TABLE_ALIGNMENT`] bytes ([`library_stride`]), so that
//!   each chunk binds its first table at an aligned offset (wgpu binds storage buffers
//!   only at aligned offsets; device-path.md F6). The hand-written kernel reads the
//!   compact copy;
//! - **a probe launch** of every chunk shape at build must succeed (`Unavailable` and every
//!   other setup error send the view to the hand-written kernel);
//! - **the input-precision guard**: each probe's resolved `MatmulElems` keep T for the
//!   stage and register types of both inputs and of the accumulator. A strategy that
//!   rounds f32 inputs to TF32, F16 or BF16 (as the accelerated routines do on a backend
//!   that registers TF32, CUDA) is never used (docs/phase4/README.md, "M2L strategies").
//!   The device must also register a CMMA form whose operands are T: CubeCL 0.11.0 runs
//!   an f32 CMMA on CUDA with its TF32 form while reporting F32 types (Phase 5S T1s).
//!   The guard reads the resolved element types and the device's registered forms, never
//!   the backend's name; where a probe fails, the guard cannot be established and the
//!   hand-written kernel runs.
//!
//! Otherwise the hand-written kernel runs, for the whole view. The choice is fixed per
//! view at build and reported ([`GroupedPlan::gemm`], [`GroupedPlan::library_rejection`]).
//! The library sums in its own tiles' order, fixed for a shape, device and driver
//! (device-path.md §9.1).
//!
//! # Orientation (Phase 4 T12)
//!
//! [`PlanSettings::orientation`] chooses the layout of X and Y in the scratch
//! ([`Orientation`]). [`BoxMajor`](Orientation::BoxMajor), the default, keeps each
//! column's n coefficients contiguous, the layout of device-path.md §6.4: the GEMM sees
//! M = columns and N = n. [`CoefficientMajor`](Orientation::CoefficientMajor) cuts each
//! chunk into blocks of w columns, the whole chunk for the hand-written kernel and one
//! group's padded batch (k_c columns) for the library, and stores coefficient k of column
//! c of block b at (b n + k) w + c: the GEMMs see the spike's orientation, M = n and
//! N = columns (spikes/cubecl-gemm; T9 measured the box-major orientation alone at
//! 71–84% of it for the library). The gather writes X in that layout
//! ([`movement::gather_coefficients`](crate::movement::gather_coefficients)), the
//! hand-written kernel reads and writes it with the same mapping of units, accumulators
//! and k order, so **its products are bit for bit those of the box-major layout**, the
//! library reads the tables as column-major A instead of row-major Aᵀ (its own order,
//! like the box-major library), and the reduction reads Y in the same layout; L2L then
//! runs the reduction, which adds its one product per child as the scatter-add does.
//!
//! # Launch
//!
//! [`Tables::upload`] uploads a view's tables once (with the library copy where the policy
//! may take the library). [`GroupedPlan::new`] validates the host arrays and builds the
//! chunks, the tile schedule, the rows of each chunk (the reduction by chunk) and (for the
//! library) the padded gather indices, uploading each once. [`TranslationScratch`] holds X
//! (where a plan gathers) and Y, allocated once for every view.
//! [`grouped`] runs a level call and allocates nothing; [`per_group`] runs structure (A);
//! [`gemm`] runs one GEMM over a [`TileSchedule`], [`gemm_gathered`] the same with the fused
//! gather, and [`library`] one library GEMM, for tests and reports.

use std::collections::BTreeSet;
use std::fmt;
use std::ops::Range;

use cubecl::features::MmaConfig;
use cubecl::prelude::*;
use cubecl::zspace::{Shape, Strides};
use cubek_matmul::definition::MatmulElems;
use cubek_matmul::launch::launch_ref;
use cubek_matmul::multi_level;
use cubek_matmul::strategy::Strategy;
use cubek_std::InputBinding;

use crate::buffer::{
    DeviceBuffer, DeviceFloat, DeviceSlice, DeviceSliceMut, IndexBuffer, IndexSlice,
};
use crate::device::{BackendKind, Device, DeviceInfo, Precision};
use crate::error::KernelError;
use crate::leaf::unit_rows;
use crate::movement::{gather_coefficients, gather_columns, scatter_add_columns};
use crate::p2p::cube_grid;
use crate::view::{GroupedArrays, GroupedView, row_to_batch};

mod call;
mod kernels;
mod options;
mod plan;

pub use call::{Operands, Stage, gemm, gemm_gathered, grouped, grouped_stage, library, per_group};
pub use options::{Accumulate, Gather, Gemm, GemmLayout, GemmPolicy, Orientation, Reduction};
pub use plan::{
    GroupedPlan, PerGroupPlan, PlanSettings, PlanSize, Tables, TileSchedule, TranslationScratch,
};

/// The scratch budget of the gathered inputs and products of one chunk together, X and Y,
/// by default on Metal and the CPU runtime: 128 MB (device-path.md §6.4, a model that T9
/// measures). [`default_scratch_bytes`] gives each device's.
pub const DEFAULT_SCRATCH_BYTES: u64 = 128 << 20;

/// The scratch budget by default on CUDA: 2 GB, at most an eighth of the device's memory
/// (Phase 4S T7, device-path.md §18.2). On the H100 (the uniform cube at N = 10⁶, f32 and
/// f64, p = 3 to 8) M2L took 0.57–0.76 of its time under 128 MB: the reduction of
/// [`Accumulate::Rows`] walks every entry of each target's row once per chunk, so its cost
/// grows with the chunks (27 under 128 MB on the largest level at p = 8 in f32, 2 under
/// 2 GB), 1 GB was 0–7% slower than 2 GB and 4 GB at most 3.4% faster.
pub const CUDA_SCRATCH_BYTES: u64 = 2 << 30;

/// The scratch budget of a device by default: [`DEFAULT_SCRATCH_BYTES`] on Metal and the
/// CPU runtime, [`CUDA_SCRATCH_BYTES`] on CUDA, at most an eighth of the memory the device
/// reports (never below [`DEFAULT_SCRATCH_BYTES`]). Chosen from the backend, as the
/// layouts are.
pub fn default_scratch_bytes(info: &DeviceInfo) -> u64 {
    match info.backend {
        BackendKind::Cpu | BackendKind::Metal => DEFAULT_SCRATCH_BYTES,
        // Measured on the H100 (CUDA_SCRATCH_BYTES).
        BackendKind::Cuda => CUDA_SCRATCH_BYTES
            .min(info.max_memory.map_or(u64::MAX, |m| m / 8))
            .max(DEFAULT_SCRATCH_BYTES),
    }
}

/// The units along the rows of the [`Cube`](GemmLayout::Cube) layout by default: at most
/// one plane of 32, fewer for small n (the next power of two above n).
pub const GPU_GEMM_ROWS: u32 = 32;

/// The units per cube of the [`Cube`](GemmLayout::Cube) layout by default: 64, the rows
/// times the columns.
pub const GPU_GEMM_UNITS: u32 = 64;

/// The columns per unit of the default layouts.
pub const GEMM_COLUMNS_PER_UNIT: u32 = 4;

/// The rows each unit owns, at most, in the [`Cube`](GemmLayout::Cube) layout by default on
/// CUDA: the units along the rows are the power of two at or above n / 4 (from
/// [`CUDA_GEMM_MIN_ROWS`] to [`CUDA_GEMM_MAX_ROWS`]), so that each unit holds 4 rows or
/// fewer of [`CUDA_GEMM_COLUMNS_PER_UNIT`] columns (Phase 4S T7, device-path.md §18.2).
pub const CUDA_GEMM_ROWS_PER_UNIT: usize = 4;

/// The fewest units along the rows of the CUDA default.
pub const CUDA_GEMM_MIN_ROWS: u32 = 16;

/// The most units along the rows of the CUDA default.
pub const CUDA_GEMM_MAX_ROWS: u32 = 128;

/// The units per cube of the CUDA default: 64, the rows times the columns.
pub const CUDA_GEMM_UNITS: u32 = 64;

/// The columns per unit of the CUDA default: 8. On the H100 (the uniform cube at N = 10⁶,
/// every level call of M2M, L2L and dense M2L at p = 3, 6 and 8 in f32 and p = 3, 6, 8 and
/// 12 in f64, under the 2 GB chunk budget) register blocks of up to 4 rows of 8 columns
/// were within 8% of the fastest layout measured on every large level call, where the
/// Metal default (up to 32 rows, 4 columns) was up to 1.45× slower (the largest V level at
/// p = 6 in f64; 1.27× in f32) and, at n = 169, 2–3.9× slower on M2M and L2L (6 rows per
/// unit), and at most 6% faster (the largest V level at p = 8 in f64).
pub const CUDA_GEMM_COLUMNS_PER_UNIT: u32 = 8;

/// The rows per block of the [`Cpu`](GemmLayout::Cpu) layout by default (at most n).
pub const CPU_GEMM_BLOCK: u32 = 8;

/// The units per cube of the default [`Shared`](GemmLayout::Shared) layout
/// ([`GemmLayout::shared_for`]): 256, as the GEMM spike's shared-memory kernel
/// (spikes/cubecl-gemm, `tiled-smem`, 16 × 16 units).
pub const SHARED_GEMM_UNITS: u32 = 256;

/// The rows each unit owns, at most, in the default [`Shared`](GemmLayout::Shared) layout
/// (more where the rows reach [`SHARED_GEMM_MAX_ROWS`] units: 12 at n = 361, 14 at 441).
pub const SHARED_GEMM_ROWS_PER_UNIT: usize = 8;

/// The most units along the rows of the default [`Shared`](GemmLayout::Shared) layout.
pub const SHARED_GEMM_MAX_ROWS: u32 = 32;

/// The columns per unit of the default [`Shared`](GemmLayout::Shared) layout.
pub const SHARED_GEMM_COLUMNS_PER_UNIT: u32 = 4;

/// The deepest k step of the default [`Shared`](GemmLayout::Shared) layout: 16, as the
/// spike's; halved until the cube's shared memory fits the device.
pub const SHARED_GEMM_DEPTH: u32 = 16;

/// The alignment in bytes of each matrix of the library copy of [`Tables`]: 256, the
/// largest storage-buffer offset alignment wgpu asks of a backend
/// (`min_storage_buffer_offset_alignment`; 32 on Metal) and its default memory alignment.
pub const LIBRARY_TABLE_ALIGNMENT: usize = 256;

/// The values from one matrix of the library copy of [`Tables`] to the next: n² rounded
/// up to [`LIBRARY_TABLE_ALIGNMENT`] bytes in `precision`.
pub fn library_stride(n: usize, precision: Precision) -> usize {
    (n * n).next_multiple_of(LIBRARY_TABLE_ALIGNMENT / value_bytes(precision))
}

/// The order of the tables, (p + 1)² for p up to the largest degree of the FMM.
fn check_order(what: &str, n: usize) {
    let max = crate::leaf::coefficients(crate::leaf::MAX_DEGREE);
    assert!(
        (1..=max).contains(&n),
        "{what}: tables of order {n}; expected 1 to {max}"
    );
}

/// The bytes of one value of `precision`.
fn value_bytes(precision: Precision) -> usize {
    match precision {
        Precision::F32 => 4,
        Precision::F64 => 8,
    }
}

#[cfg(test)]
mod tests;
