//! The schedules and device data of a grouped translation, built once (Helmholtz CHA.8, moved from
//! `translate.rs` unchanged): the [`TileSchedule`], the [`Tables`], the [`TranslationScratch`], the chunk
//! layouts, the [`GroupedPlan`] of structure (B) with its [`PlanSize`] and [`PlanSettings`], and the
//! [`PerGroupPlan`] of structure (A).

use super::call::{check_owners, library_gemm};
use super::*;

/// The tiles of a grouped GEMM, three `u32` per tile (group, first column, columns), in
/// group order and, within a group, column order; built and uploaded once.
#[derive(Debug)]
pub struct TileSchedule {
    pub(super) tiles: IndexBuffer,
    /// Tile ranges, one per chunk.
    pub(super) segments: Vec<Range<usize>>,
    /// The tile width the schedule was built for.
    pub(super) width: usize,
    /// One more than the largest group of a tile.
    pub(super) groups: usize,
    /// The columns the tiles of each segment address.
    pub(super) columns: Vec<usize>,
}

/// The host side of a tile schedule: tiles of up to `width` columns over `segments`, each
/// a list of (group, first column, columns) runs.
pub(super) fn tiles_of(
    width: usize,
    runs: &[Vec<(usize, usize, usize)>],
) -> (Vec<u32>, Vec<Range<usize>>) {
    let mut tiles = Vec::new();
    let mut segments = Vec::with_capacity(runs.len());
    for segment in runs {
        let start = tiles.len() / 3;
        for &(g, first, count) in segment {
            let mut c = 0;
            while c < count {
                let len = width.min(count - c);
                tiles.extend([g as u32, (first + c) as u32, len as u32]);
                c += len;
            }
        }
        segments.push(start..tiles.len() / 3);
    }
    (tiles, segments)
}

impl TileSchedule {
    /// The schedule of one GEMM over the batches of `batch_offsets` (`ngroups + 1` CSR
    /// offsets over the columns): group g's columns are
    /// `batch_offsets[g]..batch_offsets[g + 1]`, in tiles of [`GemmLayout::tile`] columns;
    /// empty groups have no tile. One upload.
    ///
    /// # Errors
    ///
    /// As [`Device::upload`].
    ///
    /// # Panics
    ///
    /// If `batch_offsets` are not CSR offsets.
    pub fn new(
        device: &mut Device,
        layout: GemmLayout,
        batch_offsets: &[u32],
    ) -> Result<Self, KernelError> {
        assert!(
            !batch_offsets.is_empty()
                && batch_offsets[0] == 0
                && batch_offsets.windows(2).all(|w| w[0] <= w[1]),
            "TileSchedule: the batch offsets are not CSR offsets"
        );
        let runs: Vec<(usize, usize, usize)> = batch_offsets
            .windows(2)
            .enumerate()
            .map(|(g, w)| (g, w[0] as usize, (w[1] - w[0]) as usize))
            .collect();
        let columns = *batch_offsets.last().unwrap() as usize;
        Self::upload(device, layout.tile(), &[runs], vec![columns])
    }

    fn upload(
        device: &mut Device,
        width: usize,
        runs: &[Vec<(usize, usize, usize)>],
        columns: Vec<usize>,
    ) -> Result<Self, KernelError> {
        let (tiles, segments) = tiles_of(width, runs);
        let groups = runs
            .iter()
            .flatten()
            .filter(|r| r.2 > 0)
            .map(|r| r.0 + 1)
            .max()
            .unwrap_or(0);
        Ok(Self {
            tiles: device.upload_indices(&tiles)?,
            segments,
            width,
            groups,
            columns,
        })
    }

    /// The number of tiles.
    pub fn len(&self) -> usize {
        self.tiles.len() / 3
    }

    /// True if there is no tile.
    pub fn is_empty(&self) -> bool {
        self.tiles.is_empty()
    }

    /// The tile width the schedule was built for.
    pub fn width(&self) -> usize {
        self.width
    }
}

/// The tables of grouped translations on the device, uploaded once (module documentation):
/// `count` matrices of order n, matrix g at g n², column-major as `MatrixSet` stores them
/// (CONVENTIONS §3.12, "Matrix layout"), which the hand-written kernel reads; and, where the
/// library GEMM may run, a second copy with matrix g at g s, s = [`library_stride`] (zero
/// padding between the matrices), which the library reads.
#[derive(Debug)]
pub struct Tables<T: DeviceFloat> {
    compact: DeviceBuffer<T>,
    library: Option<DeviceBuffer<T>>,
    pub(super) n: usize,
    pub(super) count: usize,
}

impl<T: DeviceFloat> Tables<T> {
    /// Uploads the matrices of order n in `matrices` (matrix g at g n²), and with `library`
    /// also the library copy: one upload, or two.
    ///
    /// # Errors
    ///
    /// As [`Device::upload`].
    ///
    /// # Panics
    ///
    /// If n is not an order 1 to 441, or `matrices` is not a whole number of matrices.
    pub fn upload(
        device: &mut Device,
        matrices: &[T],
        n: usize,
        library: bool,
    ) -> Result<Self, KernelError> {
        check_order("Tables", n);
        assert!(
            matrices.len().is_multiple_of(n * n),
            "Tables: {} values are not whole matrices of order {n}",
            matrices.len()
        );
        let count = matrices.len() / (n * n);
        let compact = device.upload(matrices)?;
        let library = if library {
            let stride = library_stride(n, T::FLOAT);
            let mut padded = vec![T::from_int(0); count * stride];
            for (g, matrix) in matrices.chunks_exact(n * n).enumerate() {
                padded[g * stride..g * stride + n * n].copy_from_slice(matrix);
            }
            Some(device.upload(&padded)?)
        } else {
            None
        };
        Ok(Self {
            compact,
            library,
            n,
            count,
        })
    }

    /// The bytes [`upload`](Self::upload) allocates for `count` matrices of order n.
    pub fn bytes(n: usize, count: usize, library: bool) -> u64 {
        Device::buffer_bytes::<T>(count * n * n)
            + if library {
                Device::buffer_bytes::<T>(count * library_stride(n, T::FLOAT))
            } else {
                0
            }
    }

    /// The compact copy: matrix g at g n².
    pub fn compact(&self) -> DeviceSlice<'_, T> {
        self.compact.as_slice()
    }

    /// True if the library copy was uploaded.
    pub fn has_library_copy(&self) -> bool {
        self.library.is_some()
    }

    /// Frees the library copy, for tables whose plans all take the hand-written kernel
    /// (Phase 4 T12: the copy uploaded for tuning, when no level chose the library); the
    /// bytes it held, 0 if there was none. A library plan over these tables then panics
    /// in [`grouped`], as for tables uploaded without the copy.
    pub fn release_library_copy(&mut self) -> u64 {
        self.library
            .take()
            .map_or(0, |copy| Device::buffer_bytes::<T>(copy.len()))
    }

    /// The order n of the matrices.
    pub fn n(&self) -> usize {
        self.n
    }

    /// The number of matrices.
    pub fn count(&self) -> usize {
        self.count
    }

    /// The library copy of the `groups` matrices from `first`, and its stride.
    pub(super) fn library_run(&self, first: usize, groups: usize) -> (DeviceSlice<'_, T>, usize) {
        let stride = library_stride(self.n, T::FLOAT);
        let copy = self
            .library
            .as_ref()
            .expect("the tables have a library copy");
        (
            copy.slice(first * stride..(first + groups) * stride),
            stride,
        )
    }
}

/// The gathered inputs X and the products Y of a chunk, allocated once and shared by
/// every view of an FMM. With the fused gather (Phase 6 T7) a plan reads no X, so a
/// scratch for such plans only may hold none ([`split`](Self::split)).
#[derive(Debug)]
pub struct TranslationScratch<T: DeviceFloat> {
    pub(super) x: DeviceBuffer<T>,
    pub(super) y: DeviceBuffer<T>,
}

impl<T: DeviceFloat> TranslationScratch<T> {
    /// Allocates X and Y of `values` values each (zeroed).
    ///
    /// # Errors
    ///
    /// As [`Device::alloc`].
    pub fn new(device: &mut Device, values: usize) -> Result<Self, KernelError> {
        Self::split(device, values, values)
    }

    /// Allocates X of `gathered` values and Y of `products` values (zeroed): for plans whose
    /// [`GroupedPlan::gathered_columns`] and [`GroupedPlan::columns`] they cover.
    ///
    /// # Errors
    ///
    /// As [`Device::alloc`].
    pub fn split(
        device: &mut Device,
        gathered: usize,
        products: usize,
    ) -> Result<Self, KernelError> {
        Ok(Self {
            x: device.alloc(gathered)?,
            y: device.alloc(products)?,
        })
    }

    /// The bytes [`new`](Self::new) allocates for `values` values each.
    pub fn bytes(values: usize) -> u64 {
        Self::split_bytes(values, values)
    }

    /// The bytes [`split`](Self::split) allocates.
    pub fn split_bytes(gathered: usize, products: usize) -> u64 {
        Device::buffer_bytes::<T>(gathered) + Device::buffer_bytes::<T>(products)
    }

    /// The values of Y, the products: a plan needs [`GroupedPlan::columns`] n of them.
    pub fn len(&self) -> usize {
        self.y.len()
    }

    /// The values of X, the gathered inputs: a plan needs
    /// [`GroupedPlan::gathered_columns`] n of them.
    pub fn gathered_len(&self) -> usize {
        self.x.len()
    }

    /// True if Y holds no value.
    pub fn is_empty(&self) -> bool {
        self.y.is_empty()
    }

    /// The products Y of the last chunk, for tests.
    pub fn products(&self) -> DeviceSlice<'_, T> {
        self.y.as_slice()
    }
}

/// One chunk of a [`GroupedPlan`].
#[derive(Clone, Debug)]
pub(super) struct Chunk {
    /// Its batch entries.
    pub(super) entries: Range<usize>,
    /// Its columns of X and Y.
    pub(super) width: usize,
    /// The padded layout of the library: the columns per group, the widest batch of the
    /// chunk's groups (0: compact, column c of the chunk is entry `entries.start + c`).
    pub(super) padded: usize,
    /// The library's first group (0 for a compact chunk).
    pub(super) first_group: usize,
    /// The library's batches: groups `first_group..first_group + groups`.
    pub(super) groups: usize,
    /// The library's padded gather indices of the chunk, in the plan's padded sources.
    pub(super) sources: Range<usize>,
}

impl Chunk {
    /// The columns of one block of the coefficient-major layout (module documentation,
    /// "Orientation"): the columns per group of a padded chunk, else the whole chunk.
    pub(super) fn block(&self) -> usize {
        if self.padded > 0 {
            self.padded
        } else {
            self.width
        }
    }
}

/// The facts of a chunk layout, computed on the host (module documentation): the chunks,
/// the runs of tiles per chunk and the most columns of a chunk.
#[derive(Clone, Debug)]
pub(super) struct Layout {
    pub(super) chunks: Vec<Chunk>,
    pub(super) runs: Vec<Vec<(usize, usize, usize)>>,
    pub(super) columns: usize,
}

/// The compact chunks of `batch_offsets` with at most `max_columns` columns each.
pub(super) fn compact_layout(batch_offsets: &[u32], max_columns: usize) -> Layout {
    let total = *batch_offsets.last().unwrap() as usize;
    let mut chunks = Vec::new();
    let mut runs = Vec::new();
    let mut start = 0;
    while start < total {
        let end = total.min(start + max_columns);
        let mut segment = Vec::new();
        for (g, w) in batch_offsets.windows(2).enumerate() {
            let (b0, b1) = (w[0] as usize, w[1] as usize);
            let (lo, hi) = (b0.max(start), b1.min(end));
            if lo < hi {
                segment.push((g, lo - start, hi - lo));
            }
        }
        chunks.push(Chunk {
            entries: start..end,
            width: end - start,
            padded: 0,
            first_group: 0,
            groups: 0,
            sources: 0..0,
        });
        runs.push(segment);
        start = end;
    }
    let columns = chunks.iter().map(|c| c.width).max().unwrap_or(0);
    Layout {
        chunks,
        runs,
        columns,
    }
}

/// The library's padded chunks of `batch_offsets` with at most `max_columns` columns each
/// (module documentation, "The library GEMM"): runs of contiguous groups, from a group with
/// a column to the last one with a column, padded to the run's widest batch; a group wider
/// than `max_columns` alone, in pieces. No tiles.
pub(super) fn library_layout(batch_offsets: &[u32], max_columns: usize) -> Layout {
    let ngroups = batch_offsets.len() - 1;
    let k = |g: usize| (batch_offsets[g + 1] - batch_offsets[g]) as usize;
    let at = |g: usize| batch_offsets[g] as usize;
    let mut chunks = Vec::new();
    let mut sources = 0;
    let mut g = 0;
    while g < ngroups {
        if k(g) == 0 {
            g += 1;
            continue;
        }
        if k(g) > max_columns {
            let mut c = 0;
            while c < k(g) {
                let len = max_columns.min(k(g) - c);
                chunks.push(Chunk {
                    entries: at(g) + c..at(g) + c + len,
                    width: len,
                    padded: len,
                    first_group: g,
                    groups: 1,
                    sources: sources..sources + len,
                });
                sources += len;
                c += len;
            }
            g += 1;
            continue;
        }
        let (first, mut last, mut widest) = (g, g, k(g));
        for h in g + 1..ngroups {
            let wider = widest.max(k(h));
            if (h + 1 - first) * wider > max_columns {
                break;
            }
            if k(h) > 0 {
                (last, widest) = (h, wider);
            }
        }
        let groups = last + 1 - first;
        let width = groups * widest;
        chunks.push(Chunk {
            entries: at(first)..at(last + 1),
            width,
            padded: widest,
            first_group: first,
            groups,
            sources: sources..sources + width,
        });
        sources += width;
        g = last + 1;
    }
    let columns = chunks.iter().map(|c| c.width).max().unwrap_or(0);
    Layout {
        runs: vec![Vec::new(); chunks.len()],
        chunks,
        columns,
    }
}

/// What a [`GroupedPlan`] for a view of these batches needs on the device at most,
/// before it is built: the bytes of its index buffers, and columns of Y and of X. Exact
/// for the hand-written kernel; with a library candidate the larger of the two layouts.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct PlanSize {
    /// The bytes of the index buffers the plan uploads.
    pub bytes: u64,
    /// The columns of Y, the products, its chunks need.
    pub columns: usize,
    /// The columns of X, the gathered inputs, its chunks need: as many as of Y, but none
    /// for the hand-written kernel with the fused gather (Phase 6 T7).
    pub gathered: usize,
}

/// The settings of a [`GroupedPlan`]: tables of order n, the hand-written layout, the
/// policy and the scratch budget in bytes (X and Y together).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct PlanSettings {
    /// The order n = (p + 1)² of the tables.
    pub n: usize,
    /// The layout of the hand-written kernel.
    pub layout: GemmLayout,
    /// Which GEMMs the plan may use.
    pub policy: GemmPolicy,
    /// The bytes X and Y of a chunk may take together, [`default_scratch_bytes`] by
    /// default.
    pub budget: u64,
    /// The layout of X and Y ([`Orientation::BoxMajor`] by default).
    pub orientation: Orientation,
    /// How the hand-written GEMM gets its input columns ([`Gather::Separate`] by default).
    pub gather: Gather,
    /// How the reduction finds a chunk's entries ([`Reduction::ByChunk`] by default).
    pub reduction: Reduction,
}

impl PlanSettings {
    /// The settings of a hand-written or library plan of tables of order n in `layout`
    /// under `policy` with `budget`, box-major, the gather separate and the reduction by
    /// chunk: the defaults of the fields added since Phase 4.
    pub fn new(n: usize, layout: GemmLayout, policy: GemmPolicy, budget: u64) -> Self {
        Self {
            n,
            layout,
            policy,
            budget,
            orientation: Orientation::BoxMajor,
            gather: Gather::Separate,
            reduction: Reduction::ByChunk,
        }
    }

    /// Checks that the settings combine: the fused gather and the shared-memory layout are
    /// box-major only, and the layout fits the device at order n in `precision`
    /// ([`GemmLayout::check_for`]).
    ///
    /// # Errors
    ///
    /// [`KernelError::UnsupportedLayout`] otherwise.
    pub fn check(&self, info: &DeviceInfo, precision: Precision) -> Result<(), KernelError> {
        self.layout.check_for(info, self.n, precision)?;
        if self.orientation == Orientation::CoefficientMajor {
            let refuse = |what: String| {
                Err(KernelError::UnsupportedLayout {
                    layout: what,
                    reason: "box-major only".into(),
                })
            };
            if self.gather == Gather::Fused {
                return refuse(format!("{}, {}", self.gather, self.orientation));
            }
            if matches!(self.layout, GemmLayout::Shared { .. }) {
                return refuse(format!("{}, {}", self.layout, self.orientation));
            }
        }
        Ok(())
    }

    /// The most columns of a chunk in `precision` that gathers (X and Y): half the budget
    /// over n values, at least 1.
    fn max_columns(&self, precision: Precision) -> usize {
        let per_column = 2 * self.n as u64 * value_bytes(precision) as u64;
        usize::try_from(self.budget / per_column)
            .unwrap_or(usize::MAX)
            .max(1)
    }

    /// The most columns of a chunk of the hand-written kernel in `precision`: with the
    /// fused gather (Phase 6 T7) the budget holds Y alone, twice as many columns; else
    /// [`max_columns`](Self::max_columns).
    fn hand_written_columns(&self, precision: Precision) -> usize {
        match self.gather {
            Gather::Fused => {
                let per_column = self.n as u64 * value_bytes(precision) as u64;
                usize::try_from(self.budget / per_column)
                    .unwrap_or(usize::MAX)
                    .max(1)
            }
            Gather::Separate => self.max_columns(precision),
        }
    }

    /// Whether the policy lets a view in `precision` on `backend` try the library: f32,
    /// p ≥ 8, a GPU backend (module documentation). Its tables then need the library copy
    /// ([`Tables::upload`] with `library`).
    pub fn library_candidate(&self, backend: BackendKind, precision: Precision) -> bool {
        self.policy == GemmPolicy::Auto
            && precision == Precision::F32
            && self.n >= 81
            && backend.is_gpu()
    }

    /// The library's padded layout over `batch_offsets`, if the policy lets the view try
    /// the library and it has a pair.
    pub(super) fn library_layout(
        &self,
        backend: BackendKind,
        precision: Precision,
        batch_offsets: &[u32],
    ) -> Option<Layout> {
        (self.library_candidate(backend, precision) && *batch_offsets.last().unwrap() > 0)
            .then(|| library_layout(batch_offsets, self.max_columns(precision)))
    }

    /// The size of a plan over `batch_offsets` and `nrows` rows for `backend` and
    /// `precision`, at most (no device needed; for the memory check before anything is
    /// allocated). With [`Reduction::ByChunk`] the rows each chunk touches are bounded by
    /// its entries and by the rows.
    pub fn size(
        &self,
        backend: BackendKind,
        precision: Precision,
        batch_offsets: &[u32],
        nrows: usize,
    ) -> PlanSize {
        let compact = compact_layout(batch_offsets, self.hand_written_columns(precision));
        let (tiles, _) = tiles_of(self.layout.tile(), &compact.runs);
        let library = self.library_layout(backend, precision, batch_offsets);
        let padded = library
            .as_ref()
            .map_or(0, |l| l.chunks.last().map_or(0, |c| c.sources.end));
        let chunk_rows = match self.reduction {
            Reduction::ByChunk => chunk_rows_bound(&compact.chunks, nrows).max(
                library
                    .as_ref()
                    .map_or(0, |l| chunk_rows_bound(&l.chunks, nrows)),
            ),
            Reduction::Walk => 0,
        };
        PlanSize {
            bytes: Device::buffer_bytes::<u32>(tiles.len())
                + if library.is_some() {
                    Device::buffer_bytes::<u32>(padded)
                } else {
                    0
                }
                + if self.reduction == Reduction::ByChunk {
                    Device::buffer_bytes::<u32>(2 * chunk_rows)
                } else {
                    0
                },
            columns: compact
                .columns
                .max(library.as_ref().map_or(0, |l: &Layout| l.columns)),
            gathered: if self.gather == Gather::Fused {
                0
            } else {
                compact.columns
            }
            .max(library.map_or(0, |l: Layout| l.columns)),
        }
    }
}

/// The schedule of one grouped view, built once (module documentation, "Launch"): its
/// chunks, the tile schedule of the hand-written kernel, or the padded gather of the
/// library.
#[derive(Debug)]
pub struct GroupedPlan {
    pub(super) n: usize,
    pub(super) nrows: usize,
    pub(super) ngroups: usize,
    pub(super) len: usize,
    pub(super) sources_bound: usize,
    pub(super) precision: Precision,
    pub(super) gemm: Gemm,
    pub(super) orientation: Orientation,
    pub(super) gather: Gather,
    reduction: Reduction,
    pub(super) chunks: Vec<Chunk>,
    pub(super) tiles: TileSchedule,
    /// The library's gather indices: per padded column its source.
    pub(super) padded_sources: Option<IndexBuffer>,
    /// The rows each chunk touches ([`chunk_rows`]): two `u32` per row, (row, its first
    /// entry in the chunk), chunk after chunk; `None` for [`Reduction::Walk`].
    pub(super) chunk_rows: Option<IndexBuffer>,
    /// Per chunk its range of rows in `chunk_rows`.
    pub(super) row_segments: Vec<Range<usize>>,
    pub(super) columns: usize,
    library_rejection: Option<String>,
}

/// The rows each chunk touches (module documentation, "The reduction by chunk"): per chunk
/// in chunk order, per row t with an entry whose batch position lies in the chunk, in row
/// order, the pair (t, e) of the row and its first such entry e; and per chunk its range of
/// pairs. `map` is the row-to-batch map of the rows `row_offsets`, and the chunks' entries
/// are contiguous ranges of batch positions in ascending order covering every position of
/// the map. Along a row the batch positions ascend (its groups ascend strictly, and a
/// group's batch precedes the next group's), so a row's entries in a chunk are its pairs'
/// entry and the following ones up to the first outside the chunk.
pub(super) fn chunk_rows(
    row_offsets: &[u32],
    map: &[u32],
    chunks: &[Chunk],
) -> (Vec<u32>, Vec<Range<usize>>) {
    let mut lists: Vec<Vec<u32>> = vec![Vec::new(); chunks.len()];
    for t in 0..row_offsets.len() - 1 {
        let mut current = usize::MAX;
        let row = row_offsets[t] as usize..row_offsets[t + 1] as usize;
        for (e, &k) in row.clone().zip(&map[row]) {
            let k = k as usize;
            let c = chunks.partition_point(|chunk| chunk.entries.end <= k);
            assert!(
                c < chunks.len() && chunks[c].entries.contains(&k),
                "GroupedPlan: batch position {k} of row {t} lies in no chunk"
            );
            if c != current {
                assert!(
                    current == usize::MAX || c > current,
                    "GroupedPlan: the batch positions of row {t} do not ascend"
                );
                lists[c].extend([t as u32, e as u32]);
                current = c;
            }
        }
    }
    let mut pairs = Vec::with_capacity(lists.iter().map(Vec::len).sum());
    let mut segments = Vec::with_capacity(chunks.len());
    for list in lists {
        let start = pairs.len() / 2;
        pairs.extend(list);
        segments.push(start..pairs.len() / 2);
    }
    (pairs, segments)
}

/// The most (row, entry) pairs of [`chunk_rows`] for chunks of `entries` each over `nrows`
/// rows: each chunk touches at most its entries and at most every row.
pub(super) fn chunk_rows_bound(chunks: &[Chunk], nrows: usize) -> usize {
    chunks.iter().map(|c| c.entries.len().min(nrows)).sum()
}

impl GroupedPlan {
    /// Builds the plan of the grouped view with the host `arrays` (the arrays its
    /// [`GroupedView`] was uploaded from; `sources_bound` the columns of the input) for
    /// tables of order `settings.n` in `T`, and uploads its index arrays (one or two
    /// uploads). With a library candidate (module documentation) it probes the library
    /// with one launch of each distinct chunk shape, into `scratch` and the chunk's tables,
    /// and keeps the library only if every launch succeeds and passes the input-precision
    /// guard; [`library_rejection`](Self::library_rejection) says why not otherwise. With
    /// [`Reduction::ByChunk`] it also lists the rows each chunk touches (one more upload).
    ///
    /// # Errors
    ///
    /// As [`Device::upload`]; [`KernelError::WrongDevice`] for buffers of another device;
    /// [`KernelError::UnsupportedLayout`] for settings that do not combine or a layout
    /// that does not fit the device ([`PlanSettings::check`]).
    ///
    /// # Panics
    ///
    /// If the arrays are not a valid grouped view (as [`row_to_batch`]), n is not an order
    /// 1 to 441 or not the tables' order, `tables` holds fewer than one matrix per group,
    /// or a library candidate's `scratch` is shorter than [`PlanSettings::size`] states.
    pub fn new<G: Copy + Into<u32>, T: DeviceFloat>(
        device: &mut Device,
        arrays: &GroupedArrays<'_, G>,
        sources_bound: usize,
        settings: &PlanSettings,
        tables: &Tables<T>,
        scratch: &mut TranslationScratch<T>,
    ) -> Result<Self, KernelError> {
        let n = settings.n;
        check_order("GroupedPlan", n);
        assert_eq!(tables.n, n, "GroupedPlan: tables of order {}", tables.n);
        settings.check(device.info(), T::FLOAT)?;
        // Validates the rows and batches (the view holds the map too).
        let map = row_to_batch(arrays, sources_bound);
        let batch_offsets = arrays.batch_offsets;
        let ngroups = batch_offsets.len() - 1;
        assert!(
            tables.count >= ngroups,
            "GroupedPlan: {} tables for {ngroups} groups",
            tables.count
        );
        let mut library_rejection = None;
        let library = match settings.library_layout(device.backend(), T::FLOAT, batch_offsets) {
            Some(layout) => {
                check_owners(
                    device,
                    &[tables.compact().device(), scratch.x.as_slice().device()],
                )?;
                assert!(
                    scratch.len() >= layout.columns * n
                        && scratch.gathered_len() >= layout.columns * n,
                    "GroupedPlan: a scratch of {} and {} values for {} columns of {n}",
                    scratch.len(),
                    scratch.gathered_len(),
                    layout.columns
                );
                library_rejection = probe_library(
                    device,
                    &layout.chunks,
                    (n, settings.orientation),
                    tables,
                    scratch,
                );
                library_rejection.is_none().then_some(layout)
            }
            None => None,
        };
        let (gemm, layout, padded_sources) = match library {
            Some(layout) => {
                // Each group's columns of the chunk, then copies of a valid source up to the
                // chunk's widest batch.
                let mut sources = Vec::with_capacity(layout.chunks.last().unwrap().sources.end);
                for chunk in &layout.chunks {
                    let filler = arrays.batch_sources[chunk.entries.start];
                    for g in chunk.first_group..chunk.first_group + chunk.groups {
                        let lo = (batch_offsets[g] as usize).max(chunk.entries.start);
                        let hi = (batch_offsets[g + 1] as usize).min(chunk.entries.end);
                        sources.extend_from_slice(&arrays.batch_sources[lo..hi]);
                        sources.extend(std::iter::repeat_n(filler, chunk.padded - (hi - lo)));
                    }
                    debug_assert_eq!(sources.len(), chunk.sources.end);
                }
                let padded = device.upload_indices(&sources)?;
                (Gemm::Library, layout, Some(padded))
            }
            None => (
                Gemm::HandWritten(settings.layout),
                compact_layout(batch_offsets, settings.hand_written_columns(T::FLOAT)),
                None,
            ),
        };
        let widths = layout.chunks.iter().map(|c| c.width).collect();
        let tiles = TileSchedule::upload(device, settings.layout.tile(), &layout.runs, widths)?;
        let (chunk_rows, row_segments) = match settings.reduction {
            Reduction::ByChunk => {
                let (pairs, segments) = chunk_rows(arrays.row_offsets, &map, &layout.chunks);
                (Some(device.upload_indices(&pairs)?), segments)
            }
            Reduction::Walk => (None, Vec::new()),
        };
        // The library reads gathered columns; the fused gather is the hand-written kernel's.
        let gather = match gemm {
            Gemm::HandWritten(_) => settings.gather,
            Gemm::Library => Gather::Separate,
        };
        Ok(Self {
            n,
            nrows: arrays.row_offsets.len() - 1,
            ngroups,
            len: arrays.batch_sources.len(),
            sources_bound,
            precision: T::FLOAT,
            gemm,
            orientation: settings.orientation,
            gather,
            reduction: settings.reduction,
            chunks: layout.chunks,
            tiles,
            padded_sources,
            chunk_rows,
            row_segments,
            columns: layout.columns,
            library_rejection,
        })
    }

    /// The GEMM the plan runs.
    pub fn gemm(&self) -> Gemm {
        self.gemm
    }

    /// The layout of X and Y in the scratch.
    pub fn orientation(&self) -> Orientation {
        self.orientation
    }

    /// How the GEMM gets its input columns: the settings' gather for the hand-written
    /// kernel, [`Gather::Separate`] for the library.
    pub fn gather(&self) -> Gather {
        self.gather
    }

    /// How the reduction finds a chunk's entries.
    pub fn reduction(&self) -> Reduction {
        self.reduction
    }

    /// The launches of a level call per chunk: three (gather, GEMM, accumulate), two with
    /// the fused gather.
    pub fn launches_per_chunk(&self) -> usize {
        match self.gather {
            Gather::Separate => 3,
            Gather::Fused => 2,
        }
    }

    /// The (row, entry) pairs of the reduction by chunk over every chunk: the rows the
    /// reduction visits in a level call (0 for [`Reduction::Walk`], which visits every row
    /// once per chunk).
    pub fn chunk_row_pairs(&self) -> usize {
        self.chunk_rows.as_ref().map_or(0, |b| b.len() / 2)
    }

    /// Why a library candidate runs the hand-written kernel: the probe's error, or the
    /// guard's finding; `None` if the library runs or was not a candidate.
    pub fn library_rejection(&self) -> Option<&str> {
        self.library_rejection.as_deref()
    }

    /// The number of chunks with an entry: each is
    /// [`launches_per_chunk`](Self::launches_per_chunk) launches.
    pub fn nchunks(&self) -> usize {
        self.chunks.len()
    }

    /// The most columns of Y a chunk uses: the scratch needs `columns() · n` products
    /// ([`TranslationScratch::len`]).
    pub fn columns(&self) -> usize {
        self.columns
    }

    /// The most columns of X a chunk uses: as many as of Y, none with the fused gather
    /// (Phase 6 T7), whose GEMM reads the input itself; the scratch needs
    /// `gathered_columns() · n` gathered values ([`TranslationScratch::gathered_len`]).
    pub fn gathered_columns(&self) -> usize {
        match self.gather {
            Gather::Fused => 0,
            Gather::Separate => self.columns,
        }
    }

    /// The number of pairs.
    pub fn len(&self) -> usize {
        self.len
    }

    /// True if the view has no pair: a level call launches nothing.
    pub fn is_empty(&self) -> bool {
        self.len == 0
    }

    /// The number of tiles of the hand-written kernel.
    pub fn ntiles(&self) -> usize {
        self.tiles.len()
    }

    /// The columns the GEMMs of a level call compute, over every chunk: the pairs with the
    /// hand-written kernel; with the library also its padding columns, whose products are
    /// never read (the useful share is [`len`](Self::len) over this).
    pub fn gemm_columns(&self) -> usize {
        self.chunks.iter().map(|c| c.width).sum()
    }
}

/// Probes the library once per distinct (groups, columns per group) shape of `chunks`, at
/// the first chunk of each shape, into the scratch; `None` if every probe launched and
/// passed the input-precision guard, else why not.
fn probe_library<T: DeviceFloat>(
    device: &mut Device,
    chunks: &[Chunk],
    (n, orientation): (usize, Orientation),
    tables: &Tables<T>,
    scratch: &mut TranslationScratch<T>,
) -> Option<String> {
    if !tables.has_library_copy() {
        return Some("the tables have no library copy".into());
    }
    let mut probed: Vec<(usize, usize)> = Vec::new();
    for chunk in chunks {
        let shape = (chunk.groups, chunk.padded);
        if probed.contains(&shape) {
            continue;
        }
        probed.push(shape);
        let (rhs, stride) = tables.library_run(chunk.first_group, chunk.groups);
        let values = chunk.width * n;
        if let Err(reason) = library_gemm(
            device,
            (chunk.groups, chunk.padded, n),
            orientation,
            (rhs, stride),
            scratch.x.slice(..values),
            scratch.y.slice_mut(..values),
        ) {
            return Some(format!(
                "[{}, {}, {n}] (groups, columns per group, order): {reason}",
                chunk.groups, chunk.padded
            ));
        }
    }
    None
}

/// The schedule of structure (A) for one grouped view, built once ([`per_group`]): per
/// group its batch range and, for the hand-written kernel, its tiles (one segment per
/// group, columns from 0).
#[derive(Debug)]
pub struct PerGroupPlan {
    pub(super) n: usize,
    pub(super) nrows: usize,
    pub(super) len: usize,
    pub(super) sources_bound: usize,
    pub(super) precision: Precision,
    pub(super) gemm: Gemm,
    pub(super) batch_offsets: Vec<u32>,
    pub(super) tiles: TileSchedule,
    pub(super) widest: usize,
}

impl PerGroupPlan {
    /// Builds structure (A) of the grouped view with the host `arrays` (`sources_bound` the
    /// columns of the input) for tables of order n in `T` with `gemm`, and uploads its tile
    /// schedule (one upload). For [`Gemm::Library`] it probes each group's shape once, into
    /// `scratch`.
    ///
    /// # Errors
    ///
    /// As [`Device::upload`]; [`KernelError::UnsupportedLayout`] if the device cannot run
    /// the hand-written layout, or for the library if the tables have no library copy or
    /// a probe fails (the library's reason, or the input-precision guard's).
    ///
    /// # Panics
    ///
    /// As [`GroupedPlan::new`]; also if `scratch` holds fewer than n values per column of
    /// the widest group.
    pub fn new<G: Copy + Into<u32>, T: DeviceFloat>(
        device: &mut Device,
        arrays: &GroupedArrays<'_, G>,
        sources_bound: usize,
        n: usize,
        gemm: Gemm,
        tables: &Tables<T>,
        scratch: &mut TranslationScratch<T>,
    ) -> Result<Self, KernelError> {
        check_order("PerGroupPlan", n);
        assert_eq!(tables.n, n, "PerGroupPlan: tables of order {}", tables.n);
        row_to_batch(arrays, sources_bound);
        let batch_offsets = arrays.batch_offsets;
        let ngroups = batch_offsets.len() - 1;
        assert!(
            tables.count >= ngroups,
            "PerGroupPlan: {} tables for {ngroups} groups",
            tables.count
        );
        let widths: Vec<usize> = batch_offsets
            .windows(2)
            .map(|w| (w[1] - w[0]) as usize)
            .collect();
        let widest = widths.iter().copied().max().unwrap_or(0);
        assert!(
            scratch.len().min(scratch.gathered_len()) >= widest * n,
            "PerGroupPlan: a scratch of {} values for {widest} columns of {n}",
            scratch.len().min(scratch.gathered_len())
        );
        let refuse = |reason: String| KernelError::UnsupportedLayout {
            layout: gemm.to_string(),
            reason,
        };
        let (width, runs) = match gemm {
            Gemm::HandWritten(layout) => {
                layout.check_for(device.info(), n, T::FLOAT)?;
                let runs: Vec<Vec<(usize, usize, usize)>> = widths
                    .iter()
                    .enumerate()
                    .map(|(g, &k)| vec![(g, 0, k)])
                    .collect();
                (layout.tile(), runs)
            }
            Gemm::Library => {
                // One chunk per group with a column, from column 0, for the probe.
                let chunks: Vec<Chunk> = widths
                    .iter()
                    .enumerate()
                    .filter(|&(_, &k)| k > 0)
                    .map(|(g, &k)| Chunk {
                        entries: 0..k,
                        width: k,
                        padded: k,
                        first_group: g,
                        groups: 1,
                        sources: 0..k,
                    })
                    .collect();
                if let Some(reason) =
                    probe_library(device, &chunks, (n, Orientation::BoxMajor), tables, scratch)
                {
                    return Err(refuse(reason));
                }
                (1, vec![Vec::new(); ngroups])
            }
        };
        let tiles = TileSchedule::upload(device, width, &runs, widths)?;
        Ok(Self {
            n,
            nrows: arrays.row_offsets.len() - 1,
            len: arrays.batch_sources.len(),
            sources_bound,
            precision: T::FLOAT,
            gemm,
            batch_offsets: batch_offsets.to_vec(),
            tiles,
            widest,
        })
    }

    /// The GEMM it runs.
    pub fn gemm(&self) -> Gemm {
        self.gemm
    }

    /// The columns of the widest group: the scratch needs `columns() · n` values each.
    pub fn columns(&self) -> usize {
        self.widest
    }

    /// The groups with a column: each is three launches.
    pub fn nonempty_groups(&self) -> usize {
        self.batch_offsets
            .windows(2)
            .filter(|w| w[1] > w[0])
            .count()
    }
}
