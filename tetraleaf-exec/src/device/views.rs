//! The plan's views on the device (Helmholtz CHA.8, moved from `device.rs` unchanged): [`LevelViews`],
//! [`DeviceViews`] and their downloaded images, and the plan's grouped views with m columns per box that
//! the grouped translations run on. Each public item is re-exported at its path in [`device`](super).

use super::*;

/// The views of one level on the device, uploaded from the plan's
/// (`tetraleaf_plan::lists::LevelLists`). Box views have one row per box of the level,
/// leaf views one row per local leaf of the level.
#[derive(Debug)]
pub struct LevelViews {
    /// P2M: leaf indices per box.
    pub p2m: IndexView,
    /// M2M of the local pass: children on the next finer level by octant.
    pub m2m_local: GroupedView,
    /// M2M of the global pass.
    pub m2m_global: GroupedView,
    /// L2L: the parent on the next coarser level by octant.
    pub l2l: GroupedView,
    /// M2L: V-list sources by offset index.
    pub v: GroupedView,
    /// P2L: X-list leaf indices per box.
    pub x: IndexView,
    /// P2P: near-list leaf indices per leaf, the leaf itself included.
    pub near: IndexView,
    /// M2P: W-list boxes on the next finer level per leaf.
    pub w: IndexView,
    /// L2P: the leaf's box per leaf.
    pub l2p: IndexView,
}

/// Every plan view of an FMM on the device, the box and leaf indices, and the index
/// arrays of the leaf stores, uploaded once at build ([module documentation](super)).
#[derive(Debug)]
pub struct DeviceViews {
    pub(super) levels: Vec<LevelViews>,
    pub(super) boxes: BoxCoordinates,
    pub(super) leaves: LeafCoordinates,
    pub(super) source_offsets: PointOffsets,
    pub(super) target_offsets: PointOffsets,
    pub(super) charge_slots: IndexBuffer,
}

impl DeviceViews {
    /// The views of `level`.
    pub fn level(&self, level: usize) -> &LevelViews {
        &self.levels[level]
    }

    /// The number of levels.
    pub fn nlevels(&self) -> usize {
        self.levels.len()
    }

    /// The index of every box of every level.
    pub fn boxes(&self) -> &BoxCoordinates {
        &self.boxes
    }

    /// The level and index of every leaf.
    pub fn leaves(&self) -> &LeafCoordinates {
        &self.leaves
    }

    /// The `nleaves + 1` point offsets of the source store.
    pub fn source_offsets(&self) -> &PointOffsets {
        &self.source_offsets
    }

    /// The `nlocal + 1` point offsets of the target input and output.
    pub fn target_offsets(&self) -> &PointOffsets {
        &self.target_offsets
    }

    /// The position in the source store of every strength, in leaf order, the w strengths
    /// of a source together (m charges, or with dipoles its charge and moment components;
    /// CONVENTIONS §3.13, "Source chunks"): the targets of the charge scatter.
    pub fn charge_slots(&self) -> &IndexBuffer {
        &self.charge_slots
    }

    /// Downloads every array, for tests and reports.
    ///
    /// # Errors
    ///
    /// As `Device::download`.
    pub fn download(&self, device: &mut Device) -> Result<ViewsImage, KernelError> {
        let levels = self
            .levels
            .iter()
            .map(|views| {
                Ok(LevelViewsImage {
                    p2m: views.p2m.download(device)?,
                    m2m_local: views.m2m_local.download(device)?,
                    m2m_global: views.m2m_global.download(device)?,
                    l2l: views.l2l.download(device)?,
                    v: views.v.download(device)?,
                    x: views.x.download(device)?,
                    near: views.near.download(device)?,
                    w: views.w.download(device)?,
                    l2p: views.l2p.download(device)?,
                })
            })
            .collect::<Result<_, KernelError>>()?;
        let indices = |device: &mut Device, buffer: &IndexBuffer| {
            let mut out = vec![0u32; buffer.len()];
            device
                .download(buffer.buffer().as_slice(), &mut out)
                .map(|()| out)
        };
        Ok(ViewsImage {
            levels,
            boxes: self.boxes.download(device)?,
            leaves: self.leaves.download(device)?,
            source_offsets: self.source_offsets.download(device)?,
            target_offsets: self.target_offsets.download(device)?,
            charge_slots: indices(device, &self.charge_slots)?,
        })
    }
}

/// The views of one level as downloaded ([`DeviceViews::download`]).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct LevelViewsImage {
    /// P2M.
    pub p2m: CsrImage,
    /// M2M, local pass.
    pub m2m_local: GroupedImage,
    /// M2M, global pass.
    pub m2m_global: GroupedImage,
    /// L2L.
    pub l2l: GroupedImage,
    /// M2L.
    pub v: GroupedImage,
    /// P2L.
    pub x: CsrImage,
    /// P2P.
    pub near: CsrImage,
    /// M2P.
    pub w: CsrImage,
    /// L2P.
    pub l2p: CsrImage,
}

/// Every array of [`DeviceViews`] as downloaded.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ViewsImage {
    /// The views of each level.
    pub levels: Vec<LevelViewsImage>,
    /// The index of every box, level after level.
    pub boxes: Vec<Vec<[u32; 3]>>,
    /// The level and index of every leaf.
    pub leaves: Vec<(u32, [u32; 3])>,
    /// The point offsets of the source store.
    pub source_offsets: Vec<u32>,
    /// The point offsets of the target input and output.
    pub target_offsets: Vec<u32>,
    /// The position of every strength (charge or moment component) in the source store.
    pub charge_slots: Vec<u32>,
}

/// A grouped view of the plan with m columns per box (Phase 6 T5, C6.3): box b's vector v
/// is column b m + v of the level's store (CONVENTIONS §3.13, "Several charge vectors"),
/// so row t m + v holds the entries of row t with sources s m + v, and every batch holds
/// the pairs (t m + v, s m + v) of its pairs (t, s), v ascending. Each column so meets its
/// sources in the order of the plan's row, and the device's grouped GEMM, reduction and
/// rotation kernel, which index columns, give vector v the one-vector chain. With m = 1 a
/// copy of the plan's arrays.
#[derive(Clone, Debug)]
pub(super) struct Columns<G> {
    pub(super) row_offsets: Vec<u32>,
    pub(super) sources: Vec<u32>,
    pub(super) groups: Vec<G>,
    pub(super) batch_offsets: Vec<u32>,
    pub(super) batch_targets: Vec<u32>,
    pub(super) batch_sources: Vec<u32>,
}

impl<G: Copy + Into<usize>> Columns<G> {
    /// The columns of the grouped view of the plan `view` for `m` vectors.
    fn new(view: &GroupedCsr<G>, m: usize) -> Self {
        Self::of(&grouped_arrays(view), m)
    }

    /// The columns of the grouped arrays `view` for `m` vectors.
    pub(super) fn of(view: &GroupedArrays<'_, G>, m: usize) -> Self {
        let m32 = u32::try_from(m).expect("the charge vectors fit in u32");
        let column = |box_index: u32, v: u32| -> u32 {
            box_index
                .checked_mul(m32)
                .and_then(|c| c.checked_add(v))
                .expect("a column index fits in u32")
        };
        let nrows = view.row_offsets.len() - 1;
        let mut row_offsets = Vec::with_capacity(m * nrows + 1);
        let (mut sources, mut groups) = (Vec::new(), Vec::new());
        row_offsets.push(0u32);
        for t in 0..nrows {
            let row = view.row_offsets[t] as usize..view.row_offsets[t + 1] as usize;
            for v in 0..m32 {
                sources.extend(view.sources[row.clone()].iter().map(|&s| column(s, v)));
                groups.extend_from_slice(&view.groups[row.clone()]);
                row_offsets
                    .push(u32::try_from(sources.len()).expect("the pairs of m vectors fit in u32"));
            }
        }
        let batch_offsets = view.batch_offsets.iter().map(|&o| o * m32).collect();
        let (mut batch_targets, mut batch_sources) = (Vec::new(), Vec::new());
        for (&t, &s) in view.batch_targets.iter().zip(view.batch_sources) {
            for v in 0..m32 {
                batch_targets.push(column(t, v));
                batch_sources.push(column(s, v));
            }
        }
        Self {
            row_offsets,
            sources,
            groups,
            batch_offsets,
            batch_targets,
            batch_sources,
        }
    }

    /// The arrays, borrowed, as `tetraleaf-kernels` takes them.
    pub(super) fn arrays(&self) -> GroupedArrays<'_, G> {
        GroupedArrays {
            row_offsets: &self.row_offsets,
            sources: &self.sources,
            groups: &self.groups,
            batch_offsets: &self.batch_offsets,
            batch_targets: &self.batch_targets,
            batch_sources: &self.batch_sources,
        }
    }

    /// The bytes of the view on the device: seven index buffers.
    pub(super) fn bytes(&self) -> u64 {
        let len = self.sources.len();
        Device::buffer_bytes::<u32>(self.row_offsets.len())
            + Device::buffer_bytes::<u32>(self.batch_offsets.len())
            + 5 * Device::buffer_bytes::<u32>(len)
    }
}

/// The grouped views of one level with m columns per box ([`Columns`]).
#[derive(Clone, Debug)]
pub(super) struct LevelColumns {
    pub(super) m2m_local: Columns<u8>,
    pub(super) m2m_global: Columns<u8>,
    pub(super) l2l: Columns<u8>,
    pub(super) v: Columns<u16>,
}

/// The grouped views of every level of `plan` with `m` columns per box, and the columns
/// of every level (m per box): what the device's grouped translations and rotation M2L
/// run on (Phase 6 T5).
#[derive(Clone, Debug)]
pub(super) struct ColumnViews {
    pub(super) levels: Vec<LevelColumns>,
    columns: Vec<usize>,
}

impl ColumnViews {
    pub(super) fn new(plan: &Plan, m: usize) -> Self {
        let index = plan.index();
        Self {
            levels: plan
                .levels()
                .iter()
                .map(|lists| LevelColumns {
                    m2m_local: Columns::new(lists.m2m_local(), m),
                    m2m_global: Columns::new(lists.m2m_global(), m),
                    l2l: Columns::new(lists.l2l(), m),
                    v: Columns::new(lists.v(), m),
                })
                .collect(),
            columns: (0..plan.nlevels()).map(|l| m * index.len(l)).collect(),
        }
    }

    /// The columns of `level`, zero for a level outside the tree.
    pub(super) fn bound(&self, level: Option<usize>) -> usize {
        level
            .and_then(|l| self.columns.get(l))
            .copied()
            .unwrap_or(0)
    }

    /// The columns of the octant view of the grouped call (`kind`, `pass`) on `level`.
    pub(super) fn octants(
        &self,
        kind: OperatorKind,
        pass: Option<UpwardPass>,
        level: usize,
    ) -> &Columns<u8> {
        let lists = &self.levels[level];
        match (kind, pass) {
            (OperatorKind::M2m, Some(UpwardPass::Local)) => &lists.m2m_local,
            (OperatorKind::M2m, _) => &lists.m2m_global,
            _ => &lists.l2l,
        }
    }

    /// The batch offsets of the grouped call (`kind`, `pass`) on `level`, in columns.
    pub(super) fn batch_offsets(&self, (kind, pass, level): CallId) -> &[u32] {
        match kind {
            OperatorKind::M2l => &self.levels[level].v.batch_offsets,
            _ => &self.octants(kind, pass, level).batch_offsets,
        }
    }

    /// The rows of the grouped call (`kind`, `pass`) on `level`, in columns.
    pub(super) fn rows(&self, (kind, pass, level): CallId) -> usize {
        match kind {
            OperatorKind::M2l => self.levels[level].v.row_offsets.len() - 1,
            _ => self.octants(kind, pass, level).row_offsets.len() - 1,
        }
    }
}
