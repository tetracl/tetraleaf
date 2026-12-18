//! The plan's views as the device takes them (Helmholtz CH7.2c, CH7.3d, CH7.1b): the arrays copied
//! from the plan at build, and their upload.

use std::ops::Range;

use tetraleaf_kernels::view::{
    BoxCoordinates, GroupedArrays, IndexView, LeafCoordinates, PointOffsets,
};
use tetraleaf_kernels::{KernelError, Precision, SourceKind};
use tetraleaf_octree::morton;
use tetraleaf_plan::lists::{Csr, GroupedCsr};
use tetraleaf_plan::plan::Plan;

use crate::fmm::FmmError;
use crate::operator::SourceType;

use super::HelmholtzDevice;

/// A CSR's row offsets and entries, as the device uploads them.
pub(super) type CsrArrays = (Vec<u32>, Vec<u32>);

/// The arrays of `csr`.
pub(super) fn csr_arrays(csr: &Csr) -> CsrArrays {
    (csr.row_offsets().to_vec(), csr.entries().to_vec())
}

/// The rows `window` of `csr`, re-based so that row r is row `window.start + r`; every other
/// row is empty (the X lists outside the local window, `Plan::local_window`).
pub(super) fn window_rows(csr: &Csr, window: &Range<usize>) -> CsrArrays {
    let offsets = csr.row_offsets();
    let (first, last) = (offsets[window.start], offsets[window.end]);
    assert!(
        first == 0 && last as usize == csr.len(),
        "the X lists outside the level's local window are empty"
    );
    (
        offsets[window.start..=window.end].to_vec(),
        csr.entries().to_vec(),
    )
}

/// A grouped view's arrays (`tetraleaf_plan::lists::GroupedCsr`: the children of an upward
/// pass, the parents of L2L, the V lists), as the device uploads them (Helmholtz CH7.1b).
pub(crate) struct GroupedHost {
    pub(super) row_offsets: Vec<u32>,
    pub(super) sources: Vec<u32>,
    pub(super) groups: Vec<u32>,
    pub(super) batch_offsets: Vec<u32>,
    pub(super) batch_targets: Vec<u32>,
    pub(super) batch_sources: Vec<u32>,
}

impl GroupedHost {
    /// The arrays of `csr`, its groups widened.
    pub(super) fn of<G: Copy + Into<usize>>(csr: &GroupedCsr<G>) -> Self {
        let widen = |g: &G| u32::try_from((*g).into()).expect("a group fits in u32");
        Self {
            row_offsets: csr.row_offsets().to_vec(),
            sources: csr.sources().to_vec(),
            groups: csr.groups().iter().map(widen).collect(),
            batch_offsets: csr.batch_offsets().to_vec(),
            batch_targets: csr.batch_targets().to_vec(),
            batch_sources: csr.batch_sources().to_vec(),
        }
    }

    /// The rows `window` of `csr`, re-based so that row r is row `window.start + r` (the boxes of
    /// the level's local window, L2L's and M2L's outputs); every other row is empty
    /// (`Plan::local_window`: no ghost holds a local).
    pub(super) fn window<G: Copy + Into<usize>>(
        csr: &GroupedCsr<G>,
        window: &Range<usize>,
    ) -> Self {
        let mut arrays = Self::of(csr);
        let offsets = &arrays.row_offsets;
        assert!(
            offsets[window.start] == 0 && offsets[window.end] as usize == csr.len(),
            "the rows outside the level's local window are empty"
        );
        arrays.row_offsets = offsets[window.start..=window.end].to_vec();
        let start = u32::try_from(window.start).expect("a box index fits in u32");
        for t in &mut arrays.batch_targets {
            *t -= start;
        }
        arrays
    }

    pub(super) fn arrays(&self) -> GroupedArrays<'_, u32> {
        GroupedArrays {
            row_offsets: &self.row_offsets,
            sources: &self.sources,
            groups: &self.groups,
            batch_offsets: &self.batch_offsets,
            batch_targets: &self.batch_targets,
            batch_sources: &self.batch_sources,
        }
    }

    pub(super) fn is_empty(&self) -> bool {
        self.sources.is_empty()
    }

    /// The view's entries whose group `keep` names (Helmholtz CH7.4b: a diagonal level's RCR
    /// pairs), each row's in its order, each kept group's batch whole and every other batch empty.
    pub(super) fn keep_groups(&self, keep: impl Fn(usize) -> bool) -> Self {
        let mut row_offsets = Vec::with_capacity(self.row_offsets.len());
        let (mut sources, mut groups) = (Vec::new(), Vec::new());
        row_offsets.push(0);
        for row in self.row_offsets.windows(2) {
            for e in row[0] as usize..row[1] as usize {
                if keep(self.groups[e] as usize) {
                    sources.push(self.sources[e]);
                    groups.push(self.groups[e]);
                }
            }
            row_offsets.push(u32::try_from(sources.len()).expect("the entries fit in u32"));
        }
        let mut batch_offsets = Vec::with_capacity(self.batch_offsets.len());
        let (mut batch_targets, mut batch_sources) = (Vec::new(), Vec::new());
        batch_offsets.push(0);
        for (g, batch) in self.batch_offsets.windows(2).enumerate() {
            if keep(g) {
                let batch = batch[0] as usize..batch[1] as usize;
                batch_targets.extend_from_slice(&self.batch_targets[batch.clone()]);
                batch_sources.extend_from_slice(&self.batch_sources[batch]);
            }
            batch_offsets.push(u32::try_from(batch_targets.len()).expect("the entries fit in u32"));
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
}

/// The plan's views as the device takes them (Helmholtz CH7.2c, CH7.3d), copied out of the plan
/// before the build borrows the evaluator's operator.
pub(crate) struct PlanArrays {
    /// Per level the near view (P2P).
    pub(super) near: Vec<CsrArrays>,
    /// Per level every box's local leaf (P2M), rows every box of the level.
    pub(super) p2m: Vec<CsrArrays>,
    /// Per level the X lists of the boxes of the local window (P2L), row r box
    /// `windows[level].start + r`.
    pub(super) x: Vec<CsrArrays>,
    /// Per level the W lists of the local leaves (M2P), as boxes of the next finer level.
    pub(super) w: Vec<CsrArrays>,
    /// Per level the box of each local leaf (L2P).
    pub(super) l2p: Vec<CsrArrays>,
    /// Every leaf of the numbering: its level and index on the level.
    pub(super) leaves: Vec<(u32, [u32; 3])>,
    /// Every box of every level: its index on the level.
    pub(super) boxes: Vec<Vec<[u32; 3]>>,
    /// Per level the local window (`Plan::local_window`), the boxes whose locals the
    /// evaluator holds.
    pub(super) windows: Vec<Range<usize>>,
    /// Per level the children of the two upward passes (M2M into the level: local, then
    /// global), rows every box of the level (Helmholtz CH7.1b).
    pub(super) m2m: Vec<[GroupedHost; 2]>,
    /// Per level the parents (L2L into the level), rows the boxes of its local window.
    pub(super) l2l: Vec<GroupedHost>,
    /// Per level the V lists (M2L), rows the boxes of its local window.
    pub(super) v: Vec<GroupedHost>,
}

impl PlanArrays {
    /// The arrays of `plan`.
    pub(crate) fn of(plan: &Plan) -> Self {
        let index = plan.index();
        let levels = plan.levels();
        let windows: Vec<Range<usize>> = (0..levels.len()).map(|l| plan.local_window(l)).collect();
        let decode = |key| {
            let (level, index) = morton::decode(key);
            (level as u32, index.map(|c| c as u32))
        };
        Self {
            near: levels
                .iter()
                .map(|lists| csr_arrays(lists.near()))
                .collect(),
            p2m: levels.iter().map(|lists| csr_arrays(lists.p2m())).collect(),
            x: levels
                .iter()
                .zip(&windows)
                .map(|(lists, window)| window_rows(lists.x(), window))
                .collect(),
            w: levels.iter().map(|lists| csr_arrays(lists.w())).collect(),
            l2p: levels.iter().map(|lists| csr_arrays(lists.l2p())).collect(),
            leaves: index
                .leaves()
                .keys()
                .iter()
                .map(|&key| decode(key))
                .collect(),
            boxes: (0..levels.len())
                .map(|l| index.keys(l).iter().map(|&key| decode(key).1).collect())
                .collect(),
            m2m: levels
                .iter()
                .map(|lists| {
                    [
                        GroupedHost::of(lists.m2m_local()),
                        GroupedHost::of(lists.m2m_global()),
                    ]
                })
                .collect(),
            l2l: levels
                .iter()
                .zip(&windows)
                .map(|(lists, window)| GroupedHost::window(lists.l2l(), window))
                .collect(),
            v: levels
                .iter()
                .zip(&windows)
                .map(|(lists, window)| GroupedHost::window(lists.v(), window))
                .collect(),
            windows,
        }
    }
}

/// CSR point offsets of `counts`, as `u32` (Laplace's `device::point_offsets`).
pub(super) fn point_offsets(counts: &[usize]) -> Result<Vec<u32>, KernelError> {
    let mut offsets = Vec::with_capacity(counts.len() + 1);
    let mut total = 0usize;
    offsets.push(0);
    for &n in counts {
        total += n;
        offsets.push(u32::try_from(total).map_err(|_| KernelError::TooLarge {
            what: "leaf store",
            len: total,
        })?);
    }
    Ok(offsets)
}

/// The strengths of the device's source store for the densities' source type.
pub(super) fn source_kind(sources: SourceType) -> SourceKind {
    match sources {
        SourceType::Charges => SourceKind::Charges,
        SourceType::Dipoles => SourceKind::Dipoles,
        SourceType::ChargesAndDipoles => SourceKind::ChargesAndDipoles,
    }
}

/// The plan's views on the device (Helmholtz CH7.2c, CH7.3d).
pub(super) struct Views {
    /// Per level the near view.
    pub(super) near: Vec<IndexView>,
    /// Per level the P2M view, a row per box of the level.
    pub(super) p2m: Vec<IndexView>,
    /// Per level the P2L view, a row per box of the local window.
    pub(super) x: Vec<IndexView>,
    /// Per level the M2P view, a row per local leaf.
    pub(super) w: Vec<IndexView>,
    /// Per level the L2P view, a row per local leaf.
    pub(super) l2p: Vec<IndexView>,
    /// Every leaf of the numbering.
    pub(super) leaves: LeafCoordinates,
    /// Every box of every level (the frames of P2L and M2P).
    pub(super) boxes: BoxCoordinates,
    /// Per level the first box of the local window, row 0 of the P2L view.
    pub(super) window_starts: Vec<usize>,
    /// The source store's point offsets, every leaf of the numbering.
    pub(super) source_offsets: PointOffsets,
    /// The target stores' point offsets, the local leaves.
    pub(super) target_offsets: PointOffsets,
    /// Per level k̂ = (Re, Im) in f64, the launches' scalars.
    pub(super) k_hat: Vec<[f64; 2]>,
}

impl HelmholtzDevice {
    /// Uploads the plan's views (Helmholtz CH7.2c, CH7.3d) and checks the P2P layout on the device for
    /// the densities' sources (the kernel's own check of the dipole tile's shared memory follows
    /// at each launch).
    pub(super) fn upload_views(
        &mut self,
        views: &PlanArrays,
        source_counts: &[usize],
        target_counts: &[usize],
    ) -> Result<Views, FmmError> {
        let device_error = |error: KernelError| FmmError::Device(error.to_string());
        let layout = self.layout;
        let info = self.link.device.info().clone();
        let kind = source_kind(self.host.densities().sources());
        layout
            .check_sources(&info, Precision::F64, kind)
            .map_err(device_error)?;
        let nleaves = views.leaves.len();
        let nlevels = views.near.len();
        let nboxes = |level: usize| views.boxes.get(level).map_or(0, Vec::len);
        // Each view's entries bounded by what they address: leaves, or the boxes of a level.
        let mut upload = |lists: &[CsrArrays], bound: &dyn Fn(usize) -> usize| {
            let mut uploaded = Vec::with_capacity(lists.len());
            for (level, (offsets, entries)) in lists.iter().enumerate() {
                let columns = bound(level);
                uploaded.push(
                    self.link
                        .build(|d| IndexView::upload(d, offsets, entries, columns))?,
                );
            }
            Ok::<_, FmmError>(uploaded)
        };
        let near = upload(&views.near, &|_| nleaves)?;
        let p2m = upload(&views.p2m, &|_| nleaves)?;
        let x = upload(&views.x, &|_| nleaves)?;
        let w = upload(&views.w, &|level| nboxes(level + 1))?;
        let l2p = upload(&views.l2p, &nboxes)?;
        let sources = point_offsets(source_counts).map_err(device_error)?;
        let targets = point_offsets(target_counts).map_err(device_error)?;
        let tables = self.host.tables();
        let k_hat = (0..nlevels)
            .map(|level| {
                let k = tables.k_hat(level);
                [k.re, k.im]
            })
            .collect();
        Ok(Views {
            near,
            p2m,
            x,
            w,
            l2p,
            leaves: self
                .link
                .build(|d| LeafCoordinates::upload(d, &views.leaves))?,
            boxes: self
                .link
                .build(|d| BoxCoordinates::upload(d, &views.boxes))?,
            window_starts: views.windows.iter().map(|w| w.start).collect(),
            source_offsets: self.link.build(|d| PointOffsets::upload(d, &sources))?,
            target_offsets: self.link.build(|d| PointOffsets::upload(d, &targets))?,
            k_hat,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `GroupedHost::keep_groups` (Helmholtz CH7.4b): each row's kept entries in order, the kept
    /// groups' batches whole (their targets as given, re-based or not) and every other batch empty.
    #[test]
    fn keep_groups_keeps_rows_in_order_and_whole_batches() {
        // Rows 0..3; groups 0..3; entries (row, source, group).
        let v = GroupedHost {
            row_offsets: vec![0, 3, 3, 5],
            sources: vec![7, 8, 9, 7, 9],
            groups: vec![0, 1, 2, 0, 2],
            batch_offsets: vec![0, 2, 3, 5],
            batch_targets: vec![0, 2, 0, 0, 2],
            batch_sources: vec![7, 7, 8, 9, 9],
        };
        let kept = v.keep_groups(|g| g != 1);
        assert_eq!(kept.row_offsets, [0, 2, 2, 4]);
        assert_eq!(kept.sources, [7, 9, 7, 9]);
        assert_eq!(kept.groups, [0, 2, 0, 2]);
        assert_eq!(kept.batch_offsets, [0, 2, 2, 4]);
        assert_eq!(kept.batch_targets, [0, 2, 0, 2]);
        assert_eq!(kept.batch_sources, [7, 7, 9, 9]);
        let none = v.keep_groups(|_| false);
        assert!(
            none.is_empty()
                && none.row_offsets == [0, 0, 0, 0]
                && none.batch_offsets == [0, 0, 0, 0]
        );
        let all = v.keep_groups(|_| true);
        assert_eq!(
            (all.row_offsets, all.sources, all.batch_targets),
            (
                v.row_offsets.clone(),
                v.sources.clone(),
                v.batch_targets.clone()
            )
        );
    }
}
