//! The exponential M2L's level-call lists on the device (Helmholtz CH7.5d2; the module
//! documentation of [`super`], "The exponential M2L on the device"): a level's V view of its
//! local window cut into chunks of whole parents, each chunk CH7.5d1's lists
//! (`tetraleaf_kernels::plane_wave::PlaneWaveLists`) in the order of the host's level call
//! (`operator_plane_wave.rs`' `PlaneBuffer::chunk`; each parent through `driver::plane`'s
//! `parent_frames`, the host's slot table and parent call, Helmholtz CHA.6b).

use core::ops::Range;

use tetraleaf_kernels::helmholtz_plane_wave::{
    HelmholtzPlaneWaveArrays, HelmholtzPlaneWaveLayout, HelmholtzPlaneWaveNode,
    HelmholtzPlaneWavePlan, HelmholtzPlaneWaveScratch, HelmholtzPlaneWaveTables,
    helmholtz_plane_wave_max_degree,
};
use tetraleaf_kernels::plane_wave::{NO_BLOCK, PlaneWaveLists};
use tetraleaf_octree::{MortonKey, morton};
use tetraleaf_plan::operator::FmmSizes;
use tetraleaf_tables::helmholtz::plane_wave::merge::MergeLevel;
use tetraleaf_tables::plane_wave::{CHILDREN, Direction, MergeGeometry};

use super::{ATTACHED, GroupedHost, HelmholtzDevice, HelmholtzDriver, Stores};
use crate::device::{DataKind, DeviceScalar};
use crate::driver::plane::{self, Part, PlaneKernel, PlaneLevel, Slots};
use crate::fmm::{FmmError, OperatorKind, Placement};

/// No source in a slot, or no position.
const NONE: u32 = u32::MAX;

/// The lists of one chunk, owned: CH7.5d1's arrays.
#[derive(Debug, Default, Clone, PartialEq, Eq)]
pub(super) struct Lists {
    sources: Vec<u32>,
    merge_offsets: Vec<u32>,
    merge_entries: Vec<u32>,
    gather_shifts: Vec<u32>,
    gather_offsets: Vec<u32>,
    gather_entries: Vec<u32>,
    locals: Vec<u32>,
    incoming: Vec<u32>,
}

impl Lists {
    /// The kernels' view of the lists.
    pub(super) fn view(&self) -> PlaneWaveLists<'_> {
        PlaneWaveLists {
            sources: &self.sources,
            merge_offsets: &self.merge_offsets,
            merge_entries: &self.merge_entries,
            gather_shifts: &self.gather_shifts,
            gather_offsets: &self.gather_offsets,
            gather_entries: &self.gather_entries,
            locals: &self.locals,
            incoming: &self.incoming,
        }
    }

    /// The local items (computed children with an incoming block, over the vectors).
    #[cfg(test)]
    fn locals(&self) -> &[u32] {
        &self.locals
    }
}

/// The window of a level as the traversal reads it (`driver::plane::PlaneLevel`; Helmholtz
/// CHA.6b): box t of the level (from 0) at its Morton key, its row the view's row t − `start`.
struct Window<'a> {
    /// The window's rows (row r box `start + r`).
    v: &'a GroupedHost,
    /// The window's first box.
    start: usize,
    /// The keys of the window's boxes.
    keys: Vec<MortonKey>,
}

impl<'a> Window<'a> {
    /// The window `window` of `level`, whose boxes lie at `boxes` (index coordinates), its rows
    /// `v`'s.
    fn new(v: &'a GroupedHost, boxes: &[[u32; 3]], window: &Range<usize>, level: usize) -> Self {
        let keys = boxes[window.clone()]
            .iter()
            .map(|c| morton::from_index_and_level(c.map(|x| x as usize), level))
            .collect();
        Self {
            v,
            start: window.start,
            keys,
        }
    }

    /// The runs of boxes with one parent, in the window's order, as the host's level call
    /// groups them (`plane::parent_end`).
    fn parents(&self) -> Vec<Range<usize>> {
        let end = self.start + self.keys.len();
        let mut out = Vec::new();
        let mut t = self.start;
        while t < end {
            let next = plane::parent_end(self, t, end);
            out.push(t..next);
            t = next;
        }
        out
    }
}

impl PlaneLevel for Window<'_> {
    type Offset = u32;

    fn key(&self, t: usize) -> MortonKey {
        self.keys[t - self.start]
    }

    fn row(&self, t: usize) -> (&[u32], &[u32]) {
        row(self.v, t - self.start)
    }
}

/// Row `r` of `v`: its sources (boxes of the level from 0) and V offset indices.
fn row(v: &GroupedHost, r: usize) -> (&[u32], &[u32]) {
    let range = v.row_offsets[r] as usize..v.row_offsets[r + 1] as usize;
    (&v.sources[range.clone()], &v.groups[range])
}

/// The working blocks (of 2W values) a parent (the run `parent` of `window`'s boxes) adds to a
/// chunk besides its new sources' waves, at most: per direction the geometry's accumulators whose
/// mask meets its computed children, and six incoming blocks per computed child.
fn parent_blocks(window: &Window<'_>, parent: &Range<usize>, geometry: &MergeGeometry) -> usize {
    let mut computed = 0u8;
    for t in parent.clone() {
        if !window.row(t).0.is_empty() {
            computed |= 1 << morton::child_index(window.key(t));
        }
    }
    let accumulators: usize = Direction::ALL
        .into_iter()
        .map(|d| {
            geometry
                .accumulators(d)
                .iter()
                .filter(|a| a.mask & computed != 0)
                .count()
        })
        .sum();
    accumulators + 6 * computed.count_ones() as usize
}

/// The level's lists in chunks of whole parents (module documentation): the parents in the
/// window's order while their working blocks, times `vectors`, fit `capacity` blocks of 2W values
/// (one parent always does): six wave blocks per distinct source of their computed children, and
/// each parent's accumulators and incoming blocks ([`parent_blocks`]), so that the waves, the
/// accumulators and the incoming blocks of a chunk together stay within the bound. `v` is the
/// level's V view of its window (row r box `window.start + r`), `boxes` the boxes of `level`. Per
/// chunk and vector v in turn: source box b is multipole column b m + v, target t local column
/// (t − window.start) m + v.
pub(super) fn chunks<T: DeviceScalar>(
    v: &GroupedHost,
    (boxes, level): (&[[u32; 3]], usize),
    window: &Range<usize>,
    (merge, geometry): (&MergeLevel<T>, &MergeGeometry),
    vectors: usize,
    capacity: usize,
) -> Vec<Lists> {
    // The device kernels read full waves; the builder halves none under a device backend
    // (Helmholtz CH2.1d3d).
    assert!(
        !merge.tables().is_halved(),
        "level {level}: halved waves on the device"
    );
    let window = Window::new(v, boxes, window, level);
    let parents = window.parents();
    let mut position = vec![NONE; boxes.len()];
    let mut out = Vec::new();
    let mut start = 0;
    while start < parents.len() {
        // The chunk's parents: whole parents while their blocks fit.
        let (mut count, mut blocks) = (0usize, 0usize);
        let mut end = start;
        let mut read = Vec::new();
        while end < parents.len() {
            let before = read.len();
            for t in parents[end].clone() {
                for &s in window.row(t).0 {
                    if position[s as usize] == NONE {
                        position[s as usize] = 0;
                        read.push(s);
                    }
                }
            }
            let added = read.len() - before;
            let more = 6 * added + parent_blocks(&window, &parents[end], geometry);
            if end > start && (blocks + more).saturating_mul(vectors) > capacity {
                for &s in &read[before..] {
                    position[s as usize] = NONE;
                }
                read.truncate(before);
                break;
            }
            count += added;
            blocks += more;
            end += 1;
        }
        for &s in &read {
            position[s as usize] = NONE;
        }
        if count > 0 {
            out.push(chunk_lists(
                &window,
                &parents[start..end],
                (merge, geometry),
                vectors,
                &mut position,
            ));
        }
        start = end;
    }
    out
}

/// The list kernel of one vector of a chunk: the traversal's calls (`driver::plane::parent_frames`)
/// written as CH7.5d1's lists, the sources at `base` plus their `position` in the chunk.
struct ListKernel<'a, T: DeviceScalar> {
    /// The level's waves tables (the source shifts' indices).
    merge: &'a MergeLevel<T>,
    /// The accumulators per direction.
    geometry: &'a MergeGeometry,
    /// Each source box's position among the vector's sources of the chunk.
    position: &'a [u32],
    /// The first source of the vector in the chunk's list.
    base: u32,
}

/// The lists being written and one parent's state: its slots, each accumulator's merge list of
/// the current direction, each child's incoming block per direction.
struct ListState {
    /// The traversal's slots.
    slots: Slots,
    /// The chunk's lists so far.
    lists: Lists,
    /// Each accumulator's merge list of the current direction (present ones only).
    index: Vec<u32>,
    /// Each child's incoming block per direction of the current parent, or `NO_BLOCK`.
    incoming: [[u32; 6]; CHILDREN],
}

impl<T: DeviceScalar> PlaneKernel<()> for ListKernel<'_, T> {
    type Scratch = ListState;
    type Plane = ListState;
    type Mark = ();

    fn plane<'s>(&self, scratch: &'s mut ListState) -> &'s mut ListState {
        scratch
    }

    fn slots(plane: &mut ListState) -> &mut Slots {
        &mut plane.slots
    }

    fn geometry(&self) -> &MergeGeometry {
        self.geometry
    }

    fn frame(&self) -> usize {
        0
    }

    /// The entry (wave block 6 i + d of the source at chunk position i, its source shift).
    fn merge_source(
        &self,
        (direction, _): (Direction, usize),
        _: (usize, bool),
        (slot, source): (u8, u32),
        s: &mut ListState,
    ) {
        let i = self.base + self.position[source as usize];
        let shift = self
            .merge
            .source_shift_index(direction, slot as usize)
            .expect("a slot of an accumulator has a shift");
        s.lists
            .merge_entries
            .extend([6 * i + direction.index() as u32, shift as u32]);
    }

    fn merge_end(&self, _: Direction, a: usize, s: &mut ListState) {
        s.index[a] = s.lists.merge_offsets.len() as u32 - 1;
        let entries = s.lists.merge_entries.len() as u32 / 2;
        s.lists.merge_offsets.push(entries);
    }

    fn gather_accumulator(&self, _: (usize, usize), (a, _): (usize, bool), s: &mut ListState) {
        s.lists.gather_entries.push(s.index[a]);
    }

    /// Child `o`'s incoming block of the direction: its child shift 8 d + o.
    fn gather_end(&self, (direction, _): (Direction, usize), o: usize, s: &mut ListState) {
        let d = direction.index();
        s.incoming[o][d] = s.lists.gather_shifts.len() as u32;
        s.lists.gather_shifts.push((8 * d + o) as u32);
        let entries = s.lists.gather_entries.len() as u32;
        s.lists.gather_offsets.push(entries);
    }

    fn convert(&self, _: usize, _: [bool; 2], _: &mut [()], _: &mut ListState) {}

    fn mark(&self) {}

    fn split(&self, _: Part, _: (), _: &mut ListState) {}
}

/// The lists of the parents `parents` (runs of `window`'s boxes), every vector in turn (module
/// documentation): per vector the chunk's sources in their order of first reading (the host's),
/// then each parent's traversal (`plane::parent_frames`) and its local items. `position` is all
/// [`NONE`] on entry and on return.
fn chunk_lists<T: DeviceScalar>(
    window: &Window<'_>,
    parents: &[Range<usize>],
    (merge, geometry): (&MergeLevel<T>, &MergeGeometry),
    vectors: usize,
    position: &mut [u32],
) -> Lists {
    let mut state = ListState {
        slots: Slots::new(geometry.max_accumulators()),
        lists: Lists {
            merge_offsets: vec![0],
            gather_offsets: vec![0],
            ..Lists::default()
        },
        index: vec![NONE; geometry.max_accumulators()],
        incoming: [[NO_BLOCK; 6]; CHILDREN],
    };
    for vector in 0..vectors {
        let column = |b: usize| u32::try_from(b * vectors + vector).expect("a column fits in u32");
        // The chunk's sources in their order of first reading (the host's).
        let first = state.lists.sources.len();
        let mut read = Vec::new();
        for parent in parents {
            for t in parent.clone() {
                for &s in window.row(t).0 {
                    if position[s as usize] == NONE {
                        position[s as usize] = (state.lists.sources.len() - first) as u32;
                        state.lists.sources.push(column(s as usize));
                        read.push(s);
                    }
                }
            }
        }
        let kernel = ListKernel {
            merge,
            geometry,
            position,
            base: u32::try_from(first).expect("a source fits in u32"),
        };
        for parent in parents {
            state.incoming = [[NO_BLOCK; 6]; CHILDREN];
            let (boxes, computed) =
                plane::parent_frames(window, &kernel, parent.clone(), &mut state);
            for (o, &t) in boxes.iter().enumerate() {
                if computed & (1 << o) != 0 && state.incoming[o].iter().any(|&g| g != NO_BLOCK) {
                    state.lists.locals.push(column(t - window.start));
                    let incoming = state.incoming[o];
                    state.lists.incoming.extend(incoming);
                }
            }
        }
        for s in read {
            position[s as usize] = NONE;
        }
    }
    state.lists
}

/// One level's exponential M2L on the device (Helmholtz CH7.5d2; module documentation, "The
/// exponential M2L on the device"): the level's tables, a plan per chunk of whole parents, the
/// working buffers of the widest chunk.
pub(super) struct PlaneWaveCall<T: DeviceScalar> {
    pub(super) tables: HelmholtzPlaneWaveTables<T>,
    pub(super) plans: Vec<HelmholtzPlaneWavePlan>,
    pub(super) scratch: HelmholtzPlaneWaveScratch<T>,
    pub(super) layout: HelmholtzPlaneWaveLayout,
}

impl<T: DeviceScalar> HelmholtzDevice<T> {
    /// One level's exponential M2L on the device, or `None` where it runs on the host (module
    /// documentation, "The exponential M2L on the device"): M2L on the host, a level whose M2L is
    /// not the waves (`HelmholtzOperator::plane_wave_device_level`), one without a V pair, or one
    /// whose degree is above the kernels' on this device (`helmholtz_plane_wave_max_degree`). `v`
    /// is the level's V view of its local `window`, `boxes` the level's boxes. The level's tables
    /// uploaded once, its lists by chunks of whole parents whose waves, accumulators and incoming
    /// blocks (2W values each) fit the host's waves bound (`HelmholtzOperator::plane_wave_buffer`),
    /// one plan per chunk and the working buffers of the widest.
    pub(super) fn plane_wave_call(
        &mut self,
        level: usize,
        v: &GroupedHost,
        boxes: &[[u32; 3]],
        window: &Range<usize>,
    ) -> Result<Option<PlaneWaveCall<T>>, FmmError> {
        if self.placement(OperatorKind::M2l) != Placement::Device || v.is_empty() {
            return Ok(None);
        }
        let Some((merge, geometry)) = self.host.plane_wave_device_level(level) else {
            return Ok(None);
        };
        let t = merge.tables();
        let p = t.p();
        let info = self.link.device.info().clone();
        if helmholtz_plane_wave_max_degree(&info).is_none_or(|max| p > max) {
            return Ok(None);
        }
        let n = (p + 1) * (p + 1);
        let (planes, vectors) = self.host.multipole_columns();
        assert_eq!(
            self.host.multipole_size(level),
            vectors * planes * n,
            "a level with waves holds its multipoles at the waves' degree"
        );
        assert_eq!(
            self.host.local_size(level),
            vectors * t.local_planes() * n,
            "a level with waves holds its locals at the waves' degree"
        );
        // The bound in blocks of 2W values: the waves, accumulators and incoming blocks of a chunk.
        let block_bytes = t.wave_len() * size_of::<T>();
        let capacity = self
            .host
            .plane_wave_buffer()
            .map_or(usize::MAX, |bytes| bytes / block_bytes);
        let lists = chunks(
            v,
            (boxes, level),
            window,
            (merge, geometry),
            vectors,
            capacity,
        );
        if lists.is_empty() {
            return Ok(None);
        }
        let nodes: Vec<HelmholtzPlaneWaveNode> = t
            .blocks()
            .iter()
            .map(|b| HelmholtzPlaneWaveNode {
                start: b.start,
                len: b.len,
                orders: b.orders,
                mode_start: b.mode_start,
                trig: b.trig,
                factor: b.factor,
            })
            .collect();
        let source_shifts: Vec<T> = (0..merge.source_shift_count())
            .flat_map(|i| merge.source_shift_at(i).iter().copied())
            .collect();
        let child_shifts: Vec<T> = tetraleaf_tables::plane_wave::Direction::ALL
            .into_iter()
            .flat_map(|d| {
                (0..tetraleaf_tables::plane_wave::CHILDREN)
                    .flat_map(move |o| merge.child_shift(d, o).iter().copied())
            })
            .collect();
        let (out_re, out_im) = t.outgoing_factors();
        let (in_re, in_im) = t.incoming_factors();
        let arrays = HelmholtzPlaneWaveArrays {
            p,
            yukawa: t.is_yukawa(),
            nodes: &nodes,
            cos: t.cos_table(),
            sin: t.sin_table(),
            outgoing: [out_re, out_im],
            incoming: [in_re, in_im],
            frames: [t.frame_blocks(1), t.frame_blocks(2)],
            source_shifts: &source_shifts,
            child_shifts: &child_shifts,
        };
        let (sources_bound, locals_bound) = (boxes.len() * vectors, window.len() * vectors);
        let link = &mut self.link;
        let tables = link.build(DataKind::Tables, |d| {
            HelmholtzPlaneWaveTables::upload(d, &arrays)
        })?;
        let mut plans = Vec::with_capacity(lists.len());
        for chunk in &lists {
            plans.push(link.build(DataKind::Indices, |d| {
                HelmholtzPlaneWavePlan::new(
                    d,
                    &chunk.view(),
                    &tables,
                    planes,
                    sources_bound,
                    locals_bound,
                )
            })?);
        }
        let block_len = tables.block_len();
        let scratch = link.build(DataKind::Output, |d| {
            HelmholtzPlaneWaveScratch::covering(d, &plans, block_len)
        })?;
        Ok(Some(PlaneWaveCall {
            tables,
            plans,
            scratch,
            layout: HelmholtzPlaneWaveLayout::default_for(&info),
        }))
    }

    /// The device's exponential M2L on `level` (module documentation, "The exponential M2L on the
    /// device") from the level's multipoles into its window's locals, on the device's stores: four
    /// launches per chunk of parents. False, and nothing done, where the level's M2L runs on the
    /// host.
    pub(super) fn plane_wave_on_device(&mut self, level: usize) -> bool {
        let Stores {
            multipoles,
            locals,
            translations,
            ..
        } = self.stores.as_mut().expect(ATTACHED);
        let Some(call) = translations.plane_wave[level].as_mut() else {
            return false;
        };
        let before = self.link.device.counters().launches;
        for plan in &call.plans {
            self.link.run(DataKind::Output, |d| {
                tetraleaf_kernels::helmholtz_plane_wave::m2l(
                    d,
                    call.layout,
                    plan,
                    &call.tables,
                    multipoles.slice(level),
                    locals.slice_mut(level),
                    &mut call.scratch,
                )
            });
        }
        self.plane_wave_launches += self.link.device.counters().launches - before;
        true
    }
}

/// The builder before Helmholtz CHA.6b, verbatim: the oracle of the lists' equality (`main`'s at
/// 0d257dca).
#[cfg(test)]
mod oracle {
    use core::ops::Range;

    use tetraleaf_kernels::plane_wave::NO_BLOCK;
    use tetraleaf_tables::geometry::m2l_offsets;
    use tetraleaf_tables::helmholtz::plane_wave::merge::MergeLevel;
    use tetraleaf_tables::plane_wave::geometry::{child_bits, slot_of};
    use tetraleaf_tables::plane_wave::{CHILDREN, Direction, MergeGeometry, SLOTS};

    use super::{GroupedHost, Lists, NONE};

    /// One parent of the window: its children's window rows by child index.
    #[derive(Debug, Clone, Copy)]
    struct Parent {
        rows: [Option<usize>; CHILDREN],
    }

    /// The child index of a box at `coordinates`: the octant of its parity bits (`child_bits`).
    fn child_of(coordinates: [u32; 3]) -> usize {
        let bits = coordinates.map(|c| i64::from(c % 2));
        (0..CHILDREN)
            .find(|&o| child_bits(o) == bits)
            .expect("every parity is a child's")
    }

    /// The parents of the window `window` of a level whose boxes lie at `boxes` (index
    /// coordinates, the level's box order): runs of consecutive boxes with one parent, as the host's
    /// level call groups them.
    fn parents(boxes: &[[u32; 3]], window: &Range<usize>) -> Vec<Parent> {
        let mut out: Vec<Parent> = Vec::new();
        let mut last = None;
        for t in window.clone() {
            let parent = boxes[t].map(|c| c / 2);
            if last != Some(parent) {
                out.push(Parent {
                    rows: [None; CHILDREN],
                });
                last = Some(parent);
            }
            let run = out.last_mut().expect("a parent started");
            let o = child_of(boxes[t]);
            assert!(
                run.rows[o].is_none(),
                "two boxes of one parent share a child"
            );
            run.rows[o] = Some(t - window.start);
        }
        out
    }

    /// Row `r` of `v`: its sources (boxes of the level from 0) and V offset indices.
    fn row(v: &GroupedHost, r: usize) -> (&[u32], &[u32]) {
        let range = v.row_offsets[r] as usize..v.row_offsets[r + 1] as usize;
        (&v.sources[range.clone()], &v.groups[range])
    }

    /// The working blocks (of 2W values) a parent adds to a chunk besides its new sources' waves, at
    /// most: per direction the geometry's accumulators whose mask meets its computed children, and six
    /// incoming blocks per computed child.
    fn parent_blocks(v: &GroupedHost, parent: &Parent, geometry: &MergeGeometry) -> usize {
        let mut computed = 0u8;
        for (o, r) in parent.rows.iter().enumerate() {
            if r.is_some_and(|r| !row(v, r).0.is_empty()) {
                computed |= 1 << o;
            }
        }
        let accumulators: usize = Direction::ALL
            .into_iter()
            .map(|d| {
                geometry
                    .accumulators(d)
                    .iter()
                    .filter(|a| a.mask & computed != 0)
                    .count()
            })
            .sum();
        accumulators + 6 * computed.count_ones() as usize
    }

    /// The level's lists in chunks of whole parents (module documentation): the parents in the
    /// window's order while their working blocks, times `vectors`, fit `capacity` blocks of 2W values
    /// (one parent always does): six wave blocks per distinct source of their computed children, and
    /// each parent's accumulators and incoming blocks ([`parent_blocks`]), so that the waves, the
    /// accumulators and the incoming blocks of a chunk together stay within the bound. `v` is the
    /// level's V view of its window (row r box `window.start + r`), `boxes` the level's boxes. Per
    /// chunk and vector v in turn: source box b is multipole column b m + v, target t local column
    /// (t − window.start) m + v.
    pub(super) fn chunks(
        v: &GroupedHost,
        boxes: &[[u32; 3]],
        window: &Range<usize>,
        (merge, geometry): (&MergeLevel<f64>, &MergeGeometry),
        vectors: usize,
        capacity: usize,
    ) -> Vec<Lists> {
        let parents = parents(boxes, window);
        let mut position = vec![NONE; boxes.len()];
        let mut out = Vec::new();
        let mut start = 0;
        while start < parents.len() {
            // The chunk's parents: whole parents while their blocks fit.
            let (mut count, mut blocks) = (0usize, 0usize);
            let mut end = start;
            let mut read = Vec::new();
            while end < parents.len() {
                let before = read.len();
                for r in parents[end].rows.iter().flatten().copied() {
                    for &s in row(v, r).0 {
                        if position[s as usize] == NONE {
                            position[s as usize] = 0;
                            read.push(s);
                        }
                    }
                }
                let added = read.len() - before;
                let more = 6 * added + parent_blocks(v, &parents[end], geometry);
                if end > start && (blocks + more).saturating_mul(vectors) > capacity {
                    for &s in &read[before..] {
                        position[s as usize] = NONE;
                    }
                    read.truncate(before);
                    break;
                }
                count += added;
                blocks += more;
                end += 1;
            }
            for &s in &read {
                position[s as usize] = NONE;
            }
            if count > 0 {
                out.push(chunk_lists(
                    v,
                    &parents[start..end],
                    (merge, geometry),
                    vectors,
                    &mut position,
                ));
            }
            start = end;
        }
        out
    }

    /// The lists of the parents `parents`, every vector in turn (module documentation); `position`
    /// is all [`NONE`] on entry and on return.
    fn chunk_lists(
        v: &GroupedHost,
        parents: &[Parent],
        (merge, geometry): (&MergeLevel<f64>, &MergeGeometry),
        vectors: usize,
        position: &mut [u32],
    ) -> Lists {
        let offsets = m2l_offsets();
        let mut lists = Lists {
            merge_offsets: vec![0],
            gather_offsets: vec![0],
            ..Lists::default()
        };
        for vector in 0..vectors {
            let column =
                |b: usize| u32::try_from(b * vectors + vector).expect("a column fits in u32");
            // The chunk's sources in their order of first reading (the host's).
            let first = lists.sources.len();
            let mut read = Vec::new();
            for parent in parents {
                for r in parent.rows.iter().flatten().copied() {
                    for &s in row(v, r).0 {
                        if position[s as usize] == NONE {
                            position[s as usize] = (lists.sources.len() - first) as u32;
                            lists.sources.push(column(s as usize));
                            read.push(s);
                        }
                    }
                }
            }
            let base = u32::try_from(first).expect("a source fits in u32");
            for parent in parents {
                let mut computed = 0u8;
                let mut slots = [NONE; SLOTS];
                for (o, r) in parent.rows.iter().enumerate() {
                    let Some(r) = *r else { continue };
                    let (sources, groups) = row(v, r);
                    if sources.is_empty() {
                        continue;
                    }
                    computed |= 1 << o;
                    for (&s, &d) in sources.iter().zip(groups) {
                        let slot = slot_of(o, offsets[d as usize])
                            .expect("a V pair lies in the parent's slots");
                        slots[slot] = base + position[s as usize];
                    }
                }
                if computed == 0 {
                    continue;
                }
                let mut incoming = [[NO_BLOCK; 6]; CHILDREN];
                for (d, direction) in Direction::ALL.into_iter().enumerate() {
                    let accumulators = geometry.accumulators(direction);
                    let mut index = vec![None; accumulators.len()];
                    for (a, accumulator) in accumulators.iter().enumerate() {
                        if accumulator.mask & computed == 0 {
                            continue;
                        }
                        let start = lists.merge_entries.len();
                        for &slot in &accumulator.slots {
                            let i = slots[slot as usize];
                            if i == NONE {
                                continue;
                            }
                            let shift = merge
                                .source_shift_index(direction, slot as usize)
                                .expect("a slot of an accumulator has a shift");
                            lists.merge_entries.extend([6 * i + d as u32, shift as u32]);
                        }
                        if lists.merge_entries.len() > start {
                            index[a] = Some(lists.merge_offsets.len() as u32 - 1);
                            lists
                                .merge_offsets
                                .push(lists.merge_entries.len() as u32 / 2);
                        }
                    }
                    for (o, block) in incoming.iter_mut().enumerate() {
                        if computed & (1 << o) == 0 {
                            continue;
                        }
                        let start = lists.gather_entries.len();
                        for (a, accumulator) in accumulators.iter().enumerate() {
                            if let (Some(i), true) = (index[a], accumulator.mask & (1 << o) != 0) {
                                lists.gather_entries.push(i);
                            }
                        }
                        if lists.gather_entries.len() > start {
                            block[d] = lists.gather_shifts.len() as u32;
                            lists.gather_shifts.push((8 * d + o) as u32);
                            lists.gather_offsets.push(lists.gather_entries.len() as u32);
                        }
                    }
                }
                for (o, r) in parent.rows.iter().enumerate() {
                    let Some(r) = *r else { continue };
                    if computed & (1 << o) != 0 && incoming[o].iter().any(|&g| g != NO_BLOCK) {
                        lists.locals.push(column(r));
                        lists.incoming.extend(incoming[o]);
                    }
                }
            }
            for s in read {
                position[s as usize] = NONE;
            }
        }
        lists
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use tetraleaf_math::Complex;
    use tetraleaf_tables::geometry::m2l_offset_index;
    use tetraleaf_tables::helmholtz::plane_wave::Precision;
    use tetraleaf_tables::plane_wave::geometry::child_bits;

    /// A full region of `side`³ boxes (`side` even) in z-order within parents, as a level's box
    /// order holds siblings together: the boxes, and the V view of every box.
    fn region(side: u32) -> (Vec<[u32; 3]>, GroupedHost) {
        let mut boxes = Vec::new();
        let parents = side / 2;
        for p in 0..parents * parents * parents {
            let pc = [
                p / (parents * parents),
                (p / parents) % parents,
                p % parents,
            ];
            for o in 0..CHILDREN {
                let b = child_bits(o);
                boxes.push(core::array::from_fn(|i| 2 * pc[i] + b[i] as u32));
            }
        }
        let mut row_offsets = vec![0u32];
        let (mut sources, mut groups) = (Vec::new(), Vec::new());
        for t in &boxes {
            for (s, c) in boxes.iter().enumerate() {
                let d: [i64; 3] = core::array::from_fn(|i| i64::from(t[i]) - i64::from(c[i]));
                let colleague = (0..3).all(|i| (t[i] / 2).abs_diff(c[i] / 2) <= 1);
                if colleague && d.iter().any(|x| x.abs() >= 2) {
                    sources.push(s as u32);
                    groups.push(m2l_offset_index(d).expect("a V offset") as u32);
                }
            }
            row_offsets.push(sources.len() as u32);
        }
        let host = GroupedHost {
            row_offsets,
            sources,
            groups,
            batch_offsets: Vec::new(),
            batch_targets: Vec::new(),
            batch_sources: Vec::new(),
        };
        (boxes, host)
    }

    fn level() -> (MergeLevel<f64>, MergeGeometry) {
        let geometry = MergeGeometry::new();
        let merge = MergeLevel::new(Complex::new(1.5, 0.0), 3, Precision::Iprec2, &geometry)
            .expect("κ lies in the tables");
        (merge, geometry)
    }

    #[test]
    fn the_chunks_hold_whole_parents_and_every_target() {
        let (boxes, v) = region(4);
        let (merge, geometry) = level();
        let window = 0..boxes.len();
        for vectors in [1, 3] {
            let whole = chunks(
                &v,
                (&boxes, 2),
                &window,
                (&merge, &geometry),
                vectors,
                usize::MAX,
            );
            assert_eq!(whole.len(), 1, "one chunk without a bound");
            let floor = chunks(&v, (&boxes, 2), &window, (&merge, &geometry), vectors, 0);
            assert_eq!(floor.len(), 8, "one parent per chunk at the floor");
            let mut targets: Vec<u32> = floor.iter().flat_map(|l| l.locals().to_vec()).collect();
            targets.sort_unstable();
            let mut all = whole[0].locals().to_vec();
            all.sort_unstable();
            assert_eq!(targets, all, "the floor's chunks cover the targets once");
            assert_eq!(all.len(), boxes.len() * vectors, "every box, every vector");
        }
    }

    #[test]
    fn a_window_is_rebased() {
        let (boxes, v) = region(4);
        let (merge, geometry) = level();
        // The second half of the boxes as the window, its rows the view's second half re-based.
        let window = 32..64;
        let offset = v.row_offsets[32];
        let rows = GroupedHost {
            row_offsets: v.row_offsets[32..=64].iter().map(|o| o - offset).collect(),
            sources: v.sources[offset as usize..].to_vec(),
            groups: v.groups[offset as usize..].to_vec(),
            batch_offsets: Vec::new(),
            batch_targets: Vec::new(),
            batch_sources: Vec::new(),
        };
        let lists = chunks(
            &rows,
            (&boxes, 2),
            &window,
            (&merge, &geometry),
            1,
            usize::MAX,
        );
        assert_eq!(lists.len(), 1);
        let mut locals = lists[0].locals().to_vec();
        locals.sort_unstable();
        assert_eq!(
            locals,
            (0..32).collect::<Vec<u32>>(),
            "local columns from the window's start"
        );
        assert!(
            lists[0].sources.iter().any(|&s| s < 32),
            "sources from box 0 of the level"
        );
    }

    /// The view of `v` re-based to the window `window` (row r box `window.start + r`), with the
    /// boxes `empty` (box indices) given no row.
    fn window_rows(
        v: &GroupedHost,
        window: &Range<usize>,
        empty: impl Fn(usize) -> bool,
    ) -> GroupedHost {
        let mut row_offsets = vec![0u32];
        let (mut sources, mut groups) = (Vec::new(), Vec::new());
        for t in window.clone() {
            if !empty(t) {
                let (s, g) = row(v, t);
                sources.extend_from_slice(s);
                groups.extend_from_slice(g);
            }
            row_offsets.push(sources.len() as u32);
        }
        GroupedHost {
            row_offsets,
            sources,
            groups,
            batch_offsets: Vec::new(),
            batch_targets: Vec::new(),
            batch_sources: Vec::new(),
        }
    }

    /// The lists against the builder before Helmholtz CHA.6b (`oracle`), array for array: full
    /// regions of 4³ and 8³ boxes, windows starting and ending mid-parent, boxes without a row,
    /// one and three vectors, chunks from one parent to unbounded.
    #[test]
    fn the_lists_are_the_builders_before_the_shared_traversal() {
        let (merge, geometry) = level();
        let mut cases = 0;
        for (side, level) in [(4u32, 2usize), (8, 3)] {
            let (boxes, v) = region(side);
            let n = boxes.len();
            let windows = [0..n, 3..n - 5, n / 4 + 1..n / 2 + 3];
            for window in windows {
                for empty in [
                    |_: usize| false,
                    |t: usize| t % 5 == 2 || t.is_multiple_of(11),
                ] {
                    let rows = window_rows(&v, &window, empty);
                    for vectors in [1, 3] {
                        for capacity in [0, 400, 3_000, usize::MAX] {
                            let ours = chunks(
                                &rows,
                                (&boxes, level),
                                &window,
                                (&merge, &geometry),
                                vectors,
                                capacity,
                            );
                            let before = oracle::chunks(
                                &rows,
                                &boxes,
                                &window,
                                (&merge, &geometry),
                                vectors,
                                capacity,
                            );
                            assert!(!before.is_empty());
                            assert_eq!(
                                ours, before,
                                "side {side}, window {window:?}, vectors {vectors}, capacity {capacity}"
                            );
                            cases += 1;
                        }
                    }
                }
            }
        }
        assert_eq!(cases, 2 * 3 * 2 * 2 * 4);
    }
}
