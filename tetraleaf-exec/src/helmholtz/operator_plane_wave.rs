//! The exponential M2L level call (Helmholtz CH6.1d; CONVENTIONS §3.14, "Merge and shift",
//! and §3.15, "Exponential M2L"), a private part of the [`operator`](super) module: its
//! scratch, its chunks, its arithmetic and its pair body ([module documentation](super#m2l));
//! its traversal is the shared `driver::plane` (Helmholtz CHA.6a).

use std::sync::PoisonError;
use std::time::{Duration, Instant};

use tetraleaf_math::{Complex, Layout};
use tetraleaf_octree::morton;
use tetraleaf_plan::lists::VList;
use tetraleaf_plan::operator::M2l;
use tetraleaf_plan::store::LevelSlice;
use tetraleaf_tables::PlaneWaveTables;
use tetraleaf_tables::helmholtz::plane_wave::merge::{MergeLevel, PlaneWaveM2l, add, shift};
use tetraleaf_tables::helmholtz::plane_wave::pair::shift_add;
use tetraleaf_tables::helmholtz::plane_wave::{PlaneWaveLevel, PlaneWaveLevelScratch, Precision};
use tetraleaf_tables::plane_wave::{CHILDREN, Direction, MergeGeometry, SLOTS};

use super::{HelmholtzOperator, Kernel, PoolParts, Scratch, SimdScalar};
use crate::driver::BoxCall;
use crate::driver::plane::{self, Part, PlaneKernel, Slots};

/// Under [`PlaneWaveSplit::Auto`], the exponential M2L splits merge and shift by child on a
/// chunk whose split by parents makes at most 1 / `PLANE_CHILD_SHARE` as many pieces holding a
/// computed box as the pool has threads (Helmholtz CH6.2f; Laplace's own share is a quarter,
/// Helmholtz CH6.2i, and the two stay apart, the user at CHA.6a, 2026-12-17).
const PLANE_CHILD_SHARE: usize = 2;

/// The exponential M2L's part of one thread's scratch: a box's multipole in a frame and its
/// modes (outgoing); a parent's slots, accumulators and children's incoming waves, a
/// child's sums and local in the frame (merge and shift); and per level with waves the
/// pair translation's scratch (the pair body). Sized at construction for the largest
/// level: 4n + M + S + (a + 16) W values and 216 slots, with n = (p + 1)², M and S the
/// modes and sums, W the reals of one direction's waves and a the most accumulators of a
/// direction; and per level with waves its own (2 + l) n + M + S + 4W, l its local's planes (one
/// on Yukawa).
pub(super) struct PlaneScratch<T> {
    rotated: Vec<T>,
    modes: Vec<T>,
    slots: Slots,
    accs: Vec<T>,
    incoming: Vec<T>,
    sums: Vec<T>,
    frame: Vec<T>,
    pairs: Vec<Option<PlaneWaveLevelScratch<T>>>,
    /// The values of `pairs`.
    pair_values: usize,
    /// This thread's time in merge and shift's parts since the level call last drained it.
    parts: Parts,
}

/// One thread's time in merge and shift's parts ([`PlaneWaveTimes`]'s thread-seconds).
#[derive(Clone, Copy, Debug, Default)]
struct Parts {
    shifts: Duration,
    children: Duration,
    conversions: Duration,
    busy: Duration,
}

impl<T: SimdScalar> PlaneScratch<T> {
    /// The scratch of `m2l`'s levels.
    pub(super) fn new(m2l: &PlaneWaveM2l<T>) -> Self {
        let levels = || {
            (0..m2l.nlevels())
                .filter_map(|l| m2l.level(l))
                .map(MergeLevel::tables)
        };
        let largest = |f: fn(&PlaneWaveLevel<T>) -> usize| levels().map(f).max().unwrap_or(0);
        let n = largest(|t| Layout::new(t.p()).len());
        let w = largest(PlaneWaveLevel::wave_len);
        let a = m2l.geometry().max_accumulators();
        Self {
            rotated: vec![T::zero(); 2 * n],
            modes: vec![T::zero(); largest(PlaneWaveLevel::mode_len)],
            slots: Slots::new(a),
            accs: vec![T::zero(); a * w],
            incoming: vec![T::zero(); 2 * CHILDREN * w],
            sums: vec![T::zero(); largest(PlaneWaveLevel::sum_len)],
            frame: vec![T::zero(); 2 * n],
            pairs: (0..m2l.nlevels())
                .map(|l| m2l.level(l).map(|level| level.tables().scratch()))
                .collect(),
            // `PlaneWaveLevel::scratch`: the frame multipole and local, the modes, the up,
            // down and incoming waves and the factors, the sums.
            pair_values: levels()
                .map(|t| {
                    (2 + t.local_planes()) * Layout::new(t.p()).len()
                        + t.mode_len()
                        + 4 * t.wave_len()
                        + t.sum_len()
                })
                .sum(),
            parts: Parts::default(),
        }
    }

    /// Its bytes: the values, the pair scratch of every level and the slots.
    pub(super) fn bytes(&self) -> usize {
        let values = self.rotated.len()
            + self.modes.len()
            + self.accs.len()
            + self.incoming.len()
            + self.sums.len()
            + self.frame.len()
            + self.pair_values;
        values * size_of::<T>() + self.slots.bytes()
    }
}

/// Per level, the precision and waves per direction of a level with waves left without its
/// tables, having no V pair on any rank (Helmholtz CH8.5); `None` elsewhere.
pub(super) type WavesLeftOut = Vec<Option<(Precision, usize)>>;

impl<T: SimdScalar> Kernel<T> {
    /// The exponential M2L's tables of `level`, or `None` where the level runs another M2L.
    #[inline]
    pub(super) fn plane_wave_level(&self, level: usize) -> Option<&MergeLevel<T>> {
        self.plane_waves.as_ref().and_then(|m2l| m2l.level(level))
    }

    /// The precision and waves per direction of `level` if its M2L is the exponential one but
    /// it took no tables, having no V pair on any rank (Helmholtz CH8.5); `None` elsewhere.
    pub(super) fn wave_left_out(&self, level: usize) -> Option<(Precision, usize)> {
        self.waves_left_out.get(level).copied().flatten()
    }

    /// Whether `level` has no V pair on any rank: its count of distinct V sources, the largest
    /// over the ranks (`HelmholtzOperator::with_diagonal_sources`), is 0, or the plan the level
    /// calls run has none there (`HelmholtzOperator::with_v_free_levels`, Helmholtz CH4.7a).
    /// Without either (an operator the builder did not size from a plan) every level may have V
    /// pairs.
    pub(super) fn v_free(&self, level: usize) -> bool {
        self.diagonal_settings
            .sources
            .as_ref()
            .is_some_and(|sources| sources.get(level) == Some(&0))
            || self
                .v_free_levels
                .as_ref()
                .is_some_and(|levels| levels.get(level) == Some(&true))
    }

    /// The levels with waves of `precisions` (the choice, `level_degrees`') split into those
    /// that take their tables and those left out, the levels without a V pair on any rank
    /// (Helmholtz CH8.5), each of these with its precision and waves per direction (the
    /// quadrature's, as `planned_level_work` counts them). Under the test hook
    /// `m2l_tables_everywhere` no level is left out.
    pub(super) fn split_waves(
        &self,
        k_root: Complex<f64>,
        precisions: Option<&[Option<Precision>]>,
        parts: &PoolParts<'_>,
    ) -> (Option<Vec<Option<Precision>>>, WavesLeftOut) {
        let Some(precisions) = precisions else {
            return (None, Vec::new());
        };
        let leave_out = |l: usize| !self.m2l_tables_everywhere && self.v_free(l);
        let left: Vec<Option<Precision>> = (0..precisions.len())
            .map(|l| precisions[l].filter(|_| leave_out(l)))
            .collect();
        if left.iter().all(Option::is_none) {
            return (Some(precisions.to_vec()), Vec::new());
        }
        let waves = self.wave_counts(k_root, &left, parts);
        let built: Vec<Option<Precision>> = (0..precisions.len())
            .map(|l| precisions[l].filter(|_| !leave_out(l)))
            .collect();
        // Every level with waves left out: nothing to build.
        let built = built.iter().any(Option::is_some).then_some(built);
        let left_out = left
            .iter()
            .zip(waves)
            .map(|(q, waves)| q.map(|q| (q, waves)))
            .collect();
        (built, left_out)
    }

    /// The pair body on a level with waves: each vector's pair translated along the
    /// direction merge and shift gives it (`PlaneWaveTables::pair_direction`, from the
    /// offset index `d` and the target's child index), by `PlaneWaveLevel::m2l`.
    pub(super) fn plane_wave_pair(
        &self,
        merge: &MergeLevel<T>,
        (level, d, child): (usize, usize, usize),
        multipole: &[T],
        local: &mut [T],
        s: &mut Scratch<T>,
    ) {
        let tables = merge.tables();
        // One plane per real charge column on Yukawa (module documentation, "Yukawa").
        let planes = self.multipole_columns().0;
        let n = Layout::new(tables.p()).len();
        let local_len = tables.local_planes() * n;
        let direction = PlaneWaveTables::<T>::pair_direction(d, child);
        let scratch = s
            .plane
            .as_mut()
            .and_then(|plane| plane.pairs[level].as_mut())
            .expect("a level with waves has its pair scratch");
        let multipoles = multipole.chunks_exact(planes * n);
        for (x, y) in multipoles.zip(local.chunks_exact_mut(local_len)) {
            tables.m2l(d, direction, x, planes, y, scratch);
        }
    }
}

/// The fewest boxes the exponential M2L's waves buffer holds on a level (or the level's
/// boxes, if fewer): one parent's 216 slots, the most distinct sources its children read.
pub const MIN_BUFFER_BOXES: usize = SLOTS;

/// No position: the box is not a source of the chunk.
const NO_POSITION: u32 = u32::MAX;

/// The level call's buffers (module documentation, "M2L"): the up and down waves of one
/// frame of a chunk's sources, each source's position in it, the chunk's sources in that
/// order, and the counts of the level calls so far. Sized for the plan's levels and the
/// bound ([`HelmholtzOperator::with_plane_wave_buffer`]), so no level call allocates.
pub(super) struct PlaneBuffer<T> {
    waves: Vec<T>,
    position: Vec<u32>,
    sources: Vec<u32>,
    /// The byte bound of `waves`, or `None` for every box of a level.
    pub(super) bound: Option<usize>,
    /// The boxes of each level, own and ghost, if the plan named them.
    pub(super) level_boxes: Vec<usize>,
    pub(super) counts: PlaneWaveCounts,
    /// How merge and shift splits a chunk over the pool.
    pub(super) split: PlaneWaveSplit,
    /// The most bytes `waves` held ([`HelmholtzOperator::plane_wave_buffer_peak_bytes`]).
    pub(super) peak: usize,
}

/// The counts of the exponential M2L's level calls since the operator was built or its M2L
/// last chosen ([`HelmholtzOperator::plane_wave_counts`]).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct PlaneWaveCounts {
    /// Level calls by merge and shift.
    pub level_calls: usize,
    /// Chunks of parents, each with its sources' waves in the buffer.
    pub chunks: usize,
    /// Boxes whose waves were computed, once per chunk, vector and frame: the sources of a
    /// chunk's computed children, a source read by several chunks once in each.
    pub waves: usize,
    /// Chunks whose merge and shift ran by child ([`PlaneWaveSplit`]; Helmholtz CH6.2f).
    pub by_child: usize,
}

pub use crate::operator::PlaneWaveSplit;

/// The wall time of the two passes of the exponential M2L's level calls on one level, summed
/// over its level calls, chunks, vectors and frames since the operator was built or its M2L
/// last chosen ([`HelmholtzOperator::plane_wave_times`]; Helmholtz CH6.2d). The rest of the
/// level's M2L time ([`HelmholtzFmm::kind_timings`](crate::helmholtz::HelmholtzFmm::kind_timings))
/// is the chunking between them.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct PlaneWaveTimes {
    /// The waves of each chunk's sources, box by box on the pool.
    pub waves: Duration,
    /// Merge and shift, by parents or by child on the pool ([`PlaneWaveSplit`]).
    pub parents: Duration,
    /// Merge and shift's thread-seconds (Helmholtz CH6.2f): the time of its tasks summed
    /// over the threads, so `busy` over `parents` is the threads it kept busy.
    pub busy: Duration,
    /// The thread-seconds of the accumulators, each summing its slots' waves times their
    /// source shifts (part of `busy`).
    pub shifts: Duration,
    /// The thread-seconds of the children's sums of their accumulators and their child
    /// shifts (part of `busy`).
    pub children: Duration,
    /// The thread-seconds of the children's conversions of their waves into locals, rotated
    /// back (part of `busy`).
    pub conversions: Duration,
}

impl<T> Default for PlaneBuffer<T> {
    fn default() -> Self {
        Self {
            waves: Vec::new(),
            position: Vec::new(),
            sources: Vec::new(),
            bound: None,
            level_boxes: Vec::new(),
            counts: PlaneWaveCounts::default(),
            split: PlaneWaveSplit::Auto,
            peak: 0,
        }
    }
}

impl<T: SimdScalar> PlaneBuffer<T> {
    /// The boxes a level call on a level of `boxes` boxes with `box_waves` reals of waves per
    /// box holds in the buffer: every box without a bound, else as many as the bound allows,
    /// at least [`MIN_BUFFER_BOXES`], at most `boxes`.
    pub(super) fn capacity(&self, boxes: usize, box_waves: usize) -> usize {
        let bounded = self.bound.map_or(boxes, |bytes| {
            (bytes / (box_waves * size_of::<T>()).max(1)).max(MIN_BUFFER_BOXES)
        });
        bounded.min(boxes)
    }

    /// Sizes the buffers for the levels with waves of `m2l` and the plan's boxes per level,
    /// or empties them where there are none.
    pub(super) fn size(&mut self, m2l: Option<&PlaneWaveM2l<T>>) {
        let (mut values, mut boxes, mut sources) = (0, 0, 0);
        if let Some(m2l) = m2l {
            for (l, &n) in self.level_boxes.iter().enumerate() {
                let Some(level) = m2l.level(l) else { continue };
                let box_waves = 2 * level.tables().wave_len();
                let capacity = self.capacity(n, box_waves);
                values = values.max(capacity * box_waves);
                boxes = boxes.max(n);
                sources = sources.max(capacity);
            }
        }
        self.waves = vec![T::zero(); values];
        self.position = vec![NO_POSITION; boxes];
        self.sources = vec![0; sources];
        self.peak = self.peak.max(self.wave_bytes());
    }

    /// Its bytes: the waves, the positions and the sources.
    pub(super) fn bytes(&self) -> usize {
        self.waves.len() * size_of::<T>() + 4 * (self.position.len() + self.sources.len())
    }

    /// The bytes of its waves.
    pub(super) fn wave_bytes(&self) -> usize {
        self.waves.len() * size_of::<T>()
    }

    /// Grows the buffers for a level call of `boxes` boxes holding `capacity` of them, where
    /// the plan did not size them.
    fn reserve(&mut self, boxes: usize, capacity: usize, box_waves: usize) {
        if self.waves.len() < capacity * box_waves {
            self.waves.resize(capacity * box_waves, T::zero());
            self.peak = self.peak.max(self.wave_bytes());
        }
        if self.position.len() < boxes {
            self.position.resize(boxes, NO_POSITION);
        }
        if self.sources.len() < capacity {
            self.sources.resize(capacity, 0);
        }
    }

    /// The chunk of whole parents from box `start` of the call's level: the parents in index
    /// order while their computed children's distinct sources fit `capacity` (one parent
    /// always does), each source's position its order of first reading. Returns the chunk's
    /// end and its number of sources, listed in `sources`.
    fn chunk(
        &mut self,
        call: &BoxCall<'_, VList, LevelSlice<'_, T>>,
        start: usize,
        end: usize,
        capacity: usize,
    ) -> (usize, usize) {
        let mut count = 0;
        let mut t = start;
        while t < end {
            let parent = morton::parent(call.index.key(call.level, t));
            let mut next = t + 1;
            while next < end && morton::parent(call.index.key(call.level, next)) == parent {
                next += 1;
            }
            let before = count;
            let mut overflow = false;
            'parent: for u in t..next {
                for &source in call.view.row(u).0 {
                    let position = &mut self.position[source as usize];
                    if *position != NO_POSITION {
                        continue;
                    }
                    if count == capacity {
                        overflow = true;
                        break 'parent;
                    }
                    *position = count as u32;
                    self.sources[count] = source;
                    count += 1;
                }
            }
            // The parent's sources do not all fit: it starts the next chunk.
            if overflow {
                assert!(t > start, "one parent's sources fit the buffer");
                self.forget(before, count);
                return (t, before);
            }
            t = next;
        }
        (end, count)
    }

    /// Forgets the positions of the sources listed in `from..to`.
    fn forget(&mut self, from: usize, to: usize) {
        for &source in &self.sources[from..to] {
            self.position[source as usize] = NO_POSITION;
        }
    }
}

impl<T: SimdScalar> HelmholtzOperator<T> {
    /// The level call by merge and shift (module documentation, "M2L"): chunk by chunk of
    /// whole parents, per vector and frame the up and down waves of the chunk's sources on
    /// the pool, then merge and shift by parents (the pool splitting the chunk at parent
    /// boundaries) or by child ([`PlaneWaveSplit`]).
    pub(super) fn plane_wave_m2l(&mut self, batch: M2l<'_, T>) {
        let M2l {
            level,
            index,
            pairs,
            multipoles,
            locals,
        } = batch;
        if pairs.is_empty() {
            return;
        }
        let kernel = &self.kernel;
        let geometry = kernel
            .plane_waves
            .as_ref()
            .expect("a level with waves")
            .geometry();
        let merge = kernel.plane_wave_level(level).expect("a level with waves");
        let call = BoxCall {
            level,
            index,
            view: pairs,
            input: multipoles,
        };
        let tables = merge.tables();
        // The tables' planes and vectors: one plane per real charge column on Yukawa.
        let (planes, m) = kernel.multipole_columns();
        let n = Layout::new(tables.p()).len();
        let box_waves = 2 * tables.wave_len();
        let boxes = multipoles.as_slice().len() / (m * planes * n);
        let threads = match (&self.execution.pool, self.execution.serial) {
            (Some(_), false) => self.execution.scratch.len(),
            _ => 1,
        };
        let buffer = &mut self.plane_buffer;
        let capacity = buffer.capacity(boxes, box_waves);
        buffer.reserve(boxes, capacity, box_waves);
        buffer.counts.level_calls += 1;
        let mut locals = locals;
        // The window of the level's locals (Helmholtz CH8.1d): chunk k is box window.start + k;
        // `start` and `end` are box indices.
        let (size, window) = (locals.size(), locals.boxes());
        let locals = locals.as_mut_slice();
        let mut start = window.start;
        while start < window.end {
            let (end, count) = buffer.chunk(&call, start, window.end, capacity);
            if count == 0 {
                start = end;
                continue;
            }
            let by_child = plane::by_child(buffer.split, threads, PLANE_CHILD_SHARE, || {
                plane::pieces(&call, start..end)
            });
            buffer.counts.chunks += 1;
            buffer.counts.waves += 3 * m * count;
            buffer.counts.by_child += usize::from(by_child);
            let chunk = &mut locals[(start - window.start) * size..(end - window.start) * size];
            for v in 0..m {
                for frame in 0..3 {
                    let sources = &buffer.sources[..count];
                    let waves = &mut buffer.waves[..count * box_waves];
                    let clock = Instant::now();
                    self.execution.chunks(waves, box_waves, |b, out, scratch| {
                        let source = sources[b] as usize;
                        let x = &multipoles.chunk(source)[v * planes * n..(v + 1) * planes * n];
                        let plane = scratch
                            .plane
                            .as_mut()
                            .expect("the exponential M2L's scratch");
                        outgoing(tables, frame, x, planes, out, plane);
                    });
                    self.plane_wave_times[level].waves += clock.elapsed();
                    let clock = Instant::now();
                    let pass = WavePass {
                        merge,
                        geometry,
                        frame,
                        v,
                        waves: &buffer.waves[..count * box_waves],
                        position: &buffer.position,
                    };
                    plane::merge_and_shift(
                        &mut self.execution,
                        &pass,
                        &call,
                        (start..end, start..end),
                        (chunk, size),
                        by_child,
                    );
                    self.plane_wave_times[level].parents += clock.elapsed();
                }
            }
            buffer.forget(0, count);
            start = end;
        }
        // Every thread's parts, into the level's times.
        let times = &mut self.plane_wave_times[level];
        for set in &mut self.execution.scratch {
            let set = set.get_mut().unwrap_or_else(PoisonError::into_inner);
            if let Some(plane) = set.plane.as_mut() {
                let parts = core::mem::take(&mut plane.parts);
                times.busy += parts.busy;
                times.shifts += parts.shifts;
                times.children += parts.children;
                times.conversions += parts.conversions;
            }
        }
    }
}

/// The up and down waves of `frame` of one vector's multipole `x` (`planes` planes) into
/// `out`, 2W reals each.
fn outgoing<T: SimdScalar>(
    tables: &PlaneWaveLevel<T>,
    frame: usize,
    x: &[T],
    planes: usize,
    out: &mut [T],
    s: &mut PlaneScratch<T>,
) {
    let n = Layout::new(tables.p()).len();
    let rotated = &mut s.rotated[..planes * n];
    tables.rotate_multipole(frame, x, planes, rotated);
    let modes = &mut s.modes[..tables.mode_len()];
    tables.outgoing_modes(rotated, planes, modes);
    let (up, down) = out.split_at_mut(tables.wave_len());
    tables.waves_from_modes(modes, up, down);
}

/// One pass (vector `v`, `frame`) of a chunk of an exponential M2L level call: the arithmetic
/// the traversal (`driver::plane`) calls per parent, on `waves`, the up and down waves of
/// `frame` of the chunk's sources, each at its `position`.
struct WavePass<'a, T: SimdScalar> {
    merge: &'a MergeLevel<T>,
    geometry: &'a MergeGeometry,
    frame: usize,
    v: usize,
    waves: &'a [T],
    position: &'a [u32],
}

/// Per direction of the frame, every accumulator over its slots present (each source's waves
/// times its source shift, from zero); each child's accumulators added in order and its child
/// shift; each child's up and down waves into a local in the frame, added rotated back; the
/// parts timed on the thread's clock.
impl<T: SimdScalar> PlaneKernel<T> for WavePass<'_, T> {
    type Scratch = Scratch<T>;
    type Plane = PlaneScratch<T>;
    type Mark = Instant;

    #[inline]
    fn plane<'s>(&self, scratch: &'s mut Scratch<T>) -> &'s mut PlaneScratch<T> {
        scratch
            .plane
            .as_mut()
            .expect("the exponential M2L's scratch")
    }

    #[inline]
    fn slots(plane: &mut PlaneScratch<T>) -> &mut Slots {
        &mut plane.slots
    }

    #[inline]
    fn geometry(&self) -> &MergeGeometry {
        self.geometry
    }

    #[inline]
    fn frame(&self) -> usize {
        self.frame
    }

    #[inline]
    fn merge_source(
        &self,
        (direction, half): (Direction, usize),
        (a, first): (usize, bool),
        (slot, source): (u8, u32),
        s: &mut PlaneScratch<T>,
    ) {
        let w = self.merge.tables().wave_len();
        let acc = &mut s.accs[a * w..(a + 1) * w];
        if first {
            acc.fill(T::zero());
        }
        let at = (2 * self.position[source as usize] as usize + half) * w;
        let factors = self
            .merge
            .source_shift(direction, slot as usize)
            .expect("a slot of an accumulator has a shift");
        shift_add(acc, &self.waves[at..at + w], factors);
    }

    #[inline]
    fn merge_end(&self, _: Direction, _: usize, _: &mut PlaneScratch<T>) {}

    #[inline]
    fn gather_accumulator(
        &self,
        (half, o): (usize, usize),
        (a, first): (usize, bool),
        s: &mut PlaneScratch<T>,
    ) {
        let w = self.merge.tables().wave_len();
        let incoming = &mut s.incoming[(2 * o + half) * w..(2 * o + half + 1) * w];
        let acc = &s.accs[a * w..(a + 1) * w];
        if first {
            incoming.copy_from_slice(acc);
        } else {
            add(incoming, acc);
        }
    }

    #[inline]
    fn gather_end(&self, (direction, half): (Direction, usize), o: usize, s: &mut PlaneScratch<T>) {
        let w = self.merge.tables().wave_len();
        let incoming = &mut s.incoming[(2 * o + half) * w..(2 * o + half + 1) * w];
        shift(incoming, self.merge.child_shift(direction, o));
    }

    /// Its up and its down waves (those it has) into a local in the frame, added rotated back
    /// into vector `v`'s local of the box.
    #[inline]
    fn convert(&self, o: usize, has: [bool; 2], local: &mut [T], s: &mut PlaneScratch<T>) {
        let tables = self.merge.tables();
        let (w, n) = (tables.wave_len(), Layout::new(tables.p()).len());
        let local_len = tables.local_planes() * n;
        let frame_local = &mut s.frame[..local_len];
        frame_local.fill(T::zero());
        let sums = &mut s.sums[..tables.sum_len()];
        for (half, &has) in has.iter().enumerate() {
            if has {
                let incoming = &s.incoming[(2 * o + half) * w..(2 * o + half + 1) * w];
                tables.sums_from_waves(incoming, sums);
                tables.add_local_from_sums(sums, half == 0, frame_local);
            }
        }
        let at = self.v * local_len;
        tables.add_local_from_frame(self.frame, frame_local, &mut local[at..at + local_len]);
    }

    #[inline]
    fn mark(&self) -> Instant {
        Instant::now()
    }

    #[inline]
    fn split(&self, part: Part, from: Instant, s: &mut PlaneScratch<T>) -> Instant {
        let now = Instant::now();
        let parts = &mut s.parts;
        let time = match part {
            Part::Shifts => &mut parts.shifts,
            Part::Children => &mut parts.children,
            Part::Conversions => &mut parts.conversions,
            Part::Busy => &mut parts.busy,
        };
        *time += now - from;
        now
    }
}
