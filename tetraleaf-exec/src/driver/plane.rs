//! The plane-wave M2L's traversal of a level call (Helmholtz CHA.6a; CONVENTIONS §3.14,
//! "Merge and shift"), shared by Laplace's plane-wave M2L (`operator_plane_wave.rs`) and the
//! Helmholtz exponential M2L (`helmholtz/operator_plane_wave.rs`): the parents' runs of boxes,
//! each parent's sources by slot, the order of its merge, gather and conversion, and the split
//! by parents or by child over the pool. The arithmetic is the kernel's ([`PlaneKernel`], a
//! type parameter fixed at compile time, so no dispatch is added below the level call).
//!
//! Per parent, as both operators ran it before CHA.6a: its computed children (those with a V
//! row) name the sources of their V pairs by slot (the parent's 216 slots, `slot_of`); per
//! direction of the frame (up, then down) every accumulator whose mask holds a child served
//! sums its slots present in ascending order, from zero ([`PlaneKernel::merge_source`],
//! [`PlaneKernel::merge_end`]); each child served gathers its accumulators present in
//! ascending order and takes its child shift ([`PlaneKernel::gather_accumulator`],
//! [`PlaneKernel::gather_end`]); then each child served with waves converts them into its
//! local ([`PlaneKernel::convert`]). A child's arithmetic does not depend on the others
//! served, so the split by child (each child alone, with its parent's slots) gives the bits of
//! the split by parents.

use core::ops::Range;

use tetraleaf_octree::{MortonKey, morton};
use tetraleaf_plan::lists::VList;
use tetraleaf_tables::geometry::{M2L_OFFSET_COUNT, m2l_offsets};
use tetraleaf_tables::plane_wave::geometry::slot_of;
use tetraleaf_tables::plane_wave::{CHILDREN, Direction, MergeGeometry, SLOTS};

use super::{BoxCall, Execution, parent_pieces};
use crate::operator::PlaneWaveSplit;

/// The slot of the source of V pair (child index o, offset index d) at `8 d + o`, or
/// [`NO_SLOT`] (`tetraleaf_tables::plane_wave::geometry::slot_of`, tabulated once).
static SLOT_OF: std::sync::LazyLock<[u8; 8 * M2L_OFFSET_COUNT]> = std::sync::LazyLock::new(|| {
    let offsets = m2l_offsets();
    core::array::from_fn(|i| slot_of(i % 8, offsets[i / 8]).map_or(NO_SLOT, |slot| slot as u8))
});

/// No slot: the offset does not reach the child from the parent's slots.
const NO_SLOT: u8 = u8::MAX;

/// A slot the parent's computed children do not name.
const NO_BOX: u32 = u32::MAX;

/// An offset index of a V row as a `usize` (a widening cast).
pub(crate) trait OffsetIndex: Copy {
    /// The index.
    fn index(self) -> usize;
}

impl OffsetIndex for u16 {
    #[inline]
    fn index(self) -> usize {
        usize::from(self)
    }
}

impl OffsetIndex for u32 {
    #[inline]
    fn index(self) -> usize {
        self as usize
    }
}

/// The boxes of a level call as the traversal reads them: each box's key and V row (its
/// sources and their offset indices), boxes by index. The host's level calls read the plan's
/// `VList` (offsets `u16`); the Helmholtz device's lists its grouped view (`u32`; Helmholtz
/// CHA.6b).
pub(crate) trait PlaneLevel {
    /// An offset index of a V row.
    type Offset: OffsetIndex;

    /// The key of box `t`.
    fn key(&self, t: usize) -> MortonKey;

    /// The V row of box `t`: its sources and their offset indices.
    fn row(&self, t: usize) -> (&[u32], &[Self::Offset]);
}

impl<I> PlaneLevel for BoxCall<'_, VList, I> {
    type Offset = u16;

    #[inline]
    fn key(&self, t: usize) -> MortonKey {
        self.index.key(self.level, t)
    }

    #[inline]
    fn row(&self, t: usize) -> (&[u32], &[u16]) {
        self.view.row(t)
    }
}

/// The traversal's part of one thread's scratch: a parent's sources by slot and which of a
/// direction's accumulators hold a sum. Sized at construction: 216 slots and `a` flags, `a`
/// the most accumulators of a direction (`MergeGeometry::max_accumulators`).
#[derive(Clone, Debug)]
pub(crate) struct Slots {
    sources: [u32; SLOTS],
    present: Vec<bool>,
}

impl Slots {
    /// The slots of a geometry with at most `accumulators` accumulators per direction.
    pub(crate) fn new(accumulators: usize) -> Self {
        Self {
            sources: [NO_BOX; SLOTS],
            present: vec![false; accumulators],
        }
    }

    /// Its bytes.
    pub(crate) fn bytes(&self) -> usize {
        4 * SLOTS + self.present.len()
    }
}

/// A part of merge and shift that a kernel may time ([`PlaneKernel::split`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Part {
    /// The accumulators, each summing its slots' waves times their source shifts.
    Shifts,
    /// The children's sums of their accumulators and their child shifts.
    Children,
    /// The children's conversions of their waves into locals.
    Conversions,
    /// A task of merge and shift on the pool, whole.
    Busy,
}

/// The arithmetic of one pass (one vector, one frame) of a plane-wave level call: what the
/// traversal calls per parent, in its order (module documentation). Implemented by a level
/// call's context, which holds the pass's waves; every method works on one thread's scratch.
pub(crate) trait PlaneKernel<T>: Sync {
    /// One thread's scratch set of the operator.
    type Scratch: Send;
    /// The plane-wave part of it.
    type Plane;
    /// A clock reading for [`split`](Self::split): `()` for a kernel that does not time.
    type Mark: Copy;

    /// The plane-wave part of `scratch`.
    fn plane<'s>(&self, scratch: &'s mut Self::Scratch) -> &'s mut Self::Plane;

    /// The traversal's part of `plane`.
    fn slots(plane: &mut Self::Plane) -> &mut Slots;

    /// The accumulators per direction.
    fn geometry(&self) -> &MergeGeometry;

    /// The pass's frame (0, 1 or 2): its directions are `Direction::ALL[2 frame]` (up) and
    /// `Direction::ALL[2 frame + 1]` (down).
    fn frame(&self) -> usize;

    /// Adds to accumulator `a` of `direction` (`direction` = (direction, half), `half` 0 up,
    /// 1 down; `accumulator` = (a, first); `source` = (slot, source)) the waves of the source
    /// in its slot times the slot's source shift: the first of the accumulator's sources when
    /// `first` (the accumulator starts from zero), its slots in ascending order.
    fn merge_source(
        &self,
        direction: (Direction, usize),
        accumulator: (usize, bool),
        source: (u8, u32),
        plane: &mut Self::Plane,
    );

    /// Ends accumulator `a` of `direction`, which took at least one source.
    fn merge_end(&self, direction: Direction, a: usize, plane: &mut Self::Plane);

    /// Adds accumulator `a` to child `o`'s incoming waves of `half` (`child` = (half, o),
    /// `accumulator` = (a, first)): the first of its accumulators when `first`, the
    /// accumulators in ascending order.
    fn gather_accumulator(
        &self,
        child: (usize, usize),
        accumulator: (usize, bool),
        plane: &mut Self::Plane,
    );

    /// Ends child `o`'s incoming waves of `direction` (`direction` = (direction, half)),
    /// which took at least one accumulator: its child shift.
    fn gather_end(&self, direction: (Direction, usize), o: usize, plane: &mut Self::Plane);

    /// Converts child `o`'s incoming waves, up and down as `has` tells, into its local in
    /// the frame and adds it, rotated back, into `local` (the box's whole block).
    fn convert(&self, o: usize, has: [bool; 2], local: &mut [T], plane: &mut Self::Plane);

    /// A clock reading.
    fn mark(&self) -> Self::Mark;

    /// Adds the time since `from` to `part` and returns a reading of now.
    fn split(&self, part: Part, from: Self::Mark, plane: &mut Self::Plane) -> Self::Mark;
}

/// The end of the run of boxes from `t` that share its parent, at most `end`.
#[inline]
pub(crate) fn parent_end(level: &impl PlaneLevel, t: usize, end: usize) -> usize {
    let parent = morton::parent(level.key(t));
    let mut next = t + 1;
    while next < end && morton::parent(level.key(next)) == parent {
        next += 1;
    }
    next
}

/// Whether box `t` begins a parent (box 0 does).
#[inline]
fn starts(level: &impl PlaneLevel, t: usize) -> bool {
    t == 0 || morton::parent(level.key(t)) != morton::parent(level.key(t - 1))
}

/// Whether merge and shift of a level call (Helmholtz: a chunk) on `threads` threads runs
/// by child: under [`PlaneWaveSplit::Auto`], where the split by parents makes at most
/// 1 / `share` as many pieces holding a computed box (`pieces`, counted only then) as the pool
/// has threads (each operator's own `share`: Laplace's a quarter, Helmholtz CH6.2i; Helmholtz's
/// a half, CH6.2f).
pub(crate) fn by_child(
    split: PlaneWaveSplit,
    threads: usize,
    share: usize,
    pieces: impl FnOnce() -> usize,
) -> bool {
    match split {
        PlaneWaveSplit::Parents => false,
        PlaneWaveSplit::Children => true,
        PlaneWaveSplit::Auto => threads > 1 && share * pieces() <= threads,
    }
}

/// The pieces with work into which the split by parents cuts the boxes `boxes` of `level`
/// ([`parent_pieces`]).
pub(crate) fn pieces(level: &impl PlaneLevel, boxes: Range<usize>) -> usize {
    parent_pieces(boxes, &|t| starts(level, t), &|t| {
        !level.row(t).0.is_empty()
    })
}

/// The children `children` of one parent (consecutive boxes of `level`) by child index, and
/// the computed ones (with a V row) as a mask; their sources into `slots` by slot.
fn sources_by_slot(
    level: &impl PlaneLevel,
    geometry: &MergeGeometry,
    children: Range<usize>,
    slots: &mut Slots,
) -> ([usize; CHILDREN], u8) {
    let mut boxes = [usize::MAX; CHILDREN];
    let mut computed = 0u8;
    for t in children {
        let o = morton::child_index(level.key(t));
        boxes[o] = t;
        if !level.row(t).0.is_empty() {
            computed |= 1 << o;
        }
    }
    if computed == 0 {
        return (boxes, computed);
    }
    slots.sources.fill(NO_BOX);
    let slot_of = &*SLOT_OF;
    for (o, &t) in boxes.iter().enumerate() {
        if computed & (1 << o) == 0 {
            continue;
        }
        let (sources, offsets) = level.row(t);
        for (&source, &d) in sources.iter().zip(offsets) {
            let slot = slot_of[8 * d.index() + o];
            assert_ne!(slot, NO_SLOT, "a V pair lies in the parent's slots");
            debug_assert!(geometry.direction(slot as usize, o).is_some(), "a V pair");
            slots.sources[slot as usize] = source;
        }
    }
    (boxes, computed)
}

/// Merge and shift of `frame` of one parent into its children `serve` (`boxes` by child index;
/// its computed children, or one of them under the split by child), the sources by slot in the
/// scratch, whose locals are `locals` from box `first`, `size` values per box (module
/// documentation).
fn parent_call<T, K: PlaneKernel<T>>(
    kernel: &K,
    frame: usize,
    (boxes, serve): ([usize; CHILDREN], u8),
    (first, size): (usize, usize),
    locals: &mut [T],
    plane: &mut K::Plane,
) {
    if serve == 0 {
        return;
    }
    let geometry = kernel.geometry();
    // Per child, whether it received up waves (0) and down waves (1).
    let mut has = [[false; 2]; CHILDREN];
    for half in 0..2 {
        let direction = Direction::ALL[2 * frame + half];
        let accumulators = geometry.accumulators(direction);
        // The accumulators of the children served, each over its slots present in order.
        let clock = kernel.mark();
        for (a, accumulator) in accumulators.iter().enumerate() {
            K::slots(plane).present[a] = false;
            if accumulator.mask & serve == 0 {
                continue;
            }
            let mut any = false;
            for &slot in &accumulator.slots {
                let source = K::slots(plane).sources[slot as usize];
                if source == NO_BOX {
                    continue;
                }
                kernel.merge_source((direction, half), (a, !any), (slot, source), plane);
                any = true;
            }
            if any {
                kernel.merge_end(direction, a, plane);
                K::slots(plane).present[a] = true;
            }
        }
        let shifted = kernel.split(Part::Shifts, clock, plane);
        // Each child served: its accumulators in order, then its shift.
        for (o, has) in has.iter_mut().enumerate() {
            if serve & (1 << o) == 0 {
                continue;
            }
            let mut any = false;
            for (a, accumulator) in accumulators.iter().enumerate() {
                if K::slots(plane).present[a] && accumulator.mask & (1 << o) != 0 {
                    kernel.gather_accumulator((half, o), (a, !any), plane);
                    any = true;
                }
            }
            if any {
                has[half] = true;
                kernel.gather_end((direction, half), o, plane);
            }
        }
        kernel.split(Part::Children, shifted, plane);
    }
    // Each child's local.
    let clock = kernel.mark();
    for (o, &has) in has.iter().enumerate() {
        if !has[0] && !has[1] {
            continue;
        }
        let at = (boxes[o] - first) * size;
        kernel.convert(o, has, &mut locals[at..at + size], plane);
    }
    kernel.split(Part::Conversions, clock, plane);
}

/// Merge and shift over the parents of the boxes `boxes` of `level`, whose locals are
/// `locals` (`size` values per box; whole parents, or the window's first run): parent by
/// parent in index order.
fn parents<T, K: PlaneKernel<T>>(
    level: &impl PlaneLevel,
    kernel: &K,
    boxes: Range<usize>,
    (locals, size): (&mut [T], usize),
    plane: &mut K::Plane,
) {
    let mut t = boxes.start;
    while t < boxes.end {
        let end = parent_end(level, t, boxes.end);
        let run = &mut locals[(t - boxes.start) * size..(end - boxes.start) * size];
        let children = sources_by_slot(level, kernel.geometry(), t..end, K::slots(plane));
        parent_call(kernel, kernel.frame(), children, (t, size), run, plane);
        t = end;
    }
}

/// Merge and shift into box `t` alone, whose local is `local`, its siblings looked for
/// within `siblings` (the split by child): its parent's run of boxes and their sources by
/// slot, as the parent's call has them, then the call for this child alone, so the child's
/// local gets the parent's call's arithmetic in its order.
fn child<T, K: PlaneKernel<T>>(
    level: &impl PlaneLevel,
    kernel: &K,
    (siblings, t): (Range<usize>, usize),
    local: &mut [T],
    plane: &mut K::Plane,
) {
    if level.row(t).0.is_empty() {
        return;
    }
    let parent = morton::parent(level.key(t));
    let mut first = t;
    while first > siblings.start && morton::parent(level.key(first - 1)) == parent {
        first -= 1;
    }
    let run = first..parent_end(level, t, siblings.end);
    let (boxes, computed) = sources_by_slot(level, kernel.geometry(), run, K::slots(plane));
    let o = morton::child_index(level.key(t));
    debug_assert!(computed & (1 << o) != 0, "a box with a V row is computed");
    parent_call(
        kernel,
        kernel.frame(),
        (boxes, 1 << o),
        (t, local.len()),
        local,
        plane,
    );
}

/// One parent's whole traversal for lists (the devices' plane-wave lists, Helmholtz CHA.6b): the
/// run `run` of boxes of `level` (one parent's, [`parent_end`]) and their sources by slot, then
/// the parent call of frames 0, 1 and 2 in turn, every computed child served, the directions in
/// `Direction::ALL` order; no local is written (the kernel's [`PlaneKernel::convert`] sees an
/// empty block). Returns the run's boxes by child index and the computed children as a mask.
#[cfg(feature = "gpu")]
pub(crate) fn parent_frames<T, K: PlaneKernel<T>>(
    level: &impl PlaneLevel,
    kernel: &K,
    run: Range<usize>,
    plane: &mut K::Plane,
) -> ([usize; CHILDREN], u8) {
    let (boxes, computed) = sources_by_slot(level, kernel.geometry(), run, K::slots(plane));
    for frame in 0..3 {
        parent_call(kernel, frame, (boxes, computed), (0, 0), &mut [], plane);
    }
    (boxes, computed)
}

/// Merge and shift of one pass into the locals `locals` of the boxes `boxes` of `level`
/// (`size` values per box): by parents (the pool splitting `boxes` at parent boundaries,
/// `Execution::parents`) or, `by_child`, box by box (`Execution::chunks`), each child's
/// siblings looked for within `siblings`.
pub(crate) fn merge_and_shift<T, K, L>(
    execution: &mut Execution<K::Scratch>,
    kernel: &K,
    level: &L,
    (boxes, siblings): (Range<usize>, Range<usize>),
    (locals, size): (&mut [T], usize),
    by_child: bool,
) where
    T: Send,
    K: PlaneKernel<T>,
    L: PlaneLevel + Sync,
{
    if by_child {
        execution.chunks(locals, size, |k, local, scratch| {
            let plane = kernel.plane(scratch);
            let busy = kernel.mark();
            child(
                level,
                kernel,
                (siblings.clone(), boxes.start + k),
                local,
                plane,
            );
            kernel.split(Part::Busy, busy, plane);
        });
    } else {
        execution.parents(
            locals,
            (size, boxes.start),
            |t| starts(level, t),
            |range, chunks, scratch| {
                let plane = kernel.plane(scratch);
                let busy = kernel.mark();
                parents(level, kernel, range, (chunks, size), plane);
                kernel.split(Part::Busy, busy, plane);
            },
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    use std::sync::Mutex;

    use tetraleaf_octree::morton::from_index_and_level;
    use tetraleaf_tables::geometry::m2l_offset_index;

    /// A level of boxes in index order with their V rows.
    struct Level {
        keys: Vec<MortonKey>,
        rows: Vec<(Vec<u32>, Vec<u16>)>,
    }

    impl PlaneLevel for Level {
        type Offset = u16;

        fn key(&self, t: usize) -> MortonKey {
            self.keys[t]
        }

        fn row(&self, t: usize) -> (&[u32], &[u16]) {
            (&self.rows[t].0, &self.rows[t].1)
        }
    }

    /// Level 3 of a uniform tree (8³ boxes in Morton order), the V rows of the boxes `rows`
    /// tells (every V pair of the box), the others empty.
    fn level(rows: impl Fn(usize) -> bool) -> Level {
        let mut keys: Vec<MortonKey> = (0..512)
            .map(|i| from_index_and_level([i % 8, (i / 8) % 8, i / 64], 3))
            .collect();
        keys.sort_unstable();
        let rows = (0..keys.len())
            .map(|t| {
                if !rows(t) {
                    return (Vec::new(), Vec::new());
                }
                let (_, target) = morton::decode(keys[t]);
                let parent = morton::parent(keys[t]).expect("a parent");
                let mut row = (Vec::new(), Vec::new());
                for (s, &key) in keys.iter().enumerate() {
                    let (_, source) = morton::decode(key);
                    let d = [0, 1, 2].map(|k| target[k] as i64 - source[k] as i64);
                    let near = d.iter().all(|x| x.abs() <= 1);
                    let parents_adjacent = morton::parent(key).is_some_and(|q| {
                        let (_, a) = morton::decode(q);
                        let (_, b) = morton::decode(parent);
                        (0..3).all(|k| (a[k] as i64 - b[k] as i64).abs() <= 1)
                    });
                    if !near && parents_adjacent {
                        row.0.push(s as u32);
                        row.1.push(m2l_offset_index(d).expect("a V offset") as u16);
                    }
                }
                row
            })
            .collect();
        Level { keys, rows }
    }

    /// `sources_by_slot` against a brute force: each computed child's source in the slot its
    /// offset gives (`slot_of`), the same source from every child that names the slot, and the
    /// computed mask.
    #[test]
    fn sources_by_slot_against_a_brute_force() {
        let geometry = MergeGeometry::new();
        let level = level(|t| t % 3 != 1);
        let offsets = m2l_offsets();
        let mut slots = Slots::new(geometry.max_accumulators());
        let mut t = 0;
        while t < level.keys.len() {
            let end = parent_end(&level, t, level.keys.len());
            let (boxes, computed) = sources_by_slot(&level, &geometry, t..end, &mut slots);
            let mut expected = [NO_BOX; SLOTS];
            let mut mask = 0u8;
            for b in t..end {
                let o = morton::child_index(level.keys[b]);
                assert_eq!(boxes[o], b);
                let (sources, ds) = level.row(b);
                if sources.is_empty() {
                    continue;
                }
                mask |= 1 << o;
                for (&s, &d) in sources.iter().zip(ds) {
                    let slot = slot_of(o, offsets[d as usize]).expect("in the parent's slots");
                    assert!(
                        expected[slot] == NO_BOX || expected[slot] == s,
                        "one box a slot"
                    );
                    expected[slot] = s;
                }
            }
            assert_eq!(computed, mask);
            if mask != 0 {
                assert_eq!(slots.sources, expected);
            }
            t = end;
        }
    }

    /// A kernel that records each child's sequence of calls (the merges of the accumulators
    /// it gathers, its gathers and shifts, its conversion) and writes a hash of it into the
    /// child's local at its conversion, so that the locals tell each child's arithmetic.
    struct Recorder {
        geometry: MergeGeometry,
        frame: usize,
    }

    #[derive(Clone)]
    struct Plane {
        slots: Slots,
        /// Per accumulator, its merges since it started.
        accumulators: Vec<Vec<String>>,
        /// Per child index, its calls since its last conversion.
        children: [Vec<String>; CHILDREN],
    }

    impl Plane {
        fn new(geometry: &MergeGeometry) -> Self {
            Self {
                slots: Slots::new(geometry.max_accumulators()),
                accumulators: vec![Vec::new(); geometry.max_accumulators()],
                children: Default::default(),
            }
        }
    }

    impl PlaneKernel<u64> for Recorder {
        type Scratch = Plane;
        type Plane = Plane;
        type Mark = ();

        fn plane<'s>(&self, scratch: &'s mut Plane) -> &'s mut Plane {
            scratch
        }

        fn slots(plane: &mut Plane) -> &mut Slots {
            &mut plane.slots
        }

        fn geometry(&self) -> &MergeGeometry {
            &self.geometry
        }

        fn frame(&self) -> usize {
            self.frame
        }

        fn merge_source(
            &self,
            (_, half): (Direction, usize),
            (a, first): (usize, bool),
            (slot, source): (u8, u32),
            plane: &mut Plane,
        ) {
            if first {
                plane.accumulators[a].clear();
            }
            plane.accumulators[a].push(format!("merge {half} {a} {slot} {source}"));
        }

        fn merge_end(&self, _: Direction, a: usize, plane: &mut Plane) {
            plane.accumulators[a].push("end".into());
        }

        fn gather_accumulator(
            &self,
            (half, o): (usize, usize),
            (a, first): (usize, bool),
            plane: &mut Plane,
        ) {
            let merged = plane.accumulators[a].clone();
            let calls = &mut plane.children[o];
            calls.extend(merged);
            calls.push(format!("gather {half} {a} {first}"));
        }

        fn gather_end(&self, (_, half): (Direction, usize), o: usize, plane: &mut Plane) {
            plane.children[o].push(format!("shift {half}"));
        }

        fn convert(&self, o: usize, has: [bool; 2], local: &mut [u64], plane: &mut Plane) {
            use std::hash::{Hash, Hasher};
            let mut calls = core::mem::take(&mut plane.children[o]);
            calls.push(format!("convert {has:?}"));
            let mut hasher = std::collections::hash_map::DefaultHasher::new();
            calls.hash(&mut hasher);
            assert_eq!(
                local,
                [0, 0],
                "one conversion per box and pass, its whole block"
            );
            local[0] = hasher.finish() | 1;
        }

        fn mark(&self) {}

        fn split(&self, _: Part, _: (), _: &mut Plane) {}
    }

    /// The locals of `merge_and_shift` over `boxes` (siblings within `siblings`) on
    /// `threads` threads (serially for 1), two values per box (the recorder's hash, then 0), so
    /// that a box's block is found at its offset.
    fn locals(
        level: &Level,
        kernel: &Recorder,
        (boxes, siblings): (Range<usize>, Range<usize>),
        threads: usize,
        by_child: bool,
    ) -> Vec<u64> {
        let pool = (threads > 1).then(|| {
            std::sync::Arc::new(
                rayon::ThreadPoolBuilder::new()
                    .num_threads(threads)
                    .build()
                    .expect("a pool"),
            )
        });
        let mut execution = Execution {
            scratch: (0..threads)
                .map(|_| Mutex::new(Plane::new(&kernel.geometry)))
                .collect(),
            pool,
            serial: false,
        };
        let mut locals = vec![0u64; 2 * boxes.len()];
        merge_and_shift(
            &mut execution,
            kernel,
            level,
            (boxes, siblings),
            (&mut locals, 2),
            by_child,
        );
        locals
    }

    /// The split by child against by parents, serially and on 4 threads: every computed box
    /// converts once with the same calls in the same order, on windows that start and end
    /// mid-parent, with boxes not computed, in every frame.
    #[test]
    fn the_split_by_child_is_the_parents_arithmetic() {
        let level = level(|t| t % 5 != 2 && t % 7 != 0);
        for frame in 0..3 {
            let kernel = Recorder {
                geometry: MergeGeometry::new(),
                frame,
            };
            for boxes in [0..512, 3..509, 70..200] {
                let at = (boxes.clone(), boxes.clone());
                let reference = locals(&level, &kernel, at.clone(), 1, false);
                for (threads, by_child) in [(1, true), (4, false), (4, true)] {
                    let other = locals(&level, &kernel, at.clone(), threads, by_child);
                    assert_eq!(
                        reference, other,
                        "frame {frame}, boxes {boxes:?}, {threads} threads, by child {by_child}"
                    );
                }
                for (k, block) in reference.chunks(2).enumerate() {
                    let computed = !level.row(boxes.start + k).0.is_empty();
                    assert_eq!(block[0] != 0, computed, "box {}", boxes.start + k);
                    assert_eq!(block[1], 0, "box {}", boxes.start + k);
                }
            }
        }
    }

    /// The siblings looked for outside the window under the split by child (Laplace's: from
    /// box 0) find only boxes without a V row there, so the locals are the window's own.
    #[test]
    fn siblings_outside_the_window_without_rows() {
        let level = level(|t| (3..509).contains(&t));
        let kernel = Recorder {
            geometry: MergeGeometry::new(),
            frame: 0,
        };
        let window = locals(&level, &kernel, (3..509, 3..509), 1, true);
        let wide = locals(&level, &kernel, (3..509, 0..509), 1, true);
        assert_eq!(window, wide);
    }

    /// The split rule: by child only on a pool, where `share` times the pieces is at most the
    /// threads; the pieces counted only then.
    #[test]
    fn by_child_rule() {
        let never = || -> usize { panic!("the pieces are counted only under Auto on a pool") };
        assert!(!by_child(PlaneWaveSplit::Parents, 72, 4, never));
        assert!(by_child(PlaneWaveSplit::Children, 1, 4, never));
        assert!(!by_child(PlaneWaveSplit::Auto, 1, 4, never));
        assert!(by_child(PlaneWaveSplit::Auto, 72, 4, || 18));
        assert!(!by_child(PlaneWaveSplit::Auto, 72, 4, || 19));
        assert!(by_child(PlaneWaveSplit::Auto, 72, 2, || 36));
        assert!(!by_child(PlaneWaveSplit::Auto, 72, 2, || 37));
    }
}
