//! The exponential M2L's level-call lists on the device (Helmholtz CH7.5d2; the module
//! documentation of [`super`], "The exponential M2L on the device"): a level's V view of its
//! local window cut into chunks of whole parents, each chunk CH7.5d1's lists
//! (`tetraleaf_kernels::plane_wave::PlaneWaveLists`) in the order of the host's level call
//! (`operator_plane_wave.rs`' `PlaneBuffer::chunk`, `driver::plane`'s `sources_by_slot` and
//! `parent_call`).

use core::ops::Range;

use tetraleaf_kernels::plane_wave::{NO_BLOCK, PlaneWaveLists};
use tetraleaf_tables::geometry::m2l_offsets;
use tetraleaf_tables::helmholtz::plane_wave::merge::MergeLevel;
use tetraleaf_tables::plane_wave::geometry::{child_bits, slot_of};
use tetraleaf_tables::plane_wave::{CHILDREN, Direction, MergeGeometry, SLOTS};

use super::GroupedHost;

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
        let column = |b: usize| u32::try_from(b * vectors + vector).expect("a column fits in u32");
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

#[cfg(test)]
mod tests {
    use super::*;
    use tetraleaf_math::Complex;
    use tetraleaf_tables::geometry::m2l_offset_index;
    use tetraleaf_tables::helmholtz::plane_wave::Precision;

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
                &boxes,
                &window,
                (&merge, &geometry),
                vectors,
                usize::MAX,
            );
            assert_eq!(whole.len(), 1, "one chunk without a bound");
            let floor = chunks(&v, &boxes, &window, (&merge, &geometry), vectors, 0);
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
        let lists = chunks(&rows, &boxes, &window, (&merge, &geometry), 1, usize::MAX);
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
}
