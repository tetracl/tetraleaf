//! The plane-wave M2L on the device (Helmholtz CHA.8, moved from `device.rs` unchanged): the host's
//! plane-wave tables as the device takes them, the parents of a level call by the shared traversal
//! (`driver::plane`) and their chunks.

use super::*;

/// The λ nodes of the host's plane-wave tables as the device takes them (Helmholtz CH7.5b):
/// [`arrays`](Self::arrays) borrows the tables' other arrays as they are, so the device
/// tables hold the host's values (`tetraleaf_kernels::plane_wave::PlaneWaveArrays`).
pub(super) struct PlaneWaveHostArrays<'a, T: DeviceScalar> {
    pub(super) tables: &'a HostPlaneWaveTables<T>,
    nodes: Vec<LambdaNode>,
}

impl<'a, T: DeviceScalar> PlaneWaveHostArrays<'a, T> {
    /// The nodes of `tables`.
    pub(super) fn new(tables: &'a HostPlaneWaveTables<T>) -> Self {
        let nodes = tables
            .blocks()
            .iter()
            .map(|b| LambdaNode {
                start: b.start,
                len: b.len,
                modes: b.modes,
                mode_start: b.mode_start,
                trig: b.trig,
            })
            .collect();
        Self { tables, nodes }
    }

    /// The arrays, borrowed.
    pub(super) fn arrays(&self) -> PlaneWaveArrays<'_, T> {
        let t = self.tables;
        PlaneWaveArrays {
            p: t.p(),
            nodes: &self.nodes,
            outgoing_powers: t.outgoing_powers(),
            incoming_powers: t.incoming_powers(),
            cos: t.cos(),
            sin: t.sin(),
            multipole_rotations: [t.multipole_rotation(1), t.multipole_rotation(2)],
            local_rotations: [t.local_rotation(1), t.local_rotation(2)],
            source_shifts: t.source_shifts(),
            child_shifts: t.child_shifts(),
        }
    }
}

/// One parent of a plane-wave level call for one vector (Helmholtz CH7.5b): what the host's
/// merge and shift computes for it (`src/operator_plane_wave.rs`), as lists over the boxes
/// of the level.
#[derive(Debug, Default)]
pub(super) struct PlaneWaveParent {
    /// Its distinct sources, boxes of the level, in the order of first use.
    pub(super) sources: Vec<u32>,
    /// Each accumulator with an entry, its entries in slot order: (its source's position in
    /// `sources`, the direction, the source shift).
    pub(super) accumulators: Vec<Vec<(u32, u32, u32)>>,
    /// Each incoming block: its child shift 8 d + o and its accumulators in order.
    pub(super) incoming: Vec<(u32, Vec<u32>)>,
    /// Each local item: its box and its incoming block per direction, or [`NO_BLOCK`].
    pub(super) locals: Vec<(u32, [u32; DIRECTIONS])>,
}

/// The parents of the plane-wave level call of `level` with the V view `v`, in index order,
/// those with a local item only: per parent, the host's traversal of it (`driver::plane`'s
/// `parent_frames`, Helmholtz CHA.6b): its computed children (those with a V row), its sources by
/// slot from their rows, per direction in [`Direction::ALL`] order every accumulator whose mask
/// meets the computed children over its slots present in ascending order, and per computed child
/// its accumulators in order (the order of CH7.5a's test, `Lists::new`).
pub(super) fn plane_wave_parents<T: DeviceScalar>(
    index: &BoxIndex,
    level: usize,
    v: &VList,
    tables: &HostPlaneWaveTables<T>,
) -> Vec<PlaneWaveParent> {
    let call = BoxCall {
        level,
        index,
        view: v,
        input: (),
    };
    let kernel = ParentLists { tables };
    let accumulators = tables.geometry().max_accumulators();
    let mut state = ParentState {
        slots: Slots::new(accumulators),
        parent: PlaneWaveParent::default(),
        entries: Vec::new(),
        found: vec![NO_BLOCK; accumulators],
        mine: Vec::new(),
        incoming: [[NO_BLOCK; DIRECTIONS]; PLANE_CHILDREN],
    };
    let boxes = index.len(level);
    let mut parents = Vec::new();
    let mut t = 0;
    while t < boxes {
        let end = plane::parent_end(&call, t, boxes);
        state.parent = PlaneWaveParent::default();
        state.incoming = [[NO_BLOCK; DIRECTIONS]; PLANE_CHILDREN];
        let (children, computed) = plane::parent_frames(&call, &kernel, t..end, &mut state);
        t = end;
        for (o, block) in state.incoming.iter().enumerate() {
            if computed & (1 << o) != 0 && block.iter().any(|&g| g != NO_BLOCK) {
                state.parent.locals.push((children[o] as u32, *block));
            }
        }
        if !state.parent.locals.is_empty() {
            parents.push(core::mem::take(&mut state.parent));
        }
    }
    parents
}

/// The list kernel of [`plane_wave_parents`] (Helmholtz CHA.6b): the traversal's calls written as
/// one parent's lists.
struct ParentLists<'a, T: DeviceScalar> {
    /// The plane-wave tables (the geometry and the source shifts' offsets).
    tables: &'a HostPlaneWaveTables<T>,
}

/// One parent's lists being written, its slots, the current accumulator's entries, each
/// accumulator's index in the parent's list for the current direction, the current child's
/// accumulators, and each child's incoming block per direction.
struct ParentState {
    /// The traversal's slots.
    slots: Slots,
    /// The parent's lists so far.
    parent: PlaneWaveParent,
    /// The current accumulator's entries.
    entries: Vec<(u32, u32, u32)>,
    /// Each accumulator's index in `parent.accumulators` for the current direction (present
    /// ones only).
    found: Vec<u32>,
    /// The current child's accumulators.
    mine: Vec<u32>,
    /// Each child's incoming block per direction, or [`NO_BLOCK`].
    incoming: [[u32; DIRECTIONS]; PLANE_CHILDREN],
}

impl<T: DeviceScalar> PlaneKernel<()> for ParentLists<'_, T> {
    type Scratch = ParentState;
    type Plane = ParentState;
    type Mark = ();

    fn plane<'s>(&self, scratch: &'s mut ParentState) -> &'s mut ParentState {
        scratch
    }

    fn slots(plane: &mut ParentState) -> &mut Slots {
        &mut plane.slots
    }

    fn geometry(&self) -> &MergeGeometry {
        self.tables.geometry()
    }

    fn frame(&self) -> usize {
        0
    }

    /// The entry (the source's position by first use in the parent, the direction, the source
    /// shift).
    fn merge_source(
        &self,
        (direction, _): (Direction, usize),
        (_, first): (usize, bool),
        (slot, source): (u8, u32),
        s: &mut ParentState,
    ) {
        if first {
            s.entries.clear();
        }
        let shift = self
            .tables
            .source_shift_offset(direction, slot as usize)
            .expect("a slot of an accumulator has a shift")
            / self.tables.wave_len();
        let sources = &mut s.parent.sources;
        let position = match sources.iter().position(|&x| x == source) {
            Some(i) => i as u32,
            None => {
                sources.push(source);
                (sources.len() - 1) as u32
            }
        };
        s.entries
            .push((position, direction.index() as u32, shift as u32));
    }

    fn merge_end(&self, _: Direction, a: usize, s: &mut ParentState) {
        s.found[a] = s.parent.accumulators.len() as u32;
        let entries = core::mem::take(&mut s.entries);
        s.parent.accumulators.push(entries);
    }

    fn gather_accumulator(
        &self,
        _: (usize, usize),
        (a, first): (usize, bool),
        s: &mut ParentState,
    ) {
        if first {
            s.mine.clear();
        }
        s.mine.push(s.found[a]);
    }

    /// Child `o`'s incoming block of the direction: its child shift 8 d + o.
    fn gather_end(&self, (direction, _): (Direction, usize), o: usize, s: &mut ParentState) {
        let d = direction.index();
        s.incoming[o][d] = s.parent.incoming.len() as u32;
        let mine = core::mem::take(&mut s.mine);
        s.parent
            .incoming
            .push(((PLANE_CHILDREN * d + o) as u32, mine));
    }

    fn convert(&self, _: usize, _: [bool; 2], _: &mut [()], _: &mut ParentState) {}

    fn mark(&self) {}

    fn split(&self, _: Part, _: (), _: &mut ParentState) {}
}

/// The lists of one chunk of a plane-wave level call (Helmholtz CH7.5b), owned, with the m
/// vectors as columns: the chunk's parents for vector 0, then again for vector 1 and so on,
/// on the columns b m + v of the level's multipoles and locals.
#[derive(Debug, Default)]
pub(super) struct PlaneWaveChunk {
    sources: Vec<u32>,
    merge_offsets: Vec<u32>,
    merge_entries: Vec<u32>,
    gather_shifts: Vec<u32>,
    gather_offsets: Vec<u32>,
    gather_entries: Vec<u32>,
    locals: Vec<u32>,
    incoming: Vec<u32>,
}

impl PlaneWaveChunk {
    /// The lists of `parents` with `m` vectors: each parent's sources at their first
    /// position in the chunk, its accumulators, incoming blocks and local items after the
    /// earlier parents'.
    fn new(parents: &[PlaneWaveParent], m: usize) -> Self {
        let mut position = HashMap::new();
        let mut boxes = Vec::new();
        for parent in parents {
            for &s in &parent.sources {
                position.entry(s).or_insert_with(|| {
                    boxes.push(s);
                    (boxes.len() - 1) as u32
                });
            }
        }
        let (nsources, m32) = (boxes.len() as u32, m as u32);
        let naccumulators: u32 = parents.iter().map(|p| p.accumulators.len() as u32).sum();
        let nincoming: u32 = parents.iter().map(|p| p.incoming.len() as u32).sum();
        let mut chunk = Self {
            merge_offsets: vec![0],
            gather_offsets: vec![0],
            ..Self::default()
        };
        for v in 0..m32 {
            chunk.sources.extend(boxes.iter().map(|&s| s * m32 + v));
            let (mut accumulator, mut block) = (v * naccumulators, v * nincoming);
            for parent in parents {
                for entries in &parent.accumulators {
                    for &(i, d, shift) in entries {
                        let source = position[&parent.sources[i as usize]] + v * nsources;
                        chunk
                            .merge_entries
                            .extend([DIRECTIONS as u32 * source + d, shift]);
                    }
                    chunk
                        .merge_offsets
                        .push((chunk.merge_entries.len() / 2) as u32);
                }
                for (shift, accumulators) in &parent.incoming {
                    chunk.gather_shifts.push(*shift);
                    chunk
                        .gather_entries
                        .extend(accumulators.iter().map(|&a| a + accumulator));
                    chunk.gather_offsets.push(chunk.gather_entries.len() as u32);
                }
                for (t, blocks) in &parent.locals {
                    chunk.locals.push(t * m32 + v);
                    chunk
                        .incoming
                        .extend(blocks.map(|g| if g == NO_BLOCK { NO_BLOCK } else { g + block }));
                }
                accumulator += parent.accumulators.len() as u32;
                block += parent.incoming.len() as u32;
            }
        }
        chunk
    }

    /// The lists, borrowed.
    pub(super) fn lists(&self) -> PlaneWaveLists<'_> {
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

    /// Its sources, accumulators and incoming blocks: the sizes of its scratch.
    pub(super) fn counts(&self) -> [usize; 3] {
        [
            self.sources.len(),
            self.merge_offsets.len() - 1,
            self.gather_shifts.len(),
        ]
    }
}

/// The chunks of a plane-wave level call (Helmholtz CH7.5b): `parents` in order, cut into
/// runs of whole parents whose scratch for m vectors (the waves of their distinct sources,
/// their accumulators and incoming blocks, blocks of `block_len` values) fits `budget`
/// bytes and whose buffers each stay within the kernels' 32-bit index range, at least one
/// parent each (a parent has at most 216 sources, so one always fits the range).
pub(super) fn plane_wave_chunks<T: DeviceScalar>(
    parents: &[PlaneWaveParent],
    m: usize,
    block_len: usize,
    budget: u64,
) -> Vec<PlaneWaveChunk> {
    let bytes =
        |[s, a, g]: [usize; 3]| PlaneWaveScratch::<T>::bytes_of([m * s, m * a, m * g], block_len);
    let fits = |[s, a, g]: [usize; 3]| {
        [DIRECTIONS * s, a, g]
            .iter()
            .all(|&blocks| u32::try_from(m * blocks * block_len).is_ok())
    };
    let mut chunks = Vec::new();
    let (mut first, mut seen) = (0, HashSet::new());
    let mut counts = [0usize; 3];
    for (k, parent) in parents.iter().enumerate() {
        let fresh = parent.sources.iter().filter(|s| !seen.contains(*s)).count();
        let grown = [
            counts[0] + fresh,
            counts[1] + parent.accumulators.len(),
            counts[2] + parent.incoming.len(),
        ];
        if k > first && (bytes(grown) > budget || !fits(grown)) {
            chunks.push(PlaneWaveChunk::new(&parents[first..k], m));
            first = k;
            seen.clear();
            counts = [
                parent.sources.len(),
                parent.accumulators.len(),
                parent.incoming.len(),
            ];
        } else {
            counts = grown;
        }
        seen.extend(parent.sources.iter().copied());
    }
    if first < parents.len() {
        chunks.push(PlaneWaveChunk::new(&parents[first..], m));
    }
    chunks
}

#[cfg(test)]
/// [`plane_wave_parents`] before Helmholtz CHA.6b, verbatim: the oracle of the lists' equality
/// (`main`'s at 0d257dca). The parents of the plane-wave level call of `level` with the V view `v`, in index order,
/// those with a local item only: per parent, as the host's `driver::plane::parent_call`, its computed
/// children (those with a V row), its sources by slot from their rows, per direction in
/// [`Direction::ALL`] order every accumulator whose mask meets the computed children over
/// its slots present in ascending order, and per computed child its accumulators in order
/// (the order of CH7.5a's test, `Lists::new`).
pub(super) fn plane_wave_parents_before<T: DeviceScalar>(
    index: &BoxIndex,
    level: usize,
    v: &VList,
    tables: &HostPlaneWaveTables<T>,
) -> Vec<PlaneWaveParent> {
    let offsets = m2l_offsets();
    let geometry = tables.geometry();
    let wave_len = tables.wave_len();
    let boxes = index.len(level);
    let mut parents = Vec::new();
    let mut t = 0;
    while t < boxes {
        let key = morton::parent(index.key(level, t));
        let mut end = t + 1;
        while end < boxes && morton::parent(index.key(level, end)) == key {
            end += 1;
        }
        let mut children = [u32::MAX; PLANE_CHILDREN];
        let mut computed = 0u8;
        let mut slots = [u32::MAX; SLOTS];
        for b in t..end {
            let o = morton::child_index(index.key(level, b));
            children[o] = b as u32;
            let (sources, row) = v.row(b);
            if sources.is_empty() {
                continue;
            }
            computed |= 1 << o;
            for (&s, &d) in sources.iter().zip(row) {
                let slot =
                    slot_of(o, offsets[d as usize]).expect("a V pair lies in the parent's slots");
                slots[slot] = s;
            }
        }
        t = end;
        if computed == 0 {
            continue;
        }
        let mut parent = PlaneWaveParent::default();
        let position = |s: u32, sources: &mut Vec<u32>| -> u32 {
            match sources.iter().position(|&x| x == s) {
                Some(i) => i as u32,
                None => {
                    sources.push(s);
                    (sources.len() - 1) as u32
                }
            }
        };
        let mut incoming = [[NO_BLOCK; DIRECTIONS]; PLANE_CHILDREN];
        for (d, direction) in Direction::ALL.into_iter().enumerate() {
            let accumulators = geometry.accumulators(direction);
            let mut found = vec![None; accumulators.len()];
            for (a, accumulator) in accumulators.iter().enumerate() {
                if accumulator.mask & computed == 0 {
                    continue;
                }
                let mut entries = Vec::new();
                for &slot in &accumulator.slots {
                    let s = slots[slot as usize];
                    if s == u32::MAX {
                        continue;
                    }
                    let shift = tables
                        .source_shift_offset(direction, slot as usize)
                        .expect("a slot of an accumulator has a shift")
                        / wave_len;
                    entries.push((position(s, &mut parent.sources), d as u32, shift as u32));
                }
                if !entries.is_empty() {
                    found[a] = Some(parent.accumulators.len() as u32);
                    parent.accumulators.push(entries);
                }
            }
            for (o, block) in incoming.iter_mut().enumerate() {
                if computed & (1 << o) == 0 {
                    continue;
                }
                let mine: Vec<u32> = accumulators
                    .iter()
                    .zip(&found)
                    .filter_map(|(accumulator, &a)| a.filter(|_| accumulator.mask & (1 << o) != 0))
                    .collect();
                if !mine.is_empty() {
                    block[d] = parent.incoming.len() as u32;
                    parent
                        .incoming
                        .push(((PLANE_CHILDREN * d + o) as u32, mine));
                }
            }
        }
        for (o, block) in incoming.iter().enumerate() {
            if computed & (1 << o) != 0 && block.iter().any(|&g| g != NO_BLOCK) {
                parent.locals.push((children[o], *block));
            }
        }
        if !parent.locals.is_empty() {
            parents.push(parent);
        }
    }
    parents
}
