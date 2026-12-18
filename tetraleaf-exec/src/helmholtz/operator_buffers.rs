//! The parts the chunked Helmholtz M2L buffers share (Helmholtz CHA.6c; review 2026-11-24, L2):
//! [`SlotMap`], a level's distinct sources to slots, and [`ChunkBudget`], a buffer's byte bound
//! and the most bytes it held.
//!
//! The exponential M2L's waves buffer (`PlaneBuffer`) takes both: a chunk's sources get slots in
//! the order of their first reading, as many as the bound allows. The diagonal form's
//! (`DiagonalBuffer`) gives every source of a diagonal pair of the level a slot, in ascending box
//! order, and has no bound (a level's signatures at once). The Rotation M2L's buffer by pairs
//! (`RcrBuffer`) takes the budget alone: its slots are a chunk's pairs ordered by angle class, not
//! distinct sources. No bit depends on a slot: each source's waves or signatures are computed
//! alone. The device's diagonal level call (`helmholtz::device`) numbers its slots on a [`SlotMap`]
//! of its own, as the diagonal form's (Helmholtz CHA.6e).

/// No slot: the box is not a source of the chunk or level.
pub(in crate::helmholtz) const NO_SLOT: u32 = u32::MAX;

/// A level's distinct sources to slots: per box its slot (or [`NO_SLOT`]), per slot its box.
/// Sized from the plan, or grown where nothing sized it, so that a level call allocates at most
/// once for the largest level met; forgetting a slot touches only the listed boxes.
#[derive(Debug, Default)]
pub(in crate::helmholtz) struct SlotMap {
    /// Per box of the level, its slot or [`NO_SLOT`].
    slot: Vec<u32>,
    /// Per slot, its box; the first `len` are taken.
    sources: Vec<u32>,
    len: usize,
}

impl SlotMap {
    /// A map for levels of at most `boxes` boxes and `slots` slots, every box without a slot.
    pub(in crate::helmholtz) fn new(boxes: usize, slots: usize) -> Self {
        Self {
            slot: vec![NO_SLOT; boxes],
            sources: vec![0; slots],
            len: 0,
        }
    }

    /// Grows the map to at least `boxes` boxes and `slots` slots.
    pub(in crate::helmholtz) fn reserve(&mut self, boxes: usize, slots: usize) {
        if self.slot.len() < boxes {
            self.slot.resize(boxes, NO_SLOT);
        }
        if self.sources.len() < slots {
            self.sources.resize(slots, 0);
        }
    }

    /// The slots taken.
    pub(in crate::helmholtz) fn len(&self) -> usize {
        self.len
    }

    /// Gives `source` the next slot unless it has one: false, with nothing changed, where it has
    /// none and `capacity` slots are taken.
    pub(in crate::helmholtz) fn insert(&mut self, source: u32, capacity: usize) -> bool {
        debug_assert!(capacity <= self.sources.len(), "the map holds the capacity");
        let slot = &mut self.slot[source as usize];
        if *slot != NO_SLOT {
            return true;
        }
        if self.len == capacity {
            return false;
        }
        *slot = self.len as u32;
        self.sources[self.len] = source;
        self.len += 1;
        true
    }

    /// Forgets the slots from `len` on.
    pub(in crate::helmholtz) fn truncate(&mut self, len: usize) {
        for &source in &self.sources[len..self.len] {
            self.slot[source as usize] = NO_SLOT;
        }
        self.len = self.len.min(len);
    }

    /// Forgets every slot.
    pub(in crate::helmholtz) fn clear(&mut self) {
        self.truncate(0);
    }

    /// Renumbers the slots in ascending box order.
    pub(in crate::helmholtz) fn sort(&mut self) {
        let sources = &mut self.sources[..self.len];
        sources.sort_unstable();
        for (j, &source) in sources.iter().enumerate() {
            self.slot[source as usize] = j as u32;
        }
    }

    /// The boxes of the slots taken, by slot.
    pub(in crate::helmholtz) fn sources(&self) -> &[u32] {
        &self.sources[..self.len]
    }

    /// Per box, its slot or [`NO_SLOT`].
    pub(in crate::helmholtz) fn slots(&self) -> &[u32] {
        &self.slot
    }

    /// Its bytes by length.
    pub(super) fn bytes(&self) -> usize {
        4 * (self.slot.len() + self.sources.len())
    }

    /// Its bytes by capacity.
    pub(in crate::helmholtz) fn capacity_bytes(&self) -> usize {
        4 * (self.slot.capacity() + self.sources.capacity())
    }
}

/// A chunked buffer's byte bound and the most bytes it held.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(super) struct ChunkBudget {
    /// The byte bound, or `None` for every item of a level at once.
    pub(super) bound: Option<usize>,
    /// The most bytes the buffer held.
    pub(super) peak: usize,
}

impl ChunkBudget {
    /// A budget with byte bound `bound`.
    pub(super) const fn new(bound: Option<usize>) -> Self {
        Self { bound, peak: 0 }
    }

    /// The items of `item_bytes` bytes each that a chunk of `items` holds: every item without a
    /// bound, else as many as the bound allows, at least `floor`, at most `items`.
    pub(super) fn capacity(&self, items: usize, item_bytes: usize, floor: usize) -> usize {
        let bounded = self
            .bound
            .map_or(items, |bytes| (bytes / item_bytes.max(1)).max(floor));
        bounded.min(items)
    }

    /// Records that the buffer holds `bytes`.
    pub(super) fn record(&mut self, bytes: usize) {
        self.peak = self.peak.max(bytes);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// First-reading order, the capacity refused without a change, forgetting from a slot on,
    /// and the ascending renumbering.
    #[test]
    fn the_slot_map() {
        let mut map = SlotMap::new(10, 4);
        for source in [7, 2, 7, 5] {
            assert!(map.insert(source, 3));
        }
        assert_eq!(map.sources(), &[7, 2, 5]);
        assert_eq!(map.len(), 3);
        assert!(!map.insert(9, 3), "full");
        assert!(map.insert(2, 3), "a source with a slot fits a full map");
        assert_eq!(map.slots()[9], NO_SLOT);
        assert_eq!((map.slots()[7], map.slots()[2], map.slots()[5]), (0, 1, 2));
        map.truncate(1);
        assert_eq!(map.sources(), &[7]);
        assert_eq!((map.slots()[2], map.slots()[5]), (NO_SLOT, NO_SLOT));
        for source in [4, 1] {
            assert!(map.insert(source, 4));
        }
        map.sort();
        assert_eq!(map.sources(), &[1, 4, 7]);
        assert_eq!((map.slots()[1], map.slots()[4], map.slots()[7]), (0, 1, 2));
        map.clear();
        assert_eq!(map.len(), 0);
        assert!(map.slots().iter().all(|&s| s == NO_SLOT));
        map.reserve(12, 6);
        assert_eq!(map.bytes(), 4 * (12 + 6));
        assert!(map.capacity_bytes() >= map.bytes());
        assert!(map.insert(11, 6));
    }

    /// The capacity against the two formulas it replaces (the waves': floor `MIN_BUFFER_BOXES`;
    /// RCR's: floor the threads), over bounds, item sizes, floors and items.
    #[test]
    fn the_chunk_budget() {
        let waves = |bound: Option<usize>, boxes: usize, box_bytes: usize, min: usize| {
            bound
                .map_or(boxes, |bytes| (bytes / box_bytes.max(1)).max(min))
                .min(boxes)
        };
        let rcr = |bound: Option<usize>, pairs: usize, pair_bytes: usize, threads: usize| {
            bound
                .map_or(pairs, |bytes| {
                    (bytes / pair_bytes.max(1)).max(threads.max(1))
                })
                .min(pairs)
        };
        for bound in [
            None,
            Some(0),
            Some(1),
            Some(1000),
            Some(1 << 20),
            Some(usize::MAX),
        ] {
            for items in [0, 1, 215, 216, 217, 10_000] {
                for item_bytes in [0, 1, 8, 4_000, 1 << 21] {
                    for floor in [0, 1, 4, 216] {
                        let budget = ChunkBudget::new(bound);
                        assert_eq!(
                            budget.capacity(items, item_bytes, floor),
                            waves(bound, items, item_bytes, floor)
                        );
                        assert_eq!(
                            budget.capacity(items, item_bytes, floor.max(1)),
                            rcr(bound, items, item_bytes, floor)
                        );
                    }
                }
            }
        }
        let mut budget = ChunkBudget::new(None);
        budget.record(5);
        budget.record(3);
        assert_eq!(budget.peak, 5);
    }
}
