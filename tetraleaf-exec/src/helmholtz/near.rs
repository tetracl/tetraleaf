//! The V rule's counting of the Helmholtz FMM's build (Helmholtz CH4.0d2, CH4.3b2d,
//! CH2.1d3c2): the decision per V pair or per (parent, source) ([`v_rule`], [`v_group`]),
//! the leaves and V entries of the raised levels before the plan ([`leaf_v_shapes`]), every
//! computed box's V rows before the plan ([`predicted_v_shapes`], Helmholtz CH2.1d3c3) and the
//! operator's buffer sizes from a plan ([`PlanBuffers`]). Crate-private; moved out of the `fmm`
//! module at Helmholtz CHA.7a1 (review 2026-12-03, C12), unchanged.

use std::collections::HashMap;
use std::sync::{Mutex, PoisonError};

use mpi::collective::SystemOperation;
use mpi::traits::CommunicatorCollectives;
use rayon::ThreadPool;
use rayon::prelude::*;
use tetraleaf_node::Node;
use tetraleaf_octree::octree::KeyType;
use tetraleaf_octree::{MortonKey, morton};
use tetraleaf_plan::near::{LeafCounts, VPair};
use tetraleaf_plan::plan::Plan;

use super::LeafVShape;
use crate::helmholtz::node_signatures;
use crate::helmholtz::rules::offset_class;
use tetraleaf_tables::geometry::m2l_offsets;
use tetraleaf_tables::helmholtz::diagonal::CLASS_COUNT;

/// The leaves and V entries of each level `levels` names (Helmholtz CH4.3b2d,
/// [`VRaisedPrice::PerBox`]), on this rank, as [`LeafVShape`] counts them: per local leaf t,
/// its V entries by the per-key rule of `tetraleaf_plan::interaction_manager`, the children of
/// the interior same-level neighbours of t's parent P that are not adjacent to t; under the
/// empty-box rule none for a t without target points, and none for a source box without
/// source points; less the entries between two leaves that `first` converts (the V rule at
/// the per-pair crossover), so the entries a plan of that rule leaves in t's row, and t
/// counted only with one left (`first`: [`v_group`] at the agreed per-pair `crossovers` on a
/// level with waves, the plan's decision). From keys and counts by key, so summed over the
/// ranks it is the one-rank count. The leaves in chunks on `pool` (serially without one),
/// each chunk's candidates found once per parent and filtered per child.
///
/// [`VRaisedPrice::PerBox`]: super::VRaisedPrice::PerBox
pub(super) fn leaf_v_shapes(
    keys: &HashMap<MortonKey, KeyType>,
    counts: Option<&LeafCounts>,
    empty_boxes: bool,
    levels: &[bool],
    crossovers: &[f64],
    pool: Option<&ThreadPool>,
) -> Vec<LeafVShape> {
    let interior = |key: &MortonKey| {
        matches!(
            keys.get(key),
            Some(KeyType::LocalInterior | KeyType::GhostInterior(_) | KeyType::Global)
        )
    };
    let empty = counts.filter(|_| empty_boxes);
    let has_sources =
        |key: MortonKey| empty.is_none_or(|counts| counts.box_sources(key).is_none_or(|n| n > 0));
    let has_targets =
        |key: MortonKey| empty.is_none_or(|counts| counts.box_targets(key).is_none_or(|n| n > 0));
    let is_leaf = |key: &MortonKey| {
        matches!(
            keys.get(key),
            Some(KeyType::LocalLeaf | KeyType::GhostLeaf(_))
        )
    };
    let mut leaves: Vec<MortonKey> = keys
        .iter()
        .filter(|(key, kind)| {
            **kind == KeyType::LocalLeaf && levels.get(morton::level(**key)) == Some(&true)
        })
        .map(|(key, _)| *key)
        .collect();
    // By level, then key: a level's siblings come together, so each parent's candidates once
    // (but at a chunk's start).
    leaves.sort_unstable_by_key(|&key| (morton::level(key), key));
    // One chunk of leaves: its own candidates and its own cache of `v_group`'s parent.
    let chunk = |leaves: &[MortonKey]| -> Vec<LeafVShape> {
        let mut shapes = vec![LeafVShape::default(); levels.len()];
        let mut candidates: Vec<(MortonKey, [usize; 3])> = Vec::new();
        let mut current = None;
        let parent_cache = ParentCache::default();
        // The V rule at the per-pair crossover, as the plan would decide the pair.
        let first = |pair: VPair| {
            counts.is_some_and(|counts| {
                v_group(
                    pair,
                    crossovers[morton::level(pair.target)],
                    (keys, counts),
                    &parent_cache,
                )
            })
        };
        for &leaf in leaves {
            let Some(parent) = morton::parent(leaf) else {
                continue;
            };
            if current != Some(parent) {
                current = Some(parent);
                candidates.clear();
                for neighbour in morton::neighbours(parent)
                    .into_iter()
                    .filter(|&n| morton::is_valid(n) && interior(&n))
                {
                    let Some(children) = morton::children(neighbour) else {
                        continue;
                    };
                    candidates.extend(
                        children
                            .into_iter()
                            .filter(|&c| has_sources(c))
                            .map(|c| (c, morton::decode(c).1)),
                    );
                }
            }
            if !has_targets(leaf) {
                continue;
            }
            let (level, t) = morton::decode(leaf);
            let targets = counts.and_then(|counts| counts.targets(leaf));
            let pairs = candidates
                .iter()
                .filter(|(_, c)| (0..3).any(|i| c[i].abs_diff(t[i]) > 1))
                .filter(|(source, _)| {
                    // A pair between two leaves that the first rule converts leaves the row.
                    let sources = counts.and_then(|counts| counts.sources(*source));
                    match (is_leaf(source), sources, targets) {
                        (true, Some(sources), Some(targets)) => !first(VPair {
                            target: leaf,
                            source: *source,
                            sources,
                            targets,
                        }),
                        _ => true,
                    }
                })
                .count() as u64;
            if pairs > 0 {
                shapes[level].leaves += 1;
                shapes[level].pairs += pairs;
            }
        }
        shapes
    };
    // Chunks of leaves on the pool: sums of integers, so the counts are the serial ones.
    const CHUNK: usize = 1024;
    let sum = |mut a: Vec<LeafVShape>, b: Vec<LeafVShape>| {
        for (a, b) in a.iter_mut().zip(b) {
            a.leaves += b.leaves;
            a.pairs += b.pairs;
        }
        a
    };
    let zero = || vec![LeafVShape::default(); levels.len()];
    match pool {
        Some(pool) => pool.install(|| leaves.par_chunks(CHUNK).map(chunk).reduce(zero, sum)),
        None => leaves.chunks(CHUNK).map(chunk).fold(zero(), sum),
    }
}

/// One level's V rows as a plan of a given V rule would hold them, counted before the plan
/// (Helmholtz CH2.1d3c3, [`predicted_v_shapes`]): the computed boxes, their V entries, those with a
/// V entry and the entries per offset class, each box counted by the rank that computes it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) struct PredictedVShape {
    /// The level's computed boxes (every row, with or without a V entry).
    pub(super) boxes: u64,
    /// Their V entries.
    pub(super) pairs: u64,
    /// The boxes with a V entry.
    pub(super) v_boxes: u64,
    /// The V entries of each offset class (`offset_class`).
    pub(super) class_pairs: [u64; CLASS_COUNT],
}

impl Default for PredictedVShape {
    fn default() -> Self {
        Self {
            boxes: 0,
            pairs: 0,
            v_boxes: 0,
            class_pairs: [0; CLASS_COUNT],
        }
    }
}

/// Every computed box's V rows on each level as the plan of the V rule `crossovers` and `grouped`
/// (`v_rule`) would hold them (Helmholtz CH2.1d3c3: the operator's choice predicted before the plan),
/// counted from keys and counts by key as [`leaf_v_shapes`] counts a leaf's: per local box t (its
/// leaves and interior boxes; the `Global` boxes on `count_global` alone, one rank, so that the sum
/// counts each once, as the plan's owner does), its V entries by the per-key rule, the children of
/// the interior same-level neighbours of t's parent that are not adjacent to t; under the empty-box
/// rule none for a t without target points and none for a source without source points; less the
/// entries between two leaves the rule converts. Summed over the ranks it is the counts a plan of that
/// rule gives `plan_shapes`, but for the boxes it holds as rows: every computed box of the level.
pub(super) fn predicted_v_shapes(
    keys: &HashMap<MortonKey, KeyType>,
    counts: Option<&LeafCounts>,
    empty_boxes: bool,
    (crossovers, grouped): (&[f64], &[bool]),
    count_global: bool,
    pool: Option<&ThreadPool>,
) -> Vec<PredictedVShape> {
    let nlevels = crossovers.len();
    let interior = |key: &MortonKey| {
        matches!(
            keys.get(key),
            Some(KeyType::LocalInterior | KeyType::GhostInterior(_) | KeyType::Global)
        )
    };
    let empty = counts.filter(|_| empty_boxes);
    let has_sources =
        |key: MortonKey| empty.is_none_or(|counts| counts.box_sources(key).is_none_or(|n| n > 0));
    let has_targets =
        |key: MortonKey| empty.is_none_or(|counts| counts.box_targets(key).is_none_or(|n| n > 0));
    let is_leaf = |key: &MortonKey| {
        matches!(
            keys.get(key),
            Some(KeyType::LocalLeaf | KeyType::GhostLeaf(_))
        )
    };
    // The offset index of a V pair from its integer difference (source − target), in table order
    // (CONVENTIONS §3.12).
    let mut offset_index = [[[usize::MAX; 7]; 7]; 7];
    for (i, d) in m2l_offsets().iter().enumerate() {
        offset_index[(d[0] + 3) as usize][(d[1] + 3) as usize][(d[2] + 3) as usize] = i;
    }
    let mut boxes: Vec<MortonKey> = keys
        .iter()
        .filter(|(key, kind)| {
            morton::level(**key) < nlevels
                && match kind {
                    KeyType::LocalLeaf | KeyType::LocalInterior => true,
                    KeyType::Global => count_global,
                    _ => false,
                }
        })
        .map(|(key, _)| *key)
        .collect();
    // By level, then key, as the plan offers its targets: siblings together (`v_group`'s cache).
    boxes.sort_unstable_by_key(|&key| (morton::level(key), key));
    let chunk = |boxes: &[MortonKey]| -> Vec<PredictedVShape> {
        let mut shapes = vec![PredictedVShape::default(); nlevels];
        let mut candidates: Vec<(MortonKey, [usize; 3])> = Vec::new();
        let mut current = None;
        let parent_cache = ParentCache::default();
        for &target in boxes {
            let (level, t) = morton::decode(target);
            shapes[level].boxes += 1;
            let Some(parent) = morton::parent(target) else {
                continue;
            };
            if current != Some(parent) {
                current = Some(parent);
                candidates.clear();
                for neighbour in morton::neighbours(parent)
                    .into_iter()
                    .filter(|&n| morton::is_valid(n) && interior(&n))
                {
                    let Some(children) = morton::children(neighbour) else {
                        continue;
                    };
                    candidates.extend(
                        children
                            .into_iter()
                            .filter(|&c| has_sources(c))
                            .map(|c| (c, morton::decode(c).1)),
                    );
                }
            }
            if !has_targets(target) {
                continue;
            }
            let targets = counts.and_then(|counts| counts.targets(target));
            let target_leaf = is_leaf(&target);
            let mut pairs = 0u64;
            for &(source, c) in candidates
                .iter()
                .filter(|(_, c)| (0..3).any(|i| c[i].abs_diff(t[i]) > 1))
            {
                // A pair between two leaves that the rule converts leaves the row.
                let sources = counts.and_then(|counts| counts.sources(source));
                if let (true, true, Some(sources), Some(targets)) =
                    (target_leaf, is_leaf(&source), sources, targets)
                {
                    let pair = VPair {
                        target,
                        source,
                        sources,
                        targets,
                    };
                    if v_rule(pair, crossovers, grouped, (keys, counts), &parent_cache) {
                        continue;
                    }
                }
                let d: [usize; 3] = core::array::from_fn(|i| (c[i] + 3).wrapping_sub(t[i]));
                let offset = offset_index[d[0]][d[1]][d[2]];
                debug_assert!(offset != usize::MAX, "a V offset");
                shapes[level].class_pairs[offset_class(offset)] += 1;
                pairs += 1;
            }
            if pairs > 0 {
                shapes[level].v_boxes += 1;
                shapes[level].pairs += pairs;
            }
        }
        shapes
    };
    // Chunks on the pool: sums of integers, so the counts are the serial ones (a chunk's start
    // only refills `v_group`'s cache, a function of keys and counts).
    const CHUNK: usize = 1024;
    let sum = |mut a: Vec<PredictedVShape>, b: Vec<PredictedVShape>| {
        for (a, b) in a.iter_mut().zip(b) {
            a.boxes += b.boxes;
            a.pairs += b.pairs;
            a.v_boxes += b.v_boxes;
            for (x, y) in a.class_pairs.iter_mut().zip(b.class_pairs) {
                *x += y;
            }
        }
        a
    };
    let zero = || vec![PredictedVShape::default(); nlevels];
    match pool {
        Some(pool) => pool.install(|| boxes.par_chunks(CHUNK).map(chunk).reduce(zero, sum)),
        None => boxes.chunks(CHUNK).map(chunk).fold(zero(), sum),
    }
}

/// The sizes the operator's buffers take from a plan (Helmholtz CH2.1d3c2: from the second plan
/// where [`YukawaVPrice::Chosen`] builds one).
///
/// [`YukawaVPrice::Chosen`]: super::YukawaVPrice::Chosen
#[derive(Clone, Debug)]
pub(super) struct PlanBuffers {
    /// Under `PlaneWave` the level call's buffers, for each level's boxes, own and ghost.
    pub(super) level_boxes: Vec<usize>,
    /// The Rotation M2L's buffer by pairs, for each level's V pairs and targets with a V row on
    /// this rank (Helmholtz CH4.0i).
    pub(super) rcr_levels: Vec<(usize, usize)>,
    /// The diagonal M2L's fallback (Helmholtz CH4.2b1): each level's distinct V sources on this
    /// rank, own and ghost, the largest count over the ranks.
    pub(super) diagonal_sources: Vec<usize>,
    /// Where the source signatures are formed and counted once per node (Helmholtz CH8.0c2a), each
    /// level's distinct V sources over the node's ranks (the union by key), the largest over the
    /// nodes.
    pub(super) diagonal_node_sources: Option<Vec<usize>>,
    /// The coarsest level whose expansions a V, W or X pair reads on some rank (Helmholtz CH8.3):
    /// a level with a V pair or an X pair into it, or the next finer level of one whose leaves
    /// have a W pair; the smallest over the ranks, the number of levels if there is none.
    pub(super) first_far_level: usize,
}

impl PlanBuffers {
    /// The counts of `plan`, with two all-reduces on `comm` (every rank calls it alike, whatever
    /// the setting, so that the diagonal M2L's levels and the first far level are the same on every
    /// rank: constraints 2 and 9); with `node` (agreed: on every rank or none) also the node's
    /// union of each level's sources, gathered to each node's leader and agreed by a third
    /// all-reduce.
    pub(super) fn of<C: CommunicatorCollectives>(
        plan: &Plan,
        comm: &C,
        node: Option<&Node>,
    ) -> Self {
        let level_boxes: Vec<usize> = (0..plan.index().nlevels())
            .map(|level| plan.index().len(level))
            .collect();
        let rcr_levels: Vec<(usize, usize)> = (0..plan.nlevels())
            .map(|l| {
                let v = plan.level(l).v();
                let targets = v.row_offsets().windows(2).filter(|w| w[1] > w[0]).count();
                (v.len(), targets)
            })
            .collect();
        let local: Vec<u64> = (0..plan.nlevels())
            .map(|l| {
                let v = plan.level(l).v();
                let mut seen = vec![false; plan.index().len(l)];
                let mut count = 0u64;
                for &s in v.sources() {
                    let seen = &mut seen[s as usize];
                    count += u64::from(!*seen);
                    *seen = true;
                }
                count
            })
            .collect();
        let mut summed = vec![0u64; local.len()];
        comm.all_reduce_into(&local[..], &mut summed[..], SystemOperation::max());
        let diagonal_sources: Vec<usize> = summed
            .iter()
            .map(|&c| usize::try_from(c).unwrap_or(usize::MAX))
            .collect();
        let diagonal_node_sources =
            node.map(|node| node_signatures::node_sources(node, plan, comm));
        // The first far level (Helmholtz CH8.3): M2L and P2L read and write the expansions of their
        // own level, M2P the multipoles of the next finer one.
        let nlevels = plan.nlevels();
        let local = (0..nlevels)
            .filter_map(|l| {
                let lists = plan.level(l);
                if !lists.v().is_empty() || !lists.x().is_empty() {
                    Some(l)
                } else {
                    (!lists.w().is_empty()).then_some(l + 1)
                }
            })
            .min()
            .unwrap_or(nlevels) as u64;
        let mut first_far_level = 0u64;
        comm.all_reduce_into(&local, &mut first_far_level, SystemOperation::min());
        Self {
            level_boxes,
            rcr_levels,
            diagonal_sources,
            diagonal_node_sources,
            first_far_level: usize::try_from(first_far_level).unwrap_or(nlevels),
        }
    }
}

/// The V rule's decision for `pair` (Helmholtz CH4.0d2): on a level that `grouped` names (one
/// whose M2L may be or is the exponential one) per (parent, source) by [`v_group`] at the
/// level's crossover, without counts never; elsewhere per pair, n_s n_t below the crossover.
pub(super) fn v_rule(
    pair: VPair,
    crossovers: &[f64],
    grouped: &[bool],
    (keys, counts): (&HashMap<MortonKey, KeyType>, Option<&LeafCounts>),
    parent: &ParentCache,
) -> bool {
    let level = morton::level(pair.target);
    if grouped[level] {
        counts.is_some_and(|counts| v_group(pair, crossovers[level], (keys, counts), parent))
    } else {
        ((pair.sources * pair.targets) as f64) < crossovers[level]
    }
}

/// What [`ParentCache`] keeps of a parent P: its key, its leaf mask and n_P.
type ParentEntry = (MortonKey, u8, Option<usize>);

/// The slots of a [`ParentCache`]: one for the calling thread and one per thread of a pool of
/// up to 256 threads (a larger pool's threads share slots, which costs hits only).
const PARENT_SLOTS: usize = 257;

/// [`v_group`]'s cache of the last parent's leaf mask and target count, one slot per thread
/// (the calling thread's, and each of the build's pool threads by `rayon::current_thread_index`),
/// so that the plan's build on a pool (`PlanRules::pool`, Helmholtz CH4.0k), which offers each
/// range of a level's targets in key order on one thread, keeps the serial build's hits. A pure
/// memo: every decision is the same with or without it, on any thread.
pub(super) struct ParentCache {
    slots: Box<[Mutex<Option<ParentEntry>>]>,
}

impl Default for ParentCache {
    fn default() -> Self {
        Self {
            slots: (0..PARENT_SLOTS).map(|_| Mutex::new(None)).collect(),
        }
    }
}

impl ParentCache {
    /// This thread's slot.
    fn slot(&self) -> &Mutex<Option<ParentEntry>> {
        let i = rayon::current_thread_index().map_or(0, |i| i + 1);
        &self.slots[i % self.slots.len()]
    }

    /// The entry this thread cached last.
    fn get(&self) -> Option<ParentEntry> {
        *self.slot().lock().unwrap_or_else(PoisonError::into_inner)
    }

    /// Cache `entry` for this thread.
    fn set(&self, entry: ParentEntry) {
        *self.slot().lock().unwrap_or_else(PoisonError::into_inner) = Some(entry);
    }
}

/// The V rule's decision for `pair` on a level with waves (Helmholtz CH4.0d2): the
/// exponential M2L's merge and shift serves each source s of a parent P's slots to every
/// child of P whose V list holds it (geometric masks), so a pair cannot convert alone. The
/// decision is once per (P, s), the same for each child t of P that reads s: they convert
/// if every such child is a leaf and n_s n_P < `crossover` m_s, with n_P the target points
/// of P's subtree and m_s the children reading s (n_P / m_s bounds the mean target count
/// of those children). From keys and counts by key, so every rank decides as one rank.
/// `parent` caches P's leaf mask and n_P for the next pair: the plan offers a target's V
/// entries, and the targets of a level, in key order, so siblings come together.
pub(super) fn v_group(
    pair: VPair,
    crossover: f64,
    (keys, counts): (&HashMap<MortonKey, KeyType>, &LeafCounts),
    parent: &ParentCache,
) -> bool {
    let Some(p) = morton::parent(pair.target) else {
        return false;
    };
    let (leaves, targets) =
        match parent.get() {
            Some((key, leaves, targets)) if key == p => (leaves, targets),
            _ => {
                let Some(children) = morton::children(p) else {
                    return false;
                };
                // Every sibling of a local leaf is held (it touches the leaf), and so are P's
                // counts (P is local or a top-tree key): a gap would decide unlike one rank.
                debug_assert!(
                    children.iter().all(|child| keys.contains_key(child)),
                    "the siblings of a local leaf are held"
                );
                let leaves = children.iter().enumerate().fold(0u8, |mask, (o, child)| {
                    match keys.get(child) {
                        Some(KeyType::LocalLeaf | KeyType::GhostLeaf(_)) => mask | (1 << o),
                        _ => mask,
                    }
                });
                let targets = counts.box_targets(p);
                debug_assert!(
                    targets.is_some(),
                    "the target count of a local leaf's parent"
                );
                parent.set((p, leaves, targets));
                (leaves, targets)
            }
        };
    let Some(targets) = targets else {
        return false;
    };
    // The cheap bound first: at most eight children read s.
    let n = (pair.sources * targets) as f64;
    if n >= 8.0 * crossover {
        return false;
    }
    // s's parent is a neighbour of P, so s is in the V list of every child of P it does
    // not touch.
    let (_, s) = morton::decode(pair.source);
    let Some(children) = morton::children(p) else {
        return false;
    };
    let mut readers = 0u8;
    for (o, &child) in children.iter().enumerate() {
        let (_, c) = morton::decode(child);
        if (0..3).any(|i| c[i].abs_diff(s[i]) > 1) {
            readers |= 1 << o;
        }
    }
    readers & !leaves == 0 && n < crossover * f64::from(readers.count_ones())
}
