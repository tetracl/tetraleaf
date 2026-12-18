//! Distributed 2:1 balancing by routing the closure along the partition bounds (S4,
//! docs/design/scale-out.md §7.1; Helmholtz CHA.8, moved from `implementation.rs` unchanged):
//! [`balance`], [`balance_closure`], [`first_finest_descendant`].

use super::{
    CommunicatorCollectives, DEEPEST_LEVEL, HashSet, Itertools, LEVEL_MASK, MortonKey,
    deepest_level, morton, rank_counts, sparse_all_to_allv,
};
// Read by `balance`'s debug assertion alone.
#[cfg(debug_assertions)]
use super::owner_rank_for_key;
// Named by intra-doc links only.
#[cfg(doc)]
use super::tree_bins;

/// Balance a distributed tree, without a sort (S4, docs/design/scale-out.md §7.1).
///
/// Every rank builds the 2:1 closure of its own keys ([`balance_closure`]) and
/// linearizes it locally. It then routes each remaining key to the rank whose
/// partition range holds the key's first finest-level descendant
/// ([`first_finest_descendant`]), in one sparse exchange, and every rank linearizes
/// what it receives. The union of the local results is the global linearization
/// of the closure, already distributed by the bounds:
/// - a key coarser than the blocks goes to the rank that owns its first
///   descendant block, whose leaves, or their descendants in the closure, descend
///   from it and go to the same rank, so the key is removed locally as the global
///   linearization removes it;
/// - a key at or below a block lies in that block's range with all its
///   descendants;
/// - duplicates from several ranks land on one rank.
///
/// The result has no key coarser than a block, so every key is owned by this rank
/// as [`crate::Octree::owner_rank`] defines it.
///
/// A rank may hold no keys; it still enters every collective.
/// # Parameters
///
/// - `linear_keys`: Locally held sorted, non-overlapping Morton keys, each a
///   coarse block of this rank or a descendant of one.
/// - `coarse_tree_bounds`: The partition bounds of every rank, from [`tree_bins`].
/// - `comm`: Communicator whose ranks enter this collective phase.
///
/// # Collective operation
///
/// An all-reduce of the deepest level and, on more than one rank and below the
/// root, the sparse exchange of the closure (rlst's `sparse_all_to_allv`, S5); every
/// rank must enter. Debug builds add the collectives of their invariant checks.
///
/// # Examples
///
/// ```ignore
/// // This call is illustrative; `implementation` is private to the crate.
/// let comm = mpi::topology::SimpleCommunicator::self_comm();
/// let balanced = balance(&[morton::root()], &[morton::root()], &comm);
/// ```
pub fn balance<C: CommunicatorCollectives>(
    linear_keys: &[MortonKey],
    coarse_tree_bounds: &[MortonKey],
    comm: &C,
) -> Vec<MortonKey> {
    // Treat the case that the tree is only the root, on one rank: the closure would
    // be empty, as it only iterates up to level 1. The deepest level is global, so
    // every rank takes the same branch, also a rank without keys.

    let deepest_level = deepest_level(linear_keys, comm);
    if deepest_level == 0 {
        return linear_keys.to_vec();
    }

    let closure = morton::linearize(&balance_closure(linear_keys, deepest_level));
    let result = if comm.size() == 1 {
        closure
    } else {
        let counts = rank_counts(&closure, coarse_tree_bounds, |&key| {
            first_finest_descendant(key)
        });
        let (_in_counts, received) = sparse_all_to_allv(comm, &counts, &closure);
        drop(closure);
        morton::linearize(&received)
    };

    #[cfg(debug_assertions)]
    {
        let rank = comm.rank() as usize;
        debug_assert!(
            result
                .iter()
                .all(|&key| owner_rank_for_key(coarse_tree_bounds, key) == Some(rank)),
            "every balanced key must be owned by the rank that holds it"
        );
    }
    debug_assert!(crate::octree::is_complete_linear_and_balanced(
        &result, comm
    ));
    result
}

/// The local 2:1 closure of a rank's keys: for every key, its siblings, and for
/// every parent, the neighbours of the parent, level by level from
/// `deepest_level` up to level 1.
///
/// The closure of the union of the ranks' keys is the union of their closures, so
/// its global linearization is the balanced tree ([`morton::balance`] on one rank).
///
/// # Parameters
///
/// - `linear_keys`: Locally held sorted, non-overlapping Morton keys.
/// - `deepest_level`: The deepest level of the keys over all ranks, at least 1.
///
/// # Returns
///
/// The closure, unsorted, with duplicates.
///
/// # Examples
///
/// ```ignore
/// // This call is illustrative; `implementation` is private to the crate.
/// let octants = morton::children(morton::root()).unwrap();
/// let closure = balance_closure(&octants, 1);
/// assert_eq!(morton::linearize(&closure), octants.to_vec());
/// ```
pub(crate) fn balance_closure(linear_keys: &[MortonKey], deepest_level: usize) -> Vec<MortonKey> {
    // Start with keys at deepest level
    let mut work_list = linear_keys
        .iter()
        .copied()
        .filter(|&key| morton::level(key) == deepest_level)
        .collect_vec();

    let mut result = Vec::<MortonKey>::new();

    // Now go through and make sure that for each key siblings and neighbours of parents are added

    for level in (1..=deepest_level).rev() {
        let mut parents = HashSet::<MortonKey>::new();
        let mut new_work_list = Vec::<MortonKey>::new();
        // We filter the work list by level and also make sure that
        // only one sibling of each of the parents children is added to
        // our current level list.
        for key in work_list.iter() {
            let parent = morton::parent(*key).unwrap();
            if !parents.contains(&parent) {
                parents.insert(parent);
                result.extend_from_slice(morton::siblings(*key).unwrap().as_slice());
                new_work_list.extend_from_slice(
                    morton::neighbours(parent)
                        .iter()
                        .copied()
                        .filter(|&key| morton::is_valid(key))
                        .collect_vec()
                        .as_slice(),
                );
            }
        }
        new_work_list.extend(
            linear_keys
                .iter()
                .copied()
                .filter(|&key| morton::level(key) == level - 1),
        );

        work_list = new_work_list;
    }

    result
}

/// The first finest-level descendant of a key: the finest key at its anchor.
///
/// It places a key of any level in the partition: the rank whose range holds it
/// owns the key's first descendant block, or the block the key lies in.
///
/// # Parameters
///
/// - `key`: A valid Morton key.
///
/// # Examples
///
/// ```ignore
/// // This call is illustrative; `implementation` is private to the crate.
/// assert_eq!(first_finest_descendant(morton::root()), morton::deepest_first());
/// ```
pub(crate) fn first_finest_descendant(key: MortonKey) -> MortonKey {
    // The position bits of a key are those of its anchor on the deepest level, so only
    // the level changes.
    (key & !LEVEL_MASK) | DEEPEST_LEVEL
}
