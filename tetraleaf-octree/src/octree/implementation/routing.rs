//! The key routing by weight, which linearizes the input keys without a sort (S4,
//! docs/design/scale-out.md §7.1; Helmholtz CHA.8, moved from `implementation.rs` unchanged):
//! [`KeyCount`], [`route_keys`] and their helpers.

use super::{
    CommunicatorCollectives, DEEPEST_LEVEL, Equivalence, Itertools, MortonKey, OctreeOptions,
    SystemOperation, all_to_allv, communicate_back, local_coarse_tree_weights, morton,
    partition_blocks, refine_heavy_blocks, tree_bins,
};
// Named by intra-doc links only.
#[cfg(doc)]
use super::{compute_coarse_tree, sort_to_bins};

/// A distinct finest-level key and its number of copies, as the key routing sends
/// it (S4, docs/design/scale-out.md §7.1).
#[derive(Copy, Clone, Debug, Default, Equivalence, PartialEq, Eq)]
pub(crate) struct KeyCount {
    /// The key.
    pub(crate) key: MortonKey,
    /// The copies of the key, on the sending rank or, after the merge, on all ranks.
    pub(crate) count: u64,
}

/// Route the input keys to provisional owners by weight, without a sort (S4,
/// docs/design/scale-out.md §7.1).
///
/// Sorts this rank's keys once, duplicates kept. Starting from the root, every
/// round counts the keys under each provisional block in one merge pass, sums the
/// counts over the ranks in one all-reduce, and splits every block heavier than
/// `W / (k P)` and above `max_level` ([`weight_rounds`]): O1's round with the
/// weight rule alone. The blocks are cut at the nearest boundaries
/// ([`partition_blocks`]), and every rank sends its keys, deduplicated, as
/// (key, multiplicity) pairs to the owners of their blocks in one all-to-all-v.
/// Each rank merges the sorted runs it receives and sums the multiplicities
/// ([`merge_key_counts`]). Every copy of a key is then on one rank, and the
/// distinct keys are the linearized keys: the input keys are all on the deepest
/// level, so linearizing is deduplication.
///
/// The provisional blocks only balance the key move; [`compute_coarse_tree`]
/// builds the coarse tree from the routed keys as before.
///
/// # Parameters
///
/// - `fine_keys`: The keys this rank passed to [`crate::Octree::new`], in any order,
///   duplicates included.
/// - `options`: The construction options: `max_level` and the block refinement
///   factor `k`.
/// - `comm`: Communicator whose ranks enter this collective phase.
///
/// # Returns
///
/// This rank's share of the linearized keys, sorted, distinct and every distinct
/// key on exactly one rank, and the copies of each over all ranks.
///
/// # Collective operation
///
/// On more than one rank, one all-reduce per round and the all-to-all-v of the
/// pairs (with its all-to-all of counts); every rank must enter. Debug builds add a
/// check that the routed keys are distinct across the ranks. On one rank nothing
/// is communicated.
///
/// # Examples
///
/// ```ignore
/// // This call is illustrative; `implementation` is private to the crate.
/// let comm = mpi::topology::SimpleCommunicator::self_comm();
/// let key = morton::deepest_first();
/// let (keys, copies) = route_keys(&[key, key], OctreeOptions::default(), &comm);
/// assert_eq!((keys, copies), (vec![key], vec![2]));
/// ```
pub fn route_keys<C: CommunicatorCollectives>(
    fine_keys: &[MortonKey],
    options: OctreeOptions,
    comm: &C,
) -> (Vec<MortonKey>, Vec<u64>) {
    // The one local sort: the rounds count these keys, and their runs of equal keys
    // are the pairs.
    let mut sorted_keys = fine_keys.to_vec();
    sorted_keys.sort_unstable();

    let routed = if comm.size() == 1 {
        count_duplicates(&sorted_keys)
    } else {
        let size = comm.size() as usize;
        let max_level = options.max_level().min(DEEPEST_LEVEL as usize);
        let shares = options.block_refinement().max(1) as u64 * size as u64;
        let (blocks, weights) = weight_rounds(shares, max_level, |blocks| {
            let local = local_coarse_tree_weights(&sorted_keys, blocks)
                .into_iter()
                .map(|count| count as u64)
                .collect_vec();
            let mut global = vec![0u64; blocks.len()];
            comm.all_reduce_into(&local, &mut global, SystemOperation::sum());
            global
        });
        let bounds = tree_bins(&blocks, &partition_blocks(&weights, size));

        let pairs = count_duplicates(&sorted_keys);
        drop(sorted_keys);
        let counts = rank_counts(&pairs, &bounds, |pair| pair.key);
        let (run_lengths, received) = all_to_allv(comm, &counts, &pairs);
        drop(pairs);
        let routed = merge_key_counts(&received, &run_lengths);
        debug_assert!(is_distinct_across_ranks(
            &routed.iter().map(|pair| pair.key).collect_vec(),
            comm
        ));
        routed
    };
    routed
        .into_iter()
        .map(|pair| (pair.key, pair.count))
        .unzip()
}

/// Refine provisional blocks by weight alone, from the root (the rounds of
/// [`route_keys`]).
///
/// Every round asks `global_weights` for the weight of each block and splits every
/// block that weighs more than `W / shares` and lies above `max_level` into its
/// eight children, until no block splits. It is O1's round
/// ([`refine_heavy_blocks`]) without the distinct-key rule, which needs the keys
/// deduplicated first.
///
/// # Parameters
///
/// - `shares`: The refinement factor times the number of ranks, `k P`.
/// - `max_level`: The deepest level a block may have.
/// - `global_weights`: The weight of each of the given sorted, complete blocks,
///   summed over the ranks; called once per round.
///
/// # Returns
///
/// The blocks, sorted and complete, and their weights.
///
/// # Examples
///
/// ```ignore
/// // This call is illustrative; `implementation` is private to the crate.
/// let (blocks, weights) = weight_rounds(1, 16, |blocks| vec![5; blocks.len()]);
/// assert_eq!((blocks, weights), (vec![morton::root()], vec![5]));
/// ```
pub(crate) fn weight_rounds(
    shares: u64,
    max_level: usize,
    mut global_weights: impl FnMut(&[MortonKey]) -> Vec<u64>,
) -> (Vec<MortonKey>, Vec<u64>) {
    let mut blocks = vec![morton::root()];
    loop {
        let weights = global_weights(&blocks);
        // With the weights as the distinct counts and `max_fine_keys` 0 the
        // distinct-key rule always holds for a block heavier than `W / shares`,
        // which weighs at least one key: only the weight and the level decide.
        match refine_heavy_blocks(&blocks, &weights, &weights, shares, 0, max_level) {
            Some(refined) => blocks = refined,
            None => return (blocks, weights),
        }
    }
}

/// Collapse the runs of equal keys of a sorted slice into (key, multiplicity) pairs.
///
/// # Parameters
///
/// - `sorted_keys`: Sorted keys, duplicates allowed.
///
/// # Returns
///
/// One pair per distinct key, in order.
///
/// # Examples
///
/// ```ignore
/// // This call is illustrative; `implementation` is private to the crate.
/// let pairs = count_duplicates(&[1, 1, 2]);
/// assert_eq!(pairs, vec![KeyCount { key: 1, count: 2 }, KeyCount { key: 2, count: 1 }]);
/// ```
pub(crate) fn count_duplicates(sorted_keys: &[MortonKey]) -> Vec<KeyCount> {
    sorted_keys
        .chunk_by(|a, b| a == b)
        .map(|run| KeyCount {
            key: run[0],
            count: run.len() as u64,
        })
        .collect()
}

/// Merge sorted runs of (key, multiplicity) pairs, summing the multiplicities of
/// equal keys.
///
/// # Parameters
///
/// - `runs`: The runs one after another, as an all-to-all-v receives them; each
///   run sorted by key and distinct.
/// - `run_lengths`: The length of each run; runs may be empty.
///
/// # Returns
///
/// The pairs of all runs, sorted by key and distinct, with the summed copies.
///
/// # Examples
///
/// ```ignore
/// // This call is illustrative; `implementation` is private to the crate.
/// let pair = |key, count| KeyCount { key, count };
/// let merged = merge_key_counts(&[pair(1, 2), pair(1, 3), pair(4, 1)], &[1, 0, 2]);
/// assert_eq!(merged, vec![pair(1, 5), pair(4, 1)]);
/// ```
pub(crate) fn merge_key_counts(runs: &[KeyCount], run_lengths: &[usize]) -> Vec<KeyCount> {
    debug_assert_eq!(run_lengths.iter().sum::<usize>(), runs.len());
    let mut rest = runs;
    let mut slices = Vec::with_capacity(run_lengths.len());
    for &length in run_lengths {
        let (run, tail) = rest.split_at(length);
        debug_assert!(run.iter().tuple_windows().all(|(a, b)| a.key < b.key));
        slices.push(run.iter().copied());
        rest = tail;
    }
    slices
        .into_iter()
        .kmerge_by(|a, b| a.key < b.key)
        .coalesce(|a, b| {
            if a.key == b.key {
                Ok(KeyCount {
                    key: a.key,
                    count: a.count + b.count,
                })
            } else {
                Err((a, b))
            }
        })
        .collect()
}

/// Count the items of a sorted slice per rank by the partition bounds.
///
/// An item goes to the last rank whose bound is at most its position, as with
/// [`sort_to_bins`]: repeated bounds (ranks without blocks) select the last of them.
/// One binary search per rank.
///
/// # Parameters
///
/// - `sorted`: Items whose positions do not decrease, none before the first bound.
/// - `bounds`: The partition bounds of every rank, from [`tree_bins`].
/// - `position`: The finest-level key that places an item.
///
/// # Returns
///
/// The number of items for each rank.
///
/// # Examples
///
/// ```ignore
/// // This call is illustrative; `implementation` is private to the crate.
/// assert_eq!(rank_counts(&[1, 3, 3, 9], &[0, 3, 3, 8], |&key| key), vec![1, 0, 2, 1]);
/// ```
pub(crate) fn rank_counts<T>(
    sorted: &[T],
    bounds: &[MortonKey],
    position: impl Fn(&T) -> MortonKey,
) -> Vec<usize> {
    let starts = bounds
        .iter()
        .map(|&bound| sorted.partition_point(|item| position(item) < bound))
        .chain(std::iter::once(sorted.len()))
        .collect_vec();
    debug_assert!(
        starts[0] == 0,
        "every item must lie at or after the first bound"
    );
    starts.iter().tuple_windows().map(|(a, b)| b - a).collect()
}

/// Return true on every rank if no rank's last key reaches the first key of the
/// next rank with keys: the keys are distinct across the ranks.
///
/// # Parameters
///
/// - `sorted_keys`: This rank's sorted keys.
/// - `comm`: Communicator whose ranks enter this collective phase.
///
/// # Collective operation
///
/// The all-gathers of `communicate_back` and one all-reduce; every rank must enter.
/// Used in debug checks only.
///
/// # Examples
///
/// ```ignore
/// // This call is illustrative; `implementation` is private to the crate.
/// let comm = mpi::topology::SimpleCommunicator::self_comm();
/// assert!(is_distinct_across_ranks(&[1, 2], &comm));
/// ```
fn is_distinct_across_ranks<C: CommunicatorCollectives>(
    sorted_keys: &[MortonKey],
    comm: &C,
) -> bool {
    let distinct = match (sorted_keys.last(), communicate_back(sorted_keys, comm)) {
        (Some(&last), Some(next)) => last < next,
        _ => true,
    };
    let mut all_distinct = false;
    comm.all_reduce_into(&distinct, &mut all_distinct, SystemOperation::logical_and());
    all_distinct
}
