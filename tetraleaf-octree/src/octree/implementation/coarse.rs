//! The replicated coarse tree, built by weight from the root, the redistribution of the keys
//! to their owners and the local tree (Helmholtz CHA.8, moved from `implementation.rs`
//! unchanged): [`compute_coarse_tree`], [`redistribute_with_respect_to_coarse_tree`],
//! [`create_local_tree`].

use super::{
    CommunicatorCollectives, DEEPEST_LEVEL, MortonKey, OctreeOptions, PartitionWeight,
    SystemOperation, is_linear_tree, izip, morton, sort_to_bins, sparse_all_to_allv,
};
// Named by intra-doc links only.
#[cfg(doc)]
use super::{route_keys, tree_bins};

/// Build the coarse tree by weight from the root, replicated on every rank (design
/// O1, docs/design/distributed-fmm.md §3.2).
///
/// Starting from the root, every round counts for each block `b` the distinct keys
/// under it, `d(b)`, and its weight `w(b)` (every input key under it, duplicates
/// included, from the multiplicities, or `d(b)` with
/// [`PartitionWeight::DistinctKeys`]), sums both over the ranks in one all-reduce,
/// and splits into its eight children every block with `w(b) > W / (k P)`,
/// `d(b) > max_fine_keys` and a level below `max_level` ([`refine_heavy_blocks`]).
/// It stops when no block splits. The blocks are then 2:1 balanced serially; if
/// that changes them, one more all-reduce weighs the balanced blocks. The one-rank
/// tree splits exactly the boxes with more than `max_fine_keys` distinct keys
/// above `max_level`, so every block is a node of it. The blocks and weights
/// depend only on the global counts, so they do not depend on how the keys are
/// distributed over the ranks.
///
/// Every rank holds the same counts after each all-reduce, so the number of rounds
/// is the same on every rank, and a rank without keys enters each round with zero
/// counts. On one rank the coarse tree is the root and nothing is communicated.
/// # Parameters
///
/// - `linear_keys`: This rank's share of the linearized keys, from [`route_keys`]:
///   sorted, distinct, and every distinct key on exactly one rank.
/// - `multiplicities`: The copies of each linearized key passed to
///   [`crate::Octree::new`] over all ranks.
/// - `options`: The construction options: `max_level`, `max_fine_keys`, the
///   partition weight and the block refinement factor.
/// - `comm`: Communicator whose ranks enter this collective phase.
///
/// # Returns
///
/// The blocks, a complete, linear and 2:1 balanced tree no deeper than `max_level`,
/// and the global weight of each block, the same on every rank.
///
/// # Collective operation
///
/// On more than one rank, one all-reduce per round and at most one after balancing;
/// every rank must enter.
///
/// # Examples
///
/// ```ignore
/// // This call is illustrative; `implementation` is private to the crate.
/// let comm = mpi::topology::SimpleCommunicator::self_comm();
/// let keys = vec![morton::deepest_first()];
/// let (blocks, weights) = compute_coarse_tree(&keys, &[2], OctreeOptions::default(), &comm);
/// assert_eq!((blocks, weights), (vec![morton::root()], vec![2]));
/// ```
pub fn compute_coarse_tree<C: CommunicatorCollectives>(
    linear_keys: &[MortonKey],
    multiplicities: &[u64],
    options: OctreeOptions,
    comm: &C,
) -> (Vec<MortonKey>, Vec<u64>) {
    debug_assert!(is_linear_tree(linear_keys, comm));
    debug_assert_eq!(linear_keys.len(), multiplicities.len());

    // On a single node a complete coarse tree is simply the root.
    if comm.size() == 1 {
        return (vec![morton::root()], vec![multiplicities.iter().sum()]);
    }

    let max_level = options.max_level().min(DEEPEST_LEVEL as usize);
    let shares = options.block_refinement().max(1) as u64 * comm.size() as u64;
    let weight = options.partition_weight();

    let mut blocks = vec![morton::root()];
    let weights = loop {
        let (distinct, weights) =
            global_block_counts(linear_keys, multiplicities, weight, &blocks, comm);
        match refine_heavy_blocks(
            &blocks,
            &distinct,
            &weights,
            shares,
            options.max_fine_keys(),
            max_level,
        ) {
            Some(refined) => blocks = refined,
            None => break weights,
        }
    };

    // Balancing only refines, and the blocks are replicated, so every rank takes the
    // same branch.
    let balanced = morton::balance(&blocks, morton::root());
    let weights = if balanced == blocks {
        weights
    } else {
        blocks = balanced;
        global_block_counts(linear_keys, multiplicities, weight, &blocks, comm).1
    };
    debug_assert!(morton::is_complete_linear_and_balanced(&blocks));
    (blocks, weights)
}

/// Count the distinct keys and the weight under each block, summed over the ranks.
///
/// # Parameters
///
/// - `linear_keys`: This rank's sorted distinct keys, counted as `d(b)`.
/// - `multiplicities`: The copies of each key, summed as `w(b)` with
///   [`PartitionWeight::Keys`].
/// - `weight`: What a block weighs: its keys with their copies, or `d(b)`.
/// - `blocks`: The replicated, sorted, complete blocks.
/// - `comm`: Communicator whose ranks enter this collective phase.
///
/// # Returns
///
/// `(d, w)`, one entry per block each, the same on every rank.
///
/// # Collective operation
///
/// One all-reduce (sum) of `2 len(blocks)` values; every rank must enter.
///
/// # Examples
///
/// ```ignore
/// // This call is illustrative; `implementation` is private to the crate.
/// let comm = mpi::topology::SimpleCommunicator::self_comm();
/// let keys = vec![morton::deepest_first()];
/// let (d, w) = global_block_counts(&keys, &[3], PartitionWeight::Keys, &[morton::root()], &comm);
/// ```
fn global_block_counts<C: CommunicatorCollectives>(
    linear_keys: &[MortonKey],
    multiplicities: &[u64],
    weight: PartitionWeight,
    blocks: &[MortonKey],
    comm: &C,
) -> (Vec<u64>, Vec<u64>) {
    let nblocks = blocks.len();
    let (distinct, copies) = local_block_counts(linear_keys, multiplicities, blocks);
    let mut local = distinct;
    match weight {
        PartitionWeight::Keys => local.extend(copies),
        PartitionWeight::DistinctKeys => local.extend_from_within(..),
    }
    let mut global = vec![0u64; 2 * nblocks];
    comm.all_reduce_into(&local, &mut global, SystemOperation::sum());
    let weights = global.split_off(nblocks);
    (global, weights)
}

/// Count for each block the sorted distinct keys under it and their copies.
///
/// Both slices are sorted and the descendants of a block are contiguous in Morton
/// order, so a single merge pass suffices, as in [`local_coarse_tree_weights`].
/// # Parameters
///
/// - `linear_keys`: Sorted distinct finest-level keys, each descending from exactly
///   one block.
/// - `multiplicities`: The copies of each key.
/// - `blocks`: Sorted, non-overlapping blocks covering every key.
///
/// # Returns
///
/// The keys under each block and the sum of their copies.
///
/// # Examples
///
/// ```ignore
/// // This call is illustrative; `implementation` is private to the crate.
/// let (d, w) = local_block_counts(&[morton::deepest_first()], &[3], &[morton::root()]);
/// assert_eq!((d, w), (vec![1], vec![3]));
/// ```
pub(crate) fn local_block_counts(
    linear_keys: &[MortonKey],
    multiplicities: &[u64],
    blocks: &[MortonKey],
) -> (Vec<u64>, Vec<u64>) {
    let mut distinct = vec![0; blocks.len()];
    let mut copies = vec![0; blocks.len()];
    let mut keys = izip!(linear_keys, multiplicities).peekable();
    for (d, w, &block) in izip!(distinct.iter_mut(), copies.iter_mut(), blocks) {
        while let Some((_, &count)) = keys.next_if(|&(&key, _)| morton::is_ancestor(block, key)) {
            *d += 1;
            *w += count;
        }
    }
    debug_assert!(
        keys.peek().is_none(),
        "every key must descend from a block of the complete coarse tree"
    );
    (distinct, copies)
}

/// Split every heavy, splittable block into its eight children (one round of O1).
///
/// A block is split when it weighs more than `W / shares` (`W` the total weight),
/// holds more than `max_fine_keys` distinct keys and lies above `max_level`. The
/// one-rank tree refines every box with more than `max_fine_keys` distinct keys
/// above `max_level`, so the children of a split block are nodes of it too.
/// # Parameters
///
/// - `blocks`: Sorted, complete blocks.
/// - `distinct`: Distinct keys under each block, `d(b)`.
/// - `weights`: Weight of each block, `w(b)`.
/// - `shares`: The refinement factor times the number of ranks, `k P`.
/// - `max_fine_keys`: The leaf criterion of the tree: a block with at most this
///   many distinct keys is a leaf of the one-rank tree and stays whole.
/// - `max_level`: The deepest level a block may have.
///
/// # Returns
///
/// The refined blocks, sorted and complete, or `None` when no block splits.
///
/// # Examples
///
/// ```ignore
/// // This call is illustrative; `implementation` is private to the crate.
/// let refined = refine_heavy_blocks(&[morton::root()], &[2], &[2], 2, 1, 16);
/// assert_eq!(refined.unwrap(), morton::children(morton::root()).unwrap().to_vec());
/// ```
pub(crate) fn refine_heavy_blocks(
    blocks: &[MortonKey],
    distinct: &[u64],
    weights: &[u64],
    shares: u64,
    max_fine_keys: usize,
    max_level: usize,
) -> Option<Vec<MortonKey>> {
    debug_assert!(blocks.len() == distinct.len() && blocks.len() == weights.len());
    let total: u128 = weights.iter().map(|&weight| weight as u128).sum();
    let splits = |(&block, &distinct, &weight): (&MortonKey, &u64, &u64)| {
        weight as u128 * shares as u128 > total
            && distinct > max_fine_keys as u64
            && morton::level(block) < max_level
    };
    if !izip!(blocks, distinct, weights).any(splits) {
        return None;
    }
    let mut refined = Vec::with_capacity(blocks.len() + 7 * blocks.len());
    for entry in izip!(blocks, distinct, weights) {
        if splits(entry) {
            refined
                .extend(morton::children(*entry.0).expect("a block above max_level has children"));
        } else {
            refined.push(*entry.0);
        }
    }
    Some(refined)
}

/// Count for each coarse block how many of the sorted keys descend from it.
///
/// Both slices are sorted and the descendants of a block are contiguous in Morton
/// order, so a single merge pass suffices.
/// # Parameters
///
/// - `sorted_keys`: Sorted finest-level keys, each descending from exactly one block.
/// - `coarse_tree`: Sorted, non-overlapping blocks covering every key.
///
/// # Examples
///
/// ```ignore
/// // This call is illustrative; `implementation` is private to the crate.
/// let blocks = morton::children(morton::root()).unwrap();
/// assert_eq!(local_coarse_tree_weights(&[morton::deepest_first()], &blocks)[0], 1);
/// ```
pub(crate) fn local_coarse_tree_weights(
    sorted_keys: &[MortonKey],
    coarse_tree: &[MortonKey],
) -> Vec<usize> {
    let mut weights = vec![0; coarse_tree.len()];
    let mut keys = sorted_keys.iter().copied().peekable();
    for (weight, &block) in izip!(weights.iter_mut(), coarse_tree) {
        while keys
            .next_if(|&key| morton::is_ancestor(block, key))
            .is_some()
        {
            *weight += 1;
        }
    }
    debug_assert!(
        keys.peek().is_none(),
        "every key must descend from a block of the complete coarse tree"
    );
    weights
}

/// Redistribute sorted keys to the ranks that own them.
///
/// Every key goes to the last rank whose bound is at most the key, the owner of
/// [`crate::Octree::owner_rank`]; a rank without blocks receives nothing.
/// # Parameters
///
/// - `linear_keys`: Locally held sorted, non-overlapping Morton keys, each one a
///   coarse block or a descendant of one.
/// - `coarse_tree_bounds`: The partition bounds of every rank, from [`tree_bins`].
/// - `comm`: Communicator whose ranks enter this collective phase.
///
/// # Collective operation
///
/// One sparse exchange on more than one rank (rlst's `sparse_all_to_allv`: a message to
/// each rank with keys, a non-blocking barrier and one all-reduce; no all-to-all of
/// counts, S5); every rank must enter.
///
/// # Examples
///
/// ```ignore
/// // This call is illustrative; `implementation` is private to the crate.
/// let comm = mpi::topology::SimpleCommunicator::self_comm();
/// let keys = vec![morton::deepest_first()];
/// let redistributed = redistribute_with_respect_to_coarse_tree(&keys, &[morton::root()], &comm);
/// ```
pub fn redistribute_with_respect_to_coarse_tree<C: CommunicatorCollectives>(
    linear_keys: &[MortonKey],
    coarse_tree_bounds: &[MortonKey],
    comm: &C,
) -> Vec<MortonKey> {
    if comm.size() == 1 {
        return linear_keys.to_vec();
    }

    // The keys and the bounds are both sorted, so one pass counts the keys of each
    // rank. Repeated bounds (ranks without blocks) select the last of them.
    let rank_counts = sort_to_bins(linear_keys, coarse_tree_bounds);
    let (_in_counts, result) = sparse_all_to_allv(comm, &rank_counts, linear_keys);

    // A rank whose blocks contain no keys, or that has no blocks, receives nothing.

    #[cfg(debug_assertions)]
    {
        // Check that the result array is sorted, and that every key is owned here.
        use rlst::distributed_tools::array_tools::is_sorted_array;
        debug_assert!(is_sorted_array(&result, comm));
        let rank = comm.rank() as usize;
        debug_assert!(
            sort_to_bins(&result, coarse_tree_bounds)
                .iter()
                .enumerate()
                .all(|(owner, &count)| owner == rank || count == 0)
        );
    }

    result
}

/// Return a complete tree generated from local keys and associated coarse keys.
///
/// The coarse keys are refined until the maximum level is reached or until each coarse key
/// is the ancestor of at most `max_keys` fine keys and, if it is the ancestor of any, lies
/// at `min_level` or below.
/// It is assumed that the level of the fine keys is at least as large as `max_level`.
/// # Parameters
///
/// - `sorted_fine_keys`: Sorted local finest-level keys to distribute among `coarse_keys`.
/// - `coarse_keys`: Sorted local coarse-tree leaves that bound refinement.
/// - `max_level`: Finest permitted leaf level.
/// - `max_keys`: Refinement target: leaves split while they contain more keys.
/// - `min_level`: Leaves that contain a key split while they lie above this level
///   ([`crate::octree::OctreeOptions::with_min_leaf_level`]); zero adds no condition.
///
/// # Examples
///
/// ```ignore
/// // This call is illustrative; `implementation` is private to the crate.
/// let comm = mpi::topology::SimpleCommunicator::self_comm();
/// let fine = vec![morton::deepest_first(), morton::from_index_and_level([1, 0, 0], 16)];
/// let coarse = vec![morton::root()];
/// let leaves = create_local_tree(&fine, &coarse, 16, 1, 0);
/// assert!(leaves.iter().all(|&key| key != morton::root()));
/// ```
pub fn create_local_tree(
    sorted_fine_keys: &[MortonKey],
    coarse_keys: &[MortonKey],
    mut max_level: usize,
    max_keys: usize,
    min_level: usize,
) -> Vec<MortonKey> {
    if max_level > DEEPEST_LEVEL as usize {
        max_level = DEEPEST_LEVEL as usize;
    }

    // We split the sorted fine keys into subslices so that each subslice
    // is associated with a coarse slice.

    let bins = coarse_keys.to_vec();

    let counts = sort_to_bins(sorted_fine_keys, &bins);

    // We now know how many fine keys are associated with each coarse block. We iterate
    // through and locally refine for each block that requires it.

    let mut remainder = sorted_fine_keys;
    let mut refined_keys = Vec::<MortonKey>::new();

    for (&count, &coarse_key) in izip!(counts.iter(), coarse_keys.iter()) {
        let current;
        (current, remainder) = remainder.split_at(count);
        let level = morton::level(coarse_key);
        if level < max_level
            && (current.len() > max_keys || (level < min_level && !current.is_empty()))
        {
            // We need to refine the current split.
            refined_keys.extend_from_slice(
                create_local_tree(
                    current,
                    morton::children(coarse_key).unwrap().as_slice(),
                    max_level,
                    max_keys,
                    min_level,
                )
                .as_slice(),
            );
        } else {
            refined_keys.push(coarse_key)
        }
    }

    refined_keys
}
