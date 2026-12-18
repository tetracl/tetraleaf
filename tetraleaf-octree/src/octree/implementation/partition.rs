//! The cuts of the weighted blocks (Helmholtz CHA.8, moved from `implementation.rs` unchanged):
//! the nearest-boundary cut [`partition_blocks`], the second cut's helpers (Phase 5S T7: the
//! weights scaled to integers, gathered, and the leaves moved) and the partition bounds
//! [`tree_bins`].

use super::{
    CommunicatorCollectives, Itertools, MortonKey, PartitionMut, first_finest_descendant, morton,
    owner_rank_for_key, rank_counts, sparse_all_to_allv,
};

/// Cut weighted blocks into `size` contiguous ranges at the nearest block boundaries
/// (design O3, docs/design/distributed-fmm.md §3.2).
///
/// Returns `size + 1` boundaries; range `p` is `bounds[p]..bounds[p + 1]`. With `W`
/// the total weight, boundary `p` (`0 < p < size`) is the block boundary, at or
/// after boundary `p - 1`, whose prefix weight is closest to `W p / size`; of equally
/// close boundaries it takes the last. Each boundary is then within half the
/// heaviest block of its target, so no range weighs more than `W / size` plus the
/// heaviest block. Ranges may be empty: a block heavier than a fair share goes whole
/// to one range, and with fewer blocks than ranges some ranges are always empty.
/// With no weight at all, the first range takes every block.
/// # Parameters
///
/// - `weights`: Block weights in block order.
/// - `size`: Number of ranges, at least one.
///
/// # Examples
///
/// ```ignore
/// // This call is illustrative; `implementation` is private to the crate.
/// assert_eq!(partition_blocks(&[1, 1, 1, 1], 2), vec![0, 2, 4]);
/// assert_eq!(partition_blocks(&[5], 3), vec![0, 0, 1, 1]);
/// ```
pub(crate) fn partition_blocks(weights: &[u64], size: usize) -> Vec<usize> {
    assert!(size > 0, "a partition needs at least one range");
    let nblocks = weights.len();
    let total: u128 = weights.iter().map(|&weight| weight as u128).sum();
    let size_wide = size as u128;

    // `prefix` is the weight before block `position`. The distance of a boundary from
    // target p is |size prefix - W p|, in integers. The prefix weights do not
    // decrease, so the distance falls and then rises along the blocks: walking on
    // while the next boundary is at least as close finds the last closest boundary.
    let mut bounds = Vec::with_capacity(size + 1);
    bounds.push(0);
    let mut position = 0;
    let mut prefix = 0u128;
    for p in 1..size {
        let target = total * p as u128;
        let distance = |prefix: u128| (size_wide * prefix).abs_diff(target);
        while position < nblocks && distance(prefix + weights[position] as u128) <= distance(prefix)
        {
            prefix += weights[position] as u128;
            position += 1;
        }
        bounds.push(position);
    }
    bounds.push(nblocks);
    bounds
}

/// The total weight that [`quantize_weights`] scales the block weights to: 2⁵², so that
/// each block keeps its weight to about 2⁻⁵² of the total and the sums of
/// [`partition_blocks`] stay exact.
const QUANTIZED_TOTAL: f64 = (1u64 << 52) as f64;

/// Turn real block weights into the integer weights of [`partition_blocks`] (Phase 5S
/// S3, docs/design/scale-out.md §6.3).
///
/// Each weight becomes `round(w 2⁵² / W)`, `W` the sum of the weights in block order, so
/// the cut by the integers is the nearest-boundary cut of the real weights up to about
/// 2⁻⁵² of the total per block. The result depends only on the weights and their order,
/// so every rank that holds the same weights computes the same integers. With no weight
/// at all every block gets zero.
///
/// # Parameters
///
/// - `weights`: Block weights in block order, finite and not negative.
///
/// # Examples
///
/// ```ignore
/// // This call is illustrative; `implementation` is private to the crate.
/// assert_eq!(quantize_weights(&[1.0, 0.0, 3.0]), vec![1 << 50, 0, 3 << 50]);
/// ```
pub(crate) fn quantize_weights(weights: &[f64]) -> Vec<u64> {
    debug_assert!(weights.iter().all(|w| w.is_finite() && *w >= 0.0));
    let total: f64 = weights.iter().sum();
    if total <= 0.0 {
        return vec![0; weights.len()];
    }
    let scale = QUANTIZED_TOTAL / total;
    weights
        .iter()
        .map(|&weight| (weight * scale).round() as u64)
        .collect()
}

/// The weight of the heaviest range of a cut: the largest sum of `weights` over the
/// ranges `partition[r]..partition[r + 1]` (Phase 5S S3; 0 without ranges).
///
/// # Parameters
///
/// - `weights`: Block weights in block order.
/// - `partition`: The range boundaries of a cut, from 0 to the number of blocks.
///
/// # Examples
///
/// ```ignore
/// // This call is illustrative; `implementation` is private to the crate.
/// assert_eq!(heaviest_range(&[1, 2, 3, 4], &[0, 3, 4]), 6);
/// ```
pub(crate) fn heaviest_range(weights: &[u64], partition: &[usize]) -> u128 {
    partition
        .windows(2)
        .map(|range| {
            weights[range[0]..range[1]]
                .iter()
                .map(|&weight| weight as u128)
                .sum::<u128>()
        })
        .max()
        .unwrap_or(0)
}

/// Gather every rank's block weights to every rank, in block order (Phase 5S S3).
///
/// # Parameters
///
/// - `own`: The weight of each of this rank's blocks, in block order.
/// - `partition`: The `size + 1` range boundaries of the current cut; rank `r` passes
///   `partition[r + 1] - partition[r]` weights.
/// - `comm`: Communicator whose ranks enter this collective phase.
///
/// # Collective operation
///
/// One all-gather-v on more than one rank, its counts from the cut; every rank must
/// enter, a rank without blocks with no weights. On one rank nothing is communicated.
///
/// # Examples
///
/// ```ignore
/// // This call is illustrative; `implementation` is private to the crate.
/// let comm = mpi::topology::SimpleCommunicator::self_comm();
/// assert_eq!(gather_block_weights(&[2.0], &[0, 1], &comm), vec![2.0]);
/// ```
pub(crate) fn gather_block_weights<C: CommunicatorCollectives>(
    own: &[f64],
    partition: &[usize],
    comm: &C,
) -> Vec<f64> {
    if comm.size() == 1 {
        return own.to_vec();
    }
    let counts = partition
        .windows(2)
        .map(|range| i32::try_from(range[1] - range[0]).expect("a rank's blocks fit an MPI count"))
        .collect_vec();
    let displacements = partition[..partition.len() - 1]
        .iter()
        .map(|&offset| i32::try_from(offset).expect("the blocks fit an MPI displacement"))
        .collect_vec();
    let mut weights = vec![0.0f64; *partition.last().unwrap()];
    comm.all_gather_varcount_into(
        own,
        &mut PartitionMut::new(&mut weights[..], &counts[..], &displacements[..]),
    );
    weights
}

/// Move this rank's leaves to the ranks that own them under new partition bounds
/// (Phase 5S S3, docs/design/scale-out.md §6.3).
///
/// The leaves of every rank lie in its blocks, and the ranges of the blocks are
/// contiguous, so the leaves of a rank go to consecutive ranks and arrive sorted: the
/// received leaves, in sender order, are this rank's leaves under the new bounds.
///
/// # Parameters
///
/// - `leaves`: This rank's sorted leaves.
/// - `bounds`: The new partition bounds of every rank, from [`tree_bins`].
/// - `comm`: Communicator whose ranks enter this collective phase.
///
/// # Collective operation
///
/// One sparse exchange (rlst's `sparse_all_to_allv`, S5) on more than one rank; every
/// rank must enter, a rank without leaves sending nothing. On one rank nothing is
/// communicated.
///
/// # Examples
///
/// ```ignore
/// // This call is illustrative; `implementation` is private to the crate.
/// let comm = mpi::topology::SimpleCommunicator::self_comm();
/// let root = [morton::root()];
/// assert_eq!(move_leaves(&root, &root, &comm), vec![morton::root()]);
/// ```
pub(crate) fn move_leaves<C: CommunicatorCollectives>(
    leaves: &[MortonKey],
    bounds: &[MortonKey],
    comm: &C,
) -> Vec<MortonKey> {
    if comm.size() == 1 {
        return leaves.to_vec();
    }
    let counts = rank_counts(leaves, bounds, |&key| first_finest_descendant(key));
    let (_received_counts, received) = sparse_all_to_allv(comm, &counts, leaves);
    debug_assert!(
        received.iter().tuple_windows().all(|(a, b)| a < b),
        "the moved leaves arrive sorted"
    );
    debug_assert!(
        received
            .iter()
            .all(|&key| owner_rank_for_key(bounds, key) == Some(comm.rank() as usize)),
        "every moved leaf is owned by the rank that receives it"
    );
    received
}

/// The partition bounds of every rank: the first block of each rank's range.
///
/// A rank with an empty range takes the bound of the next rank with blocks, or,
/// after the last such rank, [`morton::invalid_key`], which sorts above every valid
/// key. The bounds do not decrease, and the last rank whose bound is at most a key
/// owns it, which is never a rank without blocks.
/// # Parameters
///
/// - `coarse_tree`: The replicated complete, linear coarse tree.
/// - `partition`: The `size + 1` range boundaries of [`partition_blocks`].
///
/// # Examples
///
/// ```ignore
/// // This call is illustrative; `implementation` is private to the crate.
/// let octants = morton::children(morton::root()).unwrap();
/// let bins = tree_bins(&octants, &[0, 0, 4, 8]);
/// assert_eq!(bins, vec![octants[0], octants[0], octants[4]]);
/// ```
pub(crate) fn tree_bins(coarse_tree: &[MortonKey], partition: &[usize]) -> Vec<MortonKey> {
    let size = partition.len() - 1;
    let mut bins = vec![morton::invalid_key(); size];
    let mut next = morton::invalid_key();
    for p in (0..size).rev() {
        if partition[p] < partition[p + 1] {
            next = coarse_tree[partition[p]];
        }
        bins[p] = next;
    }
    bins
}
