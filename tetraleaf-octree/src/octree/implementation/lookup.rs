//! Input validation and the leaf-lookup helpers (Helmholtz CHA.8, moved from
//! `implementation.rs` unchanged): [`validate_fine_keys`], [`validate_lookup_key`], the owner
//! and local leaf of a key, and the collective batched lookup [`lookup_leaves_collective`].

use super::{
    CommunicatorCollectives, DEEPEST_LEVEL, Itertools, LeafLocation, LookupBatchError, LookupError,
    MortonKey, SystemOperation, all_to_allv, morton,
};

// /// Generate a map that associates each leaf with the corresponding point indices.
// pub fn assign_points_to_leaf_keys(
//     point_keys: &[MortonKey],
//     leaf_keys: &[MortonKey],
// ) -> HashMap<MortonKey, Vec<usize>> {
//     let mut point_map = HashMap::<MortonKey, Vec<usize>>::new();
//
//     for (index, point_key) in point_keys.iter().enumerate() {
//         let leaf_key_index = get_key_index(leaf_keys, *point_key);
//
//         let leaf_key = leaf_keys[leaf_key_index];
//         debug_assert!(morton::is_ancestor(leaf_key, *point_key));
//
//         point_map.entry(leaf_key).or_default().push(index);
//     }
//
//     point_map
// }

// /// Check if a key is associated with the current rank.
// ///
// /// Note that the key does not need to exist as leaf. It just needs
// /// to be descendent of a coarse key on the current rank.
// pub fn key_on_current_rank(
//     key: MortonKey,
//     coarse_tree_bounds: &[MortonKey],
//     rank: usize,
//     size: usize,
// ) -> bool {
//     if rank == size - 1 {
//         key >= *coarse_tree_bounds.last().unwrap()
//     } else {
//         coarse_tree_bounds[rank] <= key && key < coarse_tree_bounds[rank + 1]
//     }
// }

/// Validate the keys accepted by [`crate::Octree::new`].
///
/// Every key must be valid and at [`DEEPEST_LEVEL`]. The error names the first
/// offending key and its position.
/// # Parameters
///
/// - `fine_keys`: Locally supplied construction keys.
///
/// # Examples
///
/// ```ignore
/// // This call is illustrative; `implementation` is private to the crate.
/// assert!(validate_fine_keys(&[morton::deepest_first()]).is_ok());
/// assert!(validate_fine_keys(&[morton::root()]).is_err());
/// ```
pub(crate) fn validate_fine_keys(fine_keys: &[MortonKey]) -> Result<(), String> {
    for (index, &key) in fine_keys.iter().enumerate() {
        if !morton::is_valid(key) {
            return Err(format!(
                "fine key {key:#x} at position {index} is invalid: construction keys must be \
                 valid Morton keys at level {DEEPEST_LEVEL}"
            ));
        }
        let level = morton::level(key);
        if level != DEEPEST_LEVEL as usize {
            return Err(format!(
                "fine key {key:#x} at position {index} is at level {level}: construction \
                 keys must be at level {DEEPEST_LEVEL}, for example from `points_to_morton`"
            ));
        }
    }
    Ok(())
}

/// Validate a key accepted by leaf lookup APIs.
/// # Parameters
///
/// - `key`: Morton key to inspect or transform.
///
/// # Examples
///
/// ```ignore
/// // This call is illustrative; `implementation` is private to the crate.
/// let comm = mpi::topology::SimpleCommunicator::self_comm();
/// assert!(validate_lookup_key(morton::deepest_first()).is_ok());
/// ```
pub(crate) fn validate_lookup_key(key: MortonKey) -> Result<(), LookupError> {
    if !morton::is_valid(key) {
        return Err(LookupError::InvalidKey);
    }
    let level = morton::level(key);
    if level != DEEPEST_LEVEL as usize {
        return Err(LookupError::NotFinestLevel { level });
    }
    Ok(())
}

/// Return the predecessor position in a sorted sequence, if one exists.
/// # Parameters
///
/// - `arr`: Locally held, Morton-ordered tree keys.
/// - `key`: Morton key to inspect or transform.
///
/// # Examples
///
/// ```ignore
/// // This call is illustrative; `implementation` is private to the crate.
/// let comm = mpi::topology::SimpleCommunicator::self_comm();
/// assert_eq!(checked_predecessor(&[1, 3], 2), Some(0));
/// ```
pub(crate) fn checked_predecessor(arr: &[MortonKey], key: MortonKey) -> Option<usize> {
    arr.partition_point(|candidate| *candidate <= key)
        .checked_sub(1)
}

/// Return the owner of a valid finest-level key from rank partition bounds.
/// # Parameters
///
/// - `bounds`: Per-rank lower bounds of the Morton partition.
/// - `key`: Morton key to inspect or transform.
///
/// # Examples
///
/// ```ignore
/// // This call is illustrative; `implementation` is private to the crate.
/// let comm = mpi::topology::SimpleCommunicator::self_comm();
/// assert_eq!(owner_rank_for_key(&[morton::deepest_first()], morton::deepest_first()), Some(0));
/// ```
pub(crate) fn owner_rank_for_key(bounds: &[MortonKey], key: MortonKey) -> Option<usize> {
    checked_predecessor(bounds, key)
}

/// Return the local leaf containing a valid finest-level key.
/// # Parameters
///
/// - `leaves`: Sorted locally owned leaf keys.
/// - `key`: Morton key to inspect or transform.
///
/// # Examples
///
/// ```ignore
/// // This call is illustrative; `implementation` is private to the crate.
/// let comm = mpi::topology::SimpleCommunicator::self_comm();
/// assert_eq!(local_leaf_for_key(&[morton::root()], morton::deepest_first()), Some(morton::root()));
/// ```
pub(crate) fn local_leaf_for_key(leaves: &[MortonKey], key: MortonKey) -> Option<MortonKey> {
    let candidate = *leaves.get(checked_predecessor(leaves, key)?)?;
    morton::is_ancestor(candidate, key).then_some(candidate)
}

/// Return whether MPI counts and their displacements fit the `i32` MPI interface.
/// # Parameters
///
/// - `counts`: Element counts that will be passed to MPI.
///
/// # Examples
///
/// ```ignore
/// // This call is illustrative; `implementation` is private to the crate.
/// let comm = mpi::topology::SimpleCommunicator::self_comm();
/// assert!(counts_fit_mpi_i32(&[1, 2]));
/// ```
pub(crate) fn counts_fit_mpi_i32(counts: &[usize]) -> bool {
    counts
        .iter()
        .try_fold(0usize, |total, &count| {
            (count <= i32::MAX as usize)
                .then(|| total.checked_add(count))
                .flatten()
                .filter(|&sum| sum <= i32::MAX as usize)
        })
        .is_some()
}

pub(super) struct PackedLookupQueries {
    pub(super) counts: Vec<usize>,
    pub(super) keys: Vec<MortonKey>,
    pub(super) original_indices: Vec<usize>,
    pub(super) results: Vec<Option<Result<LeafLocation, LookupError>>>,
}

/// Validate and stably pack valid queries into owner-rank buckets.
///
/// # Parameters
///
/// - `keys`: Queries in caller order; invalid queries are retained as error slots.
/// - `coarse_tree_bounds`: Lower Morton bound for each owner rank.
/// - `size`: Number of owner-rank buckets to create.
///
/// # Examples
///
/// ```ignore
/// // `implementation` is private; collective leaf lookup calls this helper internally.
/// let comm = mpi::topology::SimpleCommunicator::self_comm();
/// let packed = pack_lookup_queries(&[morton::deepest_first()], &[morton::deepest_first()], 1);
/// assert_eq!(packed.counts, vec![1]);
/// ```
pub(super) fn pack_lookup_queries(
    keys: &[MortonKey],
    coarse_tree_bounds: &[MortonKey],
    size: usize,
) -> PackedLookupQueries {
    let mut buckets = vec![Vec::new(); size];
    let mut index_buckets = vec![Vec::new(); size];
    let mut results = vec![None; keys.len()];

    for (index, &key) in keys.iter().enumerate() {
        match validate_lookup_key(key) {
            Err(error) => results[index] = Some(Err(error)),
            Ok(()) => match owner_rank_for_key(coarse_tree_bounds, key) {
                Some(owner) if owner < size => {
                    buckets[owner].push(key);
                    index_buckets[owner].push(index);
                }
                _ => results[index] = Some(Err(LookupError::LeafNotFound)),
            },
        }
    }

    PackedLookupQueries {
        counts: buckets.iter().map(Vec::len).collect_vec(),
        keys: buckets.into_iter().flatten().collect_vec(),
        original_indices: index_buckets.into_iter().flatten().collect_vec(),
        results,
    }
}

/// Restore received replies to their original query positions.
///
/// # Parameters
///
/// - `results`: Output slots in original query order; matching entries are mutated.
/// - `original_indices`: Query positions paired one-for-one with `replies`.
/// - `replies`: Leaf keys returned by the owner ranks in packed-query order.
/// - `keys`: Original query keys indexed by `original_indices`.
/// - `coarse_tree_bounds`: Owner-rank bounds used to annotate successful replies.
///
/// # Examples
///
/// ```ignore
/// // `implementation` is private; collective lookup uses this restoration step.
/// let mut results = vec![None];
/// scatter_lookup_replies(&mut results, [0], [morton::root()], &[morton::deepest_first()], &[morton::deepest_first()]);
/// assert!(results[0].as_ref().unwrap().is_ok());
/// ```
pub(super) fn scatter_lookup_replies(
    results: &mut [Option<Result<LeafLocation, LookupError>>],
    original_indices: impl IntoIterator<Item = usize>,
    replies: impl IntoIterator<Item = MortonKey>,
    keys: &[MortonKey],
    coarse_tree_bounds: &[MortonKey],
) {
    for (index, leaf) in original_indices.into_iter().zip(replies) {
        let result = if leaf == morton::invalid_key() {
            Err(LookupError::LeafNotFound)
        } else {
            let owner = owner_rank_for_key(coarse_tree_bounds, keys[index])
                .expect("valid packed query must have an owner");
            Ok(LeafLocation {
                leaf,
                owner_rank: owner,
            })
        };
        results[index] = Some(result);
    }
}

/// Execute the collective request/reply portion of batched leaf lookup.
///
/// # Parameters
///
/// - `keys`: Local queries, whose result order matches this slice.
/// - `coarse_tree_bounds`: Lower Morton bound for every owner rank.
/// - `leaf_keys`: Sorted leaves local to `comm.rank()`.
/// - `comm`: Communicator whose ranks all enter this exchange in the same order.
///
/// # Examples
///
/// ```ignore
/// // `implementation` is private; `Octree::lookup_leaves` invokes this collectively.
/// let found = lookup_leaves_collective(&[morton::deepest_first()], &[morton::deepest_first()], &[morton::root()], &comm);
/// assert!(found.unwrap()[0].is_ok());
/// ```
pub(crate) fn lookup_leaves_collective<C: CommunicatorCollectives>(
    keys: &[MortonKey],
    coarse_tree_bounds: &[MortonKey],
    leaf_keys: &[MortonKey],
    comm: &C,
) -> Result<Vec<Result<LeafLocation, LookupError>>, LookupBatchError> {
    let packed = pack_lookup_queries(keys, coarse_tree_bounds, comm.size() as usize);
    let PackedLookupQueries {
        counts,
        keys: packed_keys,
        original_indices,
        mut results,
    } = packed;
    let size = comm.size() as usize;

    // Exchange unconverted counts first so every rank can reject conversion overflow.
    let mut received_counts = vec![0usize; size];
    comm.all_to_all_into(&counts, &mut received_counts);
    let local_overflow = !counts_fit_mpi_i32(&counts) || !counts_fit_mpi_i32(&received_counts);
    let mut any_overflow = false;
    comm.all_reduce_into(
        &local_overflow,
        &mut any_overflow,
        SystemOperation::logical_or(),
    );
    if any_overflow {
        return Err(LookupBatchError::CountOverflow);
    }

    let (_request_counts, received_keys) = all_to_allv(comm, &counts, &packed_keys);
    let replies = received_keys
        .iter()
        .map(|&key| local_leaf_for_key(leaf_keys, key).unwrap_or_else(morton::invalid_key))
        .collect_vec();
    let (_reply_counts, received_replies) = all_to_allv(comm, &received_counts, &replies);

    debug_assert_eq!(received_replies.len(), original_indices.len());
    scatter_lookup_replies(
        &mut results,
        original_indices,
        received_replies,
        keys,
        coarse_tree_bounds,
    );

    Ok(results
        .into_iter()
        .map(|result| result.expect("every lookup result slot must be populated"))
        .collect())
}
