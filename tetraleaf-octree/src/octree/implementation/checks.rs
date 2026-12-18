//! The collective checks of a distributed key list (Helmholtz CHA.8, moved from
//! `implementation.rs` unchanged): [`is_linear_tree`], [`is_complete_linear_tree`],
//! [`deepest_level`].

use super::{
    CommunicatorCollectives, Itertools, MortonKey, SystemOperation, communicate_back,
    gather_to_all, morton,
};

/// Return true if the keys are linear.
/// # Parameters
///
/// - `arr`: Locally sorted Morton-key partition being checked for the stated invariant.
/// - `comm`: Communicator whose ranks enter this collective phase.
///
/// # Examples
///
/// ```ignore
/// // This call is illustrative; `implementation` is private to the crate.
/// let comm = mpi::topology::SimpleCommunicator::self_comm();
/// assert!(is_linear_tree(&[morton::deepest_first()], &comm));
/// ```
pub fn is_linear_tree<C: CommunicatorCollectives>(arr: &[MortonKey], comm: &C) -> bool {
    let mut is_linear = true;

    for (&key1, &key2) in arr.iter().tuple_windows() {
        if key1 >= key2 || morton::is_ancestor(key1, key2) {
            is_linear = false;
            break;
        }
    }

    if comm.size() == 1 {
        return is_linear;
    }

    // Now check the interfaces. A rank without keys has no interface of its own;
    // `communicate_back` skips it when locating the next key.

    if let (Some(next_key), Some(&last)) = (communicate_back(arr, comm), arr.last())
        && (last >= next_key || morton::is_ancestor(last, next_key))
    {
        is_linear = false;
    }

    let mut global_is_linear = false;

    comm.all_reduce_into(
        &is_linear,
        &mut global_is_linear,
        SystemOperation::logical_and(),
    );

    global_is_linear
}

/// Return true on all ranks if distributed tree is complete. Otherwise, return false.
/// # Parameters
///
/// - `arr`: Locally sorted Morton-key partition being checked for the stated invariant.
/// - `comm`: Communicator whose ranks enter this collective phase.
///
/// # Examples
///
/// ```ignore
/// // This call is illustrative; `implementation` is private to the crate.
/// let comm = mpi::topology::SimpleCommunicator::self_comm();
/// assert!(is_complete_linear_tree(&[morton::root()], &comm));
/// ```
pub fn is_complete_linear_tree<C: CommunicatorCollectives>(arr: &[MortonKey], comm: &C) -> bool {
    // First check that the local tree on each node is complete.

    let mut complete_linear = true;
    for (key1, key2) in arr.iter().tuple_windows() {
        // Make sure that the keys are sorted and not duplicated.
        if key1 >= key2 {
            complete_linear = false;
            break;
        }
        // The next key should be an ancestor of the next non-descendent key.
        if let Some(expected_next) = morton::next_non_descendent_key(*key1) {
            if !morton::is_ancestor(*key2, expected_next) {
                complete_linear = false;
                break;
            }
        } else {
            // Only for the very last key there should not be a next non-descendent key.
            complete_linear = false;
        }
    }

    // We now check the interfaces. A rank without keys has no interface of its own.

    let next_first = communicate_back(arr, comm);
    match (arr.last(), next_first) {
        (Some(&last_key), Some(next_first)) => {
            // There is a later non-empty rank.

            // Check that the keys are sorted and not duplicated.
            if last_key >= next_first {
                complete_linear = false;
            }

            // Check that the next key is an ancestor of the next non-descendent.
            if let Some(expected_next) = morton::next_non_descendent_key(last_key) {
                if !morton::is_ancestor(next_first, expected_next) {
                    complete_linear = false;
                }
            } else {
                complete_linear = false;
            }
        }
        (Some(&last_key), None) => {
            // We are on the last non-empty rank.
            // Check that the last key is ancestor of deepest last.
            if !morton::is_ancestor(last_key, morton::deepest_last()) {
                complete_linear = false;
            }
        }
        (None, _) => {}
    }

    // Now check that the first key of the whole tree is an ancestor of the deepest first.

    let global_first = gather_to_all(&arr[..arr.len().min(1)], comm);
    match global_first.first() {
        Some(&first) if morton::is_ancestor(first, morton::deepest_first()) => {}
        _ => complete_linear = false,
    }

    // Now communicate everything together.

    let mut result = false;
    comm.all_reduce_into(
        &complete_linear,
        &mut result,
        SystemOperation::logical_and(),
    );

    result
}

/// Return the deepest level of a distributed list of Morton keys.
///
/// A rank without keys contributes level 0.
/// # Parameters
///
/// - `keys`: Locally held Morton keys to sort, validate, or classify, depending on the helper.
/// - `comm`: Communicator whose ranks enter this collective phase.
///
/// # Examples
///
/// ```ignore
/// // This call is illustrative; `implementation` is private to the crate.
/// let comm = mpi::topology::SimpleCommunicator::self_comm();
/// assert_eq!(deepest_level(&[morton::root()], &comm), 0);
/// ```
pub fn deepest_level<C: CommunicatorCollectives>(keys: &[MortonKey], comm: &C) -> usize {
    let local_deepest_level = keys
        .iter()
        .map(|elem| morton::level(*elem))
        .max()
        .unwrap_or(0);

    if comm.size() == 1 {
        return local_deepest_level;
    }

    let mut global_deepest_level: usize = 0;

    comm.all_reduce_into(
        &local_deepest_level,
        &mut global_deepest_level,
        SystemOperation::max(),
    );

    global_deepest_level
}
