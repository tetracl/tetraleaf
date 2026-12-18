//! The neighbour maps (Helmholtz CHA.8, moved from `implementation.rs` unchanged):
//! [`compute_neighbours`].

use super::{DIRECTIONS, HashMap, Itertools, KeyType, MortonKey, morton};

/// Whether `predicate` holds for a valid same-level neighbour cell of `key`, stopping at
/// the first; the key is decoded once (`morton::neighbours` encodes all 26 cells).
pub(super) fn any_neighbour(key: MortonKey, mut predicate: impl FnMut(MortonKey) -> bool) -> bool {
    let (level, index) = morton::decode(key);
    let size = 1i64 << level;
    DIRECTIONS.iter().any(|direction| {
        let cell = [0, 1, 2].map(|d| index[d] as i64 + direction[d]);
        cell.iter().all(|&i| (0..size).contains(&i))
            && predicate(morton::from_index_and_level(
                cell.map(|i| i as usize),
                level,
            ))
    })
}

/// The valid same-level neighbour cells of a key.
pub(super) fn valid_neighbours(key: MortonKey) -> impl Iterator<Item = MortonKey> {
    morton::neighbours(key)
        .into_iter()
        .filter(|&neighbour| morton::is_valid(neighbour))
}

/// Compute the neighbours of all non-ghost keys.
/// # Parameters
///
/// - `all_keys`: Classified local, global, and ghost keys from which adjacency is derived.
///
/// # Examples
///
/// ```ignore
/// // This call is illustrative; `implementation` is private to the crate.
/// let comm = mpi::topology::SimpleCommunicator::self_comm();
/// let neighbours = compute_neighbours(&std::collections::HashMap::new());
/// ```
pub fn compute_neighbours(
    all_keys: &HashMap<MortonKey, KeyType>,
) -> HashMap<MortonKey, Vec<MortonKey>> {
    let mut neighbours = HashMap::<MortonKey, Vec<MortonKey>>::new();
    for (key, key_type) in all_keys.iter().filter(|(_, key_type)| !key_type.is_ghost()) {
        if *key_type == KeyType::LocalInterior || (*key_type == KeyType::Global) {
            // For interior keys there always exists neighbours on the same level since the tree is balanced.
            // A global key is always interior since it is a parent of a coarse tree key.
            neighbours.insert(
                *key,
                morton::neighbours(*key)
                    .iter()
                    .copied()
                    .filter(|key| morton::is_valid(*key))
                    .collect_vec(),
            );
            continue;
        }

        // For leaf keys we need to check if the neighbours exist on the same level or above.

        if *key_type == KeyType::LocalLeaf {
            // A root leaf has no neighbours, but still needs a map entry.
            let entry = neighbours.entry(*key).or_default();
            for neighbour in morton::neighbours(*key)
                .iter()
                .copied()
                .filter(|key| morton::is_valid(*key))
            {
                let neighbour = if all_keys.contains_key(&neighbour) {
                    // The easy case. The neighbour itself is in the tree.
                    neighbour
                } else {
                    // The neighbour is on the next level closer to root.
                    // Note, we cannot mistakenly add the parent of a sibling since the tree is complete.
                    let parent = morton::parent(neighbour).unwrap();
                    debug_assert!(all_keys.contains_key(&parent)); // Neighbour parent must be in `all_keys`.
                    parent
                };
                // Several directions can share one coarser neighbour; list it once.
                if !entry.contains(&neighbour) {
                    entry.push(neighbour);
                }
                // Note that the case cannot happen that neither the neighbor nor its parent exists. In a 2:1 tree
                // the only other case could be that the neighbours children are in the tree. But in that case the
                // neighbour itself is also in the tree as its children are.
            }
            continue;
        }
    }
    neighbours
}
