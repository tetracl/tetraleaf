//! The blocks' leaf flags and the locally essential key set (the map's top-tree keys and the
//! push; Phase 5S; Helmholtz CHA.8, moved from `implementation.rs` unchanged):
//! [`gather_leaf_blocks`], [`generate_all_keys`].

use super::{
    CommunicatorCollectives, Equivalence, HashMap, Itertools, KeyType, MortonKey, OctreeOptions,
    PartitionMap, PartitionMut, Placement, any_neighbour, first_finest_descendant,
    last_finest_descendant, morton, sparse_all_to_allv, valid_neighbours,
};
// Named by intra-doc links only.
#[cfg(doc)]
use super::{create_local_tree, partition_blocks};

/// Gather whether every block is a leaf of the tree: the leaf bits of the partition map
/// (Phase 5S S1; docs/design/scale-out.md §3.2).
///
/// A block that [`create_local_tree`] leaves whole can still be split by the 2:1 balance,
/// so the bits are known only after it. Every rank contributes one flag per own block;
/// the counts follow from the cut, which every rank holds, so no count is exchanged.
/// # Parameters
///
/// - `leaf_tree`: This rank's sorted leaves.
/// - `own_blocks`: This rank's blocks, sorted.
/// - `partition`: The `P + 1` range boundaries of [`partition_blocks`].
/// - `comm`: Communicator whose ranks enter this collective phase.
///
/// # Returns
///
/// For every block of the coarse tree, in order, whether it is a leaf.
///
/// # Collective operation
///
/// One all-gather-v on more than one rank, of one flag per block; every rank must
/// enter, a rank without blocks with no flag. On one rank nothing is communicated.
///
/// # Examples
///
/// ```ignore
/// // This call is illustrative; `implementation` is private to the crate.
/// let comm = mpi::topology::SimpleCommunicator::self_comm();
/// let root = [morton::root()];
/// assert_eq!(gather_leaf_blocks(&root, &root, &[0, 1], &comm), vec![true]);
/// ```
pub(crate) fn gather_leaf_blocks<C: CommunicatorCollectives>(
    leaf_tree: &[MortonKey],
    own_blocks: &[MortonKey],
    partition: &[usize],
    comm: &C,
) -> Vec<bool> {
    let own = own_blocks
        .iter()
        .map(|block| leaf_tree.binary_search(block).is_ok())
        .collect_vec();
    if comm.size() == 1 {
        return own;
    }
    let counts = partition
        .windows(2)
        .map(|range| i32::try_from(range[1] - range[0]).expect("a rank's blocks fit an MPI count"))
        .collect_vec();
    let displacements = partition[..partition.len() - 1]
        .iter()
        .map(|&offset| i32::try_from(offset).expect("the blocks fit an MPI displacement"))
        .collect_vec();
    let mut leaf_blocks = vec![false; *partition.last().unwrap()];
    comm.all_gather_varcount_into(
        &own[..],
        &mut PartitionMut::new(&mut leaf_blocks[..], &counts[..], &displacements[..]),
    );
    leaf_blocks
}

/// Generate the locally essential key set of this rank and classify every key (Phase 5S
/// S1; docs/design/scale-out.md §3.1, §3.3).
///
/// Let S be this rank's own keys (its leaves and their ancestors at or below its blocks)
/// and its *shared ancestors* (the ancestors of its blocks). The result is
///
/// > H = N(S) ∪ C(N(S)),
///
/// N(S) being S and every key of the tree that is a same-level neighbour of a key of S,
/// and C(N(S)) the children of the interior keys of N(S), which only
/// [`OctreeOptions::ghost_children`] asks for. It holds every key that a V-, W- or X-row
/// of a key of S, the halo of S or a parent-child step from S names, and nothing more. A
/// rank without blocks holds no key.
///
/// The kinds: an own leaf is [`KeyType::LocalLeaf`], an own interior key
/// [`KeyType::LocalInterior`], a shared ancestor [`KeyType::Global`], and every other key
/// a ghost of its owner ([`PartitionMap::owner`]): a key at or below a block of its
/// block's rank, an ancestor of other ranks' blocks of the rank of its first descendant
/// block. On one rank the result is the whole tree with the Phase 5 kinds (the root
/// `Global` unless it is the only leaf).
///
/// Assembled without gathering keys:
/// 1. the top-tree keys of H (blocks and their ancestors) come from the partition map,
///    with their kinds, without communication;
/// 2. every other key of H lies below another rank's block, and that rank pushes it:
///    every rank sends each of its own keys k, with k's children when k is interior and
///    the ghost-children layer is asked for, to every other rank that holds a
///    same-level neighbour cell of k in its S: the owner of the cell's block for a cell
///    at or below a block, the sharers of the cell for a top-tree cell. The receiver
///    keeps what lies in H.
///
/// For every key of S and every same-level neighbour cell of it that the result holds as
/// an interior key, the result holds all eight children of the neighbour when the
/// ghost-children layer is asked for (checked in debug builds).
/// # Parameters
///
/// - `leaf_tree`: This rank's sorted leaves.
/// - `map`: The partition map, with this rank's blocks and the leaf bits.
/// - `options`: Optional topology layers requested from [`crate::Octree::new`].
/// - `comm`: Communicator whose ranks enter this collective phase.
///
/// # Collective operation
///
/// On more than one rank, the push: one sparse exchange (rlst's `sparse_all_to_allv`,
/// S5), which every rank enters, a rank without blocks sending and receiving nothing. On one
/// rank nothing is communicated.
///
/// # Examples
///
/// ```ignore
/// // This call is illustrative; `implementation` is private to the crate.
/// let comm = mpi::topology::SimpleCommunicator::self_comm();
/// let leaves = morton::children(morton::root()).unwrap();
/// let map = PartitionMap::new(vec![morton::root()], vec![0, 1], &[false], 0);
/// let keys = generate_all_keys(&leaves, &map, OctreeOptions::default(), &comm);
/// ```
pub fn generate_all_keys<C: CommunicatorCollectives>(
    leaf_tree: &[MortonKey],
    map: &PartitionMap,
    options: OctreeOptions,
    comm: &C,
) -> HashMap<MortonKey, KeyType> {
    /// A key pushed to another rank, and whether it is a leaf there. The sender is the
    /// key's owner, which the receiver learns from the position in the exchange.
    ///
    /// `Default` is required by the collective helpers, which need a placeholder
    /// element. Such a value is never read back.
    #[derive(Copy, Clone, Default, Equivalence, PartialEq, Eq, PartialOrd, Ord)]
    struct PushedKey {
        key: MortonKey,
        is_leaf: bool,
    }

    let rank = comm.rank() as usize;
    let size = comm.size() as usize;
    debug_assert_eq!(map.rank(), rank);
    debug_assert_eq!(map.nranks(), size);
    let own_range = map.rank_blocks(rank);
    let own_blocks = &map.blocks()[own_range.clone()];

    // S: the shared ancestors, the own blocks with the kinds the map gives them, and the
    // own keys below the blocks, from the leaves up to their blocks.
    let mut all_keys = HashMap::<MortonKey, KeyType>::new();
    for &block in own_blocks {
        let mut key = block;
        while let Some(parent) = morton::parent(key) {
            if all_keys.insert(parent, KeyType::Global).is_some() {
                break;
            }
            key = parent;
        }
    }
    for (b, &block) in own_range.clone().zip(own_blocks) {
        let kind = map
            .top_kind(block)
            .expect("a block is a top-tree key of the map");
        debug_assert_eq!(
            map.is_leaf_block(b),
            leaf_tree.binary_search(&block).is_ok()
        );
        all_keys.insert(block, kind);
    }
    for &leaf in leaf_tree {
        all_keys.insert(leaf, KeyType::LocalLeaf);
        let mut key = leaf;
        while let Some(parent) = morton::parent(key)
            && !all_keys.contains_key(&parent)
        {
            all_keys.insert(parent, KeyType::LocalInterior);
            key = parent;
        }
    }

    // On one rank S is the whole tree.
    if size == 1 {
        return all_keys;
    }

    // Membership of N(S): a key of S, or a same-level neighbour of one. The keys of S
    // are exactly the non-ghost keys of the map, also once ghosts are added.
    let in_s = |all_keys: &HashMap<MortonKey, KeyType>, key: MortonKey| {
        all_keys.get(&key).is_some_and(|kind| !kind.is_ghost())
    };
    let in_n = |all_keys: &HashMap<MortonKey, KeyType>, key: MortonKey| {
        in_s(all_keys, key) || any_neighbour(key, |neighbour| in_s(all_keys, neighbour))
    };

    // 1. The top part of H, from the map: the top-tree keys among the same-level
    // neighbours of S, and with the ghost-children layer the children of the ancestors
    // among N(S), which are top-tree keys too. No key deeper than the deepest block is a
    // top-tree key. The children of an interior block of another rank lie below it and
    // come with the push.
    let deepest_block = map
        .blocks()
        .iter()
        .map(|&block| morton::level(block))
        .max()
        .unwrap();
    let mut top = Vec::new();
    for (&key, kind) in all_keys.iter() {
        if morton::level(key) > deepest_block {
            continue;
        }
        if *kind == KeyType::Global {
            top.push(key);
        }
        for neighbour in valid_neighbours(key) {
            if let Some(kind) = map.top_kind(neighbour) {
                if !kind.is_ghost() {
                    // An own block or a shared ancestor, already in S.
                    debug_assert_eq!(all_keys.get(&neighbour), Some(&kind));
                    continue;
                }
                top.push(neighbour);
            }
        }
    }
    top.sort_unstable();
    top.dedup();
    let mut top_children = Vec::new();
    for &key in &top {
        if let Some(kind @ (KeyType::GhostLeaf(_) | KeyType::GhostInterior(_))) = map.top_kind(key)
        {
            top_children.push((key, kind));
        }
        if options.ghost_children() && matches!(map.placement(key), Placement::Ancestor(_)) {
            for child in morton::children(key).expect("an ancestor of a block has children") {
                let kind = map
                    .top_kind(child)
                    .expect("a child of an ancestor of the blocks is a top-tree key");
                top_children.push((child, kind));
            }
        }
    }
    for (key, kind) in top_children {
        let existing = *all_keys.entry(key).or_insert(kind);
        debug_assert_eq!(existing, kind, "the map classifies a top-tree key once");
    }

    // 2. The push: every own key to the ranks that hold a same-level neighbour cell of
    // it in their S, with its children when it is interior and the layer is asked for.
    // A cell deeper than every block whose first finest descendant lies in this rank's
    // range is inside an own block: no target, and no search of the map.
    let own_finest = own_blocks
        .first()
        .zip(own_blocks.last())
        .map(|(&first, &last)| first_finest_descendant(first)..=last_finest_descendant(last));
    let is_own_cell = |cell: MortonKey| {
        morton::level(cell) > deepest_block
            && own_finest
                .as_ref()
                .is_some_and(|range| range.contains(&first_finest_descendant(cell)))
    };
    let mut send = vec![Vec::<PushedKey>::new(); size];
    let mut targets = Vec::new();
    for (&key, &kind) in all_keys.iter() {
        let is_leaf = match kind {
            KeyType::LocalLeaf => true,
            KeyType::LocalInterior => false,
            _ => continue,
        };
        targets.clear();
        for neighbour in valid_neighbours(key).filter(|&cell| !is_own_cell(cell)) {
            match map.placement(neighbour) {
                Placement::Block(b) | Placement::Below(b) => targets.push(map.block_owner(b)),
                Placement::Ancestor(_) => targets.extend(
                    map.sharers(neighbour)
                        .filter(|&sharer| !map.rank_blocks(sharer).is_empty()),
                ),
            }
        }
        targets.sort_unstable();
        targets.dedup();
        for &target in targets.iter().filter(|&&target| target != rank) {
            send[target].push(PushedKey { key, is_leaf });
            if !options.ghost_children() || is_leaf {
                continue;
            }
            for child in morton::children(key).expect("an interior key has children") {
                let child_kind = all_keys
                    .get(&child)
                    .expect("a local interior key holds all of its children locally");
                send[target].push(PushedKey {
                    key: child,
                    is_leaf: *child_kind == KeyType::LocalLeaf,
                });
            }
        }
    }
    let mut counts = Vec::with_capacity(size);
    let mut flat = Vec::new();
    for keys in &mut send {
        keys.sort_unstable();
        keys.dedup();
        counts.push(keys.len());
        flat.append(keys);
    }
    drop(send);
    let (received_counts, received) = sparse_all_to_allv(comm, &counts, &flat);
    drop(flat);

    // Keep what lies in H: a key of N(S), or a child of an interior key of N(S) with the
    // layer. A cell inside another rank's block that S names may lie below a leaf there,
    // so a sender cannot tell whether the receiver holds it; the receiver can.
    let mut start = 0;
    let mut ghosts = Vec::new();
    for (sender, &count) in received_counts.iter().enumerate() {
        for pushed in &received[start..start + count] {
            debug_assert_ne!(sender, rank, "no rank pushes to itself");
            debug_assert_eq!(map.owner(pushed.key), sender, "the sender owns the key");
            // Most pushed keys are children of a pushed key of N(S): the parent first.
            let keep = (options.ghost_children()
                && morton::parent(pushed.key).is_some_and(|parent| in_n(&all_keys, parent)))
                || in_n(&all_keys, pushed.key);
            if keep {
                let kind = if pushed.is_leaf {
                    KeyType::GhostLeaf(sender)
                } else {
                    KeyType::GhostInterior(sender)
                };
                ghosts.push((pushed.key, kind));
            }
        }
        start += count;
    }
    for (key, kind) in ghosts {
        // Every key below a block belongs to one rank, and a top-tree key is classified
        // by the map as its owner classifies it, so a pushed key never reclassifies one.
        let existing = *all_keys.entry(key).or_insert(kind);
        debug_assert_eq!(
            existing, kind,
            "a received ghost key must not reclassify an existing key"
        );
    }

    // The ghost-children guarantee, checked on the map that is returned.
    #[cfg(debug_assertions)]
    if options.ghost_children() {
        for (&key, &key_type) in all_keys.iter() {
            if key_type.is_ghost() {
                continue;
            }
            for neighbour in valid_neighbours(key) {
                let Some(&neighbour_type) = all_keys.get(&neighbour) else {
                    continue;
                };
                if matches!(neighbour_type, KeyType::LocalLeaf | KeyType::GhostLeaf(_)) {
                    continue;
                }
                let children = morton::children(neighbour)
                    .expect("an interior key is not at the deepest level");
                for child in children {
                    debug_assert!(
                        all_keys.contains_key(&child),
                        "the ghost-children layer must resolve every child of an interior neighbour"
                    );
                }
            }
        }
    }

    all_keys
}
