use itertools::{Itertools, izip};
use rand::RngExt;
use rlst::distributed_tools::sort_to_bins;

use std::collections::{BTreeMap, HashMap};

use crate::{
    Octree,
    constants::{DEEPEST_LEVEL, NSIBLINGS},
    morton,
    octree::{
        KeyCount, KeyType, LeafLocation, LookupError, OctreeOptions, PartitionMap, balance_closure,
        checked_predecessor, compute_neighbours, count_duplicates, counts_fit_mpi_i32,
        create_local_tree, first_finest_descendant, generate_all_keys, heaviest_range,
        local_block_counts, local_coarse_tree_weights, local_leaf_for_key, merge_key_counts,
        owner_rank_for_key, partition_blocks, quantize_weights, rank_counts, refine_heavy_blocks,
        tree_bins, validate_fine_keys, validate_lookup_key, weight_rounds,
    },
    tools::{generate_random_keys, seeded_rng},
};

/// On one rank there is no push, so the ghost-children option must not change the
/// generated key map, which is the whole tree with the Phase 5 kinds: the root
/// `Global`, every other interior key local. The tree below is adaptive, so it has
/// interior keys at two levels and leaves at three.
#[test]
fn test_ghost_children_option_is_a_noop_on_one_rank() {
    let _universe = mpi::initialize().expect("this test owns MPI initialization");
    let comm = mpi::topology::SimpleCommunicator::self_comm();

    let octants = morton::children(morton::root()).unwrap();
    let grandchildren = morton::children(octants[0]).unwrap();
    let mut leaves = octants[1..].to_vec();
    leaves.extend_from_slice(&grandchildren[1..]);
    leaves.extend_from_slice(&morton::children(grandchildren[0]).unwrap());
    leaves.sort_unstable();
    let map = PartitionMap::new(vec![morton::root()], vec![0, 1], &[false], 0);

    let baseline = generate_all_keys(&leaves, &map, OctreeOptions::default(), &comm);
    let with_children = generate_all_keys(
        &leaves,
        &map,
        OctreeOptions::new().with_ghost_children(true),
        &comm,
    );
    assert_eq!(baseline, with_children);

    // A single rank holds the whole tree, so the guarantee is met either way.
    let mut expected: HashMap<_, _> = morton::get_interior_keys(&leaves)
        .into_iter()
        .map(|key| (key, KeyType::LocalInterior))
        .collect();
    expected.insert(morton::root(), KeyType::Global);
    expected.extend(leaves.iter().map(|&leaf| (leaf, KeyType::LocalLeaf)));
    assert_eq!(baseline, expected);
    for (&key, &key_type) in &baseline {
        if key_type == KeyType::LocalLeaf {
            continue;
        }
        for child in morton::children(key).unwrap() {
            assert!(baseline.contains_key(&child));
        }
    }

    // A root that is the only leaf is the only key, a local leaf.
    let map = PartitionMap::new(vec![morton::root()], vec![0, 1], &[true], 0);
    let root_only = generate_all_keys(&[morton::root()], &map, OctreeOptions::default(), &comm);
    assert_eq!(
        root_only,
        HashMap::from([(morton::root(), KeyType::LocalLeaf)])
    );

    // The neighbour map, built on the first `neighbour_map` call (Helmholtz CHA.14), is
    // `compute_neighbours` of the held keys, on the tree and on a copy that `repartition`
    // returns before and after the map was built.
    let mut rng = seeded_rng(14);
    let keys = generate_random_keys(500, &mut rng);
    let options = OctreeOptions::new()
        .with_max_fine_keys(4)
        .with_ghost_children(true);
    let tree = Octree::new(&keys, options, &comm);
    let expected = compute_neighbours(tree.all_keys());
    assert!(expected.len() > 1);
    let copy_before = tree.repartition(&vec![1.0; tree.coarse_tree_leafs().len()], None);
    assert_eq!(tree.neighbour_map(), &expected);
    assert!(std::ptr::eq(tree.neighbour_map(), tree.neighbour_map()));
    let copy_after = tree.repartition(&vec![1.0; tree.coarse_tree_leafs().len()], None);
    assert_eq!(copy_before.neighbour_map(), &expected);
    assert_eq!(copy_after.neighbour_map(), &expected);
}

#[test]
fn test_lookup_validation_and_checked_searches() {
    let first = morton::deepest_first();
    let last = morton::deepest_last();
    assert_eq!(
        validate_lookup_key(morton::invalid_key()),
        Err(LookupError::InvalidKey)
    );
    assert_eq!(validate_lookup_key(u64::MAX), Err(LookupError::InvalidKey));
    assert_eq!(
        validate_lookup_key(morton::root()),
        Err(LookupError::NotFinestLevel { level: 0 })
    );
    assert_eq!(
        validate_lookup_key(17),
        Err(LookupError::NotFinestLevel { level: 17 })
    );
    assert_eq!(validate_lookup_key(first), Ok(()));
    assert_eq!(morton::level(last), DEEPEST_LEVEL as usize);

    let bounds = [first, morton::from_index_and_level([1, 0, 0], 1)];
    assert_eq!(owner_rank_for_key(&bounds, first), Some(0));
    assert_eq!(owner_rank_for_key(&bounds, last), Some(1));
    assert_eq!(checked_predecessor(&[], first), None);
    assert_eq!(checked_predecessor(&bounds, 0), None);
}

#[test]
fn test_local_leaf_checked_containment_and_count_limits() {
    let root = morton::root();
    let query = morton::from_index_and_level([3, 2, 1], DEEPEST_LEVEL as usize);
    assert_eq!(local_leaf_for_key(&[root], query), Some(root));
    assert_eq!(local_leaf_for_key(&[query], query), Some(query));
    assert_eq!(local_leaf_for_key(&[], query), None);
    let later = morton::from_index_and_level([4, 0, 0], DEEPEST_LEVEL as usize);
    assert_eq!(local_leaf_for_key(&[later], query), None);
    assert!(counts_fit_mpi_i32(&[0, i32::MAX as usize]));
    assert!(!counts_fit_mpi_i32(&[i32::MAX as usize, 1]));
    assert!(!counts_fit_mpi_i32(&[usize::MAX]));
}

#[test]
fn test_lookup_mixed_leaf_intervals_and_partition_boundaries() {
    let root_children = morton::children(morton::root()).unwrap();
    let mut leaves = morton::children(root_children[0]).unwrap().to_vec();
    leaves.extend_from_slice(&root_children[1..]);
    leaves.sort_unstable();
    let finest_start = |key| {
        let (level, index) = morton::decode(key);
        let shift = DEEPEST_LEVEL as usize - level;
        morton::from_index_and_level(
            [index[0] << shift, index[1] << shift, index[2] << shift],
            DEEPEST_LEVEL as usize,
        )
    };

    let refined_start = finest_start(leaves[0]);
    let refined_shift = DEEPEST_LEVEL as usize - morton::level(leaves[7]);
    let refined_end = finest_start(leaves[7]) + ((1u64 << (3 * refined_shift)) - 1) * (1 << 15);
    assert_eq!(local_leaf_for_key(&leaves, refined_start), Some(leaves[0]));
    assert_eq!(local_leaf_for_key(&leaves, refined_end), Some(leaves[7]));
    let coarse_start = finest_start(root_children[1]);
    assert_eq!(
        local_leaf_for_key(&leaves, coarse_start),
        Some(root_children[1])
    );

    let bounds = [morton::deepest_first(), coarse_start];
    assert_eq!(owner_rank_for_key(&bounds, coarse_start), Some(1));
    assert_eq!(
        owner_rank_for_key(&bounds, coarse_start - (1 << 15)),
        Some(0)
    );

    // A predecessor can exist but still not contain the query.
    assert_eq!(
        local_leaf_for_key(&root_children[..2], finest_start(root_children[2])),
        None
    );
}

#[test]
fn test_lookup_packing_and_reply_restoration() {
    let split = morton::from_index_and_level([32768, 0, 0], DEEPEST_LEVEL as usize);
    let keys = [
        split,
        morton::root(),
        morton::deepest_first(),
        split,
        morton::invalid_key(),
    ];
    let bounds = [morton::deepest_first(), split];
    let packed = super::pack_lookup_queries(&keys, &bounds, 2);
    assert_eq!(packed.counts, vec![1, 2]);
    assert_eq!(packed.keys, vec![morton::deepest_first(), split, split]);
    assert_eq!(packed.original_indices, vec![2, 0, 3]);
    assert_eq!(
        packed.results[1],
        Some(Err(LookupError::NotFinestLevel { level: 0 }))
    );
    assert_eq!(packed.results[4], Some(Err(LookupError::InvalidKey)));

    let mut results = packed.results;
    super::scatter_lookup_replies(
        &mut results,
        packed.original_indices,
        [11, 22, 33],
        &keys,
        &bounds,
    );
    assert_eq!(
        results,
        vec![
            Some(Ok(LeafLocation {
                leaf: 22,
                owner_rank: 1
            })),
            Some(Err(LookupError::NotFinestLevel { level: 0 })),
            Some(Ok(LeafLocation {
                leaf: 11,
                owner_rank: 0
            })),
            Some(Ok(LeafLocation {
                leaf: 33,
                owner_rank: 1
            })),
            Some(Err(LookupError::InvalidKey)),
        ]
    );

    let empty = super::pack_lookup_queries(&[morton::root(), morton::invalid_key()], &bounds, 2);
    assert_eq!(empty.counts, vec![0, 0]);
    assert!(empty.keys.is_empty());
    assert!(empty.original_indices.is_empty());
}

#[test]
fn test_get_key_rank() {
    let mut rng = seeded_rng(0);

    let mut keys = generate_random_keys(50, &mut rng);

    keys.sort_unstable();

    let mid = keys[25];

    assert_eq!(Some(25), checked_predecessor(&keys, mid));

    // Now remove the mid index and do the same again.

    keys.remove(25);

    // The result should be 24.

    assert_eq!(Some(24), checked_predecessor(&keys, mid));

    // A key ordered below every element has no predecessor.

    assert_eq!(None, checked_predecessor(&keys, morton::root()));
}

#[test]
fn test_create_local_tree_refines_only_crowded_blocks() {
    let deepest = DEEPEST_LEVEL as usize;
    // Two neighbouring finest-level keys that share every ancestor but the last.
    let fine = [
        morton::deepest_first(),
        morton::from_index_and_level([1, 0, 0], deepest),
    ];
    let root = morton::root();

    // A block whose key count is within budget is kept as a leaf.
    assert_eq!(create_local_tree(&fine, &[root], deepest, 2, 0), vec![root]);
    // So is a block that may not be refined any further, whatever its count.
    assert_eq!(create_local_tree(&fine, &[root], 0, 1, 0), vec![root]);

    // A budget of one forces refinement all the way to the deepest level,
    // because the two keys only separate there.
    let leaves = create_local_tree(&fine, &[root], deepest, 1, 0);
    assert!(morton::is_complete_linear_octree(&leaves));
    assert_eq!(
        leaves.iter().map(|&key| morton::level(key)).max(),
        Some(deepest)
    );
    for &key in &fine {
        assert_eq!(
            leaves
                .iter()
                .filter(|&&leaf| morton::is_ancestor(leaf, key))
                .count(),
            1
        );
    }
    // Only the chain of blocks containing the keys is refined: each of the
    // levels above the deepest one contributes its other seven cells, and the
    // final split contributes all eight.
    assert_eq!(leaves.len(), 7 * (deepest - 1) + NSIBLINGS);

    // `max_level` caps the refinement and is clamped to the deepest level.
    let shallow = create_local_tree(&fine, &[root], 2, 1, 0);
    assert!(morton::is_complete_linear_octree(&shallow));
    assert!(shallow.iter().all(|&key| morton::level(key) <= 2));
    assert_eq!(create_local_tree(&fine, &[root], 100, 1, 0), leaves);

    // A coarse tree of several blocks keeps the empty ones untouched and
    // refines each crowded block independently.
    let octants = morton::children(root).unwrap();
    let refined = create_local_tree(&fine, &octants, 3, 1, 0);
    assert!(morton::is_complete_linear_octree(&refined));
    assert_eq!(
        refined
            .iter()
            .filter(|&&key| octants[1..].contains(&key))
            .count(),
        7
    );
    assert!(!refined.contains(&octants[0]));
}

/// The leaves of the rule by plain recursion from `key`: a box is split while it lies
/// above `max_level` and holds more than `max_keys` of the sorted distinct `keys`, or
/// holds one and lies above `min_level` (the census spike's prototype).
fn brute_force_leaves(
    key: morton::MortonKey,
    keys: &[morton::MortonKey],
    max_level: usize,
    max_keys: usize,
    min_level: usize,
    leaves: &mut Vec<morton::MortonKey>,
) {
    let level = morton::level(key);
    let split = keys.len() > max_keys || (!keys.is_empty() && level < min_level);
    if level >= max_level || !split {
        leaves.push(key);
        return;
    }
    let mut rest = keys;
    for child in morton::children(key).unwrap() {
        let n = rest.partition_point(|&k| morton::is_ancestor(child, k));
        let (mine, others) = rest.split_at(n);
        brute_force_leaves(child, mine, max_level, max_keys, min_level, leaves);
        rest = others;
    }
}

#[test]
fn test_create_local_tree_min_leaf_level_against_brute_force() {
    let deepest = DEEPEST_LEVEL as usize;
    let mut rng = seeded_rng(47);
    // A sparse uniform cloud and a dense cluster, so that the level rule and the
    // key rule each decide some boxes.
    let mut keys = generate_random_keys(150, &mut rng);
    for _ in 0..400 {
        keys.push(morton::from_index_and_level(
            [
                30000 + rng.random_range(0..400usize),
                2000 + rng.random_range(0..400usize),
                50000 + rng.random_range(0..400usize),
            ],
            deepest,
        ));
    }
    keys.sort_unstable();
    let distinct = morton::linearize(&keys);
    let root = morton::root();
    let octants = morton::children(root).unwrap();

    for max_keys in [1, 8, 64] {
        for max_level in [3, 5, 16] {
            let unruled = create_local_tree(&distinct, &[root], max_level, max_keys, 0);
            for min_level in 0..=6 {
                let label = format!("{max_keys} keys, levels {min_level}..{max_level}");
                let leaves = create_local_tree(&distinct, &[root], max_level, max_keys, min_level);
                let mut expected = Vec::new();
                brute_force_leaves(
                    root,
                    &distinct,
                    max_level,
                    max_keys,
                    min_level,
                    &mut expected,
                );
                assert_eq!(leaves, expected, "{label}");
                assert!(morton::is_complete_linear_octree(&leaves), "{label}");

                // Every leaf holding a key reaches the level, capped at
                // `max_level`; no leaf is deeper than `max_level`.
                let floor = min_level.min(max_level);
                for &leaf in &leaves {
                    assert!(morton::level(leaf) <= max_level, "{label}");
                    if distinct.iter().any(|&k| morton::is_ancestor(leaf, k)) {
                        assert!(morton::level(leaf) >= floor, "{label}");
                    }
                }

                // Level zero adds no condition, and the rule only refines.
                if min_level == 0 {
                    assert_eq!(leaves, unruled, "{label}");
                }
                assert!(leaves.len() >= unruled.len(), "{label}");

                // From blocks that are nodes of the tree, the same leaves.
                if min_level >= 1 {
                    let from_octants =
                        create_local_tree(&distinct, &octants, max_level, max_keys, min_level);
                    assert_eq!(from_octants, leaves, "{label}");
                }
            }
        }
    }

    // A level above `max_level` acts as `max_level`.
    assert_eq!(
        create_local_tree(&distinct, &[root], 4, 8, 16),
        create_local_tree(&distinct, &[root], 4, 8, 4)
    );
}

#[test]
fn test_compute_neighbours_uses_coarser_parents_and_skips_ghosts() {
    // One level-one octant is refined; the remaining seven stay leafs, one of
    // them owned by another rank.
    let octants = morton::children(morton::root()).unwrap();
    let refined = morton::children(octants[0]).unwrap();
    let ghost = octants[7];

    let mut all_keys = HashMap::<morton::MortonKey, KeyType>::new();
    all_keys.insert(morton::root(), KeyType::Global);
    all_keys.insert(octants[0], KeyType::LocalInterior);
    for &octant in &octants[1..] {
        all_keys.insert(octant, KeyType::LocalLeaf);
    }
    all_keys.insert(ghost, KeyType::GhostLeaf(1));
    for &key in &refined {
        all_keys.insert(key, KeyType::LocalLeaf);
    }

    let neighbours = compute_neighbours(&all_keys);

    // Ghosts get no entry of their own, every other key does.
    assert!(!neighbours.contains_key(&ghost));
    assert_eq!(neighbours.len(), all_keys.len() - 1);

    // All 26 neighbours of the root are invalid, so its list is empty.
    assert_eq!(neighbours[&morton::root()], Vec::new());

    // An interior key keeps its same-level neighbours.
    assert_eq!(
        neighbours[&octants[0]],
        morton::neighbours(octants[0])
            .iter()
            .copied()
            .filter(|&key| morton::is_valid(key))
            .collect_vec()
    );

    // The refined cell at the centre of the domain touches all 26 neighbouring
    // cells: seven siblings on its own level, the other nineteen only through
    // their parents, the seven coarser level-one leafs, each listed once.
    let centre = morton::from_index_and_level([1, 1, 1], 2);
    assert!(refined.contains(&centre));
    let entry = &neighbours[&centre];
    assert_eq!(entry.len(), 2 * (NSIBLINGS - 1));
    assert_eq!(entry.iter().unique().count(), entry.len());
    let (same_level, coarser): (Vec<_>, Vec<_>) = entry
        .iter()
        .partition(|&&key| morton::level(key) == morton::level(centre));
    assert_eq!(same_level.len(), NSIBLINGS - 1);
    assert!(
        same_level
            .iter()
            .all(|&&key| refined.contains(&key) && key != centre)
    );
    assert_eq!(
        coarser.iter().copied().sorted().collect_vec(),
        octants[1..].iter().collect_vec()
    );
    // A ghost is not a key of the map, but it is still a neighbour value.
    assert!(entry.contains(&ghost));
}

#[test]
fn test_validate_fine_keys_names_the_offending_key() {
    let first = morton::deepest_first();
    assert_eq!(validate_fine_keys(&[]), Ok(()));
    assert_eq!(
        validate_fine_keys(&[first, first, morton::deepest_last()]),
        Ok(())
    );

    let invalid = validate_fine_keys(&[first, morton::invalid_key()]).unwrap_err();
    assert!(invalid.contains("position 1"));
    assert!(invalid.contains("invalid"));

    let coarse = validate_fine_keys(&[morton::from_index_and_level([1, 0, 0], 5)]).unwrap_err();
    assert!(coarse.contains("position 0"));
    assert!(coarse.contains("level 5"));

    // The root is a valid key but not a construction key.
    assert!(validate_fine_keys(&[morton::root()]).is_err());
}

/// The cut of `partition_blocks`, by brute force: boundary p is the last boundary
/// at or after boundary p - 1 whose prefix weight is closest to W p / P.
fn nearest_boundaries(weights: &[u64], size: usize) -> Vec<usize> {
    let total: u64 = weights.iter().sum();
    let prefix = std::iter::once(0)
        .chain(weights.iter().scan(0, |sum, &weight| {
            *sum += weight;
            Some(*sum)
        }))
        .collect_vec();
    let mut bounds = vec![0];
    for p in 1..size {
        let target = total as i128 * p as i128;
        let distance = |b: usize| (size as i128 * prefix[b] as i128 - target).abs();
        let start = *bounds.last().unwrap();
        let best = (start..=weights.len()).map(distance).min().unwrap();
        let last_best = (start..=weights.len())
            .rev()
            .find(|&b| distance(b) == best)
            .unwrap();
        bounds.push(last_best);
    }
    bounds.push(weights.len());
    bounds
}

#[test]
fn test_partition_blocks_cuts_at_the_nearest_block_boundary() {
    // Unit weights split evenly.
    assert_eq!(partition_blocks(&[1, 1, 1, 1], 2), vec![0, 2, 4]);
    assert_eq!(partition_blocks(&[1, 1, 1, 1, 1, 1], 3), vec![0, 2, 4, 6]);
    assert_eq!(partition_blocks(&[1, 1, 1], 3), vec![0, 1, 2, 3]);
    // The overshoot of the former rule: a prefix just short of the target took
    // one block more (5 of 8 octants at 2 ranks). The nearest boundary is 4.
    assert_eq!(
        partition_blocks(&[100, 100, 100, 98, 100, 100, 100, 100], 2),
        vec![0, 4, 8]
    );
    // Zero-weight blocks between two boundaries at the same distance go to the
    // earlier range: ties take the last boundary.
    assert_eq!(partition_blocks(&[0, 2, 0, 0, 2, 0], 2), vec![0, 4, 6]);
    // A block heavier than a fair share goes whole to one range.
    assert_eq!(partition_blocks(&[1, 10, 1], 3), vec![0, 1, 2, 3]);
    assert_eq!(partition_blocks(&[10, 1, 1], 2), vec![0, 1, 3]);
    // Ranges may be empty: fewer blocks than ranges, a heavy block, no weight.
    assert_eq!(partition_blocks(&[5], 3), vec![0, 0, 1, 1]);
    assert_eq!(partition_blocks(&[5], 8), vec![0, 0, 0, 0, 1, 1, 1, 1, 1]);
    assert_eq!(partition_blocks(&[1, 30, 1], 4), vec![0, 1, 2, 2, 3]);
    assert_eq!(partition_blocks(&[0, 0, 0], 3), vec![0, 3, 3, 3]);
    assert_eq!(partition_blocks(&[], 2), vec![0, 0, 0]);
    // A single range takes everything.
    assert_eq!(partition_blocks(&[3, 0, 2], 1), vec![0, 3]);

    // Randomised, against the brute-force rule, with the bound of design O3:
    // no range weighs more than a fair share plus the heaviest block.
    let mut rng = seeded_rng(11);
    for _ in 0..500 {
        let nblocks = rng.random_range(0..40usize);
        let size = rng.random_range(1..12usize);
        let heavy = rng.random_range(1..200u64);
        let weights = (0..nblocks)
            .map(|_| match rng.random_range(0..4) {
                0 => 0,
                1 => heavy,
                _ => rng.random_range(0..10u64),
            })
            .collect_vec();
        let bounds = partition_blocks(&weights, size);
        assert_eq!(bounds, nearest_boundaries(&weights, size));
        assert_eq!(bounds.len(), size + 1);
        assert_eq!((bounds[0], bounds[size]), (0, nblocks));
        assert!(bounds.iter().tuple_windows().all(|(a, b)| a <= b));
        let total: u64 = weights.iter().sum();
        let heaviest = weights.iter().copied().max().unwrap_or(0);
        for (&start, &end) in bounds.iter().tuple_windows() {
            let weight: u64 = weights[start..end].iter().sum();
            assert!(weight * size as u64 <= total + heaviest * size as u64);
        }
    }
}

/// The second cut (Phase 5S S3): real weights scaled to integers and cut by
/// [`partition_blocks`], with heavy blocks, ties and empty ranges.
#[test]
fn test_cut_by_real_weights() {
    let cut = |weights: &[f64], size| partition_blocks(&quantize_weights(weights), size);

    // The scaling: integers proportional to the weights, summing to about 2⁵².
    assert_eq!(
        quantize_weights(&[1.0, 0.0, 3.0]),
        vec![1 << 50, 0, 3 << 50]
    );
    assert_eq!(quantize_weights(&[0.0, 0.0]), vec![0, 0]);
    assert!(quantize_weights(&[]).is_empty());
    // Only the ratios matter.
    assert_eq!(
        quantize_weights(&[2.5e-9, 7.5e-9]),
        quantize_weights(&[2.5e6, 7.5e6])
    );

    // The heaviest range of a cut, which the minimum gain compares.
    assert_eq!(heaviest_range(&[1, 2, 3, 4], &[0, 3, 4]), 6);
    assert_eq!(heaviest_range(&[1, 2, 3, 4], &[0, 2, 2, 4]), 7);
    assert_eq!(heaviest_range(&[], &[0, 0, 0]), 0);

    // Unit weights split evenly, as by keys.
    assert_eq!(cut(&[1.0; 4], 2), vec![0, 2, 4]);
    assert_eq!(cut(&[0.5; 6], 3), vec![0, 2, 4, 6]);
    // Heavy blocks: the cut follows the weight, not the number of blocks.
    assert_eq!(
        cut(&[9.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0], 2),
        vec![0, 1, 10]
    );
    assert_eq!(cut(&[1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 6.0], 2), vec![0, 6, 7]);
    // A block heavier than a fair share goes whole to one range, and the
    // neighbouring ranges may be empty.
    assert_eq!(cut(&[1.0, 30.0, 1.0], 4), vec![0, 1, 2, 2, 3]);
    assert_eq!(cut(&[100.0], 3), vec![0, 0, 1, 1]);
    // Ties: zero weights between two equally close boundaries go to the earlier
    // range (the later boundary), also in tiny real weights.
    assert_eq!(cut(&[0.0, 2.0, 0.0, 0.0, 2.0, 0.0], 2), vec![0, 4, 6]);
    assert_eq!(cut(&[0.0, 1e-300, 0.0, 0.0, 1e-300, 0.0], 2), vec![0, 4, 6]);
    // No weight at all: the first range takes every block, the others are empty.
    assert_eq!(cut(&[0.0, 0.0, 0.0], 3), vec![0, 3, 3, 3]);
    assert_eq!(cut(&[], 2), vec![0, 0, 0]);
    // One range takes everything.
    assert_eq!(cut(&[3.0, 0.0, 2.0], 1), vec![0, 3]);

    // Randomised, against the nearest boundaries of the real weights and the bound
    // of design O3: no range weighs more than a fair share plus the heaviest block
    // (up to the scaling's rounding, one unit per block).
    let mut rng = seeded_rng(17);
    for _ in 0..500 {
        let nblocks = rng.random_range(0..40usize);
        let size = rng.random_range(1..12usize);
        let heavy = rng.random_range(1.0..1e6f64);
        let weights = (0..nblocks)
            .map(|_| match rng.random_range(0..4) {
                0 => 0.0,
                1 => heavy,
                _ => rng.random_range(0.0..10.0f64),
            })
            .collect_vec();
        let bounds = cut(&weights, size);
        assert_eq!(bounds.len(), size + 1);
        assert_eq!((bounds[0], bounds[size]), (0, nblocks));
        assert!(bounds.iter().tuple_windows().all(|(a, b)| a <= b));
        let total: f64 = weights.iter().sum();
        let heaviest = weights.iter().copied().fold(0.0f64, f64::max);
        for (&start, &end) in bounds.iter().tuple_windows() {
            let weight: f64 = weights[start..end].iter().sum();
            assert!(weight <= total / size as f64 + heaviest + 1e-9 * total);
        }
        // Each boundary is a nearest boundary of the real prefix weights, within the
        // rounding of the scaling.
        let mut prefix = vec![0.0f64];
        for &weight in &weights {
            prefix.push(prefix.last().unwrap() + weight);
        }
        for p in 1..size {
            let target = total * p as f64 / size as f64;
            let best = (bounds[p - 1]..=nblocks)
                .map(|b| (prefix[b] - target).abs())
                .fold(f64::INFINITY, f64::min);
            assert!((prefix[bounds[p]] - target).abs() <= best + 1e-9 * total.max(1.0));
        }
    }
}

#[test]
fn test_tree_bins_give_empty_ranks_the_next_bound() {
    let octants = morton::children(morton::root()).unwrap();
    let after = morton::invalid_key();
    // Every range non-empty: each rank's first block.
    assert_eq!(
        tree_bins(&octants, &[0, 3, 8]),
        vec![octants[0], octants[3]]
    );
    // Empty ranges first, in the middle and last.
    assert_eq!(
        tree_bins(&octants, &[0, 0, 2, 2, 8, 8]),
        vec![octants[0], octants[0], octants[2], octants[2], after]
    );
    // The root as the only block, on the middle rank of three.
    assert_eq!(
        tree_bins(&[morton::root()], &[0, 0, 1, 1]),
        vec![morton::root(), morton::root(), after]
    );

    // The owner of every key is never a rank without blocks, and it is the rank
    // whose range holds the key's block; the bins sort keys the same way.
    let mut rng = seeded_rng(4);
    let mut keys = generate_random_keys(300, &mut rng);
    keys.sort_unstable();
    let mut blocks = morton::children(octants[3]).unwrap().to_vec();
    blocks.extend_from_slice(&octants[..3]);
    blocks.extend_from_slice(&octants[4..]);
    blocks.sort_unstable();
    for partition in [
        vec![0, 0, 5, 5, 9, 15, 15],
        vec![0, 15, 15, 15],
        vec![0, 0, 0, 15],
        vec![0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15],
    ] {
        let bins = tree_bins(&blocks, &partition);
        assert!(bins.iter().tuple_windows().all(|(a, b)| a <= b));
        for &key in &keys {
            let owner = owner_rank_for_key(&bins, key).unwrap();
            assert!(partition[owner] < partition[owner + 1]);
            let block = (partition[owner]..partition[owner + 1])
                .find(|&b| morton::is_ancestor(blocks[b], key));
            assert!(block.is_some());
        }
        let counts = sort_to_bins(&keys, &bins);
        for (owner, &count) in counts.iter().enumerate() {
            let expected = keys
                .iter()
                .filter(|&&key| owner_rank_for_key(&bins, key) == Some(owner))
                .count();
            assert_eq!(count, expected);
        }
    }
}

#[test]
fn test_refine_heavy_blocks_on_hand_made_counts() {
    let root = morton::root();
    let octants = morton::children(root).unwrap();
    // The root, heavier than W / (k P) with k P = 2, splits.
    assert_eq!(
        refine_heavy_blocks(&[root], &[3], &[3], 2, 1, 16),
        Some(octants.to_vec())
    );
    // One factor alone keeps a block whole: at most `max_fine_keys` distinct
    // keys (a leaf of the one-rank tree, however heavy), the level limit, or a
    // weight of at most W / (k P). With a single block W / (k P) < w for k P > 1.
    assert_eq!(refine_heavy_blocks(&[root], &[1], &[1000], 16, 1, 16), None);
    assert_eq!(refine_heavy_blocks(&[root], &[4], &[1000], 16, 4, 16), None);
    assert_eq!(refine_heavy_blocks(&[root], &[9], &[9], 16, 1, 0), None);
    assert_eq!(refine_heavy_blocks(&[root], &[9], &[9], 1, 1, 16), None);

    // Several blocks: total 100, k P = 10, so blocks above 10 with more than two
    // distinct keys split, in place, keeping Morton order and completeness.
    let distinct = [5, 50, 2, 30, 3, 3, 0, 7];
    let weights = [5, 50, 20, 11, 10, 2, 0, 2];
    let refined = refine_heavy_blocks(&octants, &distinct, &weights, 10, 2, 16).unwrap();
    let mut expected = Vec::new();
    for (index, &octant) in octants.iter().enumerate() {
        if index == 1 || index == 3 {
            expected.extend(morton::children(octant).unwrap());
        } else {
            expected.push(octant);
        }
    }
    assert_eq!(refined, expected);
    assert!(morton::is_complete_linear_octree(&refined));
    // Nothing heavy left: no round.
    assert_eq!(
        refine_heavy_blocks(&octants, &[5; 8], &[1; 8], 8, 1, 16),
        None
    );
}

/// The coarse tree of O1, replayed serially as if one rank held every key: the
/// rounds of `compute_coarse_tree` without the all-reduce.
fn serial_coarse_tree(
    distinct_keys: &[morton::MortonKey],
    weighted_keys: &[morton::MortonKey],
    shares: u64,
    max_fine_keys: usize,
    max_level: usize,
) -> Vec<morton::MortonKey> {
    let count = |keys: &[morton::MortonKey], blocks: &[morton::MortonKey]| {
        local_coarse_tree_weights(keys, blocks)
            .into_iter()
            .map(|n| n as u64)
            .collect_vec()
    };
    let mut blocks = vec![morton::root()];
    while let Some(refined) = refine_heavy_blocks(
        &blocks,
        &count(distinct_keys, &blocks),
        &count(weighted_keys, &blocks),
        shares,
        max_fine_keys,
        max_level,
    ) {
        blocks = refined;
    }
    morton::balance(&blocks, morton::root())
}

#[test]
fn test_coarse_tree_by_weight_keeps_the_one_rank_leaves() {
    // Clustered keys with duplicates: a dense blob, a sparse cloud and one key
    // repeated many times. Every block is a node of the one-rank tree, so the
    // leaves refined and balanced from the blocks are the one-rank leaves, for
    // every refinement factor and rank count.
    let deepest = DEEPEST_LEVEL as usize;
    let mut rng = seeded_rng(21);
    let mut weighted = generate_random_keys(300, &mut rng);
    for _ in 0..700 {
        weighted.push(morton::from_index_and_level(
            [
                40000 + rng.random_range(0..300usize),
                1000 + rng.random_range(0..300usize),
                20000 + rng.random_range(0..300usize),
            ],
            deepest,
        ));
    }
    weighted.extend(std::iter::repeat_n(
        morton::from_index_and_level([5, 60000, 7], deepest),
        500,
    ));
    weighted.sort_unstable();
    let distinct = morton::linearize(&weighted);

    // The minimum leaf level refines only below the blocks, so it keeps them nodes
    // of the one-rank tree as well.
    for (max_fine_keys, max_level, min_level) in [
        (1, 16, 0),
        (8, 16, 0),
        (8, 6, 0),
        (64, 16, 0),
        (8, 16, 4),
        (64, 16, 6),
        (8, 5, 6),
    ] {
        let one_rank = morton::balance(
            &create_local_tree(
                &distinct,
                &[morton::root()],
                max_level,
                max_fine_keys,
                min_level,
            ),
            morton::root(),
        );
        for shares in [1, 2, 8, 64, 512] {
            let blocks = serial_coarse_tree(&distinct, &weighted, shares, max_fine_keys, max_level);
            assert!(morton::is_complete_linear_and_balanced(&blocks));
            assert!(blocks.iter().all(|&b| morton::level(b) <= max_level));
            let leaves = morton::balance(
                &create_local_tree(&distinct, &blocks, max_level, max_fine_keys, min_level),
                morton::root(),
            );
            assert_eq!(
                leaves, one_rank,
                "{max_fine_keys} {max_level} {min_level} {shares}"
            );

            // No block that the rule could still split is heavier than
            // W / shares.
            let distinct_counts = local_coarse_tree_weights(&distinct, &blocks);
            let weights = local_coarse_tree_weights(&weighted, &blocks);
            for (&block, &d, &w) in izip!(&blocks, &distinct_counts, &weights) {
                if d > max_fine_keys && morton::level(block) < max_level {
                    assert!(w as u64 * shares <= weighted.len() as u64);
                }
            }
        }
    }
}

#[test]
fn test_local_coarse_tree_weights_counts_descendants_per_block() {
    let octants = morton::children(morton::root()).unwrap();
    let mut rng = seeded_rng(5);
    let mut keys = generate_random_keys(200, &mut rng);
    keys.sort_unstable();

    let weights = local_coarse_tree_weights(&keys, &octants);
    assert_eq!(weights.iter().sum::<usize>(), keys.len());
    for (&block, &weight) in octants.iter().zip(&weights) {
        let expected = keys
            .iter()
            .filter(|&&key| morton::is_ancestor(block, key))
            .count();
        assert_eq!(weight, expected);
    }

    // Duplicates count once each.
    let mut doubled = keys.iter().flat_map(|&key| [key, key]).collect_vec();
    doubled.sort_unstable();
    assert_eq!(
        local_coarse_tree_weights(&doubled, &octants),
        weights.iter().map(|&w| 2 * w).collect_vec()
    );

    // A single block holds everything; no keys means no weight.
    assert_eq!(
        local_coarse_tree_weights(&keys, &[morton::root()]),
        vec![200]
    );
    assert_eq!(local_coarse_tree_weights(&[], &octants), vec![0; 8]);

    // Blocks at mixed levels.
    let mut blocks = morton::children(octants[0]).unwrap().to_vec();
    blocks.extend_from_slice(&octants[1..]);
    let weights = local_coarse_tree_weights(&keys, &blocks);
    assert_eq!(weights.iter().sum::<usize>(), keys.len());
}

#[test]
fn test_weight_rounds_on_hand_made_counts() {
    let root = morton::root();
    let octants = morton::children(root).unwrap();

    // A single block: with one share the root never weighs more than W / 1, with
    // no keys nothing weighs anything, and `max_level` 0 keeps the root whole.
    assert_eq!(
        weight_rounds(1, 16, |blocks| vec![7; blocks.len()]),
        (vec![root], vec![7])
    );
    assert_eq!(
        weight_rounds(64, 16, |blocks| vec![0; blocks.len()]),
        (vec![root], vec![0])
    );
    assert_eq!(
        weight_rounds(64, 0, |blocks| vec![9; blocks.len()]),
        (vec![root], vec![9])
    );

    // Heavy blocks, by hand: W = 100 and k P = 8, so a block splits above 12.5.
    // The root splits, then its first octant (60), then the first two of that
    // octant's children (20 each); their children are light.
    let grandchildren = morton::children(octants[0]).unwrap();
    let first = morton::children(grandchildren[0]).unwrap();
    let second = morton::children(grandchildren[1]).unwrap();
    let mut hand_made = HashMap::new();
    hand_made.insert(root, 100);
    for (blocks, weights) in [
        (octants, [60, 10, 10, 5, 5, 5, 5, 0]),
        (grandchildren, [20, 20, 5, 5, 5, 5, 0, 0]),
        (first, [10, 5, 5, 0, 0, 0, 0, 0]),
        (second, [4, 4, 4, 4, 4, 0, 0, 0]),
    ] {
        hand_made.extend(blocks.into_iter().zip(weights));
    }
    let mut rounds = 0;
    let mut weigh = |blocks: &[morton::MortonKey]| {
        rounds += 1;
        blocks.iter().map(|block| hand_made[block]).collect_vec()
    };
    let (blocks, weights) = weight_rounds(8, 16, &mut weigh);
    let mut expected = first.to_vec();
    expected.extend(second);
    expected.extend_from_slice(&grandchildren[2..]);
    expected.extend_from_slice(&octants[1..]);
    assert_eq!(blocks, expected);
    assert_eq!(
        weights,
        expected.iter().map(|block| hand_made[block]).collect_vec()
    );
    assert_eq!(rounds, 4);
    // `max_level` 2 keeps the grandchildren whole.
    let mut rounds = 0;
    let (blocks, _) = weight_rounds(8, 2, |blocks: &[morton::MortonKey]| {
        rounds += 1;
        blocks.iter().map(|block| hand_made[block]).collect_vec()
    });
    let mut expected = grandchildren.to_vec();
    expected.extend_from_slice(&octants[1..]);
    assert_eq!((blocks, rounds), (expected, 3));

    // One key, repeated: no distinct-key rule, so its block splits down to
    // `max_level`, one level per round, seven siblings left on each level.
    let key = morton::from_index_and_level([12345, 678, 9], DEEPEST_LEVEL as usize);
    let keys = vec![key; 40];
    for max_level in [5, 16] {
        let mut rounds = 0;
        let (blocks, weights) = weight_rounds(16, max_level, |blocks: &[morton::MortonKey]| {
            rounds += 1;
            local_coarse_tree_weights(&keys, blocks)
                .into_iter()
                .map(|count| count as u64)
                .collect_vec()
        });
        assert_eq!(rounds, max_level + 1);
        assert_eq!(blocks.len(), 7 * max_level + 1);
        assert!(morton::is_complete_linear_octree(&blocks));
        let heavy = blocks
            .iter()
            .position(|&b| morton::is_ancestor(b, key))
            .unwrap();
        assert_eq!(morton::level(blocks[heavy]), max_level);
        assert_eq!(weights[heavy], 40);
        assert_eq!(weights.iter().sum::<u64>(), 40);
    }

    // Clustered keys: every block above `max_level` is at most W / (k P), and
    // every block below the root has a parent that was heavier.
    let mut rng = seeded_rng(29);
    let mut keys = generate_random_keys(300, &mut rng);
    for _ in 0..900 {
        keys.push(morton::from_index_and_level(
            [
                30000 + rng.random_range(0..100usize),
                500 + rng.random_range(0..100usize),
                9000 + rng.random_range(0..100usize),
            ],
            DEEPEST_LEVEL as usize,
        ));
    }
    keys.sort_unstable();
    let count = |block| {
        keys.iter()
            .filter(|&&key| morton::is_ancestor(block, key))
            .count() as u64
    };
    for (shares, max_level) in [(2, 16), (16, 16), (64, 16), (512, 4)] {
        let (blocks, weights) = weight_rounds(shares, max_level, |blocks| {
            local_coarse_tree_weights(&keys, blocks)
                .into_iter()
                .map(|count| count as u64)
                .collect_vec()
        });
        assert!(morton::is_complete_linear_octree(&blocks));
        for (&block, &weight) in blocks.iter().zip(&weights) {
            assert_eq!(weight, count(block));
            assert!(morton::level(block) <= max_level);
            if morton::level(block) < max_level {
                assert!(weight * shares <= keys.len() as u64);
            }
            if let Some(parent) = morton::parent(block) {
                assert!(count(parent) * shares > keys.len() as u64);
            }
        }
    }
}

#[test]
fn test_merge_key_counts_sums_the_runs() {
    let pair = |key, count| KeyCount { key, count };
    assert_eq!(count_duplicates(&[]), Vec::new());
    assert_eq!(
        count_duplicates(&[3, 3, 5, 9, 9, 9]),
        vec![pair(3, 2), pair(5, 1), pair(9, 3)]
    );

    // Duplicates across runs; empty runs first, in the middle and last.
    let runs = [
        pair(1, 2),
        pair(4, 1),
        pair(1, 3),
        pair(2, 1),
        pair(4, 5),
        pair(9, 1),
    ];
    assert_eq!(
        merge_key_counts(&runs, &[0, 2, 0, 3, 1, 0]),
        vec![pair(1, 5), pair(2, 1), pair(4, 6), pair(9, 1)]
    );
    assert_eq!(merge_key_counts(&runs[..2], &[2]), runs[..2].to_vec());
    assert_eq!(merge_key_counts(&[], &[0, 0, 0]), Vec::new());
    assert_eq!(merge_key_counts(&[], &[]), Vec::new());

    // Randomised against a map: each rank's keys, few distinct and many
    // duplicates, deduplicated by the rank and merged by the receiver.
    let mut rng = seeded_rng(17);
    for _ in 0..100 {
        let mut expected = BTreeMap::<morton::MortonKey, u64>::new();
        let mut received = Vec::new();
        let mut lengths = Vec::new();
        for _ in 0..rng.random_range(0..9usize) {
            let mut keys = (0..rng.random_range(0..40usize))
                .map(|_| {
                    morton::from_index_and_level(
                        [rng.random_range(0..8usize), 0, 0],
                        DEEPEST_LEVEL as usize,
                    )
                })
                .collect_vec();
            keys.sort_unstable();
            for &key in &keys {
                *expected.entry(key).or_default() += 1;
            }
            let run = count_duplicates(&keys);
            lengths.push(run.len());
            received.extend(run);
        }
        assert_eq!(
            merge_key_counts(&received, &lengths),
            expected
                .into_iter()
                .map(|(key, count)| pair(key, count))
                .collect_vec()
        );
    }
}

#[test]
fn test_rank_counts_and_first_finest_descendants() {
    let deepest = DEEPEST_LEVEL as usize;
    let root = morton::root();
    assert_eq!(first_finest_descendant(root), morton::deepest_first());
    let key = morton::from_index_and_level([3, 5, 7], deepest);
    assert_eq!(first_finest_descendant(key), key);
    assert_eq!(
        first_finest_descendant(morton::from_index_and_level([1, 0, 1], 1)),
        morton::from_index_and_level([1 << 15, 0, 1 << 15], deepest)
    );

    // Keys of every level. The first finest descendant is the first finest key
    // under the key, and it does not decrease along sorted keys.
    let mut rng = seeded_rng(9);
    let fine = generate_random_keys(400, &mut rng);
    let mut coarse = fine
        .iter()
        .map(|&key| morton::ancestor_at_level(key, rng.random_range(0..=deepest)).unwrap())
        .collect_vec();
    coarse.sort_unstable();
    for &key in &coarse {
        let first = first_finest_descendant(key);
        assert!(morton::is_ancestor(key, first));
        assert_eq!(morton::level(first), deepest);
        assert!(first == morton::deepest_first() || !morton::is_ancestor(key, first - (1 << 15)));
    }
    assert!(
        coarse
            .iter()
            .map(|&key| first_finest_descendant(key))
            .tuple_windows()
            .all(|(a, b)| a <= b)
    );

    let mut keys = fine;
    keys.sort_unstable();
    let octants = morton::children(root).unwrap();
    let mut blocks = morton::children(octants[3]).unwrap().to_vec();
    blocks.extend_from_slice(&octants[..3]);
    blocks.extend_from_slice(&octants[4..]);
    blocks.sort_unstable();
    for partition in [
        vec![0, 0, 5, 5, 9, 15, 15],
        vec![0, 15, 15, 15],
        vec![0, 0, 0, 15],
        vec![0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15],
    ] {
        let bins = tree_bins(&blocks, &partition);
        let size = bins.len();
        // Finest keys as `sort_to_bins` sorts them, repeated and invalid bounds
        // included; no keys, no counts.
        assert_eq!(
            rank_counts(&keys, &bins, |&key| key),
            sort_to_bins(&keys, &bins)
        );
        assert_eq!(
            rank_counts(&[] as &[morton::MortonKey], &bins, |&key| key),
            vec![0; size]
        );
        // A key of any level goes to the owner of the block it lies in, or of its
        // first descendant block.
        let counts = rank_counts(&coarse, &bins, |&key| first_finest_descendant(key));
        assert_eq!(counts.iter().sum::<usize>(), coarse.len());
        let mut start = 0;
        for (rank, &count) in counts.iter().enumerate() {
            for &key in &coarse[start..start + count] {
                let block = blocks
                    .iter()
                    .position(|&block| {
                        morton::is_ancestor(block, key)
                            || morton::is_ancestor(key, block)
                                && first_finest_descendant(key) == first_finest_descendant(block)
                    })
                    .unwrap();
                assert!(partition[rank] <= block && block < partition[rank + 1]);
            }
            start += count;
        }
    }
}

#[test]
fn test_local_block_counts_against_the_expanded_keys() {
    let mut rng = seeded_rng(23);
    let mut weighted = generate_random_keys(200, &mut rng);
    weighted.extend_from_within(..50);
    weighted.extend(std::iter::repeat_n(weighted[7], 30));
    weighted.sort_unstable();
    let (keys, copies): (Vec<_>, Vec<_>) = count_duplicates(&weighted)
        .into_iter()
        .map(|pair| (pair.key, pair.count))
        .unzip();
    assert_eq!(keys, morton::linearize(&weighted));

    let octants = morton::children(morton::root()).unwrap();
    let mut blocks = morton::children(octants[2]).unwrap().to_vec();
    blocks.extend_from_slice(&octants[..2]);
    blocks.extend_from_slice(&octants[3..]);
    blocks.sort_unstable();
    let widen = |counts: Vec<usize>| counts.into_iter().map(|c| c as u64).collect_vec();
    let (distinct, weights) = local_block_counts(&keys, &copies, &blocks);
    assert_eq!(distinct, widen(local_coarse_tree_weights(&keys, &blocks)));
    assert_eq!(
        weights,
        widen(local_coarse_tree_weights(&weighted, &blocks))
    );
    assert_eq!(
        local_block_counts(&[], &[], &blocks),
        (vec![0; blocks.len()], vec![0; blocks.len()])
    );
}

/// S4's balance replayed serially on `size` ranks: the blocks of O1, the cut,
/// every rank's refined tree, its local closure linearized and routed by the first
/// finest descendants, and every rank's linearization of what it receives. The
/// union is the balanced tree of all the leaves, distributed by the bounds.
#[test]
fn test_routed_balance_against_morton_balance() {
    let deepest = DEEPEST_LEVEL as usize;
    let mut rng = seeded_rng(31);
    let mut weighted = generate_random_keys(200, &mut rng);
    for _ in 0..600 {
        weighted.push(morton::from_index_and_level(
            [
                50000 + rng.random_range(0..200usize),
                3000 + rng.random_range(0..200usize),
                41000 + rng.random_range(0..200usize),
            ],
            deepest,
        ));
    }
    weighted.extend(std::iter::repeat_n(
        morton::from_index_and_level([7, 61000, 300], deepest),
        300,
    ));
    weighted.sort_unstable();
    let distinct = morton::linearize(&weighted);

    let mut coarser_than_first_block = 0;
    for size in [1, 2, 3, 5, 8, 13] {
        for (max_fine_keys, max_level) in [(1, 16), (8, 16), (8, 5), (64, 16), (4, 2)] {
            let label = format!("{size} ranks, {max_fine_keys} keys, level {max_level}");
            let shares = 8 * size as u64;
            let blocks = serial_coarse_tree(&distinct, &weighted, shares, max_fine_keys, max_level);
            let weights = local_coarse_tree_weights(&weighted, &blocks)
                .into_iter()
                .map(|w| w as u64)
                .collect_vec();
            let partition = partition_blocks(&weights, size);
            let bounds = tree_bins(&blocks, &partition);
            let refined = (0..size)
                .map(|rank| {
                    let keys = distinct
                        .iter()
                        .copied()
                        .filter(|&key| owner_rank_for_key(&bounds, key) == Some(rank))
                        .collect_vec();
                    let own = &blocks[partition[rank]..partition[rank + 1]];
                    create_local_tree(&keys, own, max_level, max_fine_keys, 0)
                })
                .collect_vec();
            let leaves = refined.concat();
            let deepest_level = leaves.iter().map(|&key| morton::level(key)).max().unwrap();
            assert!(deepest_level > 0);

            // The Phase 5 balance: the union of the closures, linearized globally.
            let expected = morton::balance(&leaves, morton::root());
            let union = refined
                .iter()
                .flat_map(|keys| balance_closure(keys, deepest_level))
                .collect_vec();
            assert_eq!(morton::linearize(&union), expected, "{label}");

            let mut received = vec![Vec::new(); size];
            for keys in &refined {
                let closure = morton::linearize(&balance_closure(keys, deepest_level));
                let counts = rank_counts(&closure, &bounds, |&key| first_finest_descendant(key));
                let mut start = 0;
                for (rank, &count) in counts.iter().enumerate() {
                    let part = &closure[start..start + count];
                    coarser_than_first_block += part
                        .iter()
                        .filter(|&&key| owner_rank_for_key(&bounds, key) != Some(rank))
                        .count();
                    received[rank].extend_from_slice(part);
                    start += count;
                }
            }
            let balanced = received
                .iter()
                .map(|keys| morton::linearize(keys))
                .collect_vec();
            assert_eq!(balanced.concat(), expected, "{label}");
            for (rank, keys) in balanced.iter().enumerate() {
                assert!(
                    keys.iter()
                        .all(|&key| owner_rank_for_key(&bounds, key) == Some(rank)),
                    "{label}"
                );
            }
        }
    }
    // A closure key coarser than the first block of a rank sorts before that
    // rank's bound; by its own key it would go to an earlier rank, which holds
    // none of its descendants. The replay routed such keys.
    assert!(coarser_than_first_block > 0);
}
