//! The plan's checks against the oracle: the held keys (`check_held_keys`), what a rank computes
//! (`computes`), and the numbering, leaves, lists, view invariants and rows (`check_plan`).

use super::*;

/// The held keys of `plan` against brute force over the gathered tree (Phase 5S T4, T5;
/// docs/design/scale-out.md §3.1, §4): exactly H = N(S) ∪ C(N(S)), so no key is held that
/// no list, halo or parent-child step of S names; and every kind the octree's: an own key
/// local, a shared ancestor `Global` (on one rank the root unless it is the only leaf), a
/// top-tree key above other ranks' blocks only a ghost of the rank of its first block,
/// every other key a ghost of its block's rank. Returns this rank's |H| and the number of
/// top-tree keys (blocks and ancestors of one) among them.
///
/// # Collective operation
/// Two all-gathers (the blocks and their counts); every rank must call it.
pub fn check_held_keys<C: CommunicatorCollectives>(
    name: &str,
    comm: &C,
    held: &HashMap<u64, KeyType>,
    octree: &Octree<'_, C>,
    global_leaves: &[u64],
) -> [usize; 2] {
    let nranks = comm.size() as usize;
    let rank = comm.rank() as usize;
    let own_blocks = octree.coarse_tree_leafs();
    let mut counts = vec![0usize; nranks];
    comm.all_gather_into(&own_blocks.len(), &mut counts[..]);
    let blocks = gather_to_all(own_blocks, comm);
    let mut owners = Vec::with_capacity(blocks.len());
    for (r, &count) in counts.iter().enumerate() {
        owners.extend(std::iter::repeat_n(r, count));
    }
    assert!(blocks.windows(2).all(|pair| pair[0] < pair[1]), "{name}");

    let mut tree: Vec<u64> = morton::get_interior_keys(global_leaves)
        .into_iter()
        .collect();
    tree.extend_from_slice(global_leaves);
    tree.sort_unstable();
    tree.dedup();
    let in_tree = |key: u64| tree.binary_search(&key).is_ok();
    let is_leaf = |key: u64| global_leaves.binary_search(&key).is_ok();
    // The first block at or below `key`, and the block a key below the blocks lies in.
    let first_block = |key: u64| blocks.iter().position(|&block| is_ancestor(key, block));
    let block_of = |key: u64| blocks.iter().position(|&block| is_ancestor(block, key));

    // T: every block and every ancestor of one.
    let mut top: Vec<u64> = Vec::new();
    for &block in &blocks {
        let mut key = Some(block);
        while let Some(k) = key {
            top.push(k);
            key = morton::parent(k);
        }
    }
    top.sort_unstable();
    top.dedup();

    // S: the own keys and the shared ancestors; N(S) and C(N(S)) by geometry.
    let own = |key: u64| own_blocks.iter().any(|&block| is_ancestor(block, key));
    let shared = |key: u64| {
        own_blocks
            .iter()
            .any(|&block| block != key && is_ancestor(key, block))
    };
    let s: Vec<u64> = tree
        .iter()
        .copied()
        .filter(|&key| own(key) || shared(key))
        .collect();
    let mut essential = s.clone();
    for &key in &s {
        let (level, index) = morton::decode(key);
        let cells = 1i64 << level;
        for offset in 0..27 {
            let d = [offset % 3, offset / 3 % 3, offset / 9].map(|d| d as i64 - 1);
            let cell = [0, 1, 2].map(|k| index[k] as i64 + d[k]);
            if cell.iter().all(|&c| (0..cells).contains(&c)) {
                let neighbour = morton::from_index_and_level(cell.map(|c| c as usize), level);
                if in_tree(neighbour) {
                    essential.push(neighbour);
                }
            }
        }
    }
    essential.sort_unstable();
    essential.dedup();
    let children: Vec<u64> = essential
        .iter()
        .filter(|&&key| !is_leaf(key))
        .flat_map(|&key| morton::children(key).unwrap())
        .collect();
    essential.extend(children);
    essential.sort_unstable();
    essential.dedup();

    let mut actual: Vec<u64> = held.keys().copied().collect();
    actual.sort_unstable();
    let extra: Vec<u64> = actual
        .iter()
        .copied()
        .filter(|key| essential.binary_search(key).is_err())
        .collect();
    let missing: Vec<u64> = essential
        .iter()
        .copied()
        .filter(|key| actual.binary_search(key).is_err())
        .collect();
    assert!(
        extra.is_empty() && missing.is_empty(),
        "rank {rank}: {name}: held keys not H: {} extra {extra:?}, {} missing {missing:?}",
        extra.len(),
        missing.len()
    );

    for (&key, &kind) in held {
        let above_blocks = top.binary_search(&key).is_ok() && blocks.binary_search(&key).is_err();
        let one_rank_root = nranks == 1 && key == morton::root() && !is_leaf(key);
        let expected = if shared(key) || one_rank_root {
            KeyType::Global
        } else if above_blocks {
            KeyType::GhostInterior(owners[first_block(key).expect("an ancestor of a block")])
        } else {
            let owner = owners[block_of(key).expect("a key below the blocks lies in one")];
            match (owner == rank, is_leaf(key)) {
                (true, true) => KeyType::LocalLeaf,
                (true, false) => KeyType::LocalInterior,
                (false, true) => KeyType::GhostLeaf(owner),
                (false, false) => KeyType::GhostInterior(owner),
            }
        };
        assert_eq!(kind, expected, "rank {rank}: {name}: kind of {key}");
    }
    let top_held = held
        .keys()
        .filter(|key| top.binary_search(key).is_ok())
        .count();
    [held.len(), top_held]
}

/// Whether this rank computes the multipole of the held `key`: a local key, or a `Global`
/// box it owns, the owner of a top-tree key being the rank of its first descendant block
/// (the octree's partition map; docs/design/scale-out.md §4.1).
pub fn computes<C: CommunicatorCollectives>(
    octree: &Octree<'_, C>,
    held: &HashMap<u64, KeyType>,
    key: u64,
) -> bool {
    match held[&key] {
        KeyType::LocalLeaf | KeyType::LocalInterior => true,
        KeyType::Global => {
            let map = octree.partition_map();
            map.owner(key) == map.rank()
        }
        KeyType::GhostLeaf(_) | KeyType::GhostInterior(_) => false,
    }
}

/// Compare the index-form lists of every local non-ghost box against the brute-force
/// oracle, through the key and index maps, and check the invariants of the views: a
/// `Global` box has its children in its global M2M row where `computed` says this rank
/// owns it, and an empty row elsewhere (Phase 5S T5). Under the empty-box rule `empty`
/// (Helmholtz CH4.0d1) the M2M rows hold the children whose subtrees hold a source, and a
/// box whose subtree holds no target has no parent row.
pub fn check_plan(
    name: &str,
    all_keys: &HashMap<u64, KeyType>,
    oracle: &OracleLists,
    plan: &Plan,
    coarse_blocks: &[u64],
    computed: impl Fn(u64) -> bool,
    empty: Option<&EmptyOracle>,
) {
    let index = plan.index();
    let leaves = index.leaves();
    let mut own_blocks = coarse_blocks.to_vec();
    own_blocks.sort_unstable();
    assert_eq!(plan.coarse_blocks(), own_blocks, "{name}: coarse blocks");

    // The numbering: every held key, in Morton order per level.
    let mut held = 0;
    for level in 0..index.nlevels() {
        let level_keys = index.keys(level);
        assert!(level_keys.windows(2).all(|pair| pair[0] < pair[1]));
        for (i, &key) in level_keys.iter().enumerate() {
            assert_eq!(morton::level(key), level);
            assert_eq!(
                index.kind(level, i),
                all_keys[&key],
                "{name}: kind of {key}"
            );
            assert_eq!(index.find(key), Some((level, i as u32)));
        }
        held += level_keys.len();
    }
    assert_eq!(held, all_keys.len(), "{name}: held keys");

    // The leaves: local ones by (level, key), then the ghosts named by U or X, by key.
    let mut local: Vec<(usize, u64)> = all_keys
        .iter()
        .filter(|&(_, &kind)| kind == KeyType::LocalLeaf)
        .map(|(&key, _)| (morton::level(key), key))
        .collect();
    local.sort_unstable();
    let numbered: Vec<(usize, u64)> = (0..leaves.nlocal())
        .map(|j| (leaves.level(j), leaves.key(j)))
        .collect();
    assert_eq!(numbered, local, "{name}: local leaves");
    let ghost_leaves: Vec<u64> = leaves.ghosts().map(|j| leaves.key(j)).collect();
    assert!(ghost_leaves.windows(2).all(|pair| pair[0] < pair[1]));
    let mut named = Vec::new();

    let leaf_key = |j: &u32| leaves.key(*j as usize);
    for level in 0..index.nlevels() {
        let lists = plan.level(level);
        let local = leaves.local(level);
        let key_on = |level: usize| move |i: &u32| index.key(level, *i as usize);

        for (i, &key) in index.keys(level).iter().enumerate() {
            let kind = index.kind(level, i);
            if kind.is_ghost() {
                assert!(lists.v().row(i).0.is_empty() && lists.x().row(i).is_empty());
                assert!(lists.l2l().row(i).0.is_empty() && lists.p2m().row(i).is_empty());
                assert!(lists.m2m_local().row(i).0.is_empty());
                assert!(lists.m2m_global().row(i).0.is_empty());
                continue;
            }
            let expected = &oracle[&key];
            let mut v: Vec<u64> = lists.v().row(i).0.iter().map(key_on(level)).collect();
            let mut x: Vec<u64> = lists.x().row(i).iter().map(leaf_key).collect();
            v.sort_unstable();
            x.sort_unstable();
            let (u, w) = match index.box_leaf(level, i) {
                Some(leaf) => {
                    let r = leaf as usize - local.start;
                    let near: Vec<u64> = lists.near().row(r).iter().map(leaf_key).collect();
                    assert!(
                        near.contains(&key),
                        "{name}: near list of {key} lacks itself"
                    );
                    let mut u: Vec<u64> = near.into_iter().filter(|&e| e != key).collect();
                    u.sort_unstable();
                    let w: Vec<u64> = lists.w().row(r).iter().map(key_on(level + 1)).collect();
                    (u, w)
                }
                None => (Vec::new(), Vec::new()),
            };
            for (list_name, actual, expected) in [
                ("U", &u, &expected[0]),
                ("V", &v, &expected[1]),
                ("W", &w, &expected[2]),
                ("X", &x, &expected[3]),
            ] {
                assert_eq!(
                    actual, expected,
                    "{name}: index-form {list_name}-list of {key}"
                );
            }
            named.extend(
                u.iter()
                    .chain(&x)
                    .copied()
                    .filter(|entry| all_keys[entry].is_ghost()),
            );

            // Octant views: the children of non-ghost interiors, the parent of every box.
            let (children, octants) = match kind {
                KeyType::LocalInterior => lists.m2m_local().row(i),
                KeyType::Global => lists.m2m_global().row(i),
                _ => (&[][..], &[][..]),
            };
            let children: Vec<u64> = children.iter().map(key_on(level + 1)).collect();
            assert_eq!(
                plan.computes(level, i),
                computed(key),
                "{name}: owner of {key}"
            );
            if kind == KeyType::LocalInterior || (kind == KeyType::Global && computed(key)) {
                let (kept, kept_octants) = kept_children(empty, key);
                assert_eq!(children, kept, "{name}: children");
                assert_eq!(octants, kept_octants);
            } else {
                assert!(children.is_empty());
            }
            // P2: no parent for a `Global` box whose local this rank does not need.
            let (parents, octants) = lists.l2l().row(i);
            let parents: Vec<u64> = parents.iter().map(key_on(level.wrapping_sub(1))).collect();
            let parent = morton::parent(key)
                .filter(|_| needs_local(all_keys, &own_blocks, key) && has_targets(empty, key));
            assert_eq!(parents, parent.into_iter().collect::<Vec<_>>(), "{name}");
            if parent.is_some() {
                assert_eq!(octants, [morton::child_index(key) as u8]);
            }
        }

        // The same pairs in both views, with offset indices that match the keys.
        for view in [lists.m2m_local(), lists.m2m_global(), lists.l2l()] {
            assert_eq!(grouped_rows(view), grouped_batches(view), "{name}: octants");
        }
        let v_pairs = grouped_rows(lists.v());
        assert_eq!(v_pairs, grouped_batches(lists.v()), "{name}: V batches");
        for &(t, s, d) in &v_pairs {
            let direction = {
                let (_, target) = morton::decode(index.key(level, t as usize));
                let (_, source) = morton::decode(index.key(level, s as usize));
                [0, 1, 2].map(|dim| target[dim] as i64 - source[dim] as i64)
            };
            assert_eq!(V_LIST_DIRECTIONS[d], direction);
            assert_eq!(offset_index(direction), Some(d));
        }

        // Rows cover the boxes of the level, and the local leaves of the level, once each.
        let nboxes = index.len(level);
        for nrows in [
            lists.v().nrows(),
            lists.x().nrows(),
            lists.m2m_local().nrows(),
            lists.m2m_global().nrows(),
            lists.l2l().nrows(),
            lists.p2m().nrows(),
        ] {
            assert_eq!(nrows, nboxes, "{name}: box rows of level {level}");
        }
        for nrows in [lists.near().nrows(), lists.w().nrows(), lists.l2p().nrows()] {
            assert_eq!(nrows, local.len(), "{name}: leaf rows of level {level}");
        }
        for (r, leaf) in local.enumerate() {
            assert_eq!(lists.l2p().row(r), [leaves.box_index(leaf)]);
        }

        // P1: X and near rows in the entry leaf's (level, key), on every rank count.
        for view in [lists.x(), lists.near()] {
            for t in 0..view.nrows() {
                let row: Vec<(usize, u64)> = view
                    .row(t)
                    .iter()
                    .map(|&j| (leaves.level(j as usize), leaves.key(j as usize)))
                    .collect();
                assert!(
                    row.windows(2).all(|pair| pair[0] < pair[1]),
                    "{name}: X or near row {t} of level {level} not in (level, key) order"
                );
            }
        }
    }

    named.sort_unstable();
    named.dedup();
    assert_eq!(ghost_leaves, named, "{name}: ghost leaves");
}
