//! The brute-force oracle: the U, V, W and X lists of every non-ghost key over the gathered global
//! tree (`oracle_lists`), with the empty-box rule's counts (`EmptyOracle`), the held keys and the
//! grouped rows and batches of the plan's views.

use super::*;

pub fn keys(points: &[[f64; 3]]) -> Vec<u64> {
    let mut array = rlst_dynamic_array!(f64, [3, points.len()]);
    for (j, point) in points.iter().enumerate() {
        for i in 0..3 {
            array[[i, j]] = point[i];
        }
    }
    points_to_morton(
        &array,
        DEEPEST_LEVEL as usize,
        &PhysicalBox::new([0.0, 0.0, 0.0, 1.0, 1.0, 1.0]),
    )
}

/// Inclusive index bounds of a box, expressed in cells of the deepest level.
fn deepest_bounds(key: u64) -> [[u64; 2]; 3] {
    let (level, index) = morton::decode(key);
    let size = 1u64 << (DEEPEST_LEVEL as usize - level);
    [0usize, 1, 2].map(|dim| {
        let low = index[dim] as u64 * size;
        [low, low + size - 1]
    })
}

/// Two boxes touch when their closed cubes intersect and neither contains the
/// other. Written independently of the implementation under test.
fn touching(a: u64, b: u64) -> bool {
    if is_ancestor(a, b) || is_ancestor(b, a) {
        return false;
    }
    let a_bounds = deepest_bounds(a);
    let b_bounds = deepest_bounds(b);
    (0..3).all(|dim| {
        a_bounds[dim][0] <= b_bounds[dim][1] + 1 && b_bounds[dim][0] <= a_bounds[dim][1] + 1
    })
}

/// Brute-force U-, V-, W- and X-lists of `key` from the global key set, using
/// only the geometric definitions. `keys` and `leaves` must be sorted.
fn oracle_lists(keys: &[u64], leaves: &[u64], key: u64) -> [Vec<u64>; 4] {
    let key_is_leaf = leaves.binary_search(&key).is_ok();
    let key_level = morton::level(key);
    let key_parent = morton::parent(key);
    let mut u = Vec::new();
    let mut v = Vec::new();
    let mut w = Vec::new();
    let mut x = Vec::new();
    for &other in keys {
        let other_is_leaf = leaves.binary_search(&other).is_ok();
        let other_level = morton::level(other);
        if key_is_leaf && other_is_leaf && other != key && touching(other, key) {
            u.push(other);
        }
        if let Some(parent) = key_parent {
            if other_level == key_level
                && let Some(other_parent) = morton::parent(other)
                && other_parent != parent
                && touching(other_parent, parent)
                && !touching(other, key)
            {
                v.push(other);
            }
            if other_is_leaf
                && other_level < key_level
                && touching(parent, other)
                && !touching(key, other)
            {
                x.push(other);
            }
        }
        if key_is_leaf
            && other_level > key_level
            && let Some(other_parent) = morton::parent(other)
            && touching(other_parent, key)
            && !touching(other, key)
        {
            w.push(other);
        }
    }
    [u, v, w, x]
}

/// The brute-force U-, V-, W- and X-lists of every non-ghost key of `all_keys`, by key,
/// over the gathered global tree. The reference for the plan, the multipole ghosts and
/// the pairs that an evaluation issues.
pub type OracleLists = HashMap<u64, [Vec<u64>; 4]>;

/// The empty-box rule's view of a scenario (Helmholtz CH4.0d1): the source and target
/// points in the subtree of every key, from the scenario's points over every rank.
pub struct EmptyOracle {
    sources: HashMap<u64, usize>,
    targets: HashMap<u64, usize>,
}

impl EmptyOracle {
    pub fn new((sources, targets): ScenarioPoints<'_>) -> Self {
        let subtree = |points: &[u64]| {
            let mut counts = HashMap::new();
            for &point in points {
                let mut key = Some(point);
                while let Some(k) = key {
                    *counts.entry(k).or_insert(0) += 1;
                    key = morton::parent(k);
                }
            }
            counts
        };
        Self {
            sources: subtree(sources),
            targets: subtree(targets),
        }
    }

    /// The source points in the subtree of `key`.
    pub fn sources(&self, key: u64) -> usize {
        self.sources.get(&key).copied().unwrap_or(0)
    }

    /// The target points in the subtree of `key`.
    pub fn targets(&self, key: u64) -> usize {
        self.targets.get(&key).copied().unwrap_or(0)
    }
}

/// Whether `key` keeps its downward rows under the rule `empty` (always without one).
pub fn has_targets(empty: Option<&EmptyOracle>, key: u64) -> bool {
    empty.is_none_or(|empty| empty.targets(key) > 0)
}

/// Whether rows keep the entry `key` under the rule `empty` (always without one).
fn has_sources(empty: Option<&EmptyOracle>, key: u64) -> bool {
    empty.is_none_or(|empty| empty.sources(key) > 0)
}

/// The children of `key` an M2M row holds under the rule `empty`, with their octants.
pub fn kept_children(empty: Option<&EmptyOracle>, key: u64) -> (Vec<u64>, Vec<u8>) {
    morton::children(key)
        .unwrap()
        .into_iter()
        .zip(0u8..)
        .filter(|&(child, _)| has_sources(empty, child))
        .unzip()
}

/// Whether this rank needs the local of the non-ghost `key`: every key but a `Global` box
/// that is not an ancestor of one of the rank's own coarse blocks (P2).
pub fn needs_local(all_keys: &HashMap<u64, KeyType>, own_blocks: &[u64], key: u64) -> bool {
    all_keys[&key] != KeyType::Global
        || own_blocks
            .iter()
            .any(|&block| block != key && is_ancestor(key, block))
}

/// The keys the plan holds, with their kinds: since Phase 5S T5 the octree's locally
/// essential keys H ([`check_held_keys`]).
pub fn held_keys(plan: &Plan) -> HashMap<u64, KeyType> {
    let index = plan.index();
    (0..index.nlevels())
        .flat_map(|level| {
            index
                .keys(level)
                .iter()
                .copied()
                .zip(index.kinds(level).iter().copied())
        })
        .collect()
}

/// Compute the [`OracleLists`] from the local key map and the sorted global leaves. A
/// `Global` box whose local this rank does not need ([`needs_local`]) has empty V- and
/// X-lists (P2).
pub fn oracle_of(
    all_keys: &HashMap<u64, KeyType>,
    global_leaves: &[u64],
    own_blocks: &[u64],
) -> OracleLists {
    let mut keys: Vec<u64> = morton::get_interior_keys(global_leaves)
        .into_iter()
        .collect();
    keys.extend_from_slice(global_leaves);
    keys.sort_unstable();
    keys.dedup();
    all_keys
        .iter()
        .filter(|(_, kind)| !kind.is_ghost())
        .map(|(&key, _)| {
            let [u, v, w, x] = oracle_lists(&keys, global_leaves, key);
            if needs_local(all_keys, own_blocks, key) {
                (key, [u, v, w, x])
            } else {
                (key, [u, Vec::new(), w, Vec::new()])
            }
        })
        .collect()
}

/// The local of box `i` of `level`, or zeros if the box lies outside the level's local window
/// (Helmholtz CH8.1d).
pub fn local_or_zero(locals: &LevelBuffers<u32>, level: usize, i: usize) -> Vec<u32> {
    if locals.boxes(level).contains(&i) {
        locals.chunk(level, i).to_vec()
    } else {
        vec![0; locals.size(level)]
    }
}

/// The rows of a grouped view as sorted (target, source, group) triples, checking that
/// every row is strictly ascending in its group.
pub fn grouped_rows<G: Copy + Into<usize>>(view: &GroupedCsr<G>) -> Vec<(u32, u32, usize)> {
    let mut triples = Vec::new();
    for t in 0..view.nrows() {
        let (sources, groups) = view.row(t);
        assert!(
            groups
                .windows(2)
                .all(|pair| pair[0].into() < pair[1].into())
        );
        triples.extend(
            sources
                .iter()
                .zip(groups)
                .map(|(&s, &g)| (t as u32, s, g.into())),
        );
    }
    triples.sort_unstable();
    triples
}

/// The batches of a grouped view as sorted (target, source, group) triples, checking that
/// every batch lists its targets strictly ascending, so each at most once.
pub fn grouped_batches<G: Copy + Into<usize>>(view: &GroupedCsr<G>) -> Vec<(u32, u32, usize)> {
    let mut triples = Vec::new();
    for g in 0..view.ngroups() {
        let (targets, sources) = view.batch(g);
        assert!(targets.windows(2).all(|pair| pair[0] < pair[1]));
        triples.extend(targets.iter().zip(sources).map(|(&t, &s)| (t, s, g)));
    }
    triples.sort_unstable();
    triples
}
