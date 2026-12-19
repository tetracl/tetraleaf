//! The redistribution of the scenario's points from four input distributions
//! (`check_redistribution`) and its agreed errors and panics (`check_redistribution_errors`).

use super::*;

/// The input distributions of docs/phase5/README.md ("Workloads"), each derived on every
/// rank from the scenario's global items (docs/design/distributed-fmm.md §10.2).
#[derive(Clone, Copy, Debug)]
pub enum Distribution {
    /// Rank 0 holds every item.
    RankZero,
    /// Item i goes to rank `hash(seed, i) % P`.
    Share,
    /// Every item is on the rank that owns its leaf.
    Owners,
    /// The share, with the last rank's items given to rank 0.
    OneEmptyRank,
}

const DISTRIBUTIONS: [Distribution; 4] = [
    Distribution::RankZero,
    Distribution::Share,
    Distribution::Owners,
    Distribution::OneEmptyRank,
];

/// The rank of item `i` in the seeded share.
fn share_rank(i: usize, nranks: usize) -> usize {
    ((i as u64 ^ 0x2545_f491_4f6c_dd1d).wrapping_mul(0x9e37_79b9_7f4a_7c15) >> 32) as usize % nranks
}

/// For every rank, the indices into `global` of the items it holds, ascending.
pub fn inputs<C: CommunicatorCollectives>(
    distribution: Distribution,
    global: &[u64],
    octree: &Octree<'_, C>,
) -> Vec<Vec<usize>> {
    let nranks = octree.comm().size() as usize;
    let mut inputs = vec![Vec::new(); nranks];
    for (i, &key) in global.iter().enumerate() {
        let rank = match distribution {
            Distribution::RankZero => 0,
            Distribution::Share => share_rank(i, nranks),
            Distribution::Owners => octree.owner_rank(key).unwrap(),
            Distribution::OneEmptyRank => match share_rank(i, nranks) {
                last if last + 1 == nranks => 0,
                rank => rank,
            },
        };
        inputs[rank].push(i);
    }
    inputs
}

/// The minimum and the maximum of `value` over the ranks.
pub fn extremes<C: CommunicatorCollectives>(comm: &C, value: usize) -> (usize, usize) {
    let mut min = 0usize;
    let mut max = 0usize;
    comm.all_reduce_into(&value, &mut min, SystemOperation::min());
    comm.all_reduce_into(&value, &mut max, SystemOperation::max());
    (min, max)
}

/// The bits of `values`, for bit-for-bit comparisons.
fn bits(values: &[f64]) -> Vec<u64> {
    values.iter().map(|value| value.to_bits()).collect()
}

/// Redistribute the items `global` (every rank's keys of one population, in rank order)
/// from every input distribution, and check that every item arrives exactly once, on the
/// rank that owns its leaf, in that leaf, in (origin rank, position) order; that the
/// counts are those the plan's leaves imply; that payloads which name their origin
/// arrive with it and round-trip through `backward`, for `f64` with three values per
/// item and `u32` with one; that two forwards agree bit for bit; and that `forward`, point
/// to point on its fixed routes since Phase 5S T8 (S5), gives the bits of the dense
/// all-to-all-v of the same items (rlst's `all_to_allv`, ordered by leaf and origin).
/// Collective.
pub fn check_redistribution<C: CommunicatorCollectives>(
    name: &str,
    octree: &Octree<'_, C>,
    plan: &Plan,
    population: &str,
    global: &[u64],
) {
    let comm = octree.comm();
    let rank = comm.rank() as usize;
    let leaves = plan.index().leaves();
    let index_of =
        BoxIndex::of_octree(octree).unwrap_or_else(|error| panic!("{name}: index: {error}"));
    let mut sorted = global.to_vec();
    sorted.sort_unstable();
    let expected_counts: Vec<usize> = (0..leaves.nlocal())
        .map(|j| points_in(&sorted, leaves.key(j)))
        .collect();

    for distribution in DISTRIBUTIONS {
        let label = format!("{name}, {population}, {distribution:?}");
        let inputs = inputs(distribution, global, octree);
        let mine: Vec<u64> = inputs[rank].iter().map(|&i| global[i]).collect();
        let redistribution = Redistribution::new(octree, plan, &mine)
            .unwrap_or_else(|error| panic!("{label}: {error}"));
        // On the octree's index before a plan (Helmholtz CH4.0d1b): the same routes.
        let on_index = Redistribution::with_index(octree, &index_of, &mine)
            .unwrap_or_else(|error| panic!("{label}, on the index: {error}"));
        assert_eq!(
            on_index.counts(),
            redistribution.counts(),
            "{label}, on the index"
        );
        assert_eq!(
            on_index.origins(),
            redistribution.origins(),
            "{label}, on the index"
        );
        assert_eq!(
            on_index.max_per_item(),
            redistribution.max_per_item(),
            "{label}, on the index"
        );
        // The arrivals' leaves looked up on a pool of three threads (Helmholtz CH4.0k): the same
        // routes.
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(3)
            .build()
            .expect("a pool of three threads");
        let pooled = Redistribution::with_index_and_pool(octree, &index_of, &mine, Some(&pool))
            .unwrap_or_else(|error| panic!("{label}, on a pool: {error}"));
        assert_eq!(
            pooled.counts(),
            redistribution.counts(),
            "{label}, on a pool"
        );
        assert_eq!(
            pooled.origins(),
            redistribution.origins(),
            "{label}, on a pool"
        );
        assert_eq!(
            pooled.max_per_item(),
            redistribution.max_per_item(),
            "{label}, on a pool"
        );
        assert_eq!(redistribution.nsent(), mine.len(), "{label}");
        let (min, max) = extremes(comm, redistribution.max_per_item());
        assert_eq!(min, max, "{label}: max_per_item differs between ranks");
        assert!(min >= 3, "{label}: max_per_item {min}");

        // The counts: those of the plan's leaves, summing to this rank's items and, over
        // the ranks, to every item.
        assert_eq!(redistribution.counts(), expected_counts, "{label}: counts");
        let nreceived = redistribution.nreceived();
        assert_eq!(redistribution.counts().iter().sum::<usize>(), nreceived);
        let mut total = 0usize;
        comm.all_reduce_into(&nreceived, &mut total, SystemOperation::sum());
        assert_eq!(total, global.len(), "{label}: items received");

        // Payloads that name their origin (rank, position).
        let named = |r: usize, p: usize| [r as f64, p as f64, (r * 1_000_000 + p) as f64];
        let tag = |r: usize, p: usize| ((r as u32) << 20) | p as u32;
        let f64_payload: Vec<f64> = (0..mine.len()).flat_map(|p| named(rank, p)).collect();
        let u32_payload: Vec<u32> = (0..mine.len()).map(|p| tag(rank, p)).collect();
        let forwarded = redistribution.forward(&f64_payload, 3);
        let forwarded_u32 = redistribution.forward(&u32_payload, 1);
        assert_eq!(forwarded.len(), 3 * nreceived, "{label}");
        let again = redistribution.forward(&f64_payload, 3);
        assert_eq!(bits(&again), bits(&forwarded), "{label}: two forwards");
        let indexed = on_index.forward(&f64_payload, 3);
        assert_eq!(
            bits(&indexed),
            bits(&forwarded),
            "{label}: forward on the index"
        );
        let mut into = vec![0.0; forwarded.len()];
        redistribution.forward_into(&f64_payload, 3, &mut into);
        assert_eq!(bits(&into), bits(&forwarded), "{label}: forward_into");

        // Every received item: on the owner of its leaf, in that leaf, after the items of
        // lower (origin rank, position) in the leaf, with its origin's payload.
        let mut start = 0;
        for (j, &count) in redistribution.counts().iter().enumerate() {
            let leaf = leaves.key(j);
            let origins = &redistribution.origins()[start..start + count];
            assert!(
                origins.windows(2).all(|pair| pair[0] < pair[1]),
                "{label}: order within leaf {leaf}"
            );
            for (r, &(origin, position)) in (start..start + count).zip(origins) {
                let (o, p) = (origin as usize, position as usize);
                assert_eq!(
                    bits(&forwarded[3 * r..3 * r + 3]),
                    bits(&named(o, p)),
                    "{label}: payload of received item {r}"
                );
                assert_eq!(forwarded_u32[r], tag(o, p), "{label}: u32 payload");
                let key = global[inputs[o][p]];
                assert_eq!(octree.owner_rank(key), Ok(rank), "{label}: owner of {key}");
                assert_eq!(
                    octree.local_leaf(key),
                    Ok(Some(leaf)),
                    "{label}: leaf of {key}"
                );
                assert_eq!(
                    plan.index().local_leaf_containing(key),
                    Some(j as u32),
                    "{label}: leaf index of {key}"
                );
            }
            start += count;
        }

        // The dense oracle (S5): the same payloads moved to the owners by an all-to-all-v
        // of P counts and ordered by (leaf, origin rank, position) are forward's bits.
        let nranks = comm.size() as usize;
        let mut by_owner = vec![Vec::new(); nranks];
        for (p, &key) in mine.iter().enumerate() {
            let owner = octree.owner_rank(key).expect("a valid key");
            by_owner[owner].extend_from_slice(&f64_payload[3 * p..3 * p + 3]);
        }
        let counts: Vec<usize> = by_owner.iter().map(Vec::len).collect();
        let flat: Vec<f64> = by_owner.concat();
        let (_, dense) = all_to_allv(comm, &counts, &flat);
        let mut dense: Vec<(u32, usize, usize, [f64; 3])> = dense
            .as_chunks::<3>()
            .0
            .iter()
            .map(|&item| {
                let (o, p) = (item[0] as usize, item[1] as usize);
                let leaf = plan
                    .index()
                    .local_leaf_containing(global[inputs[o][p]])
                    .expect("a received item lies in a local leaf");
                (leaf, o, p, item)
            })
            .collect();
        dense.sort_by_key(|&(leaf, o, p, _)| (leaf, o, p));
        let dense: Vec<f64> = dense.iter().flat_map(|&(.., item)| item).collect();
        assert_eq!(bits(&dense), bits(&forwarded), "{label}: the dense oracle");

        // Forward then backward is the identity.
        let returned = redistribution.backward(&forwarded, 3);
        assert_eq!(
            bits(&returned),
            bits(&f64_payload),
            "{label}: f64 round trip"
        );
        let returned_u32 = redistribution.backward(&forwarded_u32, 1);
        assert_eq!(returned_u32, u32_payload, "{label}: u32 round trip");
        let mut into = vec![0.0; f64_payload.len()];
        redistribution.backward_into(&forwarded, 3, &mut into);
        assert_eq!(bits(&into), bits(&f64_payload), "{label}: backward_into");

        let owners = matches!(distribution, Distribution::Owners);
        check_paths(&label, octree, plan, &mine, &redistribution, owners);
        // Under the share on several ranks some item moves, so some rank is not local
        // (agreed, asserted on every rank alike).
        if matches!(distribution, Distribution::Share) && global.len() >= 16 {
            let local = redistribution.stays_local();
            let mut all_local = false;
            comm.all_reduce_into(&local, &mut all_local, SystemOperation::logical_and());
            assert!(
                comm.size() == 1 || !all_local,
                "{label}: some rank of the share is not local"
            );
        }
    }

    // Contiguous ranges of the sorted keys (Helmholtz CHA.22): each rank's items are grouped
    // by destination (the owners hold key ranges), so `forward` sends the caller's slice on a
    // rank that is not local; each owner's arrivals come in key order, the leaf order where
    // its leaves share a level, and then `backward` sends the caller's slice too.
    let nranks = comm.size() as usize;
    let range = |r: usize| r * sorted.len() / nranks..(r + 1) * sorted.len() / nranks;
    let mine = &sorted[range(rank)];
    let label = format!("{name}, {population}, sorted ranges");
    let redistribution =
        Redistribution::new(octree, plan, mine).unwrap_or_else(|error| panic!("{label}: {error}"));
    check_paths(&label, octree, plan, mine, &redistribution, false);
}

/// The paths of Helmholtz CHA.22 against the full path (`with_full_paths`, every part on
/// every rank): `stays_local` exactly where every item stays and every item received comes
/// from this rank (on one rank and on the `owners` always), and `forward`, `forward_into`,
/// `backward`, `backward_into` and the timed variants bit for bit the full path's, for
/// `f64` with one, three, four and seven values per item (the gathers' array widths and a
/// slice's) and `u32` with one. Collective.
fn check_paths<C: CommunicatorCollectives>(
    label: &str,
    octree: &Octree<'_, C>,
    plan: &Plan,
    mine: &[u64],
    redistribution: &Redistribution,
    owners: bool,
) {
    let comm = octree.comm();
    let rank = comm.rank() as u32;
    let full = Redistribution::new(octree, plan, mine)
        .unwrap_or_else(|error| panic!("{label}: {error}"))
        .with_full_paths();
    let stays = mine
        .iter()
        .all(|&key| octree.owner_rank(key) == Ok(rank as usize))
        && redistribution
            .origins()
            .iter()
            .all(|&(origin, _)| origin == rank);
    assert_eq!(redistribution.stays_local(), stays, "{label}: stays_local");
    assert_eq!(full.stays_local(), stays, "{label}: stays_local, full");
    if comm.size() == 1 || owners {
        assert!(stays, "{label}: a rank of one or of the owners stays local");
    }

    let nsent = redistribution.nsent();
    let nreceived = redistribution.nreceived();
    let salt = rank as usize * 1_000_003;
    for per_item in [1, 3, 4, 7] {
        let payload: Vec<f64> = (0..nsent * per_item)
            .map(|i| (i + salt) as f64 * 0.5 + 0.125)
            .collect();
        let forwarded = full.forward(&payload, per_item);
        assert_eq!(
            bits(&redistribution.forward(&payload, per_item)),
            bits(&forwarded),
            "{label}: forward, {per_item} per item"
        );
        let mut into = vec![f64::NAN; nreceived * per_item];
        redistribution.forward_into_timed(&payload, per_item, &mut into);
        assert_eq!(
            bits(&into),
            bits(&forwarded),
            "{label}: forward_into_timed, {per_item} per item"
        );
        let mut into_full = vec![f64::NAN; nreceived * per_item];
        full.forward_into_timed(&payload, per_item, &mut into_full);
        assert_eq!(
            bits(&into_full),
            bits(&forwarded),
            "{label}: forward_into_timed of the full path"
        );

        let results: Vec<f64> = (0..nreceived * per_item)
            .map(|i| (i + salt) as f64 * 0.75 - 3.0)
            .collect();
        let returned = full.backward(&results, per_item);
        assert_eq!(
            bits(&redistribution.backward(&results, per_item)),
            bits(&returned),
            "{label}: backward, {per_item} per item"
        );
        let mut into = vec![f64::NAN; nsent * per_item];
        redistribution.backward_into_timed(&results, per_item, &mut into);
        assert_eq!(
            bits(&into),
            bits(&returned),
            "{label}: backward_into_timed, {per_item} per item"
        );
        let mut into = vec![f64::NAN; nsent * per_item];
        redistribution.backward_into(&results, per_item, &mut into);
        assert_eq!(
            bits(&into),
            bits(&returned),
            "{label}: backward_into, {per_item} per item"
        );
    }
    let tags: Vec<u32> = (0..nsent as u32).map(|p| (rank << 20) | p).collect();
    assert_eq!(
        redistribution.forward(&tags, 1),
        full.forward(&tags, 1),
        "{label}: u32 forward"
    );
    let tags: Vec<u32> = (0..nreceived as u32).map(|p| (rank << 20) ^ p).collect();
    assert_eq!(
        redistribution.backward(&tags, 1),
        full.backward(&tags, 1),
        "{label}: u32 backward"
    );
}

/// Whether `f` panics, without printing the panic.
pub fn panics(f: impl FnOnce()) -> bool {
    let hook = std::panic::take_hook();
    std::panic::set_hook(Box::new(|_| {}));
    let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(f));
    std::panic::set_hook(hook);
    result.is_err()
}

/// The errors of a redistribution, each agreed on every rank without a hang: invalid keys
/// on one rank, a plan of another tree, a `per_item` above the maximum, and a payload of
/// the wrong length on one rank, which still lets the others complete. Collective.
pub fn check_redistribution_errors<C: CommunicatorCollectives>(
    name: &str,
    octree: &Octree<'_, C>,
    plan: &Plan,
    global: &[u64],
) {
    let comm = octree.comm();
    let rank = comm.rank() as usize;
    let nranks = comm.size() as usize;
    let mine: Vec<u64> = inputs(Distribution::Share, global, octree)[rank]
        .iter()
        .map(|&i| global[i])
        .collect();

    // A key off the finest level on the last rank, an invalid key on rank 0.
    for (bad_rank, bad_key) in [(nranks - 1, morton::root()), (0, morton::invalid_key())] {
        let mut keys = mine.clone();
        let position = keys.len() / 2;
        if rank == bad_rank {
            keys.insert(position, bad_key);
        }
        let error = Redistribution::new(octree, plan, &keys).err();
        let expected = if rank == bad_rank {
            RedistributionError::InvalidKey { index: position }
        } else {
            RedistributionError::OtherRank
        };
        assert_eq!(error, Some(expected), "{name}: invalid key {bad_key}");
    }

    // The plan of a uniform level-1 tree, not of this octree (unless it is one).
    let root = morton::root();
    let mut map: HashMap<u64, KeyType> = morton::children(root)
        .unwrap()
        .into_iter()
        .map(|child| (child, KeyType::LocalLeaf))
        .collect();
    map.insert(root, KeyType::LocalInterior);
    let one_rank = PartitionMap::new(vec![root], vec![0, 1], &[false], 0);
    let other = Plan::from_key_types_with_rules(&map, 2, &one_rank, &PlanRules::default()).unwrap();
    let local_mismatch = octree.leaf_keys()[..] != morton::children(root).unwrap()[..];
    let mut any_mismatch = false;
    comm.all_reduce_into(
        &local_mismatch,
        &mut any_mismatch,
        SystemOperation::logical_or(),
    );
    let expected = match (local_mismatch, any_mismatch) {
        (true, _) => Some(RedistributionError::PlanMismatch),
        (false, true) => Some(RedistributionError::OtherRank),
        (false, false) => None,
    };
    let error = Redistribution::new(octree, &other, &mine).err();
    assert_eq!(error, expected, "{name}: plan of another tree");
    // The same index on its own (Helmholtz CH4.0d1b).
    let error = Redistribution::with_index(octree, other.index(), &mine).err();
    assert_eq!(error, expected, "{name}: index of another tree");
    // A plan on the index of another tree: `IndexMismatch` where the keys differ.
    // `global_max_level` is collective: every rank calls it.
    let nlevels = octree.global_max_level() + 1;
    let local_mismatch = *octree.all_keys() != map || nlevels != 2;
    comm.all_reduce_into(
        &local_mismatch,
        &mut any_mismatch,
        SystemOperation::logical_or(),
    );
    let expected = match (local_mismatch, any_mismatch) {
        (true, _) => Some(PlanError::IndexMismatch),
        (false, true) => Some(PlanError::OtherRank),
        (false, false) => None,
    };
    let error = Plan::with_rules_on(octree, other.index().clone(), &PlanRules::default()).err();
    assert_eq!(
        error, expected,
        "{name}: a plan on the index of another tree"
    );
    // The assigned `Global` locals on the plan in hand, on that index (Helmholtz CH8.7): the
    // same check, before the offers.
    let weight = global_weight;
    let rule = GlobalLocals::new(&weight);
    let rules = PlanRules {
        global_locals: Some(&rule),
        ..PlanRules::default()
    };
    let error = plan
        .clone()
        .with_global_locals_on(octree, other.index().clone(), &rules)
        .err();
    assert_eq!(
        error, expected,
        "{name}: the global locals on the index of another tree"
    );

    let redistribution =
        Redistribution::new(octree, plan, &mine).unwrap_or_else(|error| panic!("{name}: {error}"));
    // Too many values per item: every rank panics alike, before communicating.
    let too_many = redistribution.max_per_item() + 1;
    assert!(
        panics(|| {
            redistribution.forward::<u8>(&[], too_many);
        }),
        "{name}: forward with too many values per item"
    );
    assert!(
        panics(|| {
            redistribution.backward::<u8>(&[], too_many);
        }),
        "{name}: backward with too many values per item"
    );

    check_wrong_lengths(name, &redistribution, rank);
    // The same on the owners, where every rank stays local and exchanges nothing (Helmholtz
    // CHA.22): rank 0 panics, the others complete.
    let owned: Vec<u64> = inputs(Distribution::Owners, global, octree)[rank]
        .iter()
        .map(|&i| global[i])
        .collect();
    let local =
        Redistribution::new(octree, plan, &owned).unwrap_or_else(|error| panic!("{name}: {error}"));
    assert!(local.stays_local(), "{name}: the owners stay local");
    check_wrong_lengths(&format!("{name}, owners"), &local, rank);
}

/// A payload of the wrong length on rank 0: it takes part and then panics, and the other
/// ranks complete the exchange and the next one. Collective.
fn check_wrong_lengths(name: &str, redistribution: &Redistribution, rank: usize) {
    let nsent = redistribution.nsent();
    let payload: Vec<u32> = (0..nsent as u32).collect();
    let forwarded = if rank == 0 {
        let wrong = vec![0u32; nsent + 1];
        assert!(
            panics(|| {
                redistribution.forward(&wrong, 1);
            }),
            "{name}: a payload of the wrong length"
        );
        let results = vec![0u32; redistribution.nreceived() + 1];
        assert!(
            panics(|| {
                redistribution.backward(&results, 1);
            }),
            "{name}: results of the wrong length"
        );
        redistribution.forward(&payload, 1)
    } else {
        redistribution.forward(&payload, 1);
        let results = vec![0u32; redistribution.nreceived()];
        redistribution.backward(&results, 1);
        redistribution.forward(&payload, 1)
    };
    let returned = redistribution.backward(&forwarded, 1);
    assert_eq!(returned, payload, "{name}: round trip after a panic");
}
