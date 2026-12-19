//! The exchanges' checks: the source exchange, the reduction, the replicated top (with its caps)
//! and the multipole exchange, blocking and overlapped, with their traffic.

use super::*;

/// Check what the multipole exchange of `level` reports about its traffic: the values
/// received are the receive buffer, at least one message per rank sent to or received
/// from, at most `fan_out` copies of a box from this rank under a tree, and over all
/// ranks as many messages and values sent as received. Collective.
fn check_multipole_traffic<C: CommunicatorCollectives, T: Copy + Default + Equivalence>(
    name: &str,
    comm: &C,
    exchange: &MultipoleExchange<T>,
    level: usize,
) {
    let traffic = exchange.traffic(level);
    assert_eq!(
        traffic.values_received,
        exchange.receive_buffer(level).len(),
        "{name}"
    );
    assert!(
        traffic.messages_sent >= exchange.destinations(level).len(),
        "{name}"
    );
    assert!(
        traffic.messages_received >= exchange.sources(level).len(),
        "{name}"
    );
    if let MultipoleRouting::Tree { fan_out } = exchange.routing() {
        assert!(
            exchange.fan_out(level) <= fan_out,
            "{name}: a box sent to {} ranks on level {level}",
            exchange.fan_out(level)
        );
    }
    let local = [
        traffic.messages_sent,
        traffic.messages_received,
        traffic.values_sent,
        traffic.values_received,
    ];
    let mut total = [0usize; 4];
    comm.all_reduce_into(&local[..], &mut total[..], SystemOperation::sum());
    assert_eq!(
        [total[0], total[2]],
        [total[1], total[3]],
        "{name}: messages and values sent and received over all ranks"
    );
}

/// The value that the owner of `key` sends as the `j`-th entry of its chunk.
pub fn ghost_value(key: u64, j: usize) -> u64 {
    key.wrapping_mul(64).wrapping_add(j as u64)
}

/// Values per source point, as for Laplace (CONVENTIONS §3.13: coordinates, then charge).
pub const SOURCE_POINT_SIZE: usize = 4;

/// A source count per leaf that every rank can recompute from the key; zero for about one
/// key in five.
pub fn hashed_count(key: u64) -> usize {
    (key.wrapping_mul(0x9e37_79b9_7f4a_7c15) >> 32) as usize % 5
}

/// The number of fine keys of `points` (sorted) that lie in `leaf`.
pub fn points_in(points: &[u64], leaf: u64) -> usize {
    points.iter().filter(|&&p| is_ancestor(leaf, p)).count()
}

/// Ghost keys and values that this rank receives in one exchange.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Traffic {
    pub keys: usize,
    pub values: usize,
}

impl Traffic {
    /// The sum over all ranks.
    pub fn total<C: CommunicatorCollectives>(self, comm: &C) -> Self {
        let mut all = [0usize; 2];
        comm.all_reduce_into(
            &[self.keys, self.values][..],
            &mut all[..],
            SystemOperation::sum(),
        );
        Self {
            keys: all[0],
            values: all[1],
        }
    }
}

/// Check the [`exchange::Traffic`] of one exchange against its communicator, and that the
/// messages and values sent over all ranks are those received: a neighbour without values
/// is skipped on both sides. Collective.
fn check_traffic<C: CommunicatorCollectives>(
    name: &str,
    comm: &C,
    traffic: exchange::Traffic,
    communicator: &GhostCommunicator<u64>,
) {
    assert_eq!(
        traffic.values_sent,
        communicator.send_buffer_len(),
        "{name}"
    );
    assert_eq!(
        traffic.values_received,
        communicator.receive_buffer_len(),
        "{name}"
    );
    assert!(
        traffic.messages_sent <= communicator.out_ranks().len(),
        "{name}"
    );
    assert!(
        traffic.messages_received <= communicator.in_ranks().len(),
        "{name}"
    );
    let local = [
        traffic.messages_sent,
        traffic.messages_received,
        traffic.values_sent,
        traffic.values_received,
    ];
    let mut total = [0usize; 4];
    comm.all_reduce_into(&local[..], &mut total[..], SystemOperation::sum());
    assert_eq!(
        [total[0], total[2]],
        [total[1], total[3]],
        "{name}: messages and values sent and received over all ranks"
    );
}

/// Forward seeded source chunks with `count(key)` points of every local leaf, and check
/// that every ghost leaf receives its owner's count and values.
pub fn check_source_exchange<C: CommunicatorCollectives>(
    name: &str,
    comm: &C,
    plan: &Plan,
    count: impl Fn(u64) -> usize,
) -> Traffic {
    let leaves = plan.index().leaves();
    let nlocal = leaves.nlocal();
    let local_counts: Vec<usize> = (0..nlocal).map(|j| count(leaves.key(j))).collect();
    let mut exchange = SourceExchange::<u64>::new(plan, comm, &local_counts, SOURCE_POINT_SIZE)
        .unwrap_or_else(|error| panic!("{name}: source exchange: {error}"));
    assert_eq!(&exchange.leaf_counts()[..nlocal], local_counts, "{name}");
    assert_eq!(exchange.ghost_leaves(), leaves.ghosts(), "{name}");
    for (g, j) in leaves.ghosts().enumerate() {
        let key = leaves.key(j);
        assert_eq!(
            exchange.ghost_counts()[g],
            count(key),
            "{name}: owner's count of ghost leaf {key}"
        );
    }
    assert!(
        exchange
            .send_leaves()
            .iter()
            .all(|&j| (j as usize) < nlocal),
        "{name}: only local leaves are sent"
    );

    let mut sources = exchange.new_store();
    for j in 0..nlocal {
        let key = leaves.key(j);
        for (k, value) in sources.chunk_mut(j).iter_mut().enumerate() {
            *value = ghost_value(key, k);
        }
    }
    let mut overlapped = sources.clone();
    exchange.forward(&mut sources);
    for j in 0..leaves.len() {
        let key = leaves.key(j);
        let expected: Vec<u64> = (0..count(key) * SOURCE_POINT_SIZE)
            .map(|k| ghost_value(key, k))
            .collect();
        assert_eq!(
            sources.chunk(j),
            expected,
            "{name}: source chunk of leaf {key}"
        );
    }

    // The non-blocking exchange (Phase 5 T9) delivers the same bits, into a ghost tail
    // that holds other values until the wait, with `test` calls during the work.
    let ghosts = exchange.ghost_leaves();
    overlapped
        .range_mut(ghosts.clone())
        .as_mut_slice()
        .fill(u64::MAX);
    let (untouched, _) = exchange.forward_overlapped(&mut overlapped, |store, flight| {
        let untouched = store
            .range(ghosts.clone())
            .as_slice()
            .iter()
            .all(|&value| value == u64::MAX);
        for _ in 0..3 {
            flight.test();
        }
        untouched
    });
    assert!(
        untouched,
        "{name}: the ghost tail is written after the wait"
    );
    assert!(
        overlapped == sources,
        "{name}: the non-blocking source exchange differs from the blocking one"
    );
    check_traffic(name, comm, exchange.traffic(), exchange.communicator());
    Traffic {
        keys: exchange.communicator().total_receive_count(),
        values: exchange.communicator().receive_buffer_len(),
    }
}

/// A multipole store of `plan` with `sizes[l]` values on level l, the boxes this rank
/// computes ([`computes`]) seeded from their keys with [`ghost_value`], every other zero.
fn seeded_multipoles<C: CommunicatorCollectives>(
    octree: &Octree<'_, C>,
    held: &HashMap<u64, KeyType>,
    plan: &Plan,
    sizes: &[usize],
) -> LevelBuffers<u64> {
    let index = plan.index();
    let mut multipoles = LevelBuffers::<u64>::from_index(index, sizes);
    for level in 0..index.nlevels() {
        for i in 0..index.len(level) {
            let key = index.key(level, i);
            if computes(octree, held, key) {
                for (k, value) in multipoles.chunk_mut(level, i).iter_mut().enumerate() {
                    *value = ghost_value(key, k);
                }
            }
        }
    }
    multipoles
}

/// The keys of `boxes` on `level`.
fn keys_of(plan: &Plan, level: usize, boxes: &[u32]) -> Vec<u64> {
    boxes
        .iter()
        .map(|&i| plan.index().key(level, i as usize))
        .collect()
}

/// Check that `multipoles` holds its owner's values exactly in the slots this rank
/// computes and in `received[l]` (keys, per level), and zero elsewhere.
fn check_slots<C: CommunicatorCollectives>(
    name: &str,
    octree: &Octree<'_, C>,
    held: &HashMap<u64, KeyType>,
    plan: &Plan,
    multipoles: &LevelBuffers<u64>,
    received: &[Vec<u64>],
) {
    let index = plan.index();
    for (level, received) in received.iter().enumerate().take(index.nlevels()) {
        for i in 0..index.len(level) {
            let key = index.key(level, i);
            let chunk = multipoles.chunk(level, i);
            if computes(octree, held, key) || received.binary_search(&key).is_ok() {
                for (k, &value) in chunk.iter().enumerate() {
                    assert_eq!(value, ghost_value(key, k), "{name}: multipole of {key}");
                }
            } else {
                assert!(
                    chunk.iter().all(|&v| v == 0),
                    "{name}: {key} written but not received"
                );
            }
        }
    }
}

/// Check the upward reduction (Phase 5S T5; docs/design/scale-out.md §4.2): its levels are
/// 1 to the deepest block level; on level l it receives exactly the children of the
/// `Global` boxes this rank owns that other ranks compute, and sends only boxes this rank
/// computes; forwarded deepest first it writes their owners' values into those slots and
/// nothing else; the non-blocking reduction (sends posted level by level, `test` calls,
/// waits deepest first, on a second exchange) delivers the same bits; and messages and
/// values sent equal those received over all ranks. With `zero_levels` n (Helmholtz CH2.3e)
/// the same with no child on a level below n received or sent. Returns the reduction and the
/// traffic (keys and values received). Collective.
pub fn check_reduction<C: CommunicatorCollectives>(
    name: &str,
    octree: &Octree<'_, C>,
    held: &HashMap<u64, KeyType>,
    plan: &Plan,
    (sizes, zero_levels): (&[usize], usize),
    empty: Option<&EmptyOracle>,
) -> (ReductionExchange<u64>, Traffic) {
    let comm = octree.comm();
    let index = plan.index();
    let build = || {
        ReductionExchange::<u64>::with_zero_levels(plan, comm, sizes, zero_levels)
            .unwrap_or_else(|error| panic!("{name}: reduction: {error}"))
    };
    let mut exchange = build();
    assert_eq!(
        exchange.zero_levels(),
        zero_levels.min(index.nlevels()),
        "{name}: zero levels"
    );
    let deepest = octree
        .partition_map()
        .blocks()
        .iter()
        .map(|&block| morton::level(block))
        .max()
        .unwrap();
    assert_eq!(
        exchange.levels(),
        1..deepest + 1,
        "{name}: reduction levels"
    );

    // The children of the owned `Global` boxes that other ranks compute, by level.
    let mut expected = vec![Vec::new(); index.nlevels()];
    for (&key, &kind) in held {
        if kind == KeyType::Global && computes(octree, held, key) {
            for child in kept_children(empty, key).0 {
                if !computes(octree, held, child) && morton::level(child) >= zero_levels {
                    expected[morton::level(child)].push(child);
                }
            }
        }
    }
    let mut traffic = Traffic::default();
    for (level, expected) in expected.iter_mut().enumerate() {
        expected.sort_unstable();
        if !exchange.levels().contains(&level) {
            assert!(expected.is_empty(), "{name}: a child on level {level}");
            continue;
        }
        let received = exchange.receive_boxes(level);
        assert!(received.windows(2).all(|pair| pair[0] < pair[1]), "{name}");
        assert_eq!(
            &keys_of(plan, level, received),
            expected,
            "{name}: reduction receives of level {level}"
        );
        for key in keys_of(plan, level, exchange.send_boxes(level)) {
            assert!(
                computes(octree, held, key),
                "{name}: the reduction sends {key}, which another rank computes"
            );
        }
        let communicator = exchange.communicator(level);
        traffic.keys += communicator.total_receive_count();
        traffic.values += communicator.receive_buffer_len();
    }

    let seeded = seeded_multipoles(octree, held, plan, sizes);
    let mut multipoles = seeded.clone();
    for level in exchange.levels().rev() {
        exchange.forward(level, &mut multipoles);
    }
    check_slots(name, octree, held, plan, &multipoles, &expected);

    let mut second = build();
    let mut overlapped = seeded;
    let levels = second.levels();
    let (current, _) = second.forward_all_overlapped(&mut overlapped, |flight, multipoles| {
        let mut current = true;
        for level in levels.rev() {
            flight.send(level, multipoles);
            flight.test();
            flight.wait(level, multipoles);
            current &= flight.exchange().receive_buffer(level) == exchange.receive_buffer(level);
        }
        current
    });
    assert!(current, "{name}: a reduction receive buffer after its wait");
    assert!(
        overlapped == multipoles,
        "{name}: the non-blocking reduction differs from the blocking one"
    );
    for level in exchange.levels() {
        check_traffic(
            name,
            comm,
            second.traffic(level),
            second.communicator(level),
        );
    }
    (exchange, traffic)
}

/// The top-tree keys each rank reads but neither computes nor receives through the
/// reduction (the readers of the replicated top), by key, from the oracle's V- and
/// W-lists.
fn top_needs<C: CommunicatorCollectives>(
    octree: &Octree<'_, C>,
    held: &HashMap<u64, KeyType>,
    oracle: &OracleLists,
    plan: &Plan,
    reduction: &ReductionExchange<u64>,
) -> Vec<u64> {
    let map = octree.partition_map();
    let index = plan.index();
    let mut needs: Vec<u64> = oracle
        .values()
        .flat_map(|[_, v, w, _]| v.iter().chain(w))
        .copied()
        .filter(|&key| map.top_kind(key).is_some() && !computes(octree, held, key))
        .filter(|&key| morton::level(key) >= reduction.zero_levels())
        .filter(|&key| {
            let (level, i) = index.find(key).unwrap();
            !reduction.receives(level, i)
        })
        .collect();
    needs.sort_unstable();
    needs.dedup();
    needs
}

/// The threshold and the keys of R under `cap` (`TopExchange::with_cap`), from every
/// rank's readers counted by brute force (`readers`, ascending, a key once per reader), with
/// `sizes[l]` values of `u64` per box of level l: the candidates from max(2, ⌈P/16⌉), the
/// power-of-two ladder without a byte cap and every integer with one, and the first at
/// which R holds at most `cap.boxes` boxes and `cap.bytes` bytes.
fn expected_top(readers: &[u64], nranks: usize, cap: TopCap, sizes: &[usize]) -> (usize, Vec<u64>) {
    let counted: Vec<(u64, usize)> = readers
        .chunk_by(|a, b| a == b)
        .map(|group| (group[0], group.len()))
        .collect();
    let at = |threshold: usize| -> Vec<u64> {
        counted
            .iter()
            .filter(|&&(_, count)| count >= threshold)
            .map(|&(key, _)| key)
            .collect()
    };
    let mut threshold = nranks.div_ceil(TOP_READER_FRACTION).max(2);
    loop {
        let keys = at(threshold);
        let bytes: usize = keys
            .iter()
            .map(|&key| sizes[morton::level(key)] * size_of::<u64>())
            .sum();
        if threshold >= nranks
            || (keys.len() <= cap.boxes && cap.bytes.is_none_or(|most| bytes <= most))
        {
            return (threshold, keys);
        }
        threshold = match cap.bytes {
            None => (threshold + 1).next_power_of_two(),
            Some(_) => threshold + 1,
        };
    }
}

/// Check the replicated top (Phase 5S T5; docs/design/scale-out.md §4.3) under `cap`
/// (Helmholtz CH8.1b): R is the same on every rank; with every rank's readers counted by
/// brute force (each rank's [`top_needs`], gathered), it holds exactly the top-tree keys
/// of [`expected_top`] (under the default cap, those with at least max(2, ⌈P/16⌉)
/// readers: the tests stay far below R_max), in rank order, each rank's keys its own by
/// (level, key); its gathered buffer within the cap's bytes; the gather sends this rank's
/// keys, writes exactly the keys of R this rank holds but neither computes nor receives
/// through the reduction, and delivers every owner's values to every rank. Returns the
/// exchange and its size (keys, values). Collective.
pub fn check_top<C: CommunicatorCollectives>(
    name: &str,
    octree: &Octree<'_, C>,
    held: &HashMap<u64, KeyType>,
    oracle: &OracleLists,
    plan: &Plan,
    sizes: &[usize],
    (reduction, cap): (&ReductionExchange<u64>, TopCap),
) -> (TopExchange<u64>, Traffic) {
    let comm = octree.comm();
    let map = octree.partition_map();
    let nranks = comm.size() as usize;
    let rank = comm.rank() as usize;
    let index = plan.index();
    let mut top = TopExchange::<u64>::with_cap(plan, comm, sizes, reduction, cap)
        .unwrap_or_else(|error| panic!("{name}: replicated top: {error}"));
    assert_eq!(top.cap(), cap, "{name}: the cap");
    if let Some(most) = cap.bytes {
        assert!(
            size_of_val(top.gathered()) <= most,
            "{name}: the gathered buffer exceeds the cap"
        );
    }

    let (shortest, longest) = extremes(comm, top.keys().len());
    let hash = top.keys().iter().fold(OFFSET_BASIS, |hash, &key| {
        (hash ^ key).wrapping_mul(0x0100_0000_01b3)
    });
    let mut hashes = [0u64; 2];
    comm.all_reduce_into(&hash, &mut hashes[0], SystemOperation::min());
    comm.all_reduce_into(&hash, &mut hashes[1], SystemOperation::max());
    assert!(
        shortest == longest && hashes[0] == hashes[1],
        "{name}: R differs between ranks"
    );

    let mut readers = gather_to_all(&top_needs(octree, held, oracle, plan, reduction), comm);
    readers.sort_unstable();
    let (threshold, expected) = expected_top(&readers, nranks, cap, sizes);
    if cap == TopCap::default() {
        assert!(
            threshold == nranks.div_ceil(TOP_READER_FRACTION).max(2)
                && expected.len() <= TOP_MAX_BOXES,
            "{name}: the cap binds"
        );
    }
    assert_eq!(top.threshold(), threshold, "{name}: threshold");
    let mut keys = top.keys().to_vec();
    keys.sort_unstable();
    assert_eq!(keys, expected, "{name}: the keys of R");
    for r in 0..nranks {
        let own = &top.keys()[top.rank_keys(r)];
        assert!(own.iter().all(|&key| map.owner(key) == r), "{name}");
        assert!(
            own.windows(2)
                .all(|pair| (morton::level(pair[0]), pair[0]) < (morton::level(pair[1]), pair[1])),
            "{name}: R by (level, key)"
        );
    }
    assert_eq!(top.sent_keys(), top.rank_keys(rank), "{name}: sent keys");
    let received: Vec<usize> = (0..top.keys().len())
        .filter(|&r| {
            let key = top.keys()[r];
            index.find(key).is_some_and(|(level, i)| {
                !computes(octree, held, key) && !reduction.receives(level, i)
            })
        })
        .collect();
    assert_eq!(top.received_keys(), received, "{name}: received keys");
    for (r, &key) in top.keys().iter().enumerate() {
        assert_eq!(top.slot(r), index.find(key), "{name}: slot of {key} in R");
    }

    let mut multipoles = seeded_multipoles(octree, held, plan, sizes);
    top.gather(&mut multipoles);
    for (r, &key) in top.keys().iter().enumerate() {
        let expected: Vec<u64> = (0..sizes[morton::level(key)])
            .map(|k| ghost_value(key, k))
            .collect();
        assert_eq!(top.chunk(r), expected, "{name}: gathered {key}");
    }
    let mut written = vec![Vec::new(); index.nlevels()];
    for &r in top.received_keys() {
        let key = top.keys()[r];
        written[morton::level(key)].push(key);
    }
    for level in &mut written {
        level.sort_unstable();
    }
    check_slots(name, octree, held, plan, &multipoles, &written);
    let size = Traffic {
        keys: top.keys().len(),
        values: top.gathered().len(),
    };
    (top, size)
}

/// Check the replicated top under byte caps (Helmholtz CH8.1b) against `uncapped`, the
/// top of the default cap: [`check_top`] and [`check_multipole_exchange`] (every multipole
/// a list reads received exactly once over the reduction, R and the exchange) under a cap
/// of 0 bytes (R empty), half the uncapped buffer's bytes and its whole bytes (R the
/// uncapped one, whose threshold the tests keep at the minimum); and ranks passing
/// different caps fail on every rank. Returns the boxes the half cap leaves out of R.
/// Collective.
pub fn check_top_caps<C: CommunicatorCollectives>(
    name: &str,
    octree: &Octree<'_, C>,
    (held, oracle): (&HashMap<u64, KeyType>, &OracleLists),
    plan: &Plan,
    sizes: &[usize],
    (reduction, uncapped): (&ReductionExchange<u64>, &TopExchange<u64>),
) -> usize {
    let comm = octree.comm();
    let bytes = size_of_val(uncapped.gathered());
    let mut left_out = 0;
    for (label, most) in [("0 bytes", 0), ("half", bytes / 2), ("whole", bytes)] {
        let name = &format!("{name}, top cap {label}");
        let cap = TopCap {
            bytes: Some(most),
            ..TopCap::default()
        };
        let (top, _) = check_top(name, octree, held, oracle, plan, sizes, (reduction, cap));
        match label {
            "0 bytes" => assert!(top.keys().is_empty(), "{name}: R not empty"),
            "whole" => assert_eq!(top.keys(), uncapped.keys(), "{name}: R"),
            _ => left_out = uncapped.keys().len() - top.keys().len(),
        }
        check_multipole_exchange(name, octree, held, oracle, plan, sizes, (reduction, &top));
    }
    // Different caps on different ranks, also a byte cap against none: an error on every rank,
    // before any exchange.
    for bytes in [
        Some(comm.rank() as usize),
        (comm.rank() == 0).then_some(usize::MAX),
    ] {
        let cap = TopCap {
            bytes,
            ..TopCap::default()
        };
        let result = TopExchange::<u64>::with_cap(plan, comm, sizes, reduction, cap);
        if comm.size() > 1 {
            assert!(
                matches!(result, Err(ExchangeError::SizesDisagree)),
                "{name}: different caps {bytes:?} accepted"
            );
        }
    }
    left_out
}

/// Forward the multipoles of every box this rank computes with `sizes[l]` values on
/// level l, and check that the boxes of the oracle's V- and W-lists that other ranks
/// compute, without those the reduction and the replicated top deliver, receive their
/// owner's values, and nothing else; that every box sent is one this rank computes; and
/// that every multipole a list of this rank reads, and every child its owned `Global`
/// boxes need, reaches it exactly once over the three exchanges. The forwarding tree
/// (Phase 5S T8s), at its default and at its narrowest ([`narrow_tree`]), blocking and
/// non-blocking, receives the same boxes as the direct exchange with the same bits in every
/// slot and receive buffer, and sends no box to more ranks than its fan-out. Returns the
/// traffic of the direct exchange and the chunks the narrow tree forwarded, summed over the
/// ranks.
pub fn check_multipole_exchange<C: CommunicatorCollectives>(
    name: &str,
    octree: &Octree<'_, C>,
    all_keys: &HashMap<u64, KeyType>,
    oracle: &OracleLists,
    plan: &Plan,
    sizes: &[usize],
    (reduction, top): (&ReductionExchange<u64>, &TopExchange<u64>),
) -> (Traffic, usize) {
    let comm = octree.comm();
    let index = plan.index();
    let direct = (MultipoleRouting::Direct, 0);
    let build_with = |(routing, node): (MultipoleRouting, usize), buffers: MultipoleBuffers| {
        MultipoleExchange::<u64>::new(plan, comm, sizes, reduction, top, routing, node, buffers)
            .unwrap_or_else(|error| {
                panic!("{name}: multipole exchange {routing:?}, {buffers:?}: {error}")
            })
    };
    let build = |routing| build_with(routing, MultipoleBuffers::PerLevel);
    let mut exchange = build(direct);
    let mut multipoles = seeded_multipoles(octree, all_keys, plan, sizes);
    let mut overlapped = multipoles.clone();
    exchange.forward_all(&mut multipoles);

    // The non-blocking exchange (Phase 5 T9), on an exchange of its own whose receive
    // buffers start zeroed, with the levels waited for deepest first and `test` calls in
    // between, delivers the same bits into the slots and the receive buffers; a level's
    // receive buffer is current once it is waited for.
    let nlevels = index.nlevels();
    let mut second = build(direct);
    let (current, _) = second.forward_all_overlapped(&mut overlapped, |flight, multipoles| {
        let mut current = true;
        for level in (0..nlevels).rev() {
            flight.test();
            flight.wait(level, multipoles);
            current &= flight.exchange().receive_buffer(level) == exchange.receive_buffer(level);
        }
        current
    });
    assert!(current, "{name}: a receive buffer after its wait");
    assert!(
        overlapped == multipoles,
        "{name}: the non-blocking multipole exchange differs from the blocking one"
    );
    for level in 0..nlevels {
        assert_eq!(
            second.receive_buffer(level),
            exchange.receive_buffer(level),
            "{name}: receive buffer of level {level}"
        );
        check_multipole_traffic(name, comm, &second, level);
    }

    // The forwarding tree, slot by slot against the direct exchange: the same boxes
    // received, the same bits in every slot and receive buffer, blocking and overlapped
    // (the levels waited for in order, as the evaluator does).
    let mut forwarded = 0usize;
    for (label, routing) in [
        ("tree", default_routing(comm)),
        ("narrow tree", narrow_tree(comm)),
    ] {
        let name = &format!("{name}, {label}");
        let routing = (routing.routing, routing.node);
        let mut tree = build(routing);
        let mut blocking = seeded_multipoles(octree, all_keys, plan, sizes);
        tree.forward_all(&mut blocking);
        assert!(
            blocking == multipoles,
            "{name}: the stores differ from the direct exchange's"
        );
        for level in 0..nlevels {
            assert_eq!(
                tree.receive_boxes(level),
                exchange.receive_boxes(level),
                "{name}: received boxes of level {level}"
            );
            assert_eq!(
                tree.receive_buffer(level),
                exchange.receive_buffer(level),
                "{name}: receive buffer of level {level}"
            );
            for key in keys_of(plan, level, tree.send_boxes(level)) {
                assert!(computes(octree, all_keys, key), "{name}: sends {key}");
            }
            check_multipole_traffic(name, comm, &tree, level);
            forwarded += tree.forwarded(level);
        }
        let mut tree = build(routing);
        let mut overlapped = seeded_multipoles(octree, all_keys, plan, sizes);
        tree.forward_all_overlapped(&mut overlapped, |flight, multipoles| {
            for level in 0..nlevels {
                flight.test();
                flight.wait(level, multipoles);
            }
        });
        assert!(
            overlapped == multipoles,
            "{name}: the non-blocking tree differs from the direct exchange"
        );
        for level in 0..nlevels {
            assert_eq!(
                tree.receive_buffer(level),
                exchange.receive_buffer(level),
                "{name}: non-blocking receive buffer of level {level}"
            );
        }
    }
    let mut total_forwarded = 0usize;
    comm.all_reduce_into(&forwarded, &mut total_forwarded, SystemOperation::sum());

    // The buffers shared between the levels (Helmholtz CH8.8), under every routing:
    // blocking, level by level, the same receive buffer as the direct exchange's right after
    // each level's forward and none for any other level, the same stores, and the values
    // held those of the largest level's scratch (send, forward, staging) and receive buffer,
    // at most every level's held; the overlapped exchange refused on every rank before any
    // communication.
    for (label, options) in [
        ("direct", direct_routing()),
        ("tree", default_routing(comm)),
        ("narrow tree", narrow_tree(comm)),
    ] {
        let name = &format!("{name}, {label}, shared buffers");
        let routing = (options.routing, options.node);
        let per_level = build(routing);
        let mut tree = build_with(routing, MultipoleBuffers::Shared);
        assert_eq!(tree.buffers(), MultipoleBuffers::Shared, "{name}");
        let mut blocking = seeded_multipoles(octree, all_keys, plan, sizes);
        for level in 0..nlevels {
            tree.forward(level, &mut blocking);
            assert_eq!(
                tree.receive_buffer(level),
                exchange.receive_buffer(level),
                "{name}: receive buffer of level {level}"
            );
            for other in (0..nlevels).filter(|&l| l != level) {
                assert!(
                    tree.receive_buffer(other).is_empty(),
                    "{name}: level {other}'s receive buffer after level {level}'s forward"
                );
            }
        }
        assert!(
            blocking == multipoles,
            "{name}: the stores differ from the direct exchange's"
        );
        let mut again = seeded_multipoles(octree, all_keys, plan, sizes);
        tree.forward_all(&mut again);
        assert!(again == multipoles, "{name}: a second exchange differs");
        // Per level the scratch (under the tree the send, forward and staging values,
        // under the direct exchange the send values) and the receive buffer.
        let needs: Vec<(usize, usize)> = (0..nlevels)
            .map(|l| {
                let size = tree.size(l);
                let received = tree.receive_boxes(l).len() * size;
                let sent = (tree.send_boxes(l).len() + tree.forwarded(l)) * size;
                match options.routing {
                    MultipoleRouting::Direct => (sent, received),
                    MultipoleRouting::Tree { .. } => (sent + received, received),
                }
            })
            .collect();
        let expected = needs.iter().map(|n| n.0).max().unwrap_or(0)
            + needs.iter().map(|n| n.1).max().unwrap_or(0);
        assert_eq!(tree.held_values(), expected, "{name}: values held");
        let every: usize = needs.iter().map(|n| n.0 + n.1).sum();
        assert_eq!(
            per_level.held_values(),
            every,
            "{name}: values held per level"
        );
        assert!(
            tree.held_values() <= every,
            "{name}: shared above per level"
        );
        if needs.iter().filter(|n| n.0 > 0).count() > 1 {
            assert!(
                tree.held_values() < every,
                "{name}: shared not below per level"
            );
        }
        let mut refused = seeded_multipoles(octree, all_keys, plan, sizes);
        assert!(
            panics(|| {
                tree.forward_all_overlapped(&mut refused, |_, _| ());
            }),
            "{name}: the overlapped exchange was not refused"
        );
    }

    // The boxes of the V- and W-lists that other ranks compute, by level; those the
    // multipole exchange receives are the rest after the reduction and the top.
    let mut needed = vec![Vec::new(); nlevels];
    for &entry in oracle.values().flat_map(|[_, v, w, _]| v.iter().chain(w)) {
        if !computes(octree, all_keys, entry) && morton::level(entry) >= reduction.zero_levels() {
            needed[morton::level(entry)].push(entry);
        }
    }
    let mut expected = vec![Vec::new(); nlevels];
    for (level, needed) in needed.iter_mut().enumerate() {
        needed.sort_unstable();
        needed.dedup();
        expected[level] = needed
            .iter()
            .copied()
            .filter(|&key| {
                let (_, i) = index.find(key).unwrap();
                !reduction.receives(level, i) && !top.replicates(key)
            })
            .collect();
    }

    let mut traffic = Traffic::default();
    for (level, expected) in expected.iter().enumerate() {
        let received = exchange.receive_boxes(level);
        assert!(received.windows(2).all(|pair| pair[0] < pair[1]), "{name}");
        assert_eq!(
            &keys_of(plan, level, received),
            expected,
            "{name}: received multipoles of level {level}"
        );
        for key in keys_of(plan, level, exchange.send_boxes(level)) {
            assert!(
                computes(octree, all_keys, key),
                "{name}: the multipole exchange sends {key}, which another rank computes"
            );
        }
        traffic.keys += exchange.receive_boxes(level).len();
        traffic.values += exchange.receive_buffer(level).len();
    }
    check_slots(name, octree, all_keys, plan, &multipoles, &expected);

    // Every multipole a list reads, and every child of an owned `Global` box, once.
    let mut delivered = vec![Vec::new(); nlevels];
    for (level, delivered) in delivered.iter_mut().enumerate() {
        if reduction.levels().contains(&level) {
            delivered.extend(keys_of(plan, level, reduction.receive_boxes(level)));
        }
        delivered.extend(keys_of(plan, level, exchange.receive_boxes(level)));
    }
    for &r in top.received_keys() {
        let key = top.keys()[r];
        delivered[morton::level(key)].push(key);
    }
    for (level, delivered) in delivered.iter_mut().enumerate() {
        // A zero level (Helmholtz CH2.3e): nothing received, nothing sent.
        if level < reduction.zero_levels() {
            assert!(
                delivered.is_empty() && exchange.send_boxes(level).is_empty(),
                "{name}: zero level {level} exchanged"
            );
        }
        delivered.sort_unstable();
        let unique = delivered.len();
        delivered.dedup();
        assert_eq!(
            unique,
            delivered.len(),
            "{name}: a multipole received twice"
        );
        for key in &needed[level] {
            assert!(
                delivered.binary_search(key).is_ok(),
                "{name}: {key} is read but never received"
            );
        }
    }
    (traffic, total_forwarded)
}

/// Check the zero levels (Helmholtz CH2.3e) at n = 3 and n = the level count: the reduction
/// ([`check_reduction`]), the replicated top ([`check_top`], R chosen among the boxes of levels
/// ≥ n) and the multipole exchange ([`check_multipole_exchange`]) deliver every multipole of a
/// level ≥ n that a list reads exactly once and none of a level below n; and ranks passing
/// different zero levels fail on every rank, before any exchange. Returns the multipoles the
/// exchange receives at n = 3, summed over the ranks. Collective.
pub fn check_zero_levels<C: CommunicatorCollectives>(
    name: &str,
    octree: &Octree<'_, C>,
    (held, oracle): (&HashMap<u64, KeyType>, &OracleLists),
    plan: &Plan,
    sizes: &[usize],
) -> Traffic {
    let comm = octree.comm();
    let nlevels = plan.nlevels();
    let mut received = Traffic::default();
    for zero_levels in [3, nlevels] {
        let name = &format!("{name}, zero levels {zero_levels}");
        let (reduction, _) = check_reduction(name, octree, held, plan, (sizes, zero_levels), None);
        let (top, _) = check_top(
            name,
            octree,
            held,
            oracle,
            plan,
            sizes,
            (&reduction, TopCap::default()),
        );
        assert!(
            top.keys()
                .iter()
                .all(|&key| morton::level(key) >= zero_levels),
            "{name}: R holds a box of a zero level"
        );
        let (traffic, _) =
            check_multipole_exchange(name, octree, held, oracle, plan, sizes, (&reduction, &top));
        if zero_levels == 3 {
            received = traffic.total(comm);
        }
    }
    // Different zero levels on different ranks: an error on every rank.
    let result =
        ReductionExchange::<u64>::with_zero_levels(plan, comm, sizes, comm.rank() as usize);
    if comm.size() > 1 && nlevels > 1 {
        assert!(
            matches!(result, Err(ExchangeError::SizesDisagree)),
            "{name}: different zero levels accepted"
        );
    }
    received
}
