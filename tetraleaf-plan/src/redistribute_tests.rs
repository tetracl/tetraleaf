//! Pure local tests of the redistribution: bucketing, in-place permutations, count
//! arithmetic, and the grouping, order and round trip of `Sender` and `Receiver` on
//! hand-made routing data, with the all-to-all-v simulated. No MPI.
use super::{Cycles, Order, Receiver, Sender, bucket, max_per_item};
use tetraleaf_test_support::SplitMix64;

/// The draws of these tests beyond the shared [`SplitMix64`]'s.
trait Draws {
    fn below(&mut self, n: usize) -> usize;

    /// A random permutation of `0..n`, as slots.
    fn permutation(&mut self, n: usize) -> Vec<u32>;
}

impl Draws for SplitMix64 {
    fn below(&mut self, n: usize) -> usize {
        (self.next_u64() % n as u64) as usize
    }

    fn permutation(&mut self, n: usize) -> Vec<u32> {
        let mut slots: Vec<u32> = (0..n as u32).collect();
        for i in (1..n).rev() {
            slots.swap(i, self.below(i + 1));
        }
        slots
    }
}

#[test]
fn buckets_count_and_keep_the_element_order() {
    let (counts, slots) = bucket(&[2, 0, 2, 1, 0], 4);
    assert_eq!(counts, [2, 1, 2, 0]);
    // Bucket starts 0, 2, 3, 5; each bucket in element order.
    assert_eq!(slots, [3, 0, 4, 2, 1]);

    let (counts, slots) = bucket(&[], 3);
    assert_eq!(counts, [0, 0, 0]);
    assert!(slots.is_empty());
}

#[test]
fn cycles_move_chunks_as_the_permutation_says() {
    let mut rng = SplitMix64::new(7);
    for n in 0..40 {
        let slots = rng.permutation(n);
        let cycles = Cycles::new(&slots);
        let fixed = (0..n).filter(|&a| slots[a] as usize == a).count();
        assert_eq!(
            cycles.elements.len(),
            n - fixed,
            "fixed points are left out"
        );
        for size in [1, 3] {
            let values: Vec<usize> = (0..n * size).collect();
            let mut forward = vec![0; n * size];
            for a in 0..n {
                let s = slots[a] as usize;
                forward[s * size..(s + 1) * size]
                    .copy_from_slice(&values[a * size..(a + 1) * size]);
            }
            let mut applied = values.clone();
            cycles.apply(&mut applied, size);
            assert_eq!(applied, forward, "n = {n}, size = {size}");

            let mut inverse = vec![0; n * size];
            for a in 0..n {
                let s = slots[a] as usize;
                inverse[a * size..(a + 1) * size]
                    .copy_from_slice(&values[s * size..(s + 1) * size]);
            }
            let mut unapplied = values.clone();
            cycles.apply_inverse(&mut unapplied, size);
            assert_eq!(unapplied, inverse, "n = {n}, size = {size}");

            cycles.apply_inverse(&mut applied, size);
            assert_eq!(applied, values, "the inverse undoes the permutation");
        }
    }
    let identity: Vec<u32> = (0..10).collect();
    assert_eq!(Cycles::new(&identity), Cycles::new(&[]), "no cycles");
}

#[test]
fn max_per_item_keeps_every_count_in_i32() {
    let limit = i32::MAX as usize;
    assert_eq!(max_per_item(0, 0), limit);
    assert_eq!(max_per_item(10, 3), limit / 10);
    assert_eq!(max_per_item(3, 10), limit / 10);
    assert_eq!(max_per_item(limit, 1), 1);
    assert_eq!(max_per_item(limit + 1, 0), 0);
    for (nsent, nreceived) in [(1, 1), (7, 1000), (123_456, 99), (limit / 3, 2)] {
        let k = max_per_item(nsent, nreceived);
        assert!(nsent.max(nreceived) * k <= limit);
        assert!(nsent.max(nreceived) * (k + 1) > limit);
    }
}

#[test]
fn gathers_between_slices_move_chunks_as_the_cycles_in_place() {
    // Helmholtz CHA.22a: one pass between two slices (a gather by source to the target
    // order, by slot back) gives the bits of a copy reordered in place by the cycles, for
    // every chunk width, the arrays' 1–4 and the slices' beyond.
    let mut rng = SplitMix64::new(13);
    for n in 0..60 {
        let slots = if n % 7 == 3 {
            (0..n as u32).collect()
        } else {
            rng.permutation(n)
        };
        let identity = slots.iter().enumerate().all(|(a, &s)| s as usize == a);
        let gathers = Order::new(slots.clone());
        assert_eq!(gathers.is_identity(), identity, "n = {n}");
        match &gathers {
            Order::Identity => assert!(identity, "n = {n}"),
            Order::Gathers {
                slots: kept,
                sources,
            } => {
                assert_eq!(*kept, slots, "n = {n}");
                for (a, &s) in slots.iter().enumerate() {
                    assert_eq!(sources[s as usize] as usize, a, "the inverse, n = {n}");
                }
            }
            Order::Cycles(_) => panic!("a new order keeps gathers"),
        }
        let mut in_place = gathers.clone();
        in_place.keep_cycles();
        assert_eq!(in_place, Order::Cycles(Cycles::new(&slots)), "n = {n}");
        assert_eq!(in_place.is_identity(), identity, "n = {n}");

        let bits = |v: &[f64]| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
        for size in [0, 1, 2, 3, 4, 5, 7] {
            let values: Vec<f64> = (0..n * size).map(|i| i as f64 + 0.25).collect();
            let mut applied = values.clone();
            in_place.apply(&mut applied, size);
            let mut to = vec![f64::NAN; n * size];
            gathers.gather_to(&values, &mut to, size);
            assert_eq!(bits(&to), bits(&applied), "n = {n}, size = {size}");
            let gathered = gathers.gathered_to(&values, size);
            assert_eq!(bits(&gathered), bits(&applied), "n = {n}, size = {size}");

            let mut unapplied = values.clone();
            in_place.apply_inverse(&mut unapplied, size);
            let mut back = vec![f64::NAN; n * size];
            gathers.gather_back(&values, &mut back, size);
            assert_eq!(bits(&back), bits(&unapplied), "n = {n}, size = {size}");
            let gathered = gathers.gathered_back(&values, size);
            assert_eq!(bits(&gathered), bits(&unapplied), "n = {n}, size = {size}");
        }
    }
}

/// One rank's items of a simulated redistribution: (destination rank, leaf there).
type Items = Vec<(u32, u32)>;

/// Simulate an all-to-all-v: rank r sends `sends[r]` (chunks of `size` values, grouped
/// by destination with `counts[r][d]` chunks for rank d), and rank d receives the chunks
/// of every origin in rank order.
fn all_to_all_v<T: Copy>(sends: &[Vec<T>], counts: &[Vec<usize>], size: usize) -> Vec<Vec<T>> {
    let nranks = sends.len();
    let mut received = vec![Vec::new(); nranks];
    for (send, counts) in sends.iter().zip(counts) {
        let mut start = 0;
        for (d, &count) in counts.iter().enumerate() {
            received[d].extend_from_slice(&send[start..start + count * size]);
            start += count * size;
        }
        assert_eq!(start, send.len());
    }
    received
}

/// Route every rank's `items` as `Redistribution::new` does, with the exchange of
/// (position, leaf) simulated, and check the grouping by leaf, the order within a leaf,
/// the counts, the origins, and that `forward` then `backward` of payloads that name
/// their origin is the identity, both by the gathers between slices and by the cycles in
/// place (Helmholtz CHA.22a), with the same values.
fn check_simulated(items: &[Items], nleaves: &[usize]) {
    let nranks = items.len();
    let senders: Vec<Sender> = items
        .iter()
        .map(|items| {
            let destinations: Vec<u32> = items.iter().map(|&(d, _)| d).collect();
            Sender::new(&destinations, nranks)
        })
        .collect();
    let send_counts: Vec<Vec<usize>> = senders.iter().map(|s| s.rank_counts.clone()).collect();

    // The routing data: position and leaf of every item, packed by destination.
    let routed: Vec<Vec<u32>> = items
        .iter()
        .zip(&senders)
        .map(|(items, sender)| {
            let values: Vec<u32> = items
                .iter()
                .enumerate()
                .flat_map(|(position, &(_, leaf))| [position as u32, leaf])
                .collect();
            sender.packed(&values, 2)
        })
        .collect();
    let arrived = all_to_all_v(&routed, &send_counts, 2);
    let receivers: Vec<Receiver> = (0..nranks)
        .map(|d| {
            let counts = (0..nranks).map(|r| send_counts[r][d]).collect();
            let positions: Vec<u32> = arrived[d].chunks(2).map(|c| c[0]).collect();
            let leaves: Vec<u32> = arrived[d].chunks(2).map(|c| c[1]).collect();
            Receiver::new(counts, &positions, &leaves, nleaves[d])
        })
        .collect();
    let with_cycles = |order: &Order| {
        let mut order = order.clone();
        order.keep_cycles();
        order
    };

    // The expected received order: by leaf, then by (origin rank, position).
    for (d, receiver) in receivers.iter().enumerate() {
        let mut expected: Vec<(u32, u32, u32)> = items
            .iter()
            .enumerate()
            .flat_map(|(r, items)| {
                items
                    .iter()
                    .enumerate()
                    .filter(|&(_, &(dest, _))| dest as usize == d)
                    .map(move |(p, &(_, leaf))| (leaf, r as u32, p as u32))
            })
            .collect();
        expected.sort_unstable();
        let origins: Vec<(u32, u32)> = expected.iter().map(|&(_, r, p)| (r, p)).collect();
        assert_eq!(receiver.origins, origins, "rank {d}: origins");
        let mut counts = vec![0; nleaves[d]];
        for &(leaf, _, _) in &expected {
            counts[leaf as usize] += 1;
        }
        assert_eq!(receiver.leaf_counts, counts, "rank {d}: counts per leaf");
        assert_eq!(receiver.len(), expected.len());
    }

    // forward: three values per item naming its origin; the gathers into the send buffer
    // and out of the arrivals, and the cycles on a copy in place.
    let payload = |r: usize, p: usize| [r as u64, p as u64, (r * 1000 + p) as u64];
    let payloads: Vec<Vec<u64>> = items
        .iter()
        .enumerate()
        .map(|(r, items)| (0..items.len()).flat_map(|p| payload(r, p)).collect())
        .collect();
    let sends: Vec<Vec<u64>> = payloads
        .iter()
        .zip(&senders)
        .map(|(values, sender)| {
            let send = sender.packed(values, 3);
            let mut in_place = values.clone();
            with_cycles(&sender.order).apply(&mut in_place, 3);
            assert_eq!(send, in_place, "forward's pack");
            send
        })
        .collect();
    let arrived = all_to_all_v(&sends, &send_counts, 3);
    let mut received = Vec::with_capacity(nranks);
    for (d, (receiver, arrived)) in receivers.iter().zip(arrived).enumerate() {
        let mut gathered = vec![u64::MAX; arrived.len()];
        receiver.unpack_from(&arrived, &mut gathered, 3);
        let mut in_place = arrived;
        with_cycles(&receiver.order).apply(&mut in_place, 3);
        assert_eq!(gathered, in_place, "rank {d}: forward's unpack");
        let expected: Vec<u64> = receiver
            .origins
            .iter()
            .flat_map(|&(r, p)| payload(r as usize, p as usize))
            .collect();
        assert_eq!(gathered, expected, "rank {d}: forwarded payload");
        received.push(gathered);
    }

    // backward: the received payloads back to their origins, in item order.
    let receive_counts: Vec<Vec<usize>> = receivers.iter().map(|r| r.rank_counts.clone()).collect();
    let sends: Vec<Vec<u64>> = receivers
        .iter()
        .zip(&received)
        .map(|(receiver, values)| {
            let mut send = vec![u64::MAX; values.len()];
            receiver.pack_into(values, &mut send, 3);
            assert_eq!(send, receiver.packed(values, 3), "backward's pack, packed");
            let mut in_place = values.clone();
            with_cycles(&receiver.order).apply_inverse(&mut in_place, 3);
            assert_eq!(send, in_place, "backward's pack");
            send
        })
        .collect();
    let arrived = all_to_all_v(&sends, &receive_counts, 3);
    for (r, (sender, arrived)) in senders.iter().zip(arrived).enumerate() {
        let mut returned = vec![u64::MAX; arrived.len()];
        sender.unpack_from(&arrived, &mut returned, 3);
        let mut in_place = arrived;
        with_cycles(&sender.order).apply_inverse(&mut in_place, 3);
        assert_eq!(returned, in_place, "rank {r}: backward's unpack");
        assert_eq!(returned, payloads[r], "rank {r}: forward then backward");
        assert_eq!(sender.len(), items[r].len());
    }
}

#[test]
fn simulated_ranks_group_by_leaf_in_origin_order_and_round_trip() {
    // Hand-made: three ranks, items out of order, duplicates of a leaf on several
    // ranks, an empty rank, and a leaf that receives nothing.
    let items = vec![
        vec![(1, 0), (0, 2), (1, 1), (1, 0), (2, 3), (0, 0)],
        vec![],
        vec![(0, 2), (1, 0), (0, 2), (2, 0), (2, 3), (0, 1)],
    ];
    check_simulated(&items, &[3, 2, 4]);

    // One rank: the received order is the caller's order, stably grouped by leaf.
    check_simulated(&[vec![(0, 1), (0, 0), (0, 1), (0, 0)]], &[2]);
    check_simulated(&[vec![]], &[0]);

    // Random routing data on 1 to 5 ranks.
    let mut rng = SplitMix64::new(11);
    for nranks in 1..=5 {
        let nleaves: Vec<usize> = (0..nranks).map(|_| rng.below(6)).collect();
        let owners: Vec<u32> = (0..nranks as u32)
            .filter(|&d| nleaves[d as usize] > 0)
            .collect();
        let items: Vec<Items> = (0..nranks)
            .map(|_| {
                let n = if owners.is_empty() { 0 } else { rng.below(30) };
                (0..n)
                    .map(|_| {
                        let d = owners[rng.below(owners.len())];
                        (d, rng.below(nleaves[d as usize]) as u32)
                    })
                    .collect()
            })
            .collect();
        check_simulated(&items, &nleaves);
    }
}
