//! Unit tests of the assignment of the `Global` locals (Helmholtz CH8.6a): the outcome on
//! every rank from the same offers, in any order. No MPI.

use super::{Assignment, Offer, assign};
use crate::plan::PlanError;
use tetraleaf_octree::morton;

/// The key of the `n`-th box of `level` (the n-th child chain from the root, in Morton order).
fn key(level: usize, n: u64) -> u64 {
    let mut key = morton::root();
    for l in 0..level {
        let octant = (n >> (3 * (level - 1 - l))) & 7;
        key = morton::children(key).unwrap()[octant as usize];
    }
    key
}

/// Every rank's offers of `boxes` (level, n, weight, sharers).
fn offers(boxes: &[(usize, u64, u64, &[u64])]) -> Vec<Offer> {
    boxes
        .iter()
        .flat_map(|&(level, n, weight, sharers)| {
            sharers.iter().map(move |&r| [key(level, n), weight, r])
        })
        .collect()
}

/// The assignee of every offered box, by rank's outcome, checked to agree over the ranks.
fn assignees(offers: &[Offer], ranks: u64) -> Vec<(u64, u32)> {
    let mut all: Vec<(u64, u32)> = Vec::new();
    for rank in 0..ranks {
        let Assignment { assignees, left } = assign(offers, rank as usize).unwrap();
        // The keys a rank leaves are exactly its boxes assigned elsewhere.
        let expected: Vec<u64> = assignees
            .iter()
            .filter(|&&(_, a)| u64::from(a) != rank)
            .map(|&(k, _)| k)
            .collect();
        assert_eq!(left, expected);
        assert!(assignees.windows(2).all(|w| w[0].0 < w[1].0));
        for (k, a) in assignees {
            match all.iter().find(|(key, _)| *key == k) {
                Some(&(_, b)) => assert_eq!(a, b, "the ranks agree on the assignee of {k}"),
                None => all.push((k, a)),
            }
        }
    }
    all.sort_unstable();
    all
}

#[test]
fn every_box_goes_to_one_of_its_sharers() {
    let boxes: &[(usize, u64, u64, &[u64])] = &[
        (2, 0, 10, &[0, 1, 2]),
        (2, 1, 10, &[1, 2]),
        (2, 2, 7, &[2, 3]),
        (3, 9, 3, &[0, 1]),
        (3, 10, 3, &[1]),
    ];
    let all = assignees(&offers(boxes), 4);
    assert_eq!(all.len(), boxes.len());
    for &(level, n, _, sharers) in boxes {
        let (_, a) = all.iter().find(|(k, _)| *k == key(level, n)).unwrap();
        assert!(sharers.contains(&u64::from(*a)));
    }
}

#[test]
fn the_assignment_balances_each_level_by_weight() {
    // Level 2: weights 10, 10, 7. Box 0 (10, key first) to rank 0 (least load, lowest rank),
    // box 1 (10) to rank 1, box 2 (7) to rank 2 (loads 10, 10, 0). Level 3 starts afresh:
    // box 9 to rank 0, box 10 to its one sharer.
    let boxes: &[(usize, u64, u64, &[u64])] = &[
        (2, 0, 10, &[0, 1, 2]),
        (2, 1, 10, &[0, 1, 2]),
        (2, 2, 7, &[0, 1, 2]),
        (3, 9, 3, &[0, 1]),
        (3, 10, 3, &[1]),
    ];
    let all = assignees(&offers(boxes), 3);
    let of = |level, n| all.iter().find(|(k, _)| *k == key(level, n)).unwrap().1;
    assert_eq!(
        [of(2, 0), of(2, 1), of(2, 2), of(3, 9), of(3, 10)],
        [0, 1, 2, 0, 1]
    );
    // The heaviest first: weight 9 goes before the lighter boxes with smaller keys.
    let boxes: &[(usize, u64, u64, &[u64])] =
        &[(2, 0, 1, &[0, 1]), (2, 1, 1, &[0, 1]), (2, 5, 9, &[0, 1])];
    let all = assignees(&offers(boxes), 2);
    let of = |n| all.iter().find(|(k, _)| *k == key(2, n)).unwrap().1;
    assert_eq!([of(5), of(0), of(1)], [0, 1, 1]);
}

#[test]
fn the_assignment_does_not_depend_on_the_order_of_the_offers() {
    let boxes: &[(usize, u64, u64, &[u64])] = &[
        (2, 3, 4, &[0, 1, 2, 3]),
        (2, 4, 4, &[2, 3]),
        (2, 6, 0, &[1, 2]),
        (3, 40, 2, &[1, 2, 3]),
    ];
    let mut offers = offers(boxes);
    let forward = assignees(&offers, 4);
    offers.reverse();
    assert_eq!(assignees(&offers, 4), forward);
    offers.rotate_left(3);
    assert_eq!(assignees(&offers, 4), forward);
    // A rank that offered nothing has no assignee and leaves nothing.
    assert_eq!(assign(&offers, 7).unwrap(), Assignment::default());
}

#[test]
fn sharers_that_weigh_a_box_differently_are_an_error() {
    let mut offers = offers(&[(2, 1, 5, &[0, 1]), (2, 2, 5, &[0, 1])]);
    offers[1][1] = 6;
    for rank in 0..2 {
        assert_eq!(
            assign(&offers, rank),
            Err(PlanError::GlobalWeights { key: key(2, 1) })
        );
    }
}
