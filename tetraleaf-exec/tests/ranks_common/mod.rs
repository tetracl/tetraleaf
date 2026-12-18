//! The MPI tests' distribution of inputs over the ranks and their gathering in rank order
//! (Helmholtz CHA.4; review 2026-11-25, T1): [`share`], [`share_rank`], [`union`] and
//! [`union_points`], copies before in `helmholtz_common/mod.rs` (which re-exports them),
//! `multi_rank.rs` and `device_ranks.rs`, and in `mpi_exec.rs` (whose copies follow with its
//! split into modules). Each executable declares this module itself, or reaches it through
//! `helmholtz_common`. Every function that communicates is a collective: every rank calls
//! it, in the same order.

use mpi::datatype::PartitionMut;
use mpi::topology::SimpleCommunicator;
use mpi::traits::{Communicator, CommunicatorCollectives, Equivalence};
use tetraleaf_test_support::SplitMix64;

/// This rank's share of `items`: every `size`-th item from `rank`.
pub fn share<V: Copy>(items: &[V], comm: &SimpleCommunicator) -> Vec<V> {
    let (rank, size) = (comm.rank() as usize, comm.size() as usize);
    items.iter().skip(rank).step_by(size).copied().collect()
}

/// The rank that point `i` is passed on in a random share of seed `seed`: a seeded hash of
/// i, modulo `size` (the first value of [`SplitMix64`] from seed ⊕ i · 0x9e37_79b9_7f4a_7c15).
pub fn share_rank(seed: u64, i: usize, size: usize) -> usize {
    (SplitMix64::new(seed ^ (i as u64).wrapping_mul(0x9e37_79b9_7f4a_7c15)).next_u64()
        % size as u64) as usize
}

/// The values of every rank's `local`, in rank order, and the position of this rank's
/// first value among them (an all-gather of the counts and one of the values).
pub fn union<V: Equivalence + Copy + Default>(
    local: &[V],
    comm: &SimpleCommunicator,
) -> (Vec<V>, usize) {
    let size = comm.size() as usize;
    let mut counts = vec![0i32; size];
    comm.all_gather_into(&(local.len() as i32), &mut counts[..]);
    let displacements: Vec<i32> = counts
        .iter()
        .scan(0, |start, &count| {
            let first = *start;
            *start += count;
            Some(first)
        })
        .collect();
    let total = counts.iter().map(|&n| n as usize).sum();
    let mut all = vec![V::default(); total];
    let mut partition = PartitionMut::new(&mut all[..], &counts[..], &displacements[..]);
    comm.all_gather_varcount_into(local, &mut partition);
    (all, displacements[comm.rank() as usize] as usize)
}

/// The points of every rank in rank order, and the position of this rank's first point.
pub fn union_points(local: &[[f64; 3]], comm: &SimpleCommunicator) -> (Vec<[f64; 3]>, usize) {
    let (flat, first) = union(local.as_flattened(), comm);
    (flat.as_chunks::<3>().0.to_vec(), first / 3)
}
