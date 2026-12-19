//! Redistribution of items to the ranks that own their leaves, and of values back.
//!
//! An FMM's caller holds its points wherever it likes, but the [`Evaluator`] needs each
//! point on the rank that owns its leaf, grouped by leaf. A [`Redistribution`] routes
//! items (points) by their finest-level Morton keys to those ranks once, and then moves
//! opaque per-item values along that route: [`forward`](Redistribution::forward) from
//! the caller's order to the owners, grouped by leaf, and
//! [`backward`](Redistribution::backward) from the owners to the caller's order
//! (`docs/design/distributed-fmm.md` §4, redesign §9). It knows nothing of kernels or
//! charges: a payload is `per_item` values of any MPI type per item.
//!
//! [`Evaluator`]: crate::evaluator::Evaluator
//!
//! # What moves, and when
//!
//! - [`Redistribution::new`] finds the owner of every item's key with
//!   [`Octree::owner_rank`], without communication, and sends each owner the key and
//!   the position of every item it owns. The owner finds the item's local leaf with
//!   [`Octree::local_leaf`] and the leaf's index in the [`Plan`].
//! - [`forward`](Redistribution::forward) moves `per_item` values of each item to its
//!   owner. They arrive grouped by local leaf, in leaf order, and within a leaf by
//!   (origin rank, origin position): the **received order**, in which
//!   [`counts`](Redistribution::counts) and [`origins`](Redistribution::origins) are
//!   given.
//! - [`backward`](Redistribution::backward) moves `per_item` values of each received
//!   item, given in received order, back to its origin, and returns them in the order of
//!   the keys passed to `new`.
//!
//! Items that stay on their rank are copied, not sent.
//!
//! # Paths (Helmholtz CHA.22, CHA.22a)
//!
//! A call has four parts: the **copy** (as before CHA.22a, of the caller's values into a
//! send buffer; now the allocation of the receive scratch), the **pack** (the caller's
//! values into the send buffer, grouped by destination rank), the **exchange** along the routes, and the
//! **unpack** (what arrived into the received order, or for `backward` into the caller's).
//! The pack and the unpack are each one pass between two slices, a gather by an index array
//! of the permutation (Helmholtz CHA.22a): into the send buffer from the caller's slice, and
//! out of a receive scratch into the caller's. A rank leaves out the parts it does not need:
//!
//! - A rank that [stays local](Redistribution::stays_local) (every item it sends stays on it,
//!   every item it receives comes from it: one rank, or the items on their owners) shares no
//!   route with another rank, so no rank sends to it or waits for it. Its `forward` moves the
//!   caller's values into the received order in one pass, and its `backward` back in one
//!   pass, each reading at random and writing in order (a gather by each received item's
//!   origin, and by each item's received slot): no send buffer, no reorder in place, no
//!   exchange. Where the received order is the caller's, one `copy_from_slice`.
//! - Elsewhere, values already in send order (a `forward` whose items are grouped by
//!   destination rank, a `backward` whose received order is the arrival order) are sent
//!   from the caller's slice, without a send buffer, and values that arrive in the target
//!   order are received into the caller's slice, without a scratch.
//!
//! The values are the full path's bit for bit (a reorder moves values, it computes none).
//! [`with_full_paths`](Redistribution::with_full_paths) runs every part on every rank, as
//! before CHA.22: a copy into the send buffer and the reorders in place by the
//! permutations' cycles; the trusted path and the measurement's baseline;
//! [`forward_into_timed`](Redistribution::forward_into_timed) and
//! [`backward_into_timed`](Redistribution::backward_into_timed) give each part's time
//! (`examples/redistribution_cost.rs`).
//!
//! # Collectives
//!
//! Every rank enters every collective, a rank with no items with empty slices.
//!
//! | Call | Collectives, in order |
//! | --- | --- |
//! | [`Redistribution::new`] | rlst's `SparseRoutes::new` (communicator duplicate; the item counts to the ranks that receive items, by a sparse exchange; all-reduce); all-reduce (errors and [`max_per_item`](Redistribution::max_per_item)); the key and position of every item along the routes, point to point |
//! | [`forward`](Redistribution::forward), [`forward_into`](Redistribution::forward_into) | none: point to point along the routes |
//! | [`backward`](Redistribution::backward), [`backward_into`](Redistribution::backward_into) | none: point to point along the reversed routes |
//!
//! The routes are fixed in `new` (Phase 5S T8, S5): `forward` and `backward` send only to
//! the ranks a rank shares items with and receive only from them, with no collective and
//! no array of one entry per rank. They move the bytes an all-to-all-v of the same counts
//! would move, in the same order.
//!
//! `new` agrees every error before anything that depends on the keys is sent, so it fails
//! on every rank or on none. `forward` and `backward` check `per_item` against
//! [`max_per_item`](Redistribution::max_per_item), which every rank holds, and panic
//! alike on every rank before any communication if it is too large. A rank that passes
//! a slice of the wrong length takes part in the exchange with default values and then
//! panics, so the other ranks are not stranded (the pattern of
//! [`exchange`](super::exchange)).
//!
//! # Determinism
//!
//! The received order, and with it every value `forward` returns, is a function of the
//! octree and of every rank's keys in their order; it does not depend on timing. For
//! fixed keys on fixed ranks, two calls of `forward` or `backward` return the same
//! values, bit for bit. A different distribution of the same items over the ranks
//! changes the order within a leaf (it is the order of the origins), and with the octree
//! the leaves themselves may change. On one rank the received order is the caller's
//! order, stably grouped by leaf.
//!
//! # Memory and traffic
//!
//! Per item, `new` keeps 8 bytes on its origin (the permutation into the send buffer and
//! its inverse, 4 bytes each; none where it is the identity) and 16 bytes on its owner
//! (origin rank and position, and the permutation into the received order and its inverse;
//! 8 where that is the identity), plus O(P) counts for P ranks; it sends 12 bytes per item
//! (key and position), holding them twice at the peak where its items move (32 bytes per
//! item). [`with_full_paths`](Redistribution::with_full_paths) keeps the
//! cycles instead, at most 6 bytes per item on each side. `forward` and `backward` send
//! `per_item` values per item. Per call they allocate a send buffer of the values they send
//! where those are not already in send order, and a receive scratch of the values that
//! arrive where those do not arrive in the target order (and `forward` and `backward` the
//! returned vector, the `_into` variants nothing else); each pass reads and writes every
//! value once. A local rank allocates nothing beyond the returned vector and makes one
//! pass.
//!
//! # Example
//!
//! ```no_run
//! use mpi::traits::Communicator;
//! use tetraleaf_plan::{plan::Plan, redistribute::Redistribution};
//! use tetraleaf_octree::{Octree, OctreeOptions, constants::DEEPEST_LEVEL, morton};
//!
//! let universe = mpi::initialize().expect("MPI is initialised once");
//! let comm = universe.world();
//! let rank = comm.rank() as usize;
//! // Finest-level keys of this rank's points, anywhere in the domain.
//! let keys: Vec<u64> = (0..100)
//!     .map(|i| {
//!         let cell = |d: usize| (37 * i + 11 * d + 5 * rank) % (1 << DEEPEST_LEVEL);
//!         morton::from_index_and_level([cell(0), cell(1), cell(2)], DEEPEST_LEVEL as usize)
//!     })
//!     .collect();
//! let options = OctreeOptions::new().with_ghost_children(true);
//! let octree = Octree::new(&keys, options, &comm);
//! let plan = Plan::new(&octree).expect("a plan of the octree");
//! let redistribution = Redistribution::new(&octree, &plan, &keys).expect("valid keys");
//!
//! // Three coordinates per point to the owners, grouped by leaf; `counts()` gives the
//! // points per local leaf, for `Evaluator::new`.
//! let coordinates = vec![0.5f64; 3 * keys.len()];
//! let owned = redistribution.forward(&coordinates, 3);
//! assert_eq!(owned.len(), 3 * redistribution.nreceived());
//! assert_eq!(redistribution.counts().iter().sum::<usize>(), redistribution.nreceived());
//!
//! // One result per owned point back to its origin, in the order of `keys`.
//! let results = vec![1.0f64; redistribution.nreceived()];
//! let returned = redistribution.backward(&results, 1);
//! assert_eq!(returned.len(), keys.len());
//! ```

#[cfg(test)]
#[path = "redistribute_tests.rs"]
mod tests;

use std::{
    error::Error,
    fmt,
    time::{Duration, Instant},
};

use mpi::{
    collective::SystemOperation,
    traits::{CommunicatorCollectives, Equivalence},
};
use rayon::{
    ThreadPool,
    iter::{IntoParallelRefIterator, ParallelIterator},
};
use rlst::distributed_tools::SparseRoutes;
use tetraleaf_octree::{MortonKey, Octree, morton};

use super::index::BoxIndex;
use super::plan::Plan;

/// The reasons a [`Redistribution`] cannot be built.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RedistributionError {
    /// The key of item `index` is not a valid Morton key on the finest level.
    InvalidKey {
        /// The position of the item in the keys of this rank.
        index: usize,
    },
    /// The local leaves of the plan (or the box index) are not the octree's: it was built
    /// from another octree.
    PlanMismatch,
    /// The items sent or received by some rank do not fit MPI's `i32` counts.
    Overflow,
    /// Building failed on another rank.
    OtherRank,
}

impl fmt::Display for RedistributionError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidKey { index } => {
                write!(
                    f,
                    "the key of item {index} is not a finest-level Morton key"
                )
            }
            Self::PlanMismatch => {
                write!(
                    f,
                    "the plan was not built from the octree of the redistribution"
                )
            }
            Self::Overflow => write!(f, "the items of some rank overflow MPI's i32 counts"),
            Self::OtherRank => write!(f, "building the redistribution failed on another rank"),
        }
    }
}

impl Error for RedistributionError {}

/// Routing of items (points) to the ranks that own their leaves, and back (C5.1).
///
/// Received items are grouped by local leaf, in leaf order, and within a leaf ordered
/// by (origin rank, position on the origin). See the [module documentation](self).
///
/// The redistribution keeps its routes on a duplicate of the octree's communicator; its
/// calls are collective, from one thread per rank.
pub struct Redistribution {
    routes: SparseRoutes,
    sender: Sender,
    receiver: Receiver,
    max_per_item: usize,
    /// Every item this rank sends stays on it, and every item it receives comes from it.
    local: bool,
    /// Every part runs on every rank, as before Helmholtz CHA.22: the trusted path.
    full: bool,
}

/// The time of each part of one [`Redistribution::forward_into_timed`] or
/// [`Redistribution::backward_into_timed`] on this rank (Helmholtz CHA.22): a measurement,
/// read by no decision. A part the call's path leaves out reads zero.
#[doc(hidden)]
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct RedistributionTimes {
    /// The full path's copy of the caller's values into the send buffer; elsewhere the
    /// allocation of the receive scratch (Helmholtz CHA.22a; the send buffer is allocated
    /// by its gather, in `pack`).
    pub copy: Duration,
    /// The full path's reorder of the send buffer by destination rank (forward: the
    /// sender's; backward: the receiver's inverse), in place; elsewhere the gather of the
    /// caller's values into the send buffer, and on a [local](Redistribution::stays_local)
    /// rank backward's one gather from the caller's values into the returned order.
    pub pack: Duration,
    /// The exchange along the routes, own items copied and the others sent point to point.
    pub exchange: Duration,
    /// The full path's reorder of what arrived (forward: into the received order; backward:
    /// into the caller's order), in place; elsewhere the gather out of the receive scratch,
    /// and on a [local](Redistribution::stays_local) rank forward's one gather from the
    /// caller's values into the received order.
    pub unpack: Duration,
}

impl RedistributionTimes {
    /// The sum of the parts.
    pub fn total(&self) -> Duration {
        self.copy + self.pack + self.exchange + self.unpack
    }
}

/// The time since `clock`, which restarts.
fn lap(clock: &mut Instant) -> Duration {
    let now = Instant::now();
    let elapsed = now - *clock;
    *clock = now;
    elapsed
}

impl fmt::Debug for Redistribution {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Redistribution")
            .field("nsent", &self.nsent())
            .field("nreceived", &self.nreceived())
            .field("max_per_item", &self.max_per_item)
            .field("local", &self.local)
            .field("full", &self.full)
            .finish_non_exhaustive()
    }
}

/// The key and position of an item, as `new` sends them to the owner.
#[derive(Clone, Copy, Debug, Default, Equivalence)]
struct Routed {
    key: MortonKey,
    position: u32,
}

impl Redistribution {
    /// Route the items with the finest-level `keys` to the owners of their leaves.
    ///
    /// `plan` must be the plan of `octree` ([`Plan::new`]); the received items are
    /// grouped by its local leaves.
    ///
    /// # Collective operation
    /// On the octree's communicator, every rank: the routes (rlst's `SparseRoutes::new`:
    /// a communicator duplicate, the item counts sent to the ranks that receive items by
    /// a sparse exchange, and an all-reduce), one all-reduce that agrees the errors and
    /// [`max_per_item`](Self::max_per_item), and the key and position of every item
    /// (12 bytes per item) along the routes, point to point. A rank with no items passes
    /// an empty slice.
    ///
    /// # Errors
    /// Returned on every rank if, on any rank, a key is not a valid finest-level key
    /// ([`RedistributionError::InvalidKey`], the first such item), the plan's local leaves
    /// are not the octree's ([`RedistributionError::PlanMismatch`]), or a rank sends or
    /// receives 2³¹ items or more ([`RedistributionError::Overflow`]). The rank that found
    /// a defect returns it; the other ranks return [`RedistributionError::OtherRank`].
    /// The agreement comes before the exchange of the keys, so nothing that depends on
    /// invalid input is communicated: a rank with an error sends no items, and the routes
    /// carry only counts.
    pub fn new<C: CommunicatorCollectives>(
        octree: &Octree<'_, C>,
        plan: &Plan,
        keys: &[MortonKey],
    ) -> Result<Self, RedistributionError> {
        Self::with_index(octree, plan.index(), keys)
    }

    /// Route the items with the finest-level `keys` to the owners of their leaves, grouped
    /// by the local leaves of `index`, a box index of `octree`: [`new`](Self::new) on a
    /// plan's index, or [`BoxIndex::of_octree`] before a plan is built (Helmholtz
    /// CH4.0d1b). Every plan of the octree has the same local leaves, so the redistribution
    /// is the one [`new`](Self::new) builds on any of them.
    ///
    /// # Collective operation
    /// Those of [`new`](Self::new).
    ///
    /// # Errors
    /// Those of [`new`](Self::new); [`RedistributionError::PlanMismatch`] if the local
    /// leaves of `index` are not the octree's.
    pub fn with_index<C: CommunicatorCollectives>(
        octree: &Octree<'_, C>,
        index: &BoxIndex,
        keys: &[MortonKey],
    ) -> Result<Self, RedistributionError> {
        Self::with_index_and_pool(octree, index, keys, None)
    }

    /// [`with_index`](Self::with_index)'s redistribution, the leaf of every arriving item
    /// looked up on `pool`'s threads (Helmholtz CH4.0k): by the octree's local leaves and the
    /// index's, as [`Octree::local_leaf`] and [`BoxIndex::find_leaf`] find it, in the items'
    /// order, so the result is [`with_index`](Self::with_index)'s. Every collective stays on the
    /// calling thread; without a pool it is [`with_index`](Self::with_index).
    ///
    /// # Collective operation
    /// Those of [`new`](Self::new).
    ///
    /// # Errors
    /// Those of [`with_index`](Self::with_index).
    pub fn with_index_and_pool<C: CommunicatorCollectives>(
        octree: &Octree<'_, C>,
        index: &BoxIndex,
        keys: &[MortonKey],
        pool: Option<&ThreadPool>,
    ) -> Result<Self, RedistributionError> {
        let comm = octree.comm();
        let nranks = comm.size() as usize;
        let nlocal = index.leaves().nlocal();

        // The owners, without communication; a rank with an invalid key sends nothing.
        let mut local = Ok(());
        let mut destinations = Vec::with_capacity(keys.len());
        for (position, &key) in keys.iter().enumerate() {
            match octree.owner_rank(key) {
                Ok(owner) => destinations.push(owner as u32),
                Err(_) => {
                    local = Err(RedistributionError::InvalidKey { index: position });
                    break;
                }
            }
        }
        let leaves = octree.leaf_keys();
        let mismatch = leaves.len() != nlocal
            || leaves
                .iter()
                .any(|&leaf| index.find_leaf(leaf).is_none_or(|j| j as usize >= nlocal));
        if local.is_ok() && mismatch {
            local = Err(RedistributionError::PlanMismatch);
        }
        // A rank that fails, or sends more items than `i32` counts, routes nothing; the
        // agreement below turns the latter into `Overflow` on every rank.
        let sender = if local.is_ok() && max_per_item(keys.len(), 0) > 0 {
            Sender::new(&destinations, nranks)
        } else {
            Sender::new(&[], nranks)
        };

        let routes = SparseRoutes::new(comm, &sender.rank_counts);
        let local_max = max_per_item(keys.len(), routes.total_receive_count());
        // The maximum of [failed, −max_per_item] gives "any rank failed" and the minimum.
        let mine = [i64::from(local.is_err()), -(local_max as i64)];
        let mut all = [0i64; 2];
        comm.all_reduce_into(&mine[..], &mut all[..], SystemOperation::max());
        local?;
        if all[0] != 0 {
            return Err(RedistributionError::OtherRank);
        }
        let max_per_item = (-all[1]) as usize;
        if max_per_item == 0 {
            return Err(RedistributionError::Overflow);
        }

        // Every count and every position now fits `i32`.
        let routed: Vec<Routed> = keys
            .iter()
            .enumerate()
            .map(|(position, &key)| Routed {
                key,
                position: position as u32,
            })
            .collect();
        // Gathered into send order where the items move (both vectors held at once, 32
        // bytes per item at the peak), else sent as they are.
        let sent = if sender.is_identity() {
            routed
        } else {
            sender.packed(&routed, 1)
        };
        let arrived = routes.exchange(&sent, 1);
        drop(sent);

        let positions: Vec<u32> = arrived.iter().map(|item| item.position).collect();
        let arrival_leaves: Vec<u32> = match pool {
            None => arrived
                .iter()
                .map(|item| {
                    let leaf = octree
                        .local_leaf(item.key)
                        .expect("a received key is a valid finest-level key")
                        .expect("every rank routes by the same partition bounds");
                    index
                        .find_leaf(leaf)
                        .expect("every leaf of the octree is a local leaf of the plan")
                })
                .collect(),
            // The octree's local leaf of a key this rank owns: the last local leaf at or
            // before it, an ancestor of it (`Octree::local_leaf`); the octree itself stays on
            // this thread.
            Some(pool) => {
                let leaves = octree.leaf_keys();
                let leaf_of = |item: &Routed| {
                    let at = leaves.partition_point(|&leaf| leaf <= item.key);
                    let leaf = at
                        .checked_sub(1)
                        .map(|at| leaves[at])
                        .filter(|&leaf| morton::is_ancestor(leaf, item.key))
                        .expect("every rank routes by the same partition bounds");
                    index
                        .find_leaf(leaf)
                        .expect("every leaf of the octree is a local leaf of the plan")
                };
                pool.install(|| arrived.par_iter().map(leaf_of).collect())
            }
        };
        drop(arrived);
        let mut receive_counts = vec![0usize; nranks];
        for (&source, &count) in routes.sources().iter().zip(routes.receive_counts()) {
            receive_counts[source] = count;
        }
        // A rank whose items all stay and which receives none from another rank shares no
        // route with any rank (Helmholtz CHA.22): no rank sends to it or waits for it, so its
        // calls need no exchange, and its receiver reorders between the caller's slices.
        let rank = comm.rank() as usize;
        let others = |counts: &[usize]| {
            counts
                .iter()
                .enumerate()
                .any(|(r, &count)| r != rank && count != 0)
        };
        let local = !others(&sender.rank_counts) && !others(&receive_counts);
        let receiver = Receiver::new(receive_counts, &positions, &arrival_leaves, nlocal);

        Ok(Self {
            routes,
            sender,
            receiver,
            max_per_item,
            local,
            full: false,
        })
    }

    /// Return the number of items this rank passed to [`new`](Self::new).
    pub fn nsent(&self) -> usize {
        self.sender.len()
    }

    /// Return the number of items this rank owns, the items it receives.
    pub fn nreceived(&self) -> usize {
        self.receiver.origins.len()
    }

    /// Return the number of received items of every local leaf, in leaf order: the
    /// counts for [`Evaluator::new`](crate::evaluator::Evaluator::new). The items of leaf
    /// j are the received items `counts[..j].sum()..counts[..=j].sum()`.
    pub fn counts(&self) -> &[usize] {
        &self.receiver.leaf_counts
    }

    /// Return the origin (rank, position in the keys passed to [`new`](Self::new) on
    /// that rank) of every received item, in received order.
    pub fn origins(&self) -> &[(u32, u32)] {
        &self.receiver.origins
    }

    /// Return the largest `per_item` that [`forward`](Self::forward) and
    /// [`backward`](Self::backward) accept: the largest for which every count and
    /// displacement of their exchanges, on every rank, fits MPI's `i32`. The same on
    /// every rank.
    pub fn max_per_item(&self) -> usize {
        self.max_per_item
    }

    /// Whether every item this rank passed to [`new`](Self::new) stays on it and every item
    /// it receives comes from it (Helmholtz CHA.22): on one rank always, on several where
    /// the items are on their owners. Such a rank shares no route with another, and its
    /// [`forward`](Self::forward) and [`backward`](Self::backward) move the values between
    /// the caller's slices in one pass, without a send buffer or an exchange (unless
    /// [`with_full_paths`](Self::with_full_paths)). Local to the rank.
    #[doc(hidden)]
    pub fn stays_local(&self) -> bool {
        self.local
    }

    /// The same redistribution with every part of [`forward`](Self::forward) and
    /// [`backward`](Self::backward) run on every rank, as before Helmholtz CHA.22: the copy
    /// into a send buffer, the reorders in place and the exchange, also where a rank
    /// [stays local](Self::stays_local) or its items are already in place, the reorders by
    /// the cycles of the permutations in place (no gathers, Helmholtz CHA.22a). The trusted
    /// path of the shorter ones and their measurement's baseline: the same bits. Local, no
    /// communication; the gathers' index arrays are converted to the cycles.
    #[doc(hidden)]
    pub fn with_full_paths(mut self) -> Self {
        self.sender.order.keep_cycles();
        self.receiver.order.keep_cycles();
        self.full = true;
        self
    }

    /// Move `per_item` values of each item to its owner, and return them in received
    /// order.
    ///
    /// `payload` holds `nsent() · per_item` values, those of item i at
    /// `i · per_item..(i + 1) · per_item`, in the order of the keys passed to
    /// [`new`](Self::new); the result holds `nreceived() · per_item` values, those of
    /// received item r at `r · per_item`.
    ///
    /// # Collective operation
    /// Every rank, with the same `per_item` on every rank: point to point along the
    /// routes, no collective.
    ///
    /// # Panics
    /// Panics on every rank, before communicating, if `per_item` exceeds
    /// [`max_per_item`](Self::max_per_item); and after taking part in the exchange (a
    /// [local](Self::stays_local) rank has none to take part in) if `payload` has the wrong
    /// length.
    pub fn forward<T: Equivalence + Copy + Default>(
        &self,
        payload: &[T],
        per_item: usize,
    ) -> Vec<T> {
        self.check_per_item(per_item);
        let mut received = vec![T::default(); self.receiver.len() * per_item];
        self.forward_into(payload, per_item, &mut received);
        received
    }

    /// [`forward`](Self::forward) into `received`, which must hold
    /// `nreceived() · per_item` values. Allocates at most a send buffer (none where the
    /// items are already grouped by destination rank) and a receive scratch (none where
    /// they arrive in received order), neither on a [local](Self::stays_local) rank.
    ///
    /// # Collective operation
    /// As [`forward`](Self::forward).
    ///
    /// # Panics
    /// As [`forward`](Self::forward), and after taking part in the exchange if
    /// `received` has the wrong length.
    pub fn forward_into<T: Equivalence + Copy + Default>(
        &self,
        payload: &[T],
        per_item: usize,
        received: &mut [T],
    ) {
        self.forward_into_timed(payload, per_item, received);
    }

    /// [`forward_into`](Self::forward_into), returning the time of each part on this rank
    /// (Helmholtz CHA.22): a measurement; the values are `forward_into`'s.
    ///
    /// # Collective operation
    /// As [`forward`](Self::forward).
    ///
    /// # Panics
    /// As [`forward_into`](Self::forward_into).
    #[doc(hidden)]
    pub fn forward_into_timed<T: Equivalence + Copy + Default>(
        &self,
        payload: &[T],
        per_item: usize,
        received: &mut [T],
    ) -> RedistributionTimes {
        self.check_per_item(per_item);
        let nsend = self.sender.len() * per_item;
        let nreceive = self.receiver.len() * per_item;
        let lengths = payload.len() == nsend && received.len() == nreceive;
        let mut times = RedistributionTimes::default();
        let mut clock = Instant::now();
        if self.full {
            self.forward_full(payload, per_item, received, lengths, &mut times);
            return times;
        }
        if !lengths {
            if !self.local {
                // Take part in the exchange, so that no other rank is stranded.
                let send = vec![T::default(); nsend];
                let mut ignored = vec![T::default(); nreceive];
                self.routes.exchange_into(&send, per_item, &mut ignored);
            }
            panic!(
                "forward: {} payload values for {nsend} and {} received values for {nreceive}",
                payload.len(),
                received.len()
            );
        }
        if self.local {
            // No route to share: the caller's values (the arrivals, as the sender is the
            // identity) straight into the received order.
            self.receiver.unpack_from(payload, received, per_item);
            times.unpack = lap(&mut clock);
            return times;
        }
        // The send buffer: the caller's values where already grouped by destination, else
        // gathered into that order in one pass (Helmholtz CHA.22a).
        let owned: Vec<T>;
        let send: &[T] = if self.sender.is_identity() {
            payload
        } else {
            owned = self.sender.packed(payload, per_item);
            times.pack = lap(&mut clock);
            &owned
        };
        // The arrivals: into `received` where they arrive in received order, else into a
        // scratch, gathered out of it into the received order in one pass.
        if self.receiver.is_identity() {
            self.routes.exchange_into(send, per_item, received);
            times.exchange = lap(&mut clock);
        } else {
            let mut arrived = vec![T::default(); nreceive];
            times.copy = lap(&mut clock);
            self.routes.exchange_into(send, per_item, &mut arrived);
            times.exchange = lap(&mut clock);
            self.receiver.unpack_from(&arrived, received, per_item);
            times.unpack = lap(&mut clock);
        }
        times
    }

    /// [`forward_into_timed`](Self::forward_into_timed) with every part, as before Helmholtz
    /// CHA.22: a copy into the send buffer, the reorders in place by the cycles.
    fn forward_full<T: Equivalence + Copy + Default>(
        &self,
        payload: &[T],
        per_item: usize,
        received: &mut [T],
        lengths: bool,
        times: &mut RedistributionTimes,
    ) {
        let nsend = self.sender.len() * per_item;
        let nreceive = self.receiver.len() * per_item;
        let mut clock = Instant::now();
        let mut send = if lengths {
            payload.to_vec()
        } else {
            vec![T::default(); nsend]
        };
        times.copy = lap(&mut clock);
        self.sender.pack(&mut send, per_item);
        times.pack = lap(&mut clock);
        if lengths {
            self.routes.exchange_into(&send, per_item, received);
            times.exchange = lap(&mut clock);
            self.receiver.unpack(received, per_item);
            times.unpack = lap(&mut clock);
        } else {
            let mut ignored = vec![T::default(); nreceive];
            self.routes.exchange_into(&send, per_item, &mut ignored);
        }
        assert!(
            lengths,
            "forward: {} payload values for {nsend} and {} received values for {nreceive}",
            payload.len(),
            received.len()
        );
    }

    /// Move `per_item` values of each received item back to its origin, and return them
    /// in the order of the keys passed to [`new`](Self::new).
    ///
    /// `results` holds `nreceived() · per_item` values in received order; the result
    /// holds `nsent() · per_item` values, those of item i at `i · per_item`.
    ///
    /// # Collective operation
    /// Every rank, with the same `per_item` on every rank: point to point along the
    /// reversed routes, no collective.
    ///
    /// # Panics
    /// Panics on every rank, before communicating, if `per_item` exceeds
    /// [`max_per_item`](Self::max_per_item); and after taking part in the exchange (a
    /// [local](Self::stays_local) rank has none to take part in) if `results` has the wrong
    /// length.
    pub fn backward<T: Equivalence + Copy + Default>(
        &self,
        results: &[T],
        per_item: usize,
    ) -> Vec<T> {
        self.check_per_item(per_item);
        let mut returned = vec![T::default(); self.sender.len() * per_item];
        self.backward_into(results, per_item, &mut returned);
        returned
    }

    /// [`backward`](Self::backward) into `returned`, which must hold `nsent() · per_item`
    /// values. Allocates at most a send buffer (none where the received order is the arrival
    /// order) and a receive scratch (none where the items were already grouped by
    /// destination rank), neither on a [local](Self::stays_local) rank.
    ///
    /// # Collective operation
    /// As [`backward`](Self::backward).
    ///
    /// # Panics
    /// As [`backward`](Self::backward), and after taking part in the exchange if
    /// `returned` has the wrong length.
    pub fn backward_into<T: Equivalence + Copy + Default>(
        &self,
        results: &[T],
        per_item: usize,
        returned: &mut [T],
    ) {
        self.backward_into_timed(results, per_item, returned);
    }

    /// [`backward_into`](Self::backward_into), returning the time of each part on this rank
    /// (Helmholtz CHA.22): a measurement; the values are `backward_into`'s.
    ///
    /// # Collective operation
    /// As [`backward`](Self::backward).
    ///
    /// # Panics
    /// As [`backward_into`](Self::backward_into).
    #[doc(hidden)]
    pub fn backward_into_timed<T: Equivalence + Copy + Default>(
        &self,
        results: &[T],
        per_item: usize,
        returned: &mut [T],
    ) -> RedistributionTimes {
        self.check_per_item(per_item);
        let nsend = self.receiver.len() * per_item;
        let nreceive = self.sender.len() * per_item;
        let lengths = results.len() == nsend && returned.len() == nreceive;
        let mut times = RedistributionTimes::default();
        let mut clock = Instant::now();
        if self.full {
            self.backward_full(results, per_item, returned, lengths, &mut times);
            return times;
        }
        if !lengths {
            if !self.local {
                // Take part in the exchange, so that no other rank is stranded.
                let send = vec![T::default(); nsend];
                let mut ignored = vec![T::default(); nreceive];
                self.routes
                    .exchange_back_into(&send, per_item, &mut ignored);
            }
            panic!(
                "backward: {} result values for {nsend} and {} returned values for {nreceive}",
                results.len(),
                returned.len()
            );
        }
        if self.local {
            // No route to share: the results straight back into the arrival order, the
            // caller's (the sender is the identity).
            self.receiver.pack_into(results, returned, per_item);
            times.pack = lap(&mut clock);
            return times;
        }
        // The send buffer: the results where the received order is the arrival order, else
        // gathered into arrival order in one pass (Helmholtz CHA.22a).
        let owned: Vec<T>;
        let send: &[T] = if self.receiver.is_identity() {
            results
        } else {
            owned = self.receiver.packed(results, per_item);
            times.pack = lap(&mut clock);
            &owned
        };
        // What comes back: into `returned` where the send order is the caller's, else into
        // a scratch, gathered out of it into the caller's order in one pass.
        if self.sender.is_identity() {
            self.routes.exchange_back_into(send, per_item, returned);
            times.exchange = lap(&mut clock);
        } else {
            let mut arrived = vec![T::default(); nreceive];
            times.copy = lap(&mut clock);
            self.routes.exchange_back_into(send, per_item, &mut arrived);
            times.exchange = lap(&mut clock);
            self.sender.unpack_from(&arrived, returned, per_item);
            times.unpack = lap(&mut clock);
        }
        times
    }

    /// [`backward_into_timed`](Self::backward_into_timed) with every part, as before
    /// Helmholtz CHA.22: a copy into the send buffer, the reorders in place by the cycles.
    fn backward_full<T: Equivalence + Copy + Default>(
        &self,
        results: &[T],
        per_item: usize,
        returned: &mut [T],
        lengths: bool,
        times: &mut RedistributionTimes,
    ) {
        let nsend = self.receiver.len() * per_item;
        let nreceive = self.sender.len() * per_item;
        let mut clock = Instant::now();
        let mut send = if lengths {
            results.to_vec()
        } else {
            vec![T::default(); nsend]
        };
        times.copy = lap(&mut clock);
        self.receiver.pack(&mut send, per_item);
        times.pack = lap(&mut clock);
        if lengths {
            self.routes.exchange_back_into(&send, per_item, returned);
            times.exchange = lap(&mut clock);
            self.sender.unpack(returned, per_item);
            times.unpack = lap(&mut clock);
        } else {
            let mut ignored = vec![T::default(); nreceive];
            self.routes
                .exchange_back_into(&send, per_item, &mut ignored);
        }
        assert!(
            lengths,
            "backward: {} result values for {nsend} and {} returned values for {nreceive}",
            results.len(),
            returned.len()
        );
    }

    /// Panic, alike on every rank, if `per_item` exceeds the agreed maximum.
    fn check_per_item(&self, per_item: usize) {
        assert!(
            per_item <= self.max_per_item,
            "{per_item} values per item exceed the {} that fit MPI's i32 counts",
            self.max_per_item
        );
    }
}

/// The largest number of values per item for which `nsent` items sent and `nreceived`
/// items received fit MPI's `i32` counts and displacements; zero if even one does not.
fn max_per_item(nsent: usize, nreceived: usize) -> usize {
    i32::MAX as usize / nsent.max(nreceived).max(1)
}

/// Stably sort elements into buckets: return the number of elements of each of the
/// `nbuckets` buckets, and the slot of every element when the buckets are laid out one
/// after the other, each in element order.
fn bucket(of: &[u32], nbuckets: usize) -> (Vec<usize>, Vec<u32>) {
    let mut counts = vec![0usize; nbuckets];
    for &b in of {
        counts[b as usize] += 1;
    }
    let mut next: Vec<usize> = counts
        .iter()
        .scan(0, |start, &count| {
            let first = *start;
            *start += count;
            Some(first)
        })
        .collect();
    let slots = of
        .iter()
        .map(|&b| {
            let slot = next[b as usize];
            next[b as usize] += 1;
            slot as u32
        })
        .collect();
    (counts, slots)
}

/// Chunk j of `to` from chunk `from_chunks[j]` of `from`, chunks of `per_item` values, for
/// every chunk of `to` (Helmholtz CHA.22). The widths 1 to 4 move each chunk as an array,
/// one move rather than a copy of a slice of runtime length (a `memcpy` call per chunk:
/// Kathleen's N = 10⁶ at one value per item read 8.7–9.0 ms gathered by slices against the
/// in-place cycles' 6.1–6.8, job 693688).
fn gather_chunks<T: Copy>(
    from: &[T],
    to: &mut [T],
    per_item: usize,
    from_chunks: impl Iterator<Item = usize>,
) {
    match per_item {
        0 => {}
        1 => gather_arrays::<1, T>(from, to, from_chunks),
        2 => gather_arrays::<2, T>(from, to, from_chunks),
        3 => gather_arrays::<3, T>(from, to, from_chunks),
        4 => gather_arrays::<4, T>(from, to, from_chunks),
        _ => {
            for (chunk, j) in to.chunks_exact_mut(per_item).zip(from_chunks) {
                chunk.copy_from_slice(&from[j * per_item..(j + 1) * per_item]);
            }
        }
    }
}

/// [`gather_chunks`] for chunks of the fixed width `N`.
fn gather_arrays<const N: usize, T: Copy>(
    from: &[T],
    to: &mut [T],
    from_chunks: impl Iterator<Item = usize>,
) {
    let (from, _) = from.as_chunks::<N>();
    let (to, _) = to.as_chunks_mut::<N>();
    for (chunk, j) in to.iter_mut().zip(from_chunks) {
        *chunk = from[j];
    }
}

/// The chunks `from_chunks` of `from` (chunks of `per_item` values), one after the other,
/// in a new vector (Helmholtz CHA.22a): [`gather_chunks`] into a vector that is written
/// once, not first filled with default values.
fn gathered_chunks<T: Copy>(
    from: &[T],
    per_item: usize,
    from_chunks: impl ExactSizeIterator<Item = usize>,
) -> Vec<T> {
    match per_item {
        0 => Vec::new(),
        1 => gathered_arrays::<1, T>(from, from_chunks),
        2 => gathered_arrays::<2, T>(from, from_chunks),
        3 => gathered_arrays::<3, T>(from, from_chunks),
        4 => gathered_arrays::<4, T>(from, from_chunks),
        _ => {
            let mut to = Vec::with_capacity(from_chunks.len() * per_item);
            for j in from_chunks {
                to.extend_from_slice(&from[j * per_item..(j + 1) * per_item]);
            }
            to
        }
    }
}

/// [`gathered_chunks`] for chunks of the fixed width `N`.
fn gathered_arrays<const N: usize, T: Copy>(
    from: &[T],
    from_chunks: impl Iterator<Item = usize>,
) -> Vec<T> {
    let (from, _) = from.as_chunks::<N>();
    from_chunks
        .map(|j| from[j])
        .collect::<Vec<[T; N]>>()
        .into_flattened()
}

/// A permutation σ of chunks, as its cycles, to apply in place: element a moves to σ(a).
///
/// Fixed points are left out, so a permutation that moves nothing costs nothing.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
struct Cycles {
    /// The cycles one after the other; a cycle (c₀, c₁, …) has σ(cⱼ) = cⱼ₊₁, and σ of its
    /// last element is c₀.
    elements: Vec<u32>,
    /// `ncycles + 1` offsets into `elements`.
    starts: Vec<u32>,
}

impl Cycles {
    /// The cycles of σ(a) = `slots[a]`, a permutation of `0..slots.len()`.
    fn new(slots: &[u32]) -> Self {
        let mut visited = vec![false; slots.len()];
        let mut cycles = Self {
            elements: Vec::new(),
            starts: vec![0],
        };
        for first in 0..slots.len() {
            if visited[first] || slots[first] as usize == first {
                continue;
            }
            let mut a = first;
            while !visited[a] {
                visited[a] = true;
                cycles.elements.push(a as u32);
                a = slots[a] as usize;
            }
            debug_assert_eq!(a, first, "slots must be a permutation");
            cycles.starts.push(cycles.elements.len() as u32);
        }
        cycles
    }

    /// Move chunk a of `values` (chunks of `size` values) to chunk σ(a), for every a.
    fn apply<T>(&self, values: &mut [T], size: usize) {
        for cycle in self.starts.windows(2) {
            let cycle = &self.elements[cycle[0] as usize..cycle[1] as usize];
            for &c in &cycle[1..] {
                swap_chunks(values, size, cycle[0] as usize, c as usize);
            }
        }
    }

    /// Move chunk σ(a) of `values` to chunk a, for every a: the inverse of
    /// [`apply`](Self::apply).
    fn apply_inverse<T>(&self, values: &mut [T], size: usize) {
        for cycle in self.starts.windows(2) {
            let cycle = &self.elements[cycle[0] as usize..cycle[1] as usize];
            for &c in cycle[1..].iter().rev() {
                swap_chunks(values, size, cycle[0] as usize, c as usize);
            }
        }
    }
}

/// Swap chunks `a` and `b` (a ≠ b) of `values`, chunks of `size` values.
fn swap_chunks<T>(values: &mut [T], size: usize, a: usize, b: usize) {
    let (low, high) = (a.min(b), a.max(b));
    let (head, tail) = values.split_at_mut(high * size);
    head[low * size..(low + 1) * size].swap_with_slice(&mut tail[..size]);
}

/// A permutation σ of chunks from one order to another (chunk a of the first goes to slot
/// σ(a) of the second), kept for one pass between two slices each way, or as its cycles for
/// the reorders in place of the full path.
#[derive(Clone, Debug, PartialEq, Eq)]
enum Order {
    /// σ the identity: nothing kept.
    Identity,
    /// σ(a) = `slots[a]` and its inverse, `sources[σ(a)] = a` (Helmholtz CHA.22a): a gather
    /// by `sources` into the second order, by `slots` back into the first.
    Gathers { slots: Vec<u32>, sources: Vec<u32> },
    /// The cycles of σ, applied in place ([`Redistribution::with_full_paths`]).
    Cycles(Cycles),
}

impl Order {
    /// The order of σ(a) = `slots[a]`, a permutation of `0..slots.len()`, as gathers.
    fn new(slots: Vec<u32>) -> Self {
        if slots.iter().enumerate().all(|(a, &s)| s as usize == a) {
            return Self::Identity;
        }
        let mut sources = vec![0u32; slots.len()];
        for (a, &s) in slots.iter().enumerate() {
            sources[s as usize] = a as u32;
        }
        Self::Gathers { slots, sources }
    }

    /// Whether σ is the identity.
    fn is_identity(&self) -> bool {
        match self {
            Self::Identity => true,
            Self::Gathers { .. } => false,
            Self::Cycles(cycles) => cycles.elements.is_empty(),
        }
    }

    /// Keep the cycles, for the reorders in place.
    fn keep_cycles(&mut self) {
        *self = Self::Cycles(match self {
            Self::Identity => Cycles::new(&[]),
            Self::Gathers { slots, .. } => Cycles::new(slots),
            Self::Cycles(cycles) => std::mem::take(cycles),
        });
    }

    /// Chunk `sources[s]` of `from` (the first order) to chunk s of `to` (the second), for
    /// every s, chunks of `size` values: [`apply`](Self::apply) of a copy, in one pass.
    fn gather_to<T: Copy>(&self, from: &[T], to: &mut [T], size: usize) {
        match self {
            Self::Identity => to.copy_from_slice(from),
            Self::Gathers { sources, .. } => {
                gather_chunks(from, to, size, sources.iter().map(|&a| a as usize));
            }
            Self::Cycles(_) => unreachable!("the full path reorders in place"),
        }
    }

    /// Chunk `slots[a]` of `from` (the second order) to chunk a of `to` (the first), for
    /// every a: [`apply_inverse`](Self::apply_inverse) of a copy, in one pass.
    fn gather_back<T: Copy>(&self, from: &[T], to: &mut [T], size: usize) {
        match self {
            Self::Identity => to.copy_from_slice(from),
            Self::Gathers { slots, .. } => {
                gather_chunks(from, to, size, slots.iter().map(|&s| s as usize));
            }
            Self::Cycles(_) => unreachable!("the full path reorders in place"),
        }
    }

    /// [`gather_to`](Self::gather_to) into a new vector.
    fn gathered_to<T: Copy>(&self, from: &[T], size: usize) -> Vec<T> {
        match self {
            Self::Identity => from.to_vec(),
            Self::Gathers { sources, .. } => {
                gathered_chunks(from, size, sources.iter().map(|&a| a as usize))
            }
            Self::Cycles(_) => unreachable!("the full path reorders in place"),
        }
    }

    /// [`gather_back`](Self::gather_back) into a new vector.
    fn gathered_back<T: Copy>(&self, from: &[T], size: usize) -> Vec<T> {
        match self {
            Self::Identity => from.to_vec(),
            Self::Gathers { slots, .. } => {
                gathered_chunks(from, size, slots.iter().map(|&s| s as usize))
            }
            Self::Cycles(_) => unreachable!("the full path reorders in place"),
        }
    }

    /// Move chunk a of `values` to chunk σ(a), in place (the full path).
    fn apply<T>(&self, values: &mut [T], size: usize) {
        match self {
            Self::Cycles(cycles) => cycles.apply(values, size),
            Self::Identity | Self::Gathers { .. } => {
                unreachable!("only the full path reorders in place")
            }
        }
    }

    /// Move chunk σ(a) of `values` to chunk a, in place (the full path).
    fn apply_inverse<T>(&self, values: &mut [T], size: usize) {
        match self {
            Self::Cycles(cycles) => cycles.apply_inverse(values, size),
            Self::Identity | Self::Gathers { .. } => {
                unreachable!("only the full path reorders in place")
            }
        }
    }
}

/// The origin's side of a redistribution: items in caller order to the send buffer,
/// grouped by destination rank, each group in caller order.
#[derive(Clone, Debug, PartialEq, Eq)]
struct Sender {
    /// Items sent to each rank, this rank included.
    rank_counts: Vec<usize>,
    /// Item i moves to its slot in the send buffer.
    order: Order,
}

impl Sender {
    /// The sender of items with the destination ranks `destinations`, on `nranks` ranks.
    fn new(destinations: &[u32], nranks: usize) -> Self {
        let (rank_counts, slots) = bucket(destinations, nranks);
        Self {
            rank_counts,
            order: Order::new(slots),
        }
    }

    /// The number of items.
    fn len(&self) -> usize {
        self.rank_counts.iter().sum()
    }

    /// Whether the send order is the caller's order: the items already grouped by
    /// destination rank, on one rank always.
    fn is_identity(&self) -> bool {
        self.order.is_identity()
    }

    /// Per-item chunks from caller order (`values`) to send order, in one pass into a new
    /// vector.
    fn packed<T: Copy>(&self, values: &[T], per_item: usize) -> Vec<T> {
        self.order.gathered_to(values, per_item)
    }

    /// Per-item chunks from send order (`arrived`) to caller order (`values`), in one pass.
    fn unpack_from<T: Copy>(&self, arrived: &[T], values: &mut [T], per_item: usize) {
        self.order.gather_back(arrived, values, per_item);
    }

    /// Reorder per-item chunks from caller order to send order, in place (the full path).
    fn pack<T>(&self, values: &mut [T], per_item: usize) {
        self.order.apply(values, per_item);
    }

    /// Reorder per-item chunks from send order to caller order, in place (the full path).
    fn unpack<T>(&self, values: &mut [T], per_item: usize) {
        self.order.apply_inverse(values, per_item);
    }
}

/// The owner's side of a redistribution: items in arrival order (by origin rank, each
/// origin's items in their positions' order) to the received order (by local leaf, then
/// in arrival order).
#[derive(Clone, Debug, PartialEq, Eq)]
struct Receiver {
    /// Items received from each rank, this rank included.
    rank_counts: Vec<usize>,
    /// Received items per local leaf.
    leaf_counts: Vec<usize>,
    /// Origin (rank, position) of every item, in received order.
    origins: Vec<(u32, u32)>,
    /// Arrival a moves to its slot in received order.
    order: Order,
}

impl Receiver {
    /// The receiver of `rank_counts[r]` items from each rank r, arriving in rank order,
    /// with the origin `positions` and local `leaves` (of `nleaves`) of the arrivals.
    fn new(rank_counts: Vec<usize>, positions: &[u32], leaves: &[u32], nleaves: usize) -> Self {
        debug_assert_eq!(rank_counts.iter().sum::<usize>(), positions.len());
        debug_assert_eq!(positions.len(), leaves.len());
        let (leaf_counts, slots) = bucket(leaves, nleaves);
        let mut origins = vec![(0, 0); positions.len()];
        let ranks = rank_counts
            .iter()
            .enumerate()
            .flat_map(|(rank, &count)| std::iter::repeat_n(rank as u32, count));
        for ((rank, &position), &slot) in ranks.zip(positions).zip(&slots) {
            origins[slot as usize] = (rank, position);
        }
        Self {
            rank_counts,
            leaf_counts,
            origins,
            order: Order::new(slots),
        }
    }

    /// The number of items.
    fn len(&self) -> usize {
        self.origins.len()
    }

    /// Whether the received order is the arrival order.
    fn is_identity(&self) -> bool {
        self.order.is_identity()
    }

    /// Per-item chunks from arrival order (`arrived`) to received order (`values`), in one
    /// pass.
    fn unpack_from<T: Copy>(&self, arrived: &[T], values: &mut [T], per_item: usize) {
        self.order.gather_to(arrived, values, per_item);
    }

    /// Per-item chunks from received order (`values`) to arrival order, in one pass into a
    /// new vector.
    fn packed<T: Copy>(&self, values: &[T], per_item: usize) -> Vec<T> {
        self.order.gathered_back(values, per_item)
    }

    /// Per-item chunks from received order (`values`) to arrival order (`send`), in one pass.
    fn pack_into<T: Copy>(&self, values: &[T], send: &mut [T], per_item: usize) {
        self.order.gather_back(values, send, per_item);
    }

    /// Reorder per-item chunks from arrival order to received order, in place (the full
    /// path).
    fn unpack<T>(&self, values: &mut [T], per_item: usize) {
        self.order.apply(values, per_item);
    }

    /// Reorder per-item chunks from received order to arrival order, in place (the full
    /// path).
    fn pack<T>(&self, values: &mut [T], per_item: usize) {
        self.order.apply_inverse(values, per_item);
    }
}
