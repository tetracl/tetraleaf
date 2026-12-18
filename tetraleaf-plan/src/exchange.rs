//! Ghost exchanges, the upward reduction and the replicated top, in index form.
//!
//! Four exchanges (five with the assigned `Global` locals) fill the stores of
//! [`store`](super::store) with data other ranks compute (design §8, `docs/design/fmm-plan-redesign.md`; since Phase 5S T5 the owned
//! top tree of `docs/design/scale-out.md` §4). Each is built once, from a [`Plan`], and
//! then moves values between flat buffers in index order on every evaluation, without
//! looking a key up:
//!
//! | Exchange | Ghosts | Chunk of a ghost | Fills |
//! | --- | --- | --- | --- |
//! | [`SourceExchange`] | the ghost leaves of the leaf numbering (named by a near or X row), in leaf order | the owner's source points, `count · point_size` values, zero allowed | the ghost tail of the source [`LeafStore`], in place |
//! | [`ReductionExchange`] | per level l of [`Plan::reduction_levels`], the children on l of the `Global` boxes this rank owns that other ranks compute, in box order | `sizes[l]` values | their slots of level l of the multipole [`LevelBuffers`] |
//! | [`TopExchange`] | the replicated top R: the top-tree boxes many ranks read, every rank's, in rank order | `sizes[level]` values | the slots of R's boxes this rank holds but does not compute |
//! | [`MultipoleExchange`] | per level l, the boxes named by a V-row of level l or a W-row of level l − 1 that other ranks compute, without those the reduction or R deliver, in box order | `sizes[l]` values | their slots of level l of the multipole [`LevelBuffers`] |
//! | [`LocalExchange`] | per level l of [`Plan::global_local_levels`] (Helmholtz CH8.6a; none without the rule), the parents of this rank's L2L rows of l + 1 whose locals another rank forms, from that rank | `sizes[l]` values | their slots of level l of the local [`LevelBuffers`] |
//!
//! The source and reduction exchanges, and the multipole exchange under
//! [`MultipoleRouting::Direct`], are neighbourhood exchanges on rlst's
//! [`GhostCommunicator`] with Morton keys as global indices. By default the multipole
//! exchange routes along forwarding trees instead ([`MultipoleRouting::Tree`], Phase 5S
//! T8s; [The forwarding tree](#the-forwarding-tree)). A box's multipole comes from
//! the rank that computes it ([`Plan::owner`]): its own rank for a ghost, the owner of
//! the partition map for a `Global` box (`docs/design/scale-out.md` §4.1); local boxes
//! and owned `Global` boxes are never received. The replicated top is one all-gather on a
//! duplicate of the plan's communicator. So every multipole a row reads reaches a rank
//! once, through exactly one of the three, and no exchange combines values: the owner of
//! a `Global` box forms its multipole from exact copies of its children (the reduction
//! never sums partial multipoles, scale-out.md §4.2).
//!
//! # Layouts
//!
//! - **Sources.** The ghost leaves are numbered by key, every non-`Global` key lies in
//!   its owner's Morton range, and rlst orders the receive buffer by owner, keeping the
//!   order of each owner's ghosts. So the receive buffer has the order and the layout of
//!   the ghost tail of the source store, and the exchange writes straight into it:
//!   `forward_send_values(send, sources.range_mut(ghosts).as_mut_slice())`. The owners
//!   size each chunk ([`ChunkSizes::PerIndex`]); the build delivers the sizes, and with
//!   them the ghost counts ([`SourceExchange::leaf_counts`]). The send buffer is flat, in
//!   the order of [`SourceExchange::send_leaves`] (a leaf sent to two ranks appears
//!   twice), and is gathered from the store before each exchange.
//! - **Multipoles and the reduction.** Per level, a flat send buffer gathered by
//!   `send_boxes` and a flat receive buffer in ascending box order (`receive_boxes`),
//!   scattered into the level buffer after the exchange. The owner of a key is the rank
//!   of the block holding its first finest descendant, so on one level the owners do not
//!   decrease in key order and the receive buffer is in box order. Received boxes are
//!   interleaved with local and `Global` boxes, so the receive buffer cannot be the level
//!   buffer itself.
//! - **The replicated top.** A flat buffer of this rank's boxes of R, all-gathered into a
//!   flat buffer of every rank's in rank order ([`TopExchange::keys`]), whose counts
//!   every rank computes from R and the sizes; the boxes this rank holds but does not
//!   compute are then scattered into their slots.
//!
//! # Collectives
//!
//! Every constructor validates its input, agrees the outcome on every rank with one
//! all-reduce before it builds any communicator, and returns the same error kind on
//! every rank: the rank that found a defect returns it, the others
//! [`ExchangeError::OtherRank`]. After the build, one more all-reduce agrees that every
//! rank found the layout the plan promises. Ranks with no points take part with empty
//! slices.
//!
//! | Call | Collectives, in order |
//! | --- | --- |
//! | [`SourceExchange::new`] | all-reduce (validity, point size agreed); rlst build (three validity all-reduces, an all-to-all, two graph creates, two neighbour all-to-alls); all-reduce (layout) |
//! | [`ReductionExchange::new`], [`ReductionExchange::with_zero_levels`] | all-reduce (validity, sizes and zero levels agreed); one rlst build per reduction level, ascending; all-reduce (layout) |
//! | [`TopExchange::new`], [`TopExchange::with_cap`] | all-reduce (validity, sizes and cap agreed); communicator duplicate; one rlst build (the readers); all-reduce (layout and the boxes per threshold, with a byte cap also the values per threshold); all-gather (counts); all-gather-v (keys) |
//! | [`MultipoleExchange::new`] | all-reduce (validity, sizes and routing agreed); `Direct`: one rlst build per level, l = 0..nlevels; `Tree`: a communicator duplicate and two sparse exchanges (rlst's `sparse_all_to_allv`: the requests with the requester's node, then the instructions); all-reduce (layout) |
//! | [`LocalExchange::new`], [`LocalExchange::with_zero_levels`] | without levels none; else all-reduce (validity, sizes and zero levels agreed); one rlst build per level, ascending; all-reduce (layout) |
//! | [`LocalExchange::forward`] | one neighbour all-to-all on the level's communicator; none on a zero level |
//! | [`SourceExchange::forward`] | one neighbour all-to-all |
//! | [`ReductionExchange::forward`] | one neighbour all-to-all on the level's communicator; none on a zero level |
//! | [`TopExchange::gather`] | one all-gather-v, counts fixed at construction |
//! | [`MultipoleExchange::forward`] | `Direct`: one neighbour all-to-all on the level's communicator (none on a zero level); `Tree`: none, point-to-point messages, each forward posted once its copies have arrived |
//! | [`MultipoleExchange::forward_all`] | [`forward`](MultipoleExchange::forward) for l = 0..nlevels, in order |
//! | [`SourceExchange::forward_overlapped`] | none: point-to-point requests on the exchange's graph communicator |
//! | [`ReductionExchange::forward_all_overlapped`] | none: point-to-point requests on every reduction level's graph communicator |
//! | [`MultipoleExchange::forward_all_overlapped`] | none: point-to-point requests on every level's graph communicator (`Direct`) or on the tree's duplicate (`Tree`) |
//!
//! Every rank must call the exchange methods in the same order. A rank that passes a
//! store of the wrong layout still takes part in the communication, with default values
//! in place of its data, and then panics, so its neighbours are not stranded in the
//! collective. rlst panics on every rank if a buffer outgrows MPI's `i32` counts.
//!
//! # Non-blocking exchanges
//!
//! [`SourceExchange::forward_overlapped`], [`ReductionExchange::forward_all_overlapped`]
//! and [`MultipoleExchange::forward_all_overlapped`] move the same values as
//! [`SourceExchange::forward`], [`ReductionExchange::forward`] of every level and
//! [`MultipoleExchange::forward_all`], bit for bit, while the caller works
//! (`docs/design/distributed-fmm.md` §8.4, decision 10 of docs/phase5/README.md;
//! `docs/design/scale-out.md` §4.6). rsmpi has no non-blocking neighbourhood collective,
//! so they post safe scoped point-to-point requests instead:
//!
//! - **Messages.** On the exchange's own graph communicator (rlst's `forward_comm`,
//!   created without reordering, so its ranks are the plan communicator's): per
//!   neighbour with values, one receive and one send, tag 0, the value ranges rebuilt
//!   from the public counts and offsets of the [`GhostCommunicator`] (neighbour k's
//!   indices are the k-th block of `send_counts`, its values the range of `send_offsets`
//!   over them; likewise for receiving). Each exchange, and each level of the multipole
//!   exchange and of the reduction, has its own communicator, so messages of different
//!   exchanges never match each other, and within one MPI's non-overtaking order and one
//!   message per neighbour and direction pair them. A neighbour whose value count is zero (a source
//!   exchange of empty leaves) is skipped on both sides, which both know from the build.
//!   No rank messages itself: a ghost is never owned by its holder.
//! - **Scope.** A scoped request cannot outlive its scope, so each method posts, runs
//!   the caller's work and waits, in one `mpi::request::scope`. The reduction posts every
//!   level's receives first and each level's sends when the work says that level is final
//!   ([`ReductionInFlight::send`]): the multipoles a level sends are formed from the level
//!   below it, inside the work. The receives land in a staging buffer of the exchange
//!   (allocated at the first non-blocking call), not in the store, so that the work can
//!   read the stores while messages are pending; the send buffers are packed before
//!   posting and not touched until every request has completed. A panic inside the work, with requests pending, aborts the process
//!   (rsmpi).
//! - **Progress.** MPI moves a message only inside MPI calls (design §1.2: 64 kB and
//!   more do not progress at all without them). The work calls `test` on its in-flight
//!   handle ([`SourcesInFlight`], [`ReductionInFlight`], [`MultipolesInFlight`]) between
//!   its own calls: one pass of `MPI_Test` over the pending requests, on the calling
//!   thread (`Request::test`, not `RequestCollection::test_some`, which panics once every
//!   request has completed in rsmpi 0.8.2). The waits block in `MPI_Wait`.
//! - **Times.** Each returns its [`ExchangeTimes`]: from the first post to the
//!   completion of the last request as the test or wait that found it saw it, the time
//!   blocked in waits, and the time in `test` calls, read on the calling thread for
//!   reports; nothing depends on them.
//! - **Determinism.** The values are copied, never combined, so the stores receive the
//!   same bits as from the blocking exchanges, whatever the order in which messages
//!   arrive.
//!
//! # The forwarding tree
//!
//! Under [`MultipoleRouting::Tree`] (the default; Phase 5S T8s, S8;
//! `tetraleaf-validate/results/phase5s-t8s.md` §1, signed off on 2026-10-14) a box with more than
//! `fan_out` readers is sent along a tree of its readers fixed at build, the others direct:
//!
//! - **The rule.** Per owner and level, the readers of the owner's tree boxes, ordered by
//!   (node, rank), are split into at most `fan_out` parts: runs on the owner's own node,
//!   the nodes' shares of `fan_out` (one part each at least) on 2 to `fan_out` nodes, runs
//!   of whole nodes beyond. For each part a box has readers in, the owner sends it to the
//!   reader of the part that reads most of the owner's boxes of the level (the part's
//!   head), which forwards it to the box's other readers of the part, by the same split
//!   when they are more than `fan_out` or on other nodes. No rank sends a box to more than
//!   `fan_out` ranks; an owner's boxes of a level share their first hops.
//! - **The stages.** A message is one (sender, receiver, level, stage): stage 0 from the
//!   store (`send_boxes`), stage s ≥ 1 resending chunks received at stage s − 1 from the
//!   staging buffer, never a store, so the host-data events stay those of the direct
//!   exchange. Point to point on a duplicate of the plan's communicator, tagged
//!   `32 stage + level`, each forward posted as soon as what it resends has arrived (in
//!   the waits, which poll every receive of the level, and in each `test` of the overlapped
//!   path).
//! - **Same bits.** Every reader receives each box once, a copy of the owner's chunk, into
//!   the receive buffer in box order: [`MultipoleExchange::receive_boxes`] and
//!   [`MultipoleExchange::receive_buffer`] are those of the direct exchange, and so are the
//!   stores.
//! - **Reported** per level: [`MultipoleExchange::traffic`] (one message per destination and
//!   stage), [`destinations`](MultipoleExchange::destinations),
//!   [`sources`](MultipoleExchange::sources), [`depth`](MultipoleExchange::depth),
//!   [`fan_out`](MultipoleExchange::fan_out) and
//!   [`forwarded`](MultipoleExchange::forwarded).
//!
//! # The multipole exchange's buffers
//!
//! Under [`MultipoleBuffers::PerLevel`] (the default, Laplace's) every level of the
//! multipole exchange holds its buffers for the exchange's life: under the tree a send
//! buffer (the stage-0 chunks), a forward buffer, a staging buffer (every receive, by
//! stage and peer) and the receive buffer (the same values in box order); under
//! [`MultipoleRouting::Direct`] a send and a receive buffer (and, from the first
//! overlapped call, a staging buffer). The overlapped path posts every level at once
//! and needs them all. Under [`MultipoleBuffers::Shared`] (Helmholtz CH8.8) the blocking
//! [`forward`](MultipoleExchange::forward) of each level uses one scratch buffer (the
//! send, forward and staging values end to end) and one receive buffer, each sized at
//! build to the largest level and reused level after level: under the tree a rank holds
//! max_l (sent + forwarded + received) + max_l received values instead of the sum over the
//! levels, under [`MultipoleRouting::Direct`] (whose scratch is the send buffer) the largest
//! level's sends plus the largest level's receives ([`MultipoleExchange::held_values`]). The messages, the bits and the slots are the
//! same; [`MultipoleExchange::receive_buffer`] holds a level's values from its forward to
//! the next level's, and the overlapped path refuses it.
//!
//! # Zero levels
//!
//! An operator whose multipoles and locals of the levels 0..n stay zero on every rank in every
//! evaluation (the Helmholtz FMM's pruned levels, Helmholtz CH2.3e) names n as the zero levels
//! ([`ReductionExchange::with_zero_levels`], [`LocalExchange::with_zero_levels`]; the
//! evaluator's `ExchangeOptions::zero_levels`), and no exchange moves a value of them: the
//! reduction and the multipole exchange have no ghost there and make no call (every rank knows
//! n, agreed at build), no box of a zero level is a need of the replicated top (so R holds
//! none and its threshold is chosen among the other boxes; [`TopExchange`] and
//! [`MultipoleExchange`] take n from the reduction they are built from), and the local
//! exchange copies none. Their slots keep `reset`'s zeros, which are the values the owners
//! hold, so every store has the bits of the exchanges without zero levels. A row of a zero
//! level still names its boxes: the plan is the operator's. With n = 0, the default, every
//! exchange is the one before.
//!
//! # Guarantees
//!
//! - **Index order.** Every send and receive buffer is flat and contiguous, in leaf or
//!   box order (requirement 7), and every index array is built once.
//! - **Exact copies.** Every received chunk is the owner's chunk, value for value; no
//!   exchange combines values, so results are bit-identical from run to run.
//! - **Variable chunks.** Source chunks have the owner's count, zero included.
//! - **Named slots.** Each exchange names what it reads and writes in the stores:
//!   [`SourceExchange::send_leaves`] and [`ghost_leaves`](SourceExchange::ghost_leaves),
//!   [`ReductionExchange::send_boxes`] and [`receive_boxes`](ReductionExchange::receive_boxes),
//!   [`TopExchange::sent_keys`] and [`received_keys`](TopExchange::received_keys) with
//!   [`TopExchange::slot`],
//!   [`MultipoleExchange::send_boxes`] and [`receive_boxes`](MultipoleExchange::receive_boxes).
//!   It reads and writes nothing else, which is what the evaluator's
//!   [host-data events](super::operator#host-data) pass on to the operator.
//!
//! [`LeafStore`]: super::store::LeafStore
//! [`LevelBuffers`]: super::store::LevelBuffers

#[cfg(test)]
#[path = "exchange_tests.rs"]
mod tests;

mod flight;
mod level;
mod local;
mod multipole;
mod reduction;
mod source;
mod top;
#[path = "exchange_tree.rs"]
mod tree;

use std::{cell::Cell, error::Error, fmt, ops::Range, time::Duration};

use mpi::{
    collective::SystemOperation,
    datatype::PartitionMut,
    traits::{CommunicatorCollectives, Equivalence},
};
use rlst::distributed_tools::{ChunkSizes, GhostCommunicator, GhostCommunicatorBuilder};
use tetraleaf_octree::MortonKey;

use super::index::BoxIndex;
use super::plan::Plan;

use flight::{InFlight, Pending};
use multipole::SharedBuffers;

pub use flight::{MultipolesInFlight, ReductionInFlight, SourcesInFlight};
pub use local::LocalExchange;
pub use multipole::{MultipoleBuffers, MultipoleExchange, MultipoleRouting, TREE_FAN_OUT};
pub use reduction::ReductionExchange;
pub use source::SourceExchange;
pub use top::{TOP_MAX_BOXES, TOP_READER_FRACTION, TopCap, TopExchange};

/// The reasons an exchange cannot be built.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ExchangeError {
    /// The counts do not have one entry per local leaf.
    CountsLength {
        /// The number of local leaves.
        expected: usize,
        /// The number of counts given.
        actual: usize,
    },
    /// The sizes do not have one entry per level.
    SizesLength {
        /// The number of levels.
        expected: usize,
        /// The number of sizes given.
        actual: usize,
    },
    /// A size that must be positive is zero.
    ZeroSize,
    /// The ranks pass different sizes, or for the replicated top different caps
    /// ([`TopCap`]).
    SizesDisagree,
    /// A number of values overflows `usize` or MPI's `i32` counts.
    Overflow,
    /// A key that another rank requests from this rank is not held in the form the
    /// exchange needs: a local leaf for sources, a box whose multipole this rank computes
    /// ([`Plan::computes`]) for multipoles, the reduction and the replicated top, and a
    /// top-tree box for the replicated top.
    UnheldKey {
        /// The key.
        key: MortonKey,
    },
    /// The ghosts do not arrive in index order, so an octree invariant (each rank owns
    /// one ascending key range) is broken.
    ReceiveOrder,
    /// The fan-out of a forwarding tree ([`MultipoleRouting::Tree`]) is below 2.
    FanOut {
        /// The fan-out given.
        fan_out: usize,
    },
    /// Building the exchange failed on another rank.
    OtherRank,
}

impl fmt::Display for ExchangeError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::CountsLength { expected, actual } => {
                write!(f, "{actual} counts given for {expected} local leaves")
            }
            Self::SizesLength { expected, actual } => {
                write!(f, "{actual} sizes given for {expected} levels")
            }
            Self::ZeroSize => write!(f, "a size that must be positive is zero"),
            Self::SizesDisagree => write!(f, "the ranks pass different sizes"),
            Self::Overflow => write!(f, "a number of values overflows the exchange counts"),
            Self::UnheldKey { key } => {
                write!(f, "key {key} is not held in the form the exchange needs")
            }
            Self::ReceiveOrder => write!(f, "the ghosts do not arrive in index order"),
            Self::FanOut { fan_out } => {
                write!(
                    f,
                    "a forwarding tree needs a fan-out of at least 2, not {fan_out}"
                )
            }
            Self::OtherRank => write!(f, "building the exchange failed on another rank"),
        }
    }
}

impl Error for ExchangeError {}

/// Agree a local outcome on every rank with one all-reduce, and check that `values` is
/// the same on every rank.
///
/// Returns the local error if there is one, [`ExchangeError::OtherRank`] if another rank
/// failed, and [`ExchangeError::SizesDisagree`] on every rank if all succeeded but the
/// values differ. `values` must have the same length on every rank.
fn agree<C: CommunicatorCollectives>(
    comm: &C,
    local: Result<(), ExchangeError>,
    values: &[usize],
) -> Result<(), ExchangeError> {
    // The maximum of [failed, v, −v] gives "any rank failed", max v and −min v at once.
    let as_i64 = |value: usize| i64::try_from(value).unwrap_or(i64::MAX);
    let mut mine = Vec::with_capacity(1 + 2 * values.len());
    mine.push(i64::from(local.is_err()));
    mine.extend(values.iter().map(|&value| as_i64(value)));
    mine.extend(values.iter().map(|&value| -as_i64(value)));
    let mut all = vec![0i64; mine.len()];
    comm.all_reduce_into(&mine[..], &mut all[..], SystemOperation::max());
    local?;
    if all[0] != 0 {
        return Err(ExchangeError::OtherRank);
    }
    let n = values.len();
    if (0..n).any(|i| all[1 + i] != -all[1 + n + i]) {
        return Err(ExchangeError::SizesDisagree);
    }
    Ok(())
}

/// Agree a local outcome on every rank with one all-reduce.
fn agree_valid<C: CommunicatorCollectives>(
    comm: &C,
    local: Result<(), ExchangeError>,
) -> Result<(), ExchangeError> {
    agree(comm, local, &[])
}

/// Check that `sizes` has one positive entry per level, and return it padded or cut to
/// `nlevels` entries, so that every rank can take part in [`agree`] with the same length.
fn level_sizes(sizes: &[usize], nlevels: usize) -> (Result<(), ExchangeError>, Vec<usize>) {
    let padded = (0..nlevels)
        .map(|level| sizes.get(level).copied().unwrap_or(0))
        .collect();
    let check = if sizes.len() != nlevels {
        Err(ExchangeError::SizesLength {
            expected: nlevels,
            actual: sizes.len(),
        })
    } else if sizes.contains(&0) {
        Err(ExchangeError::ZeroSize)
    } else {
        Ok(())
    };
    (check, padded)
}

/// The ghost leaves of `index`, in leaf order, each with its owner.
fn source_ghosts(index: &BoxIndex) -> Vec<(MortonKey, usize)> {
    let leaves = index.leaves();
    leaves
        .ghosts()
        .map(|j| {
            let kind = index.kind(leaves.level(j), leaves.box_index(j) as usize);
            let owner = kind
                .ghost_rank()
                .expect("every ghost leaf of the numbering is a ghost");
            (leaves.key(j), owner)
        })
        .collect()
}

/// The number of source values that the owner sends for `key`: `count · point_size` if
/// `key` is a local leaf, `None` otherwise.
fn owned_chunk_size(
    index: &BoxIndex,
    local_counts: &[usize],
    point_size: usize,
    key: MortonKey,
) -> Option<usize> {
    let leaf = index.find_leaf(key)? as usize;
    local_counts.get(leaf)?.checked_mul(point_size)
}

/// The source counts of the ghost leaves `ghosts` (key, owner), as (key, count) in the
/// order the owners send them: the chunk sizes of a ghost communicator of one value per
/// point, so that no value moves (the counts of the near rule, Phase 6 T12,
/// [`LeafCounts::exchange`](super::near::LeafCounts::exchange)).
///
/// # Collective operation
/// Two all-reduces that agree the outcome, around the build of rlst's ghost communicator.
///
/// # Errors
/// Returned on every rank if, on any rank, `checked` (the caller's checks of its input) is
/// an error, `local_counts` does not have one entry per local leaf of `plan` or a rank is
/// asked for a key that is not one of its local leaves.
pub(crate) fn ghost_source_counts<C: CommunicatorCollectives>(
    plan: &Plan,
    comm: &C,
    checked: Result<(), ExchangeError>,
    local_counts: &[usize],
    ghosts: &[(MortonKey, usize)],
) -> Result<Vec<(MortonKey, usize)>, ExchangeError> {
    let index = plan.index();
    let nlocal = index.leaves().nlocal();
    let local = checked.and(if local_counts.len() == nlocal {
        Ok(())
    } else {
        Err(ExchangeError::CountsLength {
            expected: nlocal,
            actual: local_counts.len(),
        })
    });
    ghost_key_counts(comm, local, ghosts, &|key| {
        owned_chunk_size(index, local_counts, 1, key)
    })
}

/// Every rank's `own` values, in rank order: one all-gather of the counts and one
/// all-gather-v (the coarse blocks' counts of the empty-box rule,
/// [`LeafCounts::exchange_with_boxes`](super::near::LeafCounts::exchange_with_boxes)).
///
/// # Collective operation
/// An all-gather and an all-gather-v on `comm`, on every rank.
///
/// # Errors
/// [`ExchangeError::Overflow`] on every rank if the gathered values outgrow MPI's counts.
pub(crate) fn gather_all<C: CommunicatorCollectives, T: Equivalence + Copy + Default>(
    comm: &C,
    own: &[T],
) -> Result<Vec<T>, ExchangeError> {
    let mut counts = vec![0i32; comm.size() as usize];
    let len = i32::try_from(own.len()).unwrap_or(i32::MAX);
    comm.all_gather_into(&len, &mut counts[..]);
    // Every rank sees the same counts, so every rank returns the same error.
    let displacements = displacements(&counts)
        .filter(|_| counts.iter().all(|&count| count < i32::MAX))
        .ok_or(ExchangeError::Overflow)?;
    let total = counts.iter().map(|&count| count as usize).sum();
    let mut all = vec![T::default(); total];
    comm.all_gather_varcount_into(
        own,
        &mut PartitionMut::new(&mut all[..], &counts[..], &displacements[..]),
    );
    Ok(all)
}

/// The counts of the ghost keys `ghosts` (key, owner), as (key, count) in the order the
/// owners send them, where each owner answers `owned(key)` for its keys (`None`: the key is
/// not one it can count): the chunk sizes of a ghost communicator, so that no value moves.
/// [`ghost_source_counts`] counts leaves' points; the empty-box rule's
/// [`LeafCounts::exchange_with_boxes`](super::near::LeafCounts::exchange_with_boxes) the
/// points of boxes' subtrees.
///
/// # Collective operation
/// Two all-reduces that agree the outcome, around the build of rlst's ghost communicator.
///
/// # Errors
/// Returned on every rank if, on any rank, `checked` is an error or a rank is asked for a
/// key it cannot count.
pub(crate) fn ghost_key_counts<C: CommunicatorCollectives>(
    comm: &C,
    checked: Result<(), ExchangeError>,
    ghosts: &[(MortonKey, usize)],
    owned: &dyn Fn(MortonKey) -> Option<usize>,
) -> Result<Vec<(MortonKey, usize)>, ExchangeError> {
    agree_valid(comm, checked)?;

    let unheld = Cell::new(None);
    let communicator = GhostCommunicatorBuilder::<MortonKey>::new()
        .add_ghosts(ghosts.iter().copied())
        .chunk_sizes(ChunkSizes::PerIndex(Box::new(|key| {
            owned(key).unwrap_or_else(|| {
                unheld.set(Some(key));
                0
            })
        })))
        .build(comm);
    let layout = match unheld.get() {
        Some(key) => Err(ExchangeError::UnheldKey { key }),
        None => Ok(()),
    };
    agree_valid(comm, layout)?;
    Ok(communicator
        .receive_indices()
        .iter()
        .copied()
        .zip(communicator.receive_chunk_sizes().iter().copied())
        .collect())
}

/// The ghost counts that the chunk sizes `sizes` of the source exchange describe, or
/// `None` if a size is not a multiple of `point_size`.
fn ghost_counts(sizes: &[usize], point_size: usize) -> Option<Vec<usize>> {
    sizes
        .iter()
        .map(|&size| (size % point_size == 0).then_some(size / point_size))
        .collect()
}

/// The boxes of `level` named by a V-row of `level` or a W-row of `level − 1` whose
/// multipoles this rank does not compute ([`Plan::computes`]), ascending, each once, with
/// the rank that computes it ([`Plan::owner`]): the ghosts, and since Phase 5S T5 the
/// `Global` boxes another rank owns.
fn multipole_ghosts(plan: &Plan, level: usize) -> Vec<(u32, usize)> {
    let mut boxes: Vec<u32> = plan.level(level).v().sources().to_vec();
    if level > 0 {
        boxes.extend_from_slice(plan.level(level - 1).w().entries());
    }
    boxes.sort_unstable();
    boxes.dedup();
    boxes
        .into_iter()
        .filter_map(|i| {
            let owner = plan.owner(level, i as usize);
            (owner != plan.rank()).then_some((i, owner))
        })
        .collect()
}

/// The children on `level` of the `Global` boxes this rank owns on `level − 1` (those with
/// an M2M row of the global pass) whose multipoles another rank computes, ascending, with
/// that rank: the ghosts of the reduction of `level` (`docs/design/scale-out.md` §4.2).
fn reduction_ghosts(plan: &Plan, level: usize) -> Vec<(u32, usize)> {
    let mut boxes: Vec<u32> = plan.level(level - 1).m2m_global().sources().to_vec();
    boxes.sort_unstable();
    boxes.dedup();
    boxes
        .into_iter()
        .filter_map(|i| {
            let owner = plan.owner(level, i as usize);
            (owner != plan.rank()).then_some((i, owner))
        })
        .collect()
}

/// Wall times of one non-blocking exchange in an evaluation
/// (`docs/design/distributed-fmm.md` §8.6), read on the calling thread, for reports.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct ExchangeTimes {
    /// From the first post to the completion of the last request, as seen by the `test`
    /// or wait that found it complete.
    pub total: Duration,
    /// Blocked in waits: the communication the work did not hide.
    pub exposed: Duration,
    /// The part of [`exposed`](Self::exposed) in the final wait for the sends, once the
    /// work is done: a send completes when its receiver has taken the message, so this
    /// also holds the time a faster rank waits for a slower neighbour to reach an MPI
    /// call (load imbalance, not transfer).
    pub sends: Duration,
    /// In the `test` calls between the work's calls.
    pub progress: Duration,
}

/// What one exchange moves on this rank per call: the messages of the non-blocking
/// exchange (one per neighbour with values) and the values, sent and received.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Traffic {
    /// Messages sent: neighbours this rank sends values to.
    pub messages_sent: usize,
    /// Messages received: neighbours this rank receives values from.
    pub messages_received: usize,
    /// Values sent, over every neighbour (a chunk sent to two ranks counts twice).
    pub values_sent: usize,
    /// Values received.
    pub values_received: usize,
}

/// The neighbours `ranks`, each with the range of its values in a buffer laid out by
/// `offsets`; the indices of neighbour k are the k-th block of `counts`.
fn neighbour_values<'g>(
    ranks: &'g [i32],
    counts: &'g [i32],
    offsets: &'g [usize],
) -> impl Iterator<Item = (i32, Range<usize>)> + 'g {
    let mut first = 0usize;
    ranks.iter().zip(counts).map(move |(&rank, &count)| {
        let last = first + count as usize;
        let values = offsets[first]..offsets[last];
        first = last;
        (rank, values)
    })
}

/// The out-neighbours of `communicator` with their ranges in the send buffer.
fn sends(
    communicator: &GhostCommunicator<MortonKey>,
) -> impl Iterator<Item = (i32, Range<usize>)> + '_ {
    neighbour_values(
        communicator.out_ranks(),
        communicator.send_counts(),
        communicator.send_offsets(),
    )
}

/// The in-neighbours of `communicator` with their ranges in the receive buffer.
fn receives(
    communicator: &GhostCommunicator<MortonKey>,
) -> impl Iterator<Item = (i32, Range<usize>)> + '_ {
    neighbour_values(
        communicator.in_ranks(),
        communicator.receive_counts(),
        communicator.receive_offsets(),
    )
}

/// The [`Traffic`] of one forward exchange on `communicator`.
fn traffic(communicator: &GhostCommunicator<MortonKey>) -> Traffic {
    Traffic {
        messages_sent: sends(communicator).filter(|(_, v)| !v.is_empty()).count(),
        messages_received: receives(communicator)
            .filter(|(_, v)| !v.is_empty())
            .count(),
        values_sent: communicator.send_buffer_len(),
        values_received: communicator.receive_buffer_len(),
    }
}

/// Exclusive prefix sums of `counts`, or `None` if they overflow `i32`.
fn displacements(counts: &[i32]) -> Option<Vec<i32>> {
    let mut total = 0i32;
    counts
        .iter()
        .map(|&count| {
            let start = total;
            total = total.checked_add(count)?;
            Some(start)
        })
        .collect()
}
