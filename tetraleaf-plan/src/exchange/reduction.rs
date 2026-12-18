//! The upward reduction, [`ReductionExchange`].

use std::ops::Range;

use mpi::{
    request,
    traits::{CommunicatorCollectives, Equivalence},
};
use rlst::distributed_tools::GhostCommunicator;
use tetraleaf_octree::MortonKey;

use super::{
    ExchangeError, ExchangeTimes, Traffic, agree, agree_valid,
    flight::{Flight, InFlight, Posted, ReductionInFlight},
    level::{LevelExchange, Sends, take_staging},
    level_sizes, reduction_ghosts, traffic,
};
use crate::{plan::Plan, store::LevelBuffers};

/// The upward reduction of the owned top tree (`docs/design/scale-out.md` §4.2): per
/// level l of [`Plan::reduction_levels`], the multipoles of level l that the owners of
/// their parents need, from the ranks that compute them.
///
/// On the owner of a `Global` box (the box with an M2M row of the global pass,
/// [Owners](crate::plan#owners)), the children whose multipoles other ranks compute are
/// the ghosts of the reduction of their level, from those ranks: other ranks' blocks
/// and the `Global` boxes they own. The owner then forms the box's multipole with the
/// ordinary global-pass M2M from its eight exact children, by octant, as one rank does
/// ([`Evaluator`](crate::evaluator::Evaluator), "Global coarse levels"). A child arrives
/// as a copy, never as a partial sum. Levels are sent deepest first: the multipoles a
/// level sends are final once the level below it has been received and its owned M2M
/// formed.
///
/// See the [module documentation](super) for the layout and the collectives. The methods
/// that take a level panic if it is not one of [`levels`](Self::levels), but
/// [`receives`](Self::receives).
pub struct ReductionExchange<T> {
    /// The first reduction level, 1.
    first: usize,
    /// The levels `first..first + levels.len()`.
    pub(super) levels: Vec<LevelExchange<T>>,
    /// The zero levels 0..n ([`with_zero_levels`](Self::with_zero_levels)).
    zero_levels: usize,
}

impl<T: Equivalence + Copy + Default> ReductionExchange<T> {
    /// Build the reduction of `plan`'s owned `Global` boxes, with `sizes[l]` values per
    /// multipole of level l.
    ///
    /// # Collective operation
    /// On `comm`, the communicator of the octree of `plan`; see the
    /// [module documentation](super) for the collectives.
    ///
    /// # Errors
    /// Returned on every rank if, on any rank, `sizes` does not have one positive entry
    /// per level, the sizes differ between ranks, a rank is asked for a key whose
    /// multipole it does not compute, or the ghosts do not arrive in box order.
    pub fn new<C: CommunicatorCollectives>(
        plan: &Plan,
        comm: &C,
        sizes: &[usize],
    ) -> Result<Self, ExchangeError> {
        Self::with_zero_levels(plan, comm, sizes, 0)
    }

    /// [`new`](Self::new) with the levels 0..`zero_levels` zero levels (Helmholtz CH2.3e;
    /// [Zero levels](super#zero-levels)): their multipoles are zero on every rank, so the
    /// reduction moves none of them, and the replicated top and the multipole exchange built
    /// from it ([`zero_levels`](Self::zero_levels)) none either. `zero_levels` is taken at
    /// most the plan's level count; 0 is [`new`](Self::new).
    ///
    /// # Collective operation
    /// As [`new`](Self::new); `zero_levels` is agreed with the sizes.
    ///
    /// # Errors
    /// As [`new`](Self::new), and [`ExchangeError::SizesDisagree`] on every rank if the ranks
    /// pass different zero levels.
    pub fn with_zero_levels<C: CommunicatorCollectives>(
        plan: &Plan,
        comm: &C,
        sizes: &[usize],
        zero_levels: usize,
    ) -> Result<Self, ExchangeError> {
        let nlevels = plan.nlevels();
        let zero_levels = zero_levels.min(nlevels);
        let (local, mut agreed) = level_sizes(sizes, nlevels);
        agreed.push(zero_levels);
        agree(comm, local, &agreed)?;
        let sizes = &agreed[..nlevels];

        let levels = plan.reduction_levels();
        let mut layout = Ok(());
        let exchanges = levels
            .clone()
            .map(|level| {
                let zero = level < zero_levels;
                let ghosts = if zero {
                    Vec::new()
                } else {
                    reduction_ghosts(plan, level)
                };
                LevelExchange::new(
                    plan,
                    comm,
                    (level, sizes[level]),
                    &ghosts,
                    (Sends::Computed, zero),
                    &mut layout,
                )
            })
            .collect();
        agree_valid(comm, layout)?;
        Ok(Self {
            first: levels.start,
            levels: exchanges,
            zero_levels,
        })
    }

    /// Return the levels of the reduction, [`Plan::reduction_levels`]: level l sends the
    /// multipoles of level l. Deepest first in an evaluation.
    pub fn levels(&self) -> Range<usize> {
        self.first..self.first + self.levels.len()
    }

    /// Return the zero levels n: the levels 0..n whose multipoles no exchange built from
    /// this reduction moves ([`with_zero_levels`](Self::with_zero_levels); 0 under
    /// [`new`](Self::new)), the same on every rank.
    pub fn zero_levels(&self) -> usize {
        self.zero_levels
    }

    /// The position of `level` in `levels`.
    pub(super) fn position(&self, level: usize) -> usize {
        assert!(
            self.levels().contains(&level),
            "level {level} is not a level of the reduction {:?}",
            self.levels()
        );
        level - self.first
    }

    /// Return the number of values per multipole of `level`.
    pub fn size(&self, level: usize) -> usize {
        self.levels[self.position(level)].size
    }

    /// Return the box index on `level` of every chunk of the send buffer of `level`, in
    /// send order: this rank's boxes whose parents another rank owns. A box goes to one
    /// rank, its parent's owner.
    pub fn send_boxes(&self, level: usize) -> &[u32] {
        &self.levels[self.position(level)].send_boxes
    }

    /// Return the box index on `level` of every chunk of the receive buffer of `level`,
    /// strictly ascending: the children of this rank's owned `Global` boxes that other
    /// ranks compute.
    pub fn receive_boxes(&self, level: usize) -> &[u32] {
        &self.levels[self.position(level)].receive_boxes
    }

    /// Whether box `i` of `level` is one the reduction writes.
    pub fn receives(&self, level: usize, i: u32) -> bool {
        self.levels().contains(&level) && self.levels[level - self.first].receives(i)
    }

    /// Return the receive buffer of `level`, as of the last reduction.
    pub fn receive_buffer(&self, level: usize) -> &[T] {
        &self.levels[self.position(level)].receive_buffer
    }

    /// Return the rlst communicator of `level`, for its counts and neighbours.
    pub fn communicator(&self, level: usize) -> &GhostCommunicator<MortonKey> {
        &self.levels[self.position(level)].communicator
    }

    /// Return the messages and values of the reduction of `level` on this rank.
    pub fn traffic(&self, level: usize) -> Traffic {
        traffic(&self.levels[self.position(level)].communicator)
    }

    /// Send this rank's multipoles of `level` to the owners of their parents, and write
    /// the received children into their slots of `multipoles`. The sent multipoles must
    /// be final: every level below `level` reduced and its owned M2M formed.
    ///
    /// This is a neighbourhood collective: every rank must call it for the same levels in
    /// the same order, deepest first.
    ///
    /// # Panics
    ///
    /// Panics, after taking part in the exchange, if `multipoles` does not have the
    /// plan's number of levels and boxes and this exchange's sizes.
    pub fn forward(&mut self, level: usize, multipoles: &mut LevelBuffers<T>) {
        let k = self.position(level);
        self.levels[k].forward(multipoles, None);
    }

    /// The reduction without blocking: post the receives of every level, and run `work`,
    /// which posts each level's sends with [`ReductionInFlight::send`] once that level is
    /// final and waits for it with [`ReductionInFlight::wait`] (see
    /// [Non-blocking exchanges](super#non-blocking-exchanges)). Bit for bit what
    /// [`forward`](Self::forward) of every level writes.
    ///
    /// Every rank must post level l's sends before it waits for level l, so that no rank
    /// waits for a send another rank has not yet posted; the evaluator sends and waits
    /// level by level, deepest first, on every rank. `work` calls
    /// [`test`](ReductionInFlight::test) between its own calls so that MPI progresses the
    /// messages; it must not call MPI on the plan's communicator in a way that waits for
    /// another rank's part of this exchange. When `work` returns, every level it did not
    /// send is sent from `multipoles`, every level it did not wait for reaches the
    /// receive buffers only, and every send is waited for. Returns its result and the
    /// [`ExchangeTimes`].
    ///
    /// Every rank must call it (no collective: one point-to-point receive and send per
    /// level and neighbour with values).
    ///
    /// # Panics
    ///
    /// Panics, after the exchange has completed, if `work` did not send and wait for every
    /// level once, or if a store passed here, to `send` or to `wait` does not have the
    /// plan's number of levels and boxes and this exchange's sizes.
    pub fn forward_all_overlapped<R>(
        &mut self,
        multipoles: &mut LevelBuffers<T>,
        work: impl FnOnce(&mut ReductionInFlight<'_, T>, &mut LevelBuffers<T>) -> R,
    ) -> (R, ExchangeTimes) {
        let n = self.levels.len();
        let layout = self.levels.iter().all(|level| level.has_layout(multipoles));
        let mut sends: Vec<Vec<T>> = self
            .levels
            .iter_mut()
            .map(|level| std::mem::take(&mut level.send_buffer))
            .collect();
        let mut staging = take_staging(&mut self.levels);
        let (result, times, complete) = request::scope(|scope| {
            let mut flight = Flight::new(scope, n);
            for (level, receive) in self.levels.iter().zip(&mut staging) {
                flight
                    .groups
                    .push(Posted::receive(scope, &level.communicator, receive));
            }
            flight.unsent = sends
                .iter_mut()
                .map(|send| Some(send.as_mut_slice()))
                .collect();
            let mut in_flight = ReductionInFlight {
                exchange: &mut *self,
                flight: &mut flight,
                sent: vec![false; n],
                written: vec![false; n],
                valid: layout,
            };
            let result = work(&mut in_flight, multipoles);
            let ReductionInFlight {
                sent,
                written,
                valid,
                ..
            } = in_flight;
            // What the work did not send goes now; what it did not wait for reaches the
            // receive buffers only.
            let layout = valid && self.levels.iter().all(|l| l.has_layout(multipoles));
            for (k, level) in self.levels.iter().enumerate().filter(|&(k, _)| !sent[k]) {
                flight.send(k, &level.communicator, &mut |buffer| {
                    if layout {
                        level.pack_into(multipoles, buffer);
                    }
                });
            }
            for (k, _) in written.iter().enumerate().filter(|(_, w)| !**w) {
                flight.receive(k, &mut self.levels[k].receive_buffer);
            }
            let complete = valid && sent.iter().all(|&s| s) && written.iter().all(|&w| w);
            (result, flight.finish(), complete)
        });
        for ((level, send), staging) in self.levels.iter_mut().zip(sends).zip(staging) {
            level.send_buffer = send;
            level.staging = staging;
        }
        assert!(
            complete,
            "every level of the reduction must be sent and waited for once, with buffers \
             of the exchange layout"
        );
        (result, times)
    }
}
