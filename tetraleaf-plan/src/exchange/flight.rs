//! The non-blocking exchanges' requests and the handles their work sees ([Non-blocking exchanges](super#non-blocking-exchanges)).

use std::time::{Duration, Instant};

use mpi::{
    request::{LocalScope, Request},
    traits::{Communicator, Destination, Equivalence, Source},
};
use rlst::distributed_tools::GhostCommunicator;
use tetraleaf_octree::MortonKey;

use super::{
    ExchangeTimes, multipole::MultipoleExchange, receives, reduction::ReductionExchange, sends,
};
use crate::store::LevelBuffers;

/// A request of a non-blocking exchange, registered with the scope of its stage.
pub(super) type Pending<'a, 's, T> = Request<'a, [T], &'s LocalScope<'a>>;

/// One message of a non-blocking exchange.
pub(super) enum Message<'a, 's, T> {
    /// A send in flight.
    Sending(Pending<'a, 's, T>),
    /// A receive in flight, with the offset of its values in the receive buffer.
    Receiving(usize, Pending<'a, 's, T>),
    /// A completed receive whose values are not yet copied out.
    Received(usize, &'a [T]),
    /// Completed, and copied out if a receive.
    Done,
}

/// The messages of one forward exchange (the sources, or one level of multipoles),
/// posted in one scope: a receive and a send per neighbour with values.
pub(super) struct Posted<'a, 's, T> {
    pub(super) messages: Vec<Message<'a, 's, T>>,
    /// Messages not yet complete.
    pub(super) pending: usize,
}

impl<'a, 's, T: Equivalence + Copy> Posted<'a, 's, T> {
    /// Post the receives of `communicator` into `receive` and then its sends from `send`,
    /// both laid out as its buffers, skipping the neighbours without values.
    pub(super) fn new(
        scope: &'s LocalScope<'a>,
        communicator: &GhostCommunicator<MortonKey>,
        send: &'a [T],
        receive: &'a mut [T],
    ) -> Self {
        let mut posted = Self::receive(scope, communicator, receive);
        posted.send(scope, communicator, send);
        posted
    }

    /// Post the receives of `communicator` into `receive`, laid out as its receive
    /// buffer, skipping the neighbours without values; the sends follow with
    /// [`send`](Self::send).
    pub(super) fn receive(
        scope: &'s LocalScope<'a>,
        communicator: &GhostCommunicator<MortonKey>,
        receive: &'a mut [T],
    ) -> Self {
        let comm = communicator.forward_comm();
        let mut messages =
            Vec::with_capacity(communicator.in_ranks().len() + communicator.out_ranks().len());
        let mut rest = receive;
        for (rank, values) in receives(communicator) {
            debug_assert_ne!(rank, comm.rank(), "a rank holds no ghost of its own");
            let (piece, tail) = std::mem::take(&mut rest).split_at_mut(values.len());
            rest = tail;
            if !piece.is_empty() {
                let request = comm
                    .process_at_rank(rank)
                    .immediate_receive_into(scope, piece);
                messages.push(Message::Receiving(values.start, request));
            }
        }
        Self {
            pending: messages.len(),
            messages,
        }
    }

    /// Post the sends of `communicator` from `send`, laid out as its send buffer,
    /// skipping the neighbours without values.
    pub(super) fn send(
        &mut self,
        scope: &'s LocalScope<'a>,
        communicator: &GhostCommunicator<MortonKey>,
        send: &'a [T],
    ) {
        let comm = communicator.forward_comm();
        for (rank, values) in sends(communicator) {
            if !values.is_empty() {
                let request = comm
                    .process_at_rank(rank)
                    .immediate_send(scope, &send[values]);
                self.messages.push(Message::Sending(request));
                self.pending += 1;
            }
        }
    }

    /// One `MPI_Test` per message in flight.
    pub(super) fn test(&mut self) {
        for message in &mut self.messages {
            *message = match std::mem::replace(message, Message::Done) {
                Message::Sending(request) => match request.test() {
                    Ok(_) => {
                        self.pending -= 1;
                        Message::Done
                    }
                    Err(request) => Message::Sending(request),
                },
                Message::Receiving(offset, request) => match request.test_with_data() {
                    Ok((_, values)) => {
                        self.pending -= 1;
                        Message::Received(offset, values)
                    }
                    Err(request) => Message::Receiving(offset, request),
                },
                other => other,
            };
        }
    }

    /// Wait for every receive.
    pub(super) fn wait_receives(&mut self) {
        for message in &mut self.messages {
            if matches!(message, Message::Receiving(..)) {
                let Message::Receiving(offset, request) = std::mem::replace(message, Message::Done)
                else {
                    unreachable!()
                };
                *message = Message::Received(offset, request.wait_for_data());
                self.pending -= 1;
            }
        }
    }

    /// Copy the values received, and not yet copied, into `into`, laid out as the receive
    /// buffer.
    pub(super) fn copy_received(&mut self, into: &mut [T]) {
        for message in &mut self.messages {
            if let Message::Received(offset, values) = *message {
                into[offset..offset + values.len()].copy_from_slice(values);
                *message = Message::Done;
            }
        }
    }

    /// Wait for every send.
    pub(super) fn wait_sends(&mut self) {
        for message in &mut self.messages {
            if matches!(message, Message::Sending(_)) {
                let Message::Sending(request) = std::mem::replace(message, Message::Done) else {
                    unreachable!()
                };
                request.wait_without_status();
                self.pending -= 1;
            }
        }
    }
}

/// The posted exchanges of one non-blocking call, with their times.
pub(super) struct Flight<'a, 's, T> {
    pub(super) scope: &'s LocalScope<'a>,
    /// One per exchange: the sources, every level of multipoles, or every level of the
    /// reduction.
    pub(super) groups: Vec<Posted<'a, 's, T>>,
    /// The send buffers of the groups whose sends are posted later, by
    /// [`InFlight::send`] (the reduction); `None` once posted, or for a group posted
    /// whole.
    pub(super) unsent: Vec<Option<&'a mut [T]>>,
    /// When posting began.
    pub(super) posted: Instant,
    /// When the last message was seen complete.
    pub(super) completed: Option<Instant>,
    pub(super) times: ExchangeTimes,
}

impl<'a, 's, T: Equivalence + Copy> Flight<'a, 's, T> {
    pub(super) fn new(scope: &'s LocalScope<'a>, groups: usize) -> Self {
        Self {
            scope,
            groups: Vec::with_capacity(groups),
            unsent: Vec::new(),
            posted: Instant::now(),
            completed: None,
            times: ExchangeTimes::default(),
        }
    }

    /// Record `now` as the completion if no message is left in flight or to be posted.
    pub(super) fn note(&mut self, now: Instant) {
        if self.completed.is_none()
            && self.unsent.iter().all(Option::is_none)
            && self.groups.iter().all(|g| g.pending == 0)
        {
            self.completed = Some(now);
        }
    }

    /// Wait for every send, and return the times.
    pub(super) fn finish(&mut self) -> ExchangeTimes {
        let start = Instant::now();
        for group in &mut self.groups {
            group.wait_sends();
        }
        let end = Instant::now();
        self.times.exposed += end - start;
        self.times.sends = end - start;
        self.note(end);
        debug_assert!(self.groups.iter().all(|g| g.pending == 0));
        self.times.total = self.completed.unwrap_or(end) - self.posted;
        self.times
    }
}

/// A [`Flight`] as the work of a non-blocking call sees it, without the lifetimes of its
/// scope.
pub(super) trait InFlight<T> {
    /// One pass of `MPI_Test` over every message in flight.
    fn test(&mut self);
    /// Wait for the receives of `group` and copy them into `into`; returns the time
    /// blocked in the wait (the copy not included).
    fn receive(&mut self, group: usize, into: &mut [T]) -> Duration;
    /// Fill the send buffer of `group` with `pack` and post its sends on
    /// `communicator`; returns whether they were still to be posted (else nothing
    /// happens).
    fn send(
        &mut self,
        group: usize,
        communicator: &GhostCommunicator<MortonKey>,
        pack: &mut dyn FnMut(&mut [T]),
    ) -> bool;
    /// The times so far.
    fn times(&self) -> ExchangeTimes;
}

impl<T: Equivalence + Copy> InFlight<T> for Flight<'_, '_, T> {
    fn test(&mut self) {
        if self.completed.is_some() {
            return;
        }
        let start = Instant::now();
        for group in &mut self.groups {
            group.test();
        }
        let end = Instant::now();
        self.times.progress += end - start;
        self.note(end);
    }

    fn receive(&mut self, group: usize, into: &mut [T]) -> Duration {
        let start = Instant::now();
        self.groups[group].wait_receives();
        let end = Instant::now();
        self.times.exposed += end - start;
        self.note(end);
        self.groups[group].copy_received(into);
        end - start
    }

    fn send(
        &mut self,
        group: usize,
        communicator: &GhostCommunicator<MortonKey>,
        pack: &mut dyn FnMut(&mut [T]),
    ) -> bool {
        let Some(buffer) = self.unsent.get_mut(group).and_then(Option::take) else {
            return false;
        };
        pack(buffer);
        self.groups[group].send(self.scope, communicator, buffer);
        true
    }

    fn times(&self) -> ExchangeTimes {
        self.times
    }
}

/// A source exchange in flight, as the work of
/// [`SourceExchange::forward_overlapped`](super::SourceExchange::forward_overlapped) sees it.
pub struct SourcesInFlight<'f, T> {
    pub(super) flight: &'f mut (dyn InFlight<T> + 'f),
}

impl<T> SourcesInFlight<'_, T> {
    /// Let MPI progress the exchange: one `MPI_Test` per message in flight, on the
    /// calling thread. Call it between the work's own calls.
    pub fn test(&mut self) {
        self.flight.test();
    }

    /// The times of the exchange so far ([`ExchangeTimes::total`] is set at the end).
    pub fn times(&self) -> ExchangeTimes {
        self.flight.times()
    }
}

/// A multipole exchange in flight, as the work of
/// [`MultipoleExchange::forward_all_overlapped`] sees it.
pub struct MultipolesInFlight<'f, T> {
    pub(super) exchange: &'f mut MultipoleExchange<T>,
    pub(super) flight: &'f mut (dyn InFlight<T> + 'f),
    /// The levels whose ghost slots [`wait`](Self::wait) wrote.
    pub(super) written: Vec<bool>,
    /// Whether every store handed to [`wait`](Self::wait) had the exchange's layout.
    pub(super) layout: bool,
}

impl<T: Equivalence + Copy + Default> MultipolesInFlight<'_, T> {
    /// Let MPI progress the exchange of every level: one `MPI_Test` per message in
    /// flight, on the calling thread. Call it between the work's own calls.
    pub fn test(&mut self) {
        self.flight.test();
    }

    /// Wait for the multipoles of `level`, write them into
    /// [`receive_buffer`](MultipoleExchange::receive_buffer)`(level)` and into their
    /// slots of `multipoles`, as [`MultipoleExchange::forward`] does. Returns the time
    /// blocked. A second call for a level writes the slots again, with the same values.
    ///
    /// A store without the exchange's layout is not written; the exchange then panics at
    /// the end of [`MultipoleExchange::forward_all_overlapped`], once nothing is in
    /// flight.
    pub fn wait(&mut self, level: usize, multipoles: &mut LevelBuffers<T>) -> Duration {
        let exposed = self
            .flight
            .receive(level, self.exchange.receive_buffer_mut(level));
        if self.exchange.has_layout(level, multipoles) {
            self.exchange.scatter(level, multipoles);
        } else {
            self.layout = false;
        }
        self.written[level] = true;
        exposed
    }

    /// Return the exchange, for its index lists and the receive buffers of the levels
    /// waited for.
    pub fn exchange(&self) -> &MultipoleExchange<T> {
        self.exchange
    }

    /// The times of the exchange so far ([`ExchangeTimes::total`] is set at the end).
    pub fn times(&self) -> ExchangeTimes {
        self.flight.times()
    }
}

/// An upward reduction in flight, as the work of
/// [`ReductionExchange::forward_all_overlapped`] sees it: every level's receives posted,
/// each level's sends posted by [`send`](Self::send).
pub struct ReductionInFlight<'f, T> {
    pub(super) exchange: &'f mut ReductionExchange<T>,
    pub(super) flight: &'f mut (dyn InFlight<T> + 'f),
    /// The levels whose sends [`send`](Self::send) posted, by position.
    pub(super) sent: Vec<bool>,
    /// The levels whose ghost slots [`wait`](Self::wait) wrote, by position.
    pub(super) written: Vec<bool>,
    /// Whether every store handed to `send` and `wait` had the exchange's layout, and no
    /// level was sent twice.
    pub(super) valid: bool,
}

impl<T: Equivalence + Copy + Default> ReductionInFlight<'_, T> {
    /// Let MPI progress the messages in flight: one `MPI_Test` per message, on the
    /// calling thread. Call it between the work's own calls.
    pub fn test(&mut self) {
        self.flight.test();
    }

    /// Pack the multipoles of [`send_boxes`](ReductionExchange::send_boxes)`(level)` from
    /// `multipoles`, which must be final, and post their sends. Once per level, before
    /// any rank waits for the level: every rank sends level l before it waits for
    /// level l.
    ///
    /// A store without the exchange's layout sends default values; a second call for a
    /// level sends nothing. The exchange then panics at the end of
    /// [`ReductionExchange::forward_all_overlapped`], once nothing is in flight.
    pub fn send(&mut self, level: usize, multipoles: &LevelBuffers<T>) {
        let k = self.exchange.position(level);
        let exchange = &self.exchange.levels[k];
        let layout = exchange.has_layout(multipoles);
        let posted = self.flight.send(k, &exchange.communicator, &mut |buffer| {
            if layout {
                exchange.pack_into(multipoles, buffer);
            }
        });
        self.valid &= layout && posted;
        self.sent[k] = true;
    }

    /// Wait for the multipoles of `level`, write them into
    /// [`receive_buffer`](ReductionExchange::receive_buffer)`(level)` and into their
    /// slots of `multipoles`, as [`ReductionExchange::forward`] does. Returns the time
    /// blocked. A store without the exchange's layout is not written (see
    /// [`send`](Self::send)).
    pub fn wait(&mut self, level: usize, multipoles: &mut LevelBuffers<T>) -> Duration {
        let k = self.exchange.position(level);
        let exchange = &mut self.exchange.levels[k];
        let exposed = self.flight.receive(k, &mut exchange.receive_buffer);
        if exchange.has_layout(multipoles) {
            exchange.scatter(multipoles);
        } else {
            self.valid = false;
        }
        self.written[k] = true;
        exposed
    }

    /// Return the exchange, for its index lists and the receive buffers of the levels
    /// waited for.
    pub fn exchange(&self) -> &ReductionExchange<T> {
        self.exchange
    }

    /// The times of the reduction so far ([`ExchangeTimes::total`] is set at the end).
    pub fn times(&self) -> ExchangeTimes {
        self.flight.times()
    }
}
