//! The exchange of one level's values, the one per-level exchange of the multipoles, the reduction and the assigned locals.

use mpi::traits::{CommunicatorCollectives, Equivalence};
use rlst::distributed_tools::{ChunkSizes, GhostCommunicator, GhostCommunicatorBuilder};
use tetraleaf_octree::MortonKey;

use std::ops::Range;

use super::{ExchangeError, multipole::SharedBuffers};
use crate::{plan::Plan, store::LevelBuffers};

/// What a [`LevelExchange`] sends, and the order in which its ghosts arrive.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Sends {
    /// The multipoles this rank computes ([`Plan::computes`]), of the [`MultipoleExchange`]
    /// and the [`ReductionExchange`]: the ghosts arrive in box order, in the level's every
    /// box.
    ///
    /// [`MultipoleExchange`]: super::MultipoleExchange
    /// [`ReductionExchange`]: super::ReductionExchange
    Computed,
    /// The locals this rank is the assignee of ([`Plan::global_assignee`]), of the
    /// [`LocalExchange`](super::LocalExchange): the ghosts arrive by assignee, then in box
    /// order, in the level's local window ([`Plan::local_window`]).
    Assigned,
}

/// The exchange of one level's expansions: one level of the [`MultipoleExchange`], of the
/// [`ReductionExchange`] or of the [`LocalExchange`], by what it [`Sends`].
///
/// [`MultipoleExchange`]: super::MultipoleExchange
/// [`ReductionExchange`]: super::ReductionExchange
/// [`LocalExchange`]: super::LocalExchange
pub(super) struct LevelExchange<T> {
    pub(super) communicator: GhostCommunicator<MortonKey>,
    pub(super) level: usize,
    pub(super) nlevels: usize,
    pub(super) size: usize,
    /// What the exchange sends.
    pub(super) sends: Sends,
    /// Whether the level is a zero level (Helmholtz CH2.3e): no ghost, and `forward` makes no
    /// call (every rank knows it).
    pub(super) zero: bool,
    /// The boxes of `level` the buffers it is handed hold: every box, or the local window.
    pub(super) window: Range<usize>,
    pub(super) send_boxes: Vec<u32>,
    /// In the order of the receive buffer: ascending under [`Sends::Computed`], by assignee
    /// then ascending under [`Sends::Assigned`].
    pub(super) receive_boxes: Vec<u32>,
    pub(super) send_buffer: Vec<T>,
    pub(super) receive_buffer: Vec<T>,
    /// The receives of the non-blocking exchange, allocated at its first call.
    pub(super) staging: Vec<T>,
}

impl<T: Equivalence + Copy + Default> LevelExchange<T> {
    /// Build the exchange of `level` for `ghosts` (box index, the rank that sends it),
    /// ascending: one rlst build on `comm`. A key requested from this rank that is not one of
    /// its boxes of `level` that `sends` names, or (under [`Sends::Computed`]) ghosts that do
    /// not arrive in box order, set `layout` to the first error, to be agreed by the caller.
    /// A `zero` level (agreed by the caller, its `ghosts` empty on every rank) exchanges
    /// nothing and its `forward` makes no call.
    pub(super) fn new<C: CommunicatorCollectives>(
        plan: &Plan,
        comm: &C,
        (level, size): (usize, usize),
        ghosts: &[(u32, usize)],
        (sends, zero): (Sends, bool),
        layout: &mut Result<(), ExchangeError>,
    ) -> Self {
        let index = plan.index();
        let keys = index.keys(level);
        let communicator = GhostCommunicatorBuilder::<MortonKey>::new()
            .add_ghosts(ghosts.iter().map(|&(i, owner)| (keys[i as usize], owner)))
            .chunk_sizes(ChunkSizes::Uniform(size))
            .build(comm);

        let sent = |i: u32| match sends {
            Sends::Computed => plan.computes(level, i as usize),
            Sends::Assigned => plan.global_assignee(level, i as usize) == Some(plan.rank()),
        };
        let mut boxes = |keys: &[MortonKey], sending: bool| {
            let mut boxes = Vec::with_capacity(keys.len());
            for &key in keys {
                match index.find(key) {
                    Some((l, i)) if l == level && (!sending || sent(i)) => boxes.push(i),
                    _ if layout.is_ok() => *layout = Err(ExchangeError::UnheldKey { key }),
                    _ => {}
                }
            }
            boxes
        };
        let send_boxes = boxes(communicator.send_indices(), true);
        let receive_boxes = boxes(communicator.receive_indices(), false);
        let in_order = receive_boxes.iter().eq(ghosts.iter().map(|(i, _)| i));
        if sends == Sends::Computed && !in_order && layout.is_ok() {
            *layout = Err(ExchangeError::ReceiveOrder);
        }
        Self {
            send_buffer: vec![T::default(); communicator.send_buffer_len()],
            receive_buffer: vec![T::default(); communicator.receive_buffer_len()],
            staging: Vec::new(),
            communicator,
            level,
            nlevels: index.nlevels(),
            size,
            sends,
            zero,
            window: match sends {
                Sends::Computed => 0..index.len(level),
                Sends::Assigned => plan.local_window(level),
            },
            send_boxes,
            receive_boxes,
        }
    }

    /// Whether `buffers` has the plan's number of levels, and on this level the exchange's
    /// window of boxes and its size.
    pub(super) fn has_layout(&self, buffers: &LevelBuffers<T>) -> bool {
        buffers.nlevels() == self.nlevels
            && buffers.boxes(self.level) == self.window
            && buffers.size(self.level) == self.size
    }

    /// The panic of a buffer without the layout.
    fn refuse(&self) -> ! {
        match self.sends {
            Sends::Computed => panic!("the multipole buffers do not have the exchange layout"),
            Sends::Assigned => panic!("the local buffers do not have the exchange layout"),
        }
    }

    /// Gather the multipoles of the send boxes into `buffer`, laid out as the send buffer.
    pub(super) fn pack_into(&self, multipoles: &LevelBuffers<T>, buffer: &mut [T]) {
        let source = multipoles.level(self.level);
        for (chunk, &i) in buffer.chunks_exact_mut(self.size).zip(&self.send_boxes) {
            chunk.copy_from_slice(source.chunk(i as usize));
        }
    }

    /// Gather the multipoles of the send boxes into the send buffer.
    pub(super) fn pack(&mut self, multipoles: &LevelBuffers<T>) {
        let mut buffer = std::mem::take(&mut self.send_buffer);
        self.pack_into(multipoles, &mut buffer);
        self.send_buffer = buffer;
    }

    /// Write the receive buffer into the slots of the receive boxes.
    pub(super) fn scatter(&self, multipoles: &mut LevelBuffers<T>) {
        self.scatter_from(&self.receive_buffer, multipoles);
    }

    /// Write `received`, laid out as the receive buffer, into the slots of the receive
    /// boxes.
    pub(super) fn scatter_from(&self, received: &[T], multipoles: &mut LevelBuffers<T>) {
        let mut target = multipoles.level_mut(self.level);
        for (chunk, &i) in received.chunks_exact(self.size).zip(&self.receive_boxes) {
            target.chunk_mut(i as usize).copy_from_slice(chunk);
        }
    }

    /// The blocking exchange: pack, one neighbour all-to-all, scatter; in the level's own
    /// buffers, or in `shared`'s (Helmholtz CH8.8). Panics, after taking part, if
    /// `multipoles` does not have the layout. On a zero level, nothing (but the layout's
    /// check): every rank skips it.
    pub(super) fn forward(
        &mut self,
        multipoles: &mut LevelBuffers<T>,
        shared: Option<&mut SharedBuffers<T>>,
    ) {
        let layout = self.has_layout(multipoles);
        if self.zero {
            if !layout {
                self.refuse();
            }
            return;
        }
        let Some(shared) = shared else {
            if layout {
                self.pack(multipoles);
            }
            self.communicator
                .forward_send_values(&self.send_buffer, &mut self.receive_buffer);
            if !layout {
                self.refuse();
            }
            self.scatter(multipoles);
            return;
        };
        let (send, receive) = shared.level(
            self.level,
            self.communicator.send_buffer_len(),
            self.communicator.receive_buffer_len(),
        );
        if layout {
            self.pack_into(multipoles, send);
        }
        self.communicator.forward_send_values(send, receive);
        if !layout {
            self.refuse();
        }
        self.scatter_from(receive, multipoles);
    }

    /// Give up the level's buffers for [`MultipoleBuffers::Shared`](super::MultipoleBuffers::Shared): returns the values of
    /// its scratch (the send buffer) and of its receive buffer.
    pub(super) fn release(&mut self) -> (usize, usize) {
        self.send_buffer = Vec::new();
        self.receive_buffer = Vec::new();
        (
            self.communicator.send_buffer_len(),
            self.communicator.receive_buffer_len(),
        )
    }

    /// The values the level's own buffers hold.
    pub(super) fn held_values(&self) -> usize {
        self.send_buffer.len() + self.receive_buffer.len() + self.staging.len()
    }

    /// Whether box `i` is one this exchange writes (under [`Sends::Computed`], whose receive
    /// boxes ascend).
    pub(super) fn receives(&self, i: u32) -> bool {
        self.receive_boxes.binary_search(&i).is_ok()
    }
}

/// Move the staging buffers of `levels` out, each sized as its receive buffer.
pub(super) fn take_staging<T: Copy + Default>(levels: &mut [LevelExchange<T>]) -> Vec<Vec<T>> {
    levels
        .iter_mut()
        .map(|level| {
            let mut staging = std::mem::take(&mut level.staging);
            staging.resize(level.receive_buffer.len(), T::default());
            staging
        })
        .collect()
}
