//! The exchange of one level's values, the one per-level exchange of the multipoles, the reduction and the assigned locals.

use mpi::traits::{CommunicatorCollectives, Equivalence};
use rlst::distributed_tools::{ChunkSizes, GhostCommunicator, GhostCommunicatorBuilder};
use tetraleaf_octree::MortonKey;

use super::{ExchangeError, multipole::SharedBuffers};
use crate::{plan::Plan, store::LevelBuffers};

/// The exchange of one level's multipoles: one level of the [`MultipoleExchange`] or of
/// the [`ReductionExchange`].
pub(super) struct LevelExchange<T> {
    pub(super) communicator: GhostCommunicator<MortonKey>,
    pub(super) level: usize,
    pub(super) nlevels: usize,
    pub(super) size: usize,
    pub(super) len: usize,
    pub(super) send_boxes: Vec<u32>,
    pub(super) receive_boxes: Vec<u32>,
    pub(super) send_buffer: Vec<T>,
    pub(super) receive_buffer: Vec<T>,
    /// The receives of the non-blocking exchange, allocated at its first call.
    pub(super) staging: Vec<T>,
}

impl<T: Equivalence + Copy + Default> LevelExchange<T> {
    /// Build the exchange of `level` for `ghosts` (box index, owner), ascending: one rlst
    /// build on `comm`. A key requested from this rank that is not one of its boxes of
    /// `level` whose multipole it computes ([`Plan::computes`]), or ghosts that do not
    /// arrive in box order, set `layout` to the first error, to be agreed by the caller.
    pub(super) fn new<C: CommunicatorCollectives>(
        plan: &Plan,
        comm: &C,
        level: usize,
        size: usize,
        ghosts: &[(u32, usize)],
        layout: &mut Result<(), ExchangeError>,
    ) -> Self {
        let index = plan.index();
        let keys = index.keys(level);
        let communicator = GhostCommunicatorBuilder::<MortonKey>::new()
            .add_ghosts(ghosts.iter().map(|&(i, owner)| (keys[i as usize], owner)))
            .chunk_sizes(ChunkSizes::Uniform(size))
            .build(comm);

        let mut send_boxes = Vec::with_capacity(communicator.total_send_count());
        for &key in communicator.send_indices() {
            match index.find(key) {
                Some((l, i)) if l == level && plan.computes(l, i as usize) => send_boxes.push(i),
                _ if layout.is_ok() => *layout = Err(ExchangeError::UnheldKey { key }),
                _ => {}
            }
        }
        let receive_boxes: Vec<u32> = ghosts.iter().map(|&(i, _)| i).collect();
        let in_order = communicator
            .receive_indices()
            .iter()
            .eq(receive_boxes.iter().map(|&i| &keys[i as usize]));
        if !in_order && layout.is_ok() {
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
            len: index.len(level),
            send_boxes,
            receive_boxes,
        }
    }

    /// Whether `multipoles` has the plan's number of levels, and on this level its number
    /// of boxes and this exchange's size.
    pub(super) fn has_layout(&self, multipoles: &LevelBuffers<T>) -> bool {
        multipoles.nlevels() == self.nlevels
            && multipoles.len(self.level) == self.len
            && multipoles.size(self.level) == self.size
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
    /// `multipoles` does not have the layout.
    pub(super) fn forward(
        &mut self,
        multipoles: &mut LevelBuffers<T>,
        shared: Option<&mut SharedBuffers<T>>,
    ) {
        let layout = self.has_layout(multipoles);
        let Some(shared) = shared else {
            if layout {
                self.pack(multipoles);
            }
            self.communicator
                .forward_send_values(&self.send_buffer, &mut self.receive_buffer);
            assert!(
                layout,
                "the multipole buffers do not have the exchange layout"
            );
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
        assert!(
            layout,
            "the multipole buffers do not have the exchange layout"
        );
        self.scatter_from(receive, multipoles);
    }

    /// Give up the level's buffers for [`MultipoleBuffers::Shared`]: returns the values of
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

    /// Whether box `i` is one this exchange writes.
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
