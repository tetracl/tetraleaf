//! The source exchange, [`SourceExchange`].

use std::{cell::Cell, ops::Range};

use mpi::{
    request,
    traits::{CommunicatorCollectives, Equivalence},
};
use rlst::distributed_tools::{ChunkSizes, GhostCommunicator, GhostCommunicatorBuilder};
use tetraleaf_octree::MortonKey;

use super::{
    ExchangeError, ExchangeTimes, Traffic, agree, agree_valid,
    flight::{Flight, InFlight, Posted, SourcesInFlight},
    ghost_counts, owned_chunk_size, source_ghosts, traffic,
};
use crate::{plan::Plan, store::LeafStore};

/// The exchange of source data for the ghost leaves of the U- and X-lists.
///
/// See the [module documentation](super).
pub struct SourceExchange<T> {
    communicator: GhostCommunicator<MortonKey>,
    point_size: usize,
    nlocal: usize,
    /// Counts of every leaf of the numbering: the caller's, then the owners'.
    leaf_counts: Vec<usize>,
    /// Leaf index of every chunk of the send buffer.
    send_leaves: Vec<u32>,
    send_buffer: Vec<T>,
    /// The receives of [`forward_overlapped`](Self::forward_overlapped), allocated at its
    /// first call.
    staging: Vec<T>,
}

impl<T: Equivalence + Copy + Default> SourceExchange<T> {
    /// Build the exchange for the ghost leaves of `plan`, with `local_counts[j]` source
    /// points of `point_size` values on local leaf j.
    ///
    /// # Collective operation
    /// On `comm`, the communicator of the octree of `plan`; see the
    /// [module documentation](super) for the collectives.
    ///
    /// # Errors
    /// Returned on every rank if, on any rank, `local_counts` does not have one entry per
    /// local leaf, `point_size` is zero or differs between ranks, the values overflow, a
    /// rank is asked for a key that is not one of its local leaves, or the ghosts do not
    /// arrive in leaf order.
    pub fn new<C: CommunicatorCollectives>(
        plan: &Plan,
        comm: &C,
        local_counts: &[usize],
        point_size: usize,
    ) -> Result<Self, ExchangeError> {
        let index = plan.index();
        let nlocal = index.leaves().nlocal();
        let local = if local_counts.len() != nlocal {
            Err(ExchangeError::CountsLength {
                expected: nlocal,
                actual: local_counts.len(),
            })
        } else if point_size == 0 {
            Err(ExchangeError::ZeroSize)
        } else if local_counts
            .iter()
            .try_fold(0usize, |total, &count| total.checked_add(count))
            .and_then(|total| total.checked_mul(point_size))
            .is_none()
        {
            Err(ExchangeError::Overflow)
        } else {
            Ok(())
        };
        agree(comm, local, &[point_size])?;

        let ghosts = source_ghosts(index);
        let unheld = Cell::new(None);
        let communicator = GhostCommunicatorBuilder::<MortonKey>::new()
            .add_ghosts(ghosts.iter().copied())
            .chunk_sizes(ChunkSizes::PerIndex(Box::new(|key| {
                owned_chunk_size(index, local_counts, point_size, key).unwrap_or_else(|| {
                    unheld.set(Some(key));
                    0
                })
            })))
            .build(comm);

        let send_leaves: Result<Vec<u32>, ExchangeError> = communicator
            .send_indices()
            .iter()
            .map(|&key| {
                index
                    .find_leaf(key)
                    .filter(|&j| (j as usize) < nlocal)
                    .ok_or(ExchangeError::UnheldKey { key })
            })
            .collect();
        let counts = ghost_counts(communicator.receive_chunk_sizes(), point_size);
        let in_order = communicator
            .receive_indices()
            .iter()
            .eq(ghosts.iter().map(|(key, _)| key));
        let layout = match (unheld.get(), &send_leaves, &counts) {
            (Some(key), _, _) => Err(ExchangeError::UnheldKey { key }),
            (None, Err(error), _) => Err(*error),
            (None, Ok(_), Some(_)) if in_order => Ok(()),
            _ => Err(ExchangeError::ReceiveOrder),
        };
        agree_valid(comm, layout)?;

        let mut leaf_counts = local_counts.to_vec();
        leaf_counts.extend(counts.unwrap());
        Ok(Self {
            send_buffer: vec![T::default(); communicator.send_buffer_len()],
            staging: Vec::new(),
            communicator,
            point_size,
            nlocal,
            leaf_counts,
            send_leaves: send_leaves?,
        })
    }

    /// Return the number of values per source point.
    pub fn point_size(&self) -> usize {
        self.point_size
    }

    /// Return the source counts of every leaf of the numbering: the local counts given
    /// to [`new`](Self::new), then the owners' counts of the ghost leaves.
    pub fn leaf_counts(&self) -> &[usize] {
        &self.leaf_counts
    }

    /// Return the owners' source counts of the ghost leaves, in leaf order.
    pub fn ghost_counts(&self) -> &[usize] {
        &self.leaf_counts[self.nlocal..]
    }

    /// Return the leaf indices of the ghost leaves, the leaves this exchange fills.
    pub fn ghost_leaves(&self) -> Range<usize> {
        self.nlocal..self.leaf_counts.len()
    }

    /// Return a zeroed source store with the layout of this exchange: every leaf of the
    /// numbering, with [`leaf_counts`](Self::leaf_counts).
    pub fn new_store(&self) -> LeafStore<T> {
        LeafStore::new(&self.leaf_counts, self.point_size)
    }

    /// Return the local leaf of every chunk of the send buffer, in send order.
    pub fn send_leaves(&self) -> &[u32] {
        &self.send_leaves
    }

    /// Return the rlst communicator, for its counts and neighbours.
    pub fn communicator(&self) -> &GhostCommunicator<MortonKey> {
        &self.communicator
    }

    /// Return the messages and values of one exchange on this rank.
    pub fn traffic(&self) -> Traffic {
        traffic(&self.communicator)
    }

    /// Whether `sources` has the layout of [`new_store`](Self::new_store).
    fn has_layout(&self, sources: &LeafStore<T>) -> bool {
        sources.point_size() == self.point_size && sources.has_counts(&self.leaf_counts)
    }

    /// Gather the chunks of [`send_leaves`](Self::send_leaves) into the send buffer.
    fn pack(&mut self, sources: &LeafStore<T>) {
        let offsets = self.communicator.send_offsets();
        for (k, &leaf) in self.send_leaves.iter().enumerate() {
            self.send_buffer[offsets[k]..offsets[k + 1]]
                .copy_from_slice(sources.chunk(leaf as usize));
        }
    }

    /// Send the local chunks that other ranks hold as ghosts, and receive the ghost
    /// chunks straight into the ghost tail of `sources`.
    ///
    /// This is a neighbourhood collective: every rank must call it.
    ///
    /// # Panics
    ///
    /// Panics, after taking part in the exchange, if `sources` does not have the layout
    /// of [`new_store`](Self::new_store).
    pub fn forward(&mut self, sources: &mut LeafStore<T>) {
        let layout = self.has_layout(sources);
        if layout {
            self.pack(sources);
            let mut tail = sources.range_mut(self.ghost_leaves());
            self.communicator
                .forward_send_values(&self.send_buffer, tail.as_mut_slice());
        } else {
            let mut scratch = vec![T::default(); self.communicator.receive_buffer_len()];
            self.communicator
                .forward_send_values(&self.send_buffer, &mut scratch);
        }
        assert!(layout, "the source store does not have the exchange layout");
    }

    /// [`forward`](Self::forward) without blocking: pack the send buffer from `sources`,
    /// post the exchange, run `work` while the messages travel, wait, and write the ghost
    /// chunks into the ghost tail of `sources`, bit for bit as `forward` does (see
    /// [Non-blocking exchanges](super#non-blocking-exchanges)).
    ///
    /// `work` gets `sources` to read, with the ghost tail as it was before the call, and
    /// the exchange in flight, on which it calls [`test`](SourcesInFlight::test) between
    /// its own calls so that MPI progresses the messages. It must not call MPI on the
    /// plan's communicator in a way that waits for another rank's part of this exchange.
    /// Returns its result and the [`ExchangeTimes`].
    ///
    /// Every rank must call it, as [`forward`](Self::forward) (no collective: one
    /// point-to-point receive and send per neighbour with values).
    ///
    /// # Panics
    ///
    /// Panics, after the exchange has completed, if `sources` does not have the layout of
    /// [`new_store`](Self::new_store); the rank sends what its send buffer held before.
    pub fn forward_overlapped<R>(
        &mut self,
        sources: &mut LeafStore<T>,
        work: impl FnOnce(&LeafStore<T>, &mut SourcesInFlight<'_, T>) -> R,
    ) -> (R, ExchangeTimes) {
        let layout = self.has_layout(sources);
        if layout {
            self.pack(sources);
        }
        let mut staging = std::mem::take(&mut self.staging);
        staging.resize(self.communicator.receive_buffer_len(), T::default());
        let ghosts = self.ghost_leaves();
        let (result, times) = request::scope(|scope| {
            let mut flight = Flight::new(scope, 1);
            flight.groups.push(Posted::new(
                scope,
                &self.communicator,
                &self.send_buffer,
                &mut staging,
            ));
            let result = work(
                sources,
                &mut SourcesInFlight {
                    flight: &mut flight,
                },
            );
            if layout {
                let mut tail = sources.range_mut(ghosts);
                flight.receive(0, tail.as_mut_slice());
            } else {
                let mut scratch = vec![T::default(); self.communicator.receive_buffer_len()];
                flight.receive(0, &mut scratch);
            }
            (result, flight.finish())
        });
        self.staging = staging;
        assert!(layout, "the source store does not have the exchange layout");
        (result, times)
    }
}
