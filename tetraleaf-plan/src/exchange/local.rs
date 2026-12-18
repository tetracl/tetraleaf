//! The copies of the assigned `Global` locals, [`LocalExchange`].

use std::ops::Range;

use mpi::traits::{CommunicatorCollectives, Equivalence};
use rlst::distributed_tools::{ChunkSizes, GhostCommunicator, GhostCommunicatorBuilder};
use tetraleaf_octree::MortonKey;

use super::{ExchangeError, Traffic, agree, agree_valid, level_sizes, traffic};
use crate::{plan::Plan, store::LevelBuffers};

/// The copies of the assigned `Global` locals (Helmholtz CH8.6a; the
/// [`global`](crate::global) module): per level l of [`Plan::global_local_levels`], the locals
/// of level l that this rank's L2L rows of level l + 1 read and another rank forms, from that
/// rank, the box's assignee ([`Plan::global_assignee`]).
///
/// The assignee forms a `Global` box's local with the box's every row, and the other sharers
/// whose children read it receive a copy, never a partial sum, so every local has the
/// one-rank bits. A level's copies are final once its downward calls have run, so the
/// evaluator exchanges level l between the downward calls of levels l and l + 1. Without the
/// rule the exchange has no level and its build no collective.
///
/// The methods that take a level panic if it is not one of [`levels`](Self::levels).
pub struct LocalExchange<T> {
    /// The first level, 2.
    first: usize,
    /// The levels `first..first + levels.len()`.
    levels: Vec<LocalLevel<T>>,
}

/// The copies of one level's assigned `Global` locals ([`LocalExchange`]).
struct LocalLevel<T> {
    communicator: GhostCommunicator<MortonKey>,
    level: usize,
    size: usize,
    send_boxes: Vec<u32>,
    /// In the order of the receive buffer (by assignee, then box order).
    receive_boxes: Vec<u32>,
    send_buffer: Vec<T>,
    receive_buffer: Vec<T>,
}

/// The ghosts of the local exchange of `level`: the parents that this rank's L2L rows of
/// `level + 1` name whose locals another rank forms, ascending, with that rank.
fn local_ghosts(plan: &Plan, level: usize) -> Vec<(u32, usize)> {
    let mut boxes: Vec<u32> = plan.level(level + 1).l2l().sources().to_vec();
    boxes.sort_unstable();
    boxes.dedup();
    boxes
        .into_iter()
        .filter_map(|i| {
            let assignee = plan.global_assignee(level, i as usize)?;
            (assignee != plan.rank()).then_some((i, assignee))
        })
        .collect()
}

impl<T: Equivalence + Copy + Default> LocalLevel<T> {
    /// Build the copies of `level` for `ghosts` (box index, assignee): one rlst build on
    /// `comm`. A key requested from this rank whose local it does not form sets `layout` to
    /// the first error, to be agreed by the caller.
    fn new<C: CommunicatorCollectives>(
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
        let mut boxes = |keys: &[MortonKey], sent: bool| {
            let mut boxes = Vec::with_capacity(keys.len());
            for &key in keys {
                match index.find(key) {
                    Some((l, i))
                        if l == level
                            && (!sent
                                || plan.global_assignee(l, i as usize) == Some(plan.rank())) =>
                    {
                        boxes.push(i);
                    }
                    _ if layout.is_ok() => *layout = Err(ExchangeError::UnheldKey { key }),
                    _ => {}
                }
            }
            boxes
        };
        let send_boxes = boxes(communicator.send_indices(), true);
        let receive_boxes = boxes(communicator.receive_indices(), false);
        Self {
            send_buffer: vec![T::default(); communicator.send_buffer_len()],
            receive_buffer: vec![T::default(); communicator.receive_buffer_len()],
            communicator,
            level,
            size,
            send_boxes,
            receive_boxes,
        }
    }

    /// The blocking exchange: pack the send boxes' locals, one neighbour all-to-all, write
    /// the received ones into their slots. Panics, after taking part, if `locals` does not
    /// hold this exchange's boxes with its size.
    fn forward(&mut self, locals: &mut LevelBuffers<T>) {
        let window = locals.boxes(self.level);
        let layout = locals.size(self.level) == self.size
            && self
                .send_boxes
                .iter()
                .chain(&self.receive_boxes)
                .all(|&i| window.contains(&(i as usize)));
        if layout {
            for (chunk, &i) in self
                .send_buffer
                .chunks_exact_mut(self.size)
                .zip(&self.send_boxes)
            {
                chunk.copy_from_slice(locals.chunk(self.level, i as usize));
            }
        }
        self.communicator
            .forward_send_values(&self.send_buffer, &mut self.receive_buffer);
        assert!(layout, "the local buffers do not have the exchange layout");
        for (chunk, &i) in self
            .receive_buffer
            .chunks_exact(self.size)
            .zip(&self.receive_boxes)
        {
            locals
                .chunk_mut(self.level, i as usize)
                .copy_from_slice(chunk);
        }
    }
}

impl<T: Equivalence + Copy + Default> LocalExchange<T> {
    /// Build the copies of `plan`'s assigned `Global` locals, with `sizes[l]` values per local
    /// of level l.
    ///
    /// # Collective operation
    /// On `comm`, the communicator of the octree of `plan`, only under
    /// [`PlanRules::global_locals`](crate::plan::PlanRules::global_locals) with levels to
    /// exchange (the same on every rank): an all-reduce (validity, sizes agreed), one rlst
    /// build per level of [`Plan::global_local_levels`], ascending, and an all-reduce
    /// (layout). Without levels, none.
    ///
    /// # Errors
    /// Returned on every rank if, on any rank, `sizes` does not have one positive entry per
    /// level, the sizes differ between ranks, or a rank is asked for a local it does not
    /// form.
    pub fn new<C: CommunicatorCollectives>(
        plan: &Plan,
        comm: &C,
        sizes: &[usize],
    ) -> Result<Self, ExchangeError> {
        let levels = plan.global_local_levels();
        if levels.is_empty() {
            return Ok(Self {
                first: levels.start,
                levels: Vec::new(),
            });
        }
        let (local, sizes) = level_sizes(sizes, plan.nlevels());
        agree(comm, local, &sizes)?;
        let mut layout = Ok(());
        let exchanges = levels
            .clone()
            .map(|level| {
                let ghosts = local_ghosts(plan, level);
                LocalLevel::new(plan, comm, level, sizes[level], &ghosts, &mut layout)
            })
            .collect();
        agree_valid(comm, layout)?;
        Ok(Self {
            first: levels.start,
            levels: exchanges,
        })
    }

    /// Return the levels of the exchange, [`Plan::global_local_levels`]: level l copies the
    /// assigned locals of level l.
    pub fn levels(&self) -> Range<usize> {
        self.first..self.first + self.levels.len()
    }

    /// The position of `level` in `levels`.
    fn position(&self, level: usize) -> usize {
        assert!(
            self.levels().contains(&level),
            "level {level} is not a level of the local exchange {:?}",
            self.levels()
        );
        level - self.first
    }

    /// Return the number of values per local of `level`.
    pub fn size(&self, level: usize) -> usize {
        self.levels[self.position(level)].size
    }

    /// Return the box index on `level` of every chunk of the send buffer of `level`, in send
    /// order: the boxes this rank is the assignee of that other ranks' L2L rows read (a box
    /// sent to two ranks appears twice).
    pub fn send_boxes(&self, level: usize) -> &[u32] {
        &self.levels[self.position(level)].send_boxes
    }

    /// Return the box index on `level` of every chunk of the receive buffer of `level`, in
    /// its order (by the sending rank, then ascending): the parents of this rank's L2L rows
    /// of `level + 1` whose locals another rank forms.
    pub fn receive_boxes(&self, level: usize) -> &[u32] {
        &self.levels[self.position(level)].receive_boxes
    }

    /// Return the receive buffer of `level`, as of the last exchange.
    pub fn receive_buffer(&self, level: usize) -> &[T] {
        &self.levels[self.position(level)].receive_buffer
    }

    /// Return the rlst communicator of `level`, for its counts and neighbours.
    pub fn communicator(&self, level: usize) -> &GhostCommunicator<MortonKey> {
        &self.levels[self.position(level)].communicator
    }

    /// Return the messages and values of the exchange of `level` on this rank.
    pub fn traffic(&self, level: usize) -> Traffic {
        traffic(&self.levels[self.position(level)].communicator)
    }

    /// Send this rank's assigned locals of `level` to the ranks whose L2L rows read them,
    /// and write the received ones into their slots of `locals`. The sent locals must be
    /// final: `level`'s downward calls run.
    ///
    /// This is a neighbourhood collective: every rank must call it for the same levels in
    /// the same order, coarsest first.
    ///
    /// # Panics
    ///
    /// Panics, after taking part in the exchange, if `locals` does not hold the exchange's
    /// boxes of `level` with its size.
    pub fn forward(&mut self, level: usize, locals: &mut LevelBuffers<T>) {
        let k = self.position(level);
        self.levels[k].forward(locals);
    }
}
