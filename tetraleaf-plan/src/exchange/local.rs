//! The copies of the assigned `Global` locals, [`LocalExchange`].

use std::ops::Range;

use mpi::traits::{CommunicatorCollectives, Equivalence};
use rlst::distributed_tools::GhostCommunicator;
use tetraleaf_octree::MortonKey;

use super::{
    ExchangeError, Traffic, agree, agree_valid,
    level::{LevelExchange, Sends},
    level_sizes, traffic,
};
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
    levels: Vec<LevelExchange<T>>,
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
        Self::with_zero_levels(plan, comm, sizes, 0)
    }

    /// [`new`](Self::new) with the levels 0..`zero_levels` zero levels (Helmholtz CH2.3e;
    /// [Zero levels](super#zero-levels)): their locals are zero on every rank, so the exchange
    /// copies none of them. `zero_levels` is taken at most the plan's level count; 0 is
    /// [`new`](Self::new).
    ///
    /// # Collective operation
    /// As [`new`](Self::new); with levels, `zero_levels` is agreed with the sizes.
    ///
    /// # Errors
    /// As [`new`](Self::new), and [`ExchangeError::SizesDisagree`] on every rank if the ranks
    /// pass different zero levels (with levels to exchange).
    pub fn with_zero_levels<C: CommunicatorCollectives>(
        plan: &Plan,
        comm: &C,
        sizes: &[usize],
        zero_levels: usize,
    ) -> Result<Self, ExchangeError> {
        let levels = plan.global_local_levels();
        if levels.is_empty() {
            return Ok(Self {
                first: levels.start,
                levels: Vec::new(),
            });
        }
        let nlevels = plan.nlevels();
        let zero_levels = zero_levels.min(nlevels);
        let (local, mut agreed) = level_sizes(sizes, nlevels);
        agreed.push(zero_levels);
        agree(comm, local, &agreed)?;
        let sizes = &agreed[..nlevels];
        let mut layout = Ok(());
        let exchanges = levels
            .clone()
            .map(|level| {
                let zero = level < zero_levels;
                let ghosts = if zero {
                    Vec::new()
                } else {
                    local_ghosts(plan, level)
                };
                LevelExchange::new(
                    plan,
                    comm,
                    (level, sizes[level]),
                    &ghosts,
                    (Sends::Assigned, zero),
                    &mut layout,
                )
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
        self.levels[k].forward(locals, None);
    }
}
