//! The multipole exchange, [`MultipoleExchange`], its routing and its buffers.

use mpi::{
    request,
    traits::{CommunicatorCollectives, Equivalence},
};

use super::{
    ExchangeError, ExchangeTimes, Traffic, agree, agree_valid,
    flight::{Flight, InFlight, MultipolesInFlight, Posted},
    level::{LevelExchange, Sends, take_staging},
    level_sizes, multipole_ghosts, receives,
    reduction::ReductionExchange,
    sends,
    top::TopExchange,
    traffic, tree,
};
use crate::{plan::Plan, store::LevelBuffers};

/// The most ranks one rank sends a multipole to under the default
/// [`MultipoleRouting::Tree`], F (measured at Phase 5S T8s,
/// `tetraleaf-validate/results/phase5s-t8s.md` §1.2).
pub const TREE_FAN_OUT: usize = 8;

/// How the [`MultipoleExchange`] moves each multipole from the rank that computes it to
/// the ranks that read it (Phase 5S T8s, S8).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MultipoleRouting {
    /// From the owner to every reader, one rlst ghost communicator per level: one message
    /// per (rank, destination, level); a box goes to up to R's threshold less one ranks.
    /// Kept as the oracle of the tree.
    Direct,
    /// A box with more than `fan_out` readers goes along a tree of its readers fixed at
    /// build, so that no rank sends it to more than `fan_out` ranks; the others go direct
    /// (`tetraleaf-validate/results/phase5s-t8s.md` §1.2). Point to point on a duplicate of the
    /// plan's communicator, in stages; `fan_out` is at least 2.
    Tree {
        /// The most ranks one rank sends a box to, F.
        fan_out: usize,
    },
}

impl Default for MultipoleRouting {
    /// The tree with [`TREE_FAN_OUT`].
    fn default() -> Self {
        Self::Tree {
            fan_out: TREE_FAN_OUT,
        }
    }
}

/// Where the [`MultipoleExchange`] keeps its buffers (Helmholtz CH8.8;
/// [The multipole exchange's buffers](super#the-multipole-exchanges-buffers)).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum MultipoleBuffers {
    /// Every level's buffers held for the exchange's life, as the overlapped path needs
    /// them. The default.
    #[default]
    PerLevel,
    /// One scratch buffer and one receive buffer, each sized to the largest level, reused
    /// by the blocking exchange level after level. [`MultipoleExchange::receive_buffer`]
    /// holds a level's values until another level's forward; the overlapped path refuses
    /// it.
    Shared,
}

/// The buffers of a [`MultipoleExchange`] under [`MultipoleBuffers::Shared`].
pub(super) struct SharedBuffers<T> {
    /// The level being exchanged: its send, forward and staging values, end to end.
    pub(super) scratch: Vec<T>,
    /// The receive buffer of the level last exchanged, its first values.
    pub(super) receive: Vec<T>,
    /// That level and its number of values.
    pub(super) held: Option<(usize, usize)>,
}

impl<T: Copy + Default> SharedBuffers<T> {
    /// Buffers for levels that need `(scratch, receive)` values each: the largest of each.
    pub(super) fn new(needs: impl Iterator<Item = (usize, usize)>) -> Self {
        let (scratch, receive) = needs.fold((0, 0), |(s, r), (ls, lr)| (s.max(ls), r.max(lr)));
        Self {
            scratch: vec![T::default(); scratch],
            receive: vec![T::default(); receive],
            held: None,
        }
    }

    /// The first `scratch` values of the scratch and the first `received` of the receive
    /// buffer, for the exchange of `level`, which the receive buffer then holds.
    pub(super) fn level(
        &mut self,
        level: usize,
        scratch: usize,
        received: usize,
    ) -> (&mut [T], &mut [T]) {
        self.held = Some((level, received));
        (&mut self.scratch[..scratch], &mut self.receive[..received])
    }

    /// The receive buffer of `level` if it holds that level's values, empty otherwise.
    pub(super) fn receive_buffer(&self, level: usize) -> &[T] {
        match self.held {
            Some((l, n)) if l == level => &self.receive[..n],
            _ => &[],
        }
    }

    /// The values held.
    pub(super) fn held_values(&self) -> usize {
        self.scratch.len() + self.receive.len()
    }
}

/// The levels of a [`MultipoleExchange`], by routing.
enum Routed<T> {
    Direct(Vec<LevelExchange<T>>),
    Tree(tree::TreeExchange<T>),
}

/// The exchange of multipoles for the boxes of the V- and W-lists that other ranks
/// compute, one per level.
///
/// See the [module documentation](super). [`MultipoleRouting`] chooses how each multipole
/// travels; the index lists, the receive buffers and the stores' bits are the same under
/// both routings.
pub struct MultipoleExchange<T> {
    routing: MultipoleRouting,
    routed: Routed<T>,
    buffers: MultipoleBuffers,
    /// The buffers under [`MultipoleBuffers::Shared`]; the levels then hold none.
    shared: Option<SharedBuffers<T>>,
}

impl<T: Equivalence + Copy + Default> MultipoleExchange<T> {
    /// Build the exchange for the boxes of `plan`'s V- and W-rows whose multipoles other
    /// ranks compute, with `sizes[l]` values per multipole of level l, without those that
    /// `reduction` and `top` deliver: every multipole a row reads reaches this rank once.
    /// `routing` is how the multipoles travel; `node` identifies this rank's node for the
    /// tree (ranks with the same `node` share a node; any value under
    /// [`MultipoleRouting::Direct`]); `buffers` where the exchange keeps its buffers
    /// (Helmholtz CH8.8).
    ///
    /// # Collective operation
    /// On `comm`, the communicator of the octree of `plan`; see the
    /// [module documentation](super) for the collectives.
    ///
    /// # Errors
    /// Returned on every rank if, on any rank, `sizes` does not have one positive entry
    /// per level, the sizes, the routing or the buffers differ between ranks, a tree's
    /// fan-out is below 2, a rank is asked for a key whose multipole it does not compute,
    /// or the ghosts do not arrive in box order.
    #[allow(clippy::too_many_arguments)]
    pub fn new<C: CommunicatorCollectives>(
        plan: &Plan,
        comm: &C,
        sizes: &[usize],
        reduction: &ReductionExchange<T>,
        top: &TopExchange<T>,
        routing: MultipoleRouting,
        node: usize,
        buffers: MultipoleBuffers,
    ) -> Result<Self, ExchangeError> {
        let index = plan.index();
        let nlevels = index.nlevels();
        let (local, mut agreed) = level_sizes(sizes, nlevels);
        let local = match routing {
            MultipoleRouting::Tree { fan_out } if fan_out < 2 => {
                local.and(Err(ExchangeError::FanOut { fan_out }))
            }
            _ => local,
        };
        agreed.push(match routing {
            MultipoleRouting::Direct => 0,
            MultipoleRouting::Tree { fan_out } => fan_out,
        });
        agreed.push(match buffers {
            MultipoleBuffers::PerLevel => 0,
            MultipoleBuffers::Shared => 1,
        });
        agree(comm, local, &agreed)?;
        let sizes = &agreed[..nlevels];

        // A zero level of the reduction has no ghost (Helmholtz CH2.3e).
        let zero = reduction.zero_levels();
        let ghosts: Vec<Vec<(u32, usize)>> = (0..nlevels)
            .map(|level| {
                if level < zero {
                    return Vec::new();
                }
                let mut ghosts = multipole_ghosts(plan, level);
                ghosts.retain(|&(i, _)| {
                    !reduction.receives(level, i) && !top.replicates(index.key(level, i as usize))
                });
                ghosts
            })
            .collect();
        let mut layout = Ok(());
        let routed = match routing {
            MultipoleRouting::Direct => Routed::Direct(
                sizes
                    .iter()
                    .zip(&ghosts)
                    .enumerate()
                    .map(|(level, (&size, ghosts))| {
                        LevelExchange::new(
                            plan,
                            comm,
                            (level, size),
                            ghosts,
                            (Sends::Computed, level < zero),
                            &mut layout,
                        )
                    })
                    .collect(),
            ),
            MultipoleRouting::Tree { fan_out } => Routed::Tree(tree::TreeExchange::new(
                plan,
                comm,
                sizes,
                &ghosts,
                fan_out,
                node,
                &mut layout,
            )),
        };
        agree_valid(comm, layout)?;
        let mut routed = routed;
        let shared = match buffers {
            MultipoleBuffers::PerLevel => None,
            MultipoleBuffers::Shared => Some(match &mut routed {
                Routed::Direct(levels) => {
                    SharedBuffers::new(levels.iter_mut().map(LevelExchange::release))
                }
                Routed::Tree(tree) => {
                    SharedBuffers::new(tree.levels.iter_mut().map(|l| l.release()))
                }
            }),
        };
        Ok(Self {
            routing,
            routed,
            buffers,
            shared,
        })
    }

    /// Return how the multipoles travel.
    pub fn routing(&self) -> MultipoleRouting {
        self.routing
    }

    /// Return where the exchange keeps its buffers (Helmholtz CH8.8).
    pub fn buffers(&self) -> MultipoleBuffers {
        self.buffers
    }

    /// Return the values the exchange's buffers hold on this rank (Helmholtz CH8.8): under
    /// [`MultipoleBuffers::PerLevel`] every level's send, forward, staging and receive
    /// buffers, under [`MultipoleBuffers::Shared`] the scratch and the receive buffer.
    /// rlst's own buffers under [`MultipoleRouting::Direct`] are not counted.
    pub fn held_values(&self) -> usize {
        let levels: usize = match &self.routed {
            Routed::Direct(levels) => levels.iter().map(LevelExchange::held_values).sum(),
            Routed::Tree(tree) => tree.levels.iter().map(|l| l.held_values()).sum(),
        };
        levels + self.shared.as_ref().map_or(0, SharedBuffers::held_values)
    }

    /// Return the number of levels.
    pub fn nlevels(&self) -> usize {
        match &self.routed {
            Routed::Direct(levels) => levels.len(),
            Routed::Tree(tree) => tree.levels.len(),
        }
    }

    /// Return the number of values per multipole of `level`.
    pub fn size(&self, level: usize) -> usize {
        match &self.routed {
            Routed::Direct(levels) => levels[level].size,
            Routed::Tree(tree) => tree.levels[level].size(),
        }
    }

    /// Return the box index on `level` of every chunk this rank sends from its store, in
    /// send order; a box sent to two ranks appears twice. Under the tree these are the
    /// stage-0 messages; the forwards resend received chunks and read no store.
    pub fn send_boxes(&self, level: usize) -> &[u32] {
        match &self.routed {
            Routed::Direct(levels) => &levels[level].send_boxes,
            Routed::Tree(tree) => &tree.levels[level].send_boxes,
        }
    }

    /// Return the box index on `level` of every chunk of the receive buffer, strictly
    /// ascending; the same under both routings.
    pub fn receive_boxes(&self, level: usize) -> &[u32] {
        match &self.routed {
            Routed::Direct(levels) => &levels[level].receive_boxes,
            Routed::Tree(tree) => &tree.levels[level].receive_boxes,
        }
    }

    /// Return the receive buffer of `level`, as of the last exchange. Under
    /// [`MultipoleBuffers::Shared`] only the level last exchanged has one; every other
    /// level's is empty.
    pub fn receive_buffer(&self, level: usize) -> &[T] {
        if let Some(shared) = &self.shared {
            return shared.receive_buffer(level);
        }
        match &self.routed {
            Routed::Direct(levels) => &levels[level].receive_buffer,
            Routed::Tree(tree) => &tree.levels[level].receive_buffer,
        }
    }

    pub(super) fn receive_buffer_mut(&mut self, level: usize) -> &mut [T] {
        match &mut self.routed {
            Routed::Direct(levels) => &mut levels[level].receive_buffer,
            Routed::Tree(tree) => &mut tree.levels[level].receive_buffer,
        }
    }

    /// Return the messages and values of the exchange of `level` on this rank, every
    /// stage counted (one message per destination and stage under the tree).
    pub fn traffic(&self, level: usize) -> Traffic {
        match &self.routed {
            Routed::Direct(levels) => traffic(&levels[level].communicator),
            Routed::Tree(tree) => tree.levels[level].traffic(),
        }
    }

    /// Return the ranks this rank sends a message to on `level`, at any stage, ascending.
    pub fn destinations(&self, level: usize) -> Vec<usize> {
        match &self.routed {
            Routed::Direct(levels) => {
                let mut ranks: Vec<usize> = sends(&levels[level].communicator)
                    .filter(|(_, v)| !v.is_empty())
                    .map(|(r, _)| r as usize)
                    .collect();
                ranks.sort_unstable();
                ranks
            }
            Routed::Tree(tree) => tree.levels[level].destinations(),
        }
    }

    /// Return the ranks this rank receives a message from on `level`, ascending.
    pub fn sources(&self, level: usize) -> Vec<usize> {
        match &self.routed {
            Routed::Direct(levels) => {
                let mut ranks: Vec<usize> = receives(&levels[level].communicator)
                    .filter(|(_, v)| !v.is_empty())
                    .map(|(r, _)| r as usize)
                    .collect();
                ranks.sort_unstable();
                ranks
            }
            Routed::Tree(tree) => tree.levels[level].sources(),
        }
    }

    /// Return the stages of `level` this rank takes part in: 1 + the last stage of its
    /// messages, 0 without any. The direct exchange has one stage.
    pub fn depth(&self, level: usize) -> usize {
        match &self.routed {
            Routed::Direct(levels) => {
                let c = &levels[level].communicator;
                usize::from(c.send_buffer_len() + c.receive_buffer_len() > 0)
            }
            Routed::Tree(tree) => tree.levels[level].depth(),
        }
    }

    /// Return the most ranks this rank sends one box of `level` to, at any stage: at most
    /// the fan-out under the tree.
    pub fn fan_out(&self, level: usize) -> usize {
        match &self.routed {
            Routed::Direct(levels) => {
                // A box's key appears once per rank it goes to.
                let mut keys = levels[level].communicator.send_indices().to_vec();
                keys.sort_unstable();
                keys.chunk_by(|a, b| a == b)
                    .map(<[_]>::len)
                    .max()
                    .unwrap_or(0)
            }
            Routed::Tree(tree) => tree.levels[level].fan_out(),
        }
    }

    /// Return the chunks of `level` this rank forwards (copies of boxes it received and
    /// resends to other readers); 0 under the direct exchange.
    pub fn forwarded(&self, level: usize) -> usize {
        match &self.routed {
            Routed::Direct(_) => 0,
            Routed::Tree(tree) => tree.levels[level].forwarded(),
        }
    }

    /// Whether level `level` of `multipoles` has the plan's number of levels and boxes and
    /// this exchange's size.
    pub(super) fn has_layout(&self, level: usize, multipoles: &LevelBuffers<T>) -> bool {
        match &self.routed {
            Routed::Direct(levels) => levels[level].has_layout(multipoles),
            Routed::Tree(tree) => tree.levels[level].has_layout(multipoles),
        }
    }

    /// Write the receive buffer of `level` into the slots of
    /// [`receive_boxes`](Self::receive_boxes)`(level)`.
    pub(super) fn scatter(&self, level: usize, multipoles: &mut LevelBuffers<T>) {
        match &self.routed {
            Routed::Direct(levels) => levels[level].scatter(multipoles),
            Routed::Tree(tree) => tree.levels[level].scatter(multipoles),
        }
    }

    /// Send the multipoles of `level` that other ranks read, and write the received
    /// multipoles into their slots of `multipoles`.
    ///
    /// Every rank must call it for the same levels in the same order: a neighbourhood
    /// collective under [`MultipoleRouting::Direct`]; under the tree point to point, each
    /// forward posted once its copy has arrived.
    ///
    /// # Panics
    ///
    /// Panics, after taking part in the exchange, if `multipoles` does not have the
    /// plan's number of levels and boxes and this exchange's sizes.
    pub fn forward(&mut self, level: usize, multipoles: &mut LevelBuffers<T>) {
        match &mut self.routed {
            Routed::Direct(levels) => levels[level].forward(multipoles, self.shared.as_mut()),
            Routed::Tree(tree) => tree.forward(level, multipoles, self.shared.as_mut()),
        }
    }

    /// Call [`forward`](Self::forward) for every level, in ascending order.
    pub fn forward_all(&mut self, multipoles: &mut LevelBuffers<T>) {
        for level in 0..self.nlevels() {
            self.forward(level, multipoles);
        }
    }

    /// [`forward_all`](Self::forward_all) without blocking: pack every level's send
    /// buffer from `multipoles`, post the exchange of every level, and run `work` while
    /// the messages travel (see [Non-blocking exchanges](super#non-blocking-exchanges)).
    ///
    /// `work` gets `multipoles` back and the exchange in flight. It waits for each level
    /// with [`MultipolesInFlight::wait`], which writes the level's receive buffer and
    /// ghost slots bit for bit as [`forward`](Self::forward) does, in any order, and calls
    /// [`test`](MultipolesInFlight::test) between its own calls so that MPI progresses the
    /// messages (and, under the tree, so that this rank posts its forwards as their copies
    /// arrive). It must not call MPI on the plan's communicator in a way that waits for
    /// another rank's part of this exchange; a collective that every rank enters (the
    /// all-gather of the replicated top) is fine. When `work` returns, every send is
    /// waited for. Returns its result and the [`ExchangeTimes`].
    ///
    /// Every rank must call it, as [`forward_all`](Self::forward_all) (no collective:
    /// point-to-point receives and sends).
    ///
    /// # Panics
    ///
    /// Panics, after the exchange has completed, if `work` did not wait for every level
    /// (whose values then reach only the receive buffer), or if a store passed here or to
    /// `wait` does not have the plan's number of levels and boxes and this exchange's
    /// sizes; the rank sends what its send buffers held before. Panics before any
    /// communication under [`MultipoleBuffers::Shared`], which every rank has agreed
    /// (Helmholtz CH8.8): every level in flight at once needs every level's buffers.
    pub fn forward_all_overlapped<R>(
        &mut self,
        multipoles: &mut LevelBuffers<T>,
        work: impl FnOnce(&mut MultipolesInFlight<'_, T>, &mut LevelBuffers<T>) -> R,
    ) -> (R, ExchangeTimes) {
        assert!(
            self.buffers == MultipoleBuffers::PerLevel,
            "the overlapped multipole exchange needs `MultipoleBuffers::PerLevel`"
        );
        let nlevels = self.nlevels();
        let layout = (0..nlevels).all(|level| self.has_layout(level, multipoles));
        let (result, times, written) = match &mut self.routed {
            Routed::Direct(_) => self.direct_overlapped(multipoles, layout, work),
            Routed::Tree(tree) => {
                let mut parts = tree.take_parts(multipoles, layout);
                let outcome = request::scope(|scope| {
                    let mut flight = parts.post(scope);
                    let mut in_flight = MultipolesInFlight {
                        exchange: &mut *self,
                        flight: &mut flight,
                        written: vec![false; nlevels],
                        layout,
                    };
                    let result = work(&mut in_flight, multipoles);
                    let MultipolesInFlight {
                        written, layout, ..
                    } = in_flight;
                    // What the work did not wait for reaches the receive buffers only.
                    for (level, _) in written.iter().enumerate().filter(|(_, w)| !**w) {
                        flight.receive(level, self.receive_buffer_mut(level));
                    }
                    let written = layout && written.iter().all(|&w| w);
                    (result, flight.finish(), written)
                });
                let Routed::Tree(tree) = &mut self.routed else {
                    unreachable!()
                };
                tree.restore(parts);
                outcome
            }
        };
        assert!(
            layout,
            "the multipole buffers do not have the exchange layout"
        );
        assert!(
            written,
            "every level must be waited for, with buffers of the exchange layout"
        );
        (result, times)
    }

    /// [`forward_all_overlapped`](Self::forward_all_overlapped) under
    /// [`MultipoleRouting::Direct`]: one receive and one send per level and neighbour on
    /// the level's graph communicator. Returns the result, the times and whether every
    /// level was written.
    fn direct_overlapped<R>(
        &mut self,
        multipoles: &mut LevelBuffers<T>,
        layout: bool,
        work: impl FnOnce(&mut MultipolesInFlight<'_, T>, &mut LevelBuffers<T>) -> R,
    ) -> (R, ExchangeTimes, bool) {
        let Routed::Direct(levels) = &mut self.routed else {
            unreachable!()
        };
        let nlevels = levels.len();
        if layout {
            for level in levels.iter_mut() {
                level.pack(multipoles);
            }
        }
        // The buffers the requests borrow live outside the exchange while they are in
        // flight, so that the work can read the exchange.
        let sends: Vec<Vec<T>> = levels
            .iter_mut()
            .map(|level| std::mem::take(&mut level.send_buffer))
            .collect();
        let mut staging = take_staging(levels);
        // The communicators stay in the exchange; the requests borrow their own copies of
        // the neighbour ranges, taken here.
        let outcome = request::scope(|scope| {
            let mut flight = Flight::new(scope, nlevels);
            {
                let Routed::Direct(levels) = &self.routed else {
                    unreachable!()
                };
                for ((level, send), receive) in levels.iter().zip(&sends).zip(&mut staging) {
                    flight
                        .groups
                        .push(Posted::new(scope, &level.communicator, send, receive));
                }
            }
            let mut in_flight = MultipolesInFlight {
                exchange: &mut *self,
                flight: &mut flight,
                written: vec![false; nlevels],
                layout,
            };
            let result = work(&mut in_flight, multipoles);
            let MultipolesInFlight {
                written, layout, ..
            } = in_flight;
            // What the work did not wait for reaches the receive buffers only.
            for (level, _) in written.iter().enumerate().filter(|(_, w)| !**w) {
                flight.receive(level, self.receive_buffer_mut(level));
            }
            let written = layout && written.iter().all(|&w| w);
            (result, flight.finish(), written)
        });
        let Routed::Direct(levels) = &mut self.routed else {
            unreachable!()
        };
        for ((level, send), staging) in levels.iter_mut().zip(sends).zip(staging) {
            level.send_buffer = send;
            level.staging = staging;
        }
        outcome
    }
}
