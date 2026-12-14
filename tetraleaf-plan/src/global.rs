//! The assigned `Global` locals: each shared ancestor's local formed on one of the ranks
//! that share it (Helmholtz CH8.6a; `docs/helmholtz/tasks/CH8.6.md`).
//!
//! Without a rule, every rank forms the locals of the `Global` boxes above its own coarse
//! blocks itself, from identical inputs in identical order (P2, [`plan`](crate::plan)):
//! a box shared by k ranks runs its L2L, V and X rows k times. Where those rows are dear (a
//! Helmholtz FMM's coarse levels at high wavenumber), that duplicated work does not shrink
//! with the ranks. With [`PlanRules::global_locals`](crate::plan::PlanRules::global_locals)
//! the plan gives each `Global` box of level 2 or finer to one of its sharers, its
//! *assignee*, which alone keeps the box's L2L, V and X rows; the other sharers get empty
//! rows for it, and the evaluator copies the finished local from the assignee to the ranks
//! whose L2L rows read it, level by level
//! ([`LocalExchange`](crate::exchange::LocalExchange)).
//!
//! # Determinism
//!
//! The assignee forms the local with the same rows in the same order as every sharer did
//! before (L2L, then the V list by offset, then the X list by the source leaf's (level,
//! key)), and the other ranks receive an exact copy: no value is ever summed across ranks.
//! So every local, and every output, is the one-rank value bit for bit, as without the
//! rule.
//!
//! # The assignment
//!
//! The operator weighs each box from its rows ([`GlobalLocals`]: a [`GlobalBox`] in, a
//! `u64` out; the plan holds no cost constant). At the plan's build every rank lists its
//! shared ancestors of level ≥ 2 with their weights, one all-gather collects every rank's
//! lists, and every rank runs the same assignment on the same data: per level, the boxes
//! by weight descending (key ascending on ties), each to the sharer with the least weight
//! assigned on that level so far (the lowest rank on ties). A box's sharers are the ranks
//! that listed it, and they list the same rows, so the same weight (checked: on a
//! disagreement every rank returns [`PlanError::GlobalWeights`]).
//! Levels 0 and 1 have no V list and keep every sharer's rows.
//!
//! Balancing per level follows the evaluation: level l's copies go out after level l's
//! calls, so the ranks wait for the slowest assignee of each level.

#[cfg(test)]
#[path = "global_tests.rs"]
mod tests;

use std::{cmp::Reverse, collections::HashMap, fmt};

use tetraleaf_octree::{MortonKey, morton};

use crate::plan::PlanError;

/// The levels from which `Global` boxes are assigned: those with a V list.
pub const FIRST_ASSIGNED_LEVEL: usize = 2;

/// A `Global` box offered to the assignment, with its rows on every rank that shares it
/// ([`GlobalLocals`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct GlobalBox {
    /// The box's level, at least [`FIRST_ASSIGNED_LEVEL`].
    pub level: usize,
    /// The box's key.
    pub key: MortonKey,
    /// The entries of its V row (M2L pairs).
    pub v_entries: usize,
    /// The entries of its X row (source leaves of P2L).
    pub x_entries: usize,
    /// Whether it has an L2L row (its parent's local translated into it).
    pub l2l: bool,
}

/// The rule of the assigned `Global` locals ([module documentation](self)): the operator's
/// weight of a `Global` box's downward rows, in any unit, the same on every rank.
#[derive(Clone, Copy)]
pub struct GlobalLocals<'a> {
    weight: &'a dyn Fn(GlobalBox) -> u64,
}

impl<'a> GlobalLocals<'a> {
    /// The rule with the operator's `weight` of a box's rows; it must give every rank the
    /// same weight for the same box.
    pub fn new(weight: &'a dyn Fn(GlobalBox) -> u64) -> Self {
        Self { weight }
    }

    /// The weight of `global`.
    pub fn weight(&self, global: GlobalBox) -> u64 {
        (self.weight)(global)
    }
}

impl fmt::Debug for GlobalLocals<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("GlobalLocals").finish_non_exhaustive()
    }
}

/// One rank's entry of the gathered lists: a shared ancestor's key, its weight and the rank.
pub(crate) type Offer = [u64; 3];

/// The outcome of the assignment on one rank: the assignee of each of its shared ancestors
/// of level ≥ 2, and those another rank computes.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub(crate) struct Assignment {
    /// (key, assignee) of every box this rank offered, ascending in the key.
    pub(crate) assignees: Vec<(MortonKey, u32)>,
    /// The keys among them whose assignee is another rank, ascending.
    pub(crate) left: Vec<MortonKey>,
}

/// Assign every box of `offers` (every rank's, in any order) to one of the ranks that
/// offered it ([module documentation](self#the-assignment)), and return the outcome for
/// `rank`. Local and deterministic: every rank given the same offers computes the same
/// assignee for every box.
///
/// # Errors
/// [`PlanError::GlobalWeights`] for the first box (by key) whose sharers offered different
/// weights.
pub(crate) fn assign(offers: &[Offer], rank: usize) -> Result<Assignment, PlanError> {
    let mut sorted = offers.to_vec();
    sorted.sort_unstable_by_key(|&[key, _, rank]| (key, rank));
    // (key, weight, sharers) per box, ascending in the key; sharers ascending.
    let mut boxes: Vec<(MortonKey, u64, Vec<u32>)> = Vec::new();
    for [key, weight, sharer] in sorted {
        match boxes.last_mut() {
            Some((last, w, sharers)) if *last == key => {
                if *w != weight {
                    return Err(PlanError::GlobalWeights { key });
                }
                sharers.push(sharer as u32);
            }
            _ => boxes.push((key, weight, vec![sharer as u32])),
        }
    }
    let mut by_level: Vec<Vec<usize>> = Vec::new();
    for (b, &(key, _, _)) in boxes.iter().enumerate() {
        let level = morton::level(key);
        if by_level.len() <= level {
            by_level.resize(level + 1, Vec::new());
        }
        by_level[level].push(b);
    }
    let mut assignee = vec![0u32; boxes.len()];
    for level in &mut by_level {
        level.sort_by_key(|&b| (Reverse(boxes[b].1), boxes[b].0));
        let mut loads: HashMap<u32, u64> = HashMap::new();
        for &b in level.iter() {
            let (_, weight, sharers) = &boxes[b];
            let chosen = *sharers
                .iter()
                .min_by_key(|&&r| (loads.get(&r).copied().unwrap_or(0), r))
                .expect("every box has a sharer");
            let load = loads.entry(chosen).or_insert(0);
            *load = load.saturating_add(*weight);
            assignee[b] = chosen;
        }
    }
    let mut outcome = Assignment::default();
    for (b, (key, _, sharers)) in boxes.iter().enumerate() {
        if sharers.binary_search(&(rank as u32)).is_ok() {
            outcome.assignees.push((*key, assignee[b]));
            if assignee[b] as usize != rank {
                outcome.left.push(*key);
            }
        }
    }
    Ok(outcome)
}
