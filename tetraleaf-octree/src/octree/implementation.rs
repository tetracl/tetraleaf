//! Parallel Octree structure

use std::collections::{HashMap, HashSet};

use crate::morton;
use crate::{
    constants::{DEEPEST_LEVEL, DIRECTIONS, LEVEL_MASK},
    morton::MortonKey,
};

use mpi::traits::Equivalence;

use itertools::{Itertools, izip};
use mpi::{collective::SystemOperation, datatype::PartitionMut, traits::CommunicatorCollectives};
use rlst::distributed_tools::{
    all_to_allv,
    array_tools::{communicate_back, gather_to_all},
    sort_to_bins, sparse_all_to_allv,
};

use super::{
    KeyType, LeafLocation, LookupBatchError, LookupError, OctreeOptions, PartitionMap,
    PartitionWeight, Placement, last_finest_descendant,
};

mod balance;
mod checks;
mod coarse;
mod essential;
mod lookup;
mod neighbours;
mod partition;
mod routing;

// Every item at its path of before, each with its own visibility (`octree.rs` re-exports this
// module with a glob, and some `pub(crate)` items serve only the tests).
pub use balance::*;
pub use checks::*;
pub use coarse::*;
pub use essential::*;
pub(crate) use lookup::*;
pub use neighbours::*;
pub(crate) use partition::*;
pub use routing::*;

#[cfg(test)]
mod test;
