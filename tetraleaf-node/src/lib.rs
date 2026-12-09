//! Buffers shared by the MPI ranks of one node (Helmholtz CH8.0a, CH8.0c2a;
//! `docs/design/node-tables.md`).
//!
//! The tables of an FMM are the same on every rank. With one rank per core every rank builds and
//! holds its own copy; a [`NodeWindow`] holds one copy per node instead, in a window of MPI's shared
//! memory (`MPI_Win_allocate_shared`) that the node's first rank fills and every rank of the node
//! reads. A [`NodeBuffer`] (Helmholtz CH8.0c2a) holds values that change during a run, such as the
//! diagonal form's source signatures of every evaluation: each rank of the node writes a segment of
//! its own in a collective [`NodeBuffer::write`], and every rank reads every segment.
//!
//! # Use
//!
//! ```no_run
//! use tetraleaf_node::Node;
//!
//! let universe = mpi::initialize().unwrap();
//! let node = Node::split(&universe.world());
//! // Collective over the node: the first rank of the node runs the closure, every rank reads.
//! let table = node
//!     .window::<f64>(1000, |values| {
//!         for (i, value) in values.iter_mut().enumerate() {
//!             *value = i as f64;
//!         }
//!     })
//!     .unwrap();
//! // Reads go through a guard, which any thread may take.
//! assert_eq!(table.read()[999], 999.0);
//! // Freed collectively: every rank of the node drops its windows in the same order.
//! drop(table);
//! ```
//!
//! # Collectives
//!
//! [`Node::split`] is collective over the communicator it splits, and [`Node::window`],
//! [`Node::buffer`], [`NodeBuffer::write`] and the drop of a [`NodeWindow`] or a [`NodeBuffer`] are
//! collective over the node: every rank of the node calls them in the same
//! order, as every other collective. A window that one rank drops and another keeps leaves the first
//! blocked in `MPI_Win_free`. The windows of an FMM therefore live as long as the FMM, which every
//! rank drops at the same point (`docs/design/node-tables.md`, "Lifetime"). Every window is dropped
//! before the MPI universe, whose drop (`MPI_Finalize`) frees the windows left: a read begun after
//! it panics, and a finalisation while a read guard lives aborts the process.
//!
//! # `unsafe`
//!
//! The crate's one `unsafe` module is `window` (root `CLAUDE.md`, "Working rules"), the FFI of MPI's
//! shared windows through rsmpi's `mpi::ffi`, which has no safe window API in rsmpi 0.8.2 (the
//! user's permission of 2026-10-10; `docs/design/node-m2l.md` §6). Every public function is safe.

mod window;

use mpi::topology::SimpleCommunicator;
use mpi::traits::Communicator;

pub use window::{BufferRead, NodeBuffer, NodeWindow, Plain, SharedRead, WindowError, WindowRead};

/// The ranks of one node: the communicator of `MPI_Comm_split_type(MPI_COMM_TYPE_SHARED)`
/// (rsmpi's `split_shared`), whose ranks can share memory. Its ranks are ordered as in the
/// communicator it was split from; rank 0, the *leader*, fills the node's windows.
pub struct Node {
    comm: SimpleCommunicator,
}

impl std::fmt::Debug for Node {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Node")
            .field("rank", &self.rank())
            .field("size", &self.size())
            .finish()
    }
}

impl Node {
    /// Splits `comm` by node. Collective over `comm`.
    pub fn split<C: Communicator>(comm: &C) -> Self {
        Self {
            comm: comm.split_shared(comm.rank()),
        }
    }

    /// This rank's rank on the node.
    pub fn rank(&self) -> usize {
        self.comm.rank() as usize
    }

    /// The ranks on the node.
    pub fn size(&self) -> usize {
        self.comm.size() as usize
    }

    /// Whether this rank is the node's leader (its rank 0), which fills the node's windows.
    pub fn is_leader(&self) -> bool {
        self.comm.rank() == 0
    }

    /// The node's communicator.
    pub fn communicator(&self) -> &SimpleCommunicator {
        &self.comm
    }

    /// A window of `len` values of `T`, one copy on the node. Collective over the node.
    ///
    /// The leader allocates the window, sets every value to zero and calls `fill` once with the
    /// whole window; no other rank calls `fill`. When this returns, every rank of the node reads
    /// what `fill` wrote, and nothing writes the window again.
    ///
    /// Every rank passes the same `len`. The node agrees on every check, so an error is returned on
    /// every rank of the node or on none: [`WindowError::Lengths`] if the ranks' lengths differ,
    /// [`WindowError::TooLarge`] if the window exceeds MPI's address range (both before anything is
    /// allocated), [`WindowError::Unshared`] if a rank cannot read the leader's memory as a slice of
    /// `T` (then the window is freed before this returns). `fill` must not panic: the node's other
    /// ranks would wait for the leader in a barrier.
    pub fn window<T: Plain>(
        &self,
        len: usize,
        fill: impl FnOnce(&mut [T]),
    ) -> Result<NodeWindow<T>, WindowError> {
        window::allocate(&self.comm, self.is_leader(), len, fill)
    }

    /// A buffer in which this rank owns `len` values, the node's ranks' segments one after another
    /// in node rank order, every value zero (Helmholtz CH8.0c2a; [`NodeBuffer`]). Collective over the
    /// node. The ranks may ask for different lengths, 0 among them.
    ///
    /// The node agrees on every check, so an error is returned on every rank of the node or on none:
    /// [`WindowError::TooLarge`] if the buffer exceeds MPI's address range (before anything is
    /// allocated), [`WindowError::Unshared`] if a rank cannot read every segment as one slice of `T`
    /// (a size mismatch, a misaligned or scattered segment, or not the unified memory model; then the
    /// window is freed before this returns).
    pub fn buffer<T: Plain>(&self, len: usize) -> Result<NodeBuffer<T>, WindowError> {
        window::allocate_buffer(&self.comm, len)
    }
}
