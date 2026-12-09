//! The FFI of MPI's shared windows: [`NodeWindow`] and its allocation (Helmholtz CH8.0a).
//!
//! The crate's one module with `unsafe` (root `CLAUDE.md`, "Working rules"; the reason in the crate
//! documentation). rsmpi 0.8.2 has no window API; its `mpi::ffi` re-exports `mpi-sys` 0.2.4, which
//! declares `MPI_Win_allocate_shared` and the calls below.
//!
//! # The window's life
//!
//! 1. The node agrees on the length (one all-reduce); a disagreement, or a window beyond MPI's
//!    address range, is every rank's error before anything is allocated.
//! 2. `MPI_Win_allocate_shared`: the leader `len` values, every other rank none.
//! 3. Each rank finds the leader's memory (`MPI_Win_shared_query` on the others) and checks its size,
//!    its alignment for `T` and the window's memory model, which must be `MPI_WIN_UNIFIED` (one copy
//!    that loads and stores reach directly; MPI-3.1 §11.4). The node agrees on the checks (one
//!    all-reduce); on a failure every rank frees the window and returns the error.
//! 4. A passive epoch on every rank (`MPI_Win_lock_all` with `MPI_MODE_NOCHECK`); the leader zeroes
//!    the memory, which MPI leaves uninitialised, and calls `fill`; `MPI_Win_sync`, the node's
//!    barrier, `MPI_Win_sync`: the leader's stores reach the memory before the barrier, and the other
//!    ranks' loads after it see them (MPI-3.1 §11.7, the unified model's example of a shared window);
//!    `MPI_Win_unlock_all`, so that no epoch stays open (`MPI_Finalize` never meets one).
//! 5. Reads only: [`NodeWindow`] hands out `&[T]` and never writes.
//! 6. The drop: `MPI_Win_free`, collective over the node, which returns on no rank before every rank
//!    of the node has called it (MPI-3.1 §11.2.5), so the leader's memory outlives every reader's
//!    slice, each of which borrows its own rank's window.

#![allow(unsafe_code)]

use std::ffi::{c_int, c_void};
use std::fmt;
use std::mem::{align_of, size_of};
use std::ops::Deref;
use std::ptr;

use mpi::collective::SystemOperation;
use mpi::environment::{Threading, is_finalized, threading_support};
use mpi::ffi;
use mpi::raw::AsRaw;
use mpi::topology::SimpleCommunicator;
use mpi::traits::CommunicatorCollectives;
use thiserror::Error;

mod sealed {
    /// Seals [`Plain`](super::Plain): its implementations are this module's.
    pub trait Sealed {}
}

/// The values a [`NodeWindow`] holds: plain numbers without padding, for which the bit pattern of
/// all zeros is a value and every bit pattern MPI's memory can hold after a write of one is that
/// value. Sealed: implemented for `f32`, `f64`, `u8`, `u32`, `u64`, `i32`, `i64` and `usize`.
pub trait Plain: Copy + Send + Sync + 'static + sealed::Sealed {}

macro_rules! plain {
    ($($t:ty),*) => {
        $(
            impl sealed::Sealed for $t {}
            impl Plain for $t {}
        )*
    };
}

plain!(f32, f64, u8, u32, u64, i32, i64, usize);

/// Why a window was not made ([`Node::window`](crate::Node::window)); every rank of the node returns
/// the same error.
#[derive(Clone, Copy, Debug, Error, PartialEq, Eq)]
pub enum WindowError {
    /// The node's ranks asked for different lengths.
    #[error("the node's ranks asked for windows of {min} to {max} values")]
    Lengths {
        /// The shortest length asked for.
        min: usize,
        /// The longest length asked for.
        max: usize,
    },
    /// The window's bytes exceed MPI's address range (`MPI_Aint`).
    #[error("a window of {len} values of {size} bytes exceeds MPI's address range")]
    TooLarge {
        /// The length asked for.
        len: usize,
        /// The bytes of one value.
        size: usize,
    },
    /// A rank of the node could not read the leader's memory as a slice of the values.
    #[error(
        "a rank of the node cannot read the shared window (size mismatch: {size}, \
         misaligned: {misaligned}, not the unified memory model: {separate})"
    )]
    Unshared {
        /// The memory MPI reports for the leader is not the window's bytes.
        size: bool,
        /// The leader's memory is not aligned for the values.
        misaligned: bool,
        /// The window's memory model is not `MPI_WIN_UNIFIED`.
        separate: bool,
    },
}

/// A failed check of step 3 (module documentation), as a bit of the agreed word.
const SIZE: u32 = 1;
/// The leader's memory is misaligned for `T`.
const MISALIGNED: u32 = 2;
/// The window's memory model is not unified.
const SEPARATE: u32 = 4;

/// `len` values of `T` in one window of MPI's shared memory on a node, filled by the node's leader
/// and read by every rank of the node ([`Node::window`](crate::Node::window)).
///
/// Dereferences to `&[T]`; the values never change. Dropping it is collective over the node
/// ([crate documentation](crate), "Collectives"): every rank of the node drops its windows in the
/// same order, on a thread that may call MPI (the main thread, or any under `Threading::Multiple`;
/// the drop panics before calling MPI otherwise). Drop every window before the MPI universe
/// (`MPI_Finalize` frees the windows left): a window read after finalisation panics, and one
/// dropped after it frees nothing.
pub struct NodeWindow<T: Plain> {
    /// The window's handle, `MPI_WIN_NULL` once freed.
    win: ffi::MPI_Win,
    /// The leader's memory in this process; dangling (never read) when `len` is 0.
    base: *const T,
    /// The values in the window.
    len: usize,
    /// Whether this rank is the leader, the one rank whose process allocated the memory.
    leader: bool,
}

// SAFETY: a `NodeWindow` is the handle of a window and a pointer to memory that nothing writes after
// `allocate` returns, so `&NodeWindow` on several threads only reads (`Sync`). Moving one to another
// thread (`Send`) moves where its drop may run; the drop checks that MPI may be called there and
// panics before any MPI call otherwise, so no MPI call is made from a thread the threading level
// forbids.
unsafe impl<T: Plain> Send for NodeWindow<T> {}
// SAFETY: see `Send` above: shared references only read immutable memory.
unsafe impl<T: Plain> Sync for NodeWindow<T> {}

impl<T: Plain> NodeWindow<T> {
    /// The values in the window.
    pub fn len(&self) -> usize {
        self.len
    }

    /// Whether the window holds no value.
    pub fn is_empty(&self) -> bool {
        self.len == 0
    }

    /// The window's bytes, once on the node: the same on every rank of the node.
    pub fn bytes(&self) -> usize {
        self.len * size_of::<T>()
    }

    /// The bytes this rank allocated for the window: [`bytes`](Self::bytes) on the leader, 0 on
    /// every other rank.
    pub fn bytes_on_rank(&self) -> usize {
        if self.leader { self.bytes() } else { 0 }
    }
}

impl<T: Plain> Deref for NodeWindow<T> {
    type Target = [T];

    /// The window's values. Panics after `MPI_Finalize`, which frees every window left (one call of
    /// `MPI_Finalized`, which any thread may make: take the slice once per level call, not per value).
    fn deref(&self) -> &[T] {
        if self.len == 0 {
            return &[];
        }
        assert!(
            !is_finalized(),
            "a NodeWindow is read after MPI_Finalize, which freed its memory; drop the windows \
             before the MPI universe"
        );
        // SAFETY: `base` is the leader's memory, mapped into this process by MPI and checked in
        // `allocate` (step 3) to hold `len * size_of::<T>()` bytes, aligned for `T`; every value was
        // written before the barrier of step 4 (zeros, then `fill`) and nothing writes it after, so
        // the slice is initialised and never aliased by a `&mut`. The memory stays mapped until
        // `MPI_Win_free` in `drop`, which takes `&mut self` and so ends every borrow first, or until
        // `MPI_Finalize`, which frees windows left: checked just above. A finalisation on another
        // thread while this borrow lives is not excluded by the types (rsmpi's `Universe` does not
        // bound a `NodeWindow`'s lifetime); the crate's documentation, "Collectives", requires the
        // windows dropped before the universe, as every MPI object.
        unsafe { std::slice::from_raw_parts(self.base, self.len) }
    }
}

impl<T: Plain> fmt::Debug for NodeWindow<T> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("NodeWindow")
            .field("len", &self.len)
            .field("bytes", &self.bytes())
            .field("leader", &self.leader)
            .finish()
    }
}

impl<T: Plain> Drop for NodeWindow<T> {
    fn drop(&mut self) {
        if is_finalized() {
            return;
        }
        assert!(
            may_call_mpi(),
            "a NodeWindow is dropped on a thread that may not call MPI; its drop is collective \
             (MPI_Win_free) and runs on the thread that calls MPI"
        );
        free(&mut self.win);
    }
}

/// Whether this thread may call MPI: any thread under `Threading::Multiple`, else the main thread.
fn may_call_mpi() -> bool {
    if threading_support() == Threading::Multiple {
        return true;
    }
    let mut flag: c_int = 0;
    // SAFETY: `MPI_Is_thread_main` writes one int through a valid pointer; MPI is initialised and not
    // finalised (the caller checked), and the call is allowed on any thread (MPI-3.1 §12.4.3).
    check(
        unsafe { ffi::MPI_Is_thread_main(&mut flag) },
        "MPI_Is_thread_main",
    );
    flag != 0
}

/// Panics with the call's name if an MPI call failed (MPI's default handler aborts first).
fn check(code: c_int, call: &str) {
    assert_eq!(
        code,
        ffi::MPI_SUCCESS as c_int,
        "{call} failed with code {code}"
    );
}

/// Frees a window: collective over its communicator.
fn free(win: &mut ffi::MPI_Win) {
    // SAFETY: `win` is a window this module allocated and has not freed; every rank of its
    // communicator calls `MPI_Win_free` at the same point (the type's contract), and no slice of its
    // memory outlives this call (it takes the window mutably).
    check(unsafe { ffi::MPI_Win_free(win) }, "MPI_Win_free");
}

/// [`Node::window`](crate::Node::window): steps 1–4 of the module documentation.
pub(crate) fn allocate<T: Plain>(
    node: &SimpleCommunicator,
    leader: bool,
    len: usize,
    fill: impl FnOnce(&mut [T]),
) -> Result<NodeWindow<T>, WindowError> {
    // Step 1: the length, agreed; [len, !len] reduced by the maximum gives the longest and the
    // complement of the shortest.
    let lengths = [len as u64, !(len as u64)];
    let mut agreed = [0u64; 2];
    node.all_reduce_into(&lengths[..], &mut agreed[..], SystemOperation::max());
    let (min, max) = (!agreed[1] as usize, agreed[0] as usize);
    if min != max {
        return Err(WindowError::Lengths { min, max });
    }
    let size = size_of::<T>();
    let bytes = len
        .checked_mul(size)
        .filter(|&bytes| bytes <= ffi::MPI_Aint::MAX as usize)
        .ok_or(WindowError::TooLarge { len, size })?;

    // Step 2.
    // SAFETY: reads MPI's constant null window, a static that `mpi-sys` initialises and nothing
    // writes; `allocate_shared` overwrites it.
    let mut win: ffi::MPI_Win = unsafe { ffi::RSMPI_WIN_NULL };
    let mut base: *mut T = ptr::null_mut();
    let own = if leader { bytes } else { 0 };
    // SAFETY: the arguments are a byte count within `MPI_Aint`, the displacement unit of `T` (a few
    // bytes), MPI's null info, the node's communicator (from `split_shared`, so its ranks share
    // memory) and two out-pointers to locals of the types MPI writes (a pointer, a window handle).
    // Every rank of the node calls this at the same point (`Node::window` is collective).
    check(
        unsafe {
            ffi::MPI_Win_allocate_shared(
                own as ffi::MPI_Aint,
                size as c_int,
                ffi::RSMPI_INFO_NULL,
                node.as_raw(),
                (&mut base as *mut *mut T).cast::<c_void>(),
                &mut win,
            )
        },
        "MPI_Win_allocate_shared",
    );

    // Step 3.
    let mut failed = 0u32;
    if !leader {
        let mut queried: ffi::MPI_Aint = 0;
        let mut unit: c_int = 0;
        // SAFETY: `win` is the window just allocated; MPI writes the leader's size, displacement unit
        // and base address in this process into the three locals.
        check(
            unsafe {
                ffi::MPI_Win_shared_query(
                    win,
                    0,
                    &mut queried,
                    &mut unit,
                    (&mut base as *mut *mut T).cast::<c_void>(),
                )
            },
            "MPI_Win_shared_query",
        );
        if queried as usize != bytes || (bytes > 0 && unit as usize != size) {
            failed |= SIZE;
        }
    }
    if len > 0 && (base.is_null() || !(base as usize).is_multiple_of(align_of::<T>())) {
        failed |= MISALIGNED;
    }
    let mut model: *mut c_int = ptr::null_mut();
    let mut found: c_int = 0;
    // SAFETY: `MPI_Win_get_attr` with the predefined key `MPI_WIN_MODEL` writes a pointer to an int,
    // owned by MPI and valid while the window lives, into `model`, and whether the attribute is set
    // into `found`.
    check(
        unsafe {
            ffi::MPI_Win_get_attr(
                win,
                ffi::MPI_WIN_MODEL as c_int,
                (&mut model as *mut *mut c_int).cast::<c_void>(),
                &mut found,
            )
        },
        "MPI_Win_get_attr",
    );
    // SAFETY: when `found` is set, `model` points to MPI's int for this window (above).
    if found == 0 || model.is_null() || unsafe { *model } != ffi::MPI_WIN_UNIFIED as c_int {
        failed |= SEPARATE;
    }
    let mut any = 0u32;
    node.all_reduce_into(&failed, &mut any, SystemOperation::bitwise_or());
    if any != 0 {
        free(&mut win);
        return Err(WindowError::Unshared {
            size: any & SIZE != 0,
            misaligned: any & MISALIGNED != 0,
            separate: any & SEPARATE != 0,
        });
    }

    // Step 4.
    // SAFETY: a passive epoch on every rank of the window, which exists; `MPI_MODE_NOCHECK` because
    // no rank takes a conflicting lock (no rank locks this window otherwise).
    check(
        unsafe { ffi::MPI_Win_lock_all(ffi::MPI_MODE_NOCHECK as c_int, win) },
        "MPI_Win_lock_all",
    );
    if leader {
        if len == 0 {
            fill(&mut []);
        } else {
            // SAFETY: `base` is this process's allocation of `len * size_of::<T>()` bytes, aligned for
            // `T` (checked above); the bit pattern of zeros is a value of every `Plain` type, so after
            // `write_bytes` the slice is initialised. No other reference to the memory exists: the
            // other ranks read only after the barrier below, and the slice ends with `fill`.
            let values = unsafe {
                ptr::write_bytes(base, 0, len);
                std::slice::from_raw_parts_mut(base, len)
            };
            fill(values);
        }
    }
    // SAFETY: `MPI_Win_sync` on the window, inside the epoch opened above.
    check(unsafe { ffi::MPI_Win_sync(win) }, "MPI_Win_sync");
    node.barrier();
    // SAFETY: as above.
    check(unsafe { ffi::MPI_Win_sync(win) }, "MPI_Win_sync");
    // SAFETY: closes the epoch `MPI_Win_lock_all` opened on this window.
    check(
        unsafe { ffi::MPI_Win_unlock_all(win) },
        "MPI_Win_unlock_all",
    );

    Ok(NodeWindow {
        win,
        base: if len == 0 { ptr::dangling() } else { base },
        len,
        leader,
    })
}
