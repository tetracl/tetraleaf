//! The FFI of MPI's shared windows: [`NodeWindow`] and its allocation (Helmholtz CH8.0a), and the
//! writable [`NodeBuffer`] (Helmholtz CH8.0c2a; its life in its type documentation).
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
//! 5. Reads only, each through a guard ([`NodeWindow::read`], [`WindowRead`]; or the owned
//!    [`NodeWindow::read_arc`], [`SharedRead`], Helmholtz CH8.0b) that hands out `&[T]` for as long as
//!    it lives; nothing writes the window again.
//! 6. The drop: `MPI_Win_free`, collective over the node, which returns on no rank before every rank
//!    of the node has called it (MPI-3.1 §11.2.5), so the leader's memory outlives every reader's
//!    slice, each of which borrows its own rank's window.
//!
//! A [`NodeBuffer`] differs in steps 2, 4 and 5: every rank allocates a segment of its own (the
//! lengths all-gathered, the segments checked to lie one after another), each rank zeroes its own, and
//! it is written again, by every rank in its own segment, in a collective [`NodeBuffer::write`]
//! (an epoch, `MPI_Win_sync`, the barrier, `MPI_Win_sync`, the writes, then the same again), never
//! while any rank of the node reads. It holds a duplicate of the node's communicator for those
//! barriers.
//!
//! # Finalisation
//!
//! `MPI_Finalize` frees the windows left, and rsmpi's `Universe`, whose drop calls it, bounds no
//! lifetime, so the types alone cannot keep a read from outliving the memory. The guard closes that at
//! run time (Helmholtz CH8.0a, question 1 of its PR). Before the first window this module puts an
//! attribute on `MPI_COMM_SELF` whose delete callback MPI calls first in `MPI_Finalize`, before any
//! other part of MPI is affected (MPI-3.1 §8.7.1). The callback marks the process as finalising and
//! then counts the live guards: with any live it aborts the process, before MPI frees a window.
//! [`NodeWindow::read`] counts its guard first and then reads the mark: if the process is finalising it
//! panics before forming a slice. Both orders are sequentially consistent, so of a guard taken and a
//! finalisation begun at the same time at least one sees the other: the read panics, or the process
//! aborts, and no slice is read after its memory is freed. A guard that is leaked
//! (`std::mem::forget`) stays counted: the finalisation then aborts.

#![allow(unsafe_code)]

use std::ffi::{c_int, c_void};
use std::fmt;
use std::mem::{ManuallyDrop, align_of, size_of};
use std::ops::Deref;
use std::ptr;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::{Arc, Once};

use mpi::collective::SystemOperation;
use mpi::environment::{Threading, is_finalized, threading_support};
use mpi::ffi;
use mpi::raw::AsRaw;
use mpi::topology::SimpleCommunicator;
use mpi::traits::{Communicator, CommunicatorCollectives};
use thiserror::Error;

mod sealed {
    /// Seals [`Plain`](super::Plain): its implementations are this module's.
    pub trait Sealed {}
}

/// The values a [`NodeWindow`] holds: plain numbers without padding, for which the bit pattern of
/// all zeros is a value and every bit pattern MPI's memory can hold after a write of one is that
/// value. Sealed: implemented for `f32`, `f64`, `u8`, `u32`, `u64`, `i32`, `i64` and `usize`, and for
/// `num_complex::Complex<f32>` and `Complex<f64>` (`#[repr(C)]`: two floats, no padding; Helmholtz
/// CH8.0c1, the diagonal form's transfer functions).
pub trait Plain: Copy + Send + Sync + 'static + sealed::Sealed {}

macro_rules! plain {
    ($($t:ty),*) => {
        $(
            impl sealed::Sealed for $t {}
            impl Plain for $t {}
        )*
    };
}

plain!(
    f32,
    f64,
    u8,
    u32,
    u64,
    i32,
    i64,
    usize,
    num_complex::Complex<f32>,
    num_complex::Complex<f64>
);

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
        /// The leader's memory is not aligned for the values (or a [`NodeBuffer`]'s segments do
        /// not lie one after another).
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
/// Its values are read through a guard, [`read`](Self::read); they never change. Dropping it is collective over the node
/// ([crate documentation](crate), "Collectives"): every rank of the node drops its windows in the
/// same order, on a thread that may call MPI (the main thread, or any under `Threading::Multiple`;
/// the drop panics before calling MPI otherwise). A window dropped while its thread panics aborts
/// the process rather than wait in `MPI_Win_free` for ranks that may never come (Helmholtz CH8.0b). Drop every window before the MPI universe
/// (`MPI_Finalize` frees the windows left): a read begun after finalisation panics, a finalisation
/// with a read guard alive aborts the process (module documentation, "Finalisation"), and a window
/// dropped after finalisation frees nothing.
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
// `allocate` returns, so `&NodeWindow` on several threads only reads, through guards that count
// themselves atomically (`Sync`). Moving one to another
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

    /// A guard that reads the window's values as `&[T]` for as long as it lives. Any thread may take
    /// one; it costs two atomic operations, so take one per level call, not per value.
    ///
    /// Panics if `MPI_Finalize` has begun (it frees the window). While a guard lives, a finalisation
    /// aborts the process (module documentation, "Finalisation"): drop the guards, and the windows,
    /// before the MPI universe.
    pub fn read(&self) -> WindowRead<'_, T> {
        begin_read();
        WindowRead { window: self }
    }

    /// An owned guard: [`read`](Self::read)'s, holding the window by `Arc` rather than borrowing it,
    /// so that a table can hold its values for as long as the table lives and read them with no
    /// guard per call (Helmholtz CH8.0b). It counts as a live guard for its whole life: drop it, and
    /// whatever holds it, before the MPI universe, or the finalisation aborts the process. The last
    /// `Arc` of the window may be the guard's: dropping the guard then drops the window, a collective
    /// over the node, on a thread that may call MPI.
    ///
    /// Panics if `MPI_Finalize` has begun.
    pub fn read_arc(self: &Arc<Self>) -> SharedRead<T> {
        begin_read();
        SharedRead {
            window: Arc::clone(self),
        }
    }

    /// The window's values, for a guard's `deref` alone: the caller holds one count in [`READERS`]
    /// taken by [`begin_read`] for at least as long as the slice lives.
    fn counted_values(&self) -> &[T] {
        if self.len == 0 {
            return &[];
        }
        // SAFETY: `base` is the leader's memory, mapped into this process by MPI and checked in
        // `allocate` (step 3) to hold `len * size_of::<T>()` bytes, aligned for `T`; every value was
        // written before the barrier of step 4 (zeros, then `fill`) and nothing writes it after, so
        // the slice is initialised and never aliased by a `&mut`. The two callers are the guards'
        // `deref`s, whose slices borrow the guard: a `WindowRead` borrows the window, a `SharedRead`
        // holds an `Arc` of it, so either way the slice ends before `MPI_Win_free` in the window's
        // drop, and before any `MPI_Finalize`: the guard is counted in `READERS` and saw `FINALISING`
        // unset after counting itself, so a finalisation begun since aborts the process in
        // `on_finalize` before MPI frees the memory (module documentation, "Finalisation").
        unsafe { std::slice::from_raw_parts(self.base, self.len) }
    }
}

/// Counts a new guard in [`READERS`], then panics if the process is finalising (module
/// documentation, "Finalisation"), uncounting it first.
fn begin_read() {
    READERS.fetch_add(1, Ordering::SeqCst);
    if FINALISING.load(Ordering::SeqCst) {
        READERS.fetch_sub(1, Ordering::SeqCst);
        panic!(
            "a NodeWindow or NodeBuffer is read after MPI_Finalize began, which frees its memory; \
             drop them before the MPI universe"
        );
    }
}

/// A read of a [`NodeWindow`]: its values as `&[T]` ([`NodeWindow::read`]). While one lives,
/// `MPI_Finalize` aborts the process rather than free the window's memory.
pub struct WindowRead<'a, T: Plain> {
    window: &'a NodeWindow<T>,
}

impl<T: Plain> Deref for WindowRead<'_, T> {
    type Target = [T];

    fn deref(&self) -> &[T] {
        self.window.counted_values()
    }
}

impl<T: Plain> Drop for WindowRead<'_, T> {
    fn drop(&mut self) {
        READERS.fetch_sub(1, Ordering::SeqCst);
    }
}

impl<T: Plain> fmt::Debug for WindowRead<'_, T> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("WindowRead")
            .field("window", self.window)
            .finish()
    }
}

/// An owned read of a [`NodeWindow`] ([`NodeWindow::read_arc`]): its values as `&[T]` for as long as
/// it lives, the window held by `Arc`. While one lives, `MPI_Finalize` aborts the process rather than
/// free the window's memory.
pub struct SharedRead<T: Plain> {
    window: Arc<NodeWindow<T>>,
}

impl<T: Plain> SharedRead<T> {
    /// The window it reads.
    pub fn window(&self) -> &NodeWindow<T> {
        &self.window
    }
}

impl<T: Plain> Deref for SharedRead<T> {
    type Target = [T];

    fn deref(&self) -> &[T] {
        self.window.counted_values()
    }
}

impl<T: Plain> Drop for SharedRead<T> {
    fn drop(&mut self) {
        // Uncounted before the field's `Arc` drops, which may free the window.
        READERS.fetch_sub(1, Ordering::SeqCst);
    }
}

impl<T: Plain> fmt::Debug for SharedRead<T> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("SharedRead")
            .field("window", &*self.window)
            .finish()
    }
}

/// The live guards of the process ([`WindowRead`] and [`SharedRead`]).
static READERS: AtomicUsize = AtomicUsize::new(0);
/// Set by [`on_finalize`] when `MPI_Finalize` begins.
static FINALISING: AtomicBool = AtomicBool::new(false);
/// The attribute of `MPI_COMM_SELF` whose delete callback is [`on_finalize`], put once per process.
static WATCH_FINALIZE: Once = Once::new();

/// Puts the attribute whose delete callback is [`on_finalize`] on `MPI_COMM_SELF`, once per process:
/// before the first window exists (`allocate` calls it on every rank first).
fn watch_finalize() {
    WATCH_FINALIZE.call_once(|| {
        let mut keyval: c_int = 0;
        // SAFETY: two callbacks of the types MPI declares (`no_copy` and `on_finalize`, both
        // `extern "C"`, neither unwinding), an out-pointer to a local int for the key, and no extra
        // state. MPI is initialised (`allocate` runs inside a communicator's collective).
        check(
            unsafe {
                ffi::MPI_Comm_create_keyval(
                    Some(no_copy),
                    Some(on_finalize),
                    &mut keyval,
                    ptr::null_mut(),
                )
            },
            "MPI_Comm_create_keyval",
        );
        // SAFETY: reads MPI's constant handle of `MPI_COMM_SELF`, a static that `mpi-sys` initialises
        // and nothing writes, and sets the key just created on it with no value (the callback reads
        // none).
        check(
            unsafe { ffi::MPI_Comm_set_attr(ffi::RSMPI_COMM_SELF, keyval, ptr::null_mut()) },
            "MPI_Comm_set_attr",
        );
    });
}

/// The attribute's copy callback: never copied (`MPI_COMM_NULL_COPY_FN`'s behaviour, written out so
/// that no constant of the implementation is needed).
///
/// # Safety
/// Called by MPI only, with `flag` pointing to an int it owns.
unsafe extern "C" fn no_copy(
    _comm: ffi::MPI_Comm,
    _keyval: c_int,
    _extra: *mut c_void,
    _value_in: *mut c_void,
    _value_out: *mut c_void,
    flag: *mut c_int,
) -> c_int {
    // SAFETY: MPI passes a valid pointer to its flag; 0 tells it not to copy the attribute.
    unsafe { *flag = 0 };
    ffi::MPI_SUCCESS as c_int
}

/// The attribute's delete callback, which `MPI_Finalize` calls first (module documentation,
/// "Finalisation"): marks the process as finalising, then aborts it if any read guard is alive.
///
/// # Safety
/// Called by MPI only. It reads no argument.
unsafe extern "C" fn on_finalize(
    _comm: ffi::MPI_Comm,
    _keyval: c_int,
    _value: *mut c_void,
    _extra: *mut c_void,
) -> c_int {
    FINALISING.store(true, Ordering::SeqCst);
    let readers = READERS.load(Ordering::SeqCst);
    if readers != 0 {
        eprintln!(
            "tetraleaf-node: MPI_Finalize began while {readers} NodeWindow or NodeBuffer read \
             guard(s) or write(s) were alive; aborting before MPI frees the windows they read"
        );
        std::process::abort();
    }
    ffi::MPI_SUCCESS as c_int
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
        // A window dropped while this thread unwinds from a panic (Helmholtz CH8.0b): the panic is
        // most likely this rank's alone, so `MPI_Win_free` would wait for the node's other ranks
        // for ever, and they for this one in whatever collective they reached. Abort instead, so
        // that the launcher ends the job with this panic's message above.
        if std::thread::panicking() {
            eprintln!(
                "tetraleaf-node: a NodeWindow is dropped while its thread panics; aborting rather \
                 than wait in MPI_Win_free, a collective the node's other ranks may never reach"
            );
            std::process::abort();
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
    watch_finalize();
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

/// Values of `T` in one window of MPI's shared memory on a node, each rank of the node owning a
/// segment of its own that it alone writes, and every rank reading every segment
/// ([`Node::buffer`](crate::Node::buffer); Helmholtz CH8.0c2a, the diagonal form's source signatures
/// once per node). The writable counterpart of [`NodeWindow`]: values that change during a run, such
/// as those of every evaluation.
///
/// The segments lie one after another in node rank order (MPI's default allocation, checked when the
/// buffer is made), so a read sees every segment as one slice ([`read`](Self::read)) and segment r at
/// [`segment`](Self::segment)`(r)`.
///
/// # Writes and reads
///
/// [`write`](Self::write) is collective over the node: every rank of the node calls it, at the same
/// point, and each writes its own segment alone. It takes the buffer mutably, so while a rank writes
/// it holds no read guard, and since every rank enters it before any writes (a barrier), no rank of
/// the node reads while another writes; a second barrier makes every write visible before any rank
/// reads again. Reads go through a guard counted as [`NodeWindow`]'s ([`BufferRead`]; there is no
/// owned guard): a read begun after `MPI_Finalize` began panics, and a finalisation with a guard alive
/// aborts the process (module documentation, "Finalisation").
///
/// Dropping it is collective over the node and runs on a thread that may call MPI, as a
/// [`NodeWindow`]'s, and aborts the process if its thread panics.
pub struct NodeBuffer<T: Plain> {
    /// The window's handle, `MPI_WIN_NULL` once freed.
    win: ffi::MPI_Win,
    /// The node's communicator, duplicated for the writes' barriers; freed in the drop (never after
    /// finalisation).
    comm: ManuallyDrop<SimpleCommunicator>,
    /// The first value of segment 0 in this process; dangling (never read) when the buffer is empty.
    base: *mut T,
    /// The first value of each rank's segment, and the buffer's length last.
    starts: Vec<usize>,
    /// This rank's rank on the node.
    rank: usize,
}

// SAFETY: a `NodeBuffer` is a window handle, a communicator and a pointer to shared memory. Through
// `&NodeBuffer` it is only read, by counted guards, and memory is written only through `write`, which
// takes it mutably (so no guard of this rank is alive) and runs between two barriers of the node, so no
// rank reads while any rank writes (`Sync`). Moving it to another thread (`Send`) moves where its
// writes and drop run; both check that MPI may be called there and panic before any MPI call otherwise.
unsafe impl<T: Plain> Send for NodeBuffer<T> {}
// SAFETY: see `Send` above.
unsafe impl<T: Plain> Sync for NodeBuffer<T> {}

impl<T: Plain> NodeBuffer<T> {
    /// The values in the buffer, every segment's.
    pub fn len(&self) -> usize {
        self.starts[self.starts.len() - 1]
    }

    /// Whether the buffer holds no value on any rank.
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// The values of rank r's segment, as positions in [`read`](Self::read)'s slice.
    ///
    /// # Panics
    ///
    /// If r is not a rank of the node.
    pub fn segment(&self, rank: usize) -> std::ops::Range<usize> {
        self.starts[rank]..self.starts[rank + 1]
    }

    /// The buffer's bytes, once on the node: the same on every rank of the node.
    pub fn bytes(&self) -> usize {
        self.len() * size_of::<T>()
    }

    /// The bytes this rank allocated: its own segment's.
    pub fn bytes_on_rank(&self) -> usize {
        self.segment(self.rank).len() * size_of::<T>()
    }

    /// Writes this rank's segment: collective over the node (type documentation, "Writes and
    /// reads"). Every rank of the node calls it; `f` gets this rank's segment alone (empty if it
    /// owns none) with the values it last held, and when this returns on any rank every rank's
    /// writes are visible to its reads. `f` may use threads that do not call MPI.
    ///
    /// Panics before any MPI call if this thread may not call MPI (the main thread, or any under
    /// `Threading::Multiple`) or `MPI_Finalize` has begun. `f` must not panic: the node's other
    /// ranks would wait in a barrier (the buffer's drop while panicking then aborts the process).
    pub fn write(&mut self, f: impl FnOnce(&mut [T])) {
        assert!(
            may_call_mpi(),
            "a NodeBuffer is written on a thread that may not call MPI; its write is collective"
        );
        // Counted as a guard for the write's life, so that a finalisation begun meanwhile (on
        // another thread under `Threading::Multiple`) aborts before MPI frees the memory; panics
        // first if it has begun.
        begin_read();
        let _counted = Counted;
        let win = self.win;
        // SAFETY: a passive epoch on every rank of the window, which exists; `MPI_MODE_NOCHECK`
        // because no rank takes a conflicting lock (no rank locks this window otherwise).
        check(
            unsafe { ffi::MPI_Win_lock_all(ffi::MPI_MODE_NOCHECK as c_int, win) },
            "MPI_Win_lock_all",
        );
        // Every rank's reads of the last write end before any rank writes: each rank entered this
        // call mutably, so it holds no guard, and the barrier waits for every rank.
        sync(win);
        self.comm.barrier();
        sync(win);
        let own = self.segment(self.rank);
        if !own.is_empty() {
            // SAFETY: segment `rank` of the buffer, checked in `allocate_buffer` to lie in this
            // rank's allocation at `base + start` (contiguous, aligned for `T`, `len` values), and
            // initialised (zeroed there, and since written only with values of `T`). No other
            // reference to it exists: this rank holds no guard (`&mut self`), every other rank reads
            // nothing until the barrier below and writes only its own segment, and the slice ends
            // with `f`.
            let values = unsafe {
                std::slice::from_raw_parts_mut(self.base.add(own.start), own.end - own.start)
            };
            f(values);
        } else {
            f(&mut []);
        }
        // The stores reach the memory before the barrier, and every rank's loads after it see them
        // (MPI-3.1 §11.7, the unified model's example of a shared window).
        sync(win);
        self.comm.barrier();
        sync(win);
        // SAFETY: closes the epoch `MPI_Win_lock_all` opened on this window.
        check(
            unsafe { ffi::MPI_Win_unlock_all(win) },
            "MPI_Win_unlock_all",
        );
    }

    /// A guard that reads every segment as one `&[T]` for as long as it lives, segment r at
    /// [`segment`](Self::segment)`(r)`. Any thread may take one; take one per level call, not per
    /// value.
    ///
    /// Panics if `MPI_Finalize` has begun. While a guard lives, a finalisation aborts the process.
    pub fn read(&self) -> BufferRead<'_, T> {
        begin_read();
        BufferRead { buffer: self }
    }

    /// The buffer's values, for the guard's `deref` alone: the caller holds one count in
    /// [`READERS`] taken by [`begin_read`] for at least as long as the slice lives.
    fn counted_values(&self) -> &[T] {
        if self.is_empty() {
            return &[];
        }
        // SAFETY: `base` is segment 0's first value in this process, and the segments lie one after
        // another there (checked in `allocate_buffer`), `len` values in all, aligned for `T` and
        // initialised (zeroed, then written only with values of `T`). Memory is written only inside
        // `write`, which takes the buffer mutably on its rank and on every other rank runs between
        // barriers that this rank's `write` must also reach: this guard borrows the buffer, so this
        // rank cannot enter `write` while the slice lives, and no other rank writes until it does.
        // The slice ends before `MPI_Win_free` (the guard borrows the buffer) and before any
        // `MPI_Finalize` (the guard is counted, module documentation, "Finalisation").
        unsafe { std::slice::from_raw_parts(self.base, self.len()) }
    }
}

/// A count in [`READERS`] taken by [`begin_read`], given back when it drops.
struct Counted;

impl Drop for Counted {
    fn drop(&mut self) {
        READERS.fetch_sub(1, Ordering::SeqCst);
    }
}

/// `MPI_Win_sync` on `win`, inside an epoch.
fn sync(win: ffi::MPI_Win) {
    // SAFETY: `MPI_Win_sync` on a window that exists, inside the epoch its caller opened.
    check(unsafe { ffi::MPI_Win_sync(win) }, "MPI_Win_sync");
}

/// A read of a [`NodeBuffer`]: every segment as `&[T]` ([`NodeBuffer::read`]). While one lives,
/// `MPI_Finalize` aborts the process rather than free the buffer's memory, and this rank cannot write
/// the buffer.
pub struct BufferRead<'a, T: Plain> {
    buffer: &'a NodeBuffer<T>,
}

impl<T: Plain> Deref for BufferRead<'_, T> {
    type Target = [T];

    fn deref(&self) -> &[T] {
        self.buffer.counted_values()
    }
}

impl<T: Plain> Drop for BufferRead<'_, T> {
    fn drop(&mut self) {
        READERS.fetch_sub(1, Ordering::SeqCst);
    }
}

impl<T: Plain> fmt::Debug for BufferRead<'_, T> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("BufferRead")
            .field("buffer", self.buffer)
            .finish()
    }
}

impl<T: Plain> fmt::Debug for NodeBuffer<T> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("NodeBuffer")
            .field("len", &self.len())
            .field("segment", &self.segment(self.rank))
            .field("rank", &self.rank)
            .finish()
    }
}

impl<T: Plain> Drop for NodeBuffer<T> {
    fn drop(&mut self) {
        if is_finalized() {
            // MPI freed the window and the communicator; neither is touched again.
            return;
        }
        if std::thread::panicking() {
            eprintln!(
                "tetraleaf-node: a NodeBuffer is dropped while its thread panics; aborting rather \
                 than wait in MPI_Win_free, a collective the node's other ranks may never reach"
            );
            std::process::abort();
        }
        assert!(
            may_call_mpi(),
            "a NodeBuffer is dropped on a thread that may not call MPI; its drop is collective \
             (MPI_Win_free) and runs on the thread that calls MPI"
        );
        free(&mut self.win);
        // SAFETY: dropped once, here, after the window made on it is freed; never used again.
        unsafe { ManuallyDrop::drop(&mut self.comm) };
    }
}

/// A failed check of a buffer's segments (`allocate_buffer`): a segment not after the one before.
const SCATTERED: u32 = 8;

/// [`Node::buffer`](crate::Node::buffer): the window, each rank `len` values of its own (type
/// documentation of [`NodeBuffer`]).
pub(crate) fn allocate_buffer<T: Plain>(
    node: &SimpleCommunicator,
    len: usize,
) -> Result<NodeBuffer<T>, WindowError> {
    watch_finalize();
    let comm = node.duplicate();
    let rank = comm.rank() as usize;
    // Every rank's length, so every rank knows every segment.
    let mut lengths = vec![0u64; comm.size() as usize];
    comm.all_gather_into(&(len as u64), &mut lengths[..]);
    let mut starts = Vec::with_capacity(lengths.len() + 1);
    let mut total = 0usize;
    let mut overflow = false;
    for &l in &lengths {
        starts.push(total);
        match total.checked_add(l as usize) {
            Some(t) => total = t,
            None => overflow = true,
        }
    }
    starts.push(total);
    let size = size_of::<T>();
    // The same answer on every rank (the lengths are every rank's).
    let fits = !overflow
        && total
            .checked_mul(size)
            .is_some_and(|bytes| bytes <= ffi::MPI_Aint::MAX as usize);
    if !fits {
        return Err(WindowError::TooLarge { len: total, size });
    }

    // SAFETY: reads MPI's constant null window, a static that `mpi-sys` initialises and nothing
    // writes; `allocate_shared` overwrites it.
    let mut win: ffi::MPI_Win = unsafe { ffi::RSMPI_WIN_NULL };
    let mut own: *mut T = ptr::null_mut();
    // SAFETY: as in `allocate`: a byte count within `MPI_Aint` (this rank's segment, at most the
    // total checked above), the displacement unit of `T`, MPI's null info, a communicator of the node's
    // ranks (a duplicate of `split_shared`'s) and two out-pointers to locals of the types MPI writes.
    // Every rank of the node calls this at the same point (`Node::buffer` is collective).
    check(
        unsafe {
            ffi::MPI_Win_allocate_shared(
                (len * size) as ffi::MPI_Aint,
                size as c_int,
                ffi::RSMPI_INFO_NULL,
                comm.as_raw(),
                (&mut own as *mut *mut T).cast::<c_void>(),
                &mut win,
            )
        },
        "MPI_Win_allocate_shared",
    );

    // Every segment in this process: the first non-empty one gives segment 0's address, and every
    // non-empty one must lie at its start after it.
    let mut failed = 0u32;
    let mut base: Option<usize> = None;
    for (r, &l) in lengths.iter().enumerate() {
        if l == 0 {
            continue;
        }
        let mut queried: ffi::MPI_Aint = 0;
        let mut unit: c_int = 0;
        let mut address: *mut T = ptr::null_mut();
        // SAFETY: `win` is the window just allocated and `r` a rank of its communicator; MPI writes
        // that rank's size, displacement unit and base address in this process into the locals.
        check(
            unsafe {
                ffi::MPI_Win_shared_query(
                    win,
                    r as c_int,
                    &mut queried,
                    &mut unit,
                    (&mut address as *mut *mut T).cast::<c_void>(),
                )
            },
            "MPI_Win_shared_query",
        );
        if queried as usize != l as usize * size || unit as usize != size {
            failed |= SIZE;
        }
        let address = address as usize;
        if address == 0 || !address.is_multiple_of(align_of::<T>()) {
            failed |= MISALIGNED;
            continue;
        }
        let start = starts[r] * size;
        match base {
            None => base = address.checked_sub(start),
            Some(b) if b + start != address => failed |= SCATTERED,
            Some(_) => {}
        }
        if base.is_none() {
            failed |= SCATTERED;
        }
    }
    if len > 0 && base.is_some_and(|b| b + starts[rank] * size != own as usize) {
        failed |= SCATTERED;
    }
    let mut model: *mut c_int = ptr::null_mut();
    let mut found: c_int = 0;
    // SAFETY: as in `allocate`: the predefined key `MPI_WIN_MODEL` writes a pointer to MPI's int for
    // this window into `model`, and whether the attribute is set into `found`.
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
    comm.all_reduce_into(&failed, &mut any, SystemOperation::bitwise_or());
    if any != 0 {
        free(&mut win);
        return Err(WindowError::Unshared {
            size: any & SIZE != 0,
            misaligned: any & (MISALIGNED | SCATTERED) != 0,
            separate: any & SEPARATE != 0,
        });
    }

    // Each rank zeroes its own segment (MPI leaves the memory uninitialised); then every rank sees
    // every segment's zeros, as in `allocate`'s step 4.
    // SAFETY: a passive epoch on every rank of the window, which exists; no conflicting lock.
    check(
        unsafe { ffi::MPI_Win_lock_all(ffi::MPI_MODE_NOCHECK as c_int, win) },
        "MPI_Win_lock_all",
    );
    if len > 0 {
        // SAFETY: `own` is this rank's allocation of `len * size_of::<T>()` bytes, aligned for `T`
        // (checked above); no other rank reads it before the barrier below.
        unsafe { ptr::write_bytes(own, 0, len) };
    }
    sync(win);
    comm.barrier();
    sync(win);
    // SAFETY: closes the epoch opened above.
    check(
        unsafe { ffi::MPI_Win_unlock_all(win) },
        "MPI_Win_unlock_all",
    );

    Ok(NodeBuffer {
        win,
        comm: ManuallyDrop::new(comm),
        base: base.map_or(ptr::dangling_mut(), |b| b as *mut T),
        starts,
        rank,
    })
}
