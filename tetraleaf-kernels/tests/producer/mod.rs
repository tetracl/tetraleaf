// The standalone producer of the Tetrabridge M2 fixture: below this header an unchanged copy of
// `integration/src/producer.rs` of github.com/tetracl/tetrabridge at revision
// 946e5e7ea9282f8468e295f26ad9718ad6f73420 (ADR-0004). Change it there first, then copy it again.

//! A producer without a library behind it: it owns allocations, lends views of them, and computes
//! on them with kernels of its own. Tetraleaf's M2.T5 copies this file.

use core::marker::PhantomData;
use core::ops::Range;
use std::panic::{AssertUnwindSafe, catch_unwind, resume_unwind};

use cubecl::future::reader::read_sync;
use cubecl::prelude::*;
use cubecl::server::Handle;
use tetrabridge::{AllocationId, BufferView, BufferViewMut, Context, Error, Scalar};

/// The value of every element that no kernel has written.
pub const GUARD: i64 = 777;

/// Units of a cube in the launches of this file.
const UNITS: u32 = 64;

/// The element types of an exchange: `f32`, `u32`, and `f64` on a device that has it.
pub trait Element: Scalar + Numeric + CubeElement {}
impl<T: Scalar + Numeric + CubeElement> Element for T {}

/// An allocation of the producer: `len` elements that it lends, then padding up to `capacity`.
///
/// No handle of the allocation leaves this type, except inside a view while [`lend`] runs.
/// Each method that launches a kernel waits for it, so no work is pending between two calls.
pub struct Buffer<T: Element> {
    ctx: Context,
    handle: Handle,
    id: AllocationId,
    len: usize,
    capacity: usize,
    _element: PhantomData<T>,
}

impl<T: Element> Buffer<T> {
    /// Allocate `capacity` elements and set all of them, padding included, to [`GUARD`].
    ///
    /// # Errors
    /// [`Error::OutOfBounds`] if `len` exceeds `capacity`, [`Error::Overflow`] if the size does,
    /// and the errors of the launch.
    pub fn guarded(ctx: &Context, len: usize, capacity: usize) -> Result<Self, Error> {
        if len > capacity {
            return Err(Error::OutOfBounds {
                offset: 0,
                len,
                limit: capacity,
            });
        }
        let bytes = capacity.checked_mul(T::BYTE_SIZE).ok_or(Error::Overflow)?;
        let mut buffer = Self {
            ctx: ctx.clone(),
            handle: ctx.client().empty(bytes),
            id: AllocationId::new(),
            len: capacity,
            capacity,
            _element: PhantomData,
        };
        buffer.launch(0..capacity, |client, count, out, offset, len| {
            fill::launch::<T>(client, count, CubeDim::new_1d(UNITS), out, offset, len);
        })?;
        buffer.len = len;
        Ok(buffer)
    }

    /// Set element `range.start + i` to `i + 1`. As `f32` that is exact for up to 2^24 elements.
    ///
    /// # Errors
    /// Those of the view of `range` and of the launch.
    pub fn write_sequence(&mut self, range: Range<usize>) -> Result<(), Error> {
        self.launch(range, |client, count, out, offset, len| {
            write_sequence::launch::<T>(client, count, CubeDim::new_1d(UNITS), out, offset, len);
        })
    }

    /// Double each element of `range` in place.
    ///
    /// # Errors
    /// Those of the view of `range` and of the launch.
    pub fn double(&mut self, range: Range<usize>) -> Result<(), Error> {
        self.launch(range, |client, count, out, offset, len| {
            double::launch::<T>(client, count, CubeDim::new_1d(UNITS), out, offset, len);
        })
    }

    /// Download the allocation with its padding, as bytes, so that a comparison has no tolerance.
    ///
    /// # Errors
    /// [`Error::RuntimeFailure`] if the download fails or a kernel never wrote the allocation.
    pub fn read_bits(&self) -> Result<Vec<u8>, Error> {
        let bytes = self.ctx.client().read_one(self.handle.clone());
        Ok(bytes.map_err(runtime_failure)?.to_vec())
    }

    fn view(&self) -> Result<BufferView<'_, T>, Error> {
        // SAFETY: the root handle of an allocation of `ctx` that lives as long as `self`, with its
        // one ID. `guarded` has set all elements. Writers need `&mut self` and are waited for.
        unsafe {
            BufferView::from_handle(&self.ctx, &self.handle, self.id, self.len, self.capacity)
        }
    }

    fn view_mut(&mut self) -> Result<BufferViewMut<'_, T>, Error> {
        let (len, capacity) = (self.len, self.capacity);
        // SAFETY: as in `view`. `&mut self` excludes every other access through this type, and no
        // work is pending. No alias of the handle exists outside it: a caller of `lend` ensures that
        // for its consumer.
        unsafe { BufferViewMut::from_handle(&self.ctx, &mut self.handle, self.id, len, capacity) }
    }

    /// Launch a kernel over `range`, unless that is empty, and wait for it.
    fn launch(
        &mut self,
        range: Range<usize>,
        kernel: impl FnOnce(&cubecl::client::Client, CubeCount, BufferArg, u32, u32),
    ) -> Result<(), Error> {
        let ctx = self.ctx.clone();
        let mut view = self.view_mut()?;
        let mut view = view.slice_mut(range)?;
        let binding = view.binding_mut()?;
        if binding.is_empty() {
            return Ok(());
        }
        let len = u32::try_from(binding.len()).map_err(|_| Error::Overflow)?;
        // SAFETY: the handle is live and as long as the binding. The kernels of this file access
        // `len` elements from the offset on, which are those of the view.
        let out =
            unsafe { BufferArg::from_raw_parts(binding.kernel_handle(), binding.binding_len()) };
        let count = CubeCount::Static(len.div_ceil(UNITS), 1, 1);
        kernel(ctx.client(), count, out, binding.offset_as()?, len);
        finish(&ctx, &[&self.handle])
    }
}

/// Lend all of `src` for reading and all of `dst` for writing to `consumer`, and wait for its work.
///
/// The consumer need not wait itself. The wait also happens if it returns an error or panics,
/// because it may have launched something before.
///
/// # Safety
/// For each view it gets, and everything it derives from one, `consumer` must
/// - submit every access before it returns or panics, through the context of the view, on this
///   thread and on its current CubeCL stream (see [`Context`]);
/// - not write `src`, and access no element outside the views;
/// - keep no handle that it takes from a binding, and no clone of one.
///
/// # Panics
/// If the consumer panics, after the wait. A failure of its work is not reported then.
///
/// # Errors
/// The error of the consumer, else [`Error::RuntimeFailure`] if its work failed, or a kernel that
/// writes one of the buffers could not be launched.
pub unsafe fn lend<T: Element>(
    src: &Buffer<T>,
    dst: &mut Buffer<T>,
    consumer: impl FnOnce(BufferView<'_, T>, BufferViewMut<'_, T>) -> Result<(), Error>,
) -> Result<(), Error> {
    let (from, to) = (src.view()?, dst.view_mut()?);
    let outcome = catch_unwind(AssertUnwindSafe(|| consumer(from, to)));
    // Each on its own context. They differ if the consumer is expected to refuse the pair.
    let finished = finish(&src.ctx, &[&src.handle]).and(finish(&dst.ctx, &[&dst.handle]));
    outcome
        .unwrap_or_else(|panic| resume_unwind(panic))
        .and(finished)
}

/// Wait for the work on `ctx`, then ask for the kernels that should have written `handles`.
///
/// [`Context::sync`] does not report a kernel that failed to launch. CubeCL reports it on the
/// buffers the kernel never wrote, and only the owner knows which these are.
fn finish(ctx: &Context, handles: &[&Handle]) -> Result<(), Error> {
    ctx.sync()?;
    read_sync(ctx.client().sync_buffers(handles.iter().copied())).map_err(runtime_failure)
}

fn runtime_failure(err: impl std::fmt::Display) -> Error {
    Error::RuntimeFailure(err.to_string())
}

#[cube(launch)]
fn fill<N: Numeric>(out: &mut [N], offset: u32, len: u32) {
    if ABSOLUTE_POS < len as usize {
        out[offset as usize + ABSOLUTE_POS] = N::from_int(GUARD);
    }
}

#[cube(launch)]
fn write_sequence<N: Numeric>(out: &mut [N], offset: u32, len: u32) {
    if ABSOLUTE_POS < len as usize {
        out[offset as usize + ABSOLUTE_POS] = N::cast_from(ABSOLUTE_POS + 1);
    }
}

#[cube(launch)]
fn double<N: Numeric>(out: &mut [N], offset: u32, len: u32) {
    if ABSOLUTE_POS < len as usize {
        let i = offset as usize + ABSOLUTE_POS;
        out[i] = out[i] + out[i];
    }
}
