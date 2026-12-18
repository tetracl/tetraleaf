//! The output pass's order and an evaluation's output on the device (Helmholtz CHA.8, moved from
//! `device.rs` unchanged): [`CallerOrder`], [`DeviceOutput`], [`OutputValues`] and the device pass's
//! buffers. Each public item is re-exported at its path in [`device`](super).

use super::*;

/// The caller's order of the targets, for the output pass on the device (Phase 4S T9,
/// [`OutputPass`]): every target's point in leaf order and local leaf, in the caller's
/// order, and two scales per local leaf, 4π r_t and 4π r_t² (CONVENTIONS §3.13,
/// "Output"), as `Fmm` forms them for its host pass. Since Phase 5 T6 `Fmm` passes the
/// received order of the targets the rank owns (leaf order) as the caller's order, and
/// moves the output to the caller's ranks and order after the download.
#[derive(Clone, Copy, Debug)]
pub struct CallerOrder<'a> {
    /// For every target in the caller's order: its point in leaf order.
    pub points: &'a [u32],
    /// For every target in the caller's order: its local leaf.
    pub leaves: &'a [u32],
    /// For every local leaf j: `[2 j]` divides φ̂, `[2 j + 1]` ĝ.
    pub scales: &'a [f64],
}

/// The output of an evaluation, as [`DeviceOperator::read_output`] downloads it: read in
/// place in CubeCL's host memory (Phase 4S T11), borrowing the operator until it is
/// dropped.
#[derive(Debug)]
pub enum DeviceOutput<'a, T> {
    /// The target output in the evaluator's layout, unscaled: the host pass follows.
    LeafOrder {
        /// The target output in the `LeafStore` layout: leaf j's values from o
        /// `offsets[j]`, o values per point.
        values: OutputValues<'a, T>,
        /// The point offsets of the target leaves, `nleaves + 1` of them.
        offsets: &'a [usize],
    },
    /// With the output pass on the device: φ of every target in the caller's order, then
    /// three values of ∇φ per target with gradients, scaled.
    CallerOrder(OutputValues<'a, T>),
}

/// The values of a [`DeviceOutput`]: the evaluation's one download, read in place in
/// CubeCL's host memory (an `tetraleaf_kernels::HostValues`, pinned memory on CUDA), without
/// a copy into a host buffer of the operator (Phase 4S T11, decision 14). Derefs to
/// `&[T]`. It borrows the operator, so it is dropped, and the memory returned to CubeCL's
/// pool, before the next evaluation.
pub struct OutputValues<'a, T> {
    values: Box<dyn Deref<Target = [T]> + 'a>,
}

impl<'a, T: DeviceElement> OutputValues<'a, T> {
    pub(super) fn new(values: HostValues<T>) -> Self {
        Self {
            values: Box::new(values),
        }
    }
}

impl<T> Deref for OutputValues<'_, T> {
    type Target = [T];

    fn deref(&self) -> &[T] {
        &self.values
    }
}

impl<T> fmt::Debug for OutputValues<'_, T> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("OutputValues")
            .field("len", &self.len())
            .finish_non_exhaustive()
    }
}

/// The output pass on the device (Phase 4S T9): the output order, uploaded once, and the
/// buffer of the caller-ordered output, o N_t values.
#[derive(Debug)]
pub(super) struct DevicePass<T: DeviceFloat> {
    pub(super) order: OutputOrder,
    pub(super) values: DeviceBuffer<T>,
}
