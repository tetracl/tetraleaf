//! The kernel-agnostic half of plane-wave M2L on the device, shared by Laplace's
//! [`plane_wave`](super) and the Helmholtz family's
//! [`helmholtz_plane_wave`](crate::helmholtz_plane_wave) (Helmholtz CHA.19a; review
//! 2026-12-16, L16): the validated lists of a level call ([`WaveLists`]), the scratch
//! ([`WaveScratch`]), and the merge and gather steps, which read only those, the source and
//! child shifts and the block length.
//!
//! Each public plan and scratch of the two modules wraps one of these and keeps its own
//! checks (its tables, its layout) and their order; the shared code takes the public type's
//! name for its messages, so every panic reads as before the sharing. A block holds 2w
//! values, the w real parts and then the w imaginary parts (Laplace's H, the Helmholtz
//! family's W): the launches take w, the scratch and the lists the block length 2w.

use cubecl::prelude::*;

use super::{CHILDREN, DIRECTIONS, NO_BLOCK, PlaneWaveLists};
use crate::buffer::{DeviceBuffer, DeviceFloat, DeviceSlice, IndexBuffer};
use crate::device::Device;
use crate::error::KernelError;
use crate::p2p::cube_grid;

/// Panics unless `offsets` are CSR offsets from 0 over `entries` entries; `plan` names the
/// plan type in the message.
pub(crate) fn check_csr(plan: &str, what: &str, offsets: &[u32], entries: usize) {
    assert!(
        offsets.first() == Some(&0),
        "{plan}: the {what} offsets do not start at 0"
    );
    assert!(
        offsets.windows(2).all(|w| w[0] <= w[1]),
        "{plan}: the {what} offsets decrease"
    );
    assert_eq!(
        *offsets.last().unwrap() as usize,
        entries,
        "{plan}: the {what} offsets end at {}, not at the {entries} entries",
        offsets.last().unwrap()
    );
}

/// The lists of one level call on the device, validated ([`new`](Self::new)), with their
/// counts and the bounds and tables they were validated against.
#[derive(Debug)]
pub(crate) struct WaveLists {
    pub(crate) sources: IndexBuffer,
    pub(crate) merge_offsets: IndexBuffer,
    pub(crate) merge_entries: IndexBuffer,
    pub(crate) gather_shifts: IndexBuffer,
    pub(crate) gather_offsets: IndexBuffer,
    pub(crate) gather_entries: IndexBuffer,
    pub(crate) locals: IndexBuffer,
    pub(crate) incoming: IndexBuffer,
    pub(crate) nsources: usize,
    pub(crate) naccumulators: usize,
    pub(crate) nincoming: usize,
    pub(crate) nlocals: usize,
    pub(crate) sources_bound: usize,
    pub(crate) locals_bound: usize,
    /// The source shifts and block length of the tables the lists were validated against.
    pub(crate) source_shifts: usize,
    pub(crate) block_len: usize,
}

impl WaveLists {
    /// Validates `lists` against tables of `source_shifts` source shifts and blocks of
    /// `block_len` values (the multipoles `sources_bound` columns of `columns[0]` values,
    /// the locals `locals_bound` columns of `columns[1]`) and uploads them (eight uploads).
    /// `plan` names the public plan type in the messages.
    ///
    /// # Panics
    ///
    /// As the public plans' `new`.
    #[allow(
        clippy::too_many_arguments,
        reason = "the lists, the bounds and the tables' sizes a plan is validated against"
    )]
    pub(crate) fn new(
        device: &mut Device,
        lists: &PlaneWaveLists<'_>,
        plan: &str,
        source_shifts: usize,
        block_len: usize,
        sources_bound: usize,
        locals_bound: usize,
        columns: [usize; 2],
    ) -> Result<Self, KernelError> {
        let nsources = lists.sources.len();
        assert!(
            lists.sources.iter().all(|&s| (s as usize) < sources_bound),
            "{plan}: a source column lies outside the {sources_bound} multipoles"
        );
        let naccumulators = lists.merge_offsets.len().saturating_sub(1);
        assert!(
            lists.merge_entries.len().is_multiple_of(2),
            "{plan}: two values per merge entry"
        );
        check_csr(
            plan,
            "merge",
            lists.merge_offsets,
            lists.merge_entries.len() / 2,
        );
        for entry in lists.merge_entries.as_chunks::<2>().0 {
            assert!(
                (entry[0] as usize) < DIRECTIONS * nsources,
                "{plan}: wave block {} of {nsources} sources",
                entry[0]
            );
            assert!(
                (entry[1] as usize) < source_shifts,
                "{plan}: source shift {} of {source_shifts}",
                entry[1]
            );
        }
        let nincoming = lists.gather_shifts.len();
        assert_eq!(
            lists.gather_offsets.len(),
            nincoming + 1,
            "{plan}: G + 1 gather offsets"
        );
        check_csr(
            plan,
            "gather",
            lists.gather_offsets,
            lists.gather_entries.len(),
        );
        assert!(
            lists
                .gather_shifts
                .iter()
                .all(|&c| (c as usize) < DIRECTIONS * CHILDREN),
            "{plan}: a child shift beyond the 48"
        );
        assert!(
            lists
                .gather_entries
                .iter()
                .all(|&a| (a as usize) < naccumulators),
            "{plan}: an accumulator beyond the {naccumulators}"
        );
        let nlocals = lists.locals.len();
        assert_eq!(
            lists.incoming.len(),
            DIRECTIONS * nlocals,
            "{plan}: six incoming blocks per local item"
        );
        assert!(
            lists
                .incoming
                .iter()
                .all(|&g| g == NO_BLOCK || (g as usize) < nincoming),
            "{plan}: an incoming block beyond the {nincoming}"
        );
        assert!(
            lists.locals.iter().all(|&t| (t as usize) < locals_bound),
            "{plan}: a local column lies outside the {locals_bound} locals"
        );
        let w = block_len;
        for (what, values) in [
            ("multipoles", sources_bound * columns[0]),
            ("locals", locals_bound * columns[1]),
            ("waves", DIRECTIONS * nsources * w),
            ("accumulators", naccumulators * w),
            ("incoming blocks", nincoming * w),
            ("source shifts", source_shifts * w),
        ] {
            assert!(
                u32::try_from(values).is_ok(),
                "{plan}: {values} values of {what} exceed the 32-bit index range"
            );
        }
        let mut sorted = lists.locals.to_vec();
        sorted.sort_unstable();
        assert!(
            sorted.windows(2).all(|w| w[0] < w[1]),
            "{plan}: a local column repeats"
        );
        Ok(Self {
            sources: device.upload_indices(lists.sources)?,
            merge_offsets: device.upload_indices(lists.merge_offsets)?,
            merge_entries: device.upload_indices(lists.merge_entries)?,
            gather_shifts: device.upload_indices(lists.gather_shifts)?,
            gather_offsets: device.upload_indices(lists.gather_offsets)?,
            gather_entries: device.upload_indices(lists.gather_entries)?,
            locals: device.upload_indices(lists.locals)?,
            incoming: device.upload_indices(lists.incoming)?,
            nsources,
            naccumulators,
            nincoming,
            nlocals,
            sources_bound,
            locals_bound,
            source_shifts,
            block_len,
        })
    }

    /// The bytes on the device.
    pub(crate) fn bytes(&self) -> u64 {
        [
            &self.sources,
            &self.merge_offsets,
            &self.merge_entries,
            &self.gather_shifts,
            &self.gather_offsets,
            &self.gather_entries,
            &self.locals,
            &self.incoming,
        ]
        .iter()
        .map(|b| Device::buffer_bytes::<u32>(b.len()))
        .sum()
    }

    /// The sources, accumulators and incoming blocks, which size the scratch.
    pub(crate) fn widths(&self) -> [usize; 3] {
        [self.nsources, self.naccumulators, self.nincoming]
    }
}

/// The working buffers of a level call: the waves (6 blocks per source), the accumulators
/// and the incoming blocks, 2w values per block.
#[derive(Debug)]
pub(crate) struct WaveScratch<T: DeviceFloat> {
    pub(crate) waves: DeviceBuffer<T>,
    pub(crate) accumulators: DeviceBuffer<T>,
    pub(crate) incoming: DeviceBuffer<T>,
}

impl<T: DeviceFloat> WaveScratch<T> {
    /// The buffers of `[sources, accumulators, incoming blocks]` with blocks of `w` values
    /// (three allocations).
    pub(crate) fn alloc(
        device: &mut Device,
        [sources, accumulators, incoming]: [usize; 3],
        w: usize,
    ) -> Result<Self, KernelError> {
        Ok(Self {
            waves: device.alloc(DIRECTIONS * sources * w)?,
            accumulators: device.alloc(accumulators * w)?,
            incoming: device.alloc(incoming * w)?,
        })
    }

    /// The most sources, accumulators and incoming blocks of any of `lists`.
    pub(crate) fn widest<'a>(lists: impl IntoIterator<Item = &'a WaveLists>) -> [usize; 3] {
        lists.into_iter().fold([0; 3], |[s, a, g], lists| {
            [
                s.max(lists.nsources),
                a.max(lists.naccumulators),
                g.max(lists.nincoming),
            ]
        })
    }

    /// The bytes [`alloc`](Self::alloc) allocates.
    pub(crate) fn bytes_of([sources, accumulators, incoming]: [usize; 3], w: usize) -> u64 {
        Device::buffer_bytes::<T>(DIRECTIONS * sources * w)
            + Device::buffer_bytes::<T>(accumulators * w)
            + Device::buffer_bytes::<T>(incoming * w)
    }

    /// Whether the buffers hold at least those of `lists` with blocks of `w` values.
    pub(crate) fn fits(&self, lists: &WaveLists, w: usize) -> bool {
        self.waves.len() >= DIRECTIONS * lists.nsources * w
            && self.accumulators.len() >= lists.naccumulators * w
            && self.incoming.len() >= lists.nincoming * w
    }

    /// The waves, wave block b at b 2w.
    pub(crate) fn waves(&self) -> DeviceSlice<'_, T> {
        self.waves.as_slice()
    }

    /// The accumulators, accumulator a at a 2w.
    pub(crate) fn accumulators(&self) -> DeviceSlice<'_, T> {
        self.accumulators.as_slice()
    }

    /// The incoming blocks, block g at g 2w.
    pub(crate) fn incoming(&self) -> DeviceSlice<'_, T> {
        self.incoming.as_slice()
    }
}

/// The devices of the merge step's buffers, for the owner checks.
pub(crate) fn merge_owners<T: DeviceFloat>(
    lists: &WaveLists,
    source_shifts: &DeviceBuffer<T>,
    scratch: &WaveScratch<T>,
) -> [u64; 5] {
    [
        lists.merge_offsets.as_slice().device(),
        lists.merge_entries.as_slice().device(),
        source_shifts.as_slice().device(),
        scratch.waves.as_slice().device(),
        scratch.accumulators.as_slice().device(),
    ]
}

/// The devices of the gather step's buffers, for the owner checks.
pub(crate) fn gather_owners<T: DeviceFloat>(
    lists: &WaveLists,
    child_shifts: &DeviceBuffer<T>,
    scratch: &WaveScratch<T>,
) -> [u64; 6] {
    [
        lists.gather_shifts.as_slice().device(),
        lists.gather_offsets.as_slice().device(),
        lists.gather_entries.as_slice().device(),
        child_shifts.as_slice().device(),
        scratch.accumulators.as_slice().device(),
        scratch.incoming.as_slice().device(),
    ]
}

/// Panics unless `lists` were validated with blocks of 2`w` values, the scratch holds at
/// least their buffers and `shifts` holds `count` whole blocks: the bounds the launches'
/// `// SAFETY:` comments rely on, asserted here as well as by each caller's checks.
fn check_launch<T: DeviceFloat>(
    lists: &WaveLists,
    shifts: &DeviceBuffer<T>,
    count: usize,
    scratch: &WaveScratch<T>,
    w: usize,
) {
    assert!(
        lists.block_len == 2 * w && scratch.fits(lists, 2 * w) && shifts.len() == count * 2 * w,
        "plane_wave::shared: a launch's lists, scratch or shifts do not match its block length"
    );
}

/// The merge step's launch, after the caller's checks (the owners, `lists` validated
/// against tables with these `source_shifts` and blocks of 2`w` values, the scratch at least
/// `lists`' with them, `units` a layout the device runs): every accumulator from the waves.
/// Nothing without accumulators.
///
/// # Panics
///
/// If the block length, the scratch or the source shifts do not match `lists`.
pub(crate) fn launch_merge<T: DeviceFloat>(
    device: &mut Device,
    units: u32,
    lists: &WaveLists,
    source_shifts: &DeviceBuffer<T>,
    scratch: &mut WaveScratch<T>,
    w: usize,
) {
    check_launch(lists, source_shifts, lists.source_shifts, scratch, w);
    let items = lists.naccumulators;
    if items == 0 {
        return;
    }
    let (oh, ol) = lists.merge_offsets.as_slice().binding();
    let (eh, el) = lists.merge_entries.as_slice().binding();
    let (th, tl) = source_shifts.as_slice().binding();
    let (wh, wl) = scratch.waves.as_slice().binding();
    let (ah, al) = scratch.accumulators.as_slice().binding();
    let (x, y) = cube_grid(device.info(), items);
    let client = device.client().clone();
    // SAFETY: every handle is a whole buffer with its element count. Accumulator a < A reads
    // the offsets a and a + 1 (A + 1 offsets, validated CSR over the entries) and its entries'
    // pairs, each a wave block < 6 nsources and a source shift < the shift count (checked when
    // the lists were validated against tables with these shifts and block length, which the
    // caller asserts), read at block · 2w + j < their buffers' lengths (the waves checked by
    // the caller against the lists, the shifts whole blocks of 2w at upload). It writes its
    // own block a of the accumulators (at least A blocks, checked by the caller).
    unsafe {
        merge_kernel::launch_unchecked::<T>(
            &client,
            CubeCount::Static(x, y, 1),
            CubeDim::new_1d(units),
            BufferArg::from_raw_parts(oh, ol),
            BufferArg::from_raw_parts(eh, el),
            BufferArg::from_raw_parts(th, tl),
            BufferArg::from_raw_parts(wh, wl),
            BufferArg::from_raw_parts(ah, al),
            items as u32,
            w as u32,
            units as usize,
        );
    }
    device.count_launch();
}

/// The gather step's launch, after the caller's checks (as [`launch_merge`]'s, with the
/// child shifts): every incoming block from the accumulators. Nothing without incoming
/// blocks.
///
/// # Panics
///
/// If the block length, the scratch or the child shifts (48 blocks) do not match `lists`.
pub(crate) fn launch_gather<T: DeviceFloat>(
    device: &mut Device,
    units: u32,
    lists: &WaveLists,
    child_shifts: &DeviceBuffer<T>,
    scratch: &mut WaveScratch<T>,
    w: usize,
) {
    check_launch(lists, child_shifts, DIRECTIONS * CHILDREN, scratch, w);
    let items = lists.nincoming;
    if items == 0 {
        return;
    }
    let (sh, sl) = lists.gather_shifts.as_slice().binding();
    let (oh, ol) = lists.gather_offsets.as_slice().binding();
    let (eh, el) = lists.gather_entries.as_slice().binding();
    let (th, tl) = child_shifts.as_slice().binding();
    let (ah, al) = scratch.accumulators.as_slice().binding();
    let (gh, gl) = scratch.incoming.as_slice().binding();
    let (x, y) = cube_grid(device.info(), items);
    let client = device.client().clone();
    // SAFETY: every handle is a whole buffer with its element count. Incoming block g < G reads
    // its child shift < 48 (checked; the child shifts hold 48 blocks of 2w, checked at upload),
    // the offsets g and g + 1 (G + 1, validated CSR) and its accumulators, each < A (checked),
    // whose blocks lie in the accumulators (at least A blocks, checked by the caller against
    // the lists). It writes its own block g of the incoming blocks (at least G blocks,
    // checked by the caller).
    unsafe {
        gather_kernel::launch_unchecked::<T>(
            &client,
            CubeCount::Static(x, y, 1),
            CubeDim::new_1d(units),
            BufferArg::from_raw_parts(sh, sl),
            BufferArg::from_raw_parts(oh, ol),
            BufferArg::from_raw_parts(eh, el),
            BufferArg::from_raw_parts(th, tl),
            BufferArg::from_raw_parts(ah, al),
            BufferArg::from_raw_parts(gh, gl),
            items as u32,
            w as u32,
            units as usize,
        );
    }
    device.count_launch();
}

// --- The kernels ---------------------------------------------------------------------------

/// The cube's item: its index in the launch's grid.
#[cube]
pub(crate) fn cube_item() -> usize {
    CUBE_POS_Y as usize * CUBE_COUNT_X as usize + CUBE_POS_X as usize
}

/// The merge step: per accumulator, each value from zero over its entries in order,
/// re ← fma(x_r, t_r), fma(−x_i, t_i), im ← fma(x_r, t_i), fma(x_i, t_r) (`shift_add`).
#[cube(launch_unchecked)]
#[allow(
    clippy::too_many_arguments,
    clippy::needless_range_loop,
    reason = "a kernel's arguments are its buffers and scalars, and #[cube] code has no iterators"
)]
fn merge_kernel<F: Float>(
    offsets: &[u32],
    entries: &[u32],
    shifts: &[F],
    waves: &[F],
    accumulators: &mut [F],
    items: u32,
    w: u32,
    #[comptime] units: usize,
) {
    let a = cube_item();
    if a < items as usize {
        let w = w as usize;
        let (begin, end) = (offsets[a] as usize, offsets[a + 1] as usize);
        let out = a * 2 * w;
        let mut j = UNIT_POS as usize;
        while j < w {
            let mut re = F::new(0.0f32);
            let mut im = F::new(0.0f32);
            for e in begin..end {
                let x = entries[2 * e] as usize * 2 * w + j;
                let t = entries[2 * e + 1] as usize * 2 * w + j;
                let (xr, xi) = (waves[x], waves[x + w]);
                let (tr, ti) = (shifts[t], shifts[t + w]);
                re = fma(xr, tr, re);
                re = fma(-xi, ti, re);
                im = fma(xr, ti, im);
                im = fma(xi, tr, im);
            }
            accumulators[out + j] = re;
            accumulators[out + w + j] = im;
            j += units;
        }
    }
}

/// The gather step: per incoming block, each value the sum of its accumulators in order from
/// zero, then re = fma(−x_i, t_i, x_r t_r) and im = fma(x_r, t_i, x_i t_r) with its child
/// shift (`add`, `shift`).
#[cube(launch_unchecked)]
#[allow(
    clippy::too_many_arguments,
    clippy::needless_range_loop,
    reason = "a kernel's arguments are its buffers and scalars, and #[cube] code has no iterators"
)]
fn gather_kernel<F: Float>(
    child: &[u32],
    offsets: &[u32],
    entries: &[u32],
    shifts: &[F],
    accumulators: &[F],
    incoming: &mut [F],
    items: u32,
    w: u32,
    #[comptime] units: usize,
) {
    let g = cube_item();
    if g < items as usize {
        let w = w as usize;
        let (begin, end) = (offsets[g] as usize, offsets[g + 1] as usize);
        let t0 = child[g] as usize * 2 * w;
        let out = g * 2 * w;
        let mut j = UNIT_POS as usize;
        while j < w {
            let mut xr = F::new(0.0f32);
            let mut xi = F::new(0.0f32);
            for e in begin..end {
                let a = entries[e] as usize * 2 * w + j;
                xr += accumulators[a];
                xi += accumulators[a + w];
            }
            let (tr, ti) = (shifts[t0 + j], shifts[t0 + w + j]);
            incoming[out + j] = fma(-xi, ti, xr * tr);
            incoming[out + w + j] = fma(xr, ti, xi * tr);
            j += units;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn csr_offsets_are_accepted() {
        check_csr("PlaneWavePlan", "merge", &[0, 1, 1, 3], 3);
        check_csr("PlaneWavePlan", "merge", &[0], 0);
    }

    #[test]
    #[should_panic(expected = "PlaneWavePlan: the merge offsets do not start at 0")]
    fn csr_offsets_start_at_zero() {
        check_csr("PlaneWavePlan", "merge", &[1, 2], 2);
    }

    #[test]
    #[should_panic(expected = "HelmholtzPlaneWavePlan: the gather offsets decrease")]
    fn csr_offsets_do_not_decrease() {
        check_csr("HelmholtzPlaneWavePlan", "gather", &[0, 2, 1], 1);
    }

    #[test]
    #[should_panic(expected = "not at the 3 entries")]
    fn csr_offsets_end_at_the_entries() {
        check_csr("PlaneWavePlan", "merge", &[0, 2], 3);
    }
}
