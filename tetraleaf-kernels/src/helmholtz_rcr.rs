//! The device RCR translations of the Helmholtz family (Helmholtz CH7.1a): M2M, L2L and
//! Rotation's M2L, each a level call that rotates an expansion so that its shift lies on +z,
//! applies the coaxial step and rotates back, for complex k (the complex path, real or complex
//! charges) and Yukawa (k = iκ, the real path), in f64 (CONVENTIONS §3.15, "Rotations",
//! "Coaxial translations", "Yukawa's real form"; docs/design/helmholtz-fmm-proposal.md §5.2,
//! §5.3 Rotation and §6.5, "Rotation and coaxial kernels").
//!
//! # What a level call computes
//!
//! A grouped view ([`GroupedView`]) holds the call's rows (the output boxes) with their
//! entries (an input box and a group: the child octant of M2M, the octant of L2L, the V-list
//! offset index of M2L). [`helmholtz_rcr`] adds, for every row t, the translation of the input
//! expansion of each entry (s, g) of its row into the output of t, in row order, by the shift
//! of group g. Each translation is `tetraleaf_tables::helmholtz::HelmholtzTables`' application
//! (its module documentation, "Application"), step for step:
//!
//! 1. per input plane, the z-rotation Oⁿ(R_z(−φ)) of the first (p_in + 1)² coefficients (the
//!    phases cos mφ, sin mφ by the recursion of (cos φ, sin φ), slot +m ← c x₊ − s x₋, slot
//!    −m ← s x₊ + c x₋), then the transposed y-block of each degree;
//! 2. the coaxial step per order m from input degrees n = m..=p_in to output degree n′: a real
//!    sum per plane (real k's M2M and L2L, every step of Yukawa), or the complex sum of the
//!    coefficient times the planes' parts (complex k's M2M and L2L, every M2L but Yukawa's; an
//!    input of one plane has a zero imaginary part);
//! 3. per output plane, the y-block, then the z-rotation Oⁿ(R_z(φ)), added to the output.
//!
//! The arrays are the tables' own ([`HelmholtzRcrArrays`]; `tetraleaf_tables::helmholtz::device`
//! gives them, `tetraleaf-exec` hands them over, and this crate does not depend on the tables
//! crate): the coaxial steps of the call (one for M2M and L2L, one per distance for M2L), the
//! block sets (the two octant sets, or the M2L angles' sets, stored or formed on the host), and
//! per group its step, block set and azimuth.
//!
//! # Storage ([`HelmholtzRcrKind`])
//!
//! As `tetraleaf-exec`'s densities lay out the expansions: a box holds m expansions one after
//! the other, each of the kind's planes (the real part, then the imaginary part) of
//! (q + 1)² coefficients in the layout idx(n, m) = n² + n + m of §3.6, of which the call reads
//! the first (p_in + 1)² and adds into the first (p_out + 1)² (q ≥ p: a level of two degrees,
//! `PlaneWaveRaise`). [`HelmholtzRcrKind::Real`] keeps the planes apart (one or two in and
//! out); [`HelmholtzRcrKind::Complex`] takes one or two planes in and gives two out. The input
//! boxes of the view are the call's input slice from box `first_input`; row t's output is block
//! t of the output slice.
//!
//! # Contract
//!
//! The kernel is the application's steps in its order, with any lone a · b ± c possibly fused
//! (CONVENTIONS §3.13, "Device kernels") and the sums written as explicit `fma` chains: columns
//! ascending in a y-block row, input degrees ascending in the coaxial step. The complex step is
//! re-associated as well as fused: per term the real part adds re · x_r and then −im · x_i into
//! the sum, and the imaginary part re · x_i and then im · x_r, where the application rounds the
//! complex product before adding it (the magnitude chain A bounds both orders). So it agrees with the tables to
//! rounding, not bit for bit: every output value i within C (p + 1) u A_i, C = 10, u = 2⁻⁵³,
//! p = max(p_in, p_out), A the same steps on absolute values summed over the row's entries
//! plus |the initial output| (docs/helmholtz/tasks/CH7.1a.md; `tests/kernels/translate/
//! helmholtz_rcr.rs`).
//!
//! # Layout ([`RcrLayout`])
//!
//! One cube per row with an entry, the cubes along z the vectors; unit u of a cube owns the
//! slots u, u + U, … of the row's expansions. The working vectors (two of (P + 1)² values per
//! plane the step holds at once: two for the complex path, one for the real one, whose planes
//! run in turn) lie in shared memory, every step followed by `sync_cube`; the owners'
//! accumulators start from the output, add each entry's value and are stored once per row.
//! The capacity P is the smallest of [`CAPACITIES`] at or above p, comptime, so a launch
//! compiles one variant per capacity, path and planes, not one per degree; the degrees are
//! run-time scalars. A degree whose capacity's working vectors exceed the device's shared
//! memory is refused ([`rcr_max_degree`] names the largest that fits). The default units are
//! (P + 1)² rounded up to the plane size, at most the device's units per cube, and on the CPU
//! runtime one unit (a multi-unit cube's `sync_cube` spins there; correctness only, as the
//! other Helmholtz kernels).
//!
//! # Order and determinism
//!
//! Every output value has one owner, which adds its row's entries in row order; the cubes
//! write disjoint rows and no atomics are used. So a row's output does not depend on the
//! launch's other rows, its units or its vectors: the same bits from a launch over part of
//! the rows, with other units, and for vector v of m vectors as of the one-vector launch.
//!
//! # Launch
//!
//! [`HelmholtzRcrTables::upload`] uploads a call's arrays once (six uploads);
//! [`HelmholtzRcrPlan::new`] validates the view on the host and uploads its rows with an
//! entry (one upload); [`helmholtz_rcr`] is one launch, nothing for a view without entries,
//! no allocation.

use std::fmt;

use cubecl::prelude::*;

use crate::buffer::{DeviceBuffer, DeviceFloat, DeviceSlice, DeviceSliceMut, IndexBuffer};
use crate::device::{BackendKind, Device, DeviceInfo, Precision};
use crate::error::KernelError;
use crate::p2p::cube_grid;
use crate::view::{GroupedArrays, GroupedView, row_to_batch};

/// The comptime capacities: the degrees P whose (P + 1)² coefficients a working vector holds.
/// A call at degree p compiles the smallest at or above p.
pub const CAPACITIES: [usize; 7] = [7, 15, 31, 47, 63, 84, 119];

/// The values of the y-blocks of degrees 0..=p in the compact layout of
/// `tetraleaf_math::orthonormal::rotation` (degree n: (n + 1)² + n² values).
pub const fn compact_blocks_len(p: usize) -> usize {
    compact_offset(p + 1)
}

/// The start of degree n's block in the compact layout: Σ_{j<n} ((j + 1)² + j²) =
/// n (2n² + 1) / 3.
pub const fn compact_offset(n: usize) -> usize {
    n * (2 * n * n + 1) / 3
}

/// The values of one coaxial step from degree p_in to p_out: Σ_{m ≤ min} (p_out + 1 − m)
/// (p_in + 1 − m).
pub const fn coaxial_len(p_in: usize, p_out: usize) -> usize {
    let min = if p_in < p_out { p_in } else { p_out };
    let mut sum = 0;
    let mut m = 0;
    while m <= min {
        sum += (p_out + 1 - m) * (p_in + 1 - m);
        m += 1;
    }
    sum
}

/// The path of a call and the planes of its expansions (module documentation, "Storage").
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum HelmholtzRcrKind {
    /// Real coaxial steps (real k's M2M and L2L; every step of Yukawa, one plane): each of
    /// the `planes` (1 or 2) translated apart, as many planes out.
    Real {
        /// The planes of the input and the output expansions.
        planes: usize,
    },
    /// Complex coaxial steps (complex k's M2M and L2L, M2L but Yukawa's): `in_planes` (1 for
    /// real k with real charges, else 2) in, two out.
    Complex {
        /// The planes of the input expansions.
        in_planes: usize,
    },
}

impl HelmholtzRcrKind {
    /// The planes of the input expansions.
    pub fn in_planes(self) -> usize {
        match self {
            Self::Real { planes } => planes,
            Self::Complex { in_planes } => in_planes,
        }
    }

    /// The planes of the output expansions.
    pub fn out_planes(self) -> usize {
        match self {
            Self::Real { planes } => planes,
            Self::Complex { .. } => 2,
        }
    }

    /// The planes a working vector holds at once: 2 on the complex path, 1 on the real one.
    fn shared_planes(self) -> usize {
        match self {
            Self::Real { .. } => 1,
            Self::Complex { .. } => 2,
        }
    }

    fn check(self) {
        assert!(
            matches!(self.in_planes(), 1 | 2),
            "helmholtz_rcr: {} input planes",
            self.in_planes()
        );
    }
}

impl fmt::Display for HelmholtzRcrKind {
    /// `real (2 planes)` or `complex (1 plane in)`.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Real { planes } => write!(f, "real ({planes} planes)"),
            Self::Complex { in_planes } => write!(f, "complex ({in_planes} planes in)"),
        }
    }
}

/// The shift of one group: its coaxial step, its block set and its azimuth (the tables'
/// `ShiftGeometry`, `tetraleaf_tables::helmholtz::device`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RcrSelector<T> {
    /// The index of the group's coaxial step.
    pub step: u32,
    /// The index of the group's block set.
    pub blocks: u32,
    /// cos φ.
    pub cos_phi: T,
    /// sin φ.
    pub sin_phi: T,
}

/// The host arrays of one level call's tables (module documentation).
#[derive(Clone, Copy, Debug)]
pub struct HelmholtzRcrArrays<'a, T> {
    /// The input degree p_in of the coaxial steps.
    pub p_in: usize,
    /// The output degree p_out.
    pub p_out: usize,
    /// The real parts of the coaxial steps, [`coaxial_len`]`(p_in, p_out)` values each, in
    /// `tetraleaf_tables`' order (per order m a block of rows n′ by columns n, row-major).
    pub coaxial_re: &'a [T],
    /// The imaginary parts at the same positions, or none (a real call).
    pub coaxial_im: &'a [T],
    /// The block sets, `block_len` values each, each holding the compact y-blocks of degrees
    /// up to at least max(p_in, p_out).
    pub blocks: &'a [T],
    /// The values of one block set: at least [`compact_blocks_len`]`(max(p_in, p_out))`.
    pub block_len: usize,
    /// The shift of each group, by group index.
    pub selectors: &'a [RcrSelector<T>],
}

/// One level call's tables on the device (module documentation), uploaded once.
#[derive(Debug)]
pub struct HelmholtzRcrTables<T: DeviceFloat> {
    p_in: usize,
    p_out: usize,
    complex: bool,
    starts: IndexBuffer,
    coaxial_re: DeviceBuffer<T>,
    coaxial_im: DeviceBuffer<T>,
    blocks: DeviceBuffer<T>,
    block_len: usize,
    selectors: IndexBuffer,
    azimuths: DeviceBuffer<T>,
    groups: usize,
}

impl<T: DeviceFloat> HelmholtzRcrTables<T> {
    /// Validates the arrays and uploads them (six uploads; a real call's imaginary parts are
    /// a one-value placeholder the kernel never reads). The values are the tables' as built
    /// (their builds refuse non-finite coefficients).
    ///
    /// # Errors
    ///
    /// As [`Device::upload`].
    ///
    /// # Panics
    ///
    /// If the coaxial parts are not whole steps (or the imaginary parts not as many as the
    /// real ones), the blocks not whole sets of `block_len` ≥ [`compact_blocks_len`] of the
    /// larger degree, a selector's step or block set out of range, or the coaxial values or the
    /// blocks beyond the 32-bit index range.
    pub fn upload(
        device: &mut Device,
        arrays: &HelmholtzRcrArrays<'_, T>,
    ) -> Result<Self, KernelError> {
        let HelmholtzRcrArrays {
            p_in,
            p_out,
            coaxial_re,
            coaxial_im,
            blocks,
            block_len,
            selectors,
        } = *arrays;
        let step_len = coaxial_len(p_in, p_out);
        assert!(
            !coaxial_re.is_empty() && coaxial_re.len().is_multiple_of(step_len),
            "HelmholtzRcrTables: {} coaxial values are not whole steps of {step_len}",
            coaxial_re.len()
        );
        let complex = !coaxial_im.is_empty();
        assert!(
            !complex || coaxial_im.len() == coaxial_re.len(),
            "HelmholtzRcrTables: {} imaginary parts for {} real parts",
            coaxial_im.len(),
            coaxial_re.len()
        );
        let steps = coaxial_re.len() / step_len;
        assert!(
            block_len >= compact_blocks_len(p_in.max(p_out))
                && !blocks.is_empty()
                && blocks.len().is_multiple_of(block_len),
            "HelmholtzRcrTables: {} block values are not whole sets of {block_len}, or the sets \
             hold less than degree {}",
            blocks.len(),
            p_in.max(p_out)
        );
        let sets = blocks.len() / block_len;
        assert!(
            u32::try_from(coaxial_re.len()).is_ok() && u32::try_from(blocks.len()).is_ok(),
            "HelmholtzRcrTables: the tables exceed the 32-bit index range"
        );
        let mut indices = Vec::with_capacity(2 * selectors.len());
        let mut azimuths = Vec::with_capacity(2 * selectors.len());
        for (g, s) in selectors.iter().enumerate() {
            assert!(
                (s.step as usize) < steps && (s.blocks as usize) < sets,
                "HelmholtzRcrTables: group {g} has step {} of {steps} and block set {} of {sets}",
                s.step,
                s.blocks
            );
            indices.extend([s.step, s.blocks]);
            azimuths.extend([s.cos_phi, s.sin_phi]);
        }
        let mut starts = Vec::with_capacity(p_in.min(p_out) + 1);
        let mut at = 0;
        for m in 0..=p_in.min(p_out) {
            starts.push(u32::try_from(at).expect("a coaxial step fits in u32"));
            at += (p_out + 1 - m) * (p_in + 1 - m);
        }
        Ok(Self {
            p_in,
            p_out,
            complex,
            starts: device.upload_indices(&starts)?,
            coaxial_re: device.upload(coaxial_re)?,
            coaxial_im: device.upload(if complex {
                coaxial_im
            } else {
                &coaxial_re[..1]
            })?,
            blocks: device.upload(blocks)?,
            block_len,
            selectors: device.upload_indices(&indices)?,
            azimuths: device.upload(&azimuths)?,
            groups: selectors.len(),
        })
    }

    /// The bytes [`upload`](Self::upload) allocates for `arrays`.
    pub fn bytes(arrays: &HelmholtzRcrArrays<'_, T>) -> u64 {
        Device::buffer_bytes::<u32>(arrays.p_in.min(arrays.p_out) + 1)
            + Device::buffer_bytes::<T>(arrays.coaxial_re.len())
            + Device::buffer_bytes::<T>(arrays.coaxial_im.len().max(1))
            + Device::buffer_bytes::<T>(arrays.blocks.len())
            + Device::buffer_bytes::<u32>(2 * arrays.selectors.len())
            + Device::buffer_bytes::<T>(2 * arrays.selectors.len())
    }

    /// The input degree p_in.
    pub fn p_in(&self) -> usize {
        self.p_in
    }

    /// The output degree p_out.
    pub fn p_out(&self) -> usize {
        self.p_out
    }

    /// True for complex coaxial steps.
    pub fn is_complex(&self) -> bool {
        self.complex
    }

    /// The number of groups.
    pub fn groups(&self) -> usize {
        self.groups
    }
}

/// The schedule of one level call, built once: the rows of the view with an entry, one cube
/// each, and the smallest input box the view addresses.
#[derive(Debug)]
pub struct HelmholtzRcrPlan {
    rows: IndexBuffer,
    nrows: usize,
    len: usize,
    sources_bound: usize,
    first_source: usize,
}

impl HelmholtzRcrPlan {
    /// Validates the view's host `arrays` (`sources_bound` the boxes the inputs address, as
    /// [`GroupedView::upload`]) and uploads the rows with an entry (one upload).
    ///
    /// # Errors
    ///
    /// As [`Device::upload`].
    ///
    /// # Panics
    ///
    /// If the arrays are not a valid grouped view ([`row_to_batch`]).
    pub fn new<G: Copy + Into<u32>>(
        device: &mut Device,
        arrays: &GroupedArrays<'_, G>,
        sources_bound: usize,
    ) -> Result<Self, KernelError> {
        row_to_batch(arrays, sources_bound);
        let rows: Vec<u32> = arrays
            .row_offsets
            .windows(2)
            .enumerate()
            .filter(|(_, w)| w[1] > w[0])
            .map(|(t, _)| t as u32)
            .collect();
        Ok(Self {
            rows: device.upload_indices(&rows)?,
            nrows: arrays.row_offsets.len() - 1,
            len: arrays.sources.len(),
            sources_bound,
            first_source: arrays
                .sources
                .iter()
                .min()
                .map_or(sources_bound, |&s| s as usize),
        })
    }

    /// The rows with an entry: the cubes of a launch per vector.
    pub fn active_rows(&self) -> usize {
        self.rows.len()
    }

    /// The number of entries.
    pub fn len(&self) -> usize {
        self.len
    }

    /// True if the view has no entry: a level call launches nothing.
    pub fn is_empty(&self) -> bool {
        self.len == 0
    }

    /// The smallest input box an entry addresses (the bound if none).
    pub fn first_source(&self) -> usize {
        self.first_source
    }
}

/// The layout of a launch (module documentation, "Layout").
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum RcrLayout {
    /// One cube of `units` units per row with an entry, unit u the owner of slots u,
    /// u + `units`, …; the working vectors in shared memory.
    Cube {
        /// Units per cube, at least 1.
        units: u32,
    },
}

impl RcrLayout {
    /// The default layout at degree p: one unit on the CPU runtime; otherwise the capacity's
    /// (P + 1)² rounded up to the plane size, at most the device's units per cube. The
    /// capacity of a degree above every capacity is the largest (the launch refuses it).
    pub fn default_for(info: &DeviceInfo, p: usize) -> Self {
        match info.backend {
            BackendKind::Cpu => Self::Cube { units: 1 },
            BackendKind::Metal | BackendKind::Cuda => {
                let cap = capacity(p).unwrap_or(CAPACITIES[CAPACITIES.len() - 1]);
                let plane = info.plane_size.0.max(1) as usize;
                let units = ((cap + 1) * (cap + 1))
                    .next_multiple_of(plane)
                    .min(info.max_units_per_cube.max(1) as usize);
                Self::Cube {
                    units: units as u32,
                }
            }
        }
    }

    /// Checks that the device can run the layout at degree p on the kind's path in
    /// `precision`.
    ///
    /// # Errors
    ///
    /// [`KernelError::UnsupportedLayout`] for a cube of no unit or of more units than the
    /// device allows, a degree above every capacity, or working vectors larger than the
    /// device's shared memory.
    pub fn check(
        self,
        info: &DeviceInfo,
        p: usize,
        kind: HelmholtzRcrKind,
        precision: Precision,
    ) -> Result<(), KernelError> {
        let Self::Cube { units } = self;
        let refuse = |reason: String| {
            Err(KernelError::UnsupportedLayout {
                layout: self.to_string(),
                reason,
            })
        };
        if units == 0 {
            return refuse("no unit".into());
        }
        if units > info.max_units_per_cube {
            return refuse(format!(
                "{units} units per cube, the device allows {}",
                info.max_units_per_cube
            ));
        }
        let Some(cap) = capacity(p) else {
            return refuse(format!(
                "degree {p} above the largest capacity {}",
                CAPACITIES[CAPACITIES.len() - 1]
            ));
        };
        let shared = shared_bytes(cap, kind, precision);
        if shared > info.max_shared_memory {
            return refuse(format!(
                "{shared} bytes of shared memory at degree {p} (capacity {cap}), the device \
                 has {}",
                info.max_shared_memory
            ));
        }
        Ok(())
    }
}

impl fmt::Display for RcrLayout {
    /// `cube (96 units)`.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let Self::Cube { units } = self;
        write!(f, "cube ({units} units)")
    }
}

/// The capacity of degree p: the smallest of [`CAPACITIES`] at or above p.
fn capacity(p: usize) -> Option<usize> {
    CAPACITIES.iter().copied().find(|&cap| cap >= p)
}

/// The shared memory of the working vectors at capacity `cap`: two vectors of the kind's
/// shared planes of (cap + 1)² values.
fn shared_bytes(cap: usize, kind: HelmholtzRcrKind, precision: Precision) -> usize {
    let bytes = match precision {
        Precision::F32 => 4,
        Precision::F64 => 8,
    };
    2 * kind.shared_planes() * (cap + 1) * (cap + 1) * bytes
}

/// The largest degree a device runs on the kind's path in f64: the largest capacity whose
/// working vectors fit its shared memory, or `None` if none does.
pub fn rcr_max_degree(info: &DeviceInfo, kind: HelmholtzRcrKind) -> Option<usize> {
    CAPACITIES
        .iter()
        .copied()
        .filter(|&cap| shared_bytes(cap, kind, Precision::F64) <= info.max_shared_memory)
        .max()
}

/// One level call's inputs besides the output.
#[derive(Clone, Copy, Debug)]
pub struct HelmholtzRcrInputs<'a, T: DeviceFloat> {
    /// The rows with an entry, built for `view`.
    pub plan: &'a HelmholtzRcrPlan,
    /// The call's rows and entries (input box, group).
    pub view: &'a GroupedView,
    /// The call's tables.
    pub tables: &'a HelmholtzRcrTables<T>,
    /// The path and planes.
    pub kind: HelmholtzRcrKind,
    /// The expansions per box, m.
    pub vectors: usize,
    /// The stride degree q_in ≥ p_in of the input expansions.
    pub input_degree: usize,
    /// The stride degree q_out ≥ p_out of the output expansions.
    pub output_degree: usize,
    /// The box index of the input slice's first box (at most the plan's first source).
    pub first_input: usize,
    /// The input expansions of boxes `first_input..view.sources_bound()`.
    pub input: DeviceSlice<'a, T>,
}

/// One level call (module documentation): adds, for every row t of the view, the translation
/// of the input expansions of each entry (s, g) of its row by the shift of group g into block
/// t of `output`, in row order, in `layout`. One launch, whose cubes along z are the vectors;
/// nothing for a view without entries. It allocates nothing.
///
/// # Errors
///
/// [`KernelError::WrongDevice`] if a buffer belongs to another device;
/// [`KernelError::UnsupportedPrecision`] for f32 (f64 only at H7's close);
/// [`KernelError::UnsupportedLayout`] if the device cannot run `layout` at the larger degree
/// ([`RcrLayout::check`]).
///
/// # Panics
///
/// If the plan was not built for the view, the view has more groups than the tables, the kind
/// does not match the tables (real or complex) or has other than 1 or 2 input planes, a stride
/// degree is below its step's, `first_input` exceeds the plan's first source, no vector or more
/// than the device's cubes along z, or
/// a slice does not hold its boxes' expansions: the input `(sources_bound − first_input)`
/// blocks of m · in planes · (q_in + 1)², the output one block of m · out planes ·
/// (q_out + 1)² per row.
pub fn helmholtz_rcr<T: DeviceFloat>(
    device: &mut Device,
    layout: RcrLayout,
    inputs: &HelmholtzRcrInputs<'_, T>,
    output: DeviceSliceMut<'_, T>,
) -> Result<(), KernelError> {
    let HelmholtzRcrInputs {
        plan,
        view,
        tables,
        kind,
        vectors,
        input_degree,
        output_degree,
        first_input,
        input,
    } = *inputs;
    for owner in [
        plan.rows.as_slice().device(),
        view.row_offsets().device(),
        view.sources().device(),
        view.groups().device(),
        tables.starts.as_slice().device(),
        tables.coaxial_re.as_slice().device(),
        tables.coaxial_im.as_slice().device(),
        tables.blocks.as_slice().device(),
        tables.selectors.as_slice().device(),
        tables.azimuths.as_slice().device(),
        input.device(),
        output.device(),
    ] {
        device.check_owner(owner)?;
    }
    if T::FLOAT != Precision::F64 {
        return Err(KernelError::UnsupportedPrecision {
            backend: device.backend(),
            precision: T::FLOAT,
        });
    }
    kind.check();
    let (p_in, p_out) = (tables.p_in, tables.p_out);
    let p = p_in.max(p_out);
    layout.check(device.info(), p, kind, T::FLOAT)?;
    assert!(
        view.nrows() == plan.nrows
            && view.len() == plan.len
            && view.sources_bound() == plan.sources_bound,
        "helmholtz_rcr: the plan was built for another view"
    );
    assert!(
        view.ngroups() <= tables.groups,
        "helmholtz_rcr: {} groups for tables of {}",
        view.ngroups(),
        tables.groups
    );
    assert_eq!(
        matches!(kind, HelmholtzRcrKind::Complex { .. }),
        tables.complex,
        "helmholtz_rcr: a {kind} call with {} tables",
        if tables.complex { "complex" } else { "real" }
    );
    assert!(
        vectors > 0 && vectors <= device.info().max_cube_count.2 as usize,
        "helmholtz_rcr: {vectors} vectors, the cubes along z take 1 to {}",
        device.info().max_cube_count.2
    );
    assert!(
        input_degree >= p_in && output_degree >= p_out,
        "helmholtz_rcr: stride degrees {input_degree} and {output_degree} for a step from \
         {p_in} to {p_out}"
    );
    assert!(
        first_input <= plan.first_source,
        "helmholtz_rcr: the input starts at box {first_input}, the view reads box {}",
        plan.first_source
    );
    let (in_stride, out_stride) = (
        (input_degree + 1) * (input_degree + 1),
        (output_degree + 1) * (output_degree + 1),
    );
    let (in_box, out_box) = (
        vectors * kind.in_planes() * in_stride,
        vectors * kind.out_planes() * out_stride,
    );
    assert_eq!(
        input.len(),
        (plan.sources_bound - first_input) * in_box,
        "helmholtz_rcr: the input holds {} values, not {} boxes of {in_box}",
        input.len(),
        plan.sources_bound - first_input
    );
    assert_eq!(
        output.len(),
        plan.nrows * out_box,
        "helmholtz_rcr: the output holds {} values, not {} rows of {out_box}",
        output.len(),
        plan.nrows
    );
    if plan.is_empty() {
        return Ok(());
    }
    assert!(
        u32::try_from(input.offset() + input.len()).is_ok()
            && u32::try_from(output.offset() + output.len()).is_ok(),
        "helmholtz_rcr: the expansions exceed the 32-bit index range"
    );
    let cap = capacity(p).expect("checked by the layout");
    let RcrLayout::Cube { units } = layout;
    let active = plan.rows.len();
    let (cubes_x, cubes_y) = cube_grid(device.info(), active);
    let launches = u32::try_from(vectors).expect("the vectors fit in u32");
    let (complex, planes) = match kind {
        HelmholtzRcrKind::Real { planes } => (false, planes),
        HelmholtzRcrKind::Complex { in_planes } => (true, in_planes),
    };
    let (rh, rl) = plan.rows.as_slice().binding();
    let (oh, ol) = view.row_offsets().binding();
    let (sh, sl) = view.sources().binding();
    let (gh, gl) = view.groups().binding();
    let (xh, xl) = tables.selectors.as_slice().binding();
    let (ah, al) = tables.azimuths.as_slice().binding();
    let (th, tl) = tables.starts.as_slice().binding();
    let (ch, cl) = tables.coaxial_re.as_slice().binding();
    let (ih_, il_) = tables.coaxial_im.as_slice().binding();
    let (bh, bl) = tables.blocks.as_slice().binding();
    let (nh, nl) = input.binding();
    let (uh, ul) = output.binding();
    let scalars = RcrScalars {
        active: active as u32,
        p_in: p_in as u32,
        p_out: p_out as u32,
        in_stride: in_stride as u32,
        out_stride: out_stride as u32,
        in_box: in_box as u32,
        out_box: out_box as u32,
        first_input: first_input as u32,
        input_offset: input.offset() as u32,
        output_offset: output.offset() as u32,
        step_len: coaxial_len(p_in, p_out) as u32,
        block_len: tables.block_len as u32,
    };
    let client = device.client().clone();
    // SAFETY: every handle is a whole buffer with its element count. The kernel reads the rows
    // list at r < active (its length), each a row t < nrows of the view (built from its row
    // offsets), the row offsets t and t + 1 (a validated CSR of nrows + 1 offsets) and the
    // sources and groups of the row's entries. Each group g < ngroups ≤ groups (asserted)
    // addresses the selectors and azimuths 2 g + 0..2 < 2 groups; its step and block set were
    // checked below the counts of the coaxial steps and block sets at upload, and the kernel
    // reads within one step (the starts of the min(p_in, p_out) + 1 orders, uploaded for these
    // degrees, and row offsets within the step's coaxial_len values) and within one set (degree
    // n ≤ max(p_in, p_out) at compact_offset(n + 1) ≤ block_len, checked at upload); a real
    // call reads no imaginary part. Sources s lie below sources_bound (the view's validated bound,
    // the plan's, asserted), and the kernel skips an entry with s < first_input, so the input is
    // read at its offset plus (s − first_input) in_box
    // + v · in planes · in_stride + plane · in_stride + k, k < (p_in + 1)² ≤ in_stride, within
    // input.len() (asserted), and row t's output at its offset plus t out_box + the same within
    // the out block, within output.len() (asserted); every such offset fits in u32 (asserted).
    // v < vectors, the cubes along z. Unit u owns the slots k = u, u + units, … below the
    // capacity's (cap + 1)² ≥ (p + 1)², the only unit that writes them in shared memory and in
    // the output; the shared memory holds two vectors of the kind's shared planes of (cap +
    // 1)² values (checked against the device by the layout), and every unit of a cube reaches
    // every barrier (the row and its entries are the cube's). Cubes past `active` (a 2-D grid)
    // do nothing.
    unsafe {
        rcr_cube_kernel::launch_unchecked::<T>(
            &client,
            CubeCount::Static(cubes_x, cubes_y, launches),
            CubeDim::new_1d(units),
            BufferArg::from_raw_parts(rh, rl),
            BufferArg::from_raw_parts(oh, ol),
            BufferArg::from_raw_parts(sh, sl),
            BufferArg::from_raw_parts(gh, gl),
            BufferArg::from_raw_parts(xh, xl),
            BufferArg::from_raw_parts(ah, al),
            BufferArg::from_raw_parts(th, tl),
            BufferArg::from_raw_parts(ch, cl),
            BufferArg::from_raw_parts(ih_, il_),
            BufferArg::from_raw_parts(bh, bl),
            BufferArg::from_raw_parts(nh, nl),
            BufferArg::from_raw_parts(uh, ul),
            scalars.active,
            scalars.p_in,
            scalars.p_out,
            scalars.in_stride,
            scalars.out_stride,
            scalars.in_box,
            scalars.out_box,
            scalars.first_input,
            scalars.input_offset,
            scalars.output_offset,
            scalars.step_len,
            scalars.block_len,
            complex,
            planes,
            cap,
            units as usize,
        );
    }
    device.count_launch();
    Ok(())
}

/// The run-time scalars of a launch.
struct RcrScalars {
    active: u32,
    p_in: u32,
    p_out: u32,
    in_stride: u32,
    out_stride: u32,
    in_box: u32,
    out_box: u32,
    first_input: u32,
    input_offset: u32,
    output_offset: u32,
    step_len: u32,
    block_len: u32,
}

// --- One slot of each step ----------------------------------------------------------------

/// The degree n of slot k (n² ≤ k < (n + 1)²).
#[cube]
fn degree_of(k: usize) -> usize {
    let mut n = 0usize;
    while (n + 1) * (n + 1) <= k {
        n += 1;
    }
    n
}

/// Slot (n, m) of the z-rotation Oⁿ(R_z(σφ)) of the vector at `x[x0..]`, with (cos φ, σ sin φ)
/// = (`c1`, `s1`): the phase of order |m| by the recursion (c, s) ← (c c₁ − s s₁, s c₁ + c s₁)
/// from (1, 0), then c x₊ − s x₋ at +m and s x₊ + c x₋ at −m; x at m = 0.
#[cube]
fn rotate_z<F: Float, L: List<F> + ?Sized>(x: &L, x0: usize, n: usize, m: i32, c1: F, s1: F) -> F {
    let centre = x0 + n * n + n;
    let mut value = x[centre];
    if m != 0 {
        let mut order = m;
        if m < 0 {
            order = -m;
        }
        let mm = order as usize;
        let mut c = F::new(1.0f32);
        let mut s = F::new(0.0f32);
        for _ in 0..mm {
            let next_c = c * c1 - s * s1;
            s = s * c1 + c * s1;
            c = next_c;
        }
        let u = x[centre + mm];
        let v = x[centre - mm];
        if m > 0 {
            value = c * u - s * v;
        } else {
            value = s * u + c * v;
        }
    }
    value
}

/// Slot (n, a) of the y-blocks of the set at `blocks[b0..]` (compact layout: degree n's
/// cosine half, (n + 1)² values over the slots ≥ 0, then its sine half, n² over the slots < 0,
/// row-major) applied to the vector at `x[x0..]`, or their transposes: one accumulator from
/// zero, an `fma` per column in increasing order (the application's `apply_y`).
#[cube]
#[allow(
    clippy::too_many_arguments,
    reason = "a step's arguments are its buffers and the slot"
)]
fn y_block<F: Float, L: List<F> + ?Sized>(
    x: &L,
    x0: usize,
    blocks: &[F],
    b0: usize,
    n: usize,
    a: i32,
    transpose: bool,
) -> F {
    let start = b0 + n * (2 * n * n + 1) / 3;
    let first = x0 + n * n + n;
    let mut acc = F::new(0.0f32);
    if a >= 0 {
        let row = a as usize;
        for b in 0..n + 1 {
            let mut at = start + row * (n + 1) + b;
            if transpose {
                at = start + b * (n + 1) + row;
            }
            acc = fma(blocks[at], x[first + b], acc);
        }
    } else {
        let row = (-a) as usize - 1;
        let sin = start + (n + 1) * (n + 1);
        for b in 0..n {
            let mut at = sin + row * n + b;
            if transpose {
                at = sin + b * n + row;
            }
            acc = fma(blocks[at], x[first - (b + 1)], acc);
        }
    }
    acc
}

// --- The kernel ------------------------------------------------------------------------------

/// The cube layout (module documentation): one cube per row of the rows list and vector, unit u
/// the owner of slots u, u + `units`, ….
#[cube(launch_unchecked)]
#[allow(
    clippy::too_many_arguments,
    reason = "a kernel's arguments are its buffers and scalars"
)]
fn rcr_cube_kernel<F: Float>(
    rows: &[u32],
    row_offsets: &[u32],
    sources: &[u32],
    groups: &[u32],
    selectors: &[u32],
    azimuths: &[F],
    starts: &[u32],
    coaxial_re: &[F],
    coaxial_im: &[F],
    blocks: &[F],
    input: &[F],
    output: &mut [F],
    active: u32,
    p_in: u32,
    p_out: u32,
    in_stride: u32,
    out_stride: u32,
    in_box: u32,
    out_box: u32,
    first_input: u32,
    input_offset: u32,
    output_offset: u32,
    step_len: u32,
    block_len: u32,
    #[comptime] complex: bool,
    #[comptime] planes: usize,
    #[comptime] cap: usize,
    #[comptime] units: usize,
) {
    let slots = comptime!((cap + 1) * (cap + 1));
    let per_unit = comptime!(((cap + 1) * (cap + 1)).div_ceil(units));
    let shared_planes = comptime!(if complex { 2 } else { 1 });
    let out_planes = comptime!(if complex { 2 } else { planes });
    let mut first = Shared::<[F]>::new_slice(comptime!(shared_planes * slots));
    let mut second = Shared::<[F]>::new_slice(comptime!(shared_planes * slots));
    let mut acc = Array::<F>::new(comptime!(per_unit * out_planes));
    let cube = CUBE_POS_Y as usize * CUBE_COUNT_X as usize + CUBE_POS_X as usize;
    // The row and its entries are the same for every unit of the cube, so every barrier below
    // is reached by all of them or by none.
    if cube < active as usize {
        let t = rows[cube] as usize;
        let v = CUBE_POS_Z as usize;
        let unit = UNIT_POS as usize;
        let (p_in, p_out) = (p_in as usize, p_out as usize);
        let n_in = (p_in + 1) * (p_in + 1);
        let n_out = (p_out + 1) * (p_out + 1);
        let in_stride = in_stride as usize;
        let out_stride = out_stride as usize;
        let in_vector = planes * in_stride;
        let out0 = output_offset as usize + t * out_box as usize + v * out_planes * out_stride;
        for q in 0..per_unit {
            let k = unit + q * units;
            for plane in 0..out_planes {
                let mut value = F::new(0.0f32);
                if k < n_out {
                    value = output[out0 + plane * out_stride + k];
                }
                acc[q * out_planes + plane] = value;
            }
        }
        for e in row_offsets[t] as usize..row_offsets[t + 1] as usize {
            // An entry below the input slice (a plan of another view) is skipped: the
            // entry is the cube's, so every unit skips it alike.
            if sources[e] >= first_input {
                let s = sources[e] as usize - first_input as usize;
                let x0 = input_offset as usize + s * in_box as usize + v * in_vector;
                let g = groups[e] as usize;
                let c0 = selectors[2 * g] as usize * step_len as usize;
                let b0 = selectors[2 * g + 1] as usize * block_len as usize;
                let c1 = azimuths[2 * g];
                let s1 = azimuths[2 * g + 1];
                if complex {
                    // 1. Each input plane: z by −φ into `first`, the transposed y-block into
                    // `second`.
                    for plane in 0..planes {
                        for q in 0..per_unit {
                            let k = unit + q * units;
                            if k < n_in {
                                let n = degree_of(k);
                                let m = k as i32 - (n * n + n) as i32;
                                first[plane * slots + k] = rotate_z::<F, [F]>(
                                    input,
                                    x0 + plane * in_stride,
                                    n,
                                    m,
                                    c1,
                                    -s1,
                                );
                            }
                        }
                    }
                    sync_cube();
                    for plane in 0..planes {
                        for q in 0..per_unit {
                            let k = unit + q * units;
                            if k < n_in {
                                let n = degree_of(k);
                                let m = k as i32 - (n * n + n) as i32;
                                second[plane * slots + k] = y_block::<F, Shared<[F]>>(
                                    &first,
                                    plane * slots,
                                    blocks,
                                    b0,
                                    n,
                                    m,
                                    true,
                                );
                            }
                        }
                    }
                    sync_cube();
                    // 2. The complex coaxial step into `first`'s two planes.
                    for q in 0..per_unit {
                        let k = unit + q * units;
                        if k < n_out {
                            let n = degree_of(k);
                            let m = k as i32 - (n * n + n) as i32;
                            let mut order = m;
                            if m < 0 {
                                order = -m;
                            }
                            let mm = order as usize;
                            let mut sr = F::new(0.0f32);
                            let mut si = F::new(0.0f32);
                            if mm <= p_in {
                                let width = p_in + 1 - mm;
                                let row = c0 + starts[mm] as usize + (n - mm) * width;
                                for j in 0..width {
                                    let n2 = mm + j;
                                    let at = n2 * n2 + n2;
                                    let mut slot = at + mm;
                                    if m < 0 {
                                        slot = at - mm;
                                    }
                                    let re = coaxial_re[row + j];
                                    let im = coaxial_im[row + j];
                                    let xr = second[slot];
                                    if comptime!(planes == 2) {
                                        let xi = second[slots + slot];
                                        sr = fma(re, xr, sr);
                                        sr = fma(-im, xi, sr);
                                        si = fma(re, xi, si);
                                        si = fma(im, xr, si);
                                    } else {
                                        sr = fma(re, xr, sr);
                                        si = fma(im, xr, si);
                                    }
                                }
                            }
                            first[k] = sr;
                            first[slots + k] = si;
                        }
                    }
                    sync_cube();
                    // 3. Each output plane: the y-block into `second`, then z by φ, added.
                    for plane in 0..2usize {
                        for q in 0..per_unit {
                            let k = unit + q * units;
                            if k < n_out {
                                let n = degree_of(k);
                                let m = k as i32 - (n * n + n) as i32;
                                second[plane * slots + k] = y_block::<F, Shared<[F]>>(
                                    &first,
                                    plane * slots,
                                    blocks,
                                    b0,
                                    n,
                                    m,
                                    false,
                                );
                            }
                        }
                    }
                    sync_cube();
                    for plane in 0..2usize {
                        for q in 0..per_unit {
                            let k = unit + q * units;
                            if k < n_out {
                                let n = degree_of(k);
                                let m = k as i32 - (n * n + n) as i32;
                                let y = rotate_z::<F, Shared<[F]>>(
                                    &second,
                                    plane * slots,
                                    n,
                                    m,
                                    c1,
                                    s1,
                                );
                                acc[q * 2 + plane] += y;
                            }
                        }
                    }
                } else {
                    // The real path: each plane translated in turn.
                    for plane in 0..planes {
                        for q in 0..per_unit {
                            let k = unit + q * units;
                            if k < n_in {
                                let n = degree_of(k);
                                let m = k as i32 - (n * n + n) as i32;
                                first[k] = rotate_z::<F, [F]>(
                                    input,
                                    x0 + plane * in_stride,
                                    n,
                                    m,
                                    c1,
                                    -s1,
                                );
                            }
                        }
                        sync_cube();
                        for q in 0..per_unit {
                            let k = unit + q * units;
                            if k < n_in {
                                let n = degree_of(k);
                                let m = k as i32 - (n * n + n) as i32;
                                second[k] =
                                    y_block::<F, Shared<[F]>>(&first, 0, blocks, b0, n, m, true);
                            }
                        }
                        sync_cube();
                        for q in 0..per_unit {
                            let k = unit + q * units;
                            if k < n_out {
                                let n = degree_of(k);
                                let m = k as i32 - (n * n + n) as i32;
                                let mut order = m;
                                if m < 0 {
                                    order = -m;
                                }
                                let mm = order as usize;
                                let mut sum = F::new(0.0f32);
                                if mm <= p_in {
                                    let width = p_in + 1 - mm;
                                    let row = c0 + starts[mm] as usize + (n - mm) * width;
                                    for j in 0..width {
                                        let n2 = mm + j;
                                        let at = n2 * n2 + n2;
                                        let mut slot = at + mm;
                                        if m < 0 {
                                            slot = at - mm;
                                        }
                                        sum = fma(coaxial_re[row + j], second[slot], sum);
                                    }
                                }
                                first[k] = sum;
                            }
                        }
                        sync_cube();
                        for q in 0..per_unit {
                            let k = unit + q * units;
                            if k < n_out {
                                let n = degree_of(k);
                                let m = k as i32 - (n * n + n) as i32;
                                second[k] =
                                    y_block::<F, Shared<[F]>>(&first, 0, blocks, b0, n, m, false);
                            }
                        }
                        sync_cube();
                        for q in 0..per_unit {
                            let k = unit + q * units;
                            if k < n_out {
                                let n = degree_of(k);
                                let m = k as i32 - (n * n + n) as i32;
                                let y = rotate_z::<F, Shared<[F]>>(&second, 0, n, m, c1, s1);
                                acc[q * out_planes + plane] += y;
                            }
                        }
                    }
                }
            }
        }
        for q in 0..per_unit {
            let k = unit + q * units;
            if k < n_out {
                for plane in 0..out_planes {
                    output[out0 + plane * out_stride + k] = acc[q * out_planes + plane];
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_compact_layout_is_tetraleaf_maths() {
        use tetraleaf_math::orthonormal::rotation as math;
        for n in 0..=130 {
            assert_eq!(compact_offset(n), math::compact_offset(n), "degree {n}");
            assert_eq!(
                compact_blocks_len(n),
                math::compact_blocks_len(n),
                "degree {n}"
            );
        }
    }

    #[test]
    fn the_capacities_by_degree() {
        assert_eq!(capacity(0), Some(7));
        assert_eq!(capacity(8), Some(15));
        assert_eq!(capacity(31), Some(31));
        assert_eq!(capacity(84), Some(84));
        assert_eq!(capacity(119), Some(119));
        assert_eq!(capacity(120), None);
    }

    #[test]
    fn the_largest_degree_by_shared_memory() {
        let mut info = DeviceInfo {
            backend: BackendKind::Cpu,
            name: "test".into(),
            compiler: "test".into(),
            cubecl_version: "test",
            f32: true,
            f64: true,
            plane_size: (1, 1),
            max_shared_memory: 32 * 1024,
            max_units_per_cube: 1024,
            max_cube_count: (65_535, 65_535, 65_535),
            max_memory: None,
        };
        let (real, complex) = (
            HelmholtzRcrKind::Real { planes: 2 },
            HelmholtzRcrKind::Complex { in_planes: 2 },
        );
        assert_eq!(rcr_max_degree(&info, complex), Some(31));
        assert_eq!(rcr_max_degree(&info, real), Some(31));
        info.max_shared_memory = 232_448;
        assert_eq!(rcr_max_degree(&info, complex), Some(84));
        assert_eq!(rcr_max_degree(&info, real), Some(119));
        info.max_shared_memory = 1024;
        assert_eq!(rcr_max_degree(&info, complex), None);
    }

    #[test]
    fn the_coaxial_length() {
        // Square steps: Σ (p + 1 − m)², the Laplace rotation's coaxial_len.
        for p in 0..20 {
            assert_eq!(coaxial_len(p, p), (p + 1) * (p + 2) * (2 * p + 3) / 6);
        }
        assert_eq!(coaxial_len(2, 4), 5 * 3 + 4 * 2 + 3);
        assert_eq!(coaxial_len(4, 2), 3 * 5 + 2 * 4 + 3);
    }
}
