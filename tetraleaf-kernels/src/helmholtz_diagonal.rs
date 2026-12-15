//! The device kernels of the diagonal form of the Helmholtz M2L (Helmholtz CH7.4a): S → F of
//! expansions into signatures, the pair step over a level's targets and F → R of accumulators into
//! locals, in f64 (CONVENTIONS §3.15, "Signatures"; docs/design/helmholtz-fmm-proposal.md §5.4,
//! §6.5 "Diagonal M2L" and "Transforms", §6.7; decision D10: the transform as a GEMM).
//!
//! # What the calls compute
//!
//! Each restates `tetraleaf_tables::helmholtz::diagonal` in its order of operations, on the
//! tables' own values (`Conversions`' Legendre and φ tables, `DiagonalM2l`'s transfer functions;
//! `tetraleaf-exec` hands them over, and this crate does not depend on the tables crate):
//!
//! - [`diagonal_s2f`]: per column (a box and a vector) of a batch, the gather of the stored
//!   expansion's four real planes [Re +μ, Im +μ, Re −μ, Im −μ] times (−i)ⁿ (a one-plane
//!   expansion has a zero imaginary plane); per order μ and parity the Legendre product (rings
//!   0..=p by the parity's degrees) into the rings' sums E and O; ring i takes E + O and ring
//!   2p − i takes E − O; per residue r = μ mod 4 the φ product (the 2 (⌊N_φ/8⌋ + 1) base rows
//!   of cosines and sines by the residue's orders) and the azimuths' combination
//!   F(φ_J) = ((X₀ + X₁) + X₂) + X₃ by signs from the base azimuths: the signature, written.
//! - [`diagonal_pairs`]: per accumulator (a target and a vector) and sample, the target's
//!   diagonal entries (a source signature and a V offset) in row order, g ← g + W_o(S ŝ) f, W_o
//!   the offset's class read through its symmetry (a ring flip and an affine azimuth map).
//! - [`diagonal_f2r`]: per column, per residue the samples folded onto the base azimuths by the
//!   same signs (each base's azimuths in ascending order) and the transposed φ product; the
//!   rings folded into E = near + far and O = near − far (the equator: E = O = near); the
//!   transposed Legendre product (degrees by rings); iⁿ times the sums added into the column's
//!   local.
//!
//! The products are one batched GEMM kernel ([`DiagonalLayout`]): per batch entry a row-major
//! A (a table) times a row-major B into C, each element one accumulator from zero, an `fma` per
//! inner index in ascending order, the tiles of k staged in shared memory. The other steps are
//! elementwise launches, each output value owned by one unit.
//!
//! # Storage
//!
//! Expansions as `tetraleaf-exec`'s densities lay them out: a box holds m expansions one after
//! the other, each of its planes of (q + 1)² coefficients (q ≥ p, the stride degree) in the
//! layout idx(n, m) = n² + n + m of §3.6, of which the calls read or add into the first
//! (p + 1)²; multipoles of one or two planes, locals of two. A signature or an accumulator is
//! (2p + 1) N_φ complex samples at i N_φ + j (CONVENTIONS §3.15), each sample two values (re,
//! im), one column after another at a stride of at least that many samples. The scratch
//! ([`DiagonalScratch`]) holds the gathered planes X, the rings' sums Y and the φ step's Z of a
//! batch; its layout is this module's.
//!
//! # Contracts
//!
//! The device rounds as the tables do but for `fma` (every product of a GEMM fused into its
//! sum; the pair's complex product re-associated: re · re then −im · im into the real part,
//! re · im then im · re into the imaginary part, each an `fma`); the gathers, signs, folds and
//! E ± O are the tables' operations. So it agrees with the tables to rounding, and the tests
//! hold it to (docs/helmholtz/tasks/CH7.4a.md; `tests/kernels/translate/helmholtz_diagonal.rs`):
//! S → F and F → R per box within 256 u of the box's largest value (the conversions' own
//! contract against the reference); the pair within 4 (n + 1) u A per sample, n the target's
//! entries and A = |g₀| + Σ |w| |f|; the chain S → F, pair, F → R of a V offset within E of its
//! class from the tables' chain (relative ℓ2: the transfer function amplifies the rounding of
//! both, as the bound E's rounding term says) and within 2E of RCR, CH4.2's acceptance.
//!
//! # Layout ([`DiagonalLayout`])
//!
//! The GEMM: one cube per tile of 4 s rows by 4 s columns of an entry, s × s units each owning a
//! 4 × 4 block, the A and B tiles of 16 k in shared memory, the cubes along z the entries;
//! s = 16 on a GPU (the tile of CH0.5's spike) and 1 on the CPU runtime (a multi-unit cube's
//! `sync_cube` spins there; correctness only, as the other Helmholtz kernels). The elementwise
//! launches take the device's elementwise grid (`Device::elementwise_grid`).
//!
//! # Order and determinism
//!
//! Every output value has one owner and a chain fixed by the tables' order, which reads its own
//! column alone: a column's signature, local and accumulator do not depend on the batch, its
//! position in it, the launch or the units (bit for bit, tested). No atomics. The degree, N_φ
//! and the batch are run-time scalars: each kernel compiles once per backend and layout, not per
//! degree.
//!
//! # Launch
//!
//! [`DiagonalConversions::upload`] and [`DiagonalTransfers::upload`] upload a level's tables
//! once; [`DiagonalScratch::new`] allocates a batch's scratch; [`DiagonalPairs::upload`]
//! validates and uploads a level's diagonal entries. [`diagonal_s2f`] is 3 + 2 · (residues)
//! launches, [`diagonal_f2r`] 3 + 2 · (residues), [`diagonal_pairs`] one; nothing for an empty
//! batch, no allocation.

use std::fmt;
use std::ops::Range;

use cubecl::prelude::*;

use crate::buffer::{
    DeviceBuffer, DeviceFloat, DeviceSlice, DeviceSliceMut, IndexBuffer, IndexSlice,
};
use crate::device::{BackendKind, Device, DeviceInfo, Precision};
use crate::error::KernelError;

/// The number of V offsets (`tetraleaf_tables::geometry::m2l_offsets`).
pub const OFFSET_COUNT: usize = 316;

/// The rows and the columns of a GEMM unit's block.
const BLOCK: usize = 4;
/// The inner indices staged in shared memory per step.
const DEPTH: usize = 16;
/// The words of a GEMM descriptor.
const WORDS: usize = 9;
/// No class (the transfers' marker of an offset whose class is not stored).
const NONE: u32 = u32::MAX;

// --- Tables -----------------------------------------------------------------------------------

/// The host arrays of one level's conversions (`tetraleaf_tables::helmholtz::diagonal::
/// Conversions`' values and layout accessors).
#[derive(Clone, Copy, Debug)]
pub struct DiagonalConversionArrays<'a, T> {
    /// The degree p.
    pub p: usize,
    /// N_φ, a multiple of 4.
    pub azimuths: usize,
    /// The base azimuths, ⌊N_φ/8⌋ + 1.
    pub bases: usize,
    /// The Legendre tables (`legendre_values`).
    pub legendre: &'a [T],
    /// Per order the offsets of [S → F even, S → F odd, F → R even, F → R odd]
    /// (`legendre_offsets`).
    pub legendre_at: &'a [[usize; 4]],
    /// The φ tables (`phi_values`).
    pub phi: &'a [T],
    /// Per residue the offsets of the forward and the transposed table (`phi_offsets`).
    pub phi_at: [[usize; 2]; 4],
    /// Per azimuth its base, whether it is reflected and its quarter (`azimuth_map`).
    pub map: &'a [(usize, bool, usize)],
}

/// One level's conversions on the device (module documentation), uploaded once.
#[derive(Debug)]
pub struct DiagonalConversions<T: DeviceFloat> {
    p: usize,
    azimuths: usize,
    bases: usize,
    legendre: DeviceBuffer<T>,
    phi: DeviceBuffer<T>,
    /// Per row of X its order and degree, μ · 2¹⁶ + n.
    rows: IndexBuffer,
    /// Per azimuth its base · 8 + reflected · 4 + quarter.
    map: IndexBuffer,
    /// Per base the first of its azimuths in `fold` (bases + 1 offsets).
    fold_offsets: IndexBuffer,
    /// The azimuths by base, ascending within each.
    fold: IndexBuffer,
    /// The GEMMs' descriptors: S → F's Legendre entries, then per residue the forward and the
    /// transposed φ entry (present residues only), then F → R's Legendre entries.
    descriptors: IndexBuffer,
    /// The descriptors' words on the host, checked against the operands at every launch.
    descriptor_words: Vec<u32>,
    /// Per residue the index of its forward φ entry, or none.
    phi_entry: [Option<usize>; 4],
}

impl<T: DeviceFloat> DiagonalConversions<T> {
    /// Validates the arrays and uploads them (seven uploads).
    ///
    /// # Errors
    ///
    /// As [`Device::upload`].
    ///
    /// # Panics
    ///
    /// If N_φ is not a positive multiple of 4 at least 2p + 1, the bases are not ⌊N_φ/8⌋ + 1,
    /// the layout's offsets do not hold their tables within the values (as the tables' layout of
    /// degree p lays them out), the map has not N_φ entries or one names a base or quarter out of
    /// range, the degree exceeds 2¹⁶ − 1, or the tables exceed the 32-bit index range.
    pub fn upload(
        device: &mut Device,
        arrays: &DiagonalConversionArrays<'_, T>,
    ) -> Result<Self, KernelError> {
        let DiagonalConversionArrays {
            p,
            azimuths,
            bases,
            legendre,
            legendre_at,
            phi,
            phi_at,
            map,
        } = *arrays;
        assert!(
            azimuths > 2 * p && azimuths.is_multiple_of(4) && bases == azimuths / 8 + 1,
            "DiagonalConversions: N_φ = {azimuths} and {bases} bases at degree {p}"
        );
        assert!(p < 1 << 16, "DiagonalConversions: degree {p} above 2¹⁶ − 1");
        assert!(
            u32::try_from(legendre.len()).is_ok() && u32::try_from(phi.len()).is_ok(),
            "DiagonalConversions: the tables exceed the 32-bit index range"
        );
        assert_eq!(
            legendre_at.len(),
            p + 1,
            "DiagonalConversions: {} orders of Legendre offsets at degree {p}",
            legendre_at.len()
        );
        let counts = |mu: usize| ((p - mu) / 2 + 1, (p + 1 - mu) / 2);
        for (mu, at) in legendre_at.iter().enumerate() {
            let (even, odd) = counts(mu);
            for (slot, count) in [(0, even), (1, odd), (2, even), (3, odd)] {
                assert!(
                    at[slot] + (p + 1) * count <= legendre.len(),
                    "DiagonalConversions: order {mu}'s table {slot} past the Legendre values"
                );
            }
        }
        for (r, at) in phi_at.iter().enumerate() {
            let count = orders(p, r);
            assert!(
                at[0] + 2 * bases * count <= phi.len() && at[1] + 2 * bases * count <= phi.len(),
                "DiagonalConversions: residue {r}'s tables past the φ values"
            );
        }
        assert_eq!(
            map.len(),
            azimuths,
            "DiagonalConversions: {} azimuths in the map, N_φ = {azimuths}",
            map.len()
        );
        let mut packed = Vec::with_capacity(azimuths);
        let mut by_base = vec![Vec::new(); bases];
        for (jj, &(base, reflected, quarter)) in map.iter().enumerate() {
            assert!(
                base < bases && quarter < 4,
                "DiagonalConversions: azimuth {jj} has base {base} of {bases}, quarter {quarter}"
            );
            packed.push((base * 8 + usize::from(reflected) * 4 + quarter) as u32);
            by_base[base].push(jj as u32);
        }
        let mut fold_offsets = Vec::with_capacity(bases + 1);
        let mut fold = Vec::with_capacity(azimuths);
        for list in &by_base {
            fold_offsets.push(fold.len() as u32);
            fold.extend(list);
        }
        fold_offsets.push(fold.len() as u32);

        // X's rows: per order μ the even degrees, then the odd.
        let mut rows = Vec::new();
        let mut x_row = Vec::with_capacity(p + 1);
        for mu in 0..=p {
            x_row.push(rows.len());
            for parity in 0..2 {
                for n in (mu + parity..=p).step_by(2) {
                    rows.push((mu << 16 | n) as u32);
                }
            }
        }
        // Y's rows: by residue, then order.
        let residue_row = |r: usize| (0..r).map(|q| orders(p, q)).sum::<usize>();
        let y_row = |mu: usize| residue_row(mu % 4) + mu / 4;
        let slots = 2 * (p + 1);
        let mut descriptors: Vec<u32> = Vec::new();

        for (mu, at) in legendre_at.iter().enumerate() {
            let (even, odd) = counts(mu);
            for (parity, count) in [(0, even), (1, odd)] {
                // [m, n/W, k, a0, lda, b0/W, ldb/W, c0/W, ldc/W]
                push(
                    &mut descriptors,
                    [
                        p + 1,
                        1,
                        count,
                        at[parity],
                        count.max(1),
                        x_row[mu] + parity * even,
                        1,
                        y_row(mu) * slots + parity,
                        2,
                    ],
                );
            }
        }
        let mut phi_entry = [None; 4];
        for (r, at) in phi_at.iter().enumerate() {
            let count = orders(p, r);
            if count == 0 {
                continue;
            }
            phi_entry[r] = Some(descriptors.len() / WORDS);
            push(
                &mut descriptors,
                [
                    2 * bases,
                    slots,
                    count,
                    at[0],
                    count,
                    residue_row(r) * slots,
                    slots,
                    0,
                    slots,
                ],
            );
            push(
                &mut descriptors,
                [
                    count,
                    slots,
                    2 * bases,
                    at[1],
                    2 * bases,
                    0,
                    slots,
                    residue_row(r) * slots,
                    slots,
                ],
            );
        }
        for (mu, at) in legendre_at.iter().enumerate() {
            let (even, odd) = counts(mu);
            for (parity, count) in [(0, even), (1, odd)] {
                push(
                    &mut descriptors,
                    [
                        count,
                        1,
                        p + 1,
                        at[2 + parity],
                        p + 1,
                        y_row(mu) * slots + parity,
                        2,
                        x_row[mu] + parity * even,
                        1,
                    ],
                );
            }
        }
        Ok(Self {
            p,
            azimuths,
            bases,
            legendre: device.upload(legendre)?,
            phi: device.upload(phi)?,
            rows: device.upload_indices(&rows)?,
            map: device.upload_indices(&packed)?,
            fold_offsets: device.upload_indices(&fold_offsets)?,
            fold: device.upload_indices(&fold)?,
            descriptors: device.upload_indices(&descriptors)?,
            descriptor_words: descriptors,
            phi_entry,
        })
    }

    /// The degree p.
    pub fn degree(&self) -> usize {
        self.p
    }

    /// N_φ.
    pub fn azimuths(&self) -> usize {
        self.azimuths
    }

    /// The samples of a signature, (2p + 1) N_φ.
    pub fn samples(&self) -> usize {
        (2 * self.p + 1) * self.azimuths
    }

    /// The Legendre entries' descriptor range of S → F (0) or F → R (1).
    fn legendre_entries(&self, direction: usize) -> Range<usize> {
        let count = 2 * (self.p + 1);
        let phi = 2 * self.phi_entry.iter().flatten().count();
        if direction == 0 {
            0..count
        } else {
            count + phi..2 * count + phi
        }
    }
}

/// Appends a GEMM descriptor.
fn push(descriptors: &mut Vec<u32>, d: [usize; WORDS]) {
    descriptors.extend(d.map(|w| u32::try_from(w).expect("a descriptor fits in u32")));
}

/// The residues' orders: μ = r, r + 4, … ≤ p.
fn orders(p: usize, r: usize) -> usize {
    if r > p { 0 } else { (p - r) / 4 + 1 }
}

/// The rows of X (the gathered planes): Σ_μ (p + 1 − μ).
fn x_rows(p: usize) -> usize {
    (p + 1) * (p + 2) / 2
}

/// How one V offset reads its class's transfer function
/// (`tetraleaf_tables::helmholtz::diagonal::OffsetMap`, with the class's position in the
/// values).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct DiagonalOffset {
    /// The first sample of the offset's class in [`DiagonalTransferArrays::values`], or `None`
    /// where the class is not stored (the offset is not diagonal).
    pub class_start: Option<usize>,
    /// Whether ring i reads ring 2p − i.
    pub flip_rings: bool,
    /// The class's azimuth read at j = 0.
    pub start: usize,
    /// Whether the azimuth map reverses the direction.
    pub reverse: bool,
}

/// The host arrays of one level's transfer functions.
#[derive(Clone, Copy, Debug)]
pub struct DiagonalTransferArrays<'a, T> {
    /// The degree p.
    pub p: usize,
    /// N_φ.
    pub azimuths: usize,
    /// The stored classes' samples W_c (`DiagonalM2l::class_samples`), each (2p + 1) N_φ
    /// complex samples as (re, im) pairs, one class after another.
    pub values: &'a [T],
    /// The 316 V offsets, by table index.
    pub offsets: &'a [DiagonalOffset],
}

/// One level's transfer functions on the device, uploaded once.
#[derive(Debug)]
pub struct DiagonalTransfers<T: DeviceFloat> {
    p: usize,
    azimuths: usize,
    values: DeviceBuffer<T>,
    /// Per offset [class start or NONE, flags (flip 1, reverse 2), start azimuth].
    offsets: IndexBuffer,
    stored: [bool; OFFSET_COUNT],
}

impl<T: DeviceFloat> DiagonalTransfers<T> {
    /// Validates the arrays and uploads them (two uploads).
    ///
    /// # Errors
    ///
    /// As [`Device::upload`].
    ///
    /// # Panics
    ///
    /// If there are not 316 offsets, a stored class's samples lie past the values, a start
    /// azimuth is not below N_φ, or the values exceed the 32-bit index range.
    pub fn upload(
        device: &mut Device,
        arrays: &DiagonalTransferArrays<'_, T>,
    ) -> Result<Self, KernelError> {
        let DiagonalTransferArrays {
            p,
            azimuths,
            values,
            offsets,
        } = *arrays;
        assert_eq!(
            offsets.len(),
            OFFSET_COUNT,
            "DiagonalTransfers: {} offsets",
            offsets.len()
        );
        let samples = (2 * p + 1) * azimuths;
        assert!(
            u32::try_from(values.len()).is_ok(),
            "DiagonalTransfers: the values exceed the 32-bit index range"
        );
        let zero = [T::from_int(0)];
        let mut words = Vec::with_capacity(3 * OFFSET_COUNT);
        let mut stored = [false; OFFSET_COUNT];
        for (d, o) in offsets.iter().enumerate() {
            assert!(
                o.start < azimuths,
                "DiagonalTransfers: offset {d} starts at azimuth {} of {azimuths}",
                o.start
            );
            let start = match o.class_start {
                Some(s) => {
                    assert!(
                        2 * (s + samples) <= values.len(),
                        "DiagonalTransfers: offset {d}'s class at sample {s} past the values"
                    );
                    stored[d] = true;
                    s as u32
                }
                None => NONE,
            };
            words.extend([
                start,
                u32::from(o.flip_rings) + 2 * u32::from(o.reverse),
                o.start as u32,
            ]);
        }
        Ok(Self {
            p,
            azimuths,
            values: device.upload(if values.is_empty() { &zero } else { values })?,
            offsets: device.upload_indices(&words)?,
            stored,
        })
    }

    /// Whether offset d's class is stored.
    pub fn has_offset(&self, d: usize) -> bool {
        self.stored.get(d).copied().unwrap_or(false)
    }

    /// The samples of a signature, (2p + 1) N_φ.
    pub fn samples(&self) -> usize {
        (2 * self.p + 1) * self.azimuths
    }
}

/// A level's diagonal entries, by target row: per row its entries (a source's signature slot
/// and a V offset whose class is stored) in row order, uploaded once.
#[derive(Debug)]
pub struct DiagonalPairs {
    /// The offsets the entries use: each must be stored in the transfers of a launch.
    used: [bool; OFFSET_COUNT],
    row_offsets: IndexBuffer,
    slots: IndexBuffer,
    offsets: IndexBuffer,
    nrows: usize,
    len: usize,
    slot_bound: usize,
}

impl DiagonalPairs {
    /// Validates the view (`row_offsets` a CSR of the rows, each entry's slot below
    /// `slot_bound` and its offset's class stored in `transfers`) and uploads it (three uploads).
    ///
    /// # Errors
    ///
    /// As [`Device::upload`].
    ///
    /// # Panics
    ///
    /// If the offsets are not a CSR over the entries, the slots and offsets are not as many, a
    /// slot is at or above `slot_bound`, or an offset is not diagonal in `transfers`.
    pub fn upload<T: DeviceFloat>(
        device: &mut Device,
        row_offsets: &[u32],
        slots: &[u32],
        offsets: &[u32],
        slot_bound: usize,
        transfers: &DiagonalTransfers<T>,
    ) -> Result<Self, KernelError> {
        assert!(
            !row_offsets.is_empty()
                && row_offsets[0] == 0
                && row_offsets.windows(2).all(|w| w[0] <= w[1])
                && *row_offsets.last().expect("not empty") as usize == slots.len()
                && slots.len() == offsets.len(),
            "DiagonalPairs: the row offsets are not a CSR over {} entries",
            slots.len()
        );
        for (e, (&s, &d)) in slots.iter().zip(offsets).enumerate() {
            assert!(
                (s as usize) < slot_bound && transfers.has_offset(d as usize),
                "DiagonalPairs: entry {e} has slot {s} of {slot_bound} and offset {d} (diagonal: \
                 {})",
                transfers.has_offset(d as usize)
            );
        }
        let pad = |x: &[u32]| if x.is_empty() { vec![0] } else { x.to_vec() };
        let mut used = [false; OFFSET_COUNT];
        for &d in offsets {
            used[d as usize] = true;
        }
        Ok(Self {
            used,
            row_offsets: device.upload_indices(row_offsets)?,
            slots: device.upload_indices(&pad(slots))?,
            offsets: device.upload_indices(&pad(offsets))?,
            nrows: row_offsets.len() - 1,
            len: slots.len(),
            slot_bound,
        })
    }

    /// The number of rows.
    pub fn nrows(&self) -> usize {
        self.nrows
    }

    /// The number of entries.
    pub fn len(&self) -> usize {
        self.len
    }

    /// True if no row has an entry.
    pub fn is_empty(&self) -> bool {
        self.len == 0
    }
}

// --- Scratch and layout ------------------------------------------------------------------------

/// A batch's working buffers (module documentation, "Storage"): for `columns` columns of degree
/// p, X of (p + 1)(p + 2)/2 rows, Y of (p + 1) · 2(p + 1) rows and Z of 2 (⌊N_φ/8⌋ + 1) ·
/// 2(p + 1) rows, each row 4 · columns values.
#[derive(Debug)]
pub struct DiagonalScratch<T: DeviceFloat> {
    p: usize,
    azimuths: usize,
    columns: usize,
    x: DeviceBuffer<T>,
    y: DeviceBuffer<T>,
    z: DeviceBuffer<T>,
}

impl<T: DeviceFloat> DiagonalScratch<T> {
    /// The values of the three buffers for `columns` columns at degree p and N_φ.
    pub fn values(p: usize, azimuths: usize, columns: usize) -> [usize; 3] {
        let w = 4 * columns;
        let slots = 2 * (p + 1);
        [
            x_rows(p) * w,
            (p + 1) * slots * w,
            2 * (azimuths / 8 + 1) * slots * w,
        ]
    }

    /// The bytes [`new`](Self::new) allocates.
    pub fn bytes(p: usize, azimuths: usize, columns: usize) -> u64 {
        Self::values(p, azimuths, columns)
            .iter()
            .map(|&n| Device::buffer_bytes::<T>(n))
            .sum()
    }

    /// The scratch of a batch of up to `columns` columns of `conversions`' degree (three
    /// allocations).
    ///
    /// # Errors
    ///
    /// As [`Device::alloc`].
    ///
    /// # Panics
    ///
    /// If `columns` is 0 or a buffer exceeds the 32-bit index range.
    pub fn new(
        device: &mut Device,
        conversions: &DiagonalConversions<T>,
        columns: usize,
    ) -> Result<Self, KernelError> {
        assert!(columns > 0, "DiagonalScratch: no column");
        let (p, azimuths) = (conversions.p, conversions.azimuths);
        let [x, y, z] = Self::values(p, azimuths, columns);
        assert!(
            u32::try_from(x.max(y).max(z)).is_ok(),
            "DiagonalScratch: {columns} columns at degree {p} exceed the 32-bit index range"
        );
        Ok(Self {
            p,
            azimuths,
            columns,
            x: device.alloc(x)?,
            y: device.alloc(y)?,
            z: device.alloc(z)?,
        })
    }

    /// The most columns of a batch.
    pub fn columns(&self) -> usize {
        self.columns
    }

    fn check(&self, conversions: &DiagonalConversions<T>, columns: usize, what: &str) {
        assert!(
            self.p == conversions.p && self.azimuths == conversions.azimuths,
            "{what}: a scratch of degree {} and N_φ {} for conversions of {} and {}",
            self.p,
            self.azimuths,
            conversions.p,
            conversions.azimuths
        );
        assert!(
            columns <= self.columns,
            "{what}: {columns} columns, the scratch holds {}",
            self.columns
        );
    }
}

/// The layout of the launches (module documentation, "Layout").
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum DiagonalLayout {
    /// The GEMM's cubes of `side` × `side` units, each owning a 4 × 4 block; `side` 1, 2, 4, 8
    /// or 16.
    Cube {
        /// Units along each side of a GEMM cube.
        side: u32,
    },
}

impl DiagonalLayout {
    /// The default layout: one unit on the CPU runtime, 16 × 16 on a GPU (at most the device's
    /// units per cube).
    pub fn default_for(info: &DeviceInfo) -> Self {
        let side = match info.backend {
            BackendKind::Cpu => 1,
            BackendKind::Metal | BackendKind::Cuda => {
                let mut side = 16u32;
                while side > 1 && side * side > info.max_units_per_cube {
                    side /= 2;
                }
                side
            }
        };
        Self::Cube { side }
    }

    /// Checks that the device can run the layout in `precision`.
    ///
    /// # Errors
    ///
    /// [`KernelError::UnsupportedLayout`] for a side other than 1, 2, 4, 8 or 16, more units than
    /// the device allows, or tiles larger than its shared memory.
    pub fn check(self, info: &DeviceInfo, precision: Precision) -> Result<(), KernelError> {
        let Self::Cube { side } = self;
        let refuse = |reason: String| {
            Err(KernelError::UnsupportedLayout {
                layout: self.to_string(),
                reason,
            })
        };
        if !matches!(side, 1 | 2 | 4 | 8 | 16) {
            return refuse(format!("side {side}, not 1, 2, 4, 8 or 16"));
        }
        if side * side > info.max_units_per_cube {
            return refuse(format!(
                "{} units per cube, the device allows {}",
                side * side,
                info.max_units_per_cube
            ));
        }
        let bytes = match precision {
            Precision::F32 => 4,
            Precision::F64 => 8,
        };
        let shared = 2 * DEPTH * BLOCK * side as usize * bytes;
        if shared > info.max_shared_memory {
            return refuse(format!(
                "{shared} bytes of shared memory, the device has {}",
                info.max_shared_memory
            ));
        }
        Ok(())
    }
}

impl fmt::Display for DiagonalLayout {
    /// `cube (16 × 16 units)`.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let Self::Cube { side } = self;
        write!(f, "cube ({side} × {side} units)")
    }
}

// --- The calls ---------------------------------------------------------------------------------

/// The expansions of a batch of columns: column c = i · m + v is vector v of box `boxes[i]`.
#[derive(Clone, Copy, Debug)]
pub struct DiagonalColumns<'a> {
    /// The boxes, by index into the expansions (distinct for F → R).
    pub boxes: IndexSlice<'a>,
    /// The expansions per box, m.
    pub vectors: usize,
    /// The planes of an expansion: 1 or 2 for S → F's multipoles, 2 for F → R's locals.
    pub planes: usize,
    /// The stride degree q ≥ p: a plane holds (q + 1)² coefficients.
    pub stride_degree: usize,
    /// The box index of the expansions' first box. A column whose box lies below it addresses
    /// no expansion: S → F reads zeros for it (its signature is zero) and F → R adds nothing.
    pub first_box: usize,
}

impl DiagonalColumns<'_> {
    fn columns(&self) -> usize {
        self.boxes.len() * self.vectors
    }

    fn box_len(&self) -> usize {
        self.vectors * self.planes * (self.stride_degree + 1) * (self.stride_degree + 1)
    }

    /// Checks the columns against the conversions and the expansions' length.
    fn check(&self, p: usize, expansions: usize, what: &str) {
        assert!(
            matches!(self.planes, 1 | 2) && self.vectors > 0 && self.stride_degree >= p,
            "{what}: {} planes, {} vectors, stride degree {} at degree {p}",
            self.planes,
            self.vectors,
            self.stride_degree
        );
        let len = self.box_len();
        assert!(
            expansions.is_multiple_of(len),
            "{what}: the expansions hold {expansions} values, not whole boxes of {len}"
        );
        let boxes = expansions / len;
        assert!(
            self.boxes.is_empty() || self.boxes.bound() <= (self.first_box + boxes) as u64,
            "{what}: a box index at or above {}, the expansions hold boxes {}..{}",
            self.boxes.bound(),
            self.first_box,
            self.first_box + boxes
        );
        assert!(
            u32::try_from(self.first_box + boxes).is_ok(),
            "{what}: boxes {}..{} exceed the 32-bit index range",
            self.first_box,
            self.first_box + boxes
        );
    }
}

/// Signatures or accumulators: column c at `stride` complex samples from the slice's start.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct SampleColumns {
    /// The complex samples from one column to the next, at least (2p + 1) N_φ.
    pub stride: usize,
}

/// S → F of a batch (module documentation): writes the signature of every column of `columns`
/// (column c of the batch into column c of `signatures`), from `multipoles`, in `layout`, through
/// `scratch`. Nothing for an empty batch; else 3 + 2 r launches (r the residues with orders),
/// no allocation.
///
/// # Errors
///
/// [`KernelError::WrongDevice`] if a buffer belongs to another device;
/// [`KernelError::UnsupportedPrecision`] for f32 (f64 only at H7's close);
/// [`KernelError::UnsupportedLayout`] as [`DiagonalLayout::check`].
///
/// # Panics
///
/// If the scratch was made for other conversions or fewer columns, the columns do not match the
/// multipoles ([`DiagonalColumns`]), the stride is below a signature, `signatures` does not hold
/// the batch's columns, or an offset exceeds the 32-bit index range.
#[allow(
    clippy::too_many_arguments,
    reason = "a call's tables, inputs, layout, scratch and output"
)]
pub fn diagonal_s2f<T: DeviceFloat>(
    device: &mut Device,
    layout: DiagonalLayout,
    conversions: &DiagonalConversions<T>,
    columns: &DiagonalColumns<'_>,
    multipoles: DeviceSlice<'_, T>,
    scratch: &mut DiagonalScratch<T>,
    signatures: DeviceSliceMut<'_, T>,
    stride: SampleColumns,
) -> Result<(), KernelError> {
    for owner in [
        conversions.legendre.as_slice().device(),
        conversions.phi.as_slice().device(),
        conversions.rows.as_slice().device(),
        conversions.map.as_slice().device(),
        conversions.descriptors.as_slice().device(),
        columns.boxes.device(),
        multipoles.device(),
        scratch.x.as_slice().device(),
        signatures.device(),
    ] {
        device.check_owner(owner)?;
    }
    refuse_f32::<T>(device)?;
    layout.check(device.info(), T::FLOAT)?;
    let what = "diagonal_s2f";
    let p = conversions.p;
    let b = columns.columns();
    scratch.check(conversions, b, what);
    columns.check(p, multipoles.len(), what);
    check_samples(conversions.samples(), stride, b, signatures.len(), what);
    if b == 0 {
        return Ok(());
    }
    check_u32(&[
        multipoles.offset() + multipoles.len(),
        signatures.offset() + signatures.len(),
    ]);
    let w = 4 * b;
    let qs = (columns.stride_degree + 1) * (columns.stride_degree + 1);

    // 1. The gather into X.
    let work = x_rows(p) * b;
    let grid = device.elementwise_grid(work);
    let (rh, rl) = conversions.rows.as_slice().binding();
    let (bh, bl) = columns.boxes.binding();
    let (mh, ml) = multipoles.binding();
    let (xh, xl) = scratch.x.as_slice().binding();
    // SAFETY: every handle is a whole buffer with its element count. Item e < work = rows(X) · b
    // reads the row map at e / b < rows(X) (its length), the box list at the slice's offset plus
    // (e mod b) / m < boxes.len(), and the multipole of a box at least first_box (a box below it
    // reads nothing; the kernel selects first_box before it subtracts) and below first_box + the
    // expansions' boxes (the index buffer's bound, checked) at its offset plus (box − first_box) box_len +
    // v planes qs + plane qs + idx(n, ±μ), idx ≤ (p + 1)² − 1 < qs, within multipoles.len()
    // (checked); it writes X at row · 4b + c b + (e mod b), c < 4, within X's x_rows(p) · 4
    // columns ≥ 4b values (the scratch's columns ≥ b, checked). Offsets fit in u32 (checked).
    unsafe {
        s2f_gather_kernel::launch_unchecked::<T>(
            device.client(),
            CubeCount::Static(grid.cubes, 1, 1),
            CubeDim::new_1d(grid.units),
            BufferArg::from_raw_parts(rh, rl),
            BufferArg::from_raw_parts(bh, bl),
            BufferArg::from_raw_parts(mh, ml),
            BufferArg::from_raw_parts(xh, xl),
            columns.boxes.offset() as u32,
            columns.vectors as u32,
            columns.planes as u32,
            qs as u32,
            columns.box_len() as u32,
            columns.first_box as u32,
            multipoles.offset() as u32,
            b as u32,
            work as u32,
            grid.chunk,
            grid.threads(),
        );
    }
    device.count_launch();

    // 2. The Legendre products into Y, E ± O in place.
    let entries = conversions.legendre_entries(0);
    gemm(
        device,
        layout,
        conversions,
        entries,
        Operand::Legendre,
        Operand::X,
        Operand::Y,
        scratch,
        w,
    );
    rings_eo(device, scratch, p, w, false);

    // 3. Per residue the φ product into Z and the combination into the signatures.
    let (sh, sl) = signatures.binding();
    let mut first = true;
    for r in 0..4 {
        let Some(entry) = conversions.phi_entry[r] else {
            continue;
        };
        gemm(
            device,
            layout,
            conversions,
            entry..entry + 1,
            Operand::Phi,
            Operand::Y,
            Operand::Z,
            scratch,
            w,
        );
        let samples = conversions.samples();
        let work = b * samples;
        let grid = device.elementwise_grid(work);
        let (ah, al) = conversions.map.as_slice().binding();
        let (zh, zl) = scratch.z.as_slice().binding();
        // SAFETY: every handle is a whole buffer with its element count. Item e < work = b ·
        // samples reads the map at J = e mod N_φ < N_φ (its length), whose base j < bases
        // (checked at upload); it reads Z at rows j and bases + j < 2 bases, slot s < 2(p + 1),
        // columns c b + col < 4b: within Z's 2 bases · 2(p + 1) · 4 columns (the scratch's,
        // checked); it writes the signature at the slice's offset plus 2 (col · stride + sample)
        // + 0..2, col < b, sample < samples ≤ stride: within signatures.len() (checked).
        unsafe {
            s2f_combine_kernel::launch_unchecked::<T>(
                device.client(),
                CubeCount::Static(grid.cubes, 1, 1),
                CubeDim::new_1d(grid.units),
                BufferArg::from_raw_parts(ah, al),
                BufferArg::from_raw_parts(zh, zl),
                BufferArg::from_raw_parts(sh.clone(), sl),
                p as u32,
                conversions.azimuths as u32,
                conversions.bases as u32,
                r as u32,
                u32::from(first),
                b as u32,
                signatures.offset() as u32,
                stride.stride as u32,
                work as u32,
                grid.chunk,
                grid.threads(),
            );
        }
        device.count_launch();
        first = false;
    }
    Ok(())
}

/// F → R of a batch (module documentation): adds into the local of every column of `columns`
/// (planes 2) the local of column c of `accumulators`, in `layout`, through `scratch`. Nothing
/// for an empty batch; else 3 + 2 r launches (r the residues with orders), no allocation.
///
/// # Errors
///
/// As [`diagonal_s2f`].
///
/// # Panics
///
/// As [`diagonal_s2f`], with `accumulators` in place of the signatures and `locals` of the
/// multipoles; also if the columns' planes are not 2 or (in debug builds) their boxes repeat.
#[allow(
    clippy::too_many_arguments,
    reason = "a call's tables, inputs, layout, scratch and output"
)]
pub fn diagonal_f2r<T: DeviceFloat>(
    device: &mut Device,
    layout: DiagonalLayout,
    conversions: &DiagonalConversions<T>,
    accumulators: DeviceSlice<'_, T>,
    stride: SampleColumns,
    scratch: &mut DiagonalScratch<T>,
    columns: &DiagonalColumns<'_>,
    locals: DeviceSliceMut<'_, T>,
) -> Result<(), KernelError> {
    for owner in [
        conversions.legendre.as_slice().device(),
        conversions.phi.as_slice().device(),
        conversions.rows.as_slice().device(),
        conversions.map.as_slice().device(),
        conversions.fold.as_slice().device(),
        conversions.fold_offsets.as_slice().device(),
        conversions.descriptors.as_slice().device(),
        columns.boxes.device(),
        accumulators.device(),
        scratch.x.as_slice().device(),
        locals.device(),
    ] {
        device.check_owner(owner)?;
    }
    refuse_f32::<T>(device)?;
    layout.check(device.info(), T::FLOAT)?;
    let what = "diagonal_f2r";
    let p = conversions.p;
    let b = columns.columns();
    scratch.check(conversions, b, what);
    assert_eq!(
        columns.planes, 2,
        "{what}: locals of {} planes",
        columns.planes
    );
    columns.check(p, locals.len(), what);
    #[cfg(debug_assertions)]
    {
        let mut boxes = columns.boxes.host().to_vec();
        boxes.sort_unstable();
        assert!(
            boxes.windows(2).all(|w| w[0] != w[1]),
            "{what}: a box repeats in the batch"
        );
    }
    check_samples(conversions.samples(), stride, b, accumulators.len(), what);
    if b == 0 {
        return Ok(());
    }
    check_u32(&[
        locals.offset() + locals.len(),
        accumulators.offset() + accumulators.len(),
    ]);
    let w = 4 * b;
    let slots = 2 * (p + 1);

    // 1. Per residue the fold onto the base azimuths into Z, the transposed φ product into Y.
    let (gh, gl) = accumulators.binding();
    for r in 0..4 {
        let Some(entry) = conversions.phi_entry[r] else {
            continue;
        };
        let work = conversions.bases * slots * 2 * b;
        let grid = device.elementwise_grid(work);
        let (ah, al) = conversions.map.as_slice().binding();
        let (oh, ol) = conversions.fold_offsets.as_slice().binding();
        let (fh, fl) = conversions.fold.as_slice().binding();
        let (zh, zl) = scratch.z.as_slice().binding();
        // SAFETY: every handle is a whole buffer with its element count. Item e < work = bases ·
        // 2(p + 1) · 2 · b names a base j < bases (the fold offsets hold bases + 1 values, a CSR
        // over the N_φ azimuths of the fold, validated at upload), a slot s < 2(p + 1), a plane
        // c < 2 and a column col < b; it reads the map at the fold's azimuths J < N_φ, and the
        // accumulator at the slice's offset plus 2 (col · stride + ring N_φ + J) + c, ring ≤ 2p,
        // within accumulators.len() (checked); it writes Z at rows j and bases + j < 2 bases,
        // slot s, columns c b + col and (2 + c) b + col < 4b: within Z (the scratch's, checked).
        unsafe {
            f2r_fold_kernel::launch_unchecked::<T>(
                device.client(),
                CubeCount::Static(grid.cubes, 1, 1),
                CubeDim::new_1d(grid.units),
                BufferArg::from_raw_parts(ah, al),
                BufferArg::from_raw_parts(oh, ol),
                BufferArg::from_raw_parts(fh, fl),
                BufferArg::from_raw_parts(gh.clone(), gl),
                BufferArg::from_raw_parts(zh, zl),
                p as u32,
                conversions.azimuths as u32,
                conversions.bases as u32,
                r as u32,
                b as u32,
                accumulators.offset() as u32,
                stride.stride as u32,
                work as u32,
                grid.chunk,
                grid.threads(),
            );
        }
        device.count_launch();
        gemm(
            device,
            layout,
            conversions,
            entry + 1..entry + 2,
            Operand::Phi,
            Operand::Z,
            Operand::Y,
            scratch,
            w,
        );
    }

    // 2. E and O of the rings in place, the transposed Legendre products into X.
    rings_eo(device, scratch, p, w, true);
    let entries = conversions.legendre_entries(1);
    gemm(
        device,
        layout,
        conversions,
        entries,
        Operand::Legendre,
        Operand::Y,
        Operand::X,
        scratch,
        w,
    );

    // 3. The scatter into the locals.
    let work = x_rows(p) * b;
    let grid = device.elementwise_grid(work);
    let qs = (columns.stride_degree + 1) * (columns.stride_degree + 1);
    let (rh, rl) = conversions.rows.as_slice().binding();
    let (bh, bl) = columns.boxes.binding();
    let (xh, xl) = scratch.x.as_slice().binding();
    let (lh, ll) = locals.binding();
    // SAFETY: as the gather of `diagonal_s2f`, reading X and adding into the locals at the
    // slice's offset plus (box − first_box) box_len + v · 2 qs + plane qs + idx(n, ±μ), within
    // locals.len() (checked); a box below first_box writes nothing (selected and skipped in the
    // kernel). The boxes of the batch are distinct (checked in debug builds), so each local value
    // has one owner (row (μ, n), column).
    unsafe {
        f2r_scatter_kernel::launch_unchecked::<T>(
            device.client(),
            CubeCount::Static(grid.cubes, 1, 1),
            CubeDim::new_1d(grid.units),
            BufferArg::from_raw_parts(rh, rl),
            BufferArg::from_raw_parts(bh, bl),
            BufferArg::from_raw_parts(xh, xl),
            BufferArg::from_raw_parts(lh, ll),
            columns.boxes.offset() as u32,
            columns.vectors as u32,
            qs as u32,
            columns.box_len() as u32,
            columns.first_box as u32,
            locals.offset() as u32,
            b as u32,
            work as u32,
            grid.chunk,
            grid.threads(),
        );
    }
    device.count_launch();
    Ok(())
}

/// The pairs of rows `rows` of `pairs` (module documentation): for every row t of the range,
/// vector v and sample, the accumulator of column (t − rows.start) · m + v adds W_o(S ŝ) f for
/// each of the row's entries (s, o) in row order, f the sample of signature column s · m + v.
/// One launch; nothing for a range without entries; no allocation.
///
/// # Errors
///
/// [`KernelError::WrongDevice`] if a buffer belongs to another device;
/// [`KernelError::UnsupportedPrecision`] for f32.
///
/// # Panics
///
/// If the view uses an offset whose class `transfers` do not store, a stride is below a
/// signature, the range
/// is not within the view's rows, `vectors` is 0, the signatures do not hold the view's slot
/// bound times m columns, the accumulators the range's rows times m columns, or an offset
/// exceeds the 32-bit index range.
#[allow(
    clippy::too_many_arguments,
    reason = "a call's tables, view, range, inputs and output"
)]
pub fn diagonal_pairs<T: DeviceFloat>(
    device: &mut Device,
    transfers: &DiagonalTransfers<T>,
    pairs: &DiagonalPairs,
    rows: Range<usize>,
    vectors: usize,
    signatures: DeviceSlice<'_, T>,
    signature_stride: SampleColumns,
    accumulators: DeviceSliceMut<'_, T>,
    accumulator_stride: SampleColumns,
) -> Result<(), KernelError> {
    for owner in [
        transfers.values.as_slice().device(),
        transfers.offsets.as_slice().device(),
        pairs.row_offsets.as_slice().device(),
        pairs.slots.as_slice().device(),
        pairs.offsets.as_slice().device(),
        signatures.device(),
        accumulators.device(),
    ] {
        device.check_owner(owner)?;
    }
    refuse_f32::<T>(device)?;
    let what = "diagonal_pairs";
    assert!(
        (0..OFFSET_COUNT).all(|d| !pairs.used[d] || transfers.has_offset(d)),
        "{what}: the view uses an offset whose class these transfers do not store"
    );
    assert!(
        rows.start <= rows.end && rows.end <= pairs.nrows && vectors > 0,
        "{what}: rows {rows:?} of {} with {vectors} vectors",
        pairs.nrows
    );
    let samples = transfers.samples();
    check_samples(
        samples,
        signature_stride,
        pairs.slot_bound * vectors,
        signatures.len(),
        what,
    );
    check_samples(
        samples,
        accumulator_stride,
        rows.len() * vectors,
        accumulators.len(),
        what,
    );
    let work = rows.len() * vectors * samples;
    if work == 0 || pairs.is_empty() {
        return Ok(());
    }
    check_u32(&[
        signatures.offset() + signatures.len(),
        accumulators.offset() + accumulators.len(),
        work,
    ]);
    let grid = device.elementwise_grid(work);
    let (vh, vl) = transfers.values.as_slice().binding();
    let (th, tl) = transfers.offsets.as_slice().binding();
    let (oh, ol) = pairs.row_offsets.as_slice().binding();
    let (sh, sl) = pairs.slots.as_slice().binding();
    let (dh, dl) = pairs.offsets.as_slice().binding();
    let (fh, fl) = signatures.binding();
    let (gh, gl) = accumulators.binding();
    // SAFETY: every handle is a whole buffer with its element count. Item e < work = rows ·
    // m · samples names row t = rows.start + e / (m samples) < nrows (asserted), whose row
    // offsets t and t + 1 lie in the validated CSR; each entry's slot is below slot_bound and its
    // offset's class stored (validated against these transfers: its start s has 2 (s + samples) ≤ the values'
    // length, and the sample read, ring′ N_φ + j′ with ring′ ≤ 2p and j′ < N_φ, lies below
    // samples; the view's offsets are asserted stored in these transfers above); the offsets'
    // words 3 d + 0..3 < 948. It reads the signature at its offset plus
    // 2 ((slot m + v) stride + sample) + 0..2 < signatures.len() (checked: slot_bound · m
    // columns) and reads and writes the accumulator at its offset plus 2 ((t − rows.start) m + v)
    // stride + 2 sample + 0..2 < accumulators.len() (checked). One unit per accumulator sample.
    unsafe {
        pair_kernel::launch_unchecked::<T>(
            device.client(),
            CubeCount::Static(grid.cubes, 1, 1),
            CubeDim::new_1d(grid.units),
            BufferArg::from_raw_parts(vh, vl),
            BufferArg::from_raw_parts(th, tl),
            BufferArg::from_raw_parts(oh, ol),
            BufferArg::from_raw_parts(sh, sl),
            BufferArg::from_raw_parts(dh, dl),
            BufferArg::from_raw_parts(fh, fl),
            BufferArg::from_raw_parts(gh, gl),
            transfers.p as u32,
            transfers.azimuths as u32,
            rows.start as u32,
            vectors as u32,
            signatures.offset() as u32,
            signature_stride.stride as u32,
            accumulators.offset() as u32,
            accumulator_stride.stride as u32,
            work as u32,
            grid.chunk,
            grid.threads(),
        );
    }
    device.count_launch();
    Ok(())
}

fn refuse_f32<T: DeviceFloat>(device: &Device) -> Result<(), KernelError> {
    if T::FLOAT == Precision::F64 {
        Ok(())
    } else {
        Err(KernelError::UnsupportedPrecision {
            backend: device.backend(),
            precision: T::FLOAT,
        })
    }
}

fn check_samples(samples: usize, stride: SampleColumns, columns: usize, len: usize, what: &str) {
    assert!(
        stride.stride >= samples,
        "{what}: a stride of {} samples below a signature's {samples}",
        stride.stride
    );
    let need = if columns == 0 {
        0
    } else {
        2 * ((columns - 1) * stride.stride + samples)
    };
    assert!(
        len >= need,
        "{what}: {columns} columns need {need} values, the slice holds {len}"
    );
}

fn check_u32(values: &[usize]) {
    assert!(
        values.iter().all(|&v| u32::try_from(v).is_ok()),
        "helmholtz_diagonal: an offset exceeds the 32-bit index range"
    );
}

/// The buffers of a GEMM's operands.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Operand {
    Legendre,
    Phi,
    X,
    Y,
    Z,
}

/// One GEMM launch over the descriptor entries `entries` of `conversions` (module
/// documentation, "Layout"), at the batch's width `w` (4 columns), A, B and C three different
/// operands.
#[allow(
    clippy::too_many_arguments,
    reason = "the launch's tables, operands and shape"
)]
fn gemm<T: DeviceFloat>(
    device: &mut Device,
    layout: DiagonalLayout,
    conversions: &DiagonalConversions<T>,
    entries: Range<usize>,
    a: Operand,
    b: Operand,
    c: Operand,
    scratch: &mut DiagonalScratch<T>,
    w: usize,
) {
    debug_assert!(a != b && a != c && b != c, "gemm: an operand repeats");
    let operand = |o: Operand| -> (cubecl::server::Handle, usize) {
        match o {
            Operand::Legendre => conversions.legendre.as_slice().binding(),
            Operand::Phi => conversions.phi.as_slice().binding(),
            Operand::X => scratch.x.as_slice().binding(),
            Operand::Y => scratch.y.as_slice().binding(),
            Operand::Z => scratch.z.as_slice().binding(),
        }
    };
    gemm_launch::<T>(
        device,
        layout,
        (&conversions.descriptor_words, &conversions.descriptors),
        entries,
        [operand(a), operand(b), operand(c)],
        w,
    );
}

/// Panics unless every descriptor entry in `entries` of `words` reads A, B and writes C within
/// their lengths at width `w` (module documentation, "Layout"; the bounds `gemm_launch`'s
/// launch relies on); returns the largest m and n of the entries.
fn check_descriptors(
    words: &[u32],
    entries: Range<usize>,
    [a, b, c]: [usize; 3],
    w: usize,
) -> (usize, usize) {
    let (mut m_max, mut n_max) = (0, 0);
    for e in entries {
        let d: [usize; WORDS] = core::array::from_fn(|i| words[e * WORDS + i] as usize);
        let [m, n_w, k, a0, lda, b0, ldb, c0, ldc] = d;
        let n = n_w * w;
        let fits = (m == 0 || k == 0 || a0 + (m - 1) * lda + k <= a)
            && (k == 0 || n == 0 || (b0 + (k - 1) * ldb) * w + n <= b)
            && (m == 0 || n == 0 || (c0 + (m - 1) * ldc) * w + n <= c)
            && (k == 0 || lda >= k);
        assert!(
            fits,
            "gemm: entry {e} {d:?} at width {w} past A, B or C of {a}, {b} and {c} values"
        );
        m_max = m_max.max(m);
        n_max = n_max.max(n);
    }
    (m_max, n_max)
}

/// The GEMM launch over the entries `entries` of the descriptors (their host words and device
/// buffer) on the operands' whole buffers `[A, B, C]`, at width `w`; C distinct from A and B.
///
/// # Panics
///
/// If an entry lies past its operands ([`check_descriptors`]), or there are more entries than
/// the device's cubes along z.
fn gemm_launch<T: DeviceFloat>(
    device: &mut Device,
    layout: DiagonalLayout,
    (words, descriptors): (&[u32], &IndexBuffer),
    entries: Range<usize>,
    [(ah, al), (bh, bl), (ch, cl)]: [(cubecl::server::Handle, usize); 3],
    w: usize,
) {
    if entries.is_empty() {
        return;
    }
    assert!(
        entries.end * WORDS <= words.len() && words.len() == descriptors.len(),
        "gemm: entries {entries:?} of {} descriptors",
        words.len() / WORDS
    );
    assert!(
        entries.len() <= device.info().max_cube_count.2 as usize,
        "gemm: {} entries, the device's cubes along z take {}",
        entries.len(),
        device.info().max_cube_count.2
    );
    let (m_max, n_max) = check_descriptors(words, entries.clone(), [al, bl, cl], w);
    let DiagonalLayout::Cube { side } = layout;
    let tile = BLOCK * side as usize;
    let column_tiles = n_max.div_ceil(tile);
    let row_tiles = m_max.div_ceil(tile).max(1);
    let max_x = device.info().max_cube_count.0.clamp(1, 65_535) as usize;
    let cubes_x = column_tiles.clamp(1, max_x) as u32;
    let (dh, dl) = descriptors.as_slice().binding();
    // SAFETY: every handle is a whole buffer with its element count (`binding`), and C's buffer
    // is neither A's nor B's (the callers pass three different operands; the scratch's X, Y and Z
    // are three allocations of one `DiagonalScratch::new`). Entry e of the range lies within the
    // descriptors (asserted) and the kernel reads A at a0 + i lda + l (i < m, l < k), B at
    // (b0 + l ldb) w + j and writes C at (c0 + i ldc) w + j (j < n w), all within the buffers'
    // lengths (`check_descriptors`, every entry of the range, in every build). Units load and
    // store only elements with i < m, l < k and j < n w; every unit of a cube reaches every
    // barrier (the cube's entry, row tile and column tiles are uniform). The cubes along z are
    // at most the device's (asserted).
    unsafe {
        gemm_kernel::launch_unchecked::<T>(
            device.client(),
            CubeCount::Static(cubes_x, row_tiles as u32, entries.len() as u32),
            CubeDim::new_2d(side, side),
            BufferArg::from_raw_parts(dh, dl),
            BufferArg::from_raw_parts(ah, al),
            BufferArg::from_raw_parts(bh, bl),
            BufferArg::from_raw_parts(ch, cl),
            entries.start as u32,
            w as u32,
            column_tiles as u32,
            side as usize,
        );
    }
    device.count_launch();
}

/// The rings' E ± O in place in Y (S → F: (E, O) → (E + O, E − O)) or their fold (F → R:
/// (near, far) → (near + far, near − far), the equator (near, near)).
fn rings_eo<T: DeviceFloat>(
    device: &mut Device,
    scratch: &mut DiagonalScratch<T>,
    p: usize,
    w: usize,
    fold: bool,
) {
    let work = (p + 1) * (p + 1) * w;
    let grid = device.elementwise_grid(work);
    let (yh, yl) = scratch.y.as_slice().binding();
    // SAFETY: the handle is Y's whole buffer. Item e < work = (p + 1)(p + 1) w names a row
    // < p + 1, a ring pair i ≤ p and a column < w, and reads and writes Y at (row 2(p + 1) +
    // 2i + 0..2) w + column, within Y's (p + 1) 2(p + 1) rows of at least w values (the
    // scratch's columns, checked by the callers); each item owns its two values.
    unsafe {
        rings_kernel::launch_unchecked::<T>(
            device.client(),
            CubeCount::Static(grid.cubes, 1, 1),
            CubeDim::new_1d(grid.units),
            BufferArg::from_raw_parts(yh, yl),
            p as u32,
            w as u32,
            u32::from(fold),
            work as u32,
            grid.chunk,
            grid.threads(),
        );
    }
    device.count_launch();
}

// --- Kernels ------------------------------------------------------------------------------------

/// (re + i im) iᵏ, exactly, k in 0..4.
#[cube]
fn times_i_pow<F: Float>(re: F, im: F, k: usize) -> (F, F) {
    let mut out_re = re;
    let mut out_im = im;
    if k == 1 {
        out_re = -im;
        out_im = re;
    } else if k == 2 {
        out_re = -re;
        out_im = -im;
    } else if k == 3 {
        out_re = im;
        out_im = -re;
    }
    (out_re, out_im)
}

/// The batched GEMM (module documentation, "Layout"): per descriptor entry z (the cubes along
/// z, from `first`), C = A B, each element one accumulator from zero, an `fma` per inner index
/// in ascending order.
#[cube(launch_unchecked)]
#[allow(
    clippy::too_many_arguments,
    reason = "a kernel's arguments are its buffers and scalars"
)]
fn gemm_kernel<F: Float>(
    descriptors: &[u32],
    a: &[F],
    b: &[F],
    c: &mut [F],
    first: u32,
    width: u32,
    column_tiles: u32,
    #[comptime] side: usize,
) {
    let bm = comptime!(side * BLOCK);
    let units = comptime!(side * side);
    let loads = comptime!(DEPTH * side * BLOCK / (side * side));
    let mut a_s = Shared::<[F]>::new_slice(comptime!(DEPTH * side * BLOCK));
    let mut b_s = Shared::<[F]>::new_slice(comptime!(DEPTH * side * BLOCK));
    let mut acc = Array::<F>::new(comptime!(BLOCK * BLOCK));
    let e = (first as usize + CUBE_POS_Z as usize) * WORDS;
    let width = width as usize;
    let m = descriptors[e] as usize;
    let n = descriptors[e + 1] as usize * width;
    let k = descriptors[e + 2] as usize;
    let a0 = descriptors[e + 3] as usize;
    let lda = descriptors[e + 4] as usize;
    let b0 = descriptors[e + 5] as usize * width;
    let ldb = descriptors[e + 6] as usize * width;
    let c0 = descriptors[e + 7] as usize * width;
    let ldc = descriptors[e + 8] as usize * width;
    let tx = UNIT_POS_X as usize;
    let ty = UNIT_POS_Y as usize;
    let tid = ty * side + tx;
    let row0 = CUBE_POS_Y as usize * bm;
    // The entry, the row tile and every column tile are the cube's, so every unit reaches every
    // barrier below or none does.
    if row0 < m {
        let mut tile = CUBE_POS_X as usize;
        while tile < column_tiles as usize {
            let col0 = tile * bm;
            if col0 < n {
                #[unroll]
                for i in 0..BLOCK * BLOCK {
                    acc[i] = F::new(0.0f32);
                }
                let mut k0 = 0usize;
                while k0 < k {
                    // a_s[kk bm + r] = A[row0 + r, k0 + kk]; b_s[kk bm + cc] = B[k0 + kk, col0 + cc].
                    for l in 0..loads {
                        let idx = tid + l * units;
                        let r = idx / DEPTH;
                        let kk = idx % DEPTH;
                        let (gi, gk) = (row0 + r, k0 + kk);
                        let mut v = F::new(0.0f32);
                        if gi < m && gk < k {
                            v = a[a0 + gi * lda + gk];
                        }
                        a_s[kk * bm + r] = v;
                    }
                    for l in 0..loads {
                        let idx = tid + l * units;
                        let kk = idx / bm;
                        let cc = idx % bm;
                        let (gk, gj) = (k0 + kk, col0 + cc);
                        let mut v = F::new(0.0f32);
                        if gk < k && gj < n {
                            v = b[b0 + gk * ldb + gj];
                        }
                        b_s[kk * bm + cc] = v;
                    }
                    sync_cube();
                    let mut depth = k - k0;
                    if depth > DEPTH {
                        depth = DEPTH;
                    }
                    for kk in 0..depth {
                        #[unroll]
                        for i in 0..BLOCK {
                            let x = a_s[kk * bm + ty + side * i];
                            #[unroll]
                            for j in 0..BLOCK {
                                let y = b_s[kk * bm + tx + side * j];
                                acc[i * BLOCK + j] = fma(x, y, acc[i * BLOCK + j]);
                            }
                        }
                    }
                    sync_cube();
                    k0 += DEPTH;
                }
                #[unroll]
                for i in 0..BLOCK {
                    let gi = row0 + ty + side * i;
                    #[unroll]
                    for j in 0..BLOCK {
                        let gj = col0 + tx + side * j;
                        if gi < m && gj < n {
                            c[c0 + gi * ldc + gj] = acc[i * BLOCK + j];
                        }
                    }
                }
            }
            tile += CUBE_COUNT_X as usize;
        }
    }
}

/// S → F's gather: X[row (μ, n)][c b + col] = the plane c of [Re +μ, Im +μ, Re −μ, Im −μ] of
/// column col's expansion times (−i)ⁿ.
#[cube(launch_unchecked)]
#[allow(
    clippy::too_many_arguments,
    reason = "a kernel's arguments are its buffers and scalars"
)]
fn s2f_gather_kernel<F: Float>(
    rows: &[u32],
    boxes: &[u32],
    multipoles: &[F],
    x: &mut [F],
    box_offset: u32,
    vectors: u32,
    planes: u32,
    qs: u32,
    box_len: u32,
    first_box: u32,
    input_offset: u32,
    columns: u32,
    work: u32,
    chunk: u32,
    threads: u32,
) {
    let (work, chunk) = (work as usize, chunk as usize);
    let columns = columns as usize;
    let stride = threads as usize * chunk;
    let mut start = ABSOLUTE_POS * chunk;
    while start < work {
        let mut end = start + chunk;
        if end > work {
            end = work;
        }
        for item in start..end {
            let row = item / columns;
            let col = item % columns;
            let word = rows[row] as usize;
            let mu = word >> 16;
            let n = word & 0xffff;
            let i = col / vectors as usize;
            let v = col % vectors as usize;
            // A box below first_box addresses no expansion: its column reads zeros.
            let raw = boxes[box_offset as usize + i] as usize;
            let read = raw >= first_box as usize;
            let bx = select(read, raw, first_box as usize) - first_box as usize;
            let base =
                input_offset as usize + bx * box_len as usize + v * planes as usize * qs as usize;
            let k = (3 * (n % 4)) % 4;
            let centre = n * n + n;
            let zero = F::new(0.0f32);
            let mut re = zero;
            let mut im = zero;
            if read {
                re = multipoles[base + centre + mu];
                if planes == 2 {
                    im = multipoles[base + qs as usize + centre + mu];
                }
            }
            let (pr, pi) = times_i_pow::<F>(re, im, k);
            let mut mr = zero;
            let mut mi = zero;
            if mu > 0 && read {
                let re = multipoles[base + centre - mu];
                let mut im = zero;
                if planes == 2 {
                    im = multipoles[base + qs as usize + centre - mu];
                }
                let (a, b) = times_i_pow::<F>(re, im, k);
                mr = a;
                mi = b;
            }
            let out = row * 4 * columns + col;
            x[out] = pr;
            x[out + columns] = pi;
            x[out + 2 * columns] = mr;
            x[out + 3 * columns] = mi;
        }
        start += stride;
    }
}

/// The rings' pairs in Y: S → F (`fold` 0) (E, O) → (E + O, E − O); F → R (`fold` 1) (near,
/// far) → (near + far, near − far), at the equator i = p (near, near).
#[cube(launch_unchecked)]
fn rings_kernel<F: Float>(
    y: &mut [F],
    p: u32,
    w: u32,
    fold: u32,
    work: u32,
    chunk: u32,
    threads: u32,
) {
    let (work, chunk) = (work as usize, chunk as usize);
    let (p, w) = (p as usize, w as usize);
    let stride = threads as usize * chunk;
    let mut start = ABSOLUTE_POS * chunk;
    while start < work {
        let mut end = start + chunk;
        if end > work {
            end = work;
        }
        for item in start..end {
            let col = item % w;
            let pair = item / w;
            let i = pair % (p + 1);
            let row = pair / (p + 1);
            let first = (row * 2 * (p + 1) + 2 * i) * w + col;
            let near = y[first];
            let far = y[first + w];
            if fold == 1 && i == p {
                y[first + w] = near;
            } else {
                y[first] = near + far;
                y[first + w] = near - far;
            }
        }
        start += stride;
    }
}

/// One residue's term of a sample (`tetraleaf_tables`' `combine`).
#[cube]
fn combine<F: Float>(t: usize, reflected: bool, ca: F, sa: F, cb: F, sb: F) -> F {
    let mut value = ca + sb;
    if t.is_multiple_of(2) {
        if reflected {
            value = ca - sb;
        }
    } else if reflected {
        value = cb + sa;
    } else {
        value = cb - sa;
    }
    if t >= 2 {
        value = -value;
    }
    value
}

/// S → F's combination of residue r: each sample (col, ring, J) from Z's base rows, written for
/// the first residue, added for the others.
#[cube(launch_unchecked)]
#[allow(
    clippy::too_many_arguments,
    reason = "a kernel's arguments are its buffers and scalars"
)]
fn s2f_combine_kernel<F: Float>(
    map: &[u32],
    z: &[F],
    signatures: &mut [F],
    p: u32,
    azimuths: u32,
    bases: u32,
    r: u32,
    first: u32,
    columns: u32,
    output_offset: u32,
    sample_stride: u32,
    work: u32,
    chunk: u32,
    threads: u32,
) {
    let (work, chunk) = (work as usize, chunk as usize);
    let (p, azimuths, bases, columns) = (
        p as usize,
        azimuths as usize,
        bases as usize,
        columns as usize,
    );
    let samples = (2 * p + 1) * azimuths;
    let slots = 2 * (p + 1);
    let w = 4 * columns;
    let stride = threads as usize * chunk;
    let mut start = ABSOLUTE_POS * chunk;
    while start < work {
        let mut end = start + chunk;
        if end > work {
            end = work;
        }
        for item in start..end {
            let col = item / samples;
            let sample = item % samples;
            let ring = sample / azimuths;
            let jj = sample % azimuths;
            let mut slot = 2 * ring;
            if ring > p {
                slot = 2 * (2 * p - ring) + 1;
            }
            let word = map[jj] as usize;
            let j = word >> 3;
            let reflected = (word & 4) != 0;
            let quarter = word & 3;
            let t = (r as usize * quarter) % 4;
            let cos = (j * slots + slot) * w;
            let sin = ((bases + j) * slots + slot) * w;
            let re = combine::<F>(
                t,
                reflected,
                z[cos + col],
                z[sin + col],
                z[cos + 2 * columns + col],
                z[sin + 2 * columns + col],
            );
            let im = combine::<F>(
                t,
                reflected,
                z[cos + columns + col],
                z[sin + columns + col],
                z[cos + 3 * columns + col],
                z[sin + 3 * columns + col],
            );
            let out = output_offset as usize + 2 * (col * sample_stride as usize + sample);
            if first == 1 {
                signatures[out] = re;
                signatures[out + 1] = im;
            } else {
                signatures[out] += re;
                signatures[out + 1] += im;
            }
        }
        start += stride;
    }
}

/// F → R's fold of residue r: per (base j, slot s, plane c, col) the four values of Z's rows j
/// and bases + j at the a and b planes, each from zero over the base's azimuths in ascending
/// order; the equator's partner slot zero.
#[cube(launch_unchecked)]
#[allow(
    clippy::too_many_arguments,
    clippy::needless_range_loop,
    reason = "a kernel's arguments are its buffers and scalars; cube loops index"
)]
fn f2r_fold_kernel<F: Float>(
    map: &[u32],
    fold_offsets: &[u32],
    fold: &[u32],
    accumulators: &[F],
    z: &mut [F],
    p: u32,
    azimuths: u32,
    bases: u32,
    r: u32,
    columns: u32,
    input_offset: u32,
    sample_stride: u32,
    work: u32,
    chunk: u32,
    threads: u32,
) {
    let (work, chunk) = (work as usize, chunk as usize);
    let (p, azimuths, bases, columns) = (
        p as usize,
        azimuths as usize,
        bases as usize,
        columns as usize,
    );
    let slots = 2 * (p + 1);
    let w = 4 * columns;
    let stride = threads as usize * chunk;
    let mut start = ABSOLUTE_POS * chunk;
    while start < work {
        let mut end = start + chunk;
        if end > work {
            end = work;
        }
        for item in start..end {
            let col = item % columns;
            let rest = item / columns;
            let c = rest % 2;
            let rest = rest / 2;
            let slot = rest % slots;
            let j = rest / slots;
            let mut cos_a = F::new(0.0f32);
            let mut cos_b = F::new(0.0f32);
            let mut sin_a = F::new(0.0f32);
            let mut sin_b = F::new(0.0f32);
            if slot != 2 * p + 1 {
                let mut ring = slot / 2;
                if slot % 2 == 1 {
                    ring = 2 * p - slot / 2;
                }
                let base = input_offset as usize
                    + 2 * (col * sample_stride as usize + ring * azimuths)
                    + c;
                for f in fold_offsets[j] as usize..fold_offsets[j + 1] as usize {
                    let jj = fold[f] as usize;
                    let word = map[jj] as usize;
                    let reflected = (word & 4) != 0;
                    let t = (r as usize * (word & 3)) % 4;
                    let v = accumulators[base + 2 * jj];
                    let mut u = v;
                    if reflected {
                        u = -v;
                    }
                    if t == 0 {
                        cos_a += v;
                        sin_b += u;
                    } else if t == 1 {
                        cos_b += v;
                        sin_a -= u;
                    } else if t == 2 {
                        cos_a -= v;
                        sin_b -= u;
                    } else {
                        cos_b -= v;
                        sin_a += u;
                    }
                }
            }
            let cos = (j * slots + slot) * w + c * columns + col;
            let sin = ((bases + j) * slots + slot) * w + c * columns + col;
            z[cos] = cos_a;
            z[cos + 2 * columns] = cos_b;
            z[sin] = sin_a;
            z[sin + 2 * columns] = sin_b;
        }
        start += stride;
    }
}

/// F → R's scatter: the local of column col adds iⁿ times X's row (μ, n) at L̂ₙ^{±μ}.
#[cube(launch_unchecked)]
#[allow(
    clippy::too_many_arguments,
    reason = "a kernel's arguments are its buffers and scalars"
)]
fn f2r_scatter_kernel<F: Float>(
    rows: &[u32],
    boxes: &[u32],
    x: &[F],
    locals: &mut [F],
    box_offset: u32,
    vectors: u32,
    qs: u32,
    box_len: u32,
    first_box: u32,
    output_offset: u32,
    columns: u32,
    work: u32,
    chunk: u32,
    threads: u32,
) {
    let (work, chunk) = (work as usize, chunk as usize);
    let columns = columns as usize;
    let qs = qs as usize;
    let stride = threads as usize * chunk;
    let mut start = ABSOLUTE_POS * chunk;
    while start < work {
        let mut end = start + chunk;
        if end > work {
            end = work;
        }
        for item in start..end {
            let row = item / columns;
            let col = item % columns;
            let word = rows[row] as usize;
            let mu = word >> 16;
            let n = word & 0xffff;
            let i = col / vectors as usize;
            let v = col % vectors as usize;
            // A box below first_box addresses no local: skipped.
            let raw = boxes[box_offset as usize + i] as usize;
            let write = raw >= first_box as usize;
            let bx = select(write, raw, first_box as usize) - first_box as usize;
            let base = output_offset as usize + bx * box_len as usize + v * 2 * qs;
            let at = row * 4 * columns + col;
            let centre = n * n + n;
            let k = n % 4;
            let (re, im) = times_i_pow::<F>(x[at], x[at + columns], k);
            if write {
                locals[base + centre + mu] += re;
                locals[base + qs + centre + mu] += im;
            }
            if mu > 0 && write {
                let (re, im) = times_i_pow::<F>(x[at + 2 * columns], x[at + 3 * columns], k);
                locals[base + centre - mu] += re;
                locals[base + qs + centre - mu] += im;
            }
        }
        start += stride;
    }
}

/// The pairs: per (accumulator column, sample) the row's entries in row order, g ← g + w f.
#[cube(launch_unchecked)]
#[allow(
    clippy::too_many_arguments,
    reason = "a kernel's arguments are its buffers and scalars"
)]
fn pair_kernel<F: Float>(
    values: &[F],
    offsets: &[u32],
    row_offsets: &[u32],
    slots: &[u32],
    entry_offsets: &[u32],
    signatures: &[F],
    accumulators: &mut [F],
    p: u32,
    azimuths: u32,
    first_row: u32,
    vectors: u32,
    signature_offset: u32,
    signature_stride: u32,
    accumulator_offset: u32,
    accumulator_stride: u32,
    work: u32,
    chunk: u32,
    threads: u32,
) {
    let (work, chunk) = (work as usize, chunk as usize);
    let azimuths = azimuths as usize;
    let rings = 2 * p as usize + 1;
    let samples = rings * azimuths;
    let vectors = vectors as usize;
    let stride = threads as usize * chunk;
    let mut start = ABSOLUTE_POS * chunk;
    while start < work {
        let mut end = start + chunk;
        if end > work {
            end = work;
        }
        for item in start..end {
            let sample = item % samples;
            let column = item / samples;
            let v = column % vectors;
            let t = first_row as usize + column / vectors;
            let i = sample / azimuths;
            let j = sample % azimuths;
            let at =
                accumulator_offset as usize + 2 * (column * accumulator_stride as usize + sample);
            let mut g_re = accumulators[at];
            let mut g_im = accumulators[at + 1];
            for e in row_offsets[t] as usize..row_offsets[t + 1] as usize {
                let d = entry_offsets[e] as usize;
                let class = offsets[3 * d] as usize;
                let flags = offsets[3 * d + 1];
                let s = offsets[3 * d + 2] as usize;
                let mut ring = i;
                if (flags & 1) != 0 {
                    ring = rings - 1 - i;
                }
                let mut az = s + j;
                if (flags & 2) != 0 {
                    az = s + azimuths - j;
                }
                if az >= azimuths {
                    az -= azimuths;
                }
                let wi = 2 * (class + ring * azimuths + az);
                let (w_re, w_im) = (values[wi], values[wi + 1]);
                let f = signature_offset as usize
                    + 2 * ((slots[e] as usize * vectors + v) * signature_stride as usize + sample);
                let (f_re, f_im) = (signatures[f], signatures[f + 1]);
                g_re = fma(w_re, f_re, g_re);
                g_re = fma(-w_im, f_im, g_re);
                g_im = fma(w_re, f_im, g_im);
                g_im = fma(w_im, f_re, g_im);
            }
            accumulators[at] = g_re;
            accumulators[at + 1] = g_im;
        }
        start += stride;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Descriptors past their operands are refused before a launch.
    #[test]
    fn descriptors_past_their_operands_panic() {
        let words = [2u32, 1, 3, 0, 3, 0, 1, 0, 1];
        assert_eq!(
            check_descriptors(&words, 0..1, [6, 3 * 4, 2 * 4], 4),
            (2, 4)
        );
        for lens in [[5, 12, 8], [6, 11, 8], [6, 12, 7]] {
            let result = std::panic::catch_unwind(|| check_descriptors(&words, 0..1, lens, 4));
            assert!(result.is_err(), "{lens:?} passed");
        }
    }

    /// The GEMM on the CPU runtime against a host `mul_add` loop with k ascending, bit for bit
    /// (within 64 u_T of the largest value where the AArch64 CPU runtime splits the fma, CH7.5f),
    /// at sides 1, 2 and 4 (8 and 16 in the kernel tests on a GPU), over shapes around the tiles' edges, with offsets and leading dimensions larger
    /// than the shapes, several entries in one launch, and C's other values untouched.
    #[cfg(feature = "cpu")]
    #[test]
    fn the_gemm_is_the_host_loop() {
        let mut device = Device::open(BackendKind::Cpu).unwrap();
        let split = cfg!(target_arch = "aarch64");
        let mut state = 0x9E37_79B9_7F4A_7C15u64;
        let mut value = || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state >> 11) as f64 / (1u64 << 52) as f64 - 1.0
        };
        let sizes = [1usize, 3, 4, 5, 17, 33, 65];
        let w = 2;
        let mut checked = 0;
        for (i, &m) in sizes.iter().enumerate() {
            let n_w = sizes[(i + 2) % sizes.len()].div_ceil(w);
            let k = sizes[(i + 4) % sizes.len()];
            let n = n_w * w;
            // Two entries: the second at offsets past the first.
            let (lda, ldb, ldc) = (k + 3, n_w + 1, n_w + 2);
            let a_len = 2 * m * lda + 7;
            let b_len = (2 * k * ldb + 1) * w + 5;
            let c_len = (2 * m * ldc + 2) * w + 3;
            let entries = [
                [m, n_w, k, 0, lda, 0, ldb, 0, ldc],
                [m, n_w, k, m * lda, lda, k * ldb + 1, ldb, m * ldc + 2, ldc],
            ];
            let words: Vec<u32> = entries.iter().flatten().map(|&x| x as u32).collect();
            let a: Vec<f64> = (0..a_len).map(|_| value()).collect();
            let b: Vec<f64> = (0..b_len).map(|_| value()).collect();
            let c0: Vec<f64> = (0..c_len).map(|_| value()).collect();
            let mut want = c0.clone();
            for d in &entries {
                let [m, n_w, k, a0, lda, b0, ldb, c0, ldc] = *d;
                for r in 0..m {
                    for j in 0..n_w * w {
                        let mut acc = 0.0f64;
                        for l in 0..k {
                            acc = a[a0 + r * lda + l].mul_add(b[(b0 + l * ldb) * w + j], acc);
                        }
                        want[(c0 + r * ldc) * w + j] = acc;
                    }
                }
            }
            let descriptors = device.upload_indices(&words).unwrap();
            let a_buf = device.upload(&a).unwrap();
            let b_buf = device.upload(&b).unwrap();
            for side in [1u32, 2, 4] {
                let c_buf = device.upload(&c0).unwrap();
                gemm_launch::<f64>(
                    &mut device,
                    DiagonalLayout::Cube { side },
                    (&words, &descriptors),
                    0..2,
                    [
                        a_buf.as_slice().binding(),
                        b_buf.as_slice().binding(),
                        c_buf.as_slice().binding(),
                    ],
                    w,
                );
                let mut got = vec![0.0; c_len];
                device.download(c_buf.as_slice(), &mut got).unwrap();
                let scale = want.iter().fold(0.0f64, |s, x| s.max(x.abs()));
                for (x, (g, h)) in got.iter().zip(&want).enumerate() {
                    let same = g.to_bits() == h.to_bits();
                    assert!(
                        same || (split && (g - h).abs() <= 64.0 * f64::EPSILON / 2.0 * scale),
                        "m {m}, n {n}, k {k}, side {side}: value {x} is {g}, the loop's {h}"
                    );
                }
                checked += 1;
            }
        }
        assert_eq!(checked, 3 * sizes.len());
    }
}
