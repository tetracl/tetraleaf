//! The device kernels of the diagonal form (Helmholtz CH7.4a, `tetraleaf_kernels::helmholtz_diagonal`;
//! docs/helmholtz/tasks/CH7.4a.md), in f64, against `tetraleaf_tables::helmholtz::diagonal`
//! (`Conversions::{s2f, f2r}`, `DiagonalM2l::pair`) and `tetraleaf_ref::helmholtz::diagonal::{s2f,
//! f2r}`:
//!
//! - **S → F and F → R** (contract 1 of the plan, stated before the runs): per column (a box and
//!   a vector), the largest |device − host| within 256 u of the column's largest |host| (the
//!   conversions' own contract against the reference, `tests/helmholtz/diagonal.rs` of the
//!   tables), and the same against the reference; p = 3, 8, 16, 33 and 66 (CUDA also 131 and
//!   245), power scale 1 and below 1, one and two multipole planes, one and three vectors, a
//!   raised stride degree, batches of 1, 5 and 17 boxes. F → R from zero locals.
//! - **The pair** (contract 2): per accumulator sample |device − host| ≤ 4 (n + 1) u A, n the
//!   row's entries and A = |g₀| + Σ |w| |f|, h `DiagonalM2l::pair` entry by entry in row order;
//!   rows with every one of the 316 offsets (each class, flip and direction), random rows and an
//!   empty row; real and complex k̂; p = 8 and 33 (CUDA also 131); one and three vectors.
//! - **The chain** (contract 3, "as CH4.2 on the device", as read at CH7.4a: the record's
//!   deviation; the plan's 256 u and 1.01× were below the form's own rounding, which the
//!   transfer function amplifies): S → F of a multipole (P2M of charges in the source box), the
//!   pair and F → R into a zero local, per V offset whose class the rule takes at the tolerance:
//!   the device local within 0.1 E of its class from the host chain's (relative ℓ2), against RCR
//!   (`tetraleaf_ref::helmholtz::rcr::m2l`) within 2E (CH4.2's acceptance) and within 1.1 times
//!   the host chain's error. Then one target with every diagonal offset a source of its own, one
//!   accumulator and one F → R: the same three against Σ E ‖RCR's local‖ in absolute ℓ2.
//! - **Identities**, bit for bit (on the AArch64 CPU runtime within `SPLIT_ULPS`, cubecl #1833,
//!   until Helmholtz CHA.19 removed it):
//!   every call against a host replica of its steps with `mul_add` in the kernels' order; two
//!   launches; a batch against its columns launched apart; the pairs split by rows; vector v of
//!   three against the one-vector launch; F → R into initial locals against F → R into zeros
//!   plus the initial values; GEMM cubes of 1, 2 and 4 units a side (on a GPU also 8 and 16)
//!   against each other. The GEMM alone against a host loop: the unit test of the module.
//! - **A box below the first box**: S → F reads zeros for it, F → R writes nothing.
//! - **Refusals and panics**: a layout the device cannot run, a scratch of another degree
//!   or too few columns, a box past the expansions, a short or misstrided slice (signatures,
//!   accumulators, locals), an offset not diagonal, a slot past its bound, a pairs view against
//!   transfers that lack one of its classes, rows past the view, a repeated F → R box (debug
//!   builds).

use std::ops::Range;
use tetraleaf_tables::helmholtz::diagonal::transfer::TransferBuild;
use tetraleaf_tables::parts::Serial;

use tetraleaf_kernels::helmholtz_diagonal::{
    DiagonalColumns, DiagonalConversionArrays, DiagonalConversions, DiagonalLayout, DiagonalOffset,
    DiagonalPairs, DiagonalScratch, DiagonalTransferArrays, DiagonalTransfers, OFFSET_COUNT,
    SampleColumns, diagonal_f2r, diagonal_pairs, diagonal_s2f,
};
use tetraleaf_kernels::{Device, KernelError};
use tetraleaf_math::Complex;
use tetraleaf_ref::Frame;
use tetraleaf_ref::helmholtz::diagonal::{
    self as ref_diagonal, BoundConstants, Grid, SignatureWorkspace, THETA,
};
use tetraleaf_ref::helmholtz::{Level, Workspace, leaf, rcr};
use tetraleaf_tables::geometry::m2l_offsets;
use tetraleaf_tables::helmholtz::diagonal::{
    CLASS_COUNT, ConversionScratch, Conversions, DiagonalM2l, class_bounds,
};

use crate::common::{Draws, SplitMix64, assert_same, tests_on};

type C = Complex<f64>;

/// u = 2⁻⁵³.
const U: f64 = 1.0 / 9_007_199_254_740_992.0;

/// The conversions' contract (contract 1), in u of a column's largest value.
const CONVERSIONS: f64 = 256.0;

// --- Data ------------------------------------------------------------------------------------

fn values(rng: &mut SplitMix64, n: usize) -> Vec<f64> {
    (0..n)
        .map(|_| (rng.next_u64() >> 11) as f64 / (1u64 << 52) as f64 - 1.0)
        .collect()
}

/// A level with power scale 1 (k a ≥ 1) or below it, as the tables' tests take them.
fn level(below_one: bool) -> Level<f64> {
    if below_one {
        Level::new(C::new(0.7, 0.0), 0.5)
    } else {
        Level::new(C::new(20.0, 0.0), 0.5)
    }
}

fn largest(values: impl Iterator<Item = f64>) -> f64 {
    values.fold(0.0, f64::max)
}

/// The conversions' arrays and their upload.
fn upload_conversions(device: &mut Device, c: &Conversions<f64>) -> DiagonalConversions<f64> {
    let map: Vec<_> = c.azimuth_map().collect();
    let arrays = DiagonalConversionArrays {
        p: c.degree(),
        azimuths: c.azimuths(),
        bases: c.bases(),
        legendre: c.legendre_values(),
        legendre_at: c.legendre_offsets(),
        phi: c.phi_values(),
        phi_at: c.phi_offsets(),
        map: &map,
    };
    DiagonalConversions::upload(device, &arrays).unwrap()
}

/// The transfer functions' arrays: the stored classes' samples one after another and the
/// offsets' maps.
fn transfer_arrays(m2l: &DiagonalM2l<f64>) -> (Vec<f64>, Vec<DiagonalOffset>) {
    let mut values = Vec::new();
    let mut start = vec![None; CLASS_COUNT];
    for (c, start) in start.iter_mut().enumerate() {
        if let Some(w) = m2l.class_samples(c) {
            *start = Some(values.len() / 2);
            values.extend(w.iter().flat_map(|z| [z.re, z.im]));
        }
    }
    let offsets = (0..OFFSET_COUNT)
        .map(|d| {
            let map = m2l.offset_map(d);
            DiagonalOffset {
                class_start: start[map.class],
                flip_rings: map.flip_rings,
                start: map.start,
                reverse: map.reverse,
            }
        })
        .collect();
    (values, offsets)
}

fn upload_transfers(device: &mut Device, m2l: &DiagonalM2l<f64>) -> DiagonalTransfers<f64> {
    let (values, offsets) = transfer_arrays(m2l);
    DiagonalTransfers::upload(
        device,
        &DiagonalTransferArrays {
            p: m2l.degree(),
            azimuths: ref_diagonal::azimuth_count(m2l.degree()),
            values: &values,
            offsets: &offsets,
        },
    )
    .unwrap()
}

fn download(device: &mut Device, buffer: &tetraleaf_kernels::DeviceBuffer<f64>) -> Vec<f64> {
    let mut out = vec![0.0; buffer.len()];
    device.download(buffer.as_slice(), &mut out).unwrap();
    out
}

/// A column's expansion widened to two planes of degree p (the host's layout), from an
/// expansion of `planes` planes at stride degree q.
fn widened(expansion: &[f64], p: usize, q: usize, planes: usize) -> Vec<f64> {
    let (len, stride) = ((p + 1) * (p + 1), (q + 1) * (q + 1));
    let mut out = vec![0.0; 2 * len];
    out[..len].copy_from_slice(&expansion[..len]);
    if planes == 2 {
        out[len..].copy_from_slice(&expansion[stride..stride + len]);
    }
    out
}

/// A batch: `count` distinct boxes out of `count + 3`, the expansions from box index 2.
struct Batch {
    boxes: Vec<u32>,
    first_box: usize,
    total: usize,
}

impl Batch {
    fn new(rng: &mut SplitMix64, count: usize) -> Self {
        let total = count + 3;
        let first_box = 2;
        let order = rng.permutation(total);
        let boxes = order[..count]
            .iter()
            .map(|&b| b + first_box as u32)
            .collect();
        Self {
            boxes,
            first_box,
            total,
        }
    }

    /// The expansion of column (i, v) in the box-major layout.
    fn expansion<'a>(
        &self,
        data: &'a [f64],
        box_len: usize,
        i: usize,
        v: usize,
        vector_len: usize,
    ) -> &'a [f64] {
        let b = self.boxes[i] as usize - self.first_box;
        &data[b * box_len + v * vector_len..][..vector_len]
    }
}

// --- Host replicas (the kernels' order, `mul_add` where the kernels `fma`) --------------------

mod replica {
    use tetraleaf_tables::helmholtz::diagonal::Conversions;

    fn index(n: usize, m: usize) -> usize {
        n * n + n + m
    }

    fn index_negative(n: usize, m: usize) -> usize {
        n * n + n - m
    }

    fn times_i_pow(re: f64, im: f64, n: usize) -> (f64, f64) {
        match n % 4 {
            0 => (re, im),
            1 => (-im, re),
            2 => (-re, -im),
            _ => (im, -re),
        }
    }

    fn orders(p: usize, r: usize) -> usize {
        if r > p { 0 } else { (p - r) / 4 + 1 }
    }

    fn combine(t: usize, reflected: bool, ca: f64, sa: f64, cb: f64, sb: f64) -> f64 {
        let value = match (t % 2, reflected) {
            (0, false) => ca + sb,
            (0, true) => ca - sb,
            (_, false) => cb - sa,
            (_, true) => cb + sa,
        };
        if t >= 2 { -value } else { value }
    }

    fn ring_of(p: usize, s: usize) -> usize {
        if s.is_multiple_of(2) {
            s / 2
        } else {
            2 * p - s / 2
        }
    }

    type Rings = Vec<Vec<[f64; 4]>>;

    /// S → F of a two-plane multipole of degree p: the signature as (re, im) pairs.
    pub fn s2f(c: &Conversions<f64>, m: &[f64]) -> Vec<f64> {
        let p = c.degree();
        let half = (p + 1) * (p + 1);
        let (legendre, phi) = (c.legendre_values(), c.phi_values());
        let (at, phi_at, bases, n_phi) = (
            c.legendre_offsets(),
            c.phi_offsets(),
            c.bases(),
            c.azimuths(),
        );
        let map: Vec<_> = c.azimuth_map().collect();
        let mut y: Rings = vec![vec![[0.0; 4]; 2 * (p + 1)]; p + 1];
        for mu in 0..=p {
            let mut sums = vec![[[0.0f64; 4]; 2]; p + 1];
            for parity in 0..2 {
                let degrees: Vec<usize> = (mu + parity..=p).step_by(2).collect();
                for (i, sum) in sums.iter_mut().enumerate() {
                    for (e, &n) in degrees.iter().enumerate() {
                        let a = legendre[at[mu][parity] + i * degrees.len() + e];
                        let k = (3 * (n % 4)) % 4;
                        let plus = times_i_pow(m[index(n, mu)], m[half + index(n, mu)], k);
                        let minus = if mu == 0 {
                            (0.0, 0.0)
                        } else {
                            times_i_pow(
                                m[index_negative(n, mu)],
                                m[half + index_negative(n, mu)],
                                k,
                            )
                        };
                        for (cc, v) in [plus.0, plus.1, minus.0, minus.1].into_iter().enumerate() {
                            sum[parity][cc] = a.mul_add(v, sum[parity][cc]);
                        }
                    }
                }
            }
            for (i, sum) in sums.iter().enumerate() {
                for cc in 0..4 {
                    y[mu][2 * i][cc] = sum[0][cc] + sum[1][cc];
                    y[mu][2 * i + 1][cc] = sum[0][cc] - sum[1][cc];
                }
            }
        }
        let mut out = vec![0.0; 2 * (2 * p + 1) * n_phi];
        for r in 0..4 {
            let count = orders(p, r);
            if count == 0 {
                continue;
            }
            let mut z = vec![vec![[0.0f64; 4]; 2 * (p + 1)]; 2 * bases];
            for (row, zrow) in z.iter_mut().enumerate() {
                for (s, zs) in zrow.iter_mut().enumerate() {
                    for t in 0..count {
                        let a = phi[phi_at[r][0] + row * count + t];
                        for cc in 0..4 {
                            zs[cc] = a.mul_add(y[r + 4 * t][s][cc], zs[cc]);
                        }
                    }
                }
            }
            for ring in 0..=2 * p {
                let s = if ring <= p {
                    2 * ring
                } else {
                    2 * (2 * p - ring) + 1
                };
                debug_assert_eq!(ring_of(p, s), ring);
                for (jj, &(j, reflected, q)) in map.iter().enumerate() {
                    let t = (r * q) % 4;
                    let part = |cc: usize| {
                        combine(
                            t,
                            reflected,
                            z[j][s][cc],
                            z[bases + j][s][cc],
                            z[j][s][2 + cc],
                            z[bases + j][s][2 + cc],
                        )
                    };
                    let at = 2 * (ring * n_phi + jj);
                    if r == 0 {
                        out[at] = part(0);
                        out[at + 1] = part(1);
                    } else {
                        out[at] += part(0);
                        out[at + 1] += part(1);
                    }
                }
            }
        }
        out
    }

    /// F → R of a signature ((re, im) pairs) added into a two-plane local of degree p.
    #[allow(
        clippy::needless_range_loop,
        reason = "slot s indexes the rows j and bases + j of Z, as the kernel's fold"
    )]
    pub fn f2r(c: &Conversions<f64>, g: &[f64], local: &mut [f64]) {
        let p = c.degree();
        let half = (p + 1) * (p + 1);
        let (legendre, phi) = (c.legendre_values(), c.phi_values());
        let (at, phi_at, bases, n_phi) = (
            c.legendre_offsets(),
            c.phi_offsets(),
            c.bases(),
            c.azimuths(),
        );
        let map: Vec<_> = c.azimuth_map().collect();
        let mut by_base = vec![Vec::new(); bases];
        for (jj, &(j, _, _)) in map.iter().enumerate() {
            by_base[j].push(jj);
        }
        let mut y: Rings = vec![vec![[0.0; 4]; 2 * (p + 1)]; p + 1];
        for r in 0..4 {
            let count = orders(p, r);
            if count == 0 {
                continue;
            }
            let mut z = vec![vec![[0.0f64; 4]; 2 * (p + 1)]; 2 * bases];
            for (j, list) in by_base.iter().enumerate() {
                for s in 0..2 * (p + 1) {
                    if s == 2 * p + 1 {
                        continue;
                    }
                    let ring = ring_of(p, s);
                    for &jj in list {
                        let (_, reflected, q) = map[jj];
                        let t = (r * q) % 4;
                        for cc in 0..2 {
                            let v = g[2 * (ring * n_phi + jj) + cc];
                            let u = if reflected { -v } else { v };
                            let (cos, sin) = (j, bases + j);
                            match t {
                                0 => {
                                    z[cos][s][cc] += v;
                                    z[sin][s][2 + cc] += u;
                                }
                                1 => {
                                    z[cos][s][2 + cc] += v;
                                    z[sin][s][cc] -= u;
                                }
                                2 => {
                                    z[cos][s][cc] -= v;
                                    z[sin][s][2 + cc] -= u;
                                }
                                _ => {
                                    z[cos][s][2 + cc] -= v;
                                    z[sin][s][cc] += u;
                                }
                            }
                        }
                    }
                }
            }
            for t in 0..count {
                for s in 0..2 * (p + 1) {
                    let mut acc = [0.0f64; 4];
                    for (row, zrow) in z.iter().enumerate() {
                        let a = phi[phi_at[r][1] + t * 2 * bases + row];
                        for cc in 0..4 {
                            acc[cc] = a.mul_add(zrow[s][cc], acc[cc]);
                        }
                    }
                    y[r + 4 * t][s] = acc;
                }
            }
        }
        for mu in 0..=p {
            let mut eo = vec![[[0.0f64; 4]; 2]; p + 1];
            for (i, eo) in eo.iter_mut().enumerate() {
                for cc in 0..4 {
                    let near = y[mu][2 * i][cc];
                    if i == p {
                        eo[0][cc] = near;
                        eo[1][cc] = near;
                    } else {
                        let far = y[mu][2 * i + 1][cc];
                        eo[0][cc] = near + far;
                        eo[1][cc] = near - far;
                    }
                }
            }
            for parity in 0..2 {
                for (e, n) in (mu + parity..=p).step_by(2).enumerate() {
                    let mut acc = [0.0f64; 4];
                    for (i, eo) in eo.iter().enumerate() {
                        let a = legendre[at[mu][2 + parity] + e * (p + 1) + i];
                        for cc in 0..4 {
                            acc[cc] = a.mul_add(eo[parity][cc], acc[cc]);
                        }
                    }
                    let (re, im) = times_i_pow(acc[0], acc[1], n);
                    local[index(n, mu)] = local[index(n, mu)] + re;
                    local[half + index(n, mu)] = local[half + index(n, mu)] + im;
                    if mu > 0 {
                        let (re, im) = times_i_pow(acc[2], acc[3], n);
                        local[index_negative(n, mu)] = local[index_negative(n, mu)] + re;
                        local[half + index_negative(n, mu)] =
                            local[half + index_negative(n, mu)] + im;
                    }
                }
            }
        }
    }

    /// The pair g ← g + w f with the kernel's fmas, (re, im) pairs.
    pub fn pair(w: &[f64], f: &[f64], g: &mut [f64]) {
        for ((w, f), g) in w
            .as_chunks::<2>()
            .0
            .iter()
            .zip(f.as_chunks::<2>().0)
            .zip(g.as_chunks_mut::<2>().0)
        {
            g[0] = w[0].mul_add(f[0], g[0]);
            g[0] = (-w[1]).mul_add(f[1], g[0]);
            g[1] = w[0].mul_add(f[1], g[1]);
            g[1] = w[1].mul_add(f[0], g[1]);
        }
    }
}

// --- S → F and F → R ----------------------------------------------------------------------------

/// One case of the conversions.
#[derive(Clone, Copy, Debug)]
struct Case {
    p: usize,
    below_one: bool,
    planes: usize,
    vectors: usize,
    boxes: usize,
    /// The stride degree above p.
    raise: usize,
}

/// S → F and F → R of one case on the device against the host conversions, the reference and
/// the replica; returns the worst ratios (S → F, F → R) to u of a column's largest value.
fn check_conversions(
    device: &mut Device,
    layout: DiagonalLayout,
    case: Case,
    rng: &mut SplitMix64,
) -> (f64, f64) {
    let Case {
        p,
        below_one,
        planes,
        vectors,
        boxes,
        raise,
    } = case;
    let level = level(below_one);
    let conversions = Conversions::<f64>::new(p, level.scale());
    let mut host_scratch = ConversionScratch::new(&conversions);
    let grid = Grid::<f64>::new(p);
    let mut ws = SignatureWorkspace::new(p);
    let (len, samples) = (conversions.expansion_len(), conversions.samples());
    let q = p + raise;
    let qs = (q + 1) * (q + 1);
    let batch = Batch::new(rng, boxes);
    let device_conversions = upload_conversions(device, &conversions);
    let columns_count = boxes * vectors;
    let mut scratch = DiagonalScratch::new(device, &device_conversions, columns_count + 2).unwrap();
    let box_index = device.upload_indices(&batch.boxes).unwrap();
    let stride = SampleColumns {
        stride: samples + 3,
    };

    // S → F.
    let vector_len = planes * qs;
    let box_len = vectors * vector_len;
    let multipoles = values(rng, batch.total * box_len);
    let input = device.upload(&multipoles).unwrap();
    let mut signatures = device
        .upload(&vec![f64::NAN; 2 * columns_count * stride.stride])
        .unwrap();
    let columns = DiagonalColumns {
        boxes: box_index.as_slice(),
        vectors,
        planes,
        stride_degree: q,
        first_box: batch.first_box,
    };
    diagonal_s2f(
        device,
        layout,
        &device_conversions,
        &columns,
        input.as_slice(),
        &mut scratch,
        signatures.as_slice_mut(),
        stride,
    )
    .unwrap();
    let got = download(device, &signatures);
    let mut worst_s2f: f64 = 0.0;
    let mut host = vec![C::new(0.0, 0.0); samples];
    let mut reference = vec![C::new(0.0, 0.0); samples];
    for i in 0..boxes {
        for v in 0..vectors {
            let col = i * vectors + v;
            let m = widened(
                batch.expansion(&multipoles, box_len, i, v, vector_len),
                p,
                q,
                planes,
            );
            conversions.s2f(&m, &mut host, &mut host_scratch);
            ref_diagonal::s2f(&grid, &level, &m, &mut ws, &mut reference);
            let d = &got[2 * col * stride.stride..][..2 * samples];
            let want = replica::s2f(&conversions, &m);
            assert_same(&format!("S → F replica {case:?} col {col}"), d, &want);
            for (name, h) in [("host", &host), ("reference", &reference)] {
                let scale = largest(h.iter().map(|z| z.norm()));
                let error = largest(
                    d.as_chunks::<2>()
                        .0
                        .iter()
                        .zip(h.iter())
                        .map(|(a, b)| (C::new(a[0], a[1]) - b).norm()),
                );
                let ratio = error / (U * scale);
                assert!(
                    ratio <= CONVERSIONS,
                    "S → F against the {name}, {case:?}, column {col}: {ratio:.1} u"
                );
                if name == "host" {
                    worst_s2f = worst_s2f.max(ratio);
                }
            }
        }
    }

    // F → R from zero locals, and into initial locals.
    let local_len = vectors * 2 * qs;
    let incoming = values(rng, 2 * columns_count * stride.stride);
    let accumulators = device.upload(&incoming).unwrap();
    let zeros = vec![0.0; batch.total * local_len];
    let mut locals = device.upload(&zeros).unwrap();
    let local_columns = DiagonalColumns {
        planes: 2,
        ..columns
    };
    diagonal_f2r(
        device,
        layout,
        &device_conversions,
        accumulators.as_slice(),
        stride,
        &mut scratch,
        &local_columns,
        locals.as_slice_mut(),
    )
    .unwrap();
    let got = download(device, &locals);
    let mut worst_f2r: f64 = 0.0;
    for i in 0..boxes {
        for v in 0..vectors {
            let col = i * vectors + v;
            let g = &incoming[2 * col * stride.stride..][..2 * samples];
            let signature: Vec<C> = g
                .as_chunks::<2>()
                .0
                .iter()
                .map(|z| C::new(z[0], z[1]))
                .collect();
            let mut host = vec![0.0; len];
            conversions.f2r(&signature, &mut host, &mut host_scratch);
            let mut reference = vec![0.0; len];
            ref_diagonal::f2r(&grid, &level, &signature, &mut ws, &mut reference);
            let mut want = vec![0.0; len];
            replica::f2r(&conversions, g, &mut want);
            let d = widened(batch.expansion(&got, local_len, i, v, 2 * qs), p, q, 2);
            assert_same(&format!("F → R replica {case:?} col {col}"), &d, &want);
            for (name, h) in [("host", &host), ("reference", &reference)] {
                let scale = largest(h.iter().map(|x| x.abs()));
                let error = largest(d.iter().zip(h).map(|(a, b)| (a - b).abs()));
                let ratio = error / (U * scale);
                assert!(
                    ratio <= CONVERSIONS,
                    "F → R against the {name}, {case:?}, column {col}: {ratio:.1} u"
                );
                if name == "host" {
                    worst_f2r = worst_f2r.max(ratio);
                }
            }
        }
    }
    // Untouched boxes and the padding beyond (p + 1)² stay zero.
    for b in 0..batch.total {
        let touched = batch.boxes.contains(&((b + batch.first_box) as u32));
        for v in 0..vectors {
            for plane in 0..2 {
                let at = b * local_len + v * 2 * qs + plane * qs;
                let from = if touched { (p + 1) * (p + 1) } else { 0 };
                assert!(
                    got[at + from..at + qs].iter().all(|&x| x == 0.0),
                    "F → R wrote outside the columns' locals ({case:?}, box {b})"
                );
            }
        }
    }
    // Into initial locals: F → R into zeros plus the initial values, bit for bit.
    let initial = values(rng, batch.total * local_len);
    let mut locals = device.upload(&initial).unwrap();
    diagonal_f2r(
        device,
        layout,
        &device_conversions,
        accumulators.as_slice(),
        stride,
        &mut scratch,
        &local_columns,
        locals.as_slice_mut(),
    )
    .unwrap();
    let added = download(device, &locals);
    let want: Vec<f64> = got.iter().zip(&initial).map(|(a, b)| a + b).collect();
    assert_same(
        &format!("F → R into initial locals {case:?}"),
        &added,
        &want,
    );
    (worst_s2f, worst_f2r)
}

fn conversions_cases(degrees: &[usize]) -> Vec<Case> {
    let mut cases = Vec::new();
    for &p in degrees {
        for (below_one, planes, vectors, boxes, raise) in [
            (false, 2, 1, 1, 0),
            (true, 1, 3, 5, 2),
            (false, 1, 1, 17, 0),
            (false, 2, 3, 5, 1),
        ] {
            cases.push(Case {
                p,
                below_one,
                planes,
                vectors,
                boxes: if p > 60 { boxes.min(5) } else { boxes },
                raise,
            });
        }
    }
    cases
}

fn run_conversions(device: &mut Device, degrees: &[usize]) {
    let layout = DiagonalLayout::default_for(device.info());
    let mut rng = SplitMix64::new(17);
    for case in conversions_cases(degrees) {
        let (s2f, f2r) = check_conversions(device, layout, case, &mut rng);
        println!(
            "  {case:?}: S → F {s2f:.2} u, F → R {f2r:.2} u of the largest value (contract {CONVERSIONS})"
        );
    }
}

fn conversions_within_the_contract(device: &mut Device) {
    run_conversions(device, &[0, 1, 3, 8, 16, 33]);
}

fn conversions_at_p_66(device: &mut Device) {
    run_conversions(device, &[66]);
}

fn conversions_at_high_degrees(device: &mut Device) {
    let layout = DiagonalLayout::default_for(device.info());
    let mut rng = SplitMix64::new(19);
    for p in [131, 245] {
        let case = Case {
            p,
            below_one: false,
            planes: 2,
            vectors: 1,
            boxes: 3,
            raise: 0,
        };
        let (s2f, f2r) = check_conversions(device, layout, case, &mut rng);
        println!("  {case:?}: S → F {s2f:.2} u, F → R {f2r:.2} u (contract {CONVERSIONS})");
    }
}

// --- The pair --------------------------------------------------------------------------------------

/// The rows of a pairs view: an empty row, a row of every offset in a random order of slots,
/// and random rows; `slot_bound` signature slots.
fn pair_rows(rng: &mut SplitMix64, slot_bound: usize) -> (Vec<u32>, Vec<u32>, Vec<u32>) {
    let mut offsets_csr = vec![0u32];
    let (mut slots, mut offsets) = (Vec::new(), Vec::new());
    let mut push_row = |entries: Vec<(u32, u32)>, slots: &mut Vec<u32>, offsets: &mut Vec<u32>| {
        for (s, d) in entries {
            slots.push(s);
            offsets.push(d);
        }
        offsets_csr.push(slots.len() as u32);
    };
    push_row(Vec::new(), &mut slots, &mut offsets);
    let every: Vec<(u32, u32)> = (0..OFFSET_COUNT as u32)
        .map(|d| (rng.below(slot_bound) as u32, d))
        .collect();
    push_row(every, &mut slots, &mut offsets);
    for count in [1, 7, 30, 189, 3] {
        let entries = (0..count)
            .map(|_| (rng.below(slot_bound) as u32, rng.below(OFFSET_COUNT) as u32))
            .collect();
        push_row(entries, &mut slots, &mut offsets);
    }
    (offsets_csr, slots, offsets)
}

/// The pairs of rows `rows` on the device into `initial` accumulators, the pairs view uploaded
/// from the arrays.
#[allow(
    clippy::too_many_arguments,
    reason = "a launch's tables, view, range, inputs and strides"
)]
fn launch_pairs(
    device: &mut Device,
    transfers: &DiagonalTransfers<f64>,
    view: &DiagonalPairs,
    rows: Range<usize>,
    vectors: usize,
    signatures: &[f64],
    stride: SampleColumns,
    initial: &[f64],
) -> Vec<f64> {
    let signatures = device.upload(signatures).unwrap();
    let mut accumulators = device.upload(initial).unwrap();
    diagonal_pairs(
        device,
        transfers,
        view,
        rows,
        vectors,
        signatures.as_slice(),
        stride,
        accumulators.as_slice_mut(),
        stride,
    )
    .unwrap();
    download(device, &accumulators)
}

fn check_pairs(device: &mut Device, p: usize, k: C, rng: &mut SplitMix64) -> f64 {
    let all: Vec<usize> = (0..CLASS_COUNT).collect();
    let m2l = DiagonalM2l::<f64>::build(p, k, &all, TransferBuild::Direct, &Serial, None);
    let transfers = upload_transfers(device, &m2l);
    let samples = m2l.samples();
    let stride = SampleColumns {
        stride: samples + 1,
    };
    let slot_bound = 11;
    let (row_offsets, slots, offsets) = pair_rows(rng, slot_bound);
    let view = DiagonalPairs::upload(
        device,
        &row_offsets,
        &slots,
        &offsets,
        slot_bound,
        &transfers,
    )
    .unwrap();
    let nrows = row_offsets.len() - 1;
    let mut worst: f64 = 0.0;
    let mut w = vec![C::new(0.0, 0.0); samples];
    for vectors in [1, 3] {
        let signatures = values(rng, 2 * slot_bound * vectors * stride.stride);
        let initial = values(rng, 2 * nrows * vectors * stride.stride);
        let got = launch_pairs(
            device,
            &transfers,
            &view,
            0..nrows,
            vectors,
            &signatures,
            stride,
            &initial,
        );
        for t in 0..nrows {
            let entries = row_offsets[t] as usize..row_offsets[t + 1] as usize;
            let n = entries.len() as f64;
            for v in 0..vectors {
                let col = t * vectors + v;
                let at = 2 * col * stride.stride;
                let mut host: Vec<C> = initial[at..at + 2 * samples]
                    .as_chunks::<2>()
                    .0
                    .iter()
                    .map(|z| C::new(z[0], z[1]))
                    .collect();
                let mut magnitude: Vec<f64> = host.iter().map(|z| z.norm()).collect();
                let mut want = initial[at..at + 2 * samples].to_vec();
                for e in entries.clone() {
                    let (s, d) = (slots[e] as usize, offsets[e] as usize);
                    let f_at = 2 * (s * vectors + v) * stride.stride;
                    let f = &signatures[f_at..f_at + 2 * samples];
                    let fc: Vec<C> = f
                        .as_chunks::<2>()
                        .0
                        .iter()
                        .map(|z| C::new(z[0], z[1]))
                        .collect();
                    m2l.pair(d, &fc, &mut host);
                    m2l.offset_samples(d, &mut w);
                    for ((a, w), f) in magnitude.iter_mut().zip(&w).zip(&fc) {
                        *a += w.norm() * f.norm();
                    }
                    let wf: Vec<f64> = w.iter().flat_map(|z| [z.re, z.im]).collect();
                    replica::pair(&wf, f, &mut want);
                }
                let d = &got[at..at + 2 * samples];
                assert_same(&format!("pair replica p {p} k {k} row {t} v {v}"), d, &want);
                for ((d, h), a) in d.as_chunks::<2>().0.iter().zip(&host).zip(&magnitude) {
                    let error = (C::new(d[0], d[1]) - h).norm();
                    let ratio = error / ((n + 1.0) * U * a);
                    assert!(
                        ratio <= 4.0,
                        "pair p {p} k {k} row {t} v {v}: {ratio:.2} > 4 (n + 1) u A"
                    );
                    worst = worst.max(ratio);
                }
            }
        }
        // Rows split into two launches, bit for bit.
        let cut = 3;
        let first = launch_pairs(
            device,
            &transfers,
            &view,
            0..cut,
            vectors,
            &signatures,
            stride,
            &initial[..2 * cut * vectors * stride.stride],
        );
        let second = launch_pairs(
            device,
            &transfers,
            &view,
            cut..nrows,
            vectors,
            &signatures,
            stride,
            &initial[2 * cut * vectors * stride.stride..],
        );
        let joined: Vec<f64> = first.into_iter().chain(second).collect();
        assert_same(&format!("pairs split by rows, p {p}"), &joined, &got);
        // Vector v of three against the one-vector launch.
        if vectors == 3 {
            for v in 0..3 {
                let column = |data: &[f64], cols: usize| -> Vec<f64> {
                    (0..cols)
                        .flat_map(|c| {
                            data[2 * (c * 3 + v) * stride.stride..][..2 * stride.stride].to_vec()
                        })
                        .collect()
                };
                let one = launch_pairs(
                    device,
                    &transfers,
                    &view,
                    0..nrows,
                    1,
                    &column(&signatures, slot_bound),
                    stride,
                    &column(&initial, nrows),
                );
                assert_same(
                    &format!("pairs vector {v} of 3, p {p}"),
                    &one,
                    &column(&got, nrows),
                );
            }
        }
    }
    worst
}

fn run_pairs(device: &mut Device, degrees: &[usize]) {
    let mut rng = SplitMix64::new(23);
    for &p in degrees {
        for k in [C::new(20.0, 0.0), C::new(20.0, 2.0)] {
            let worst = check_pairs(device, p, k, &mut rng);
            println!("  pairs p {p}, k̂ {k}: {worst:.3} (n + 1) u A (contract 4)");
        }
    }
}

fn pairs_within_the_contract(device: &mut Device) {
    run_pairs(device, &[1, 8, 33]);
}

fn pairs_at_high_degrees(device: &mut Device) {
    run_pairs(device, &[131]);
}

// --- The chain against RCR -------------------------------------------------------------------------

/// The degree of proposal §3.5's formula (as the tables' diagonal tests).
fn formula_degree(ka: f64, eps: f64) -> usize {
    let p_hi = ka + (1.5 * (1.0 / eps).ln()).powf(2.0 / 3.0) * ka.cbrt();
    let p_lo = 1.0 - (eps * 0.5f64.powf(1.5)).ln() / 2f64.ln();
    let big_p = (p_lo.powi(4) + p_hi.powi(4)).powf(0.25);
    big_p.ceil() as usize - 1
}

fn frame(o: [i32; 3]) -> Frame<f64> {
    Frame::new(o.map(|x| 2.0 * f64::from(x)), 1.0)
}

/// The multipole of degree p of 40 complex charges in the source box (the tables' measure).
fn physical_multipole(p: usize, level: &Level<f64>, rng: &mut SplitMix64) -> Vec<f64> {
    let points: Vec<[f64; 3]> = (0..40)
        .map(|_| {
            let v = values(rng, 3);
            [0.9 * v[0], 0.9 * v[1], 0.9 * v[2]]
        })
        .collect();
    let q: Vec<C> = values(rng, 80)
        .as_chunks::<2>()
        .0
        .iter()
        .map(|z| C::new(z[0], z[1]))
        .collect();
    let mut out = vec![0.0; 2 * (p + 1) * (p + 1)];
    leaf::p2m(
        p,
        level,
        &Frame::new([0.0; 3], 1.0),
        &points,
        &q,
        &mut Workspace::new(p),
        &mut out,
    );
    out
}

fn rel_l2(a: &[f64], b: &[f64]) -> f64 {
    let (mut diff, mut norm) = (0.0, 0.0);
    for (x, y) in a.iter().zip(b) {
        diff += (x - y) * (x - y);
        norm += y * y;
    }
    (diff / norm).sqrt()
}

/// The worst measures of a chain's offsets.
#[derive(Clone, Copy, Debug)]
struct Chain {
    /// |device − host| (relative ℓ2) over E of the class.
    host: f64,
    /// The device's error against RCR over 2E.
    rcr: f64,
    /// The host's error against RCR over 2E.
    host_rcr: f64,
    /// The smallest and largest device error over the host's.
    ratio: (f64, f64),
}

/// One target box's chain per V offset whose class the rule takes at ε (contract 3 as read at
/// CH7.4a, the record's deviation): the device local within 0.1 E of the class from the host
/// chain's (relative ℓ2), against RCR within 2E (CH4.2's acceptance, `diagonal_transfer.rs`) and
/// within 1.1 times the host chain's error; then the whole row in one accumulator.
fn check_chain(
    device: &mut Device,
    ka: f64,
    eta: f64,
    epsilon: f64,
    rng: &mut SplitMix64,
) -> Chain {
    let a = 3f64.sqrt();
    let k = C::new(ka / a, eta * ka / a);
    let p = formula_degree(ka, epsilon);
    let level = Level::new(k, 1.0);
    let bounds = class_bounds(p, k, BoundConstants::F64);
    let stored: Vec<usize> = (0..CLASS_COUNT)
        .filter(|&c| bounds[c] <= THETA * epsilon)
        .collect();
    assert!(
        !stored.is_empty(),
        "k a = {ka}, ε = {epsilon}: no class takes the form"
    );
    let m2l = DiagonalM2l::<f64>::build(p, k, &stored, TransferBuild::Direct, &Serial, None);
    let conversions = Conversions::<f64>::new(p, level.scale());
    let mut host_scratch = ConversionScratch::new(&conversions);
    let device_conversions = upload_conversions(device, &conversions);
    let transfers = upload_transfers(device, &m2l);
    let layout = DiagonalLayout::default_for(device.info());
    let (len, samples) = (conversions.expansion_len(), conversions.samples());
    let stride = SampleColumns { stride: samples };
    let diagonal: Vec<usize> = (0..OFFSET_COUNT).filter(|&d| m2l.has_offset(d)).collect();
    let multipole = physical_multipole(p, &level, rng);
    let mut scratch = DiagonalScratch::new(device, &device_conversions, 1).unwrap();
    // S → F of the source once.
    let source = device.upload(&multipole).unwrap();
    let zero_box = device.upload_indices(&[0]).unwrap();
    let mut signature = device.alloc::<f64>(2 * samples).unwrap();
    let columns = DiagonalColumns {
        boxes: zero_box.as_slice(),
        vectors: 1,
        planes: 2,
        stride_degree: p,
        first_box: 0,
    };
    diagonal_s2f(
        device,
        layout,
        &device_conversions,
        &columns,
        source.as_slice(),
        &mut scratch,
        signature.as_slice_mut(),
        stride,
    )
    .unwrap();
    let mut host_signature = vec![C::new(0.0, 0.0); samples];
    conversions.s2f(&multipole, &mut host_signature, &mut host_scratch);
    let mut worst = Chain {
        host: 0.0,
        rcr: 0.0,
        host_rcr: 0.0,
        ratio: (f64::INFINITY, 0.0),
    };
    let offsets = m2l_offsets();
    for &d in &diagonal {
        // The pair into a zero accumulator, F → R into a zero local.
        let view =
            DiagonalPairs::upload(device, &[0, 1], &[0], &[d as u32], 1, &transfers).unwrap();
        let mut accumulator = device.upload(&vec![0.0; 2 * samples]).unwrap();
        diagonal_pairs(
            device,
            &transfers,
            &view,
            0..1,
            1,
            signature.as_slice(),
            stride,
            accumulator.as_slice_mut(),
            stride,
        )
        .unwrap();
        let mut local = device.upload(&vec![0.0; len]).unwrap();
        diagonal_f2r(
            device,
            layout,
            &device_conversions,
            accumulator.as_slice(),
            stride,
            &mut scratch,
            &columns,
            local.as_slice_mut(),
        )
        .unwrap();
        let got = download(device, &local);
        let mut g = vec![C::new(0.0, 0.0); samples];
        m2l.pair(d, &host_signature, &mut g);
        let mut host = vec![0.0; len];
        conversions.f2r(&g, &mut host, &mut host_scratch);
        let o = offsets[d].map(|x| x as i32);
        let (from, to) = (frame([0; 3]), frame(o));
        let table = rcr::m2l_table(p, p, &level, &from, &to);
        let mut reference = vec![0.0; len];
        rcr::m2l(
            p,
            p,
            &level,
            &from,
            &to,
            &table,
            &mut Workspace::new(p),
            &multipole,
            &mut reference,
        );
        let e = bounds[m2l.offset_map(d).class];
        let against_host = rel_l2(&got, &host);
        let (device_error, host_error) = (rel_l2(&got, &reference), rel_l2(&host, &reference));
        assert!(
            against_host <= 0.1 * e,
            "chain k a {ka}, η {eta}, p {p}, offset {o:?}: {against_host:.2e} from the host's, E \
             {e:.2e}"
        );
        assert!(
            device_error <= e / THETA,
            "chain k a {ka}, η {eta}, p {p}, offset {o:?}: against RCR {device_error:.3e} > 2E \
             {:.3e} (the host {host_error:.3e})",
            e / THETA
        );
        assert!(
            device_error <= 1.1 * host_error,
            "chain k a {ka}, η {eta}, p {p}, offset {o:?}: against RCR {device_error:.3e}, 1.1 \
             times the host's {host_error:.3e} exceeded"
        );
        worst.host = worst.host.max(against_host / e);
        worst.rcr = worst.rcr.max(device_error * THETA / e);
        worst.host_rcr = worst.host_rcr.max(host_error * THETA / e);
        worst.ratio = (
            worst.ratio.0.min(device_error / host_error),
            worst.ratio.1.max(device_error / host_error),
        );
    }
    check_row(
        device,
        (&device_conversions, &conversions, &transfers, &m2l),
        &level,
        &diagonal,
        &bounds,
        rng,
    );
    println!(
        "  chain k a {ka}, η {eta}, ε {epsilon:e}, p {p}: {} classes, {} offsets; device − host \
         ≤ {:.4} E; against RCR the device ≤ {:.3} of 2E (the host {:.3}); device/host error \
         {:.3}–{:.3}",
        stored.len(),
        diagonal.len(),
        worst.host,
        worst.rcr,
        worst.host_rcr,
        worst.ratio.0,
        worst.ratio.1
    );
    worst
}

/// One target with every diagonal offset a source of its own (distinct multipoles), the pairs
/// summed in one accumulator before one F → R: the device local against the host chain's and
/// RCR's sum in absolute ℓ2, against Σ_d E_d ‖RCR's local of d‖.
fn check_row(
    device: &mut Device,
    (device_conversions, conversions, transfers, m2l): (
        &DiagonalConversions<f64>,
        &Conversions<f64>,
        &DiagonalTransfers<f64>,
        &DiagonalM2l<f64>,
    ),
    level: &Level<f64>,
    diagonal: &[usize],
    bounds: &[f64],
    rng: &mut SplitMix64,
) {
    let p = conversions.degree();
    let layout = DiagonalLayout::default_for(device.info());
    let (len, samples) = (conversions.expansion_len(), conversions.samples());
    let stride = SampleColumns { stride: samples };
    let n = diagonal.len();
    let sources: Vec<Vec<f64>> = (0..n).map(|_| physical_multipole(p, level, rng)).collect();
    let flat: Vec<f64> = sources.iter().flatten().copied().collect();
    let input = device.upload(&flat).unwrap();
    let slots: Vec<u32> = (0..n as u32).collect();
    let index = device.upload_indices(&slots).unwrap();
    let mut scratch = DiagonalScratch::new(device, device_conversions, n).unwrap();
    let columns = DiagonalColumns {
        boxes: index.as_slice(),
        vectors: 1,
        planes: 2,
        stride_degree: p,
        first_box: 0,
    };
    let mut signatures = device.alloc::<f64>(2 * n * samples).unwrap();
    diagonal_s2f(
        device,
        layout,
        device_conversions,
        &columns,
        input.as_slice(),
        &mut scratch,
        signatures.as_slice_mut(),
        stride,
    )
    .unwrap();
    let offsets: Vec<u32> = diagonal.iter().map(|&d| d as u32).collect();
    let view =
        DiagonalPairs::upload(device, &[0, n as u32], &slots, &offsets, n, transfers).unwrap();
    let mut accumulator = device.upload(&vec![0.0; 2 * samples]).unwrap();
    diagonal_pairs(
        device,
        transfers,
        &view,
        0..1,
        1,
        signatures.as_slice(),
        stride,
        accumulator.as_slice_mut(),
        stride,
    )
    .unwrap();
    let target = device.upload_indices(&[0]).unwrap();
    let target_columns = DiagonalColumns {
        boxes: target.as_slice(),
        ..columns
    };
    let mut local = device.upload(&vec![0.0; len]).unwrap();
    diagonal_f2r(
        device,
        layout,
        device_conversions,
        accumulator.as_slice(),
        stride,
        &mut scratch,
        &target_columns,
        local.as_slice_mut(),
    )
    .unwrap();
    let got = download(device, &local);

    let mut host_scratch = ConversionScratch::new(conversions);
    let mut signature = vec![C::new(0.0, 0.0); samples];
    let mut g = vec![C::new(0.0, 0.0); samples];
    let mut reference = vec![0.0; len];
    let mut bound = 0.0;
    let table_offsets = m2l_offsets();
    for (multipole, &d) in sources.iter().zip(diagonal) {
        conversions.s2f(multipole, &mut signature, &mut host_scratch);
        m2l.pair(d, &signature, &mut g);
        let o = table_offsets[d].map(|x| x as i32);
        let (from, to) = (frame([0; 3]), frame(o));
        let table = rcr::m2l_table(p, p, level, &from, &to);
        let mut one = vec![0.0; len];
        rcr::m2l(
            p,
            p,
            level,
            &from,
            &to,
            &table,
            &mut Workspace::new(p),
            multipole,
            &mut one,
        );
        bound += bounds[m2l.offset_map(d).class] * one.iter().map(|x| x * x).sum::<f64>().sqrt();
        for (r, x) in reference.iter_mut().zip(&one) {
            *r += x;
        }
    }
    let mut host = vec![0.0; len];
    conversions.f2r(&g, &mut host, &mut host_scratch);
    let distance = |a: &[f64], b: &[f64]| {
        a.iter()
            .zip(b)
            .map(|(x, y)| (x - y) * (x - y))
            .sum::<f64>()
            .sqrt()
    };
    let (against_host, device_error, host_error) = (
        distance(&got, &host),
        distance(&got, &reference),
        distance(&host, &reference),
    );
    println!(
        "    the row of {n} offsets: device − host {:.4} of Σ E ‖RCR‖, against RCR {:.3} of 2 Σ E \
         ‖RCR‖ (the host {:.3}), device/host error {:.3}",
        against_host / bound,
        device_error / (2.0 * bound),
        host_error / (2.0 * bound),
        device_error / host_error
    );
    assert!(
        against_host <= 0.1 * bound
            && device_error <= 2.0 * bound
            && device_error <= 1.1 * host_error,
        "the row of {n} offsets at p {p}: device − host {against_host:.3e}, device {device_error:.3e}, \
         host {host_error:.3e} against RCR, Σ E ‖RCR‖ {bound:.3e}"
    );
}

fn the_chain_against_rcr(device: &mut Device) {
    let mut rng = SplitMix64::new(29);
    for (ka, eta, epsilon) in [
        (20.0, 0.0, 1e-3),
        (6.0, 0.0, 1e-6),
        (20.0, 0.0, 1e-10),
        (20.0, 0.05, 1e-6),
        (20.0, 0.0, 1e-6),
    ] {
        check_chain(device, ka, eta, epsilon, &mut rng);
    }
}

// --- Identities and refusals --------------------------------------------------------------------

/// Two launches, a batch against its columns launched apart, and GEMM cubes of 1, 2 and 4 units
/// a side, bit for bit.
fn identities(device: &mut Device) {
    let p = 9;
    let level = level(false);
    let conversions = Conversions::<f64>::new(p, level.scale());
    let device_conversions = upload_conversions(device, &conversions);
    let samples = conversions.samples();
    let stride = SampleColumns { stride: samples };
    let mut rng = SplitMix64::new(31);
    let boxes = 6;
    let q = p;
    let len = 2 * (q + 1) * (q + 1);
    let multipoles = values(&mut rng, boxes * len);
    let input = device.upload(&multipoles).unwrap();
    let incoming = values(&mut rng, 2 * boxes * samples);
    let accumulators = device.upload(&incoming).unwrap();
    let all: Vec<u32> = (0..boxes as u32).collect();
    let mut scratch = DiagonalScratch::new(device, &device_conversions, boxes).unwrap();
    let run = |device: &mut Device,
               layout: DiagonalLayout,
               which: &[u32],
               scratch: &mut DiagonalScratch<f64>| {
        let index = device.upload_indices(which).unwrap();
        let columns = DiagonalColumns {
            boxes: index.as_slice(),
            vectors: 1,
            planes: 2,
            stride_degree: q,
            first_box: 0,
        };
        let mut signatures = device.alloc::<f64>(2 * which.len() * samples).unwrap();
        diagonal_s2f(
            device,
            layout,
            &device_conversions,
            &columns,
            input.as_slice(),
            scratch,
            signatures.as_slice_mut(),
            stride,
        )
        .unwrap();
        let mut locals = device.upload(&vec![0.0; boxes * len]).unwrap();
        let first = which[0] as usize;
        diagonal_f2r(
            device,
            layout,
            &device_conversions,
            accumulators.slice(2 * first * samples..2 * (first + which.len()) * samples),
            stride,
            scratch,
            &columns,
            locals.as_slice_mut(),
        )
        .unwrap();
        (download(device, &signatures), download(device, &locals))
    };
    let default = DiagonalLayout::default_for(device.info());
    let (s_all, l_all) = run(device, default, &all, &mut scratch);
    let (s_again, l_again) = run(device, default, &all, &mut scratch);
    assert_same("S → F twice", &s_again, &s_all);
    assert_same("F → R twice", &l_again, &l_all);
    for b in 0..boxes {
        let (s_one, l_one) = run(device, default, &[b as u32], &mut scratch);
        assert_same(
            &format!("S → F column {b} alone"),
            &s_one,
            &s_all[2 * b * samples..2 * (b + 1) * samples],
        );
        assert_same(
            &format!("F → R column {b} alone"),
            &l_one[b * len..(b + 1) * len],
            &l_all[b * len..(b + 1) * len],
        );
    }
    let most = device.info().max_units_per_cube;
    let sides: &[u32] = &[1, 2, 4, 8, 16];
    for &side in sides {
        if side * side > most {
            continue;
        }
        let layout = DiagonalLayout::Cube { side };
        let (s, l) = run(device, layout, &all, &mut scratch);
        assert_same(&format!("S → F at {layout}"), &s, &s_all);
        assert_same(&format!("F → R at {layout}"), &l, &l_all);
    }
}

fn refusals(device: &mut Device) {
    let p = 4;
    let level = level(false);
    let conversions = Conversions::<f64>::new(p, level.scale());
    let device_conversions = upload_conversions(device, &conversions);
    let samples = conversions.samples();
    let stride = SampleColumns { stride: samples };
    let layout = DiagonalLayout::default_for(device.info());
    let len = 2 * (p + 1) * (p + 1);

    // f32 (Helmholtz CH7.7, refused before it): S → F of one fixed expansion in f32 runs and agrees
    // with f64's within 10 (p + 1)² u of f32, relative to the largest sample.
    let map: Vec<_> = conversions.azimuth_map().collect();
    let legendre32: Vec<f32> = conversions
        .legendre_values()
        .iter()
        .map(|&x| x as f32)
        .collect();
    let phi32: Vec<f32> = conversions.phi_values().iter().map(|&x| x as f32).collect();
    let conversions32 = DiagonalConversions::upload(
        device,
        &DiagonalConversionArrays {
            p,
            azimuths: conversions.azimuths(),
            bases: conversions.bases(),
            legendre: &legendre32,
            legendre_at: conversions.legendre_offsets(),
            phi: &phi32,
            phi_at: conversions.phi_offsets(),
            map: &map,
        },
    )
    .unwrap();
    let mut scratch32 = DiagonalScratch::new(device, &conversions32, 1).unwrap();
    let index = device.upload_indices(&[0]).unwrap();
    let columns = DiagonalColumns {
        boxes: index.as_slice(),
        vectors: 1,
        planes: 2,
        stride_degree: p,
        first_box: 0,
    };
    let fixed: Vec<f64> = (0..len)
        .map(|i| (1.0 + (i % 7) as f64) / (1.0 + (i % (len / 2)) as f64))
        .collect();
    let narrow: Vec<f32> = fixed.iter().map(|&x| x as f32).collect();
    let input32 = device.upload(&narrow).unwrap();
    let mut signatures32 = device.alloc::<f32>(2 * samples).unwrap();
    diagonal_s2f(
        device,
        layout,
        &conversions32,
        &columns,
        input32.as_slice(),
        &mut scratch32,
        signatures32.as_slice_mut(),
        stride,
    )
    .unwrap();
    let mut got32 = vec![0.0f32; 2 * samples];
    device
        .download(signatures32.as_slice(), &mut got32)
        .unwrap();
    let input64 = device.upload(&fixed).unwrap();
    let mut scratch64 = DiagonalScratch::new(device, &device_conversions, 1).unwrap();
    let mut signatures64 = device.alloc::<f64>(2 * samples).unwrap();
    diagonal_s2f(
        device,
        layout,
        &device_conversions,
        &columns,
        input64.as_slice(),
        &mut scratch64,
        signatures64.as_slice_mut(),
        stride,
    )
    .unwrap();
    let mut got64 = vec![0.0f64; 2 * samples];
    device
        .download(signatures64.as_slice(), &mut got64)
        .unwrap();
    let scale = got64.iter().fold(0.0f64, |m, x| m.max(x.abs()));
    let worst = got32
        .iter()
        .zip(&got64)
        .fold(0.0f64, |m, (a, b)| m.max((f64::from(*a) - b).abs()));
    let bound = 10.0 * ((p + 1) * (p + 1)) as f64 * f64::from(f32::EPSILON);
    assert!(
        scale > 0.0 && worst <= bound * scale,
        "S → F in f32: {worst:e} from f64 of {scale:e}"
    );
    println!(
        "  S → F in f32: {:.2e} of the largest sample from f64's (bound {bound:.1e})",
        worst / scale
    );

    // A layout the device cannot run.
    let input = device.upload(&vec![0.0; len]).unwrap();
    let mut scratch = DiagonalScratch::new(device, &device_conversions, 1).unwrap();
    let mut signatures = device.alloc::<f64>(2 * samples).unwrap();
    assert!(matches!(
        diagonal_s2f(
            device,
            DiagonalLayout::Cube { side: 3 },
            &device_conversions,
            &columns,
            input.as_slice(),
            &mut scratch,
            signatures.as_slice_mut(),
            stride
        ),
        Err(KernelError::UnsupportedLayout { .. })
    ));

    let panics = |what: &str, f: &mut dyn FnMut()| {
        let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(f));
        assert!(result.is_err(), "{what} did not panic");
    };
    // A scratch of another degree, too few columns, a box past the expansions, a short output.
    let other = Conversions::<f64>::new(p + 1, level.scale());
    let other = upload_conversions(device, &other);
    let mut other_scratch = DiagonalScratch::new(device, &other, 1).unwrap();
    panics("a scratch of another degree", &mut || {
        let _ = diagonal_s2f(
            device,
            layout,
            &device_conversions,
            &columns,
            input.as_slice(),
            &mut other_scratch,
            signatures.as_slice_mut(),
            stride,
        );
    });
    let two = device.upload_indices(&[0, 0]).unwrap();
    let two_columns = DiagonalColumns {
        boxes: two.as_slice(),
        ..columns
    };
    panics("too few scratch columns", &mut || {
        let _ = diagonal_s2f(
            device,
            layout,
            &device_conversions,
            &two_columns,
            input.as_slice(),
            &mut scratch,
            signatures.as_slice_mut(),
            stride,
        );
    });
    let past = device.upload_indices(&[1]).unwrap();
    let past_columns = DiagonalColumns {
        boxes: past.as_slice(),
        ..columns
    };
    panics("a box past the expansions", &mut || {
        let _ = diagonal_s2f(
            device,
            layout,
            &device_conversions,
            &past_columns,
            input.as_slice(),
            &mut scratch,
            signatures.as_slice_mut(),
            stride,
        );
    });
    panics("a short signature slice", &mut || {
        let _ = diagonal_s2f(
            device,
            layout,
            &device_conversions,
            &columns,
            input.as_slice(),
            &mut scratch,
            signatures.slice_mut(..samples),
            stride,
        );
    });
    panics("a stride below a signature", &mut || {
        let _ = diagonal_s2f(
            device,
            layout,
            &device_conversions,
            &columns,
            input.as_slice(),
            &mut scratch,
            signatures.as_slice_mut(),
            SampleColumns {
                stride: samples - 1,
            },
        );
    });
    // A repeated F → R box (debug builds check it).
    if cfg!(debug_assertions) {
        let mut big = DiagonalScratch::new(device, &device_conversions, 2).unwrap();
        let accumulators = device.upload(&vec![0.0; 4 * samples]).unwrap();
        let mut locals = device.upload(&vec![0.0; len]).unwrap();
        panics("a repeated F → R box", &mut || {
            let _ = diagonal_f2r(
                device,
                layout,
                &device_conversions,
                accumulators.as_slice(),
                stride,
                &mut big,
                &two_columns,
                locals.as_slice_mut(),
            );
        });
    }
    // An offset whose class is not stored.
    let m2l = DiagonalM2l::<f64>::build(
        p,
        C::new(20.0, 0.0),
        &[CLASS_COUNT - 1],
        TransferBuild::Direct,
        &Serial,
        None,
    );
    let transfers = upload_transfers(device, &m2l);
    let stored = (0..OFFSET_COUNT).find(|&d| m2l.has_offset(d)).unwrap() as u32;
    let not = (0..OFFSET_COUNT).find(|&d| !m2l.has_offset(d)).unwrap() as u32;
    assert!(DiagonalPairs::upload(device, &[0, 1], &[0], &[stored], 1, &transfers).is_ok());
    panics("an offset not diagonal", &mut || {
        let _ = DiagonalPairs::upload(device, &[0, 1], &[0], &[not], 1, &transfers);
    });
    panics("a slot past its bound", &mut || {
        let _ = DiagonalPairs::upload(device, &[0, 1], &[1], &[stored], 1, &transfers);
    });
    // A view against transfers that lack one of its classes, rows past the view, short slices.
    let view = DiagonalPairs::upload(device, &[0, 1], &[0], &[stored], 1, &transfers).unwrap();
    let other = DiagonalM2l::<f64>::build(
        p,
        C::new(20.0, 0.0),
        &[0],
        TransferBuild::Direct,
        &Serial,
        None,
    );
    let other = upload_transfers(device, &other);
    let pair_stride = SampleColumns { stride: samples };
    let pair_signatures = device.upload(&vec![0.0; 2 * samples]).unwrap();
    let mut pair_accumulators = device.upload(&vec![0.0; 2 * samples]).unwrap();
    assert!(
        diagonal_pairs(
            device,
            &transfers,
            &view,
            0..1,
            1,
            pair_signatures.as_slice(),
            pair_stride,
            pair_accumulators.as_slice_mut(),
            pair_stride,
        )
        .is_ok()
    );
    panics("a view against transfers without its class", &mut || {
        let _ = diagonal_pairs(
            device,
            &other,
            &view,
            0..1,
            1,
            pair_signatures.as_slice(),
            pair_stride,
            pair_accumulators.as_slice_mut(),
            pair_stride,
        );
    });
    panics("rows past the view", &mut || {
        let _ = diagonal_pairs(
            device,
            &transfers,
            &view,
            0..2,
            1,
            pair_signatures.as_slice(),
            pair_stride,
            pair_accumulators.as_slice_mut(),
            pair_stride,
        );
    });
    panics("short accumulators of the pairs", &mut || {
        let _ = diagonal_pairs(
            device,
            &transfers,
            &view,
            0..1,
            1,
            pair_signatures.as_slice(),
            pair_stride,
            pair_accumulators.slice_mut(..samples),
            pair_stride,
        );
    });
    panics("short signatures of the pairs", &mut || {
        let _ = diagonal_pairs(
            device,
            &transfers,
            &view,
            0..1,
            1,
            pair_signatures.slice(..samples),
            pair_stride,
            pair_accumulators.as_slice_mut(),
            pair_stride,
        );
    });
    let accumulators = device.upload(&vec![0.0; 2 * samples]).unwrap();
    let mut locals = device.upload(&vec![0.0; len]).unwrap();
    panics("short accumulators of F → R", &mut || {
        let _ = diagonal_f2r(
            device,
            layout,
            &device_conversions,
            accumulators.slice(..samples),
            stride,
            &mut scratch,
            &columns,
            locals.as_slice_mut(),
        );
    });
    panics("locals not whole boxes", &mut || {
        let _ = diagonal_f2r(
            device,
            layout,
            &device_conversions,
            accumulators.as_slice(),
            stride,
            &mut scratch,
            &columns,
            locals.slice_mut(..len - 1),
        );
    });
}

/// A column whose box lies below the expansions' first box: S → F reads zeros for it (a zero
/// signature), F → R writes nothing; the other columns as launched alone, bit for bit.
fn boxes_below_the_first_box(device: &mut Device) {
    let p = 5;
    let conversions = Conversions::<f64>::new(p, level(false).scale());
    let device_conversions = upload_conversions(device, &conversions);
    let (len, samples) = (conversions.expansion_len(), conversions.samples());
    let stride = SampleColumns { stride: samples };
    let layout = DiagonalLayout::default_for(device.info());
    let mut rng = SplitMix64::new(37);
    let mut scratch = DiagonalScratch::new(device, &device_conversions, 2).unwrap();
    // The expansions hold boxes 4 and 5; the batch names boxes 1 (below) and 5.
    let multipoles = values(&mut rng, 2 * len);
    let input = device.upload(&multipoles).unwrap();
    let launch = |device: &mut Device, boxes: &[u32], scratch: &mut DiagonalScratch<f64>| {
        let index = device.upload_indices(boxes).unwrap();
        let columns = DiagonalColumns {
            boxes: index.as_slice(),
            vectors: 1,
            planes: 2,
            stride_degree: p,
            first_box: 4,
        };
        let mut signatures = device
            .upload(&vec![f64::NAN; 2 * boxes.len() * samples])
            .unwrap();
        diagonal_s2f(
            device,
            layout,
            &device_conversions,
            &columns,
            input.as_slice(),
            scratch,
            signatures.as_slice_mut(),
            stride,
        )
        .unwrap();
        let accumulators = device
            .upload(&values(&mut SplitMix64::new(41), 2 * boxes.len() * samples))
            .unwrap();
        let mut locals = device.upload(&vec![0.5; 2 * len]).unwrap();
        diagonal_f2r(
            device,
            layout,
            &device_conversions,
            accumulators.as_slice(),
            stride,
            scratch,
            &columns,
            locals.as_slice_mut(),
        )
        .unwrap();
        (download(device, &signatures), download(device, &locals))
    };
    let (signatures, locals) = launch(device, &[1, 5], &mut scratch);
    assert!(
        signatures[..2 * samples].iter().all(|&x| x == 0.0),
        "the column below the first box"
    );
    let (alone, _) = launch(device, &[5], &mut scratch);
    assert_same("the column of box 5", &signatures[2 * samples..], &alone);
    assert!(
        locals[..len].iter().all(|&x| x == 0.5),
        "F → R wrote box 4, which no column names"
    );
    assert!(
        locals[len..].iter().any(|&x| x != 0.5),
        "F → R left box 5 unchanged"
    );
}

tests_on!(
    cuda: conversions_within_the_contract,
    conversions_at_p_66,
    conversions_at_high_degrees,
    pairs_within_the_contract,
    pairs_at_high_degrees,
    the_chain_against_rcr,
    identities,
    boxes_below_the_first_box,
    refusals,
);
